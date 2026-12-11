// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "ActsPlugins/Gnn/detail/CudaUtils.cuh"
#include "ActsPlugins/Gnn/detail/CudaUtils.hpp"
#include "ActsPlugins/Gnn/detail/JunctionRemoval.hpp"

#include <memory_resource>

#include <thrust/copy.h>
#include <thrust/count.h>
#include <thrust/execution_policy.h>
#include <thrust/scan.h>
#include <thrust/transform_scan.h>
#include <vecmem/containers/data/vector_buffer.hpp>
#include <vecmem/containers/data/vector_view.hpp>

namespace ActsPlugins::detail {

__global__ void findNumInOutEdge(std::size_t nEdges,
                                 const std::int64_t *srcNodes,
                                 const std::int64_t *dstNodes, int *numInEdges,
                                 int *numOutEdges) {
  const std::size_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nEdges) {
    return;
  }

  auto srcNode = srcNodes[i];
  auto dstNode = dstNodes[i];

  atomicAdd(&numInEdges[dstNode], 1);
  atomicAdd(&numOutEdges[srcNode], 1);
}

__global__ void fillJunctionEdges(std::size_t nEdges,
                                  const std::int64_t *edgeNodes,
                                  const int *numEdgesPrefixSum,
                                  int *junctionEdges, int *junctionEdgeOffset) {
  const std::size_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nEdges) {
    return;
  }

  int node = edgeNodes[i];
  int base = numEdgesPrefixSum[node];
  int numEdgesNode = numEdgesPrefixSum[node + 1] - base;

  // Zero is allowed, because we set 1 to 0 before
  assert(numEdgesNode != 1 && "node is not a junction");

  if (numEdgesNode != 0) {
    int offset = atomicAdd(&junctionEdgeOffset[node], 1);
    assert(offset < numEdgesNode && "inconsistent offset with number of edges");
    junctionEdges[base + offset] = i;
  }
}

__global__ void fillEdgeMask(std::size_t nNodes, const float *scores,
                             const int *numEdgesPrefixSum,
                             const int *junctionEdges,
                             unsigned char *edgesToRemoveMask) {
  const std::size_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nNodes) {
    return;
  }

  // Get the bse and number of edges for the current node
  int base = numEdgesPrefixSum[i];
  int numEdgesNode = numEdgesPrefixSum[i + 1] - base;

  // Find the edge with the maximum score
  float maxScore = 0.0f;
  int edgeIdMaxScore = -1;
  for (int j = base; j < base + numEdgesNode; ++j) {
    int edgeId = junctionEdges[j];
    float score = scores[edgeId];
    if (score > maxScore) {
      maxScore = score;
      edgeIdMaxScore = edgeId;
    }
  }

  // Mark all edges except the one with the maximum score for removal
  for (int j = base; j < base + numEdgesNode; ++j) {
    int edgeId = junctionEdges[j];
    if (edgeId != edgeIdMaxScore) {
      edgesToRemoveMask[edgeId] = 1;
    }
  }
}

struct IsZero {
  bool __device__ operator()(unsigned char value) const { return value == 0; }
};

// When we perform the prefix sum over the number of outgoing/incoming edges,
// we only want to count edges that are part of a junction. The requirement for
// this is that there are >= 2 outgoing/incoming edges.
// Therefore, we design the accumulation operator in a way, that it returns zero
// for non-junction cases
// This allows to skip a preprocessing step to set the edge count for
// non-junction nodes explicitly to zero Also, it should work for the prefix sum
// values, since those will only ever be 0 or >= 2 due to the above requirements
// A informal proof of associativity is given in
// https://github.com/acts-project/acts/pull/4223
struct AccumulateJunctionEdges {
  int __device__ operator()(int a, int b) const {
    a = a < 2 ? 0 : a;
    b = b < 2 ? 0 : b;
    return a + b;
  }
};

std::pair<vecmem::data::vector_buffer<std::int64_t>, std::size_t>
junctionRemovalCuda(std::size_t nEdges, std::size_t nNodes, const float *scores,
                    const std::int64_t *srcNodes, const std::int64_t *dstNodes,
                    vecmem::memory_resource &mr, const vecmem::copy &copy,
                    cudaStream_t stream) {
  const auto thrustPolicy =
      thrust::cuda::par_nosync(std::pmr::polymorphic_allocator(&mr)).on(stream);

  // Allocate device memory for the number of in and out edges
  vecmem::data::vector_buffer<int> numInEdges(nNodes + 1, mr);
  vecmem::data::vector_buffer<int> numOutEdges(nNodes + 1, mr);
  // Initialize the number of in and out edges to 0
  copy.memset(vecmem::ignore_event, numInEdges, 0);
  copy.memset(vecmem::ignore_event, numOutEdges, 0);

  // Launch the kernel to find the number of in and out edges
  const dim3 blockSize = 512;
  const dim3 gridSizeEdges = (nEdges + blockSize.x - 1) / blockSize.x;
  findNumInOutEdge<<<gridSizeEdges, blockSize, 0, stream>>>(
      nEdges, srcNodes, dstNodes, numInEdges.ptr(), numOutEdges.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());

  // Perform prefix sum on the number of in and out edges with a special
  // reduction that does not include edges from non-junction nodes
  thrust::exclusive_scan(thrustPolicy, numInEdges.ptr(),
                         numInEdges.ptr() + nNodes + 1, numInEdges.ptr(), 0,
                         AccumulateJunctionEdges{});
  thrust::exclusive_scan(thrustPolicy, numOutEdges.ptr(),
                         numOutEdges.ptr() + nNodes + 1, numOutEdges.ptr(), 0,
                         AccumulateJunctionEdges{});

  // Find the total number of in and out edges involved in junctions
  int numJunctionInEdges{}, numJunctionOutEdges{};
  copy(vecmem::ignore_event,
       vecmem::data::vector_view<const int>(1, numInEdges.ptr() + nNodes),
       vecmem::data::vector_view<int>(1, &numJunctionInEdges),
       vecmem::copy::type::device_to_host);
  copy(vecmem::data::vector_view<const int>(1, numOutEdges.ptr() + nNodes),
       vecmem::data::vector_view<int>(1, &numJunctionOutEdges),
       vecmem::copy::type::device_to_host)
      ->wait();

  // Allocate device memory to store the edge indices for in and out edges
  vecmem::data::vector_buffer<int> junctionInEdges(numJunctionInEdges, mr);
  vecmem::data::vector_buffer<int> junctionOutEdges(numJunctionOutEdges, mr);

  // Allocate device memory for the running index of the in and out edges per
  // node
  vecmem::data::vector_buffer<int> junctionInEdgeOffset(nNodes, mr);
  vecmem::data::vector_buffer<int> junctionOutEdgeOffset(nNodes, mr);
  copy.memset(vecmem::ignore_event, junctionInEdgeOffset, 0);
  copy.memset(vecmem::ignore_event, junctionOutEdgeOffset, 0);

  // Fill the junction edges for in and out edges
  fillJunctionEdges<<<gridSizeEdges, blockSize, 0, stream>>>(
      nEdges, srcNodes, numOutEdges.ptr(), junctionOutEdges.ptr(),
      junctionOutEdgeOffset.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());
  fillJunctionEdges<<<gridSizeEdges, blockSize, 0, stream>>>(
      nEdges, dstNodes, numInEdges.ptr(), junctionInEdges.ptr(),
      junctionInEdgeOffset.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());

  // Allocate device memory for the edge mask
  vecmem::data::vector_buffer<unsigned char> edgesToRemoveMask(nEdges, mr);
  copy.memset(vecmem::ignore_event, edgesToRemoveMask, 0);

  // Fill the edge mask with the edges to be removed
  const dim3 gridSizeNodes = (nNodes + blockSize.x - 1) / blockSize.x;
  fillEdgeMask<<<gridSizeNodes, blockSize, 0, stream>>>(
      nNodes, scores, numInEdges.ptr(), junctionInEdges.ptr(),
      edgesToRemoveMask.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());
  fillEdgeMask<<<gridSizeNodes, blockSize, 0, stream>>>(
      nNodes, scores, numOutEdges.ptr(), junctionOutEdges.ptr(),
      edgesToRemoveMask.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());

  // Compactify the edges based on the edge mask
  const std::size_t nEdgesAfter =
      thrust::count_if(thrustPolicy, edgesToRemoveMask.ptr(),
                       edgesToRemoveMask.ptr() + nEdges, IsZero{});
  // Allocate memory for the new srcNodes and dstNodes arrays
  vecmem::data::vector_buffer<std::int64_t> newEdges(2 * nEdgesAfter, mr);
  std::int64_t *newSrcNodes = newEdges.ptr();
  std::int64_t *newDstNodes = newEdges.ptr() + nEdgesAfter;

  // Compactify the srcNodes and dstNodes arrays based on the edge mask
  thrust::copy_if(thrustPolicy, srcNodes, srcNodes + nEdges,
                  edgesToRemoveMask.ptr(), newSrcNodes, IsZero{});
  thrust::copy_if(thrustPolicy, dstNodes, dstNodes + nEdges,
                  edgesToRemoveMask.ptr(), newDstNodes, IsZero{});

  return {std::move(newEdges), nEdgesAfter};
}

}  // namespace ActsPlugins::detail
