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

#include <algorithm>

#include <cub/device/device_select.cuh>
#include <vecmem/containers/data/vector_buffer.hpp>
#include <vecmem/containers/data/vector_view.hpp>

namespace ActsPlugins::detail {

namespace {

using Key = unsigned long long;

// Maps a float to unsigned bits that order like the float values, negative
// values included (radix-sort trick: flip all bits of negative values, set
// the sign bit of the others). NaN maps to 0, below every number, so it never
// wins a junction against a real score.
__device__ unsigned orderedScoreBits(float score) {
  if (isnan(score)) {
    return 0u;
  }
  const unsigned bits = __float_as_uint(score);
  return (bits & 0x80000000u) ? ~bits : (bits | 0x80000000u);
}

// Ordering key of an edge at a junction: the highest score wins, ties go to
// the smallest edge index
__device__ Key edgeKey(const float *scores, std::size_t i) {
  return (static_cast<Key>(orderedScoreBits(scores[i])) << 32) |
         (0xffffffffu - static_cast<unsigned>(i));
}

// Number of incoming and outgoing edges of each node, and the key of the best
// incoming and outgoing edge
__global__ void countAndMaxJunctionEdges(std::size_t nEdges,
                                         const float *scores,
                                         const std::int64_t *srcNodes,
                                         const std::int64_t *dstNodes,
                                         int *numInEdges, int *numOutEdges,
                                         Key *maxInKey, Key *maxOutKey) {
  const std::size_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nEdges) {
    return;
  }

  const auto srcNode = srcNodes[i];
  const auto dstNode = dstNodes[i];
  const Key key = edgeKey(scores, i);

  atomicAdd(&numInEdges[dstNode], 1);
  atomicAdd(&numOutEdges[srcNode], 1);
  atomicMax(&maxInKey[dstNode], key);
  atomicMax(&maxOutKey[srcNode], key);
}

// An edge is removed if it is an incoming edge of a node with several incoming
// edges, or an outgoing edge of a node with several outgoing edges, and it is
// not the best edge there
__global__ void fillKeepMask(std::size_t nEdges, const float *scores,
                             const std::int64_t *srcNodes,
                             const std::int64_t *dstNodes,
                             const int *numInEdges, const int *numOutEdges,
                             const Key *maxInKey, const Key *maxOutKey,
                             unsigned char *keep) {
  const std::size_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nEdges) {
    return;
  }

  const auto srcNode = srcNodes[i];
  const auto dstNode = dstNodes[i];
  const Key key = edgeKey(scores, i);

  const bool removeIn = numInEdges[dstNode] >= 2 && maxInKey[dstNode] != key;
  const bool removeOut = numOutEdges[srcNode] >= 2 && maxOutKey[srcNode] != key;
  keep[i] = !(removeIn || removeOut);
}

}  // namespace

void junctionRemovalCudaAsync(std::size_t nEdges, std::size_t nNodes,
                              const float *scores, const std::int64_t *srcNodes,
                              const std::int64_t *dstNodes,
                              std::int64_t *srcNodesOut,
                              std::int64_t *dstNodesOut, int *numEdgesOut,
                              vecmem::memory_resource &mr,
                              const vecmem::copy &copy, cudaStream_t stream) {
  if (nEdges == 0) {
    copy.memset(vecmem::ignore_event,
                vecmem::data::vector_view<int>(1, numEdgesOut), 0);
    return;
  }

  // Unused output entries become the self-loop (0, 0)
  const auto nOut = static_cast<unsigned>(nEdges);
  copy.memset(vecmem::ignore_event,
              vecmem::data::vector_view<std::int64_t>(nOut, srcNodesOut), 0);
  copy.memset(vecmem::ignore_event,
              vecmem::data::vector_view<std::int64_t>(nOut, dstNodesOut), 0);

  // Per node: number of incoming and outgoing edges, and the best keys
  vecmem::data::vector_buffer<int> numEdges(2 * nNodes, mr);
  vecmem::data::vector_buffer<Key> maxKeys(2 * nNodes, mr);
  vecmem::data::vector_buffer<unsigned char> keep(nEdges, mr);
  copy.memset(vecmem::ignore_event, numEdges, 0);
  copy.memset(vecmem::ignore_event, maxKeys, 0);
  int *numInEdges = numEdges.ptr();
  int *numOutEdges = numEdges.ptr() + nNodes;
  Key *maxInKey = maxKeys.ptr();
  Key *maxOutKey = maxKeys.ptr() + nNodes;

  const dim3 blockSize = 256;
  const dim3 gridSizeEdges = (nEdges + blockSize.x - 1) / blockSize.x;
  countAndMaxJunctionEdges<<<gridSizeEdges, blockSize, 0, stream>>>(
      nEdges, scores, srcNodes, dstNodes, numInEdges, numOutEdges, maxInKey,
      maxOutKey);
  ACTS_CUDA_CHECK(cudaGetLastError());
  fillKeepMask<<<gridSizeEdges, blockSize, 0, stream>>>(
      nEdges, scores, srcNodes, dstNodes, numInEdges, numOutEdges, maxInKey,
      maxOutKey, keep.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());

  // Stable compaction of the kept edges
  std::size_t tempBytes = 0;
  ACTS_CUDA_CHECK(cub::DeviceSelect::Flagged(nullptr, tempBytes, srcNodes,
                                             keep.ptr(), srcNodesOut,
                                             numEdgesOut, nEdges, stream));
  vecmem::data::vector_buffer<unsigned char> temp(
      std::max<std::size_t>(tempBytes, 1), mr);
  ACTS_CUDA_CHECK(cub::DeviceSelect::Flagged(temp.ptr(), tempBytes, srcNodes,
                                             keep.ptr(), srcNodesOut,
                                             numEdgesOut, nEdges, stream));
  ACTS_CUDA_CHECK(cub::DeviceSelect::Flagged(temp.ptr(), tempBytes, dstNodes,
                                             keep.ptr(), dstNodesOut,
                                             numEdgesOut, nEdges, stream));
}

std::pair<vecmem::data::vector_buffer<std::int64_t>, std::size_t>
junctionRemovalCuda(std::size_t nEdges, std::size_t nNodes, const float *scores,
                    const std::int64_t *srcNodes, const std::int64_t *dstNodes,
                    vecmem::memory_resource &mr, const vecmem::copy &copy,
                    cudaStream_t stream) {
  if (nEdges == 0) {
    return {vecmem::data::vector_buffer<std::int64_t>(0, mr), 0};
  }

  vecmem::data::vector_buffer<std::int64_t> keptEdges(2 * nEdges, mr);
  vecmem::data::vector_buffer<int> numEdgesOut(1, mr);
  junctionRemovalCudaAsync(nEdges, nNodes, scores, srcNodes, dstNodes,
                           keptEdges.ptr(), keptEdges.ptr() + nEdges,
                           numEdgesOut.ptr(), mr, copy, stream);

  int nEdgesAfter{};
  copy(numEdgesOut, vecmem::data::vector_view<int>(1, &nEdgesAfter),
       vecmem::copy::type::device_to_host)
      ->wait();

  // Return src and dst contiguously as [src(nEdgesAfter) | dst(nEdgesAfter)]
  vecmem::data::vector_buffer<std::int64_t> newEdges(2 * nEdgesAfter, mr);
  if (nEdgesAfter > 0) {
    copy(vecmem::ignore_event,
         vecmem::data::vector_view<const std::int64_t>(nEdgesAfter,
                                                       keptEdges.ptr()),
         vecmem::data::vector_view<std::int64_t>(nEdgesAfter, newEdges.ptr()),
         vecmem::copy::type::device_to_device);
    copy(vecmem::ignore_event,
         vecmem::data::vector_view<const std::int64_t>(
             nEdgesAfter, keptEdges.ptr() + nEdges),
         vecmem::data::vector_view<std::int64_t>(nEdgesAfter,
                                                 newEdges.ptr() + nEdgesAfter),
         vecmem::copy::type::device_to_device);
  }

  return {std::move(newEdges), static_cast<std::size_t>(nEdgesAfter)};
}

}  // namespace ActsPlugins::detail
