// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "ActsPlugins/Gnn/detail/CudaUtils.cuh"
#include "ActsPlugins/Gnn/detail/CudaUtils.hpp"

#include <cstdint>
#include <memory_resource>

#include <thrust/execution_policy.h>
#include <thrust/scan.h>
#include <thrust/sort.h>
#include <vecmem/containers/data/vector_buffer.hpp>
#include <vecmem/containers/data/vector_view.hpp>
#include <vecmem/memory/memory_resource.hpp>
#include <vecmem/utils/copy.hpp>

namespace ActsPlugins::detail {

/// Implementation of the FastSV algorithm as shown in
/// https://arxiv.org/abs/1910.05971

constexpr int kFastSvRoundsPerSync = 4;

/// Hooking step of the FastSV algorithm
template <typename TEdge, typename TLabel>
__device__ void hookEdgesImpl(std::size_t i, const TEdge *sourceEdges,
                              const TEdge *targetEdges, const TLabel *labels,
                              TLabel *labelsNext, bool &changed) {
  auto u = sourceEdges[i];
  auto v = targetEdges[i];

  if (labels[u] == labels[labels[u]] && labels[v] < labels[u]) {
    atomicMin(labelsNext + labels[u], labels[v]);
    changed = true;
    //printf("Edge (%i,%i): set labelsNext[%i] = labels[%i] = %i\n", u, v, labels[u], v, labels[v]);
  } else if (labels[v] == labels[labels[v]] && labels[u] < labels[v]) {
    atomicMin(labelsNext + labels[v], labels[u]);
    changed = true;
    //printf("Edge (%i,%i): set labelsNext[%i] = labels[%i] = %i\n", u, v, labels[v], u, labels[u]);
  } else {
    //printf("Edge (%i,%i): no action\n", u, v);
  }
}

/// Shortcutting step of the FastSV algorithm
template <typename TEdge, typename TLabel>
__device__ void shortcutImpl(std::size_t i, const TEdge *sourceEdges,
                             const TEdge *targetEdges, const TLabel *labels,
                             TLabel *labelsNext, bool &changed) {
  if (labels[i] != labels[labels[i]]) {
    labelsNext[i] = labels[labels[i]];
    //printf("Vertex %i: labelsNext[%i] = labels[%i] = %i\n", i, i, labels[i], labels[labels[i]]);
    changed = true;
  }
}

/// Implementation of the FastSV algorithm in a single kernel
/// NOTE: This can only run in one block due to synchronization
template <typename TEdge, typename TLabel>
__global__ void labelConnectedComponents(std::size_t numEdges,
                                         const TEdge *sourceEdges,
                                         const TEdge *targetEdges,
                                         std::size_t numNodes, TLabel *labels,
                                         TLabel *labelsNext) {
  // Currently this kernel works only with 1 block
  assert(gridDim.x == 1 && gridDim.y == 1 && gridDim.z == 1);

  for (std::size_t i = threadIdx.x; i < numNodes; i += blockDim.x) {
    labels[i] = i;
    labelsNext[i] = i;
  }

  __syncthreads();
  bool changed = false;

  do {
    changed = false;

    //printf("Iteration %i\n", n);

    // Tree hooking for each edge;
    for (std::size_t i = threadIdx.x; i < numEdges; i += blockDim.x) {
      hookEdgesImpl(i, sourceEdges, targetEdges, labels, labelsNext, changed);
    }
    __syncthreads();

    for (std::size_t i = threadIdx.x; i < numNodes; i += blockDim.x) {
      labels[i] = labelsNext[i];
    }

    /*if(threadIdx.x == 0 ) {
      for(int i=0; i<numNodes; ++i) {
        printf("Vertex %i - label %i\n", i, labels[i]);
      }
    }*/

    // Shortcutting
    for (std::size_t i = threadIdx.x; i < numNodes; i += blockDim.x) {
      shortcutImpl(i, sourceEdges, targetEdges, labels, labelsNext, changed);
    }

    for (std::size_t i = threadIdx.x; i < numNodes; i += blockDim.x) {
      labels[i] = labelsNext[i];
    }

    /*if(threadIdx.x == 0 ) {
      for(int i=0; i<numNodes; ++i) {
        printf("Vertex after Shortcutting %i - label %i\n", i, labels[i]);
      }
    }*/

  } while (__syncthreads_or(changed));
}

/// Hooking-kernel for implementing the FastSV loop on the host
template <typename TEdge, typename TLabel>
__global__ void hookEdges(std::size_t numEdges, const TEdge *sourceEdges,
                          const TEdge *targetEdges, const TLabel *labels,
                          TLabel *labelsNext, int *globalChanged) {
  int i = threadIdx.x + blockIdx.x * blockDim.x;

  bool changed = false;
  if (i < numEdges) {
    hookEdgesImpl(i, sourceEdges, targetEdges, labels, labelsNext, changed);
  }

  if (__syncthreads_or(changed) && threadIdx.x == 0) {
    *globalChanged = true;
  }
}

/// Shortcutting-kernel for implementing the FastSV loop on the host
template <typename TEdge, typename TLabel>
__global__ void shortcut(std::size_t numNodes, const TEdge *sourceEdges,
                         const TEdge *targetEdges, const TLabel *labels,
                         TLabel *labelsNext, int *globalChanged) {
  int i = threadIdx.x + blockIdx.x * blockDim.x;

  bool changed = false;
  if (i < numNodes) {
    shortcutImpl(i, sourceEdges, targetEdges, labels, labelsNext, changed);
  }

  if (__syncthreads_or(changed) && threadIdx.x == 0) {
    *globalChanged = true;
  }
}

template <typename T>
__global__ void makeLabelMask(std::size_t nLabels, const T *labels,
                              T *labelMask) {
  std::size_t i = threadIdx.x + blockDim.x * blockIdx.x;

  if (i >= nLabels) {
    return;
  }

  labelMask[labels[i]] = 1;
}

template <typename T>
__global__ void mapEdgeLabels(std::size_t nLabels, T *labels,
                              const T *mapping) {
  std::size_t i = threadIdx.x + blockDim.x * blockIdx.x;

  if (i >= nLabels) {
    return;
  }

  labels[i] = mapping[labels[i]];
}

template <typename TEdges, typename TLabel>
TLabel connectedComponentsCuda(std::size_t nEdges, const TEdges *sourceEdges,
                               const TEdges *targetEdges, std::size_t nNodes,
                               TLabel *labels, vecmem::memory_resource &mr,
                               const vecmem::copy &copy, cudaStream_t stream,
                               bool useOneCudaBlock = true) {
  vecmem::data::vector_buffer<TLabel> tmpMemory(nNodes, mr);
  const vecmem::data::vector_view<TLabel> labelView(nNodes, labels);

  const dim3 blockDim = 1024;

  if (useOneCudaBlock) {
    // Make synchronization in one block, to avoid that inter-block sync is
    // necessary
    labelConnectedComponents<<<1, blockDim, 1, stream>>>(
        nEdges, sourceEdges, targetEdges, nNodes, labels, tmpMemory.ptr());
    ACTS_CUDA_CHECK(cudaGetLastError());
  } else {
    int changed = false;
    vecmem::data::vector_buffer<int> cudaChanged(1, mr);

    const dim3 gridDimNodes = (nNodes + blockDim.x - 1) / blockDim.x;
    const dim3 gridDimEdges = (nEdges + blockDim.x - 1) / blockDim.x;

    detail::iota<<<gridDimNodes, blockDim, 0, stream>>>(nNodes, labels);
    ACTS_CUDA_CHECK(cudaGetLastError());
    detail::iota<<<gridDimNodes, blockDim, 0, stream>>>(nNodes,
                                                        tmpMemory.ptr());
    ACTS_CUDA_CHECK(cudaGetLastError());

    do {
      copy.memset(vecmem::ignore_event, cudaChanged, 0);

      for (int round = 0; round < kFastSvRoundsPerSync; ++round) {
        copy(vecmem::ignore_event, labelView, tmpMemory,
             vecmem::copy::type::device_to_device);
        hookEdges<<<gridDimEdges, blockDim, 0, stream>>>(
            nEdges, sourceEdges, targetEdges, labels, tmpMemory.ptr(),
            cudaChanged.ptr());
        ACTS_CUDA_CHECK(cudaGetLastError());
        copy(vecmem::ignore_event, tmpMemory, labelView,
             vecmem::copy::type::device_to_device);

        copy(vecmem::ignore_event, labelView, tmpMemory,
             vecmem::copy::type::device_to_device);
        shortcut<<<gridDimNodes, blockDim, 0, stream>>>(
            nNodes, sourceEdges, targetEdges, labels, tmpMemory.ptr(),
            cudaChanged.ptr());
        ACTS_CUDA_CHECK(cudaGetLastError());
        copy(vecmem::ignore_event, tmpMemory, labelView,
             vecmem::copy::type::device_to_device);
      }

      copy(cudaChanged, vecmem::data::vector_view<int>(1, &changed),
           vecmem::copy::type::device_to_host)
          ->wait();
    } while (changed);
  }

  // Assume we have the following components:
  // 0 3 5 3 0 0

  // Fill a mask which labels survived the connected components algorithm
  // 0 1 2 3 4 5
  // 1 0 0 1 0 1
  copy.memset(vecmem::ignore_event, tmpMemory, 0);
  dim3 gridDim = (nNodes + blockDim.x - 1) / blockDim.x;
  makeLabelMask<<<gridDim, blockDim, 0, stream>>>(nNodes, labels,
                                                  tmpMemory.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());

  TLabel lastLabelMask;
  copy(vecmem::ignore_event,
       vecmem::data::vector_view<const TLabel>(1, tmpMemory.ptr() + nNodes - 1),
       vecmem::data::vector_view<TLabel>(1, &lastLabelMask),
       vecmem::copy::type::device_to_host);

  // Exclusive prefix sum on the label mask
  // 0 1 2 3 4 5
  // 0 1 1 1 2 2
  thrust::exclusive_scan(
      thrust::cuda::par_nosync(std::pmr::polymorphic_allocator(&mr)).on(stream),
      tmpMemory.ptr(), tmpMemory.ptr() + nNodes, tmpMemory.ptr());

  // Remap edge labels with values in prefix sum
  // 0 -> 0, 3 -> 1, 5 -> 2
  mapEdgeLabels<<<gridDim, blockDim, 0, stream>>>(nNodes, labels,
                                                  tmpMemory.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());

  // Waiting for the last copy waits for all work on the stream
  TLabel nLabels;
  copy(vecmem::data::vector_view<const TLabel>(1, tmpMemory.ptr() + nNodes - 1),
       vecmem::data::vector_view<TLabel>(1, &nLabels),
       vecmem::copy::type::device_to_host)
      ->wait();

  return nLabels + lastLabelMask;
}

/// Kernel to compute the bounds for each label in the labels array.
/// assume we have labels
/// 0, 0, 0, 1, 1, 2, 2, 2, 2
/// subtract the previous label
/// 0, 0, 0, 1, 0, 1, 0, 0, 0
/// set the bounds
/// 0, 3, 5
template <typename TLabel>
__global__ void setBounds(const TLabel *labels, TLabel *bounds,
                          std::size_t size, std::size_t numLabels) {
  int idx = blockIdx.x * blockDim.x + threadIdx.x;
  if (idx >= size) {
    return;
  } else if (idx == 0) {
    bounds[0] = 0;
    return;
  }

  if (idx == size - 1) {
    bounds[numLabels] = size;
  }

  auto diff = labels[idx] - labels[idx - 1];
  if (diff != 0) {
    //printf("idx %d, diff %d, labels[idx] %d\n", idx, diff, labels[idx]);
    bounds[labels[idx]] = idx;
  }
}

/// Function to find the bounds for each label in the labels array.
/// @param labels The array of labels (size: numSpacePoints)
/// @param spacePointIds The array of space point IDs (size: numSpacePoints)
/// @param bounds The array to store the bounds for each label (size: numLabels)
/// @param numSpacePoints The number of space points
/// @param numLabels The number of unique labels
/// @param mr Device memory resource for the temporary memory of the sort
/// @param stream The CUDA stream to use for the operation
template <typename TLabel, typename TSpacePointId>
void findTrackCandidateBounds(TLabel *labels, TSpacePointId *spacePointIds,
                              TLabel *bounds, std::size_t numSpacePoints,
                              std::size_t numLabels,
                              vecmem::memory_resource &mr,
                              cudaStream_t stream) {
  // Sort the labels and space point IDs by labels
  thrust::sort_by_key(
      thrust::cuda::par_nosync(std::pmr::polymorphic_allocator(&mr)).on(stream),
      labels, labels + numSpacePoints, spacePointIds);

  // Set the bounds for each label
  dim3 blockSize = 1024;
  dim3 gridSize = (numSpacePoints + blockSize.x - 1) / blockSize.x;
  setBounds<<<gridSize, blockSize, 0, stream>>>(labels, bounds, numSpacePoints,
                                                numLabels);
  ACTS_CUDA_CHECK(cudaGetLastError());
}

}  // namespace ActsPlugins::detail
