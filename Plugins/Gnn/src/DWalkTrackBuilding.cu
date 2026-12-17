// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "ActsPlugins/Gnn/DWalkTrackBuilding.hpp"
#include "ActsPlugins/Gnn/detail/ConnectedComponents.cuh"
#include "ActsPlugins/Gnn/detail/CudaUtils.hpp"

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory_resource>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

#include <cuda_runtime_api.h>
#include <thrust/copy.h>
#include <thrust/count.h>
#include <thrust/execution_policy.h>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/iterator/zip_iterator.h>
#include <thrust/scan.h>
#include <thrust/sort.h>
#include <thrust/tuple.h>
#include <vecmem/containers/data/vector_buffer.hpp>
#include <vecmem/containers/data/vector_view.hpp>
#include <vecmem/containers/vector.hpp>
#include <vecmem/memory/memory_resource.hpp>
#include <vecmem/utils/copy.hpp>

#include "CudaStream.hpp"

namespace {

constexpr int kBlockSize = 256;
constexpr std::size_t kSmallResidualEdgeThreshold = 512;

struct IsNonZero {
  __host__ __device__ bool operator()(unsigned char value) const {
    return value != 0;
  }
};

struct Edge {
  int src = 0;
  int dst = 0;
};

struct DeviceOrientedEdges {
  vecmem::data::vector_buffer<int> src;
  vecmem::data::vector_buffer<int> dst;
  vecmem::data::vector_buffer<float> score;
  vecmem::data::vector_buffer<unsigned char> valid;
  vecmem::data::vector_buffer<unsigned char> activeNodes;
  std::size_t numEdges = 0;
  std::size_t numNodes = 0;
};

struct DeviceCompactEdges {
  vecmem::data::vector_buffer<int> src;
  vecmem::data::vector_buffer<int> dst;
  vecmem::data::vector_buffer<float> score;
  std::size_t numEdges = 0;
  std::size_t numNodes = 0;
};

struct DeviceCsrGraph {
  vecmem::data::vector_buffer<int> rowPtr;
  vecmem::data::vector_buffer<int> colIdx;
  vecmem::data::vector_buffer<float> edgeWeight;
  vecmem::data::vector_buffer<int> incomingRowPtr;
  vecmem::data::vector_buffer<int> incomingColIdx;
  std::size_t numNodes = 0;
  std::size_t numEdges = 0;
};

struct DpCudaState {
  vecmem::data::vector_buffer<float> bestScore;
  vecmem::data::vector_buffer<int> bestChild;
  vecmem::data::vector_buffer<unsigned char> sourceMask;
  std::size_t numNodes = 0;
};

std::vector<int> orderedSimpleComponentNodes(const std::vector<int> &nodes,
                                             int component,
                                             const std::vector<int> &labels,
                                             const std::vector<int> &inDegree,
                                             const std::vector<int> &nextNode) {
  if (nodes.empty()) {
    return {};
  }

  int start = nodes.front();
  for (int node : nodes) {
    if (inDegree.at(node) == 0) {
      start = node;
      break;
    }
  }

  std::vector<int> ordered;
  ordered.reserve(nodes.size());
  int node = start;
  while (node >= 0 && labels.at(node) == component &&
         ordered.size() < nodes.size()) {
    ordered.push_back(node);
    node = nextNode.at(node);
  }

  if (ordered.size() != nodes.size()) {
    ordered = nodes;
    std::sort(ordered.begin(), ordered.end());
  }
  return ordered;
}

float minRootScore(const std::string &pathMetric) {
  if (pathMetric == "score_weighted_length") {
    return 0.0F;
  }
  if (pathMetric == "length") {
    return 2.0F;
  }
  throw std::invalid_argument(
      "DWalkTrackBuilding pathMetric must be 'score_weighted_length' or "
      "'length'");
}

class DisjointSet {
 public:
  explicit DisjointSet(std::size_t size) : m_parent(size), m_rank(size, 0) {
    for (std::size_t i = 0; i < size; ++i) {
      m_parent[i] = static_cast<int>(i);
    }
  }

  int find(int value) {
    int parent = m_parent.at(value);
    if (parent != value) {
      parent = find(parent);
      m_parent.at(value) = parent;
    }
    return parent;
  }

  void unite(int lhs, int rhs) {
    int lhsRoot = find(lhs);
    int rhsRoot = find(rhs);
    if (lhsRoot == rhsRoot) {
      return;
    }
    if (m_rank.at(lhsRoot) < m_rank.at(rhsRoot)) {
      std::swap(lhsRoot, rhsRoot);
    }
    m_parent.at(rhsRoot) = lhsRoot;
    if (m_rank.at(lhsRoot) == m_rank.at(rhsRoot)) {
      ++m_rank.at(lhsRoot);
    }
  }

 private:
  std::vector<int> m_parent;
  std::vector<int> m_rank;
};

__device__ void atomicMaxFloat(float *address, float value) {
  int *addressAsInt = reinterpret_cast<int *>(address);
  int old = *addressAsInt;
  int assumed;
  do {
    assumed = old;
    old = atomicCAS(addressAsInt, assumed,
                    __float_as_int(fmaxf(value, __int_as_float(assumed))));
  } while (assumed != old);
}

__global__ void orientEdgesKernel(
    std::size_t numEdges, std::size_t numNodes, std::size_t numFeatures,
    std::size_t radialFeatureIndex, const std::int64_t *edgeIndex,
    const float *scores, const float *nodeFeatures, int *srcOut, int *dstOut,
    float *scoreOut, unsigned char *validEdge) {
  std::size_t edge = blockIdx.x * blockDim.x + threadIdx.x;
  if (edge >= numEdges) {
    return;
  }

  int src = static_cast<int>(edgeIndex[edge]);
  int dst = static_cast<int>(edgeIndex[numEdges + edge]);
  if (src < 0 || dst < 0 || src >= static_cast<int>(numNodes) ||
      dst >= static_cast<int>(numNodes) || src == dst) {
    srcOut[edge] = 0;
    dstOut[edge] = 0;
    scoreOut[edge] = 0.0F;
    validEdge[edge] = 0;
    return;
  }

  float srcR = nodeFeatures[src * numFeatures + radialFeatureIndex];
  float dstR = nodeFeatures[dst * numFeatures + radialFeatureIndex];
  if (srcR > dstR || (srcR == dstR && src > dst)) {
    int tmp = src;
    src = dst;
    dst = tmp;
  }

  srcOut[edge] = src;
  dstOut[edge] = dst;
  scoreOut[edge] = scores[edge];
  validEdge[edge] = 1;
}

__global__ void markActiveNodesKernel(std::size_t numEdges, const int *src,
                                      const int *dst,
                                      const unsigned char *validEdge,
                                      unsigned char *activeNodes) {
  std::size_t edge = blockIdx.x * blockDim.x + threadIdx.x;
  if (edge >= numEdges || validEdge[edge] == 0) {
    return;
  }
  activeNodes[src[edge]] = 1;
  activeNodes[dst[edge]] = 1;
}

__global__ void computeComponentDegreeKernel(std::size_t numEdges,
                                             const int *src, const int *dst,
                                             const unsigned char *validEdge,
                                             int *inDegree, int *outDegree) {
  std::size_t edge = blockIdx.x * blockDim.x + threadIdx.x;
  if (edge >= numEdges || validEdge[edge] == 0) {
    return;
  }

  int s = src[edge];
  int d = dst[edge];
  atomicAdd(outDegree + s, 1);
  atomicAdd(inDegree + d, 1);
}

__global__ void countActiveComponentNodesKernel(
    std::size_t numNodes, const unsigned char *activeNodes, const int *labels,
    int *componentSizes) {
  std::size_t node = blockIdx.x * blockDim.x + threadIdx.x;
  if (node >= numNodes || activeNodes[node] == 0) {
    return;
  }
  atomicAdd(componentSizes + labels[node], 1);
}

__global__ void markBadComponentsKernel(std::size_t numNodes,
                                        const unsigned char *activeNodes,
                                        const int *labels, const int *inDegree,
                                        const int *outDegree,
                                        int *badComponents) {
  std::size_t node = blockIdx.x * blockDim.x + threadIdx.x;
  if (node >= numNodes || activeNodes[node] == 0) {
    return;
  }

  if (max(inDegree[node], outDegree[node]) > 1) {
    badComponents[labels[node]] = 1;
  }
}

__global__ void buildInitialComponentMasksKernel(
    std::size_t numNodes, const unsigned char *activeNodes, const int *labels,
    const int *componentSizes, const int *badComponents, int minCandidateSize,
    unsigned char *simpleNodeMask, unsigned char *complexNodeMask) {
  std::size_t node = blockIdx.x * blockDim.x + threadIdx.x;
  if (node >= numNodes || activeNodes[node] == 0) {
    if (node < numNodes) {
      simpleNodeMask[node] = 0;
      complexNodeMask[node] = 0;
    }
    return;
  }

  int label = labels[node];
  bool isLarge = componentSizes[label] >= minCandidateSize;
  bool isSimple = isLarge && badComponents[label] == 0;
  simpleNodeMask[node] = isSimple ? 1 : 0;
  complexNodeMask[node] = (isLarge && !isSimple) ? 1 : 0;
}

__global__ void maskEdgesByActiveNodesKernel(std::size_t numEdges,
                                             const int *src, const int *dst,
                                             const unsigned char *activeNodes,
                                             unsigned char *keepMask) {
  std::size_t edge = blockIdx.x * blockDim.x + threadIdx.x;
  if (edge >= numEdges) {
    return;
  }
  keepMask[edge] = activeNodes[src[edge]] && activeNodes[dst[edge]] ? 1 : 0;
}

__global__ void deactivateSelectedNodesKernel(std::size_t numSelected,
                                              const int *selectedNodes,
                                              unsigned char *activeNodes) {
  std::size_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= numSelected) {
    return;
  }
  int node = selectedNodes[i];
  if (node >= 0) {
    activeNodes[node] = 0;
  }
}

__global__ void fillCountsKernel(std::size_t numEdges, const int *nodes,
                                 int *counts) {
  std::size_t edge = blockIdx.x * blockDim.x + threadIdx.x;
  if (edge >= numEdges) {
    return;
  }
  atomicAdd(counts + nodes[edge], 1);
}

__global__ void scatterSortedOutgoingKernel(
    std::size_t numEdges, const int *sortedSrc, const int *sortedDst,
    const float *sortedScore, const int *rowPtr, int *cursor, int *colIdx,
    float *edgeWeight, bool useLengthMetric) {
  std::size_t edge = blockIdx.x * blockDim.x + threadIdx.x;
  if (edge >= numEdges) {
    return;
  }
  int src = sortedSrc[edge];
  int slot = atomicAdd(cursor + src, 1);
  colIdx[rowPtr[src] + slot] = sortedDst[edge];
  edgeWeight[rowPtr[src] + slot] = useLengthMetric ? 1.0F : sortedScore[edge];
}

__global__ void scatterSortedIncomingKernel(std::size_t numEdges,
                                            const int *sortedDst,
                                            const int *sortedSrc,
                                            const int *incomingRowPtr,
                                            int *cursor, int *incomingColIdx) {
  std::size_t edge = blockIdx.x * blockDim.x + threadIdx.x;
  if (edge >= numEdges) {
    return;
  }
  int dst = sortedDst[edge];
  int slot = atomicAdd(cursor + dst, 1);
  incomingColIdx[incomingRowPtr[dst] + slot] = sortedSrc[edge];
}

__global__ void initFloatKernel(std::size_t size, float value, float *array) {
  std::size_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < size) {
    array[i] = value;
  }
}

__global__ void maxAddBestScoresKernel(std::size_t numEdges, const int *src,
                                       const int *dst, const float *score,
                                       const unsigned char *validEdge,
                                       const unsigned char *activeNodes,
                                       float *bestOutScore,
                                       float *bestInScore) {
  std::size_t edge = blockIdx.x * blockDim.x + threadIdx.x;
  if (edge >= numEdges) {
    return;
  }
  if (validEdge[edge] == 0) {
    return;
  }
  int s = src[edge];
  int d = dst[edge];
  if (!activeNodes[s] || !activeNodes[d]) {
    return;
  }
  atomicMaxFloat(bestOutScore + s, score[edge]);
  atomicMaxFloat(bestInScore + d, score[edge]);
}

__global__ void maxAddMaskKernel(std::size_t numEdges, const int *src,
                                 const int *dst, const float *score,
                                 const unsigned char *validEdge,
                                 const unsigned char *activeNodes,
                                 const float *bestOutScore,
                                 const float *bestInScore, float thMin,
                                 float thAdd, unsigned char *keepMask) {
  std::size_t edge = blockIdx.x * blockDim.x + threadIdx.x;
  if (edge >= numEdges) {
    return;
  }
  if (validEdge[edge] == 0) {
    keepMask[edge] = 0;
    return;
  }

  int s = src[edge];
  int d = dst[edge];
  if (!activeNodes[s] || !activeNodes[d]) {
    keepMask[edge] = 0;
    return;
  }

  float edgeScore = score[edge];
  bool maskAdd = edgeScore > thAdd;
  bool outgoingKeep = bestOutScore[s] >= thMin && edgeScore == bestOutScore[s];
  bool incomingKeep = bestInScore[d] >= thMin && edgeScore == bestInScore[d];
  keepMask[edge] =
      ((outgoingKeep || maskAdd) && (incomingKeep || maskAdd)) ? 1 : 0;
}

__global__ void initializeDpKernel(float *bestScore, int *bestChild,
                                   unsigned char *sourceMask, int *inDegree,
                                   int *remainingOutDegree,
                                   std::size_t numNodes) {
  std::size_t node = blockIdx.x * blockDim.x + threadIdx.x;
  if (node >= numNodes) {
    return;
  }
  bestScore[node] = 0.0F;
  bestChild[node] = -1;
  sourceMask[node] = 0;
  inDegree[node] = 0;
  remainingOutDegree[node] = 0;
}

__global__ void computeActiveDegreeKernel(const int *rowPtr, const int *colIdx,
                                          const unsigned char *activeNodes,
                                          int *inDegree,
                                          int *remainingOutDegree,
                                          std::size_t numNodes) {
  std::size_t node = blockIdx.x * blockDim.x + threadIdx.x;
  if (node >= numNodes || !activeNodes[node]) {
    return;
  }

  int activeOutDegree = 0;
  for (int edge = rowPtr[node]; edge < rowPtr[node + 1]; ++edge) {
    int child = colIdx[edge];
    if (activeNodes[child]) {
      ++activeOutDegree;
      atomicAdd(inDegree + child, 1);
    }
  }
  remainingOutDegree[node] = activeOutDegree;
}

__global__ void initializeFrontierKernel(const unsigned char *activeNodes,
                                         const int *remainingOutDegree,
                                         int *frontier, int *frontierSize,
                                         std::size_t numNodes) {
  std::size_t node = blockIdx.x * blockDim.x + threadIdx.x;
  if (node >= numNodes) {
    return;
  }
  if (activeNodes[node] && remainingOutDegree[node] == 0) {
    int slot = atomicAdd(frontierSize, 1);
    frontier[slot] = static_cast<int>(node);
  }
}

__global__ void processFrontierKernel(
    const int *frontier, int frontierSize, const int *rowPtr, const int *colIdx,
    const float *edgeWeight, const unsigned char *activeNodes,
    const float *bestScore, float *frontierBestScore, int *frontierBestChild) {
  int frontierIndex = blockIdx.x * blockDim.x + threadIdx.x;
  if (frontierIndex >= frontierSize) {
    return;
  }

  int node = frontier[frontierIndex];
  float bestValue = 0.0F;
  int bestNext = -1;
  for (int edge = rowPtr[node]; edge < rowPtr[node + 1]; ++edge) {
    int child = colIdx[edge];
    if (!activeNodes[child]) {
      continue;
    }
    float candidate = edgeWeight[edge] + bestScore[child];
    if (candidate > bestValue) {
      bestValue = candidate;
      bestNext = child;
    }
  }

  frontierBestScore[frontierIndex] = bestValue;
  frontierBestChild[frontierIndex] = bestNext;
}

__global__ void finalizeFrontierKernel(const int *frontier, int frontierSize,
                                       const float *frontierBestScore,
                                       const int *frontierBestChild,
                                       float *bestScore, int *bestChild) {
  int frontierIndex = blockIdx.x * blockDim.x + threadIdx.x;
  if (frontierIndex >= frontierSize) {
    return;
  }

  int node = frontier[frontierIndex];
  bestScore[node] = frontierBestScore[frontierIndex];
  bestChild[node] = frontierBestChild[frontierIndex];
}

__global__ void enqueueParentFrontierKernel(
    const int *frontier, int frontierSize, const int *incomingRowPtr,
    const int *incomingColIdx, const unsigned char *activeNodes,
    int *remainingOutDegree, int *nextFrontier, int *nextFrontierSize) {
  int frontierIndex = blockIdx.x * blockDim.x + threadIdx.x;
  if (frontierIndex >= frontierSize) {
    return;
  }

  int node = frontier[frontierIndex];
  for (int edge = incomingRowPtr[node]; edge < incomingRowPtr[node + 1];
       ++edge) {
    int parent = incomingColIdx[edge];
    if (!activeNodes[parent]) {
      continue;
    }
    int oldValue = atomicSub(remainingOutDegree + parent, 1);
    if (oldValue == 1) {
      int slot = atomicAdd(nextFrontierSize, 1);
      nextFrontier[slot] = parent;
    }
  }
}

__global__ void buildSourceMaskKernel(const unsigned char *activeNodes,
                                      const int *inDegree,
                                      const float *bestScore,
                                      unsigned char *sourceMask,
                                      std::size_t numNodes) {
  std::size_t node = blockIdx.x * blockDim.x + threadIdx.x;
  if (node >= numNodes) {
    return;
  }
  sourceMask[node] =
      activeNodes[node] && inDegree[node] == 0 && bestScore[node] > 0.0F ? 1
                                                                         : 0;
}

__global__ void selectComponentScoresKernel(std::size_t numNodes,
                                            const int *componentLabels,
                                            const unsigned char *sourceMask,
                                            const float *bestScore,
                                            float *componentBestScore) {
  std::size_t node = blockIdx.x * blockDim.x + threadIdx.x;
  if (node >= numNodes || sourceMask[node] == 0) {
    return;
  }
  int component = componentLabels[node];
  if (component < 0) {
    return;
  }
  atomicMaxFloat(componentBestScore + component, bestScore[node]);
}

__global__ void selectRootsKernel(std::size_t numNodes,
                                  const int *componentLabels,
                                  const unsigned char *sourceMask,
                                  const float *bestScore,
                                  const float *componentBestScore,
                                  float minRootScore, int *selectedRoots) {
  std::size_t node = blockIdx.x * blockDim.x + threadIdx.x;
  if (node >= numNodes || sourceMask[node] == 0) {
    return;
  }
  int component = componentLabels[node];
  if (component < 0 || componentBestScore[component] <= minRootScore) {
    return;
  }
  if (bestScore[node] == componentBestScore[component]) {
    atomicCAS(selectedRoots + component, -1, static_cast<int>(node));
  }
}

__global__ void traceSelectedPathsKernel(const int *bestChild,
                                         const int *selectedRoots,
                                         int *selectedTrackLabels,
                                         int *selectedNodes, int *selectedCount,
                                         std::size_t numNodes,
                                         std::size_t numPaths) {
  std::size_t pathIndex = blockIdx.x * blockDim.x + threadIdx.x;
  if (pathIndex >= numPaths) {
    return;
  }

  int node = selectedRoots[pathIndex];
  if (node < 0) {
    return;
  }
  std::size_t step = 0;
  while (node != -1 && step < numNodes) {
    int slot = atomicAdd(selectedCount, 1);
    selectedTrackLabels[slot] = static_cast<int>(pathIndex);
    selectedNodes[slot] = node;
    node = bestChild[node];
    ++step;
  }
}

__global__ void remapEdgesKernel(std::size_t numEdges, int *src, int *dst,
                                 const int *oldToNew) {
  std::size_t edge = blockIdx.x * blockDim.x + threadIdx.x;
  if (edge >= numEdges) {
    return;
  }
  src[edge] = oldToNew[src[edge]];
  dst[edge] = oldToNew[dst[edge]];
}

std::vector<Edge> createOrientedEdgesCuda(
    const ActsPlugins::Tensor<std::int64_t> &edgeTensor,
    const ActsPlugins::Tensor<float> &scoreTensor,
    const ActsPlugins::Tensor<float> &featureTensor,
    std::size_t radialFeatureIndex, vecmem::memory_resource &mr,
    const vecmem::copy &copy, cudaStream_t stream,
    DeviceOrientedEdges &deviceGraph,
    vecmem::data::vector_buffer<int> *cudaInitialLabels = nullptr,
    int *initialNumComponents = nullptr,
    std::vector<int> *initialLabels = nullptr) {
  const auto numNodes = featureTensor.shape().at(0);
  const auto numFeatures = featureTensor.shape().at(1);
  const auto numEdges = edgeTensor.shape().at(1);

  deviceGraph.numEdges = numEdges;
  deviceGraph.numNodes = numNodes;
  deviceGraph.src = vecmem::data::vector_buffer<int>(numEdges, mr);
  deviceGraph.dst = vecmem::data::vector_buffer<int>(numEdges, mr);
  deviceGraph.score = vecmem::data::vector_buffer<float>(numEdges, mr);
  deviceGraph.valid = vecmem::data::vector_buffer<unsigned char>(numEdges, mr);
  deviceGraph.activeNodes =
      vecmem::data::vector_buffer<unsigned char>(numNodes, mr);
  copy.memset(vecmem::ignore_event, deviceGraph.activeNodes, 0);

  const dim3 edgeGrid((numEdges + kBlockSize - 1) / kBlockSize);
  orientEdgesKernel<<<edgeGrid, kBlockSize, 0, stream>>>(
      numEdges, numNodes, numFeatures, radialFeatureIndex, edgeTensor.data(),
      scoreTensor.data(), featureTensor.data(), deviceGraph.src.ptr(),
      deviceGraph.dst.ptr(), deviceGraph.score.ptr(), deviceGraph.valid.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());
  markActiveNodesKernel<<<edgeGrid, kBlockSize, 0, stream>>>(
      numEdges, deviceGraph.src.ptr(), deviceGraph.dst.ptr(),
      deviceGraph.valid.ptr(), deviceGraph.activeNodes.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());

  if (cudaInitialLabels != nullptr || initialLabels != nullptr ||
      initialNumComponents != nullptr) {
    vecmem::data::vector_buffer<int> cudaLabels(numNodes, mr);
    int numComponents = ActsPlugins::detail::connectedComponentsCuda(
        numEdges, deviceGraph.src.ptr(), deviceGraph.dst.ptr(), numNodes,
        cudaLabels.ptr(), mr, copy, stream, false);
    if (initialNumComponents != nullptr) {
      *initialNumComponents = numComponents;
    }
    if (initialLabels != nullptr) {
      initialLabels->assign(numNodes, -1);
      copy(vecmem::ignore_event, cudaLabels, vecmem::get_data(*initialLabels),
           vecmem::copy::type::device_to_host);
    }
    if (cudaInitialLabels != nullptr) {
      *cudaInitialLabels = std::move(cudaLabels);
    }
  }

  std::vector<int> src(numEdges);
  std::vector<int> dst(numEdges);
  std::vector<unsigned char> valid(numEdges);

  copy(vecmem::ignore_event, deviceGraph.src, vecmem::get_data(src),
       vecmem::copy::type::device_to_host);
  copy(vecmem::ignore_event, deviceGraph.dst, vecmem::get_data(dst),
       vecmem::copy::type::device_to_host);
  copy(deviceGraph.valid, vecmem::get_data(valid),
       vecmem::copy::type::device_to_host)
      ->wait();

  std::vector<Edge> edges;
  edges.reserve(numEdges);
  for (std::size_t edge = 0; edge < numEdges; ++edge) {
    if (valid.at(edge) != 0) {
      edges.push_back({src.at(edge), dst.at(edge)});
    }
  }
  return edges;
}

DeviceCompactEdges compactDeviceEdges(
    const int *src, const int *dst, const float *score,
    const unsigned char *keepMask, std::size_t numEdges, std::size_t numNodes,
    vecmem::memory_resource &mr, cudaStream_t stream) {
  const auto thrustPolicy =
      thrust::cuda::par_nosync(std::pmr::polymorphic_allocator(&mr)).on(stream);
  DeviceCompactEdges compact;
  compact.numNodes = numNodes;
  compact.numEdges =
      thrust::count(thrustPolicy, keepMask, keepMask + numEdges, 1);
  if (compact.numEdges == 0) {
    return compact;
  }

  compact.src = vecmem::data::vector_buffer<int>(compact.numEdges, mr);
  compact.dst = vecmem::data::vector_buffer<int>(compact.numEdges, mr);
  compact.score = vecmem::data::vector_buffer<float>(compact.numEdges, mr);

  thrust::copy_if(thrustPolicy, src, src + numEdges, keepMask,
                  compact.src.ptr(), IsNonZero{});
  thrust::copy_if(thrustPolicy, dst, dst + numEdges, keepMask,
                  compact.dst.ptr(), IsNonZero{});
  thrust::copy_if(thrustPolicy, score, score + numEdges, keepMask,
                  compact.score.ptr(), IsNonZero{});
  return compact;
}

DeviceCompactEdges maxAddCompactDeviceEdgesCuda(
    const DeviceOrientedEdges &deviceGraph, const unsigned char *activeNodes,
    float thMin, float thAdd, vecmem::memory_resource &mr,
    cudaStream_t stream) {
  if (deviceGraph.numEdges == 0) {
    return {};
  }

  vecmem::data::vector_buffer<float> cudaBestOut(deviceGraph.numNodes, mr);
  vecmem::data::vector_buffer<float> cudaBestIn(deviceGraph.numNodes, mr);
  vecmem::data::vector_buffer<unsigned char> cudaKeep(deviceGraph.numEdges, mr);

  const dim3 nodeGrid((deviceGraph.numNodes + kBlockSize - 1) / kBlockSize);
  const dim3 edgeGrid((deviceGraph.numEdges + kBlockSize - 1) / kBlockSize);
  initFloatKernel<<<nodeGrid, kBlockSize, 0, stream>>>(
      deviceGraph.numNodes, -std::numeric_limits<float>::infinity(),
      cudaBestOut.ptr());
  initFloatKernel<<<nodeGrid, kBlockSize, 0, stream>>>(
      deviceGraph.numNodes, -std::numeric_limits<float>::infinity(),
      cudaBestIn.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());
  maxAddBestScoresKernel<<<edgeGrid, kBlockSize, 0, stream>>>(
      deviceGraph.numEdges, deviceGraph.src.ptr(), deviceGraph.dst.ptr(),
      deviceGraph.score.ptr(), deviceGraph.valid.ptr(), activeNodes,
      cudaBestOut.ptr(), cudaBestIn.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());
  maxAddMaskKernel<<<edgeGrid, kBlockSize, 0, stream>>>(
      deviceGraph.numEdges, deviceGraph.src.ptr(), deviceGraph.dst.ptr(),
      deviceGraph.score.ptr(), deviceGraph.valid.ptr(), activeNodes,
      cudaBestOut.ptr(), cudaBestIn.ptr(), thMin, thAdd, cudaKeep.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());

  return compactDeviceEdges(
      deviceGraph.src.ptr(), deviceGraph.dst.ptr(), deviceGraph.score.ptr(),
      cudaKeep.ptr(), deviceGraph.numEdges, deviceGraph.numNodes, mr, stream);
}

DeviceCompactEdges compactActiveEdgesCuda(const DeviceCompactEdges &edges,
                                          const unsigned char *activeNodes,
                                          vecmem::memory_resource &mr,
                                          cudaStream_t stream) {
  if (edges.numEdges == 0) {
    return {};
  }

  vecmem::data::vector_buffer<unsigned char> cudaKeep(edges.numEdges, mr);
  const dim3 edgeGrid((edges.numEdges + kBlockSize - 1) / kBlockSize);
  maskEdgesByActiveNodesKernel<<<edgeGrid, kBlockSize, 0, stream>>>(
      edges.numEdges, edges.src.ptr(), edges.dst.ptr(), activeNodes,
      cudaKeep.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());
  return compactDeviceEdges(edges.src.ptr(), edges.dst.ptr(), edges.score.ptr(),
                            cudaKeep.ptr(), edges.numEdges, edges.numNodes, mr,
                            stream);
}

/// @return The masks of the nodes in simple and in complex components
std::pair<vecmem::data::vector_buffer<unsigned char>,
          vecmem::data::vector_buffer<unsigned char>>
classifyInitialComponentsCuda(const DeviceOrientedEdges &deviceGraph,
                              const int *cudaLabels, int numComponents,
                              int minCandidateSize, vecmem::memory_resource &mr,
                              const vecmem::copy &copy, cudaStream_t stream) {
  const std::size_t numNodes = deviceGraph.numNodes;
  vecmem::data::vector_buffer<int> cudaInDegree(numNodes, mr);
  vecmem::data::vector_buffer<int> cudaOutDegree(numNodes, mr);
  vecmem::data::vector_buffer<int> cudaComponentSizes(numComponents, mr);
  vecmem::data::vector_buffer<int> cudaBadComponents(numComponents, mr);
  vecmem::data::vector_buffer<unsigned char> cudaSimpleNodeMask(numNodes, mr);
  vecmem::data::vector_buffer<unsigned char> cudaComplexNodeMask(numNodes, mr);

  copy.memset(vecmem::ignore_event, cudaInDegree, 0);
  copy.memset(vecmem::ignore_event, cudaOutDegree, 0);
  copy.memset(vecmem::ignore_event, cudaComponentSizes, 0);
  copy.memset(vecmem::ignore_event, cudaBadComponents, 0);

  const dim3 edgeGrid((deviceGraph.numEdges + kBlockSize - 1) / kBlockSize);
  const dim3 nodeGrid((numNodes + kBlockSize - 1) / kBlockSize);
  computeComponentDegreeKernel<<<edgeGrid, kBlockSize, 0, stream>>>(
      deviceGraph.numEdges, deviceGraph.src.ptr(), deviceGraph.dst.ptr(),
      deviceGraph.valid.ptr(), cudaInDegree.ptr(), cudaOutDegree.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());
  countActiveComponentNodesKernel<<<nodeGrid, kBlockSize, 0, stream>>>(
      numNodes, deviceGraph.activeNodes.ptr(), cudaLabels,
      cudaComponentSizes.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());
  markBadComponentsKernel<<<nodeGrid, kBlockSize, 0, stream>>>(
      numNodes, deviceGraph.activeNodes.ptr(), cudaLabels, cudaInDegree.ptr(),
      cudaOutDegree.ptr(), cudaBadComponents.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());
  buildInitialComponentMasksKernel<<<nodeGrid, kBlockSize, 0, stream>>>(
      numNodes, deviceGraph.activeNodes.ptr(), cudaLabels,
      cudaComponentSizes.ptr(), cudaBadComponents.ptr(), minCandidateSize,
      cudaSimpleNodeMask.ptr(), cudaComplexNodeMask.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());

  return {std::move(cudaSimpleNodeMask), std::move(cudaComplexNodeMask)};
}

DeviceCsrGraph buildCsrGraphCuda(const DeviceCompactEdges &edges,
                                 const std::string &pathMetric,
                                 vecmem::memory_resource &mr,
                                 const vecmem::copy &copy,
                                 cudaStream_t stream) {
  DeviceCsrGraph graph;
  graph.numNodes = edges.numNodes;
  graph.numEdges = edges.numEdges;
  if (edges.numEdges == 0) {
    return graph;
  }

  const std::size_t numNodes = edges.numNodes;
  const std::size_t numEdges = edges.numEdges;
  const auto thrustPolicy =
      thrust::cuda::par_nosync(std::pmr::polymorphic_allocator(&mr)).on(stream);

  vecmem::data::vector_buffer<int> sortedSrc(numEdges, mr);
  vecmem::data::vector_buffer<int> sortedDst(numEdges, mr);
  vecmem::data::vector_buffer<float> sortedScore(numEdges, mr);
  vecmem::data::vector_buffer<int> sortedIncomingDst(numEdges, mr);
  vecmem::data::vector_buffer<int> sortedIncomingSrc(numEdges, mr);
  vecmem::data::vector_buffer<int> rowCounts(numNodes, mr);
  vecmem::data::vector_buffer<int> incomingCounts(numNodes, mr);
  vecmem::data::vector_buffer<int> cursor(numNodes, mr);
  vecmem::data::vector_buffer<int> incomingCursor(numNodes, mr);
  graph.rowPtr = vecmem::data::vector_buffer<int>(numNodes + 1, mr);
  graph.colIdx = vecmem::data::vector_buffer<int>(numEdges, mr);
  graph.edgeWeight = vecmem::data::vector_buffer<float>(numEdges, mr);
  graph.incomingRowPtr = vecmem::data::vector_buffer<int>(numNodes + 1, mr);
  graph.incomingColIdx = vecmem::data::vector_buffer<int>(numEdges, mr);

  copy.memset(vecmem::ignore_event, rowCounts, 0);
  copy.memset(vecmem::ignore_event, incomingCounts, 0);
  const dim3 edgeGrid((numEdges + kBlockSize - 1) / kBlockSize);
  fillCountsKernel<<<edgeGrid, kBlockSize, 0, stream>>>(
      numEdges, edges.src.ptr(), rowCounts.ptr());
  fillCountsKernel<<<edgeGrid, kBlockSize, 0, stream>>>(
      numEdges, edges.dst.ptr(), incomingCounts.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());

  copy.memset(vecmem::ignore_event,
              vecmem::data::vector_view<int>(1, graph.rowPtr.ptr()), 0);
  copy.memset(vecmem::ignore_event,
              vecmem::data::vector_view<int>(1, graph.incomingRowPtr.ptr()), 0);
  thrust::inclusive_scan(thrustPolicy, rowCounts.ptr(),
                         rowCounts.ptr() + numNodes, graph.rowPtr.ptr() + 1);
  thrust::inclusive_scan(thrustPolicy, incomingCounts.ptr(),
                         incomingCounts.ptr() + numNodes,
                         graph.incomingRowPtr.ptr() + 1);

  using CopyType = vecmem::copy::type;
  copy(vecmem::ignore_event, edges.src, sortedSrc, CopyType::device_to_device);
  copy(vecmem::ignore_event, edges.dst, sortedDst, CopyType::device_to_device);
  copy(vecmem::ignore_event, edges.score, sortedScore,
       CopyType::device_to_device);
  thrust::sort_by_key(thrustPolicy, sortedSrc.ptr(), sortedSrc.ptr() + numEdges,
                      thrust::make_zip_iterator(thrust::make_tuple(
                          sortedDst.ptr(), sortedScore.ptr())));

  copy(vecmem::ignore_event, edges.dst, sortedIncomingDst,
       CopyType::device_to_device);
  copy(vecmem::ignore_event, edges.src, sortedIncomingSrc,
       CopyType::device_to_device);
  thrust::sort_by_key(thrustPolicy, sortedIncomingDst.ptr(),
                      sortedIncomingDst.ptr() + numEdges,
                      sortedIncomingSrc.ptr());

  copy.memset(vecmem::ignore_event, cursor, 0);
  copy.memset(vecmem::ignore_event, incomingCursor, 0);
  scatterSortedOutgoingKernel<<<edgeGrid, kBlockSize, 0, stream>>>(
      numEdges, sortedSrc.ptr(), sortedDst.ptr(), sortedScore.ptr(),
      graph.rowPtr.ptr(), cursor.ptr(), graph.colIdx.ptr(),
      graph.edgeWeight.ptr(), pathMetric == "length");
  scatterSortedIncomingKernel<<<edgeGrid, kBlockSize, 0, stream>>>(
      numEdges, sortedIncomingDst.ptr(), sortedIncomingSrc.ptr(),
      graph.incomingRowPtr.ptr(), incomingCursor.ptr(),
      graph.incomingColIdx.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());

  return graph;
}

DpCudaState runDpOnCsrCuda(const DeviceCsrGraph &graph,
                           const unsigned char *cudaActiveNodes,
                           vecmem::memory_resource &mr,
                           const vecmem::copy &copy, cudaStream_t stream) {
  const std::size_t numNodes = graph.numNodes;
  DpCudaState state;
  state.numNodes = numNodes;
  state.bestScore = vecmem::data::vector_buffer<float>(numNodes, mr);
  state.bestChild = vecmem::data::vector_buffer<int>(numNodes, mr);
  state.sourceMask = vecmem::data::vector_buffer<unsigned char>(numNodes, mr);
  if (graph.numEdges == 0) {
    return state;
  }

  vecmem::data::vector_buffer<int> cudaInDegree(numNodes, mr);
  vecmem::data::vector_buffer<int> cudaRemainingOutDegree(numNodes, mr);
  vecmem::data::vector_buffer<float> cudaFrontierBestScore(numNodes, mr);
  vecmem::data::vector_buffer<int> cudaFrontierBestChild(numNodes, mr);
  // The current and the next frontier swap roles every step
  vecmem::data::vector_buffer<int> cudaFrontier(numNodes, mr);
  vecmem::data::vector_buffer<int> cudaNextFrontier(numNodes, mr);
  vecmem::data::vector_buffer<int> cudaFrontierSize(1, mr);
  vecmem::data::vector_buffer<int> cudaNextFrontierSize(1, mr);

  const dim3 nodeGrid((numNodes + kBlockSize - 1) / kBlockSize);
  initializeDpKernel<<<nodeGrid, kBlockSize, 0, stream>>>(
      state.bestScore.ptr(), state.bestChild.ptr(), state.sourceMask.ptr(),
      cudaInDegree.ptr(), cudaRemainingOutDegree.ptr(), numNodes);
  ACTS_CUDA_CHECK(cudaGetLastError());
  computeActiveDegreeKernel<<<nodeGrid, kBlockSize, 0, stream>>>(
      graph.rowPtr.ptr(), graph.colIdx.ptr(), cudaActiveNodes,
      cudaInDegree.ptr(), cudaRemainingOutDegree.ptr(), numNodes);
  ACTS_CUDA_CHECK(cudaGetLastError());
  copy.memset(vecmem::ignore_event, cudaFrontierSize, 0);
  initializeFrontierKernel<<<nodeGrid, kBlockSize, 0, stream>>>(
      cudaActiveNodes, cudaRemainingOutDegree.ptr(), cudaFrontier.ptr(),
      cudaFrontierSize.ptr(), numNodes);
  ACTS_CUDA_CHECK(cudaGetLastError());

  int currentFrontierSize = 0;
  const auto frontierSizeToHost = [&]() {
    copy(cudaFrontierSize,
         vecmem::data::vector_view<int>(1, &currentFrontierSize),
         vecmem::copy::type::device_to_host)
        ->wait();
  };
  frontierSizeToHost();
  while (currentFrontierSize > 0) {
    const dim3 frontierGrid((currentFrontierSize + kBlockSize - 1) /
                            kBlockSize);
    processFrontierKernel<<<frontierGrid, kBlockSize, 0, stream>>>(
        cudaFrontier.ptr(), currentFrontierSize, graph.rowPtr.ptr(),
        graph.colIdx.ptr(), graph.edgeWeight.ptr(), cudaActiveNodes,
        state.bestScore.ptr(), cudaFrontierBestScore.ptr(),
        cudaFrontierBestChild.ptr());
    ACTS_CUDA_CHECK(cudaGetLastError());
    finalizeFrontierKernel<<<frontierGrid, kBlockSize, 0, stream>>>(
        cudaFrontier.ptr(), currentFrontierSize, cudaFrontierBestScore.ptr(),
        cudaFrontierBestChild.ptr(), state.bestScore.ptr(),
        state.bestChild.ptr());
    ACTS_CUDA_CHECK(cudaGetLastError());
    copy.memset(vecmem::ignore_event, cudaNextFrontierSize, 0);
    enqueueParentFrontierKernel<<<frontierGrid, kBlockSize, 0, stream>>>(
        cudaFrontier.ptr(), currentFrontierSize, graph.incomingRowPtr.ptr(),
        graph.incomingColIdx.ptr(), cudaActiveNodes,
        cudaRemainingOutDegree.ptr(), cudaNextFrontier.ptr(),
        cudaNextFrontierSize.ptr());
    ACTS_CUDA_CHECK(cudaGetLastError());
    std::swap(cudaFrontier, cudaNextFrontier);
    std::swap(cudaFrontierSize, cudaNextFrontierSize);
    frontierSizeToHost();
  }

  buildSourceMaskKernel<<<nodeGrid, kBlockSize, 0, stream>>>(
      cudaActiveNodes, cudaInDegree.ptr(), state.bestScore.ptr(),
      state.sourceMask.ptr(), numNodes);
  ACTS_CUDA_CHECK(cudaGetLastError());

  return state;
}

std::pair<std::vector<int>, std::vector<int>> selectAndTracePathsCuda(
    const DpCudaState &dpState, const int *cudaComponentLabels,
    int numComponents, float minRootScore, unsigned char *cudaActiveNodes,
    vecmem::memory_resource &mr, const vecmem::copy &copy,
    cudaStream_t stream) {
  if (numComponents <= 0) {
    return {};
  }

  const std::size_t numNodes = dpState.numNodes;
  vecmem::data::vector_buffer<int> cudaSelectedRoots(numComponents, mr);
  vecmem::data::vector_buffer<float> cudaComponentBestScore(numComponents, mr);
  vecmem::data::vector_buffer<int> cudaSelectedTrackLabels(numNodes, mr);
  vecmem::data::vector_buffer<int> cudaSelectedNodes(numNodes, mr);
  vecmem::data::vector_buffer<int> cudaSelectedCount(1, mr);

  const dim3 componentGrid((numComponents + kBlockSize - 1) / kBlockSize);
  initFloatKernel<<<componentGrid, kBlockSize, 0, stream>>>(
      numComponents, -std::numeric_limits<float>::infinity(),
      cudaComponentBestScore.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());
  copy.memset(vecmem::ignore_event, cudaSelectedRoots, 0xff);
  const dim3 nodeGrid((numNodes + kBlockSize - 1) / kBlockSize);
  selectComponentScoresKernel<<<nodeGrid, kBlockSize, 0, stream>>>(
      numNodes, cudaComponentLabels, dpState.sourceMask.ptr(),
      dpState.bestScore.ptr(), cudaComponentBestScore.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());
  selectRootsKernel<<<nodeGrid, kBlockSize, 0, stream>>>(
      numNodes, cudaComponentLabels, dpState.sourceMask.ptr(),
      dpState.bestScore.ptr(), cudaComponentBestScore.ptr(), minRootScore,
      cudaSelectedRoots.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());
  copy.memset(vecmem::ignore_event, cudaSelectedCount, 0);

  const dim3 pathGrid((numComponents + kBlockSize - 1) / kBlockSize);
  traceSelectedPathsKernel<<<pathGrid, kBlockSize, 0, stream>>>(
      dpState.bestChild.ptr(), cudaSelectedRoots.ptr(),
      cudaSelectedTrackLabels.ptr(), cudaSelectedNodes.ptr(),
      cudaSelectedCount.ptr(), numNodes, numComponents);
  ACTS_CUDA_CHECK(cudaGetLastError());

  int selectedCount = 0;
  copy(cudaSelectedCount, vecmem::data::vector_view<int>(1, &selectedCount),
       vecmem::copy::type::device_to_host)
      ->wait();

  if (selectedCount > 0 && cudaActiveNodes != nullptr) {
    const dim3 selectedGrid((selectedCount + kBlockSize - 1) / kBlockSize);
    deactivateSelectedNodesKernel<<<selectedGrid, kBlockSize, 0, stream>>>(
        selectedCount, cudaSelectedNodes.ptr(), cudaActiveNodes);
    ACTS_CUDA_CHECK(cudaGetLastError());
  }

  std::vector<int> labels(selectedCount);
  std::vector<int> nodes(selectedCount);
  if (selectedCount > 0) {
    copy(vecmem::ignore_event,
         vecmem::data::vector_view<const int>(selectedCount,
                                              cudaSelectedTrackLabels.ptr()),
         vecmem::get_data(labels), vecmem::copy::type::device_to_host);
    copy(vecmem::data::vector_view<const int>(selectedCount,
                                              cudaSelectedNodes.ptr()),
         vecmem::get_data(nodes), vecmem::copy::type::device_to_host)
        ->wait();
  }

  return {std::move(labels), std::move(nodes)};
}

void appendSmallResidualDWalkTracks(
    const DeviceCompactEdges &edges,
    const std::vector<int> &complexSpacePointIds, std::size_t minCandidateSize,
    const std::string &pathMetric, const vecmem::copy &copy,
    std::vector<std::vector<int>> &trackCandidates) {
  if (edges.numEdges == 0) {
    return;
  }

  std::vector<int> src(edges.numEdges);
  std::vector<int> dst(edges.numEdges);
  std::vector<float> score(edges.numEdges);
  copy(vecmem::ignore_event, edges.src, vecmem::get_data(src),
       vecmem::copy::type::device_to_host);
  copy(vecmem::ignore_event, edges.dst, vecmem::get_data(dst),
       vecmem::copy::type::device_to_host);
  copy(edges.score, vecmem::get_data(score), vecmem::copy::type::device_to_host)
      ->wait();

  std::vector<unsigned char> activeEdge(edges.numEdges, 1);
  const float rootScoreCut = minRootScore(pathMetric);
  const bool useLengthMetric = pathMetric == "length";

  while (true) {
    std::vector<std::size_t> currentEdges;
    currentEdges.reserve(edges.numEdges);
    std::vector<unsigned char> activeNode(edges.numNodes, 0);
    for (std::size_t edge = 0; edge < edges.numEdges; ++edge) {
      if (activeEdge.at(edge) == 0) {
        continue;
      }
      currentEdges.push_back(edge);
      activeNode.at(src.at(edge)) = 1;
      activeNode.at(dst.at(edge)) = 1;
    }
    if (currentEdges.empty()) {
      break;
    }

    DisjointSet components(edges.numNodes);
    std::vector<int> inDegree(edges.numNodes, 0);
    std::vector<std::vector<std::pair<int, float>>> adjacency(edges.numNodes);
    for (std::size_t edge : currentEdges) {
      components.unite(src.at(edge), dst.at(edge));
      ++inDegree.at(dst.at(edge));
      adjacency.at(src.at(edge))
          .push_back({dst.at(edge), useLengthMetric ? 1.0F : score.at(edge)});
    }

    std::unordered_map<int, int> componentMap;
    std::vector<int> componentLabel(edges.numNodes, -1);
    int numComponents = 0;
    for (std::size_t node = 0; node < edges.numNodes; ++node) {
      if (activeNode.at(node) == 0) {
        continue;
      }
      auto [it, inserted] = componentMap.emplace(
          components.find(static_cast<int>(node)), numComponents);
      if (inserted) {
        ++numComponents;
      }
      componentLabel.at(node) = it->second;
    }

    std::vector<float> bestScore(edges.numNodes, 0.0F);
    std::vector<int> bestChild(edges.numNodes, -1);
    std::vector<unsigned char> visitState(edges.numNodes, 0);
    std::function<float(int)> solve = [&](int node) -> float {
      if (visitState.at(node) == 2) {
        return bestScore.at(node);
      }
      if (visitState.at(node) == 1) {
        return 0.0F;
      }
      visitState.at(node) = 1;
      float bestValue = 0.0F;
      int bestNext = -1;
      for (auto [child, weight] : adjacency.at(node)) {
        if (activeNode.at(child) == 0) {
          continue;
        }
        float candidate = weight + solve(child);
        if (candidate > bestValue) {
          bestValue = candidate;
          bestNext = child;
        }
      }
      bestScore.at(node) = bestValue;
      bestChild.at(node) = bestNext;
      visitState.at(node) = 2;
      return bestValue;
    };

    std::vector<float> componentBest(numComponents,
                                     -std::numeric_limits<float>::infinity());
    std::vector<int> componentRoot(numComponents, -1);
    for (std::size_t node = 0; node < edges.numNodes; ++node) {
      if (activeNode.at(node) == 0 || inDegree.at(node) != 0) {
        continue;
      }
      float value = solve(static_cast<int>(node));
      int component = componentLabel.at(node);
      if (component >= 0 && value > rootScoreCut &&
          value > componentBest.at(component)) {
        componentBest.at(component) = value;
        componentRoot.at(component) = static_cast<int>(node);
      }
    }

    std::vector<unsigned char> selectedNode(edges.numNodes, 0);
    bool selectedAny = false;
    for (int root : componentRoot) {
      if (root < 0) {
        continue;
      }
      std::vector<int> path;
      int node = root;
      std::size_t guard = 0;
      while (node >= 0 && guard < edges.numNodes &&
             selectedNode.at(node) == 0) {
        path.push_back(node);
        selectedNode.at(node) = 1;
        selectedAny = true;
        node = bestChild.at(node);
        ++guard;
      }
      if (path.size() < minCandidateSize) {
        continue;
      }
      std::vector<int> track;
      track.reserve(path.size());
      for (int pathNode : path) {
        track.push_back(complexSpacePointIds.at(pathNode));
      }
      trackCandidates.push_back(std::move(track));
    }

    if (!selectedAny) {
      break;
    }
    for (std::size_t edge = 0; edge < edges.numEdges; ++edge) {
      if (activeEdge.at(edge) != 0 && (selectedNode.at(src.at(edge)) != 0 ||
                                       selectedNode.at(dst.at(edge)) != 0)) {
        activeEdge.at(edge) = 0;
      }
    }
  }
}

}  // namespace

namespace ActsPlugins {

std::vector<std::vector<int>> DWalkTrackBuilding::operator()(
    PipelineTensors tensors, std::vector<int> &spacePointIds,
    const ExecutionContext &execContext) {
  ACTS_VERBOSE("Start CUDA D-WALK track building");

  if (!tensors.edgeScores.has_value()) {
    throw std::runtime_error("DWalkTrackBuilding expects edge scores");
  }
  if (!(tensors.edgeIndex.device().isCuda() &&
        tensors.edgeScores->device().isCuda() &&
        tensors.nodeFeatures.device().isCuda())) {
    throw std::runtime_error(
        "DWalkTrackBuilding expects tensors to be on CUDA");
  }
  if (m_cfg.pathMetric != "score_weighted_length" &&
      m_cfg.pathMetric != "length") {
    throw std::invalid_argument(
        "DWalkTrackBuilding pathMetric must be 'score_weighted_length' or "
        "'length'");
  }

  assert(tensors.edgeIndex.shape().at(0) == 2);
  assert(tensors.edgeIndex.shape().at(1) == tensors.edgeScores->shape().at(0));

  const auto numNodes = tensors.nodeFeatures.shape().at(0);
  const auto numFeatures = tensors.nodeFeatures.shape().at(1);
  const auto numEdges = tensors.edgeIndex.shape().at(1);
  if (m_cfg.radialFeatureIndex >= numFeatures) {
    throw std::out_of_range("DWalkTrackBuilding radialFeatureIndex is invalid");
  }
  if (numNodes > spacePointIds.size()) {
    throw std::runtime_error(
        "DWalkTrackBuilding received more graph nodes than space point IDs");
  }
  if (numEdges == 0 || numNodes < m_cfg.minCandidateSize) {
    return {};
  }

  auto stream = detail::getCudaStream(execContext);
  assert(execContext.memoryResource != nullptr);
  assert(execContext.copy != nullptr);
  vecmem::memory_resource &mr = *execContext.memoryResource;
  const vecmem::copy &copy = *execContext.copy;
  std::vector<int> initialLabels;
  DeviceOrientedEdges deviceGraph;
  vecmem::data::vector_buffer<int> cudaInitialLabels;
  int initialNumComponents = 0;
  auto edges = createOrientedEdgesCuda(
      tensors.edgeIndex, *tensors.edgeScores, tensors.nodeFeatures,
      m_cfg.radialFeatureIndex, mr, copy, stream, deviceGraph,
      &cudaInitialLabels, &initialNumComponents, &initialLabels);
  if (edges.empty()) {
    return {};
  }

  auto [cudaSimpleNodeMask, cudaComplexNodeMask] =
      classifyInitialComponentsCuda(
          deviceGraph, cudaInitialLabels.ptr(), initialNumComponents,
          static_cast<int>(m_cfg.minCandidateSize), mr, copy, stream);

  std::vector<unsigned char> simpleNodeMask(numNodes, 0);
  std::vector<unsigned char> complexNodeMask(numNodes, 0);
  copy(vecmem::ignore_event, cudaSimpleNodeMask,
       vecmem::get_data(simpleNodeMask), vecmem::copy::type::device_to_host);
  copy(cudaComplexNodeMask, vecmem::get_data(complexNodeMask),
       vecmem::copy::type::device_to_host)
      ->wait();

  std::vector<int> inDegree(numNodes, 0);
  std::vector<int> outDegree(numNodes, 0);
  std::vector<int> nextNode(numNodes, -1);
  for (const auto &edge : edges) {
    ++outDegree.at(edge.src);
    ++inDegree.at(edge.dst);
    nextNode.at(edge.src) = edge.dst;
  }

  std::unordered_map<int, std::vector<int>> componentNodes;
  for (std::size_t node = 0; node < numNodes; ++node) {
    if (simpleNodeMask.at(node) != 0) {
      const int label = initialLabels.at(node);
      componentNodes[label].push_back(static_cast<int>(node));
    }
  }
  std::vector<std::vector<int>> trackCandidates;
  for (const auto &[component, nodes] : componentNodes) {
    auto orderedNodes = orderedSimpleComponentNodes(
        nodes, component, initialLabels, inDegree, nextNode);
    std::vector<int> track;
    track.reserve(orderedNodes.size());
    for (int node : orderedNodes) {
      track.push_back(spacePointIds.at(node));
    }
    trackCandidates.push_back(std::move(track));
  }

  std::vector<int> originalToComplex(numNodes, -1);
  std::vector<int> complexSpacePointIds;
  for (std::size_t node = 0; node < numNodes; ++node) {
    if (complexNodeMask.at(node) != 0) {
      originalToComplex.at(node) =
          static_cast<int>(complexSpacePointIds.size());
      complexSpacePointIds.push_back(spacePointIds.at(node));
    }
  }
  const std::size_t numComplexNodes = complexSpacePointIds.size();
  ACTS_DEBUG("CUDA D-WALK complex nodes: " << numComplexNodes);

  if (numComplexNodes == 0) {
    ACTS_DEBUG("CUDA D-WALK found " << trackCandidates.size()
                                    << " track candidates");
    return trackCandidates;
  }

  vecmem::data::vector_buffer<int> cudaOriginalToComplex(numNodes, mr);
  copy(vecmem::ignore_event, vecmem::get_data(originalToComplex),
       cudaOriginalToComplex, vecmem::copy::type::host_to_device);

  auto complexEdges =
      maxAddCompactDeviceEdgesCuda(deviceGraph, cudaComplexNodeMask.ptr(),
                                   m_cfg.thMin, m_cfg.thAdd, mr, stream);
  deviceGraph = {};
  if (complexEdges.numEdges != 0) {
    const dim3 remapGrid((complexEdges.numEdges + kBlockSize - 1) / kBlockSize);
    remapEdgesKernel<<<remapGrid, kBlockSize, 0, stream>>>(
        complexEdges.numEdges, complexEdges.src.ptr(), complexEdges.dst.ptr(),
        cudaOriginalToComplex.ptr());
    ACTS_CUDA_CHECK(cudaGetLastError());
    complexEdges.numNodes = numComplexNodes;
  }
  cudaInitialLabels = {};
  cudaSimpleNodeMask = {};
  cudaComplexNodeMask = {};
  cudaOriginalToComplex = {};
  ACTS_DEBUG("CUDA D-WALK initial complex edges: " << complexEdges.numEdges);

  vecmem::data::vector_buffer<unsigned char> cudaComplexActiveNodes(
      numComplexNodes, mr);
  copy.memset(vecmem::ignore_event, cudaComplexActiveNodes, 1);

  int iteration = 0;
  while (complexEdges.numEdges != 0) {
    if (complexEdges.numEdges <= kSmallResidualEdgeThreshold) {
      appendSmallResidualDWalkTracks(complexEdges, complexSpacePointIds,
                                     m_cfg.minCandidateSize, m_cfg.pathMetric,
                                     copy, trackCandidates);
      break;
    }

    ++iteration;
    vecmem::data::vector_buffer<int> cudaCurrentLabels(numComplexNodes, mr);
    int currentNumComponents = ActsPlugins::detail::connectedComponentsCuda(
        complexEdges.numEdges, complexEdges.src.ptr(), complexEdges.dst.ptr(),
        numComplexNodes, cudaCurrentLabels.ptr(), mr, copy, stream, false);
    ACTS_DEBUG("CUDA D-WALK iteration "
               << iteration << ": components=" << currentNumComponents
               << ", edges=" << complexEdges.numEdges);
    if (currentNumComponents == 0) {
      break;
    }

    auto csrGraph =
        buildCsrGraphCuda(complexEdges, m_cfg.pathMetric, mr, copy, stream);
    auto dpState = runDpOnCsrCuda(csrGraph, cudaComplexActiveNodes.ptr(), mr,
                                  copy, stream);
    csrGraph = {};

    auto [selectedTrackLabels, selectedNodes] = selectAndTracePathsCuda(
        dpState, cudaCurrentLabels.ptr(), currentNumComponents,
        minRootScore(m_cfg.pathMetric), cudaComplexActiveNodes.ptr(), mr, copy,
        stream);
    dpState = {};
    cudaCurrentLabels = {};
    if (selectedNodes.empty()) {
      break;
    }

    std::vector<std::vector<int>> paths(currentNumComponents);
    for (std::size_t selected = 0; selected < selectedNodes.size();
         ++selected) {
      int label = selectedTrackLabels.at(selected);
      int node = selectedNodes.at(selected);
      if (label < 0 || label >= static_cast<int>(paths.size()) || node < 0 ||
          node >= static_cast<int>(numComplexNodes)) {
        continue;
      }
      paths.at(label).push_back(node);
    }

    for (const auto &path : paths) {
      if (path.size() < m_cfg.minCandidateSize) {
        continue;
      }
      std::vector<int> track;
      track.reserve(path.size());
      for (int node : path) {
        track.push_back(complexSpacePointIds.at(node));
      }
      trackCandidates.push_back(std::move(track));
    }

    auto updatedEdges = compactActiveEdgesCuda(
        complexEdges, cudaComplexActiveNodes.ptr(), mr, stream);
    complexEdges = std::move(updatedEdges);
  }

  ACTS_DEBUG("CUDA D-WALK found " << trackCandidates.size()
                                  << " track candidates");
  return trackCandidates;
}

}  // namespace ActsPlugins
