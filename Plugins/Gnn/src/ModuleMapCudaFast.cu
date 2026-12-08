// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// This file is not compiled on its own: it is included at the end of
// ModuleMapCuda.cu, because the ModuleMapGraph headers define non-inline
// functions and kernels and can only be included in one translation unit
// (see also EdgeLayerConnector.cu).

#include "ActsPlugins/Gnn/ModuleMapCudaFast.hpp"
#include "ActsPlugins/Gnn/detail/CudaUtils.cuh"
#include "ActsPlugins/Gnn/detail/CudaUtils.hpp"

#include <algorithm>
#include <cassert>
#include <chrono>
#include <cstddef>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <MMG/CUDA_module_map_doublet>
#include <MMG/CUDA_module_map_triplet>
#include <cub/device/device_scan.cuh>
#include <thrust/iterator/transform_iterator.h>
#include <vecmem/containers/data/vector_buffer.hpp>
#include <vecmem/containers/data/vector_view.hpp>
#include <vecmem/memory/cuda/device_memory_resource.hpp>
#include <vecmem/utils/copy.hpp>
#include <vecmem/utils/cuda/copy.hpp>

#include "CudaStream.hpp"
#include "ModuleMapCudaFastKernels.cuh"

// The double-precision reference arithmetic in ModuleMapCudaFastKernels.cuh
// matches
// the module map's data_type2
static_assert(std::is_same_v<data_type2, double>);

// Host helpers of ModuleMapCudaFast. Not an anonymous namespace: this file
// shares its translation unit with ModuleMapCuda.cu, which has helpers with
// the same names.
namespace ActsPlugins::detail::moduleMapFast {

template <typename T>
struct CUDA_hit_data {
  T *m_cuda_x;
  T *m_cuda_y;
  T *m_cuda_R;
  T *m_cuda_phi;
  T *m_cuda_z;
  T *m_cuda_eta;

  T *cuda_x() { return m_cuda_x; }
  T *cuda_y() { return m_cuda_y; }
  T *cuda_z() { return m_cuda_z; }
  T *cuda_R() { return m_cuda_R; }
  T *cuda_phi() { return m_cuda_phi; }
  T *cuda_eta() { return m_cuda_eta; }
};

struct CastBoolToInt {
  int __host__ __device__ operator()(bool b) const {
    return static_cast<int>(b);
  }
};

/// Uninitialised device buffer with n elements. The memory resource of the
/// execution context is stream-ordered, so neither the allocation nor the
/// release synchronizes.
template <typename T>
vecmem::data::vector_buffer<T> makeDeviceBuffer(std::size_t n,
                                                vecmem::memory_resource &mr) {
  return vecmem::data::vector_buffer<T>(static_cast<unsigned int>(n), mr);
}

/// Starts the copy of one int from device to host. Wait on the returned event
/// before reading the value. Copies issued together on the stream are waited
/// for with a single synchronization.
vecmem::copy::event_type copyToHost(const int *devicePtr, int &hostValue,
                                    const vecmem::copy &copy) {
  return copy(vecmem::data::vector_view<const int>(1u, devicePtr),
              vecmem::data::vector_view<int>(1u, &hostValue),
              vecmem::copy::type::device_to_host);
}

/// Exclusive prefix sum with CUB. Unlike thrust with the default policy, this
/// takes its scratch memory from the given (stream-ordered) memory resource
/// and does not synchronize the stream. In-place operation (in == out) is
/// supported.
template <typename InputIt, typename OutputIt>
void exclusiveSum(InputIt in, OutputIt out, std::size_t n,
                  vecmem::memory_resource &mr, cudaStream_t stream) {
  std::size_t tmpBytes = 0;
  ACTS_CUDA_CHECK(
      cub::DeviceScan::ExclusiveSum(nullptr, tmpBytes, in, out, n, stream));
  // A null scratch pointer would make CUB only query the size again
  auto tmp =
      makeDeviceBuffer<unsigned char>(std::max<std::size_t>(tmpBytes, 1), mr);
  ACTS_CUDA_CHECK(
      cub::DeviceScan::ExclusiveSum(tmp.ptr(), tmpBytes, in, out, n, stream));
}

template <typename T>
std::string debugPrintEdges(std::size_t nbEdges, const T *cudaSrc,
                            const T *cudaDst, const vecmem::copy &copy) {
  std::stringstream ss;
  if (nbEdges == 0) {
    return "zero edges remained";
  }
  nbEdges = std::min(10ul, nbEdges);
  std::vector<T> src(nbEdges), dst(nbEdges);
  const auto n = static_cast<unsigned int>(nbEdges);
  copy(vecmem::data::vector_view<const T>(n, cudaSrc), vecmem::get_data(src),
       vecmem::copy::type::device_to_host)
      ->wait();
  copy(vecmem::data::vector_view<const T>(n, cudaDst), vecmem::get_data(dst),
       vecmem::copy::type::device_to_host)
      ->wait();
  for (std::size_t i = 0; i < nbEdges; ++i) {
    ss << src.at(i) << " ";
  }
  ss << "\n";
  for (std::size_t i = 0; i < nbEdges; ++i) {
    ss << dst.at(i) << " ";
  }
  return ss.str();
}

}  // namespace ActsPlugins::detail::moduleMapFast

using namespace Acts;

namespace ActsPlugins {

using namespace detail::moduleMapFast;

class ModuleMapCudaFast::Impl {
 public:
  std::unique_ptr<CUDA_module_map_doublet<float>> cudaModuleMapDoublet;
  std::unique_ptr<CUDA_module_map_triplet<float>> cudaModuleMapTriplet;

  /// Memory of the module map lookup table
  vecmem::cuda::device_memory_resource moduleMapMemory;
  vecmem::data::vector_buffer<std::uint64_t> cudaModuleMapKeys;
  vecmem::data::vector_buffer<int> cudaModuleMapVals;
  std::size_t cudaModuleMapSize{};

  /// Returns the [2, nEdges] edge index and the [nEdges, 6] edge features
  std::pair<Tensor<std::int64_t>, Tensor<float>> makeEdges(
      CUDA_hit_data<float> cuda_TThits, int *cuda_hit_indice,
      const float *cudaNodeFeatures, std::size_t nNodeFeatures,
      const ExecutionContext &execContext, const ModuleMapCudaFast::Config &cfg,
      const Logger &logger) const;
};

ModuleMapCudaFast::ModuleMapCudaFast(const Config &cfg,
                                     std::unique_ptr<const Logger> logger_)
    : m_impl(std::make_unique<Impl>()),
      m_cfg(cfg),
      m_logger(std::move(logger_)) {
  if (m_cfg.gpuBlocks <= 0 || m_cfg.gpuBlocks > detail::kMaxBlockSize) {
    throw std::invalid_argument(
        "ModuleMapCudaFast: gpuBlocks (threads per block) must be in [1, " +
        std::to_string(detail::kMaxBlockSize) + "], got " +
        std::to_string(m_cfg.gpuBlocks));
  }

  module_map_triplet<float> moduleMapCpu;
  moduleMapCpu.read_TTree(cfg.moduleMapPath.c_str());
  if (!moduleMapCpu) {
    throw std::runtime_error("Cannot retrieve ModuleMap from " +
                             cfg.moduleMapPath);
  }

  ACTS_DEBUG("ModuleMap GPU block dim: " << m_cfg.gpuBlocks);

  if (m_cfg.retainMemPool) {
    // By default the stream-ordered memory pool returns all free memory to the
    // system at every synchronization, so each cudaMallocAsync after a sync
    // becomes a real allocation. Keep the memory in the pool instead.
    cudaMemPool_t memPool{};
    ACTS_CUDA_CHECK(cudaDeviceGetDefaultMemPool(&memPool, m_cfg.gpuDevice));
    std::uint64_t threshold = std::numeric_limits<std::uint64_t>::max();
    ACTS_CUDA_CHECK(cudaMemPoolSetAttribute(
        memPool, cudaMemPoolAttrReleaseThreshold, &threshold));
  }

  m_impl->cudaModuleMapDoublet =
      std::make_unique<CUDA_module_map_doublet<float>>(moduleMapCpu);
  m_impl->cudaModuleMapDoublet->HostToDevice();
  m_impl->cudaModuleMapTriplet =
      std::make_unique<CUDA_module_map_triplet<float>>(moduleMapCpu);
  m_impl->cudaModuleMapTriplet->HostToDevice();

  ACTS_DEBUG("# of modules = " << moduleMapCpu.module_map().size());

  // check if we actually have a module map
  std::map<std::uint64_t, int> test;

  std::vector<std::uint64_t> keys;
  keys.reserve(m_impl->cudaModuleMapDoublet->module_map().size());
  std::vector<int> vals;
  vals.reserve(m_impl->cudaModuleMapDoublet->module_map().size());

  for (auto [key, value] : m_impl->cudaModuleMapDoublet->module_map()) {
    auto [it, success] = test.insert({key, value});
    if (!success) {
      throw std::runtime_error("Duplicate key in module map");
    }
    keys.push_back(key);
    vals.push_back(value);
  }

  // copy module map to device
  m_impl->cudaModuleMapSize = m_impl->cudaModuleMapDoublet->module_map().size();
  const auto size = static_cast<vecmem::data::vector_buffer<int>::size_type>(
      m_impl->cudaModuleMapSize);
  m_impl->cudaModuleMapKeys =
      vecmem::data::vector_buffer<std::uint64_t>(size, m_impl->moduleMapMemory);
  m_impl->cudaModuleMapVals =
      vecmem::data::vector_buffer<int>(size, m_impl->moduleMapMemory);
  vecmem::cuda::copy copy;
  copy.setup(m_impl->cudaModuleMapKeys)->ignore();
  copy.setup(m_impl->cudaModuleMapVals)->ignore();
  copy(vecmem::get_data(keys), m_impl->cudaModuleMapKeys,
       vecmem::copy::type::host_to_device)
      ->wait();
  copy(vecmem::get_data(vals), m_impl->cudaModuleMapVals,
       vecmem::copy::type::host_to_device)
      ->wait();
}

ModuleMapCudaFast::~ModuleMapCudaFast() = default;

PipelineTensors ModuleMapCudaFast::operator()(
    std::vector<float> &inputValues, std::size_t numNodes,
    const std::vector<std::uint64_t> &moduleIds,
    const ExecutionContext &execContext) {
  auto t0 = std::chrono::high_resolution_clock::now();
  assert(execContext.device.isCuda());

  if (moduleIds.empty()) {
    throw NoEdgesError{};
  }

  const auto nHits = moduleIds.size();
  assert(inputValues.size() % moduleIds.size() == 0);
  const auto nFeatures = inputValues.size() / moduleIds.size();
  auto &features = inputValues;

  const dim3 blockDim = m_cfg.gpuBlocks;
  const dim3 gridDimHits = (nHits + blockDim.x - 1) / blockDim.x;
  ACTS_VERBOSE("gridDimHits: " << gridDimHits.x
                               << ", blockDim: " << blockDim.x);

  assert(execContext.memoryResource != nullptr);
  assert(execContext.copy != nullptr);
  vecmem::memory_resource &mr = *execContext.memoryResource;
  const vecmem::copy &copy = *execContext.copy;
  const cudaStream_t stream = detail::getCudaStream(execContext);
  ACTS_DEBUG("Got stream " << stream);

  /////////////////////////
  // Prepare input data
  ////////////////////////

  // Full node features to device

  auto nodeFeatures = Tensor<float>::Create({nHits, nFeatures}, execContext);
  float *cudaNodeFeaturePtr = nodeFeatures.data();
  copy(vecmem::get_data(features),
       vecmem::data::vector_view<float>(
           static_cast<unsigned int>(features.size()), cudaNodeFeaturePtr),
       vecmem::copy::type::host_to_device)
      ->ignore();

  // Module IDs to device
  auto cudaModuleIds = makeDeviceBuffer<std::uint64_t>(nHits, mr);
  copy(vecmem::get_data(moduleIds), cudaModuleIds,
       vecmem::copy::type::host_to_device)
      ->ignore();

  // Allocate memory for transposed node features that are needed for the
  // module map kernels in one block
  auto cudaNodeFeaturesTransposed = makeDeviceBuffer<float>(6 * nHits, mr);

  CUDA_hit_data<float> inputData{};
  inputData.m_cuda_R = cudaNodeFeaturesTransposed.ptr() + 0 * nHits;
  inputData.m_cuda_phi = cudaNodeFeaturesTransposed.ptr() + 1 * nHits;
  inputData.m_cuda_z = cudaNodeFeaturesTransposed.ptr() + 2 * nHits;
  inputData.m_cuda_x = cudaNodeFeaturesTransposed.ptr() + 3 * nHits;
  inputData.m_cuda_y = cudaNodeFeaturesTransposed.ptr() + 4 * nHits;
  inputData.m_cuda_eta = cudaNodeFeaturesTransposed.ptr() + 5 * nHits;

  // Allocate helper nb hits memory
  auto cudaNbHits = makeDeviceBuffer<int>(m_impl->cudaModuleMapSize + 1, mr);
  copy.memset(cudaNbHits, 0)->ignore();

  detail::preprocessHitFeatures<<<gridDimHits, blockDim, 0, stream>>>(
      nHits, nFeatures, cudaNodeFeaturePtr, inputData.cuda_R(),
      inputData.cuda_phi(), inputData.cuda_z(), inputData.cuda_eta(),
      inputData.cuda_x(), inputData.cuda_y(), m_cfg.rScale, m_cfg.phiScale,
      m_cfg.zScale);
  ACTS_CUDA_CHECK(cudaGetLastError());

  detail::mapModuleIdsToNbHits<<<gridDimHits, blockDim, 0, stream>>>(
      cudaNbHits.ptr(), nHits, cudaModuleIds.ptr(), m_impl->cudaModuleMapSize,
      m_impl->cudaModuleMapKeys.ptr(), m_impl->cudaModuleMapVals.ptr());
  ACTS_CUDA_CHECK(cudaGetLastError());

  exclusiveSum(cudaNbHits.ptr(), cudaNbHits.ptr(),
               m_impl->cudaModuleMapSize + 1, mr, stream);
  int *cudaHitIndice = cudaNbHits.ptr();

  ///////////////////////////////////
  // Perform module map inference
  ////////////////////////////////////

  if (m_cfg.syncForStepTimings) {
    ACTS_CUDA_CHECK(cudaStreamSynchronize(stream));
  }
  auto t1 = std::chrono::high_resolution_clock::now();

  // Builds the edges, and in its final pass writes the edge index and edge
  // features directly
  auto [edgeIndex, edgeFeatures] =
      m_impl->makeEdges(inputData, cudaHitIndice, cudaNodeFeaturePtr, nFeatures,
                        execContext, m_cfg, logger());
  ACTS_CUDA_CHECK(cudaGetLastError());
  if (m_cfg.syncForStepTimings) {
    ACTS_CUDA_CHECK(cudaStreamSynchronize(stream));
  }

  auto t2 = std::chrono::high_resolution_clock::now();

  auto ms = [](auto a, auto b) {
    return std::chrono::duration<double, std::milli>(b - a).count();
  };
  ACTS_DEBUG("Preparation: " << ms(t0, t1));
  ACTS_DEBUG("Inference + postprocessing: " << ms(t1, t2));

  return {std::move(nodeFeatures),
          std::move(edgeIndex),
          std::move(edgeFeatures),
          {}};
}

std::pair<Tensor<std::int64_t>, Tensor<float>>
ModuleMapCudaFast::Impl::makeEdges(CUDA_hit_data<float> cuda_TThits,
                                   int *cuda_hit_indice,
                                   const float *cudaNodeFeatures,
                                   std::size_t nNodeFeatures,
                                   const ExecutionContext &execContext,
                                   const ModuleMapCudaFast::Config &cfg,
                                   const Logger &logger) const {
  vecmem::memory_resource &mr = *execContext.memoryResource;
  const vecmem::copy &copy = *execContext.copy;
  const cudaStream_t stream = detail::getCudaStream(execContext);

  const dim3 block_dim = cfg.gpuBlocks;
  auto gridFor = [&](std::size_t nThreads) {
    return dim3(
        static_cast<unsigned int>((nThreads + block_dim.x - 1) / block_dim.x));
  };

  // ---------------------------------------------
  // count source hits per module doublet (sync 1)
  // ---------------------------------------------
  const int nb_doublets = cudaModuleMapDoublet->size();
  ACTS_DEBUG("nb doublets " << nb_doublets);

  auto cuda_nb_src_hits_per_doublet =
      makeDeviceBuffer<int>(nb_doublets + 1, mr);

  detail::
      countSourceHitsPerDoublet<<<gridFor(nb_doublets), block_dim, 0, stream>>>(
          cuda_nb_src_hits_per_doublet.ptr(),
          cudaModuleMapDoublet->cuda_module1(), cuda_hit_indice, nb_doublets);
  ACTS_CUDA_CHECK(cudaGetLastError());

  exclusiveSum(cuda_nb_src_hits_per_doublet.ptr(),
               cuda_nb_src_hits_per_doublet.ptr(), nb_doublets + 1, mr, stream);

  int sum_nb_src_hits_per_doublet{};
  copyToHost(cuda_nb_src_hits_per_doublet.ptr() + nb_doublets,
             sum_nb_src_hits_per_doublet, copy)
      ->wait();
  ACTS_DEBUG("sum_nb_hits_per_doublet: " << sum_nb_src_hits_per_doublet);

  if (sum_nb_src_hits_per_doublet == 0) {
    throw NoEdgesError{};
  }

  // ------------------------------------------------------------
  // count doublet edges and triplet work items together (sync 2)
  // ------------------------------------------------------------
  auto cuda_src_work_to_doublet =
      makeDeviceBuffer<int>(sum_nb_src_hits_per_doublet, mr);
  constexpr int kThreadsPerDoublet = 32;
  detail::buildWorkToItem<kThreadsPerDoublet>
      <<<gridFor(static_cast<std::size_t>(nb_doublets) * kThreadsPerDoublet),
         block_dim, 0, stream>>>(cuda_src_work_to_doublet.ptr(),
                                 cuda_nb_src_hits_per_doublet.ptr(),
                                 nb_doublets);
  ACTS_CUDA_CHECK(cudaGetLastError());

  auto cuda_edge_sum_per_src_hit =
      makeDeviceBuffer<int>(sum_nb_src_hits_per_doublet + 1, mr);
  // Accepted hit pairs per source hit, filled by the count pass and reused by
  // the build pass
  auto cuda_pair_masks =
      makeDeviceBuffer<std::uint64_t>(sum_nb_src_hits_per_doublet, mr);
  detail::countDoubletEdges<float>
      <<<gridFor(sum_nb_src_hits_per_doublet), block_dim, 0, stream>>>(
          cuda_edge_sum_per_src_hit.ptr(), cuda_pair_masks.ptr(),
          cuda_src_work_to_doublet.ptr(), cuda_nb_src_hits_per_doublet.ptr(),
          cudaModuleMapDoublet->cuda_module1(),
          cudaModuleMapDoublet->cuda_module2(), cuda_TThits.cuda_R(),
          cuda_TThits.cuda_z(), cuda_TThits.cuda_eta(), cuda_TThits.cuda_phi(),
          cudaModuleMapDoublet->cuda_z0_min(),
          cudaModuleMapDoublet->cuda_deta_min(),
          cudaModuleMapDoublet->cuda_phi_slope_min(),
          cudaModuleMapDoublet->cuda_dphi_min(),
          cudaModuleMapDoublet->cuda_z0_max(),
          cudaModuleMapDoublet->cuda_deta_max(),
          cudaModuleMapDoublet->cuda_phi_slope_max(),
          cudaModuleMapDoublet->cuda_dphi_max(), cuda_hit_indice, detail::g_pi,
          cfg.epsilon, sum_nb_src_hits_per_doublet);
  ACTS_CUDA_CHECK(cudaGetLastError());

  exclusiveSum(cuda_edge_sum_per_src_hit.ptr(), cuda_edge_sum_per_src_hit.ptr(),
               sum_nb_src_hits_per_doublet + 1, mr, stream);

  auto cuda_active_src_flags =
      makeDeviceBuffer<int>(sum_nb_src_hits_per_doublet + 1, mr);
  auto cuda_active_src_offsets =
      makeDeviceBuffer<int>(sum_nb_src_hits_per_doublet + 1, mr);
  detail::markActiveSrcWork<<<gridFor(sum_nb_src_hits_per_doublet), block_dim,
                              0, stream>>>(cuda_active_src_flags.ptr(),
                                           cuda_edge_sum_per_src_hit.ptr(),
                                           sum_nb_src_hits_per_doublet);
  ACTS_CUDA_CHECK(cudaGetLastError());
  exclusiveSum(cuda_active_src_flags.ptr(), cuda_active_src_offsets.ptr(),
               sum_nb_src_hits_per_doublet + 1, mr, stream);

  // Edge offsets per module doublet. These only depend on the edge counts, so
  // the triplet work can be counted before the doublet edges are built.
  auto cuda_edge_sum = makeDeviceBuffer<int>(nb_doublets + 1, mr);
  detail::doubletEdgeSum<<<gridFor(nb_doublets + 1), block_dim, 0, stream>>>(
      cuda_edge_sum.ptr(), cuda_nb_src_hits_per_doublet.ptr(),
      cuda_edge_sum_per_src_hit.ptr(), nb_doublets);
  ACTS_CUDA_CHECK(cudaGetLastError());

  const int nb_triplets = cudaModuleMapTriplet->size();
  auto cuda_src_hits_per_triplet = makeDeviceBuffer<int>(nb_triplets + 1, mr);
  detail::countTripletHits<<<gridFor(nb_triplets), block_dim, 0, stream>>>(
      cuda_src_hits_per_triplet.ptr(),
      cudaModuleMapTriplet->cuda_module12_map(),
      cudaModuleMapTriplet->cuda_module23_map(), cuda_edge_sum.ptr(),
      nb_triplets);
  ACTS_CUDA_CHECK(cudaGetLastError());

  exclusiveSum(cuda_src_hits_per_triplet.ptr(), cuda_src_hits_per_triplet.ptr(),
               nb_triplets + 1, mr, stream);

  int nb_doublet_edges{};
  int nb_active_src{};
  int nb_src_hits_per_triplet_sum{};
  {
    auto doubletEdgesCopied = copyToHost(
        cuda_edge_sum_per_src_hit.ptr() + sum_nb_src_hits_per_doublet,
        nb_doublet_edges, copy);
    auto activeSrcCopied =
        copyToHost(cuda_active_src_offsets.ptr() + sum_nb_src_hits_per_doublet,
                   nb_active_src, copy);
    auto tripletHitsCopied =
        copyToHost(cuda_src_hits_per_triplet.ptr() + nb_triplets,
                   nb_src_hits_per_triplet_sum, copy);
    doubletEdgesCopied->wait();
    activeSrcCopied->wait();
    tripletHitsCopied->wait();
  }
  ACTS_DEBUG("nb_doublet_edges: " << nb_doublet_edges);
  ACTS_DEBUG("nb_active_src: " << nb_active_src);
  ACTS_DEBUG("nb_src_hits_per_triplet_sum: " << nb_src_hits_per_triplet_sum);

  if (nb_doublet_edges == 0 || nb_src_hits_per_triplet_sum == 0) {
    throw NoEdgesError{};
  }

  // ------------------
  // build doublet edges
  // ------------------
  ACTS_DEBUG("Allocate " << (2ul * nb_doublet_edges * sizeof(int)) * 1.0e-6
                         << " MB for edges");
  auto cuda_reduced_M1_hits = makeDeviceBuffer<int>(nb_doublet_edges, mr);
  auto cuda_reduced_M2_hits = makeDeviceBuffer<int>(nb_doublet_edges, mr);

  // nb_doublet_edges > 0 implies nb_active_src > 0
  auto cuda_active_src_work = makeDeviceBuffer<int>(nb_active_src, mr);
  detail::compactActiveDoublets<<<gridFor(sum_nb_src_hits_per_doublet),
                                  block_dim, 0, stream>>>(
      cuda_active_src_work.ptr(), cuda_active_src_flags.ptr(),
      cuda_active_src_offsets.ptr(), sum_nb_src_hits_per_doublet);
  ACTS_CUDA_CHECK(cudaGetLastError());

  detail::buildDoubletEdgesActive<float>
      <<<gridFor(nb_active_src), block_dim, 0, stream>>>(
          cuda_reduced_M1_hits.ptr(), cuda_reduced_M2_hits.ptr(), nb_active_src,
          cuda_pair_masks.ptr(), cuda_active_src_work.ptr(),
          cuda_src_work_to_doublet.ptr(), cuda_nb_src_hits_per_doublet.ptr(),
          cuda_hit_indice, cuda_edge_sum_per_src_hit.ptr(),
          cudaModuleMapDoublet->cuda_module1(),
          cudaModuleMapDoublet->cuda_module2(), cuda_TThits.cuda_R(),
          cuda_TThits.cuda_z(), cuda_TThits.cuda_eta(), cuda_TThits.cuda_phi(),
          cudaModuleMapDoublet->cuda_z0_min(),
          cudaModuleMapDoublet->cuda_deta_min(),
          cudaModuleMapDoublet->cuda_phi_slope_min(),
          cudaModuleMapDoublet->cuda_dphi_min(),
          cudaModuleMapDoublet->cuda_z0_max(),
          cudaModuleMapDoublet->cuda_deta_max(),
          cudaModuleMapDoublet->cuda_phi_slope_max(),
          cudaModuleMapDoublet->cuda_dphi_max(), detail::g_pi, cfg.epsilon);
  ACTS_CUDA_CHECK(cudaGetLastError());

  ACTS_VERBOSE("First 10 doublet edges:\n"
               << debugPrintEdges(nb_doublet_edges, cuda_reduced_M1_hits.ptr(),
                                  cuda_reduced_M2_hits.ptr(), copy));

  // -----------------------------
  // build doublets geometric cuts
  // -----------------------------
  auto cuda_geo = makeDeviceBuffer<float4>(nb_doublet_edges, mr);
  auto cuda_edge_slope = makeDeviceBuffer<float4>(nb_doublet_edges, mr);

  detail::hitsGeometricCutsPacked<<<gridFor(nb_doublet_edges), block_dim, 0,
                                    stream>>>(
      cuda_geo.ptr(), cuda_edge_slope.ptr(), cuda_reduced_M1_hits.ptr(),
      cuda_reduced_M2_hits.ptr(), cuda_TThits.cuda_R(), cuda_TThits.cuda_z(),
      cuda_TThits.cuda_x(), cuda_TThits.cuda_y(), cuda_TThits.cuda_eta(),
      cuda_TThits.cuda_phi(), detail::g_pi, cfg.epsilon, nb_doublet_edges);
  ACTS_CUDA_CHECK(cudaGetLastError());
  if (cfg.syncForStepTimings) {
    ACTS_CUDA_CHECK(cudaStreamSynchronize(stream));
  }

  // vecmem has no bool containers, the mask is stored as bytes
  auto cuda_mask_bytes =
      makeDeviceBuffer<unsigned char>(nb_doublet_edges + 1, mr);
  copy.memset(cuda_mask_bytes, 0)->ignore();
  bool *cuda_mask = reinterpret_cast<bool *>(cuda_mask_bytes.ptr());

  // -------------------------
  // loop over module triplets
  // -------------------------
  auto cuda_work_to_triplet =
      makeDeviceBuffer<int>(nb_src_hits_per_triplet_sum, mr);
  constexpr int kThreadsPerTriplet = 8;
  detail::buildWorkToItem<kThreadsPerTriplet>
      <<<gridFor(static_cast<std::size_t>(nb_triplets) * kThreadsPerTriplet),
         block_dim, 0, stream>>>(cuda_work_to_triplet.ptr(),
                                 cuda_src_hits_per_triplet.ptr(), nb_triplets);
  ACTS_CUDA_CHECK(cudaGetLastError());

  // Pairs whose cuts cannot be decided from the float geometry are queued by
  // the triplet kernel and resolved by tripletPairCutsFallback
  auto cuda_fallback_pairs = makeDeviceBuffer<detail::TripletFallbackPair>(
      detail::kTripletFallbackCapacity, mr);
  auto cuda_fallback_count = makeDeviceBuffer<int>(1, mr);
  copy.memset(cuda_fallback_count, 0)->ignore();

  auto launch_triplet_cuts = [&](auto defer_fallback) {
    constexpr bool kDefer = decltype(defer_fallback)::value;
    detail::tripletPairCutsFusedM23<float, kDefer>
        <<<gridFor(nb_src_hits_per_triplet_sum), block_dim, 0, stream>>>(
            cuda_mask, nb_src_hits_per_triplet_sum,
            cuda_src_hits_per_triplet.ptr(), cuda_work_to_triplet.ptr(),
            cudaModuleMapTriplet->cuda_module12_map(),
            cudaModuleMapTriplet->cuda_module23_map(), cuda_geo.ptr(),
            cuda_edge_slope.ptr(),
            cudaModuleMapTriplet->module12().cuda_z0_min(),
            cudaModuleMapTriplet->module12().cuda_phi_slope_min(),
            cudaModuleMapTriplet->module12().cuda_deta_min(),
            cudaModuleMapTriplet->module12().cuda_dphi_min(),
            cudaModuleMapTriplet->module12().cuda_z0_max(),
            cudaModuleMapTriplet->module12().cuda_phi_slope_max(),
            cudaModuleMapTriplet->module12().cuda_deta_max(),
            cudaModuleMapTriplet->module12().cuda_dphi_max(),
            cudaModuleMapTriplet->module23().cuda_z0_min(),
            cudaModuleMapTriplet->module23().cuda_phi_slope_min(),
            cudaModuleMapTriplet->module23().cuda_deta_min(),
            cudaModuleMapTriplet->module23().cuda_dphi_min(),
            cudaModuleMapTriplet->module23().cuda_z0_max(),
            cudaModuleMapTriplet->module23().cuda_phi_slope_max(),
            cudaModuleMapTriplet->module23().cuda_deta_max(),
            cudaModuleMapTriplet->module23().cuda_dphi_max(),
            cudaModuleMapTriplet->cuda_diff_dydx_min(),
            cudaModuleMapTriplet->cuda_diff_dydx_max(),
            cudaModuleMapTriplet->cuda_diff_dzdr_min(),
            cudaModuleMapTriplet->cuda_diff_dzdr_max(),
            cuda_reduced_M1_hits.ptr(), cuda_reduced_M2_hits.ptr(),
            cuda_edge_sum.ptr(), cuda_nb_src_hits_per_doublet.ptr(),
            cudaModuleMapDoublet->cuda_module1(), cuda_hit_indice,
            cuda_edge_sum_per_src_hit.ptr(), cuda_TThits.cuda_R(),
            cuda_TThits.cuda_z(), cuda_TThits.cuda_x(), cuda_TThits.cuda_y(),
            cuda_TThits.cuda_phi(), detail::g_pi, cfg.epsilon,
            cuda_fallback_pairs.ptr(), cuda_fallback_count.ptr(),
            detail::kTripletFallbackCapacity);
    ACTS_CUDA_CHECK(cudaGetLastError());
  };

  launch_triplet_cuts(std::true_type{});

  constexpr int kFallbackBlocks = 64;
  constexpr int kFallbackThreads = 256;
  detail::tripletPairCutsFallback<float>
      <<<kFallbackBlocks, kFallbackThreads, 0, stream>>>(
          cuda_mask, cuda_fallback_pairs.ptr(), cuda_fallback_count.ptr(),
          detail::kTripletFallbackCapacity, cuda_geo.ptr(),
          cudaModuleMapTriplet->module12().cuda_z0_min(),
          cudaModuleMapTriplet->module12().cuda_phi_slope_min(),
          cudaModuleMapTriplet->module12().cuda_deta_min(),
          cudaModuleMapTriplet->module12().cuda_dphi_min(),
          cudaModuleMapTriplet->module12().cuda_z0_max(),
          cudaModuleMapTriplet->module12().cuda_phi_slope_max(),
          cudaModuleMapTriplet->module12().cuda_deta_max(),
          cudaModuleMapTriplet->module12().cuda_dphi_max(),
          cudaModuleMapTriplet->module23().cuda_z0_min(),
          cudaModuleMapTriplet->module23().cuda_phi_slope_min(),
          cudaModuleMapTriplet->module23().cuda_deta_min(),
          cudaModuleMapTriplet->module23().cuda_dphi_min(),
          cudaModuleMapTriplet->module23().cuda_z0_max(),
          cudaModuleMapTriplet->module23().cuda_phi_slope_max(),
          cudaModuleMapTriplet->module23().cuda_deta_max(),
          cudaModuleMapTriplet->module23().cuda_dphi_max(),
          cudaModuleMapTriplet->cuda_diff_dydx_min(),
          cudaModuleMapTriplet->cuda_diff_dydx_max(),
          cudaModuleMapTriplet->cuda_diff_dzdr_min(),
          cudaModuleMapTriplet->cuda_diff_dzdr_max(),
          cuda_reduced_M1_hits.ptr(), cuda_reduced_M2_hits.ptr(),
          cuda_TThits.cuda_R(), cuda_TThits.cuda_z(), cuda_TThits.cuda_x(),
          cuda_TThits.cuda_y(), cuda_TThits.cuda_phi(), detail::g_pi,
          cfg.epsilon);
  ACTS_CUDA_CHECK(cudaGetLastError());

  //------------------------
  // edges reduction (sync 3)
  //------------------------
  auto cuda_mask_sum = makeDeviceBuffer<int>(nb_doublet_edges + 1, mr);
  auto scan_mask = [&]() {
    exclusiveSum(thrust::make_transform_iterator(cuda_mask, CastBoolToInt{}),
                 cuda_mask_sum.ptr(), nb_doublet_edges + 1, mr, stream);
  };
  scan_mask();

  int nb_graph_edges{};
  int nb_fallback_pairs{};
  {
    auto graphEdgesCopied = copyToHost(cuda_mask_sum.ptr() + nb_doublet_edges,
                                       nb_graph_edges, copy);
    auto fallbackPairsCopied =
        copyToHost(cuda_fallback_count.ptr(), nb_fallback_pairs, copy);
    graphEdgesCopied->wait();
    fallbackPairsCopied->wait();
  }
  ACTS_DEBUG("nb_fallback_pairs: " << nb_fallback_pairs);

  if (nb_fallback_pairs > detail::kTripletFallbackCapacity) {
    // Some queued pairs were dropped. All tags set so far are correct (they
    // are only set for pairs that pass), so rerunning the triplet cuts with
    // inline fallback completes the mask.
    ACTS_WARNING("Triplet fallback queue overflow ("
                 << nb_fallback_pairs << " > "
                 << detail::kTripletFallbackCapacity
                 << "), rerunning triplet cuts with inline fallback");
    launch_triplet_cuts(std::false_type{});
    scan_mask();
    copyToHost(cuda_mask_sum.ptr() + nb_doublet_edges, nb_graph_edges, copy)
        ->wait();
  }

  ACTS_DEBUG("nb_graph_edges: " << nb_graph_edges);
  if (nb_graph_edges == 0) {
    throw NoEdgesError{};
  }

  // Compact the surviving edges straight into the output tensors and compute
  // the edge features in the same pass
  const auto nEdges = static_cast<std::size_t>(nb_graph_edges);
  auto edgeIndex = Tensor<std::int64_t>::Create({2, nEdges}, execContext);
  auto edgeFeatures = Tensor<float>::Create(
      {nEdges, static_cast<std::size_t>(detail::g_nEdgeFeatures)}, execContext);

  detail::compactEdgesAndMakeFeatures<<<gridFor(nb_doublet_edges), block_dim, 0,
                                        stream>>>(
      nb_doublet_edges, cuda_mask, cuda_mask_sum.ptr(),
      cuda_reduced_M1_hits.ptr(), cuda_reduced_M2_hits.ptr(), nEdges,
      nNodeFeatures, cudaNodeFeatures, edgeIndex.data(), edgeFeatures.data());
  ACTS_CUDA_CHECK(cudaGetLastError());

  ACTS_VERBOSE("First 10 graph edges:\n"
               << debugPrintEdges(nEdges, edgeIndex.data(),
                                  edgeIndex.data() + nEdges, copy));

  return {std::move(edgeIndex), std::move(edgeFeatures)};
}

}  // namespace ActsPlugins
