// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Utilities/Zip.hpp"
#include "ActsPlugins/Gnn/CudaTrackBuilding.hpp"
#include "ActsPlugins/Gnn/detail/ConnectedComponents.cuh"
#include "ActsPlugins/Gnn/detail/CudaUtils.cuh"
#include "ActsPlugins/Gnn/detail/CudaUtils.hpp"
#include "ActsPlugins/Gnn/detail/JunctionRemoval.hpp"

#include <cassert>

#include <vecmem/containers/data/vector_buffer.hpp>
#include <vecmem/containers/vector.hpp>
#include <vecmem/utils/copy.hpp>

#include "CudaStream.hpp"

using namespace Acts;

namespace ActsPlugins {

std::vector<std::vector<int>> CudaTrackBuilding::operator()(
    PipelineTensors tensors, std::vector<int>& spacePointIds,
    const ExecutionContext& execContext) {
  ACTS_VERBOSE("Start CUDA track building");
  if (!(tensors.edgeIndex.device().isCuda() &&
        tensors.edgeScores.value().device().isCuda())) {
    throw std::runtime_error(
        "CudaTrackBuilding expects tensors to be on CUDA!");
  }

  const auto numSpacePoints = spacePointIds.size();
  auto numEdges = static_cast<std::size_t>(tensors.edgeIndex.shape().at(1));

  if (numEdges == 0) {
    ACTS_DEBUG("No edges remained after edge classification");
    return {};
  }

  auto stream = detail::getCudaStream(execContext);
  assert(execContext.memoryResource != nullptr);
  assert(execContext.copy != nullptr);
  vecmem::memory_resource& mr = *execContext.memoryResource;
  const vecmem::copy& copy = *execContext.copy;

  auto cudaSrcPtr = tensors.edgeIndex.data();
  auto cudaTgtPtr = tensors.edgeIndex.data() + numEdges;

  // Everything below is enqueued without host synchronization until the
  // results are copied back. counters[0]: number of edges kept by the
  // junction removal, counters[1]: number of labels
  vecmem::data::vector_buffer<int> cudaCounters(2, mr);

  // Edges after the junction removal, which the edge pointers then point to.
  // It keeps the number of edges: entries after the kept edges are self-loops.
  vecmem::data::vector_buffer<std::int64_t> junctionRemovedEdges;

  if (m_cfg.doJunctionRemoval) {
    assert(tensors.edgeScores->shape().at(0) ==
           tensors.edgeIndex.shape().at(1));
    ACTS_DEBUG("Do junction removal...");
    junctionRemovedEdges =
        vecmem::data::vector_buffer<std::int64_t>(2 * numEdges, mr);
    detail::junctionRemovalCudaAsync(numEdges, numSpacePoints,
                                     tensors.edgeScores->data(), cudaSrcPtr,
                                     cudaTgtPtr, junctionRemovedEdges.ptr(),
                                     junctionRemovedEdges.ptr() + numEdges,
                                     cudaCounters.ptr(), mr, copy, stream);
    cudaSrcPtr = junctionRemovedEdges.ptr();
    cudaTgtPtr = junctionRemovedEdges.ptr() + numEdges;
  }

  vecmem::data::vector_buffer<int> cudaLabels(numSpacePoints, mr);
  detail::connectedComponentsCudaAsync(numEdges, cudaSrcPtr, cudaTgtPtr,
                                       numSpacePoints, cudaLabels.ptr(),
                                       cudaCounters.ptr() + 1, mr, copy, stream,
                                       m_cfg.useOneBlockImplementation);

  // Sort the space point IDs by label and compute the bounds of each label
  vecmem::data::vector_buffer<int> cudaSpacePointIds(numSpacePoints, mr);
  vecmem::data::vector_buffer<int> cudaSortedSpacePointIds(numSpacePoints, mr);
  vecmem::data::vector_buffer<int> cudaBounds(numSpacePoints + 1, mr);
  copy(vecmem::ignore_event, vecmem::get_data(spacePointIds), cudaSpacePointIds,
       vecmem::copy::type::host_to_device);
  detail::findTrackCandidateBoundsAsync(
      cudaLabels.ptr(), cudaSpacePointIds.ptr(), cudaSortedSpacePointIds.ptr(),
      cudaBounds.ptr(), numSpacePoints, mr, stream);

  // Copy the counters and the sorted space point IDs to the host
  int counters[2]{};
  copy(vecmem::ignore_event, cudaCounters,
       vecmem::data::vector_view<int>(2, counters),
       vecmem::copy::type::device_to_host);
  copy(cudaSortedSpacePointIds, vecmem::get_data(spacePointIds),
       vecmem::copy::type::device_to_host)
      ->wait();
  ACTS_CUDA_CHECK(cudaGetLastError());

  if (m_cfg.doJunctionRemoval) {
    if (counters[0] == 0) {
      ACTS_WARNING(
          "No edges remained after junction removal, this should not happen!");
      return {};
    }
    ACTS_DEBUG("Removed " << numEdges - counters[0]
                          << " edges in junction removal");
  }

  const auto numberLabels = static_cast<std::size_t>(counters[1]);
  ACTS_VERBOSE("Found " << numberLabels << " track candidates");

  // Copy the bounds to the host
  std::vector<int> bounds(numberLabels + 1);
  copy(vecmem::data::vector_view<const int>(numberLabels + 1, cudaBounds.ptr()),
       vecmem::get_data(bounds), vecmem::copy::type::device_to_host)
      ->wait();

  ACTS_DEBUG("Bounds size: " << bounds.size());
  if (numberLabels >= 6) {
    ACTS_DEBUG("Bounds: " << bounds.at(0) << ", " << bounds.at(1) << ", "
                          << bounds.at(2) << ", ..., "
                          << bounds.at(numberLabels - 2) << ", "
                          << bounds.at(numberLabels - 1) << ", "
                          << bounds.at(numberLabels));
  } else {
    ACTS_DEBUG("Bounds: " << [&]() {
      std::stringstream ss;
      ss << bounds.at(0);
      for (std::size_t i = 1; i <= numberLabels; ++i) {
        ss << ", " << bounds.at(i);
      }
      return ss.str();
    }());
  }

  std::vector<std::vector<int>> trackCandidates;
  trackCandidates.reserve(numberLabels);
  for (std::size_t label = 0ul; label < numberLabels; ++label) {
    int start = bounds.at(label);
    int end = bounds.at(label + 1);

    assert(start >= 0);
    assert(end <= static_cast<int>(numSpacePoints));
    assert(start <= end);

    if (end - start < m_cfg.minCandidateSize) {
      continue;
    }

    trackCandidates.emplace_back(spacePointIds.begin() + start,
                                 spacePointIds.begin() + end);
  }

  return trackCandidates;
}

}  // namespace ActsPlugins
