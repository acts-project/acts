// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "ActsExamples/Traccc/Hip/HipTracccBackend.hpp"

#include <traccc/hip/clusterization/measurement_sorting_algorithm.hpp>
#include <traccc/hip/finding/combinatorial_kalman_filter_algorithm.hpp>
#include <traccc/hip/gbts_seeding/gbts_seeding_algorithm.hpp>
#include <traccc/hip/seeding/seed_parameter_estimation_algorithm.hpp>
#include <traccc/hip/seeding/silicon_pixel_spacepoint_formation_algorithm.hpp>
#include <traccc/hip/seeding/triplet_seeding_algorithm.hpp>
#include <traccc/hip/utils/make_magnetic_field.hpp>
#include <traccc/hip/utils/stream_wrapper.hpp>
#include <vecmem/memory/hip/device_memory_resource.hpp>
#include <vecmem/memory/hip/host_memory_resource.hpp>
#include <vecmem/utils/hip/async_copy.hpp>
#include <vecmem/utils/hip/stream_wrapper.hpp>

namespace ActsExamples {

struct HipTracccBackend::Impl {
  explicit Impl(int device)
      : deviceMr(device),
        mr(deviceMr, &hostMr),
        vecmemStream(device),
        stream(vecmemStream.stream()),
        copy(vecmemStream) {}

  vecmem::hip::host_memory_resource hostMr;
  vecmem::hip::device_memory_resource deviceMr;
  traccc::memory_resource mr;
  vecmem::hip::stream_wrapper vecmemStream;
  traccc::hip::stream_wrapper stream;
  mutable vecmem::hip::async_copy copy;
};

HipTracccBackend::HipTracccBackend(const Config& cfg,
                                   std::unique_ptr<const Acts::Logger> _logger)
    : m_cfg(cfg),
      m_logger(_logger != nullptr
                   ? std::move(_logger)
                   : Acts::getDefaultLogger("HipTracccBackend",
                                            Acts::Logging::INFO)),
      m_impl(std::make_unique<Impl>(cfg.device)) {
  ACTS_INFO("Set up traccc HIP backend on device " << m_impl->stream.device());
}

HipTracccBackend::~HipTracccBackend() = default;

const traccc::memory_resource& HipTracccBackend::memoryResource() const {
  return m_impl->mr;
}

vecmem::copy& HipTracccBackend::copy() const {
  return m_impl->copy;
}

void HipTracccBackend::synchronize() const {
  m_impl->stream.synchronize();
}

traccc::magnetic_field HipTracccBackend::makeMagneticField(
    const traccc::magnetic_field& hostField) const {
  return traccc::hip::make_magnetic_field(hostField);
}

TracccDeviceAlgorithm<TracccBackend::MeasurementSortingAlgorithm>
HipTracccBackend::makeMeasurementSorting(
    std::unique_ptr<const Acts::Logger> logger) const {
  return {m_impl->copy,
          std::make_shared<traccc::hip::measurement_sorting_algorithm>(
              m_impl->mr, m_impl->copy, m_impl->stream, std::move(logger))};
}

TracccDeviceAlgorithm<
    traccc::device::silicon_pixel_spacepoint_formation_algorithm>
HipTracccBackend::makeSpacepointFormation(
    std::unique_ptr<const Acts::Logger> logger) const {
  return {m_impl->copy,
          std::make_shared<
              traccc::hip::silicon_pixel_spacepoint_formation_algorithm>(
              m_impl->mr, m_impl->copy, m_impl->stream, std::move(logger))};
}

TracccDeviceAlgorithm<traccc::device::triplet_seeding_algorithm>
HipTracccBackend::makeTripletSeeding(
    const traccc::seedfinder_config& finderConfig,
    const traccc::spacepoint_grid_config& gridConfig,
    const traccc::seedfilter_config& filterConfig,
    std::unique_ptr<const Acts::Logger> logger) const {
  return {m_impl->copy,
          std::make_shared<traccc::hip::triplet_seeding_algorithm>(
              finderConfig, gridConfig, filterConfig, m_impl->mr, m_impl->copy,
              m_impl->stream, std::move(logger))};
}

TracccDeviceAlgorithm<traccc::device::gbts_seeding_algorithm>
HipTracccBackend::makeGbtsSeeding(
    const traccc::gbts_seedfinder_config& config,
    std::unique_ptr<const Acts::Logger> logger) const {
  return {m_impl->copy, std::make_shared<traccc::hip::gbts_seeding_algorithm>(
                            config, m_impl->mr, m_impl->copy, m_impl->stream,
                            std::move(logger))};
}

TracccDeviceAlgorithm<traccc::device::seed_parameter_estimation_algorithm>
HipTracccBackend::makeSeedParameterEstimation(
    const traccc::track_params_estimation_config& config,
    std::unique_ptr<const Acts::Logger> logger) const {
  return {
      m_impl->copy,
      std::make_shared<traccc::hip::seed_parameter_estimation_algorithm>(
          config, m_impl->mr, m_impl->copy, m_impl->stream, std::move(logger))};
}

TracccDeviceAlgorithm<traccc::device::combinatorial_kalman_filter_algorithm>
HipTracccBackend::makeCombinatorialKalmanFilter(
    const traccc::finding_config& config,
    std::unique_ptr<const Acts::Logger> logger) const {
  return {
      m_impl->copy,
      std::make_shared<traccc::hip::combinatorial_kalman_filter_algorithm>(
          config, m_impl->mr, m_impl->copy, m_impl->stream, std::move(logger))};
}

}  // namespace ActsExamples
