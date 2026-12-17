// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "ActsExamples/Traccc/Hip/HipTracccBackend.hpp"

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

}  // namespace ActsExamples
