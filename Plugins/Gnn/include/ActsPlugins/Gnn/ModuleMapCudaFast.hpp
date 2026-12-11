// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Utilities/Logger.hpp"
#include "ActsPlugins/Gnn/Stages.hpp"

#include <memory>
#include <string>

namespace ActsPlugins {

/// @addtogroup gnn_plugin
/// @{

/// CUDA-based module map graph construction with optimized kernels.
///
/// Builds the same graph as @ref ModuleMapCuda from the same module map, but
/// with its own graph construction kernels instead of the ones of
/// ModuleMapGraph: the doublet and triplet cuts are evaluated in single
/// precision (falling back to double precision only where the decision is
/// not certain), and the stream synchronizes only a few times per event.
class ModuleMapCudaFast : public GraphConstructionBase {
 public:
  /// Maximum number of threads per block of the graph construction kernels,
  /// i.e. their launch bound and the maximum of Config::gpuBlocks
  static constexpr int s_maxGpuBlocks = 512;

  /// Configuration for ModuleMapCudaFast
  struct Config {
    /// Path to module map file
    std::string moduleMapPath;
    /// Radial coordinate scaling factor
    float rScale = 1.0;
    /// Azimuthal coordinate scaling factor
    float phiScale = 1.0;
    /// Z-coordinate scaling factor
    float zScale = 1.0;
    /// Pseudorapidity scaling factor
    float etaScale = 1.0;

    /// CUDA device ID
    int gpuDevice = 0;
    /// Number of threads per block for the graph construction kernels (at most
    /// @ref s_maxGpuBlocks; the constructor throws otherwise)
    int gpuBlocks = 512;

    /// Small numerical constant for stability
    float epsilon = 1e-8f;

    /// Synchronize the CUDA stream between the graph construction steps, so
    /// that the per-step timings in the debug output are meaningful. Costs
    /// performance, so only enable it for profiling.
    bool syncForStepTimings = false;

    /// Keep freed memory in the device's default CUDA memory pool instead of
    /// releasing it to the system at every synchronization. This affects all
    /// users of the default pool on `gpuDevice`, for the rest of the process.
    bool retainMemPool = false;
  };

  /// Constructor
  /// @param cfg Configuration parameters
  /// @param logger Logger instance
  ModuleMapCudaFast(const Config &cfg,
                    std::unique_ptr<const Acts::Logger> logger);

  ~ModuleMapCudaFast() override;

  /// Access configuration
  /// @return Configuration reference
  const auto &config() const { return m_cfg; }

  PipelineTensors operator()(std::vector<float> &inputValues,
                             std::size_t numNodes,
                             const std::vector<std::uint64_t> &moduleIds,
                             const ExecutionContext &execContext = {}) override;

 private:
  class Impl;
  std::unique_ptr<Impl> m_impl;

  Config m_cfg;
  std::unique_ptr<const Acts::Logger> m_logger;

  const auto &logger() const { return *m_logger; }
};

/// @}
}  // namespace ActsPlugins
