// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Units.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "ActsExamples/Framework/DataHandle.hpp"
#include "ActsExamples/Framework/IAlgorithm.hpp"
#include "ActsExamples/Traccc/TracccBackend.hpp"
#include "ActsExamples/Traccc/TracccDetector.hpp"
#include "ActsExamples/Traccc/TracccEventData.hpp"

#include <filesystem>
#include <memory>
#include <optional>
#include <string>

#include <traccc/gbts_seeding/gbts_seeding_config.hpp>

namespace ActsExamples {

/// Run the traccc graph based track seeding (GBTS) on the device
///
/// The GBTS layers and the eta bin connections are read from the same JSON
/// files as the ACTS GBTS seeding uses (layer map and connection table). The
/// layer map has to be keyed by the identifiers of the tracking geometry of
/// the detector. Only the connections between pixel layers are kept, as only
/// pixel measurements are turned into spacepoints by traccc.
class TracccDeviceGbtsSeedingAlg final : public IAlgorithm {
 public:
  struct Config {
    /// The traccc detector, providing the backend and the geometry
    std::shared_ptr<const TracccDetector> detector;
    /// Input device traccc spacepoints
    std::string inputSpacepoints = "traccc_device_spacepoints";
    /// Input device traccc measurements the spacepoints were made from
    std::string inputMeasurements = "traccc_device_measurements";
    /// Output device traccc seeds
    std::string outputSeeds = "traccc_device_seeds";
    /// GBTS layer map (JSON), ACTS geometry identifiers to GBTS layers
    std::filesystem::path layerMappingFile;
    /// GBTS connection table (JSON), the eta bins that may be connected
    std::filesystem::path connectionTableFile;
    /// Minimum transverse momentum, the curvature cuts are scaled by it
    double minPt = 900 * Acts::UnitConstants::MeV;
    /// z range of the collision region, at the beamline
    double collisionRegionMin = -160 * Acts::UnitConstants::mm;
    double collisionRegionMax = 160 * Acts::UnitConstants::mm;
    /// The remaining traccc GBTS settings. The layer linking is filled from
    /// the files above, and the z0 range from the collision region.
    traccc::gbts_seedfinder_config gbtsConfig;
  };

  explicit TracccDeviceGbtsSeedingAlg(
      const Config& cfg, std::unique_ptr<const Acts::Logger> logger = nullptr);

  ProcessCode execute(const AlgorithmContext& ctx) const override;

  const Config& config() const { return m_cfg; }

 private:
  /// Build the traccc GBTS configuration from the layer map and connection
  /// table, for the geometry of the detector
  traccc::gbts_seedfinder_config makeGbtsConfig() const;

  Config m_cfg;
  std::optional<TracccDeviceAlgorithm<traccc::device::gbts_seeding_algorithm>>
      m_algorithm;

  ReadDataHandle<TracccDeviceSpacepoints> m_inputSpacepoints{
      this, "InputSpacepoints"};
  ReadDataHandle<TracccDeviceMeasurements> m_inputMeasurements{
      this, "InputMeasurements"};
  WriteDataHandle<TracccDeviceSeeds> m_outputSeeds{this, "OutputSeeds"};
};

}  // namespace ActsExamples
