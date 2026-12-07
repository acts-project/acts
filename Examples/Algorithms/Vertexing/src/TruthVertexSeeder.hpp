// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/Vertexing/IVertexSeeder.hpp"
#include "Acts/Vertexing/TrackAtVertex.hpp"
#include "Acts/Vertexing/VertexingOptions.hpp"
#include "ActsExamples/EventData/SimVertex.hpp"
#include "ActsExamples/EventData/Vertex.hpp"

namespace ActsExamples {

class TruthVertexSeeder final : public Acts::IVertexSeeder {
 public:
  struct Config {
    bool useXY = false;
    bool useTime = false;
    std::size_t simultaneousSeeds = 1;
  };

  struct State {
    std::vector<SimVertex> truthVertices;

    std::size_t nextVertexIndex = 0;
  };

  explicit TruthVertexSeeder(const Config& cfg);

  Acts::Result<std::vector<Acts::VertexSeed>> seed(
      const std::vector<Acts::InputTrack>& trackVector,
      const Acts::VertexSeedingOptions& options,
      IVertexFinder::State& state) const final;

  [[deprecated("Call seed() with VertexSeedingOptions")]]
  Acts::Result<VertexContainer> find(
      const std::vector<Acts::InputTrack>& tracks,
      const Acts::VertexingOptions& options,
      IVertexFinder::State& state) const final;

  IVertexFinder::State makeState(
      const Acts::MagneticFieldContext& mctx) const final;

  void setTracksToRemove(
      IVertexFinder::State& anyState,
      const std::vector<Acts::InputTrack>& removedTracks) const final;

 private:
  Config m_cfg;
};

}  // namespace ActsExamples
