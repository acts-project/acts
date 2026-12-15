// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "TruthVertexSeeder.hpp"

#include "Acts/Vertexing/detail/VertexSeederCompatibility.hpp"

namespace ActsExamples {

TruthVertexSeeder::TruthVertexSeeder(const Config &cfg) : m_cfg(cfg) {}

Acts::Result<std::vector<Acts::VertexSeed>> TruthVertexSeeder::seed(
    const std::vector<Acts::InputTrack> & /*trackVector*/,
    const Acts::VertexSeedingOptions &options,
    Acts::IVertexFinder::State &anyState) const {
  auto &state = anyState.template as<State>();

  if (state.nextVertexIndex >= state.truthVertices.size()) {
    return std::vector<Acts::VertexSeed>{};
  }

  std::vector<Acts::VertexSeed> seeds;
  for (std::size_t i = 0; i < m_cfg.simultaneousSeeds; ++i) {
    if (state.nextVertexIndex >= state.truthVertices.size()) {
      break;
    }

    const auto &truthVertex = state.truthVertices[state.nextVertexIndex];
    ++state.nextVertexIndex;

    Acts::VertexSeed converted;
    converted.position.z() = truthVertex.position().z();
    if (m_cfg.useXY) {
      converted.position.x() = truthVertex.position().x();
      converted.position.y() = truthVertex.position().y();
    }
    if (m_cfg.useTime) {
      converted.position[Acts::eTime] = truthVertex.time();
    }

    if (options.reference != nullptr) {
      converted.covariance = options.reference->fullCovariance();
    }

    seeds.push_back(converted);
  }

  return seeds;
}

Acts::Result<VertexContainer> TruthVertexSeeder::find(
    const std::vector<Acts::InputTrack> &tracks,
    const Acts::VertexingOptions &options, IVertexFinder::State &state) const {
  // The legacy truth seeder populated the position of a default vertex,
  // leaving its separately stored seed position at the origin.
  auto result = seed(tracks, Acts::detail::seedingOptions(options), state)
                    .transform(Acts::detail::seedVertices);
  if (result.ok()) {
    for (auto &vertex : *result) {
      vertex.fullSeedPosition().setZero();
    }
  }
  return result;
}

Acts::IVertexFinder::State TruthVertexSeeder::makeState(
    const Acts::MagneticFieldContext & /*mctx*/) const {
  return Acts::IVertexFinder::State{State{}};
}

void TruthVertexSeeder::setTracksToRemove(
    Acts::IVertexFinder::State & /*anyState*/,
    const std::vector<Acts::InputTrack> & /*removedTracks*/) const {
  // nothing to do
}

}  // namespace ActsExamples
