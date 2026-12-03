// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Vertexing/IVertexSeeder.hpp"

#include "Acts/Vertexing/detail/VertexSeederCompatibility.hpp"

namespace Acts {
namespace {

class LegacyVertexSeeder final : public IVertexSeeder {
 public:
  explicit LegacyVertexSeeder(std::shared_ptr<const IVertexFinder> finder)
      : m_finder(std::move(finder)) {}

  Result<std::vector<Vertex>> seed(const std::vector<InputTrack>& tracks,
                                   const VertexSeedingOptions& options,
                                   State& state) const override {
    VertexingOptions legacy(options.geoContext, options.magFieldContext);
    legacy.constraint = options.referenceOrOrigin();
    legacy.useConstraintInFit =
        options.useReferenceForImpactParameters.value_or(false);
    return m_finder->find(tracks, legacy, state);
  }

  State makeState(const MagneticFieldContext& mctx) const override {
    return m_finder->makeState(mctx);
  }

  void setTracksToRemove(State& state,
                         const std::vector<InputTrack>& tracks) const override {
    m_finder->setTracksToRemove(state, tracks);
  }

 private:
  std::shared_ptr<const IVertexFinder> m_finder;
};

}  // namespace

const Vertex& VertexSeedingOptions::referenceOrOrigin() const {
  static const Vertex origin;
  return reference != nullptr ? *reference : origin;
}

VertexSeedingOptions detail::seedingOptions(const VertexingOptions& options) {
  return {options.geoContext, options.magFieldContext, &options.constraint,
          options.useConstraintInFit};
}

Result<std::vector<Vertex>> IVertexSeeder::find(
    const std::vector<InputTrack>& tracks, const VertexingOptions& options,
    State& state) const {
  return seed(tracks, detail::seedingOptions(options), state);
}

std::shared_ptr<const IVertexSeeder> detail::asVertexSeeder(
    std::shared_ptr<const IVertexFinder> finder) {
  if (!finder) {
    return nullptr;
  }
  if (auto seeder = std::dynamic_pointer_cast<const IVertexSeeder>(finder)) {
    return seeder;
  }
  return std::make_shared<LegacyVertexSeeder>(std::move(finder));
}

}  // namespace Acts
