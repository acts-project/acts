// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/unit_test.hpp>

#include "Acts/Definitions/Units.hpp"
#include "Acts/EventData/SeedContainer.hpp"
#include "Acts/EventData/SpacePointContainer.hpp"
#include "Acts/Seeding/GbtsBinConnection.hpp"
#include "Acts/Seeding/GbtsEdge.hpp"
#include "Acts/Seeding/GbtsGeometry.hpp"
#include "Acts/Seeding/GbtsGraphBuilder.hpp"
#include "Acts/Seeding/GbtsRoiDescriptor.hpp"
#include "Acts/Seeding/GbtsTrackingFilter.hpp"
#include "Acts/Seeding/GraphBasedTrackSeeder.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <memory>
#include <numbers>
#include <optional>
#include <ranges>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

// Regression harness for the GBTS seeding chain, which has no other test
// coverage. The expected values are recorded from the current implementation,
// not derived independently: they detect behaviour changes, not physics errors.

namespace Acts::Test {

namespace {

using namespace Acts::UnitLiterals;
using Experimental::GbtsLayerTechnology;
using Experimental::GbtsLayerType;

/// Half-length in z of every barrel layer, reused as the z0 and RoI z range.
constexpr float kBarrelHalfZ = 150.f;

/// Radial extent of every endcap disc.
constexpr float kDiscMinR = 30.f;
constexpr float kDiscMaxR = 220.f;

/// Eta bin width the layers are split into, as in ATLAS'
/// createLinkingScheme.py.
constexpr float kEtaBinWidth = 0.2f;

constexpr std::uint8_t kSmallestMinSeedLevel =
    Experimental::GbtsBinConnection::kSmallestMinSeedLevel;

/// One layer of the toy detector. The seeder does not read the ids: it orders
/// the pixel barrel layers by radius.
struct LayerSpec {
  Experimental::GbtsExperimentLayerId id{};
  GbtsLayerType type{};
  GbtsLayerTechnology technology{GbtsLayerTechnology::Pixel};
  /// r for a barrel layer, z for an endcap disc.
  float refCoord{};
  /// z range for a barrel layer, r range for an endcap disc.
  float minBound{};
  float maxBound{};
};

constexpr LayerSpec barrelLayer(Experimental::GbtsExperimentLayerId id,
                                float radius) {
  return {.id = id,
          .type = GbtsLayerType::Barrel,
          .refCoord = radius,
          .minBound = -kBarrelHalfZ,
          .maxBound = kBarrelHalfZ};
}

constexpr LayerSpec discLayer(Experimental::GbtsExperimentLayerId id, float z) {
  return {.id = id,
          .type = GbtsLayerType::Endcap,
          .refCoord = z,
          .minBound = kDiscMinR,
          .maxBound = kDiscMaxR};
}

/// Layers plus the connector links between them, outer (src) to inner (dst).
struct ToyDetector {
  std::vector<LayerSpec> layers;
  std::vector<std::pair<Experimental::GbtsExperimentLayerId,
                        Experimental::GbtsExperimentLayerId>>
      links;
  /// Outer radius bound used by the doublet rz filter.
  float maxOuterRadius{};
};

ToyDetector barrelDetector() {
  return {{barrelLayer(80000, 40.f), barrelLayer(81000, 80.f),
           barrelLayer(82000, 120.f), barrelLayer(83000, 160.f)},
          {{81000, 80000}, {82000, 81000}, {83000, 82000}},
          200.f};
}

/// Barrel plus both endcaps. The discs are spaced so that every track in the
/// tau range of makeForwardTracks crosses at least four layers.
ToyDetector forwardDetector() {
  constexpr std::array<float, 4> discZ = {200.f, 260.f, 320.f, 380.f};

  ToyDetector detector = barrelDetector();
  detector.maxOuterRadius = 300.f;

  for (const Experimental::GbtsExperimentLayerId idBase : {90000u, 70000u}) {
    const float sign = idBase == 90000 ? 1.f : -1.f;
    Experimental::GbtsExperimentLayerId previousId = 0;

    for (std::size_t i = 0; i < discZ.size(); ++i) {
      const Experimental::GbtsExperimentLayerId id =
          idBase + 1000 * static_cast<Experimental::GbtsExperimentLayerId>(i);
      detector.layers.push_back(discLayer(id, sign * discZ[i]));

      if (i == 0) {
        // a track reaching the first disc still has hits in one of these
        // barrel layers, never in 83000
        for (const Experimental::GbtsExperimentLayerId innerId :
             {80000u, 81000u, 82000u}) {
          detector.links.emplace_back(id, innerId);
        }
      } else {
        detector.links.emplace_back(id, previousId);
      }
      previousId = id;
    }
  }

  return detector;
}

/// The minimum seed level of the connections of a toy detector.
struct ConnectionLevels {
  /// Level of a connection whose inner layer is not in `byInnerLayer`
  std::uint8_t level = 3;
  /// Level per inner layer id of the connection
  std::map<Experimental::GbtsExperimentLayerId, std::uint8_t> byInnerLayer{};
};

std::vector<Experimental::GbtsLayerDescription> makeLayerDescriptions(
    const ToyDetector& detector) {
  std::vector<Experimental::GbtsLayerDescription> layers;
  layers.reserve(detector.layers.size());
  for (const LayerSpec& spec : detector.layers) {
    Experimental::GbtsLayerDescription layer;
    layer.id = spec.id;
    layer.type = spec.type;
    layer.technology = spec.technology;
    layer.refCoord = spec.refCoord;
    layer.minBound = spec.minBound;
    layer.maxBound = spec.maxBound;
    layers.push_back(layer);
  }
  return layers;
}

std::shared_ptr<Experimental::GbtsGeometry> makeGeometry(
    const ToyDetector& detector, const ConnectionLevels& levels = {}) {
  const std::vector<Experimental::GbtsLayerDescription> layers =
      makeLayerDescriptions(detector);

  // every eta bin of a linked layer may connect to every bin of the other
  const Experimental::GbtsGeometry bins(
      layers, std::span<const Experimental::GbtsBinConnection>{}, kEtaBinWidth);
  const auto numBins = [&](Experimental::GbtsExperimentLayerId id) {
    return bins.layerBinning(bins.layerIndex(id).value()).numBins;
  };

  std::vector<Experimental::GbtsBinConnection> connections;
  for (const auto& [src, dst] : detector.links) {
    const auto level = levels.byInnerLayer.find(dst);
    const std::uint8_t minSeedLevel =
        level != levels.byInnerLayer.end() ? level->second : levels.level;
    for (std::uint32_t dstBin = 0; dstBin < numBins(dst); ++dstBin) {
      for (std::uint32_t srcBin = 0; srcBin < numBins(src); ++srcBin) {
        connections.push_back({.src = {.layer = src, .bin = srcBin},
                               .dst = {.layer = dst, .bin = dstBin},
                               .minSeedLevel = minSeedLevel});
      }
    }
  }
  Experimental::assignAdaptiveTauRatioCuts(connections, layers);

  const Experimental::GbtsZ0Range z0Range{.min = -kBarrelHalfZ,
                                          .max = kBarrelHalfZ};
  return std::make_shared<Experimental::GbtsGeometry>(layers, connections,
                                                      kEtaBinWidth, z0Range);
}

/// Straight track from the origin: fixed phi, z = r * tau, tau = cot(theta).
/// Zero curvature and constant tau ratio pass the doublet and triplet cuts.
struct Track {
  float phi{};
  float tau{};
};

/// Radius and z where the track crosses the layer, empty if it misses it.
std::optional<std::pair<float, float>> intersect(const LayerSpec& layer,
                                                 const Track& track) {
  if (layer.type == GbtsLayerType::Barrel) {
    const float z = layer.refCoord * track.tau;
    if (z < layer.minBound || z > layer.maxBound) {
      return std::nullopt;
    }
    return std::make_pair(layer.refCoord, z);
  }

  // a disc is only reachable from the side it sits on
  if (track.tau == 0.f || (layer.refCoord > 0.f) != (track.tau > 0.f)) {
    return std::nullopt;
  }
  const float r = layer.refCoord / track.tau;
  if (r < layer.minBound || r > layer.maxBound) {
    return std::nullopt;
  }
  return std::make_pair(r, layer.refCoord);
}

/// Evenly spaced tracks over [phiMin, phiMax] x [tauMin, tauMax].
std::vector<Track> makeTracks(std::size_t nTracks, float phiMin, float phiMax,
                              float tauMin, float tauMax) {
  std::vector<Track> tracks;
  tracks.reserve(nTracks);
  for (std::size_t i = 0; i < nTracks; ++i) {
    const float frac = static_cast<float>(i) / nTracks;
    Track track;
    // half a step offset so a full phi range has no track on the wrap-around
    track.phi = phiMin + (phiMax - phiMin) * (frac + 0.5f / nTracks);
    track.tau = tauMin + (tauMax - tauMin) * frac;
    tracks.push_back(track);
  }
  return tracks;
}

/// Far apart in phi and tau: no cross-track edges, one clean seed per track.
/// |tau| below 150/160 keeps every hit inside the barrel z bounds.
std::vector<Track> makeSparseTracks() {
  return makeTracks(12, -std::numbers::pi_v<float>, std::numbers::pi_v<float>,
                    -0.6f, 0.6f);
}

/// Close enough in phi and tau for cross-track edges, so the graph
/// combinatorics, the tracking filter and clone removal all do real work.
std::vector<Track> makeDenseTracks() {
  return makeTracks(40, -0.05f, 0.05f, -0.05f, 0.05f);
}

/// Well separated tracks over both endcaps. The tau range starts in the
/// barrel-endcap transition, where a seed mixes layer types, and ends where the
/// barrel is missed entirely.
std::vector<Track> makeForwardTracks() {
  constexpr float pi = std::numbers::pi_v<float>;
  std::vector<Track> tracks = makeTracks(8, -pi, 0.f, 1.05f, 6.3f);
  const std::vector<Track> negative = makeTracks(8, 0.f, pi, -1.05f, -6.3f);
  tracks.insert(tracks.end(), negative.begin(), negative.end());
  return tracks;
}

/// Dense forward tracks, all crossing the innermost barrel layer and all four
/// discs of the positive endcap.
std::vector<Track> makeDenseForwardTracks() {
  return makeTracks(20, -0.05f, 0.05f, 1.9f, 2.1f);
}

/// Dense tracks plus dense tracks that leave the barrel before its outermost
/// layer, with three hits, between them chains of every length.
std::vector<Track> makeMixedLengthTracks() {
  std::vector<Track> tracks = makeDenseTracks();
  const std::vector<Track> shorter = makeTracks(20, -0.05f, 0.05f, 0.95f, 1.2f);
  tracks.insert(tracks.end(), shorter.begin(), shorter.end());
  return tracks;
}

/// One hit per crossed layer per track, in the container layout
/// GraphBasedSeedingAlgorithm::makeSpContainer produces. `trackId` is test-only
/// bookkeeping: with endcaps the number of hits varies per track.
SpacePointContainer makeSpacePoints(const ToyDetector& detector,
                                    const std::vector<Track>& tracks) {
  SpacePointContainer container(SpacePointColumns::CopiedFromIndex |
                                SpacePointColumns::X | SpacePointColumns::Y |
                                SpacePointColumns::Z | SpacePointColumns::R |
                                SpacePointColumns::Phi);

  auto layerColumn =
      container.createColumn<Experimental::GbtsLayerIndex>("gbtsLayerIndex");
  auto clusterWidthColumn = container.createColumn<float>("clusterWidth");
  auto localPositionColumn = container.createColumn<float>("localPositionY");
  auto trackColumn = container.createColumn<std::uint32_t>("trackId");

  container.reserve(
      static_cast<std::uint32_t>(tracks.size() * detector.layers.size()));

  for (std::size_t track = 0; track < tracks.size(); ++track) {
    for (std::size_t layer = 0; layer < detector.layers.size(); ++layer) {
      const auto crossing = intersect(detector.layers[layer], tracks[track]);
      if (!crossing.has_value()) {
        continue;
      }
      const auto [r, z] = *crossing;

      auto sp = container.createSpacePoint();
      sp.x() = r * std::cos(tracks[track].phi);
      sp.y() = r * std::sin(tracks[track].phi);
      sp.z() = z;
      sp.r() = r;
      sp.phi() = tracks[track].phi;
      sp.copiedFromIndex() = sp.index();
      // the dense layer index, not the GBTS layer id
      sp.extra(layerColumn) = static_cast<Experimental::GbtsLayerIndex>(layer);
      sp.extra(clusterWidthColumn) = 0.f;
      sp.extra(localPositionColumn) = 0.f;
      sp.extra(trackColumn) = static_cast<std::uint32_t>(track);
    }
  }

  return container;
}

/// A strip module of the toy barrel, roughly the ITk strip barrel.
constexpr float kStereoAngle = 26e-3f;
constexpr float kModuleGap = 2.f;
constexpr float kStripHalfLength = 24.f;

/// The same hits, with every strip layer of the detector displaced along its
/// strip by `walk` and carrying the stereo pair it was formed from.
///
/// @param detector the toy detector
/// @param tracks the tracks crossing it
/// @param walk how far along the strip the beam spot puts the point
/// @param firstLayer per track, the innermost layer it leaves a hit on; empty
///        for every layer
/// @return the space points
SpacePointContainer makeStripSpacePoints(
    const ToyDetector& detector, const std::vector<Track>& tracks, float walk,
    std::span<const std::size_t> firstLayer = {}) {
  SpacePointContainer container(
      SpacePointColumns::CopiedFromIndex | SpacePointColumns::X |
      SpacePointColumns::Y | SpacePointColumns::Z | SpacePointColumns::R |
      SpacePointColumns::Phi | SpacePointColumns::StripCalibrationDetails);

  auto layerColumn =
      container.createColumn<Experimental::GbtsLayerIndex>("gbtsLayerIndex");
  auto clusterWidthColumn = container.createColumn<float>("clusterWidth");
  auto localPositionColumn = container.createColumn<float>("localPositionY");
  auto trackColumn = container.createColumn<std::uint32_t>("trackId");

  container.reserve(
      static_cast<std::uint32_t>(tracks.size() * detector.layers.size()));

  for (std::size_t track = 0; track < tracks.size(); ++track) {
    const float cosPhi = std::cos(tracks[track].phi);
    const float sinPhi = std::sin(tracks[track].phi);
    // the toy tracks are straight, so this is the direction everywhere on one
    const std::array<float, 3> direction{cosPhi, sinPhi, tracks[track].tau};

    const std::size_t first = firstLayer.empty() ? 0 : firstLayer[track];
    for (std::size_t layer = first; layer < detector.layers.size(); ++layer) {
      const auto crossing = intersect(detector.layers[layer], tracks[track]);
      if (!crossing.has_value()) {
        continue;
      }
      const auto [r, z] = *crossing;
      const std::array<float, 3> point{r * cosPhi, r * sinPhi, z};
      const bool strip =
          detector.layers[layer].technology == GbtsLayerTechnology::Strip;

      auto sp = container.createSpacePoint();
      sp.x() = point[0];
      sp.y() = point[1];
      sp.z() = strip ? z + walk : z;
      sp.r() = r;
      sp.phi() = tracks[track].phi;
      sp.copiedFromIndex() = sp.index();
      // the dense layer index, not the GBTS layer id
      sp.extra(layerColumn) = static_cast<Experimental::GbtsLayerIndex>(layer);
      sp.extra(clusterWidthColumn) = 0.f;
      sp.extra(localPositionColumn) = 0.f;
      sp.extra(trackColumn) = static_cast<std::uint32_t>(track);
      if (!strip) {
        continue;
      }

      // strips along z, the two sensors half the gap either side of the
      // crossing and each rotated half the stereo angle about the normal
      const std::array<float, 3> across{sinPhi, -cosPhi, 0.f};
      const float half = 0.5f * kStereoAngle;
      OuterStripSpacePointCalibrationDetails details{};
      for (std::size_t side = 0; side < 2; ++side) {
        const float sign = side == 0 ? -1.f : 1.f;
        const std::array<float, 3> axis{sign * std::sin(half) * across[0],
                                        sign * std::sin(half) * across[1],
                                        std::cos(half)};
        std::array<float, 3>& halfVector =
            side == 0 ? details.innerHalfVector : details.outerHalfVector;
        for (std::size_t i = 0; i < 3; ++i) {
          halfVector[i] = axis[i] * kStripHalfLength;
        }
        if (side == 1) {
          for (std::size_t i = 0; i < 3; ++i) {
            // the crossing sits at the centre of its strip
            details.outerCenter[i] =
                point[i] + 0.5f * kModuleGap * direction[i];
            details.innerToOuterSeparation[i] = kModuleGap * direction[i];
          }
        }
      }
      sp.outerStripCalibrationDetails() = details;
    }
  }

  return container;
}

/// The seeder and everything it needs, for one toy detector.
struct SeederSetup {
  Experimental::GraphBasedTrackSeeder seeder;
  Experimental::GbtsGraphBuilder graphBuilder;
  Experimental::GbtsTrackingFilter filter;
  Experimental::GbtsRoiDescriptor roi;
  Experimental::GraphBasedTrackSeeder::Options options;
};

/// @param detector the toy detector
/// @param calibrateStrips whether to resolve a doublet's strip ends
/// @param quiet mute the loggers, for a case that drives the graph empty on
///              purpose: the log failure threshold makes the warning that says
///              so an error, and a level above it cannot be asked for either
/// @param levels chain length a seed needs, per connection
SeederSetup makeSeeder(const ToyDetector& detector,
                       const bool calibrateStrips = true,
                       const bool quiet = false,
                       const ConnectionLevels& levels = {}) {
  auto geometry = makeGeometry(detector, levels);

  const auto makeLogger = [quiet]() -> std::unique_ptr<const Logger> {
    return quiet ? getDummyLogger().clone()
                 : getDefaultLogger("GbtsTest", Logging::Level::WARNING);
  };

  Experimental::GraphBasedTrackSeeder::Config config;
  // the toy setup has no tau lookup table and no cluster widths
  config.useClusterWidthCuts = false;

  Experimental::GbtsGraphBuilder::Config graphConfig;
  graphConfig.minPt = 1_GeV;
  graphConfig.maxOuterRadius = detector.maxOuterRadius;
  graphConfig.calibrateStrips = calibrateStrips;

  return SeederSetup{
      .seeder = Experimental::GraphBasedTrackSeeder(
          Experimental::GraphBasedTrackSeeder::DerivedConfig(config), geometry,
          makeLogger()),
      .graphBuilder =
          Experimental::GbtsGraphBuilder(graphConfig, geometry, makeLogger()),
      .filter = Experimental::GbtsTrackingFilter(
          Experimental::GbtsTrackingFilter::Config{}, geometry, makeLogger()),
      .roi = Experimental::GbtsRoiDescriptor(-4.5, 4.5, -kBarrelHalfZ,
                                             kBarrelHalfZ),
      .options = Experimental::GraphBasedTrackSeeder::Options{.bFieldInZ = 2_T},
  };
}

SeedContainer runSeeding(const ToyDetector& detector,
                         const SpacePointContainer& spacePoints) {
  const SeederSetup setup = makeSeeder(detector);

  SeedContainer seeds;
  seeds.assignSpacePointContainer(spacePoints);

  setup.seeder.createSeeds(spacePoints, setup.roi, setup.graphBuilder,
                           setup.filter, setup.options, seeds);

  return seeds;
}

/// Three pixel and four strip barrel layers, so that a seed can be made of
/// strips alone.
ToyDetector deepHybridDetector() {
  ToyDetector detector{{barrelLayer(80000, 40.f), barrelLayer(81000, 80.f),
                        barrelLayer(82000, 120.f), barrelLayer(83000, 200.f),
                        barrelLayer(84000, 260.f), barrelLayer(85000, 320.f),
                        barrelLayer(86000, 380.f)},
                       {{81000, 80000},
                        {82000, 81000},
                        {83000, 82000},
                        {84000, 83000},
                        {85000, 84000},
                        {86000, 85000}},
                       450.f};
  for (std::size_t layer = 3; layer < detector.layers.size(); ++layer) {
    detector.layers[layer].technology = GbtsLayerTechnology::Strip;
  }
  return detector;
}

/// The seeding options of a pixel and strip graph.
struct HybridOptions {
  /// The filter calibrates the strips and searches the pixels inwards, then
  /// the strips outwards; off, it treats strips as pixels
  bool hybrid = true;
  ConnectionLevels levels{};
  std::uint32_t mixedMinStrips = 0;
  std::uint32_t mixedFewPixels = 4;
};

/// A seeder for a graph of pixels and strips, the doublets' strip ends always
/// resolved.
SeederSetup makeHybridSeeder(const ToyDetector& detector,
                             const HybridOptions& options) {
  auto geometry = makeGeometry(detector, options.levels);

  Experimental::GraphBasedTrackSeeder::Config config;
  config.useClusterWidthCuts = false;
  config.mixedMinStrips = options.mixedMinStrips;
  config.mixedFewPixels = options.mixedFewPixels;

  Experimental::GbtsGraphBuilder::Config graphConfig;
  graphConfig.minPt = 1_GeV;
  graphConfig.maxOuterRadius = detector.maxOuterRadius;
  graphConfig.calibrateStrips = true;

  Experimental::GbtsTrackingFilter::Config filterConfig;
  filterConfig.calibrateStrips = options.hybrid;
  filterConfig.pixelsInwardStripsOutward = options.hybrid;

  return SeederSetup{
      .seeder = Experimental::GraphBasedTrackSeeder(
          Experimental::GraphBasedTrackSeeder::DerivedConfig(config), geometry,
          getDummyLogger().clone()),
      .graphBuilder = Experimental::GbtsGraphBuilder(graphConfig, geometry,
                                                     getDummyLogger().clone()),
      .filter = Experimental::GbtsTrackingFilter(filterConfig, geometry,
                                                 getDummyLogger().clone()),
      .roi = Experimental::GbtsRoiDescriptor(-4.5, 4.5, -kBarrelHalfZ,
                                             kBarrelHalfZ),
      .options = Experimental::GraphBasedTrackSeeder::Options{.bFieldInZ = 2_T},
  };
}

SeedContainer runHybridSeeding(const ToyDetector& detector,
                               const SpacePointContainer& spacePoints,
                               const HybridOptions& options = {}) {
  const SeederSetup setup = makeHybridSeeder(detector, options);
  SeedContainer seeds;
  seeds.assignSpacePointContainer(spacePoints);
  setup.seeder.createSeeds(spacePoints, setup.roi, setup.graphBuilder,
                           setup.filter, setup.options, seeds);
  return seeds;
}

/// One line per seed, `quality:sp,sp,...`, sorted by first space point. The
/// container order is not pinned: seeds are sorted by quality with an unstable
/// sort, so ties come out differently between standard libraries.
std::string formatSeeds(const SeedContainer& seeds) {
  std::vector<std::pair<std::uint32_t, std::string>> lines;
  for (const auto& seed : seeds) {
    const auto indices = seed.spacePointIndices();
    std::ostringstream line;
    line << seed.quality() << ":";
    for (const auto index : indices) {
      line << index << ",";
    }
    lines.emplace_back(indices[0], line.str());
  }
  std::ranges::sort(lines);

  std::ostringstream os;
  for (const auto& entry : lines) {
    os << entry.second << "\n";
  }
  return os.str();
}

/// Number of hits each track left in the container.
std::vector<std::size_t> hitsPerTrack(const SpacePointContainer& spacePoints,
                                      std::size_t nTracks) {
  auto trackColumn = spacePoints.column<std::uint32_t>("trackId");
  std::vector<std::size_t> counts(nTracks, 0);
  for (const auto& sp : spacePoints) {
    counts.at(sp.extra(trackColumn)) += 1;
  }
  return counts;
}

/// Invariants that hold independently of the recorded values: a seed collects
/// hits of a single track in radial order.
void checkSeedsAreWellFormed(const SeedContainer& seeds,
                             const SpacePointContainer& spacePoints) {
  auto trackColumn = spacePoints.column<std::uint32_t>("trackId");

  for (const auto& seed : seeds) {
    const auto indices = seed.spacePointIndices();
    BOOST_REQUIRE_GE(indices.size(), 3u);

    BOOST_REQUIRE_LT(indices[0], spacePoints.size());
    const std::uint32_t track = spacePoints.at(indices[0]).extra(trackColumn);

    float previousR = -1.f;
    for (const auto index : indices) {
      BOOST_REQUIRE_LT(index, spacePoints.size());
      const auto sp = spacePoints.at(index);
      BOOST_CHECK_EQUAL(sp.extra(trackColumn), track);
      BOOST_CHECK_GT(sp.r(), previousR);
      previousR = sp.r();
    }
  }
}

/// Exactly one seed per track, holding every hit of that track.
void checkOneSeedPerTrack(const SeedContainer& seeds,
                          const SpacePointContainer& spacePoints,
                          const std::vector<Track>& tracks) {
  BOOST_CHECK_EQUAL(seeds.size(), tracks.size());
  checkSeedsAreWellFormed(seeds, spacePoints);

  auto trackColumn = spacePoints.column<std::uint32_t>("trackId");
  const std::vector<std::size_t> hits =
      hitsPerTrack(spacePoints, tracks.size());

  std::vector<std::size_t> seedsPerTrack(tracks.size(), 0);
  for (const auto& seed : seeds) {
    const auto indices = seed.spacePointIndices();
    const std::uint32_t track = spacePoints.at(indices[0]).extra(trackColumn);
    BOOST_CHECK_EQUAL(indices.size(), hits.at(track));
    seedsPerTrack.at(track) += 1;
  }
  for (const std::size_t count : seedsPerTrack) {
    BOOST_CHECK_EQUAL(count, 1u);
  }
}

}  // namespace

BOOST_AUTO_TEST_SUITE(GbtsSeeding)

// Guards the fixture itself: a broken input must not look like a regression.
BOOST_AUTO_TEST_CASE(BarrelInputIsWellFormed) {
  const ToyDetector detector = barrelDetector();
  const std::vector<Track> tracks = makeSparseTracks();
  const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);

  BOOST_CHECK_EQUAL(spacePoints.size(), tracks.size() * detector.layers.size());

  auto layerColumn =
      spacePoints.column<Experimental::GbtsLayerIndex>("gbtsLayerIndex");
  for (const auto& sp : spacePoints) {
    BOOST_CHECK_LT(sp.extra(layerColumn), detector.layers.size());
    BOOST_CHECK_LE(std::abs(sp.z()), kBarrelHalfZ);
  }
}

// The binning the geometry hands out is what an external consumer flattens
// into a device array, so it has to tile the bin numbering exactly.
BOOST_AUTO_TEST_CASE(LayerBinningTilesTheBins) {
  const ToyDetector detector = barrelDetector();
  const auto geometry = makeGeometry(detector);

  BOOST_REQUIRE_EQUAL(geometry->numLayers(), detector.layers.size());

  std::uint32_t nextBin = 0;
  for (Experimental::GbtsLayerIndex i = 0; i < geometry->numLayers(); ++i) {
    const Experimental::GbtsLayerBinning& binning = geometry->layerBinning(i);

    BOOST_CHECK_GE(binning.numBins, 1u);
    BOOST_CHECK_GT(binning.etaBinWidth, 0.f);
    // contiguous, in layer order, with no gap or overlap
    BOOST_CHECK_EQUAL(binning.firstBin, nextBin);
    nextBin += binning.numBins;

    BOOST_CHECK_EQUAL(geometry->layerDescription(i).id, detector.layers[i].id);
  }
  BOOST_CHECK_EQUAL(nextBin, geometry->numBins());

  BOOST_CHECK(!geometry->binGroups().empty());
  for (const Experimental::GbtsBinGroup& group : geometry->binGroups()) {
    BOOST_CHECK_LT(group.bin, geometry->numBins());
    for (const Experimental::GbtsBinLink& link : group.links) {
      BOOST_CHECK_LT(link.bin, geometry->numBins());
    }
  }
}

// The connections name eta bins by their index inside the layer, and the
// geometry joins only the bin pairs they list.
BOOST_AUTO_TEST_CASE(BinConnectionsJoinOnlyTheirBins) {
  const std::vector<Experimental::GbtsLayerDescription> layers =
      makeLayerDescriptions(barrelDetector());
  const Experimental::GbtsGeometry bins(
      layers, std::span<const Experimental::GbtsBinConnection>{}, kEtaBinWidth);
  BOOST_CHECK(bins.binGroups().empty());

  const Experimental::GbtsLayerIndex inner = bins.layerIndex(80000).value();
  const Experimental::GbtsLayerIndex outer = bins.layerIndex(81000).value();
  const std::uint32_t numOuterBins = bins.layerBinning(outer).numBins;

  // a hit just above z = 0, off the edge between the two middle bins, is in
  // the upper middle bin of a barrel layer, counted from the first bin of that
  // layer rather than of the whole geometry
  const std::uint32_t innerBin = bins.etaBin(inner, 1.f, 40.f);
  const std::uint32_t outerBin = bins.etaBin(outer, 1.f, 80.f);
  BOOST_CHECK_EQUAL(innerBin, bins.layerBinning(inner).numBins / 2);
  BOOST_CHECK_EQUAL(outerBin, numOuterBins / 2);
  BOOST_CHECK_GT(bins.layerBinning(outer).firstBin, 0u);

  const std::vector<Experimental::GbtsBinConnection> connections = {
      {.src = {.layer = 81000, .bin = outerBin},
       .dst = {.layer = 80000, .bin = innerBin}},
      // a bin the layer does not have is skipped
      {.src = {.layer = 81000, .bin = numOuterBins},
       .dst = {.layer = 80000, .bin = innerBin}}};
  const Experimental::GbtsGeometry geometry(layers, connections, kEtaBinWidth);

  // the outer bin gets a group too, without links
  const std::uint32_t innerBinIdx =
      geometry.layerBinning(inner).firstBin + innerBin;
  const std::uint32_t outerBinIdx =
      geometry.layerBinning(outer).firstBin + outerBin;
  BOOST_REQUIRE_EQUAL(geometry.binGroups().size(), 2u);
  for (const Experimental::GbtsBinGroup& group : geometry.binGroups()) {
    if (group.bin == innerBinIdx) {
      BOOST_REQUIRE_EQUAL(group.links.size(), 1u);
      BOOST_CHECK_EQUAL(group.links.front().bin, outerBinIdx);
    } else {
      BOOST_CHECK_EQUAL(group.bin, outerBinIdx);
      BOOST_CHECK(group.links.empty());
    }
  }
}

// A connection side without a bin stands for all bins of its layer, so it has
// to give the bin groups of the same connection with every bin listed.
BOOST_AUTO_TEST_CASE(BinConnectionWithoutBinJoinsAllBins) {
  const std::vector<Experimental::GbtsLayerDescription> layers =
      makeLayerDescriptions(barrelDetector());
  const Experimental::GbtsGeometry bins(
      layers, std::span<const Experimental::GbtsBinConnection>{}, kEtaBinWidth);
  const std::uint32_t numInnerBins =
      bins.layerBinning(bins.layerIndex(80000).value()).numBins;
  const std::uint32_t numOuterBins =
      bins.layerBinning(bins.layerIndex(81000).value()).numBins;
  const std::uint32_t innerBin = numInnerBins / 2;

  std::vector<Experimental::GbtsBinConnection> allListed;
  std::vector<Experimental::GbtsBinConnection> outerListed;
  for (std::uint32_t dstBin = 0; dstBin < numInnerBins; ++dstBin) {
    for (std::uint32_t srcBin = 0; srcBin < numOuterBins; ++srcBin) {
      allListed.push_back({.src = {.layer = 81000, .bin = srcBin},
                           .dst = {.layer = 80000, .bin = dstBin}});
      if (dstBin == innerBin) {
        outerListed.push_back({.src = {.layer = 81000, .bin = srcBin},
                               .dst = {.layer = 80000, .bin = dstBin}});
      }
    }
  }
  const std::vector<Experimental::GbtsBinConnection> layersOnly = {
      {.src = {.layer = 81000}, .dst = {.layer = 80000}}};
  const std::vector<Experimental::GbtsBinConnection> outerLayerOnly = {
      {.src = {.layer = 81000}, .dst = {.layer = 80000, .bin = innerBin}}};

  const auto checkSameGroups =
      [&](std::span<const Experimental::GbtsBinConnection> listed,
          std::span<const Experimental::GbtsBinConnection> withoutBin) {
        const Experimental::GbtsGeometry expected(layers, listed, kEtaBinWidth);
        const Experimental::GbtsGeometry actual(layers, withoutBin,
                                                kEtaBinWidth);
        BOOST_REQUIRE(!expected.binGroups().empty());
        BOOST_REQUIRE_EQUAL(actual.binGroups().size(),
                            expected.binGroups().size());
        for (std::size_t i = 0; i < expected.binGroups().size(); ++i) {
          const Experimental::GbtsBinGroup& expectedGroup =
              expected.binGroups()[i];
          const Experimental::GbtsBinGroup& actualGroup = actual.binGroups()[i];
          BOOST_CHECK_EQUAL(actualGroup.bin, expectedGroup.bin);
          BOOST_REQUIRE_EQUAL(actualGroup.links.size(),
                              expectedGroup.links.size());
          for (std::size_t j = 0; j < expectedGroup.links.size(); ++j) {
            BOOST_CHECK_EQUAL(actualGroup.links[j].bin,
                              expectedGroup.links[j].bin);
          }
        }
      };
  checkSameGroups(allListed, layersOnly);
  checkSameGroups(outerListed, outerLayerOnly);
}

// Filling the node storage from a caller's own EDM has to give the same seeds
// as the overload that fills it from a space point container.
BOOST_AUTO_TEST_CASE(SeedsFromCallerFilledNodeStorage) {
  const ToyDetector detector = barrelDetector();
  const std::vector<Track> tracks = makeSparseTracks();
  const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);

  const SeederSetup setup = makeSeeder(detector);

  Experimental::GbtsNodeStorage storage = setup.seeder.makeNodeStorage();

  // r and phi as stored, so both paths see the same numbers - deriving them
  // from x and y instead costs the last bits and the seed quality with it
  auto layerColumn =
      spacePoints.column<Experimental::GbtsLayerIndex>("gbtsLayerIndex");
  for (const auto& sp : spacePoints) {
    const std::optional<std::uint32_t> bin =
        storage.insert(sp.index(), sp.x(), sp.y(), sp.z(), sp.r(), sp.phi(),
                       sp.extra(layerColumn));
    BOOST_CHECK(bin.has_value());
  }
  storage.finalize();

  BOOST_REQUIRE_EQUAL(storage.numberOfNodes(), spacePoints.size());

  // finalize reorders by (eta bin, phi), so this has to be a permutation
  std::vector<SpacePointIndex> mapped;
  for (std::uint32_t node = 0; node < storage.numberOfNodes(); ++node) {
    mapped.push_back(storage.spacePointIndex(node));
  }
  std::ranges::sort(mapped);
  BOOST_CHECK(std::ranges::equal(
      mapped, std::views::iota(SpacePointIndex{0},
                               static_cast<SpacePointIndex>(mapped.size()))));

  SeedContainer seeds;
  seeds.assignSpacePointContainer(spacePoints);
  setup.seeder.createSeeds(storage, setup.roi, setup.graphBuilder, setup.filter,
                           setup.options, seeds);

  BOOST_CHECK_EQUAL(formatSeeds(seeds),
                    formatSeeds(runSeeding(detector, spacePoints)));
}

// Nodes with identical phi are ordered by position, so the node order does not
// depend on the order in which the caller inserts them.
BOOST_AUTO_TEST_CASE(NodeOrderIgnoresInsertionOrderAtEqualPhi) {
  const ToyDetector detector = barrelDetector();
  const SeederSetup setup = makeSeeder(detector);

  const float r = detector.layers.front().refCoord;
  const float phi = 0.25f;
  const std::array<float, 4> zs = {1.f, -2.f, 3.f, 0.5f};

  const auto nodeOrder = [&](bool reversed) {
    Experimental::GbtsNodeStorage storage = setup.seeder.makeNodeStorage();
    for (std::size_t k = 0; k < zs.size(); ++k) {
      const std::size_t i = reversed ? zs.size() - 1 - k : k;
      storage.insert(static_cast<SpacePointIndex>(i), r * std::cos(phi),
                     r * std::sin(phi), zs[i], r, phi, 0);
    }
    storage.finalize();

    std::vector<SpacePointIndex> order;
    for (std::uint32_t node = 0; node < storage.numberOfNodes(); ++node) {
      order.push_back(storage.spacePointIndex(node));
    }
    return order;
  };

  const std::vector<SpacePointIndex> forward = nodeOrder(false);
  BOOST_CHECK_EQUAL(forward.size(), zs.size());
  BOOST_CHECK(forward == nodeOrder(true));
}

// Exercise both sorting paths, buffer reuse, empty bins and stable ties.
BOOST_AUTO_TEST_CASE(NodeOrderMatchesStableSortAcrossBins) {
  const ToyDetector detector = barrelDetector();
  const SeederSetup setup = makeSeeder(detector);
  Experimental::GbtsNodeStorage storage = setup.seeder.makeNodeStorage();

  struct Node {
    SpacePointIndex index;
    std::uint32_t bin;
    float phi;
    float z;
    float r;
  };
  std::vector<Node> expected;
  constexpr std::array<std::uint32_t, 4> counts{33, 0, 32, 65};
  for (std::uint32_t k = 0; k < 65; ++k) {
    // Interleave layers and repeat positions, with distinct caller indices.
    for (std::size_t layer = 0; layer < counts.size(); ++layer) {
      if (k >= counts[layer]) {
        continue;
      }
      const auto index =
          static_cast<SpacePointIndex>(1000 + 3 * expected.size());
      const float phi = 0.1f - 0.2f * (k % 2);
      const float z = 1.f + 0.1f * ((k / 2) % 2);
      const float r = detector.layers[layer].refCoord + 0.1f * ((k / 4) % 2);
      const auto bin =
          storage.insert(index, r * std::cos(phi), r * std::sin(phi), z, r, phi,
                         static_cast<Experimental::GbtsLayerIndex>(layer));
      BOOST_REQUIRE(bin.has_value());
      expected.push_back({index, *bin, phi, z, r});
    }
  }
  storage.finalize();

  std::ranges::stable_sort(expected, {}, [](const Node& node) {
    return std::tuple(node.bin, node.phi, node.z, node.r);
  });
  BOOST_REQUIRE_EQUAL(storage.numberOfNodes(), expected.size());
  for (std::uint32_t node = 0; node < storage.numberOfNodes(); ++node) {
    BOOST_CHECK_EQUAL(storage.spacePointIndex(node), expected[node].index);
  }
}

// A slightly curved track crosses the phi seam in either direction.
BOOST_AUTO_TEST_CASE(SeedsAcrossPhiWrapAround) {
  const ToyDetector detector = barrelDetector();
  const std::vector<Track> tracks{{.phi = 0.f, .tau = 0.2f}};
  for (const float rotation : {0.f, std::numbers::pi_v<float>}) {
    for (const float direction : {-1.f, 1.f}) {
      SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);
      for (auto sp : spacePoints) {
        const float phi =
            rotation +
            direction * 0.0002f * (static_cast<float>(sp.index()) - 1.5f);
        sp.x() = sp.r() * std::cos(phi);
        sp.y() = sp.r() * std::sin(phi);
        sp.phi() = std::atan2(sp.y(), sp.x());
      }
      const SeedContainer seeds = runSeeding(detector, spacePoints);
      checkOneSeedPerTrack(seeds, spacePoints, tracks);
    }
  }
}

// An edge keeps every inner neighbour that passes the linking cuts, however
// many there are: here eight inner hits a few micrometres apart all continue
// the same outer edge.
BOOST_AUTO_TEST_CASE(EdgesKeepEveryInnerNeighbour) {
  const ToyDetector detector = barrelDetector();
  const SeederSetup setup = makeSeeder(detector);

  const Track track{.phi = 0.3f, .tau = 0.2f};
  constexpr std::size_t nInner = 8;

  Experimental::GbtsNodeStorage storage = setup.seeder.makeNodeStorage();
  SpacePointIndex index = 0;
  const auto insert = [&](std::size_t layer, float dz) {
    const float r = detector.layers[layer].refCoord;
    storage.insert(index, r * std::cos(track.phi), r * std::sin(track.phi),
                   r * track.tau + dz, r, track.phi,
                   static_cast<Experimental::GbtsLayerIndex>(layer));
    index++;
  };
  // the hit on layer 3 links the outer edge on outwards, without which the
  // graph builder treats its inner node as isolated
  insert(1, 0.f);
  insert(2, 0.f);
  insert(3, 0.f);
  for (std::size_t k = 0; k < nInner; ++k) {
    insert(0, 0.002f * static_cast<float>(k));
  }
  storage.finalize();

  const Experimental::GbtsGraph graph = setup.graphBuilder.buildTheGraph(
      setup.roi, storage, setup.options.bFieldInZ);

  const auto nEdges = static_cast<std::uint32_t>(graph.edgeStorage.size());
  BOOST_REQUIRE_EQUAL(graph.neighbourOffsets.size(), nEdges + 1);
  BOOST_CHECK_EQUAL(graph.neighbours.size(), graph.neighbourOffsets.back());

  // the outer edge runs from the hit on layer 1 (index 0) to the one on
  // layer 2 (index 1)
  std::optional<std::uint32_t> outer;
  for (std::uint32_t e = 0; e < nEdges; ++e) {
    const Experimental::GbtsEdge& edge = graph.edgeStorage[e];
    if (storage.spacePointIndex(edge.n1) == 0 &&
        storage.spacePointIndex(edge.n2) == 1) {
      outer = e;
    }
  }
  BOOST_REQUIRE(outer.has_value());

  const auto inner = graph.innerNeighbours(*outer);
  BOOST_CHECK_EQUAL(inner.size(), nInner);
  for (const std::uint32_t e : inner) {
    BOOST_REQUIRE_LT(e, nEdges);
    // a link joins two edges through their common node
    BOOST_CHECK_EQUAL(graph.edgeStorage[e].n2, graph.edgeStorage[*outer].n1);
  }
}

// The graph builder drops the edges whose longest chain outwards stays below
// the level a seed needs, less the steps a chain can still go further in from
// their inner node's bin. Of the 1248 edges these tracks make, 1004 reach it.
BOOST_AUTO_TEST_CASE(GraphPrunesEdgesBelowTheirBinLevel) {
  const ToyDetector detector = barrelDetector();
  const SpacePointContainer spacePoints =
      makeSpacePoints(detector, makeMixedLengthTracks());
  const SeederSetup setup = makeSeeder(detector);

  // a seed needs three edges: a chain from the innermost layer needs all
  // three, one from the next layer two, the others are not pruned
  const std::array<std::uint32_t, 4> layerMinLevel = {3, 2, 1, 1};

  Experimental::GbtsNodeStorage storage = setup.seeder.makeNodeStorage();
  const auto layerColumn =
      spacePoints.column<Experimental::GbtsLayerIndex>("gbtsLayerIndex");
  storage.extend(spacePoints, layerColumn,
                 spacePoints.column<float>("clusterWidth"),
                 spacePoints.column<float>("localPositionY"));
  storage.finalize();
  const Experimental::GbtsGraph graph = setup.graphBuilder.buildTheGraph(
      setup.roi, storage, setup.options.bFieldInZ);

  // the inner neighbours of an edge are created after it
  const auto nEdges = static_cast<std::uint32_t>(graph.edgeStorage.size());
  std::vector<std::uint32_t> level(nEdges, 1);
  for (std::uint32_t e = 0; e < nEdges; ++e) {
    for (const std::uint32_t inner : graph.innerNeighbours(e)) {
      level[inner] = std::max(level[inner], level[e] + 1);
    }
  }

  BOOST_CHECK_EQUAL(nEdges, 1004u);
  for (std::uint32_t e = 0; e < nEdges; ++e) {
    const std::uint32_t sp1 = storage.spacePointIndex(graph.edgeStorage[e].n1);
    BOOST_CHECK_GE(level[e],
                   layerMinLevel.at(spacePoints.at(sp1).extra(layerColumn)));
  }
}

// One seed per track, all four hits, in radial order.
BOOST_AUTO_TEST_CASE(SeedsFromSeparatedTracks) {
  const ToyDetector detector = barrelDetector();
  const std::vector<Track> tracks = makeSparseTracks();
  const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);

  const SeedContainer seeds = runSeeding(detector, spacePoints);

  checkOneSeedPerTrack(seeds, spacePoints, tracks);

  const std::string expected =
      "-10.5:0,1,2,3,\n"
      "-10.5:4,5,6,7,\n"
      "-10.5:8,9,10,11,\n"
      "-10.5:12,13,14,15,\n"
      "-10.5:16,17,18,19,\n"
      "-10.5:20,21,22,23,\n"
      "-10.5:24,25,26,27,\n"
      "-10.5:28,29,30,31,\n"
      "-10.5:32,33,34,35,\n"
      "-10.5:36,37,38,39,\n"
      "-10.5:40,41,42,43,\n"
      "-10.5:44,45,46,47,\n";
  BOOST_CHECK_EQUAL(formatSeeds(seeds), expected);
}

// A seed has at least three space points, so no connection may ask for a
// chain shorter than two edges.
BOOST_AUTO_TEST_CASE(GeometryRejectsSeedLevelsBelowTheSmallest) {
  const ToyDetector detector = barrelDetector();
  BOOST_CHECK_THROW(makeGeometry(detector, {.level = static_cast<std::uint8_t>(
                                                kSmallestMinSeedLevel - 1),
                                            .byInnerLayer = {}}),
                    std::invalid_argument);
  BOOST_CHECK_NO_THROW(makeGeometry(
      detector, {.level = kSmallestMinSeedLevel, .byInnerLayer = {}}));
}

// A chain needs the level of the connection its innermost edge is on: without
// the innermost layer, the tracks leave chains of two edges from the next one.
BOOST_AUTO_TEST_CASE(SeedLevelOfTheInnermostConnection) {
  ToyDetector detector = barrelDetector();
  detector.layers.erase(detector.layers.begin());
  detector.links.erase(detector.links.begin());
  const std::vector<Track> tracks = makeSparseTracks();
  const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);

  const auto numSeeds = [&](const ConnectionLevels& levels) {
    const SeederSetup setup =
        makeSeeder(detector, true, /*quiet=*/true, levels);
    // the z0 histogram cut on the now innermost layer asks for a third edge
    Experimental::GbtsGraphBuilder::Config graphConfig =
        setup.graphBuilder.config();
    graphConfig.z0HistogramMaxBarrelOrder = -1;
    const Experimental::GbtsGraphBuilder graphBuilder(
        graphConfig, makeGeometry(detector, levels), getDummyLogger().clone());
    SeedContainer seeds;
    seeds.assignSpacePointContainer(spacePoints);
    setup.seeder.createSeeds(spacePoints, setup.roi, graphBuilder, setup.filter,
                             setup.options, seeds);
    return seeds.size();
  };

  BOOST_CHECK_EQUAL(numSeeds({}), 0u);
  BOOST_CHECK_EQUAL(
      numSeeds({.level = 3, .byInnerLayer = {{82000, kSmallestMinSeedLevel}}}),
      0u);
  BOOST_CHECK_EQUAL(
      numSeeds({.level = 3, .byInnerLayer = {{81000, kSmallestMinSeedLevel}}}),
      tracks.size());
}

// Dense tracks put several candidates per node into the sliding window.
BOOST_AUTO_TEST_CASE(SeedsFromDenseTracks) {
  const ToyDetector detector = barrelDetector();
  const std::vector<Track> tracks = makeDenseTracks();
  const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);

  const SeedContainer seeds = runSeeding(detector, spacePoints);

  // dumped rather than pinned: under heavy branching which candidates survive
  // depends on float rounding and differs between platforms
  BOOST_TEST_MESSAGE("dense seeds:\n" << formatSeeds(seeds));

  // clone removal resolves the branching back to one complete seed per track
  checkOneSeedPerTrack(seeds, spacePoints, tracks);
}

// Guards the forward fixture: every track must reach the four layers a seed
// needs, and the tau range must straddle the barrel-endcap transition.
BOOST_AUTO_TEST_CASE(ForwardInputIsWellFormed) {
  const ToyDetector detector = forwardDetector();
  const std::vector<Track> tracks = makeForwardTracks();
  const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);

  for (const std::size_t count : hitsPerTrack(spacePoints, tracks.size())) {
    BOOST_CHECK_GE(count, 4u);
  }

  auto layerColumn =
      spacePoints.column<Experimental::GbtsLayerIndex>("gbtsLayerIndex");
  auto trackColumn = spacePoints.column<std::uint32_t>("trackId");

  std::vector<bool> hasBarrel(tracks.size(), false);
  std::vector<bool> hasEndcap(tracks.size(), false);
  for (const auto& sp : spacePoints) {
    const LayerSpec& layer = detector.layers.at(sp.extra(layerColumn));
    const std::uint32_t track = sp.extra(trackColumn);
    if (layer.type == GbtsLayerType::Barrel) {
      hasBarrel[track] = true;
      BOOST_CHECK_LE(std::abs(sp.z()), kBarrelHalfZ);
    } else {
      hasEndcap[track] = true;
      BOOST_CHECK_GE(sp.r(), kDiscMinR);
      BOOST_CHECK_LE(sp.r(), kDiscMaxR);
    }
  }

  auto isSet = [](bool value) { return value; };
  BOOST_CHECK(std::ranges::all_of(hasEndcap, isSet));
  BOOST_CHECK(std::ranges::any_of(hasBarrel, isSet));
  BOOST_CHECK(!std::ranges::all_of(hasBarrel, isSet));
}

// Covers the endcap eta binning and the barrel-endcap and endcap-endcap bin
// compatibility. The layer type branches in the tracking filter and in the
// triplet cuts also run, but ideal tracks pass every cut by the same margin, so
// a change there does not move these values.
BOOST_AUTO_TEST_CASE(SeedsFromForwardTracks) {
  const ToyDetector detector = forwardDetector();
  const std::vector<Track> tracks = makeForwardTracks();
  const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);

  const SeedContainer seeds = runSeeding(detector, spacePoints);

  checkOneSeedPerTrack(seeds, spacePoints, tracks);

  // the five hit seeds are the tracks that clear the barrel early enough to
  // cross all four discs
  const std::string expected =
      "-10.5:0,1,2,3,\n"
      "-11.2:4,5,6,7,8,\n"
      "-11.2:9,10,11,12,13,\n"
      "-11.2:14,15,16,17,18,\n"
      "-11.2:19,20,21,22,23,\n"
      "-10.5:24,25,26,27,\n"
      "-10.5:28,29,30,31,\n"
      "-10.5:32,33,34,35,\n"
      "-10.5:36,37,38,39,\n"
      "-11.2:40,41,42,43,44,\n"
      "-11.2:45,46,47,48,49,\n"
      "-11.2:50,51,52,53,54,\n"
      "-11.2:55,56,57,58,59,\n"
      "-10.5:60,61,62,63,\n"
      "-10.5:64,65,66,67,\n"
      "-10.5:68,69,70,71,\n";
  BOOST_CHECK_EQUAL(formatSeeds(seeds), expected);
}

// Dense forward tracks add the endcap combinatorics on top.
BOOST_AUTO_TEST_CASE(SeedsFromDenseForwardTracks) {
  const ToyDetector detector = forwardDetector();
  const std::vector<Track> tracks = makeDenseForwardTracks();
  const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);

  const SeedContainer seeds = runSeeding(detector, spacePoints);

  BOOST_TEST_MESSAGE("dense forward seeds:\n" << formatSeeds(seeds));

  checkOneSeedPerTrack(seeds, spacePoints, tracks);
}

// The walk throws off the tau of every doublet through the point, and the
// linking stage rejects on it long before the tracking filter does. 3 mm is
// clear of both ends: the triplet tau ratio gives up past 1.9 mm, the filter's
// chi2 against the nominal positions past 4.4 mm.
BOOST_AUTO_TEST_CASE(StripLayersNeedTheirPairResolved) {
  const std::vector<Track> tracks = makeSparseTracks();
  constexpr float kWalk = 3.f;
  constexpr std::size_t kFirstStripLayer = 2;

  ToyDetector detector = barrelDetector();
  for (std::size_t layer = kFirstStripLayer; layer < detector.layers.size();
       ++layer) {
    detector.layers[layer].technology = GbtsLayerTechnology::Strip;
  }

  const auto seed = [&](const float walk, const bool calibrate) {
    const SpacePointContainer spacePoints =
        makeStripSpacePoints(detector, tracks, walk);
    // a graph with no connections is the point of the unresolved case, so the
    // warning that says so is not one here
    const SeederSetup setup = makeSeeder(detector, calibrate, /*quiet=*/true);
    SeedContainer seeds;
    seeds.assignSpacePointContainer(spacePoints);
    setup.seeder.createSeeds(spacePoints, setup.roi, setup.graphBuilder,
                             setup.filter, setup.options, seeds);
    return seeds.size();
  };

  // a pair that has not walked is seeded either way
  BOOST_CHECK_EQUAL(seed(0.f, false), tracks.size());
  BOOST_CHECK_EQUAL(seed(0.f, true), tracks.size());

  // unresolved, the walk loses every seed; resolved, it loses none
  BOOST_CHECK_EQUAL(seed(kWalk, false), 0u);
  BOOST_CHECK_EQUAL(seed(kWalk, true), tracks.size());
}

// A stored strip space point is off along its strips by the walk. The doublets
// resolve it either way, but fitted as stored the filter refuses the path once
// the walk is a few mm. Calibrated with the path's own direction it keeps every
// hit at no cost in chi2, and with the pixels searched first the seeds and
// their quality stay the same however far the strips walk.
BOOST_AUTO_TEST_CASE(HybridSeedsKeepWalkedStrips) {
  const ToyDetector detector = deepHybridDetector();
  // |tau| below 150/380 keeps every hit inside the barrel z bounds
  const std::vector<Track> tracks = makeTracks(
      12, -std::numbers::pi_v<float>, std::numbers::pi_v<float>, -0.38f, 0.38f);

  const SpacePointContainer unwalked =
      makeStripSpacePoints(detector, tracks, 0.f);
  const SeedContainer reference = runHybridSeeding(detector, unwalked);
  checkOneSeedPerTrack(reference, unwalked, tracks);

  // the same hits in the same order, so the same space point indices
  for (const float walk : {3.f, 8.f, 20.f}) {
    const SpacePointContainer spacePoints =
        makeStripSpacePoints(detector, tracks, walk);
    const SeedContainer seeds = runHybridSeeding(detector, spacePoints);
    BOOST_TEST_CONTEXT("walk " << walk) {
      checkOneSeedPerTrack(seeds, spacePoints, tracks);
      BOOST_CHECK_EQUAL(formatSeeds(seeds), formatSeeds(reference));
    }
  }

  const SpacePointContainer walked =
      makeStripSpacePoints(detector, tracks, 8.f);
  BOOST_CHECK_EQUAL(
      runHybridSeeding(detector, walked, {.hybrid = false}).size(), 0u);
}

// Chains of strips alone are searched inwards as before, and do not step into
// an edge ending on a pixel: a strip chain ends at its innermost strip edge
// even with a pixel further in, which on its own makes no pixel path.
BOOST_AUTO_TEST_CASE(HybridSeedsStripChains) {
  const ToyDetector detector = deepHybridDetector();
  constexpr std::size_t kFirstStripLayer = 3;
  const std::vector<Track> tracks = makeTracks(
      12, -std::numbers::pi_v<float>, std::numbers::pi_v<float>, -0.38f, 0.38f);

  // no pixel hits: one seed of all four strips per track, the same however far
  // the strips walk, as the path's first edge is calibrated too
  const std::vector<std::size_t> stripsOnly(tracks.size(), kFirstStripLayer);
  const SpacePointContainer unwalked =
      makeStripSpacePoints(detector, tracks, 0.f, stripsOnly);
  const SeedContainer reference = runHybridSeeding(detector, unwalked);
  checkOneSeedPerTrack(reference, unwalked, tracks);
  for (const float walk : {3.f, 8.f, 20.f}) {
    const SpacePointContainer strips =
        makeStripSpacePoints(detector, tracks, walk, stripsOnly);
    BOOST_TEST_CONTEXT("walk " << walk) {
      BOOST_CHECK_EQUAL(formatSeeds(runHybridSeeding(detector, strips)),
                        formatSeeds(reference));
    }
  }

  // the outermost pixel hit too: still the four strips, without the pixel
  const std::vector<std::size_t> onePixel(tracks.size(), kFirstStripLayer - 1);
  const SpacePointContainer spacePoints =
      makeStripSpacePoints(detector, tracks, 3.f, onePixel);
  const SeedContainer seeds = runHybridSeeding(detector, spacePoints);
  checkSeedsAreWellFormed(seeds, spacePoints);
  BOOST_CHECK_EQUAL(seeds.size(), tracks.size());
  const auto layerColumn =
      spacePoints.column<Experimental::GbtsLayerIndex>("gbtsLayerIndex");
  for (const auto& seed : seeds) {
    BOOST_CHECK_EQUAL(seed.spacePointIndices().size(), 4u);
    for (const auto index : seed.spacePointIndices()) {
      BOOST_CHECK_GE(spacePoints.at(index).extra(layerColumn),
                     kFirstStripLayer);
    }
  }
}

// The level a seed needs is the one of its innermost connection, also for the
// strips picked up outwards from a pixel path and for the chains of strips
// alone.
BOOST_AUTO_TEST_CASE(HybridSeedLevelOfTheInnermostConnection) {
  const ToyDetector detector = deepHybridDetector();
  // three pixels each, then leaving the barrel after one and four strips
  const std::vector<Track> tracks = {{.phi = 1.5f, .tau = 0.65f},
                                     {.phi = 2.5f, .tau = 0.3f}};
  const SpacePointContainer spacePoints =
      makeStripSpacePoints(detector, tracks, 0.f);
  const auto trackColumn = spacePoints.column<std::uint32_t>("trackId");

  const auto seedSizes = [&](const ConnectionLevels& levels) {
    const SeedContainer seeds =
        runHybridSeeding(detector, spacePoints, {.levels = levels});
    checkSeedsAreWellFormed(seeds, spacePoints);
    std::vector<std::size_t> sizes(tracks.size(), 0);
    for (const auto& seed : seeds) {
      const auto indices = seed.spacePointIndices();
      std::size_t& size =
          sizes.at(spacePoints.at(indices[0]).extra(trackColumn));
      BOOST_CHECK_EQUAL(size, 0u);
      size = indices.size();
    }
    return sizes;
  };

  using Sizes = std::vector<std::size_t>;
  BOOST_CHECK(seedSizes({}) == (Sizes{4, 7}));
  BOOST_CHECK(seedSizes({.byInnerLayer = {{80000, 4}}}) == (Sizes{0, 7}));
  // the connections further out do not matter for a chain from the pixels
  BOOST_CHECK(seedSizes({.level = 4, .byInnerLayer = {{80000, 3}}}) ==
              (Sizes{4, 7}));

  // four strips and no pixels: the innermost strip connection decides
  const std::vector<Track> central = {tracks[1]};
  const std::vector<std::size_t> stripsOnly = {3};
  const SpacePointContainer strips =
      makeStripSpacePoints(detector, central, 0.f, stripsOnly);
  const auto numStripSeeds = [&](const ConnectionLevels& levels) {
    return runHybridSeeding(detector, strips, {.levels = levels}).size();
  };
  BOOST_CHECK_EQUAL(numStripSeeds({.byInnerLayer = {{80000, 4}}}), 1u);
  BOOST_CHECK_EQUAL(numStripSeeds({.byInnerLayer = {{83000, 4}}}), 0u);
}

// A mixed path with fewer than mixedFewPixels pixels needs mixedMinStrips
// strips; short of them, the pixels make the seed on their own. The same with
// the strips searched inwards with the pixels.
BOOST_AUTO_TEST_CASE(HybridMixedPathsNeedTheirStrips) {
  const ToyDetector detector = deepHybridDetector();
  // three pixels each, then leaving the barrel after one, two and four strips
  const std::vector<Track> tracks = {{.phi = 0.5f, .tau = 0.65f},
                                     {.phi = 1.5f, .tau = 0.5f},
                                     {.phi = 2.5f, .tau = 0.3f}};
  const SpacePointContainer spacePoints =
      makeStripSpacePoints(detector, tracks, 0.f);
  const auto trackColumn = spacePoints.column<std::uint32_t>("trackId");

  const auto seedSizes = [&](const std::uint32_t mixedMinStrips,
                             const std::uint32_t mixedFewPixels,
                             const bool hybrid) {
    // a pixel path of two edges is a seed of its own
    const SeedContainer seeds =
        runHybridSeeding(detector, spacePoints,
                         {.hybrid = hybrid,
                          .levels = {.level = 2},
                          .mixedMinStrips = mixedMinStrips,
                          .mixedFewPixels = mixedFewPixels});
    checkSeedsAreWellFormed(seeds, spacePoints);
    std::vector<std::size_t> sizes(tracks.size(), 0);
    for (const auto& seed : seeds) {
      const auto indices = seed.spacePointIndices();
      BOOST_CHECK_EQUAL(sizes.at(spacePoints.at(indices[0]).extra(trackColumn)),
                        0u);
      sizes.at(spacePoints.at(indices[0]).extra(trackColumn)) = indices.size();
    }
    return sizes;
  };

  using Sizes = std::vector<std::size_t>;
  for (const bool hybrid : {true, false}) {
    BOOST_TEST_CONTEXT("hybrid " << hybrid) {
      BOOST_CHECK(seedSizes(0, 4, hybrid) == (Sizes{4, 5, 7}));
      BOOST_CHECK(seedSizes(2, 4, hybrid) == (Sizes{3, 5, 7}));
      BOOST_CHECK(seedSizes(3, 4, hybrid) == (Sizes{3, 3, 7}));
      // three pixels are not few once mixedFewPixels is three
      BOOST_CHECK(seedSizes(3, 3, hybrid) == (Sizes{4, 5, 7}));
    }
  }
}

BOOST_AUTO_TEST_CASE(AdaptiveTauRatioCuts) {
  using Experimental::GbtsBinConnection;

  const auto layer = [](Experimental::GbtsExperimentLayerId id,
                        GbtsLayerType type, GbtsLayerTechnology technology,
                        float refCoord) {
    Experimental::GbtsLayerDescription description;
    description.id = id;
    description.type = type;
    description.technology = technology;
    description.refCoord = refCoord;
    return description;
  };
  // listed out of radial order, so the barrel order has to be derived
  const std::vector<Experimental::GbtsLayerDescription> layers = {
      layer(2, GbtsLayerType::Barrel, GbtsLayerTechnology::Pixel, 100.f),
      layer(1, GbtsLayerType::Barrel, GbtsLayerTechnology::Pixel, 50.f),
      layer(3, GbtsLayerType::Barrel, GbtsLayerTechnology::Pixel, 150.f),
      layer(4, GbtsLayerType::Endcap, GbtsLayerTechnology::Pixel, 400.f),
      layer(5, GbtsLayerType::Barrel, GbtsLayerTechnology::Strip, 400.f),
  };

  std::vector<GbtsBinConnection> connections = {
      {.src = {.layer = 2}, .dst = {.layer = 1}},  // adjacent
      {.src = {.layer = 3}, .dst = {.layer = 1}},  // skips a layer
      {.src = {.layer = 4}, .dst = {.layer = 3}},  // leaves the barrel
      {.src = {.layer = 4}, .dst = {.layer = 4}},  // off the barrel
      {.src = {.layer = 5},
       .dst = {.layer = 3}},  // leaves the barrel onto a strip
  };
  const Experimental::GbtsAdaptiveTauRatioCuts cuts;
  Experimental::assignAdaptiveTauRatioCuts(connections, layers, cuts);

  const float base = cuts.tauRatioCut;
  const float corr = cuts.tauRatioCorr;
  const float strip = cuts.tauRatioCorrStrip;
  const std::vector<std::pair<float, float>> expected = {
      {base, base}, {base + corr, base + corr},          {base, base + corr},
      {base, base}, {base + strip, base + corr + strip},
  };
  for (std::size_t i = 0; i < connections.size(); ++i) {
    BOOST_CHECK_CLOSE(connections[i].tauRatioCutInner, expected[i].first, 1e-4);
    BOOST_CHECK_CLOSE(connections[i].tauRatioCutOuter, expected[i].second,
                      1e-4);
  }
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace Acts::Test
