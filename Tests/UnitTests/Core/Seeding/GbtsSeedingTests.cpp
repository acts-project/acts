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
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/MagneticField/ConstantBField.hpp"
#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/Seeding/GbtsBinConnection.hpp"
#include "Acts/Seeding/GbtsBinConnectionTool.hpp"
#include "Acts/Seeding/GbtsGeometry.hpp"
#include "Acts/Seeding/GbtsLayerDescriptions.hpp"
#include "Acts/Seeding/GbtsProfiler.hpp"
#include "Acts/Seeding/GbtsSeedFit.hpp"
#include "Acts/Seeding/GbtsSpacePoint.hpp"
#include "Acts/Seeding/GraphBasedTrackSeeder.hpp"
#include "Acts/Seeding/detail/GbtsGraphBuilder.hpp"
#include "Acts/Seeding/detail/GbtsNodeStorage.hpp"
#include "Acts/Surfaces/Surface.hpp"
#include "ActsTests/CommonHelpers/CylindricalTrackingGeometry.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <memory>
#include <numbers>
#include <optional>
#include <ranges>
#include <set>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <type_traits>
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

/// Half-length in z of every barrel layer, reused as the z0 range.
constexpr float kBarrelHalfZ = 150.f;

/// Radial extent of every endcap disc.
constexpr float kDiscMinR = 30.f;
constexpr float kDiscMaxR = 220.f;

/// Eta bin width the layers are split into, as in ATLAS'
/// createLinkingScheme.py.
constexpr float kEtaBinWidth = 0.2f;

constexpr std::uint8_t kSmallestMinEdges =
    Experimental::GbtsBinConnection::kSmallestMinEdges;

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
  /// Half length of the modules along eta.
  float moduleHalfLengthEta{10.f};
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

/// Layers plus the connector links between them, outer to inner.
struct ToyDetector {
  std::vector<LayerSpec> layers;
  std::vector<std::pair<Experimental::GbtsExperimentLayerId,
                        Experimental::GbtsExperimentLayerId>>
      links;
};

ToyDetector barrelDetector() {
  return {{barrelLayer(80000, 40.f), barrelLayer(81000, 80.f),
           barrelLayer(82000, 120.f), barrelLayer(83000, 160.f)},
          {{81000, 80000}, {82000, 81000}, {83000, 82000}}};
}

/// Barrel plus both endcaps. The discs are spaced so that every track in the
/// tau range of makeForwardTracks crosses at least four layers.
ToyDetector forwardDetector() {
  constexpr std::array<float, 4> discZ = {200.f, 260.f, 320.f, 380.f};

  ToyDetector detector = barrelDetector();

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

/// The `minEdges` of the connections of a toy detector.
struct ConnectionLevels {
  /// Level of a connection whose inner layer is not in `byInnerLayer`
  std::uint8_t level = 3;
  /// Level per inner layer id of the connection
  std::map<Experimental::GbtsExperimentLayerId, std::uint8_t> byInnerLayer;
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
    layer.moduleHalfLengthEta = spec.moduleHalfLengthEta;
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
  for (const auto& [outer, inner] : detector.links) {
    const auto level = levels.byInnerLayer.find(inner);
    const std::uint8_t minEdges =
        level != levels.byInnerLayer.end() ? level->second : levels.level;
    for (std::uint32_t innerBin = 0; innerBin < numBins(inner); ++innerBin) {
      for (std::uint32_t outerBin = 0; outerBin < numBins(outer); ++outerBin) {
        connections.push_back({.outer = {.layer = outer, .bin = outerBin},
                               .inner = {.layer = inner, .bin = innerBin},
                               .minEdges = minEdges});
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
  auto localPositionColumn = container.createColumn<float>("localPositionEta");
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
/// @return the space points
SpacePointContainer makeStripSpacePoints(const ToyDetector& detector,
                                         const std::vector<Track>& tracks,
                                         float walk) {
  SpacePointContainer container(
      SpacePointColumns::CopiedFromIndex | SpacePointColumns::X |
      SpacePointColumns::Y | SpacePointColumns::Z | SpacePointColumns::R |
      SpacePointColumns::Phi | SpacePointColumns::StripCalibrationDetails);

  auto layerColumn =
      container.createColumn<Experimental::GbtsLayerIndex>("gbtsLayerIndex");
  auto clusterWidthColumn = container.createColumn<float>("clusterWidth");
  auto localPositionColumn = container.createColumn<float>("localPositionEta");
  auto trackColumn = container.createColumn<std::uint32_t>("trackId");

  container.reserve(
      static_cast<std::uint32_t>(tracks.size() * detector.layers.size()));

  for (std::size_t track = 0; track < tracks.size(); ++track) {
    const float cosPhi = std::cos(tracks[track].phi);
    const float sinPhi = std::sin(tracks[track].phi);
    // the toy tracks are straight, so this is the direction everywhere on one
    const std::array<float, 3> direction{cosPhi, sinPhi, tracks[track].tau};

    for (std::size_t layer = 0; layer < detector.layers.size(); ++layer) {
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

/// The space points as the seeder takes them. They point to the stereo pairs
/// of the container.
std::vector<Experimental::GbtsSpacePoint> gbtsSpacePoints(
    const SpacePointContainer& spacePoints) {
  const auto layerColumn =
      spacePoints.column<Experimental::GbtsLayerIndex>("gbtsLayerIndex");
  const auto clusterWidthColumn = spacePoints.column<float>("clusterWidth");
  const auto localPositionColumn =
      spacePoints.column<float>("localPositionEta");
  const bool strips =
      spacePoints.hasColumns(SpacePointColumns::StripCalibrationDetails);

  std::vector<Experimental::GbtsSpacePoint> result;
  result.reserve(spacePoints.size());
  for (const auto& sp : spacePoints) {
    result.push_back(
        {.index = sp.index(),
         .x = sp.x(),
         .y = sp.y(),
         .z = sp.z(),
         .r = sp.r(),
         .phi = sp.phi(),
         .layer = sp.extra(layerColumn),
         .clusterWidth = sp.extra(clusterWidthColumn),
         .localPositionEta = sp.extra(localPositionColumn),
         .strip = strips ? &sp.outerStripCalibrationDetails() : nullptr});
  }
  return result;
}

using SeederConfig = Experimental::GraphBasedTrackSeeder::Config;

/// The seeder and everything it needs, for one toy detector.
struct SeederSetup {
  std::shared_ptr<const Experimental::GbtsGeometry> geometry;
  SeederConfig config;
  Experimental::GraphBasedTrackSeeder seeder;
  Experimental::GraphBasedTrackSeeder::Options options;

  /// The nodes the seeder makes, for the tests looking into them.
  Experimental::detail::GbtsNodeStorage makeNodes(
      const std::span<const Experimental::GbtsSpacePoint> spacePoints) const {
    return Experimental::detail::GbtsNodeStorage(config.clusterWidth, *geometry,
                                                 spacePoints);
  }

  /// The graph the seeder builds, for the tests looking into it.
  Experimental::detail::GbtsGraph buildTheGraph(
      const Experimental::detail::GbtsNodeStorage& storage) const {
    return Experimental::detail::GbtsGraphBuilder(
               config.graph, config.minPt, geometry, getDummyLogger().clone())
        .buildTheGraph(storage, options.bFieldInZ);
  }
};

/// @param detector the toy detector
/// @param config the seeder configuration, the default one seeds from 1 GeV on
/// @param quiet mute the loggers, for a case that drives the graph empty on
///              purpose: the log failure threshold makes the warning that says
///              so an error, and a level above it cannot be asked for either
/// @param levels chain length a seed needs, per connection
/// @param linkField field filled into the bin links, which without it take the
///                  one of the options
SeederSetup makeSeeder(const ToyDetector& detector,
                       const SeederConfig& config = {},
                       const bool quiet = false,
                       const ConnectionLevels& levels = {},
                       const MagneticFieldProvider* linkField = nullptr) {
  auto geometry = makeGeometry(detector, levels);
  if (linkField != nullptr) {
    geometry->fillLinkFieldAndMaterial(
        linkField, MagneticFieldContext{}, nullptr,
        GeometryContext::dangerouslyDefaultConstruct());
  }

  return SeederSetup{
      .geometry = geometry,
      .config = config,
      .seeder = Experimental::GraphBasedTrackSeeder(
          config, geometry,
          quiet ? getDummyLogger().clone()
                : getDefaultLogger("GbtsTest", Logging::Level::WARNING)),
      .options = Experimental::GraphBasedTrackSeeder::Options{.bFieldInZ = 2_T},
  };
}

SeedContainer runSeeding(const ToyDetector& detector,
                         const SpacePointContainer& spacePoints) {
  const SeederSetup setup = makeSeeder(detector);

  SeedContainer seeds;
  seeds.assignSpacePointContainer(spacePoints);

  setup.seeder.createSeeds(gbtsSpacePoints(spacePoints), setup.options, seeds);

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
      {.outer = {.layer = 81000, .bin = outerBin},
       .inner = {.layer = 80000, .bin = innerBin}},
      // a bin the layer does not have is skipped
      {.outer = {.layer = 81000, .bin = numOuterBins},
       .inner = {.layer = 80000, .bin = innerBin}}};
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

// A detector symmetric in z gives every trained connection a mirrored one: a
// barrel layer is its own mirror image, with its bins in the opposite order.
BOOST_AUTO_TEST_CASE(ConnectionToolMirrorsTheConnections) {
  const auto geometry = std::make_shared<const Experimental::GbtsGeometry>(
      makeLayerDescriptions(forwardDetector()),
      std::span<const Experimental::GbtsBinConnection>{}, kEtaBinWidth);
  const auto numBins = [&](const Experimental::GbtsExperimentLayerId id) {
    return geometry->layerBinning(geometry->layerIndex(id).value()).numBins;
  };

  Experimental::GbtsBinConnectionTool tool({.doSymmetrization = true},
                                           geometry);
  const std::vector<Experimental::GbtsLayerBin> track = {
      {.layer = 80000, .bin = 1u}, {.layer = 90000, .bin = 0u}};
  tool.addTrack(track);

  const std::vector<Experimental::GbtsBinConnection> connections =
      tool.createConnectionTable();
  BOOST_REQUIRE_EQUAL(connections.size(), 2u);
  const auto isListed = [&](const Experimental::GbtsLayerBin& outer,
                            const Experimental::GbtsLayerBin& inner) {
    return std::ranges::any_of(connections, [&](const auto& c) {
      return c.outer == outer && c.inner == inner;
    });
  };
  BOOST_CHECK(isListed(track[1], track[0]));
  BOOST_CHECK(isListed({.layer = 70000, .bin = numBins(70000) - 1},
                       {.layer = 80000, .bin = numBins(80000) - 2}));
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
  for (std::uint32_t i = 0; i < numInnerBins; ++i) {
    for (std::uint32_t j = 0; j < numOuterBins; ++j) {
      allListed.push_back({.outer = {.layer = 81000, .bin = j},
                           .inner = {.layer = 80000, .bin = i}});
      if (i == innerBin) {
        outerListed.push_back({.outer = {.layer = 81000, .bin = j},
                               .inner = {.layer = 80000, .bin = i}});
      }
    }
  }
  const std::vector<Experimental::GbtsBinConnection> layersOnly = {
      {.outer = {.layer = 81000}, .inner = {.layer = 80000}}};
  const std::vector<Experimental::GbtsBinConnection> outerLayerOnly = {
      {.outer = {.layer = 81000}, .inner = {.layer = 80000, .bin = innerBin}}};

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

// The nodes are a permutation of the space points, and a seed refers to these
// by the index the caller gave them, whatever their order.
BOOST_AUTO_TEST_CASE(SeedsFromSpacePointsInAnyOrder) {
  const ToyDetector detector = barrelDetector();
  const SpacePointContainer container =
      makeSpacePoints(detector, makeSparseTracks());
  const SeederSetup setup = makeSeeder(detector);

  std::vector<Experimental::GbtsSpacePoint> spacePoints =
      gbtsSpacePoints(container);
  std::ranges::reverse(spacePoints);

  const Experimental::detail::GbtsNodeStorage storage =
      setup.makeNodes(spacePoints);
  std::vector<SpacePointIndex> mapped;
  for (std::uint32_t node = 0; node < storage.numberOfNodes(); ++node) {
    mapped.push_back(storage.spacePointIndex(node));
  }
  std::ranges::sort(mapped);
  BOOST_CHECK(std::ranges::equal(
      mapped, std::views::iota(SpacePointIndex{0}, container.size())));

  SeedContainer seeds;
  seeds.assignSpacePointContainer(container);
  setup.seeder.createSeeds(spacePoints, setup.options, seeds);
  BOOST_CHECK_EQUAL(formatSeeds(seeds),
                    formatSeeds(runSeeding(detector, container)));
}

// The width of a pixel barrel cluster bounds |cot(theta)|, with other bounds
// near the module edge, and a wide pixel endcap cluster is dropped.
BOOST_AUTO_TEST_CASE(ClusterWidthCuts) {
  const auto numSeeds = [](const ToyDetector& detector,
                           const std::vector<Track>& tracks, const bool enabled,
                           const float width, const float localEta) {
    SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);
    auto widthColumn = spacePoints.column<float>("clusterWidth");
    auto localEtaColumn = spacePoints.column<float>("localPositionEta");
    for (auto sp : spacePoints) {
      sp.extra(widthColumn) = width;
      sp.extra(localEtaColumn) = localEta;
    }

    SeederConfig config;
    config.clusterWidth.enabled = enabled;
    // the tracks are below |cot(theta)| of 1: inside the bounds of the first
    // bin, outside near the edge, and the second bin is undertrained
    config.clusterWidth.tauLookupTable = {
        {.minTau = 0, .maxTau = 1, .minTauNearEdge = 2, .maxTauNearEdge = 3},
        {.minTau = 0, .maxTau = -1, .minTauNearEdge = 0, .maxTauNearEdge = -1}};
    const SeederSetup setup = makeSeeder(detector, config, /*quiet=*/true);
    SeedContainer seeds;
    seeds.assignSpacePointContainer(spacePoints);
    setup.seeder.createSeeds(gbtsSpacePoints(spacePoints), setup.options,
                             seeds);
    return seeds.size();
  };

  const ToyDetector barrel = barrelDetector();
  const std::vector<Track> tracks = makeSparseTracks();
  const std::size_t all = tracks.size();
  // half a bin above the lower edge of the first two bins of the table, and
  // beyond the table
  BOOST_CHECK_EQUAL(numSeeds(barrel, tracks, true, 0.075f, 0.f), all);
  BOOST_CHECK_EQUAL(numSeeds(barrel, tracks, true, 0.075f, 9.9f), 0u);
  BOOST_CHECK_EQUAL(numSeeds(barrel, tracks, true, 0.075f, -9.9f), 0u);
  BOOST_CHECK_EQUAL(numSeeds(barrel, tracks, true, 0.125f, 9.9f), all);
  BOOST_CHECK_EQUAL(numSeeds(barrel, tracks, true, 0.5f, 9.9f), all);
  BOOST_CHECK_EQUAL(numSeeds(barrel, tracks, false, 0.075f, 9.9f), all);

  // not near the edge of a longer module
  ToyDetector longModules = barrel;
  for (LayerSpec& layer : longModules.layers) {
    layer.moduleHalfLengthEta = 20.f;
  }
  BOOST_CHECK_EQUAL(numSeeds(longModules, tracks, true, 0.075f, 9.9f), all);
  BOOST_CHECK_EQUAL(numSeeds(longModules, tracks, true, 0.075f, 19.9f), 0u);
  // the cuts need the length of every pixel barrel layer
  longModules.layers.back().moduleHalfLengthEta = 0.f;
  BOOST_CHECK_THROW(numSeeds(longModules, tracks, true, 0.075f, 0.f),
                    std::invalid_argument);
  BOOST_CHECK_EQUAL(numSeeds(longModules, tracks, false, 0.075f, 0.f), all);

  // these tracks cross the innermost barrel layer and four discs
  const ToyDetector forward = forwardDetector();
  const std::vector<Track> forwardTracks = makeTracks(1, 0.f, 0.f, 2.f, 2.f);
  BOOST_CHECK_EQUAL(numSeeds(forward, forwardTracks, true, 0.34f, 0.f), 1u);
  BOOST_CHECK_EQUAL(numSeeds(forward, forwardTracks, true, 0.36f, 0.f), 0u);
  BOOST_CHECK_EQUAL(numSeeds(forward, forwardTracks, false, 0.36f, 0.f), 1u);
}

// The module length along eta comes from the surfaces, also of modules tilted
// in phi.
BOOST_AUTO_TEST_CASE(LayerDescriptionsHaveTheModuleLength) {
  const auto gctx = GeometryContext::dangerouslyDefaultConstruct();
  ActsTests::CylindricalTrackingGeometry cylindrical(gctx);
  const auto trackingGeometry = cylindrical();

  std::vector<Experimental::GbtsLayerConfig> layers;
  trackingGeometry->visitSurfaces([&](const Surface* surface) {
    if (surface->type() != Surface::Plane) {
      return;
    }
    const GeometryIdentifier id = surface->geometryId();
    const auto layerId =
        static_cast<std::uint32_t>(1000 * id.volume() + id.layer());
    if (layers.empty() || layers.back().id != layerId) {
      layers.push_back(
          {.id = layerId, .type = GbtsLayerType::Barrel, .surfaces = {}});
    }
    layers.back().surfaces.push_back(id);
  });

  const auto descriptions = Experimental::makeGbtsLayerDescriptions(
      *trackingGeometry, Experimental::makeGbtsLayerMap(layers), gctx,
      /*useLayerTilt=*/false);
  const auto& halfLengths = cylindrical.kModuleHalfY;
  BOOST_REQUIRE_EQUAL(descriptions.size(), halfLengths.size());
  for (std::size_t i = 0; i < descriptions.size(); ++i) {
    BOOST_CHECK_CLOSE(1. * descriptions[i].moduleHalfLengthEta, halfLengths[i],
                      1e-3);
  }
}

// Nodes with identical phi are ordered by position, so the node order does not
// depend on the order of the space points.
BOOST_AUTO_TEST_CASE(NodeOrderIgnoresInputOrderAtEqualPhi) {
  const ToyDetector detector = barrelDetector();
  const SeederSetup setup = makeSeeder(detector);

  const float r = detector.layers.front().refCoord;
  const float phi = 0.25f;
  const std::array<float, 4> zs = {1.f, -2.f, 3.f, 0.5f};

  const auto nodeOrder = [&](bool reversed) {
    std::vector<Experimental::GbtsSpacePoint> spacePoints;
    for (std::size_t i = 0; i < zs.size(); ++i) {
      spacePoints.push_back({.index = static_cast<SpacePointIndex>(i),
                             .x = r * std::cos(phi),
                             .y = r * std::sin(phi),
                             .z = zs[i],
                             .r = r,
                             .phi = phi,
                             .layer = 0});
    }
    if (reversed) {
      std::ranges::reverse(spacePoints);
    }
    const Experimental::detail::GbtsNodeStorage storage =
        setup.makeNodes(spacePoints);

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
  std::vector<Experimental::GbtsSpacePoint> spacePoints;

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
      const auto layerIndex = static_cast<Experimental::GbtsLayerIndex>(layer);
      spacePoints.push_back({.index = index,
                             .x = r * std::cos(phi),
                             .y = r * std::sin(phi),
                             .z = z,
                             .r = r,
                             .phi = phi,
                             .layer = layerIndex});
      const std::uint32_t bin =
          setup.geometry->layerBinning(layerIndex).firstBin +
          setup.geometry->etaBin(layerIndex, z, r);
      expected.push_back({index, bin, phi, z, r});
    }
  }
  const Experimental::detail::GbtsNodeStorage storage =
      setup.makeNodes(spacePoints);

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

  std::vector<Experimental::GbtsSpacePoint> spacePoints;
  const auto insert = [&](std::size_t layer, float dz) {
    const float r = detector.layers[layer].refCoord;
    spacePoints.push_back(
        {.index = static_cast<SpacePointIndex>(spacePoints.size()),
         .x = r * std::cos(track.phi),
         .y = r * std::sin(track.phi),
         .z = r * track.tau + dz,
         .r = r,
         .phi = track.phi,
         .layer = static_cast<Experimental::GbtsLayerIndex>(layer)});
  };
  // the hit on layer 3 links the outer edge on outwards, without which the
  // graph builder treats its inner node as isolated
  insert(1, 0.f);
  insert(2, 0.f);
  insert(3, 0.f);
  for (std::size_t k = 0; k < nInner; ++k) {
    insert(0, 0.002f * static_cast<float>(k));
  }
  const Experimental::detail::GbtsNodeStorage storage =
      setup.makeNodes(spacePoints);

  const Experimental::detail::GbtsGraph graph = setup.buildTheGraph(storage);

  const auto nEdges = static_cast<std::uint32_t>(graph.edgeStorage.size());
  BOOST_REQUIRE_EQUAL(graph.neighbourOffsets.size(), nEdges + 1);
  BOOST_CHECK_EQUAL(graph.neighbours.size(), graph.neighbourOffsets.back());

  // the outer edge runs from the hit on layer 1 (index 0) to the one on
  // layer 2 (index 1)
  std::optional<std::uint32_t> outer;
  for (std::uint32_t e = 0; e < nEdges; ++e) {
    const Experimental::detail::GbtsEdge& edge = graph.edgeStorage[e];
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

  const auto layerColumn =
      spacePoints.column<Experimental::GbtsLayerIndex>("gbtsLayerIndex");
  const Experimental::detail::GbtsNodeStorage storage =
      setup.makeNodes(gbtsSpacePoints(spacePoints));
  const Experimental::detail::GbtsGraph graph = setup.buildTheGraph(storage);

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

// Whatever chain length the connections ask for, a profiler leaves the seeds as
// they are, and records the edges the pruning drops and the outer nodes it
// leaves out.
BOOST_AUTO_TEST_CASE(ProfilerLeavesThePrunedSeedsAlone) {
  using DoubletCut = Experimental::GbtsCut::Doublet;
  std::size_t nPruned = 0;
  for (const ToyDetector& detector : {barrelDetector(), forwardDetector()}) {
    for (const auto& tracks : {makeMixedLengthTracks(),
                               makeDenseForwardTracks(), makeForwardTracks()}) {
      // the same level everywhere, then a lower one for the innermost layer
      for (const ConnectionLevels& levels :
           {ConnectionLevels{.level = 2, .byInnerLayer = {}},
            ConnectionLevels{.level = 3, .byInnerLayer = {}},
            ConnectionLevels{.level = 4, .byInnerLayer = {}},
            ConnectionLevels{
                .level = 4,
                .byInnerLayer = {{detector.layers.front().id, 2}}}}) {
        const SpacePointContainer spacePoints =
            makeSpacePoints(detector, tracks);
        const SeederSetup setup =
            makeSeeder(detector, {}, /*quiet=*/true, levels);
        const auto run = [&](Experimental::GbtsProfiler::Record* profile) {
          SeedContainer result;
          result.assignSpacePointContainer(spacePoints);
          setup.seeder.createSeeds(gbtsSpacePoints(spacePoints), setup.options,
                                   result, nullptr, profile);
          return formatSeeds(result);
        };

        Experimental::GbtsProfiler::Record record;
        BOOST_CHECK_EQUAL(run(&record), run(nullptr));

        std::set<std::pair<SpacePointIndex, SpacePointIndex>> edges;
        for (const auto& edge : record.edges) {
          BOOST_CHECK(edges.emplace(edge.inner, edge.outer).second);
        }
        std::set<std::pair<SpacePointIndex, SpacePointIndex>> dropped;
        for (const auto& doublet : record.rejectedDoublets) {
          BOOST_CHECK(!edges.contains({doublet.inner, doublet.outer}));
          if (doublet.cut == DoubletCut::ShortChain ||
              doublet.cut == DoubletCut::ShortChainOuterNode) {
            BOOST_CHECK_LT(doublet.value, doublet.threshold);
            ++nPruned;
          }
          if (doublet.cut == DoubletCut::ShortChain) {
            dropped.emplace(doublet.inner, doublet.outer);
          }
        }
        for (const auto& link : record.links) {
          BOOST_CHECK(edges.contains({link.inner, link.middle}));
          BOOST_CHECK(edges.contains({link.middle, link.outer}));
        }
        for (const auto& triplet : record.rejectedTriplets) {
          BOOST_CHECK(edges.contains({triplet.inner, triplet.middle}) ||
                      dropped.contains({triplet.inner, triplet.middle}));
          BOOST_CHECK(edges.contains({triplet.middle, triplet.outer}));
        }
        BOOST_CHECK_EQUAL(record.heads.size(), record.edges.size());
      }
    }
  }
  // the cases above do prune
  BOOST_CHECK_GT(nPruned, 0u);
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
  BOOST_CHECK_THROW(
      makeGeometry(detector,
                   {.level = static_cast<std::uint8_t>(kSmallestMinEdges - 1),
                    .byInnerLayer = {}}),
      std::invalid_argument);
  BOOST_CHECK_NO_THROW(
      makeGeometry(detector, {.level = kSmallestMinEdges, .byInnerLayer = {}}));
}

// No order builds the graph outside-in if the connections close a cycle, as
// two discs joined both ways do: their wide bins overlap in r.
BOOST_AUTO_TEST_CASE(GeometryRejectsCyclicConnections) {
  ToyDetector detector;
  detector.layers = {discLayer(90000, 100.f), discLayer(91000, 120.f)};
  const std::vector<Experimental::GbtsLayerDescription> layers =
      makeLayerDescriptions(detector);
  const auto makeWideBins =
      [&](const std::vector<Experimental::GbtsBinConnection>& connections) {
        return Experimental::GbtsGeometry(layers, connections, 1.f)
            .binGroups()
            .size();
      };

  const Experimental::GbtsBinConnection inwards{.outer = {.layer = 91000},
                                                .inner = {.layer = 90000}};
  const Experimental::GbtsBinConnection outwards{.outer = {.layer = 90000},
                                                 .inner = {.layer = 91000}};
  BOOST_CHECK_GT(makeWideBins({inwards}), 0u);
  BOOST_CHECK_GT(makeWideBins({outwards}), 0u);
  BOOST_CHECK_THROW(makeWideBins({inwards, outwards}), std::invalid_argument);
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
    // the z0 histogram cut on the now innermost layer asks for a third edge
    SeederConfig config;
    config.graph.z0HistogramMaxBarrelOrder = -1;
    const SeederSetup setup =
        makeSeeder(detector, config, /*quiet=*/true, levels);
    SeedContainer seeds;
    seeds.assignSpacePointContainer(spacePoints);
    setup.seeder.createSeeds(gbtsSpacePoints(spacePoints), setup.options,
                             seeds);
    return seeds.size();
  };

  BOOST_CHECK_EQUAL(numSeeds({}), 0u);
  BOOST_CHECK_EQUAL(
      numSeeds({.level = 3, .byInnerLayer = {{82000, kSmallestMinEdges}}}), 0u);
  BOOST_CHECK_EQUAL(
      numSeeds({.level = 3, .byInnerLayer = {{81000, kSmallestMinEdges}}}),
      tracks.size());
}

// Either end of a chain can head the searches: from the outside the seed keeps
// every hit, from the inside it stops at the hits closest in.
BOOST_AUTO_TEST_CASE(SeedsFromEitherEndOfTheChain) {
  const ToyDetector detector = barrelDetector();
  const std::vector<Track> tracks = makeSparseTracks();
  const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);
  const ConnectionLevels levels{.level = kSmallestMinEdges, .byInnerLayer = {}};
  const auto run = [&](const std::uint32_t maxHeads, const bool outside) {
    SeederConfig config;
    config.extraction.maxHeadsPerChain = maxHeads;
    config.extraction.headsFromOutside = outside;
    const SeederSetup setup =
        makeSeeder(detector, config, /*quiet=*/true, levels);
    SeedContainer seeds;
    seeds.assignSpacePointContainer(spacePoints);
    setup.seeder.createSeeds(gbtsSpacePoints(spacePoints), setup.options,
                             seeds);
    return seeds;
  };

  checkOneSeedPerTrack(run(1, true), spacePoints, tracks);
  checkOneSeedPerTrack(run(15, true), spacePoints, tracks);
  checkOneSeedPerTrack(run(15, false), spacePoints, tracks);

  const SeedContainer innerSeeds = run(1, false);
  BOOST_CHECK_EQUAL(innerSeeds.size(), tracks.size());
  checkSeedsAreWellFormed(innerSeeds, spacePoints);
  for (const auto& seed : innerSeeds) {
    BOOST_CHECK_EQUAL(seed.spacePointIndices().size(), 3u);
    BOOST_CHECK_LT(spacePoints.at(seed.spacePointIndices()[0]).r(),
                   detector.layers[1].refCoord - 10.f);
  }
}

// The heads `maxHeadsPerChain` leaves out are recorded, the seeds stay as they
// are, and with the heads counted from the root the outer hits explain the
// clones.
BOOST_AUTO_TEST_CASE(ProfilerRecordsTheHeadsBeyondMaxHeads) {
  using Fate = Experimental::GbtsCandidateFate;
  const ToyDetector detector = barrelDetector();
  const ConnectionLevels levels{.level = kSmallestMinEdges, .byInnerLayer = {}};

  std::size_t nBeyond = 0;
  std::size_t nOuterHits = 0;
  for (const auto& tracks : {makeSparseTracks(), makeDenseTracks()}) {
    const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);
    for (const auto& [maxHeads, outside] :
         {std::pair{1u, true}, std::pair{1u, false}, std::pair{2u, false}}) {
      SeederConfig config;
      config.extraction.maxHeadsPerChain = maxHeads;
      config.extraction.headsFromOutside = outside;
      const SeederSetup setup =
          makeSeeder(detector, config, /*quiet=*/true, levels);
      const auto run = [&](Experimental::GbtsProfiler::Record* profile) {
        SeedContainer seeds;
        seeds.assignSpacePointContainer(spacePoints);
        setup.seeder.createSeeds(gbtsSpacePoints(spacePoints), setup.options,
                                 seeds, nullptr, profile);
        return formatSeeds(seeds);
      };

      Experimental::GbtsProfiler::Record record;
      BOOST_CHECK_EQUAL(run(&record), run(nullptr));
      BOOST_CHECK_EQUAL(record.heads.size(), record.edges.size());
      nBeyond += static_cast<std::size_t>(std::ranges::count(
          record.heads, Experimental::GbtsHeadOutcome::BeyondMaxHeads,
          &Experimental::GbtsProfiler::Head::outcome));

      for (const auto& candidate : record.candidates) {
        if (outside) {
          BOOST_CHECK_EQUAL(candidate.nOuterHits, 0u);
        }
        nOuterHits += candidate.nOuterHits;
        const bool clone = candidate.nShared + 2 * candidate.nOuterHits >
                           candidate.shareThreshold *
                               static_cast<float>(candidate.spacePoints.size());
        BOOST_CHECK_EQUAL(candidate.fate == Fate::Clone, clone);
        BOOST_CHECK_EQUAL(candidate.nShared == 0, candidate.sharedWith < 0);
      }
    }
  }
  BOOST_CHECK_GT(nBeyond, 0u);
  BOOST_CHECK_GT(nOuterHits, 0u);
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
    SeederConfig config;
    config.graph.calibrateStrips = calibrate;
    const SeederSetup setup = makeSeeder(detector, config, /*quiet=*/true);
    SeedContainer seeds;
    seeds.assignSpacePointContainer(spacePoints);
    setup.seeder.createSeeds(gbtsSpacePoints(spacePoints), setup.options,
                             seeds);
    return seeds.size();
  };

  // a pair that has not walked is seeded either way
  BOOST_CHECK_EQUAL(seed(0.f, false), tracks.size());
  BOOST_CHECK_EQUAL(seed(0.f, true), tracks.size());

  // unresolved, the walk loses every seed; resolved, it loses none
  BOOST_CHECK_EQUAL(seed(kWalk, false), 0u);
  BOOST_CHECK_EQUAL(seed(kWalk, true), tracks.size());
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
      {.outer = {.layer = 2}, .inner = {.layer = 1}},  // adjacent
      {.outer = {.layer = 3}, .inner = {.layer = 1}},  // skips a layer
      {.outer = {.layer = 4}, .inner = {.layer = 3}},  // leaves the barrel
      {.outer = {.layer = 4}, .inner = {.layer = 4}},  // off the barrel
      {.outer = {.layer = 5},
       .inner = {.layer = 3}},  // leaves the barrel onto a strip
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

/// Hits of a helix from the origin on the barrel layers of the toy detector.
SpacePointContainer makeHelixSpacePoints(const ToyDetector& detector,
                                         const float qOverPt, const float field,
                                         const float phi0, const float tau) {
  SpacePointContainer container(SpacePointColumns::CopiedFromIndex |
                                SpacePointColumns::X | SpacePointColumns::Y |
                                SpacePointColumns::Z | SpacePointColumns::R |
                                SpacePointColumns::Phi);
  auto layerColumn =
      container.createColumn<Experimental::GbtsLayerIndex>("gbtsLayerIndex");
  auto clusterWidthColumn = container.createColumn<float>("clusterWidth");
  auto localPositionColumn = container.createColumn<float>("localPositionEta");

  const float curvature = qOverPt * field;
  for (std::size_t layer = 0; layer < detector.layers.size(); ++layer) {
    if (detector.layers[layer].type != GbtsLayerType::Barrel) {
      continue;
    }
    const float r = detector.layers[layer].refCoord;
    // a circle through the origin: the chord r turns by asin(r curvature / 2),
    // clockwise for a positive charge in +Bz
    const float halfTurn = std::asin(0.5f * r * curvature);
    const float arc = curvature != 0 ? 2 * halfTurn / curvature : r;
    const float phi = phi0 - halfTurn;

    auto sp = container.createSpacePoint();
    sp.x() = r * std::cos(phi);
    sp.y() = r * std::sin(phi);
    sp.z() = arc * tau;
    sp.r() = r;
    sp.phi() = phi;
    sp.copiedFromIndex() = sp.index();
    sp.extra(layerColumn) = static_cast<Experimental::GbtsLayerIndex>(layer);
    sp.extra(clusterWidthColumn) = 0.f;
    sp.extra(localPositionColumn) = 0.f;
  }
  return container;
}

/// The q/pT the tracking filter fits to the one seed of a helix.
double fittedQOverPt(const ToyDetector& detector,
                     const SpacePointContainer& spacePoints,
                     const MagneticFieldProvider* linkField = nullptr,
                     const float bFieldInZ = 2_T) {
  SeederSetup setup = makeSeeder(detector, {}, false, {}, linkField);
  setup.options.bFieldInZ = bFieldInZ;

  SeedContainer seeds;
  seeds.assignSpacePointContainer(spacePoints);
  std::vector<std::optional<Experimental::GbtsSeedFit>> fits;
  setup.seeder.createSeeds(gbtsSpacePoints(spacePoints), setup.options, seeds,
                           &fits);

  BOOST_REQUIRE_EQUAL(seeds.size(), 1u);
  BOOST_REQUIRE(fits.at(0).has_value());
  return fits.at(0)->qOverPt;
}

// The filter fits the q/pT of a helix in the nominal field, sign included.
BOOST_AUTO_TEST_CASE(FilterFitsQOverPtOfAHelix) {
  const ToyDetector detector = barrelDetector();
  const float qOverPt = 0.5f / 1_GeV;

  const double positive = fittedQOverPt(
      detector, makeHelixSpacePoints(detector, qOverPt, 2_T, 0.4f, 0.3f));
  const double negative = fittedQOverPt(
      detector, makeHelixSpacePoints(detector, -qOverPt, 2_T, 0.4f, 0.3f));

  BOOST_CHECK_CLOSE(positive, qOverPt, 5.);
  BOOST_CHECK_CLOSE(negative, -qOverPt, 5.);
  BOOST_CHECK_CLOSE(positive, -negative, 1.);
}

// A soft track turns far in phi between its two outermost hits, here by more
// than 0.2 rad across the seam, which the window has to reach whole.
BOOST_AUTO_TEST_CASE(EdgesAcrossPhiWrapAroundInAWideWindow) {
  ToyDetector detector = barrelDetector();
  detector.layers.back() = barrelLayer(83000, 400.f);
  SeederConfig config;
  config.minPt = 0.2_GeV;
  const SeederSetup setup = makeSeeder(detector, config);

  for (const float seam : {0.f, std::numbers::pi_v<float>}) {
    for (const float charge : {-1.f, 1.f}) {
      // the outermost hit is 0.2 rad past the seam, the others before it
      const SpacePointContainer spacePoints = makeHelixSpacePoints(
          detector, charge / 0.41_GeV, 2_T, seam + charge * 0.1f, 0.2f);
      const Experimental::detail::GbtsGraph graph =
          setup.buildTheGraph(setup.makeNodes(gbtsSpacePoints(spacePoints)));
      BOOST_CHECK_EQUAL(graph.edgeStorage.size(), 3u);
      BOOST_CHECK_EQUAL(graph.neighbours.size(), 2u);
    }
  }
}

// A helix in half the nominal field: true q/pT with the field of the bin links
// or, without one, of the options, and half with twice the field in those.
BOOST_AUTO_TEST_CASE(FilterBendsWithTheLinkField) {
  const ToyDetector detector = barrelDetector();
  const float qOverPt = 0.5f / 1_GeV;
  const SpacePointContainer spacePoints =
      makeHelixSpacePoints(detector, qOverPt, 1_T, 0.4f, 0.3f);

  const ConstantBField field(Vector3(0, 0, 1_T));
  BOOST_CHECK_CLOSE(fittedQOverPt(detector, spacePoints, &field), qOverPt, 5.);
  BOOST_CHECK_CLOSE(fittedQOverPt(detector, spacePoints, nullptr, 1_T), qOverPt,
                    5.);
  BOOST_CHECK_CLOSE(fittedQOverPt(detector, spacePoints), 0.5f * qOverPt, 5.);
}

// The fill sets the field of every bin link; the bin connections of the links
// carry it and give a geometry with the same links.
BOOST_AUTO_TEST_CASE(LinkFieldAndBinConnectionsRoundTrip) {
  const ToyDetector detector = barrelDetector();
  const std::vector<Experimental::GbtsLayerDescription> layers =
      makeLayerDescriptions(detector);
  const Experimental::GbtsZ0Range z0Range{.min = -kBarrelHalfZ,
                                          .max = kBarrelHalfZ};
  const auto& [outer, inner] = detector.links.front();
  const std::vector<Experimental::GbtsBinConnection> wholeLayers = {
      {.outer = {.layer = outer}, .inner = {.layer = inner}}};
  Experimental::GbtsGeometry geometry(layers, wholeLayers, kEtaBinWidth,
                                      z0Range);

  // the table's value, here none, until the fill replaces it
  const Experimental::GbtsBinConnection defaults{};
  std::size_t nLinks = 0;
  for (const Experimental::GbtsBinGroup& group : geometry.binGroups()) {
    for (const Experimental::GbtsBinLink& link : group.links) {
      BOOST_CHECK(link.magneticField == defaults.magneticField);
      ++nLinks;
    }
  }
  BOOST_REQUIRE_GT(nLinks, 0u);

  const ConstantBField field(Vector3(0, 0, 1_T));
  geometry.fillLinkFieldAndMaterial(
      &field, MagneticFieldContext{}, nullptr,
      GeometryContext::dangerouslyDefaultConstruct());
  for (const Experimental::GbtsBinGroup& group : geometry.binGroups()) {
    for (const Experimental::GbtsBinLink& link : group.links) {
      BOOST_REQUIRE(link.magneticField.has_value());
      BOOST_CHECK_CLOSE((*link.magneticField)[0], 1_T, 1e-4);
      BOOST_CHECK_SMALL((*link.magneticField)[1], 1e-9f);
      // without a tracking geometry the radiation lengths stay
      BOOST_CHECK_EQUAL(link.radLen, defaults.radLen);
    }
  }

  const std::vector<Experimental::GbtsBinConnection> connections =
      geometry.binConnections();
  BOOST_CHECK_EQUAL(connections.size(), nLinks);
  for (const Experimental::GbtsBinConnection& connection : connections) {
    BOOST_CHECK(connection.outer.bin.has_value());
    BOOST_CHECK(connection.inner.bin.has_value());
    BOOST_REQUIRE(connection.magneticField.has_value());
    BOOST_CHECK_CLOSE((*connection.magneticField)[0], 1_T, 1e-4);
  }

  const Experimental::GbtsGeometry roundTrip(layers, connections, kEtaBinWidth,
                                             z0Range);
  const auto groups = geometry.binGroups();
  const auto roundTripGroups = roundTrip.binGroups();
  BOOST_REQUIRE_EQUAL(groups.size(), roundTripGroups.size());
  for (std::size_t i = 0; i < groups.size(); ++i) {
    BOOST_CHECK_EQUAL(groups[i].bin, roundTripGroups[i].bin);
    BOOST_REQUIRE_EQUAL(groups[i].links.size(),
                        roundTripGroups[i].links.size());
    for (std::size_t j = 0; j < groups[i].links.size(); ++j) {
      BOOST_CHECK_EQUAL(groups[i].links[j].bin,
                        roundTripGroups[i].links[j].bin);
      BOOST_CHECK(groups[i].links[j].magneticField ==
                  roundTripGroups[i].links[j].magneticField);
    }
  }
}

// Profiling records what the cuts do and must not change what they do. Dense
// tracks so that every stage rejects something.
BOOST_AUTO_TEST_CASE(ProfilerLeavesTheSeedsAlone) {
  const ToyDetector detector = barrelDetector();
  const std::vector<Track> tracks = makeDenseTracks();
  const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);

  const SeederSetup setup = makeSeeder(detector);
  Experimental::GbtsProfiler::Record record;

  SeedContainer seeds;
  seeds.assignSpacePointContainer(spacePoints);
  setup.seeder.createSeeds(gbtsSpacePoints(spacePoints), setup.options, seeds,
                           nullptr, &record);

  BOOST_CHECK_EQUAL(formatSeeds(seeds),
                    formatSeeds(runSeeding(detector, spacePoints)));

  BOOST_CHECK(!record.rejectedDoublets.empty());
  BOOST_CHECK(!record.rejectedTriplets.empty());
  BOOST_CHECK(!record.links.empty());

  // a doublet is either an edge or rejected, never both
  std::set<std::pair<SpacePointIndex, SpacePointIndex>> edges;
  for (const auto& edge : record.edges) {
    BOOST_CHECK(edges.emplace(edge.inner, edge.outer).second);
  }
  for (const auto& doublet : record.rejectedDoublets) {
    BOOST_CHECK(!edges.contains({doublet.inner, doublet.outer}));
  }
  // the curvature is cut on by size, and recorded so
  std::size_t nCurvature = 0;
  for (const auto& doublet : record.rejectedDoublets) {
    if (doublet.cut == Experimental::GbtsCut::Doublet::Curvature) {
      BOOST_CHECK_GT(doublet.value, doublet.threshold);
      ++nCurvature;
    }
  }
  BOOST_CHECK_GT(nCurvature, 0u);
  // a link joins two edges
  for (const auto& link : record.links) {
    BOOST_CHECK(edges.contains({link.inner, link.middle}));
    BOOST_CHECK(edges.contains({link.middle, link.outer}));
  }
  // a rejected link's outer pair is an edge, and its inner pair one too unless
  // the graph dropped it afterwards for too short a chain
  std::set<std::pair<SpacePointIndex, SpacePointIndex>> droppedEdges;
  for (const auto& doublet : record.rejectedDoublets) {
    if (doublet.cut == Experimental::GbtsCut::Doublet::ShortChain) {
      droppedEdges.emplace(doublet.inner, doublet.outer);
    }
  }
  for (const auto& triplet : record.rejectedTriplets) {
    BOOST_CHECK(edges.contains({triplet.inner, triplet.middle}) ||
                droppedEdges.contains({triplet.inner, triplet.middle}));
    BOOST_CHECK(edges.contains({triplet.middle, triplet.outer}));
  }

  // every edge is the head of a path once
  BOOST_REQUIRE_EQUAL(record.heads.size(), record.edges.size());
  std::size_t nCandidateHeads = 0;
  for (const auto& head : record.heads) {
    BOOST_CHECK(edges.contains({head.inner, head.outer}));
    if (head.outcome == Experimental::GbtsHeadOutcome::Candidate) {
      ++nCandidateHeads;
    }
  }

  // a filter rejection's chain runs from the failed edge out to its head, edge
  // by edge
  for (const auto& rejection : record.filterRejections) {
    const auto& chain = rejection.spacePoints;
    BOOST_REQUIRE_EQUAL(chain.size(), rejection.pathLength + 2u);
    BOOST_CHECK_EQUAL(chain[0], rejection.inner);
    BOOST_CHECK_EQUAL(chain[1], rejection.outer);
    BOOST_CHECK_EQUAL(chain[chain.size() - 2], rejection.headInner);
    BOOST_CHECK_EQUAL(chain.back(), rejection.headOuter);
    for (std::size_t k = 0; k + 1 < chain.size(); ++k) {
      BOOST_CHECK(edges.contains({chain[k], chain[k + 1]}));
    }
  }

  // the candidates are what the clone removal was given, and the output what
  // it kept
  BOOST_CHECK_EQUAL(record.candidates.size(), nCandidateHeads);
  std::size_t nOutput = 0;
  std::size_t nClones = 0;
  using Fate = Experimental::GbtsCandidateFate;
  for (const auto& candidate : record.candidates) {
    nOutput += candidate.fate == Fate::Seed ? 1 : 0;
    if (candidate.fate == Fate::Clone) {
      ++nClones;
    }
  }
  BOOST_CHECK_EQUAL(nOutput, seeds.size());
  BOOST_CHECK_GT(nClones, 0u);

  // a clone shares more than the threshold with better candidates, the one
  // it is a clone of among them; a kept candidate shares no more than that
  for (const auto& candidate : record.candidates) {
    const float limit = candidate.shareThreshold * candidate.spacePoints.size();
    BOOST_CHECK_EQUAL(candidate.nOuterHits, 0u);
    if (candidate.fate == Fate::Clone) {
      BOOST_CHECK_GT(candidate.nShared, limit);
      BOOST_REQUIRE_GE(candidate.sharedWith, 0);
      const auto& owner =
          record.candidates.at(static_cast<std::size_t>(candidate.sharedWith));
      BOOST_CHECK_LE(owner.quality, candidate.quality);
    } else {
      BOOST_CHECK_LE(candidate.nShared, limit);
    }
    BOOST_CHECK_EQUAL(candidate.nShared == 0, candidate.sharedWith < 0);
  }
}

// The unresolved strip walk of `StripLayersNeedTheirPairResolved` loses every
// seed to the tau ratio of the links, so that is what the profiler must name.
BOOST_AUTO_TEST_CASE(ProfilerRecordsTheCutThatRejects) {
  const std::vector<Track> tracks = makeSparseTracks();
  constexpr float kWalk = 3.f;
  constexpr std::size_t kFirstStripLayer = 2;

  ToyDetector detector = barrelDetector();
  for (std::size_t layer = kFirstStripLayer; layer < detector.layers.size();
       ++layer) {
    detector.layers[layer].technology = GbtsLayerTechnology::Strip;
  }

  const SpacePointContainer spacePoints =
      makeStripSpacePoints(detector, tracks, kWalk);
  SeederConfig config;
  config.graph.calibrateStrips = false;
  const SeederSetup setup = makeSeeder(detector, config, /*quiet=*/true);
  Experimental::GbtsProfiler::Record record;
  SeedContainer seeds;
  seeds.assignSpacePointContainer(spacePoints);
  setup.seeder.createSeeds(gbtsSpacePoints(spacePoints), setup.options, seeds,
                           nullptr, &record);
  BOOST_CHECK_EQUAL(seeds.size(), 0u);

  auto trackColumn = spacePoints.column<std::uint32_t>("trackId");
  const auto track = [&](const SpacePointIndex index) {
    return spacePoints.at(index).extra(trackColumn);
  };

  // the outer triplet of a track is formed and rejected on its tau ratio,
  // which leaves the second layer's edge on too short a chain, so it is dropped
  // and the innermost doublet is never made: the first layer cuts on the z0
  // histogram of the second
  BOOST_CHECK(record.links.empty());
  std::size_t nTrueTriplets = 0;
  for (const auto& triplet : record.rejectedTriplets) {
    if (track(triplet.inner) != track(triplet.middle) ||
        track(triplet.middle) != track(triplet.outer)) {
      continue;
    }
    ++nTrueTriplets;
    BOOST_CHECK(triplet.cut == Experimental::GbtsCut::Triplet::TauRatio);
    BOOST_CHECK_GT(triplet.value, triplet.threshold);
  }
  BOOST_CHECK_EQUAL(nTrueTriplets, tracks.size());

  std::size_t nIsolated = 0;
  std::size_t nShortChain = 0;
  for (const auto& doublet : record.rejectedDoublets) {
    if (track(doublet.inner) != track(doublet.outer)) {
      continue;
    }
    using DoubletCut = Experimental::GbtsCut::Doublet;
    BOOST_CHECK(doublet.cut == DoubletCut::IsolatedOuterNode ||
                doublet.cut == DoubletCut::ShortChain);
    if (doublet.cut == DoubletCut::IsolatedOuterNode) {
      ++nIsolated;
    } else {
      ++nShortChain;
    }
  }
  BOOST_CHECK_EQUAL(nIsolated, tracks.size());
  BOOST_CHECK_EQUAL(nShortChain, tracks.size());
  BOOST_CHECK_EQUAL(record.edges.size(), tracks.size());

  // so no edge has a path long enough to seed
  BOOST_CHECK(!record.heads.empty());
  for (const auto& head : record.heads) {
    BOOST_CHECK(head.outcome == Experimental::GbtsHeadOutcome::ChainTooShort);
  }
  BOOST_CHECK(record.candidates.empty());
}

// A call replaces what the record held, so that it can be reused, whichever
// way the space points come in.
BOOST_AUTO_TEST_CASE(ProfilerReplacesTheRecord) {
  const ToyDetector detector = barrelDetector();
  const std::vector<Track> tracks = makeDenseTracks();
  const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);
  const SeederSetup setup = makeSeeder(detector);

  const auto sizes = [](const Experimental::GbtsProfiler::Record& record) {
    return std::vector<std::size_t>{
        record.edges.size(),      record.rejectedDoublets.size(),
        record.links.size(),      record.rejectedTriplets.size(),
        record.heads.size(),      record.filterRejections.size(),
        record.candidates.size(),
    };
  };
  Experimental::GbtsProfiler::Record record;
  const auto run = [&]() {
    SeedContainer seeds;
    seeds.assignSpacePointContainer(spacePoints);
    setup.seeder.createSeeds(gbtsSpacePoints(spacePoints), setup.options, seeds,
                             nullptr, &record);
    return sizes(record);
  };
  const std::vector<std::size_t> first = run();
  BOOST_CHECK_GT(first.front(), 0u);
  const std::vector<std::size_t> second = run();
  BOOST_CHECK_EQUAL_COLLECTIONS(second.begin(), second.end(), first.begin(),
                                first.end());
}

// Each list holds every name of its kind once, from the first to the last, and
// the names of the cuts tell their kinds apart.
BOOST_AUTO_TEST_CASE(ProfilerListsTheLabelNames) {
  using Experimental::GbtsCut;
  const auto check = [](const auto& names, const std::string_view first,
                        const std::string_view last) {
    BOOST_REQUIRE(!names.empty());
    BOOST_CHECK_EQUAL(names.front(), first);
    BOOST_CHECK_EQUAL(names.back(), last);
    const std::set<std::string_view> unique(names.begin(), names.end());
    BOOST_CHECK_EQUAL(unique.size(), names.size());
  };
  using Experimental::GbtsCandidateFate;
  using Experimental::GbtsHeadOutcome;
  const auto labelNames = [](const auto& labels) {
    std::vector<std::string_view> names;
    for (const auto& label : labels) {
      names.push_back(label.name());
    }
    return names;
  };

  check(labelNames(GbtsCut::Doublet::all), "Doublet::IsolatedOuterNode",
        "Doublet::ShortChain");
  check(labelNames(GbtsCut::Triplet::all), "Triplet::TauRatio",
        "Triplet::ValidationHighPtTauRatio");
  check(labelNames(GbtsCut::Filter::all), "Filter::TurnedPastHeadFrame",
        "Filter::WorseScore");
  check(labelNames(GbtsHeadOutcome::all), "Candidate", "NoPathSurvived");
  check(labelNames(GbtsCandidateFate::all), "Seed", "Clone");

  // only the listed labels can be made, so none can be misspelt
  static_assert(!std::is_constructible_v<GbtsCut, std::string_view>);
  static_assert(!std::is_constructible_v<GbtsHeadOutcome, std::string_view>);
  static_assert(!std::is_constructible_v<GbtsCandidateFate, std::string_view>);
  static_assert(!std::is_constructible_v<GbtsCut, const char*>);
  static_assert(GbtsCut::Doublet::ShortChain != GbtsCut::Filter::ShortChain);
  static_assert(GbtsCut{}.name().empty());
}

// At a threshold of zero the sum of ratios rejects what the separate cuts let
// through, so that is what the profiler must name.
BOOST_AUTO_TEST_CASE(ProfilerRecordsTheSumRatioCut) {
  const ToyDetector detector = barrelDetector();
  const std::vector<Track> tracks = makeDenseTracks();
  const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);

  SeederConfig config;
  config.graph.sumRatioCutMax = 0.f;
  const SeederSetup setup = makeSeeder(detector, config, /*quiet=*/true);
  Experimental::GbtsProfiler::Record record;
  SeedContainer seeds;
  seeds.assignSpacePointContainer(spacePoints);
  setup.seeder.createSeeds(gbtsSpacePoints(spacePoints), setup.options, seeds,
                           nullptr, &record);

  std::size_t nRejected = 0;
  for (const auto& triplet : record.rejectedTriplets) {
    if (triplet.cut != Experimental::GbtsCut::Triplet::SumRatio) {
      continue;
    }
    ++nRejected;
    BOOST_CHECK_GT(triplet.value, 0.f);
    BOOST_CHECK_EQUAL(triplet.threshold, 0.f);
  }
  BOOST_CHECK_GT(nRejected, 0u);
}

// The curvature cut is on 1 / R: a helix passes a cut just above it and fails
// one just below.
BOOST_AUTO_TEST_CASE(CurvatureCutIsOnTheInverseRadius) {
  const ToyDetector detector = barrelDetector();
  const float pT = 5_GeV;
  const float field = 2_T;
  const float curvature = field / pT;
  const SpacePointContainer spacePoints =
      makeHelixSpacePoints(detector, 1 / pT, field, 0.3f, 0.2f);

  const auto run = [&](const float maxCurvature) {
    SeederConfig config;
    config.minPt = 1_GeV;
    // no scaling of the cut
    config.graph.tuningPt = config.minPt;
    config.graph.maxCurvatureLowEta = maxCurvature;
    const SeederSetup setup = makeSeeder(detector, config, /*quiet=*/true);

    Experimental::GbtsProfiler::Record record;
    SeedContainer seeds;
    seeds.assignSpacePointContainer(spacePoints);
    setup.seeder.createSeeds(gbtsSpacePoints(spacePoints), setup.options, seeds,
                             nullptr, &record);
    return std::pair(seeds.size(), record);
  };

  BOOST_CHECK_EQUAL(run(1.1f * curvature).first, 1u);

  const auto [nSeeds, record] = run(0.9f * curvature);
  BOOST_CHECK_EQUAL(nSeeds, 0u);
  std::size_t nRejected = 0;
  for (const auto& doublet : record.rejectedDoublets) {
    if (doublet.cut == Experimental::GbtsCut::Doublet::Curvature) {
      BOOST_CHECK_CLOSE(doublet.value, curvature, 1.f);
      BOOST_CHECK_CLOSE(doublet.threshold, 0.9f * curvature, 1e-3f);
      ++nRejected;
    }
  }
  BOOST_CHECK_GT(nRejected, 0u);
}

// The same pT threshold in any field, whatever its sign.
BOOST_AUTO_TEST_CASE(GraphCutsScaleWithTheField) {
  // the last two far enough apart for the phi window to matter
  ToyDetector detector = barrelDetector();
  detector.layers.back() = barrelLayer(83000, 180.f);
  SeederConfig config;
  config.minPt = 0.9_GeV;

  const auto numSeeds = [&](const float pT, const float field,
                            const float tuningField) {
    config.graph.tuningField = tuningField;
    SeederSetup setup = makeSeeder(detector, config, /*quiet=*/true);
    setup.options.bFieldInZ = field;
    const SpacePointContainer spacePoints =
        makeHelixSpacePoints(detector, 1 / pT, field, 0.3f, 0.2f);
    SeedContainer seeds;
    seeds.assignSpacePointContainer(spacePoints);
    setup.seeder.createSeeds(gbtsSpacePoints(spacePoints), setup.options,
                             seeds);
    return seeds.size();
  };

  for (const float field : {0.5_T, 1_T, 2_T, 3.8_T, -2_T, -3.8_T}) {
    BOOST_TEST_CONTEXT("field " << field / 1_T << " T") {
      BOOST_CHECK_EQUAL(numSeeds(0.95_GeV, field, 2_T), 1u);
      BOOST_CHECK_EQUAL(numSeeds(0.6_GeV, field, 2_T), 0u);
    }
  }
  // the same cuts taken as tuned at 3.8 T: there they are at 1.9 times the pT
  BOOST_CHECK_EQUAL(numSeeds(0.95_GeV, 3.8_T, 3.8_T), 0u);
  BOOST_CHECK_EQUAL(numSeeds(1.81_GeV, 3.8_T, 3.8_T), 1u);
}

// Without a field straight tracks are seeded, also the ones that miss the beam
// line, which no pT cut may reject.
BOOST_AUTO_TEST_CASE(SeedsWithoutAField) {
  const ToyDetector detector = barrelDetector();
  SeederSetup setup = makeSeeder(detector);
  setup.options.bFieldInZ = 0;

  const std::vector<Track> tracks = makeSparseTracks();
  for (const float d0 : {0.f, 0.2f, -0.2f}) {
    SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);
    for (auto sp : spacePoints) {
      const float phi = sp.phi() + std::asin(d0 / sp.r());
      sp.phi() = phi;
      sp.x() = sp.r() * std::cos(phi);
      sp.y() = sp.r() * std::sin(phi);
    }
    SeedContainer seeds;
    seeds.assignSpacePointContainer(spacePoints);
    std::vector<std::optional<Experimental::GbtsSeedFit>> fits;
    setup.seeder.createSeeds(gbtsSpacePoints(spacePoints), setup.options, seeds,
                             &fits);
    BOOST_CHECK_EQUAL(seeds.size(), tracks.size());
    for (const auto& fit : fits) {
      BOOST_REQUIRE(fit.has_value());
      BOOST_CHECK_SMALL(1. * fit->qOverPt, 1e-6);
    }
  }
}

// The curvature difference is cut on by size, and recorded so, whatever its
// sign. The default cut lets every toy triplet through, so a tight one.
BOOST_AUTO_TEST_CASE(ProfilerRecordsTheDeltaCurvatureCut) {
  const ToyDetector detector = barrelDetector();
  const SpacePointContainer spacePoints =
      makeSpacePoints(detector, makeDenseTracks());
  SeederConfig config;
  config.graph.maxDeltaCurvature = 1e-9f;
  const SeederSetup setup = makeSeeder(detector, config, /*quiet=*/true);

  Experimental::GbtsProfiler::Record record;
  SeedContainer seeds;
  seeds.assignSpacePointContainer(spacePoints);
  setup.seeder.createSeeds(gbtsSpacePoints(spacePoints), setup.options, seeds,
                           nullptr, &record);

  std::size_t nRejected = 0;
  for (const auto& triplet : record.rejectedTriplets) {
    if (triplet.cut == Experimental::GbtsCut::Triplet::DeltaCurvature) {
      BOOST_CHECK_GT(triplet.value, triplet.threshold);
      ++nRejected;
    }
  }
  BOOST_CHECK_GT(nRejected, 0u);
}

// A factor this large rejects a complete chain, recorded with the space points
// of the whole chain, for any q/pT its fit finds. The toy tracks are
// straight, so a few fits find exactly zero, which no factor rejects: seeds are
// lost, but not all of them.
BOOST_AUTO_TEST_CASE(ProfilerRecordsThePostFitQOverPtCut) {
  const ToyDetector detector = barrelDetector();
  const std::vector<Track> tracks = makeDenseTracks();
  const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);

  SeederConfig config;
  config.extraction.postFitQOverPtFactor = 1e12f;
  const SeederSetup setup = makeSeeder(detector, config, /*quiet=*/true);
  Experimental::GbtsProfiler::Record record;
  SeedContainer seeds;
  seeds.assignSpacePointContainer(spacePoints);
  setup.seeder.createSeeds(gbtsSpacePoints(spacePoints), setup.options, seeds,
                           nullptr, &record);
  BOOST_CHECK_LT(seeds.size(), runSeeding(detector, spacePoints).size());

  // the filter's largest |q/pT|, from the toy setup's 1 GeV minimum pT
  const float maxQOverPt = 1 / (1_GeV * setup.config.filter.minPtFraction);
  std::size_t nRejected = 0;
  for (const auto& rejection : record.filterRejections) {
    if (rejection.cut != Experimental::GbtsCut::Filter::PostFitQOverPt) {
      continue;
    }
    ++nRejected;
    BOOST_CHECK_GT(rejection.value, rejection.threshold);
    BOOST_CHECK_EQUAL(rejection.threshold, maxQOverPt);

    const auto& chain = rejection.spacePoints;
    BOOST_REQUIRE_EQUAL(chain.size(), rejection.pathLength + 2u);
    BOOST_CHECK_EQUAL(chain[0], rejection.inner);
    BOOST_CHECK_EQUAL(chain[1], rejection.outer);
    BOOST_CHECK_EQUAL(chain[chain.size() - 2], rejection.headInner);
    BOOST_CHECK_EQUAL(chain.back(), rejection.headOuter);
  }
  BOOST_CHECK_GT(nRejected, 0u);

  std::size_t nNoPathSurvived = 0;
  for (const auto& head : record.heads) {
    if (head.outcome == Experimental::GbtsHeadOutcome::NoPathSurvived) {
      ++nNoPathSurvived;
    }
  }
  BOOST_CHECK_GT(nNoPathSurvived, 0u);
}

// Follow every path from every head the search starts from over the recorded
// links, without the skipped ones: each has to end at exactly one filter
// rejection or be the candidate of its head, so that no path is lost silently.
BOOST_AUTO_TEST_CASE(ProfilerAccountsForEveryPath) {
  using Chain = std::vector<SpacePointIndex>;
  using Pair = std::pair<SpacePointIndex, SpacePointIndex>;
  using Triple = std::tuple<SpacePointIndex, SpacePointIndex, SpacePointIndex>;
  using FilterCut = Experimental::GbtsCut::Filter;
  using HeadOutcome = Experimental::GbtsHeadOutcome;

  std::map<std::string_view, std::size_t> nPerCut;
  std::size_t nSkipped = 0;
  for (const ToyDetector& detector : {barrelDetector(), forwardDetector()}) {
    for (const auto& tracks : {makeDenseTracks(), makeMixedLengthTracks(),
                               makeDenseForwardTracks()}) {
      for (const ConnectionLevels& levels :
           {ConnectionLevels{.level = 2, .byInnerLayer = {}},
            ConnectionLevels{.level = 4, .byInnerLayer = {}},
            ConnectionLevels{
                .level = 4,
                .byInnerLayer = {{detector.layers.front().id, 2}}}}) {
        for (const bool tightFilter : {false, true}) {
          const SpacePointContainer spacePoints =
              makeSpacePoints(detector, tracks);
          // the default filter lets every toy path through, so a tight one too
          SeederConfig config;
          if (tightFilter) {
            config.filter.maxDChi2Transverse = 1e-3f;
            config.filter.maxDChi2Longitudinal = 1e-3f;
          }
          const SeederSetup setup =
              makeSeeder(detector, config, /*quiet=*/true, levels);
          Experimental::GbtsProfiler::Record record;
          SeedContainer seeds;
          seeds.assignSpacePointContainer(spacePoints);
          setup.seeder.createSeeds(gbtsSpacePoints(spacePoints), setup.options,
                                   seeds, nullptr, &record);

          std::set<Triple> links;
          for (const auto& link : record.links) {
            BOOST_CHECK(
                links.emplace(link.inner, link.middle, link.outer).second);
          }
          // a skipped link is an accepted one, listed once
          for (const auto& link : record.skippedLinks) {
            BOOST_CHECK_EQUAL(
                links.erase({link.inner, link.middle, link.outer}), 1u);
            ++nSkipped;
          }
          std::map<Pair, std::vector<SpacePointIndex>> inwards;
          for (const auto& [inner, middle, outer] : links) {
            inwards[{middle, outer}].push_back(inner);
          }

          // what ends a path, by its space points, innermost first
          std::set<Chain> ends;
          for (const auto& rejection : record.filterRejections) {
            BOOST_CHECK(ends.insert(rejection.spacePoints).second);
            ++nPerCut[rejection.cut.name()];
            if (rejection.cut == FilterCut::ShortChain) {
              BOOST_CHECK_LT(rejection.value, rejection.threshold);
            }
            if (rejection.cut == FilterCut::WorseScore) {
              BOOST_CHECK_GE(rejection.value, rejection.threshold - 1e-4f);
            }
          }
          for (const auto& candidate : record.candidates) {
            BOOST_CHECK(ends.insert(candidate.spacePoints).second);
          }

          std::size_t nEnds = 0;
          std::size_t nLost = 0;
          const auto follow = [&](const auto& self,
                                  const Chain& chain) -> void {
            if (ends.contains(chain)) {
              ++nEnds;
              return;
            }
            const auto it = inwards.find({chain[0], chain[1]});
            if (it == inwards.end()) {
              ++nLost;
              return;
            }
            for (const SpacePointIndex inner : it->second) {
              Chain next = chain;
              next.insert(next.begin(), inner);
              self(self, next);
            }
          };
          for (const auto& head : record.heads) {
            if (head.outcome != HeadOutcome::ChainTooLong &&
                head.outcome != HeadOutcome::ChainTooShort &&
                head.outcome != HeadOutcome::BeyondMaxHeads) {
              follow(follow, {head.inner, head.outer});
            }
          }
          BOOST_CHECK_EQUAL(nLost, 0u);
          BOOST_CHECK_EQUAL(nEnds, ends.size());
        }
      }
    }
  }
  // the cases above do skip links and reach these cuts
  BOOST_CHECK_GT(nSkipped, 0u);
  BOOST_CHECK_GT(nPerCut[FilterCut::ShortChain.name()], 0u);
  BOOST_CHECK_GT(nPerCut[FilterCut::WorseScore.name()], 0u);
  BOOST_CHECK_GT(nPerCut[FilterCut::Chi2Transverse.name()] +
                     nPerCut[FilterCut::Chi2Longitudinal.name()],
                 0u);
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace Acts::Test
