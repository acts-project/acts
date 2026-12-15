// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Units.hpp"
#include "Acts/EventData/SeedContainer.hpp"
#include "Acts/EventData/SpacePointContainer.hpp"
#include "Acts/Seeding/GbtsConfig.hpp"
#include "Acts/Seeding/GbtsGeometry.hpp"
#include "Acts/Seeding/GbtsLayerDescription.hpp"
#include "Acts/Seeding/GbtsNodeStorage.hpp"
#include "Acts/Seeding/GbtsSeedFit.hpp"
#include "Acts/Seeding/GbtsTauLookupTable.hpp"
#include "Acts/Seeding/detail/GbtsFilterTypes.hpp"
#include "Acts/Seeding/detail/GbtsGraphBuilder.hpp"
#include "Acts/Seeding/detail/GbtsProfiler.hpp"
#include "Acts/Seeding/detail/GbtsTrackingFilter.hpp"
#include "Acts/Utilities/Logger.hpp"

#include <cstdint>
#include <memory>
#include <optional>
#include <utility>
#include <vector>

namespace Acts::Experimental {

/// Seed finder implementing the GBTS seeding workflow.
class GraphBasedTrackSeeder {
 public:
  /// Configuration struct for the GBTS seeding algorithm.
  struct Config {
    /// Minimum transverse momentum of the seeds. `graph.tripletPtFraction` and
    /// `filter.minPtFraction` leave a margin on it.
    float minPt = 1.0f * UnitConstants::GeV;

    /// Cuts and options of the doublet graph
    GbtsGraphConfig graph;
    /// Cuts and options of the filter following the chains of the graph
    GbtsFilterConfig filter;
    /// Cuts and options of the seed extraction
    GbtsExtractionConfig extraction;

    /// Enable the cluster width cuts: wide endcap rejection and tau narrowing.
    bool useClusterWidthCuts = false;
    /// Accepted tau range per cluster width bin, needed by the cluster width
    /// cuts and ignored without them.
    GbtsTauLookupTable tauLookupTable;
    /// Cluster width covered by one bin of the tau lookup table.
    float tauLutBinWidth = 0.05f * UnitConstants::mm;
    /// Maximum endcap cluster width.
    float maxEndcapClusterWidth = 0.35f * UnitConstants::mm;
    /// Half-length in local y of a pixel module, against which the distance of
    /// a cluster to the module edge is measured.
    float moduleHalfLengthY = 10.0f * UnitConstants::mm;
    /// Distance to the module edge below which a cluster may be shortened,
    /// which switches to the tau lookup table's near-edge bounds.
    float moduleEdgeTolerance = 0.3f * UnitConstants::mm;
  };

  /// Options that may change from event to event.
  struct Options {
    /// Magnetic field in z in ACTS units, for the cuts on the doublet graph.
    /// The tracking filter bends with the field of the geometry's bin links.
    float bFieldInZ{};
  };

  /// @param config Configuration for the seed finder
  /// @param geometry GBTS geometry
  /// @param logger Logging instance
  GraphBasedTrackSeeder(const Config& config,
                        std::shared_ptr<const GbtsGeometry> geometry,
                        std::unique_ptr<const Logger> logger = getDefaultLogger(
                            "GraphBasedTrackSeeder", Logging::Level::INFO));

  /// Create an empty node storage matching this seeder's configuration.
  ///
  /// Fill it through GbtsNodeStorage::insert, then call
  /// GbtsNodeStorage::finalize before handing it to createSeeds.
  /// @return An empty node storage
  GbtsNodeStorage makeNodeStorage() const;

  /// Create seeds from an ACTS space point container.
  ///
  /// Convenience wrapper that builds and finalizes the node storage itself. The
  /// container must carry the `gbtsLayerIndex`, `clusterWidth` and
  /// `localPositionY` columns.
  /// @param spacePoints Space point container
  /// @param options Event based options such as magnetic field strength
  /// @param outputSeeds Container with generated seeds
  /// @param profile Filled with what every cut accepts and rejects, replacing
  ///                what it held, if not null. Costs time and memory.
  void createSeeds(const SpacePointContainer& spacePoints,
                   const Options& options, SeedContainer& outputSeeds,
                   detail::GbtsProfiler::Record* profile = nullptr) const;

  /// Create seeds from a finalized node storage.
  /// @param nodeStorage Finalized graph node storage
  /// @param options Event based options such as magnetic field strength
  /// @param outputSeeds Container with generated seeds
  /// @param outputFits Fit of the tracking filter to each generated seed
  /// @param profile Filled with what every cut accepts and rejects, replacing
  ///                what it held, if not null. Costs time and memory.
  void createSeeds(
      const GbtsNodeStorage& nodeStorage, const Options& options,
      SeedContainer& outputSeeds,
      std::vector<std::optional<GbtsSeedFit>>* outputFits = nullptr,
      detail::GbtsProfiler::Record* profile = nullptr) const;

 private:
  /// candidate seed metadata produced by the GBTS algorithm.
  struct SeedCandidateProperties {
    /// @param quality Seed quality score
    /// @param clone Whether the candidate was rejected as a clone
    /// @param sps Vector of graph node indices
    SeedCandidateProperties(float quality, bool clone,
                            std::vector<SpacePointIndex> sps)
        : seedQuality(quality), isClone(clone), nodes(std::move(sps)) {}

    /// Seed quality score.
    float seedQuality{};
    /// Clone flag.
    bool isClone{};
    /// Graph node indices.
    std::vector<SpacePointIndex> nodes;
    /// Fit of the tracking filter.
    std::optional<GbtsSeedFit> fit;
  };

  /// Output seed metadata
  struct OutputSeedProperties {
    /// @param quality Seed quality score
    /// @param sps Vector of space point indices in the seed
    OutputSeedProperties(float quality, std::vector<std::uint32_t> sps)
        : seedQuality(quality), spacePoints(std::move(sps)) {}

    /// Quality of seed.
    float seedQuality{};
    /// Index of spacepoints in seed.
    std::vector<std::uint32_t> spacePoints;
    /// Fit of the tracking filter.
    std::optional<GbtsSeedFit> fit;
  };

  Config m_cfg;

  std::shared_ptr<const GbtsGeometry> m_geometry;

  /// Smallest minimum seed level over the geometry's bin links
  std::uint8_t m_smallestMinSeedLevel =
      GbtsBinConnection::kSmallestMinSeedLevel;

  std::unique_ptr<const Logger> m_logger;

  detail::GbtsGraphBuilder m_graphBuilder;

  detail::GbtsTrackingFilter m_filter;

  const Logger& logger() const { return *m_logger; }

  /// Extract seed candidates from the graph.
  /// @param nodeStorage Storage containing the graph nodes
  /// @param graph The graph
  /// @param vOutputSeeds Output vector for seed candidates
  /// @param withFits Whether the fit of the filter to each seed is kept
  /// @param profile Records the path heads, the filter rejections and the seed
  ///                candidates, if not null
  void extractSeedsFromTheGraph(const GbtsNodeStorage& nodeStorage,
                                const detail::GbtsGraph& graph,
                                std::vector<OutputSeedProperties>& vOutputSeeds,
                                bool withFits,
                                detail::GbtsProfiler::Record* profile) const;

  /// A fitted path: the filter's state at its end, and its edges, the head
  /// edge first.
  struct FittedPath {
    detail::GbtsEdgeState state;
    std::vector<std::uint32_t> edges;
  };

  /// Extract the best fitted path from every edge inwards to a root edge.
  /// @param nodeStorage Storage containing the graph nodes
  /// @param graph The graph
  /// @param outerHits Set for the outer node of each edge too far out to head
  ///                  a path, which the clone removal counts as taken twice
  /// @param profile Records the path heads and the filter rejections, if not
  ///                null
  /// @return The fitted paths
  std::vector<FittedPath> extractBestPathPerEdge(
      const GbtsNodeStorage& nodeStorage, const detail::GbtsGraph& graph,
      std::vector<std::uint8_t>& outerHits,
      detail::GbtsProfiler::Record* profile) const;

  /// `extractBestPathPerEdge`, compiled with and without the profiling.
  template <bool doProfile>
  std::vector<FittedPath> extractBestPathPerEdgeImpl(
      const GbtsNodeStorage& nodeStorage, const detail::GbtsGraph& graph,
      std::vector<std::uint8_t>& outerHits,
      detail::GbtsProfiler::Record* profile) const;
};

}  // namespace Acts::Experimental
