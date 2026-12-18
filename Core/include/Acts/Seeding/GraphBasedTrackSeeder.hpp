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
#include "Acts/Seeding/GbtsChainQuality.hpp"
#include "Acts/Seeding/GbtsGeometry.hpp"
#include "Acts/Seeding/GbtsLayerDescription.hpp"
#include "Acts/Seeding/GbtsNodeStorage.hpp"
#include "Acts/Seeding/GbtsSeedFit.hpp"
#include "Acts/Seeding/GbtsTauLookupTable.hpp"
#include "Acts/Seeding/GbtsTrackingFilter.hpp"
#include "Acts/Seeding/detail/GbtsGraphTypes.hpp"
#include "Acts/Seeding/detail/GbtsProfiler.hpp"
#include "Acts/Utilities/Logger.hpp"

#include <cstdint>
#include <limits>
#include <memory>
#include <optional>
#include <utility>
#include <vector>

namespace Acts::Experimental {

struct GbtsGraph;
class GbtsGraphBuilder;

/// Seed finder implementing the GBTS seeding workflow.
class GraphBasedTrackSeeder {
 public:
  /// Configuration struct for the GBTS seeding algorithm.
  struct Config {
    /// Accepted tau range per cluster width bin, needed by the cluster width
    /// cuts and ignored without them.
    GbtsTauLookupTable tauLookupTable;
    /// Enable the cluster width cuts: wide endcap rejection and tau narrowing.
    bool useClusterWidthCuts = false;
    /// Maximum number of phi slices.
    float nMaxPhiSlice = 53;  // used to calculate phi slices

    // Seed extraction options

    /// Longest chain of edges taken into account. Edges in longer chains take
    /// no part in the seed extraction.
    std::uint32_t maxChainLength = 15;
    /// Number of edges of a chain a seed is searched from, inwards to the root
    /// of the chain. No limit by default.
    std::uint32_t maxHeadsPerChain = std::numeric_limits<std::uint32_t>::max();
    /// Whether these are the outermost edges of the chain, which keeps the
    /// seeds long, or the innermost ones that can make a seed, which is faster
    /// but leaves the outer hits of a long chain out.
    bool headsFromOutside = true;
    /// Threshold for hit sharing between seeds.
    float hitShareThreshold = 0.49;
    /// Tighter |q/pT| cut on the fitted chain, as a factor on the filter's
    /// largest |q/pT|; values below 1 do nothing.
    float postFitQOverPtFactor = 0.0f;
    // GbtsNodeStorage options
    /// Maximum endcap cluster width.
    float maxEndcapClusterWidth = 0.35f * Acts::UnitConstants::mm;
    /// Half-length in local y of a pixel module, against which the distance of
    /// a cluster to the module edge is measured.
    float moduleHalfLengthY = 10.0f * Acts::UnitConstants::mm;
    /// Distance to the module edge below which a cluster may be shortened,
    /// which switches to the tau lookup table's near-edge bounds.
    float moduleEdgeTolerance = 0.3f * Acts::UnitConstants::mm;
    /// Cluster width covered by one bin of the tau lookup table.
    float tauLutBinWidth = 0.05f * Acts::UnitConstants::mm;
    /// Multiples of the phi slice width duplicated either side of the
    /// wrap-around, so a sliding window never has to wrap.
    float phiIndexMargin = 1.5f;
  };

  /// Derived configuration struct that contains calculated parameters based on
  /// the configuration.
  struct DerivedConfig : public Config {
    /// Construct derived configuration from base configuration.
    /// @param config Base configuration to derive from
    explicit DerivedConfig(const Config& config);

    /// Phi slice width
    float phiSliceWidth = std::numeric_limits<float>::quiet_NaN();
  };

  /// Optional inputs for variables passed in
  /// or derived during runtime.
  struct Options {
    /// Magnetic field in z
    /// units of GeV/(e*mm).
    float bFieldInZ{};
  };

  /// Seeder that ranks the chains with `GbtsScoreQuality` in its default
  /// configuration.
  /// @param config Configuration for the seed finder
  /// @param geometry GBTS geometry
  /// @param logger Logging instance
  GraphBasedTrackSeeder(const DerivedConfig& config,
                        std::shared_ptr<GbtsGeometry> geometry,
                        std::unique_ptr<const Acts::Logger> logger =
                            Acts::getDefaultLogger("Finder",
                                                   Acts::Logging::Level::INFO));

  /// Seeder that ranks the chains with the given quality. The chain search is
  /// compiled for its type, so its calls there are direct.
  /// @param config Configuration for the seed finder
  /// @param geometry GBTS geometry
  /// @param chainQuality Quality of the chains, not null
  /// @param logger Logging instance
  template <GbtsChainQualityConcept quality_t>
  GraphBasedTrackSeeder(const DerivedConfig& config,
                        std::shared_ptr<GbtsGeometry> geometry,
                        std::shared_ptr<quality_t> chainQuality,
                        std::unique_ptr<const Acts::Logger> logger =
                            Acts::getDefaultLogger("Finder",
                                                   Acts::Logging::Level::INFO));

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
  /// @param graphBuilder Doublet graph builder
  /// @param filter Tracking filter to be applied
  /// @param options Event based options such as magnetic field strength
  /// @param outputSeeds Container with generated seeds
  /// @param profile Filled with what every cut accepts and rejects, replacing
  ///                what it held, if not null. Costs time and memory.
  void createSeeds(const SpacePointContainer& spacePoints,
                   const GbtsGraphBuilder& graphBuilder,
                   const GbtsTrackingFilter& filter, const Options& options,
                   SeedContainer& outputSeeds,
                   detail::GbtsProfiler::Record* profile = nullptr) const;

  /// Create seeds from a finalized node storage.
  /// @param nodeStorage Finalized graph node storage
  /// @param graphBuilder Doublet graph builder
  /// @param filter Tracking filter to be applied
  /// @param options Event based options such as magnetic field strength
  /// @param outputSeeds Container with generated seeds
  /// @param outputFits Fit of the tracking filter to each generated seed
  /// @param profile Filled with what every cut accepts and rejects, replacing
  ///                what it held, if not null. Costs time and memory.
  void createSeeds(
      GbtsNodeStorage& nodeStorage, const GbtsGraphBuilder& graphBuilder,
      const GbtsTrackingFilter& filter, const Options& options,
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

  DerivedConfig m_cfg;

  /// Quality of the chains, of the type `m_extractBestPathPerEdge` was
  /// compiled for
  std::shared_ptr<const void> m_chainQuality;

  std::shared_ptr<const GbtsGeometry> m_geometry;

  /// Smallest minimum seed level over the geometry's bin links
  std::uint8_t m_smallestMinSeedLevel =
      GbtsBinConnection::kSmallestMinSeedLevel;

  std::unique_ptr<const Acts::Logger> m_logger =
      Acts::getDefaultLogger("Finder", Acts::Logging::Level::INFO);

  const Acts::Logger& logger() const { return *m_logger; }

  /// Extract seed candidates from the graph.
  /// @param nodeStorage Storage containing the graph nodes
  /// @param graph The graph
  /// @param vOutputSeeds Output vector for seed candidates
  /// @param filter Tracking filter to be applied
  /// @param withFits Whether the fit of the filter to each seed is kept
  /// @param profile Records the path heads, the filter rejections and the seed
  ///                candidates, if not null
  void extractSeedsFromTheGraph(const GbtsNodeStorage& nodeStorage,
                                const GbtsGraph& graph,
                                std::vector<OutputSeedProperties>& vOutputSeeds,
                                const GbtsTrackingFilter& filter, bool withFits,
                                detail::GbtsProfiler::Record* profile) const;

  /// A fitted path: the filter's state at its end, its edges, the head edge
  /// first, and its quality.
  struct FittedPath {
    detail::GbtsEdgeState state;
    std::vector<std::uint32_t> edges;
    float quality{};
  };

  /// `extractBestPathPerEdge` compiled for the type of the chain quality
  using ExtractBestPathPerEdge = std::vector<FittedPath> (
      GraphBasedTrackSeeder::*)(const GbtsNodeStorage&, const GbtsGraph&,
                                const GbtsTrackingFilter&,
                                std::vector<std::uint8_t>&,
                                detail::GbtsProfiler::Record*) const;

  /// The search for the chain quality's type
  ExtractBestPathPerEdge m_extractBestPathPerEdge = nullptr;

  /// @param config Configuration for the seed finder
  /// @param geometry GBTS geometry
  /// @param chainQuality Quality of the chains
  /// @param extractBestPathPerEdge The search for its type
  /// @param logger Logging instance
  GraphBasedTrackSeeder(const DerivedConfig& config,
                        std::shared_ptr<GbtsGeometry> geometry,
                        std::shared_ptr<const void> chainQuality,
                        ExtractBestPathPerEdge extractBestPathPerEdge,
                        std::unique_ptr<const Acts::Logger> logger);

  /// Extract the best fitted path from every edge inwards to a root edge.
  /// @param nodeStorage Storage containing the graph nodes
  /// @param graph The graph
  /// @param filter Tracking filter fitting the paths
  /// @param outerHits Set for the outer node of each edge too far out to head
  ///                  a path, which the clone removal counts as taken twice
  /// @param profile Records the path heads and the filter rejections, if not
  ///                null
  /// @return The fitted paths
  template <GbtsChainQualityConcept quality_t>
  std::vector<FittedPath> extractBestPathPerEdge(
      const GbtsNodeStorage& nodeStorage, const GbtsGraph& graph,
      const GbtsTrackingFilter& filter, std::vector<std::uint8_t>& outerHits,
      detail::GbtsProfiler::Record* profile) const;

  /// `extractBestPathPerEdge`, compiled with and without the profiling.
  template <bool doProfile, GbtsChainQualityConcept quality_t>
  std::vector<FittedPath> extractBestPathPerEdgeImpl(
      const GbtsNodeStorage& nodeStorage, const GbtsGraph& graph,
      const GbtsTrackingFilter& filter, std::vector<std::uint8_t>& outerHits,
      detail::GbtsProfiler::Record* profile,
      const quality_t& chainQuality) const;
};

}  // namespace Acts::Experimental

#include "Acts/Seeding/GraphBasedTrackSeeder.ipp"
