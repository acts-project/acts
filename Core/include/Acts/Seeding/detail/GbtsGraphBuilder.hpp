// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Seeding/GbtsConfig.hpp"
#include "Acts/Seeding/GbtsGeometry.hpp"
#include "Acts/Seeding/GbtsLayerDescription.hpp"
#include "Acts/Seeding/GbtsNodeStorage.hpp"
#include "Acts/Seeding/detail/GbtsEdge.hpp"
#include "Acts/Seeding/detail/GbtsProfiler.hpp"
#include "Acts/Utilities/Logger.hpp"

#include <cstdint>
#include <memory>
#include <span>
#include <utility>
#include <vector>

namespace Acts::Experimental::detail {

/// The doublet graph of the GBTS workflow, as built by `GbtsGraphBuilder`.
struct GbtsGraph {
  /// The graph edges, i.e. the doublets.
  std::vector<GbtsEdge> edgeStorage;

  /// The inner neighbours of edge `e` are `neighbours[neighbourOffsets[e]]` up
  /// to, not including, `neighbours[neighbourOffsets[e + 1]]`, in the order
  /// they were linked.
  std::vector<std::uint32_t> neighbourOffsets;
  /// Inner neighbour edges of all edges, see `neighbourOffsets`.
  std::vector<std::uint32_t> neighbours;

  /// The inner neighbour edges of an edge
  /// @param edge Index of the edge in `edgeStorage`
  /// @return The indices of its inner neighbours
  std::span<const std::uint32_t> innerNeighbours(std::uint32_t edge) const {
    return std::span(neighbours)
        .subspan(neighbourOffsets[edge],
                 neighbourOffsets[edge + 1] - neighbourOffsets[edge]);
  }
};

/// Builds the doublet graph of the GBTS workflow.
///
/// Turns a finalized `GbtsNodeStorage` into a graph whose edges are doublets
/// and whose links are the doublet pairs that a triplet cut accepted.
/// `GraphBasedTrackSeeder` follows the best fitted path along those links
/// from every edge to produce seeds.
class GbtsGraphBuilder {
 public:
  /// @param config Configuration for the graph
  /// @param minPt Minimum transverse momentum
  /// @param geometry GBTS geometry
  /// @param logger Logging instance
  GbtsGraphBuilder(const GbtsGraphConfig& config, float minPt,
                   std::shared_ptr<const GbtsGeometry> geometry,
                   std::unique_ptr<const Acts::Logger> logger =
                       Acts::getDefaultLogger("GbtsGraphBuilder",
                                              Acts::Logging::Level::INFO));

  /// Build doublet graph from nodes.
  /// @param nodeStorage Data storage containing nodes
  /// @param bFieldInZ Magnetic field in z, in GeV/(e*mm)
  /// @param profile Records the doublets and triplets accepted and rejected,
  ///                if not null
  /// @return The graph, with its edges and the links between them
  GbtsGraph buildTheGraph(const GbtsNodeStorage& nodeStorage, float bFieldInZ,
                          GbtsProfiler::Record* profile = nullptr) const;

 private:
  /// `buildTheGraph`, compiled with and without the profiling so that the
  /// graph costs nothing extra without a profiler.
  template <bool doProfile>
  GbtsGraph buildTheGraphImpl(const GbtsNodeStorage& nodeStorage,
                              float bFieldInZ,
                              GbtsProfiler::Record* profile) const;

  GbtsGraphConfig m_cfg;
  float m_minPt{};

  std::shared_ptr<const GbtsGeometry> m_geometry;

  /// Per eta bin, the lowest level an edge whose inner node is in it needs to
  /// be on a chain long enough for a seed.
  std::vector<std::uint32_t> m_binMinEdgeLevel;

  std::unique_ptr<const Acts::Logger> m_logger;

  const Acts::Logger& logger() const { return *m_logger; }
};

}  // namespace Acts::Experimental::detail
