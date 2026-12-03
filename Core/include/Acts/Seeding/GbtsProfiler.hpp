// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/EventData/Types.hpp"
#include "Acts/Seeding/GbtsProfilerTypes.hpp"

#include <cstdint>
#include <string_view>
#include <vector>

namespace Acts::Experimental {

/// Records what the GBTS cuts let through and what they reject, for studies of
/// where seeds are lost.
///
/// A caller that wants the records of a `GraphBasedTrackSeeder::createSeeds`
/// call hands it an `Event` to fill. A space point is always identified by the
/// index the caller inserted it with, so the records can be matched to truth
/// afterwards.
///
/// Each candidate is recorded once, at the first cut it fails, in the order the
/// cuts are applied. A pair or triplet that is never formed, because it falls
/// outside the phi window or the layer connections, does not appear at all.
/// Neither does a space point the node storage rejects: `insert` tells the
/// caller by returning no value, which a caller using the space point container
/// overload of `createSeeds` does not see.
///
/// What a record failed, or became of it, is a name from
/// `GbtsProfilerTypes.hpp`, e.g. `GbtsDoubletCut::Curvature`, which also lists
/// every name of each kind in `all`. Compare against those constants rather
/// than spelled out strings, so that a misspelt name does not compile.
///
/// One busy event records on the order of ten million rejections, so a caller
/// processing many events should not keep them all.
struct GbtsProfiler {
  /// An accepted doublet, i.e. a graph edge.
  struct Edge {
    /// The inner space point.
    SpacePointIndex inner{};
    /// The outer space point.
    SpacePointIndex outer{};
  };

  /// A rejected doublet.
  struct Doublet {
    /// The inner space point.
    SpacePointIndex inner{};
    /// The outer space point.
    SpacePointIndex outer{};
    /// The cut it failed, one of `GbtsDoubletCut`.
    std::string_view cut;
    /// The value cut on, e.g. the curvature for the `Curvature` cut.
    float value{};
    /// The threshold it failed, zero for a cut without one.
    float threshold{};
  };

  /// An accepted triplet, i.e. a link between two edges.
  struct Link {
    /// The inner space point.
    SpacePointIndex inner{};
    /// The middle space point, shared by the two edges.
    SpacePointIndex middle{};
    /// The outer space point.
    SpacePointIndex outer{};
  };

  /// A rejected triplet. Its inner edge may be one the graph builder dropped
  /// afterwards, recorded as a `ShortChain` doublet, so that what cost such an
  /// edge its links is known.
  struct Triplet {
    /// The inner space point.
    SpacePointIndex inner{};
    /// The middle space point, shared by the two edges.
    SpacePointIndex middle{};
    /// The outer space point.
    SpacePointIndex outer{};
    /// The cut it failed, one of `GbtsTripletCut`.
    std::string_view cut;
    /// The value cut on, e.g. |tau ratio| for the `TauRatio` cut.
    float value{};
    /// The threshold it failed, zero for a cut without one.
    float threshold{};
  };

  /// An edge as the head of a path, the outermost edge of its seed candidate.
  struct Head {
    /// The inner space point of the edge.
    SpacePointIndex inner{};
    /// The outer space point of the edge.
    SpacePointIndex outer{};
    /// What became of it, one of `GbtsHeadOutcome`.
    std::string_view outcome;
    /// Edges on the longest path from it inwards, itself included.
    std::uint32_t maxPathLength{};
  };

  /// A path the tracking filter or the path search cut short, or a complete
  /// path that did not become the candidate of its head, whose innermost edge
  /// then counts as the failed one.
  struct FilterRejection {
    /// The inner space point of the head edge the path started from.
    SpacePointIndex headInner{};
    /// The outer space point of the head edge.
    SpacePointIndex headOuter{};
    /// The inner space point of the edge that failed to extend the path, the
    /// head edge itself if that failed.
    SpacePointIndex inner{};
    /// The outer space point of that edge.
    SpacePointIndex outer{};
    /// The cut it failed, one of `GbtsFilterCut`.
    std::string_view cut;
    /// Edges on the path before the failed one.
    std::uint32_t pathLength{};
    /// The value cut on, see `GbtsFilterCut`.
    float value{};
    /// The threshold it failed.
    float threshold{};
    /// The space points of the path up to and including the edge that
    /// failed, innermost first: `inner`, `outer`, ..., `headInner`,
    /// `headOuter`, `pathLength + 2` in all.
    std::vector<SpacePointIndex> spacePoints;
  };

  /// A seed candidate, i.e. the best path from a head edge.
  struct Candidate {
    /// Its space points, innermost first.
    std::vector<SpacePointIndex> spacePoints;
    /// The quality the clone removal ranks by, lower is better.
    float quality{};
    /// What became of it, one of `GbtsCandidateFate`.
    std::string_view fate;
    /// Its space points that better candidates own; it is a clone when
    /// more than `shareThreshold` of `spacePoints` are.
    std::uint32_t nShared{};
    /// `hitShareThreshold`, zero for a candidate the clone removal never saw.
    float shareThreshold{};
    /// The candidate, by its index in `Event::candidates`, that owns most of
    /// its shared space points (the better one on a tie), -1 if it shares
    /// none. For a clone, the candidate it is a clone of.
    std::int32_t sharedWith{-1};
  };

  /// What one `createSeeds` call recorded.
  struct Event {
    /// Accepted doublets, in the order the graph builder made them.
    std::vector<Edge> edges;
    /// Rejected doublets.
    std::vector<Doublet> rejectedDoublets;
    /// Accepted triplets.
    std::vector<Link> links;
    /// Rejected triplets.
    std::vector<Triplet> rejectedTriplets;
    /// The `links` no path follows, whatever its head. A path goes from an edge
    /// to one exactly one level up, the level being the longest chain outwards,
    /// so a link is skipped when its inner edge has a longer chain outwards
    /// through another edge, or lies in a chain above `maxChainLength`.
    std::vector<Link> skippedLinks;
    /// What became of each edge as a path head, in the order of `edges`.
    std::vector<Head> heads;
    /// Paths cut short or not chosen. With `skippedLinks`, every path from a
    /// head the search starts from is either here or the head's candidate. One
    /// edge may fail on several paths from the same head.
    std::vector<FilterRejection> filterRejections;
    /// Seed candidates, one per head with the outcome `Candidate`.
    std::vector<Candidate> candidates;
  };
};

}  // namespace Acts::Experimental
