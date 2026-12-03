// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/EventData/Types.hpp"

#include <array>
#include <cstdint>
#include <string_view>
#include <vector>

namespace Acts::Experimental::detail {

/// Doublet cuts, applied by `GbtsGraphBuilder` to the pairs in a phi window.
namespace GbtsDoubletCut {
/// The outer node has no outgoing link to cut its z0 against.
inline constexpr std::string_view IsolatedOuterNode = "IsolatedOuterNode";
/// The outer node has no edges, or they are on chains too short for an edge
/// to them to reach a seed: the value is the level such an edge would have,
/// the threshold the level its bin needs.
inline constexpr std::string_view ShortChainOuterNode = "ShortChainOuterNode";
/// The radial separation is below `minDeltaRadius`.
inline constexpr std::string_view MinDeltaRadius = "MinDeltaRadius";
/// The pair's direction does not cross one of its strips.
inline constexpr std::string_view StripCrossing = "StripCrossing";
/// |cot(theta)| above `maxAbsTau`.
inline constexpr std::string_view MaxAbsTau = "MaxAbsTau";
/// Outside the inner node's cluster width tau window.
inline constexpr std::string_view InnerTauWindow = "InnerTauWindow";
/// Outside the outer node's cluster width tau window.
inline constexpr std::string_view OuterTauWindow = "OuterTauWindow";
/// z0 not in the outer node's z0 histogram.
inline constexpr std::string_view Z0Histogram = "Z0Histogram";
/// z0 outside the geometry's z0 window.
inline constexpr std::string_view Z0Range = "Z0Range";
/// z at `maxOuterRadius` outside the RoI.
inline constexpr std::string_view ZAtOuterRadius = "ZAtOuterRadius";
/// |curvature| above the curvature cut.
inline constexpr std::string_view Curvature = "Curvature";
/// No incoming edge of the outer node matched in tau.
inline constexpr std::string_view MatchBeforeCreate = "MatchBeforeCreate";
/// The edge storage was full.
inline constexpr std::string_view EdgeLimit = "EdgeLimit";
/// The edge's level, the longest chain outwards, is below the level its bin
/// needs.
inline constexpr std::string_view ShortChain = "ShortChain";

/// Every doublet cut.
inline constexpr std::array all = {
    IsolatedOuterNode, ShortChainOuterNode, MinDeltaRadius, StripCrossing,
    MaxAbsTau,         InnerTauWindow,      OuterTauWindow, Z0Histogram,
    Z0Range,           ZAtOuterRadius,      Curvature,      MatchBeforeCreate,
    EdgeLimit,         ShortChain};
}  // namespace GbtsDoubletCut

/// Link cuts, applied by `GbtsGraphBuilder` to a new edge and an incoming
/// edge of its outer node.
namespace GbtsTripletCut {
/// |tau ratio| above the looser of the two layer pairs' tau ratio cuts.
inline constexpr std::string_view TauRatio = "TauRatio";
/// |dPhi| above `cutDPhiMax`.
inline constexpr std::string_view DeltaPhi = "DeltaPhi";
/// |dCurvature| above `cutDCurvMax`.
inline constexpr std::string_view DeltaCurvature = "DeltaCurvature";
/// The tau ratio, dPhi and dCurvature, each divided by its cut, add up to
/// more than `sumRatioCutMax`.
inline constexpr std::string_view SumRatio = "SumRatio";
/// The barrel triplet validation could not fit the three points.
inline constexpr std::string_view ValidationDegenerate = "ValidationDegenerate";
/// The barrel triplet validation found |d0| above `d0Max`.
inline constexpr std::string_view ValidationD0 = "ValidationD0";
/// The barrel triplet validation found pT below its minimum.
inline constexpr std::string_view ValidationPt = "ValidationPt";
/// The barrel triplet validation found a high pT triplet with a loose tau
/// ratio.
inline constexpr std::string_view ValidationHighPtTauRatio =
    "ValidationHighPtTauRatio";

/// Every triplet cut.
inline constexpr std::array all = {TauRatio,
                                   DeltaPhi,
                                   DeltaCurvature,
                                   SumRatio,
                                   ValidationDegenerate,
                                   ValidationD0,
                                   ValidationPt,
                                   ValidationHighPtTauRatio};
}  // namespace GbtsTripletCut

/// What ends a path: the tracking filter's cuts, applied while it is extended
/// by one edge, the cuts on the complete path, and the path search's own.
namespace GbtsFilterCut {
/// The track turns 90 degrees or more away from the head edge, in the
/// prediction or in the updated state.
inline constexpr std::string_view TurnedPastHeadFrame = "TurnedPastHeadFrame";
/// chi2 in the transverse plane above `maxDChi2Transverse`.
inline constexpr std::string_view Chi2Transverse = "Chi2Transverse";
/// chi2 along the layer above `maxDChi2Longitudinal`.
inline constexpr std::string_view Chi2Longitudinal = "Chi2Longitudinal";
/// |q/pT| of the updated state above the filter's largest |q/pT|, from
/// `minPt` and `minPtFraction`.
inline constexpr std::string_view QOverPt = "QOverPt";
/// z0 of the updated state outside the geometry's z0 window.
inline constexpr std::string_view Z0 = "Z0";
/// |q/pT| of a complete chain times `postFitQOverPtFactor` above the
/// filter's largest |q/pT|.
inline constexpr std::string_view PostFitQOverPt = "PostFitQOverPt";
/// The path is complete below the `minSeedLevel` of its innermost connection,
/// or no way on from the edge can reach the smallest `minSeedLevel` of the
/// connections: the value is the edges it has or could have, the threshold
/// the level needed.
inline constexpr std::string_view ShortChain = "ShortChain";
/// Another path from the same head has a better score per space point: the
/// value is the quality of the complete path, or the best one an incomplete
/// path could still reach, the threshold that of the path preferred to it.
/// Lower is better, as for a candidate's quality.
inline constexpr std::string_view WorseScore = "WorseScore";

/// Every tracking filter cut.
inline constexpr std::array all = {
    TurnedPastHeadFrame, Chi2Transverse, Chi2Longitudinal, QOverPt, Z0,
    PostFitQOverPt,      ShortChain,     WorseScore};
}  // namespace GbtsFilterCut

/// What became of an edge as the head of a path.
namespace GbtsHeadOutcome {
/// Its best path is a seed candidate.
inline constexpr std::string_view Candidate = "Candidate";
/// It lies in a chain longer than `maxChainLength`.
inline constexpr std::string_view ChainTooLong = "ChainTooLong";
/// The longest path from it is shorter than the smallest `minSeedLevel` of
/// the connections, or it has no inner neighbour, so no path from it reaches
/// three space points.
inline constexpr std::string_view ChainTooShort = "ChainTooShort";
/// The tracking filter rejected the edge itself.
inline constexpr std::string_view FilterRejected = "FilterRejected";
/// No path from it was accepted: the tracking filter cut it short, it ended
/// below the `minSeedLevel` of its innermost connection, or the post-fit
/// curvature cut rejected it.
inline constexpr std::string_view NoPathSurvived = "NoPathSurvived";

/// Every path head outcome.
inline constexpr std::array all = {Candidate, ChainTooLong, ChainTooShort,
                                   FilterRejected, NoPathSurvived};
}  // namespace GbtsHeadOutcome

/// What became of a seed candidate.
namespace GbtsCandidateFate {
/// Output as a seed.
inline constexpr std::string_view Seed = "Seed";
/// Removed as a clone of a better candidate.
inline constexpr std::string_view Clone = "Clone";

/// Every candidate fate.
inline constexpr std::array all = {Seed, Clone};
}  // namespace GbtsCandidateFate

/// Why a check rejected a candidate, filled in by the check for the caller
/// to record.
struct GbtsCutFailure {
  /// The cut it failed, one of the names above.
  std::string_view cut;
  /// The value cut on.
  float value{};
  /// The threshold it failed, zero for a cut without one.
  float threshold{};
};

/// Records what the GBTS cuts let through and what they reject, for studies of
/// where seeds are lost.
///
/// A caller that wants the records of a `GraphBasedTrackSeeder::createSeeds`
/// call hands it a `Record` to fill. A space point is always identified by the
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
/// What a doublet, triplet or path failed, or became of it, is one of the names
/// above, e.g. `GbtsDoubletCut::Curvature`, whose kind also lists every name in
/// `all`. Compare against those constants rather
/// than spelled out strings, so that a misspelt name does not compile.
///
/// One busy event gives on the order of ten million rejections, so a caller
/// processing many events should not keep all their records.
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
    /// The value cut on, e.g. |curvature| for the `Curvature` cut.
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
    /// `hitShareThreshold`.
    float shareThreshold{};
    /// The candidate, by its index in `Record::candidates`, that owns most of
    /// its shared space points (the better one on a tie), -1 if it shares
    /// none. For a clone, the candidate it is a clone of.
    std::int32_t sharedWith{-1};
  };

  /// What one `createSeeds` call recorded.
  struct Record {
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

}  // namespace Acts::Experimental::detail
