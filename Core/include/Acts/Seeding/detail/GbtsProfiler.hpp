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

/// A cut a doublet, triplet or path can fail, known by its name. Only the cuts
/// listed in the nested types exist, so that a record cannot hold a misspelt
/// one, and cuts of different kinds never compare equal.
class GbtsCut {
 public:
  struct Doublet;
  struct Triplet;
  struct Filter;

  /// No cut, with an empty name.
  constexpr GbtsCut() = default;

  /// @return The name, with its kind, e.g. "Doublet::Curvature". It points at a
  ///         string literal.
  constexpr std::string_view name() const { return m_name; }

  /// Cuts are equal if their names are.
  friend constexpr bool operator==(const GbtsCut&, const GbtsCut&) = default;

 private:
  explicit constexpr GbtsCut(std::string_view name) : m_name(name) {}

  std::string_view m_name;
};

/// Doublet cuts, applied by `GbtsGraphBuilder` to the pairs in a phi window.
struct GbtsCut::Doublet {
  /// The outer node has no outgoing link to cut its z0 against.
  static constexpr GbtsCut IsolatedOuterNode{"Doublet::IsolatedOuterNode"};
  /// The outer node has no edges, or they are on chains too short for an edge
  /// to them to reach a seed: the value is the level such an edge would have,
  /// the threshold the level its bin needs.
  static constexpr GbtsCut ShortChainOuterNode{"Doublet::ShortChainOuterNode"};
  /// The radial separation is below `minDeltaRadius`.
  static constexpr GbtsCut MinDeltaRadius{"Doublet::MinDeltaRadius"};
  /// The pair's direction does not cross one of its strips.
  static constexpr GbtsCut StripCrossing{"Doublet::StripCrossing"};
  /// |cot(theta)| above `maxAbsTau`.
  static constexpr GbtsCut MaxAbsTau{"Doublet::MaxAbsTau"};
  /// Outside the inner node's cluster width tau window.
  static constexpr GbtsCut InnerTauWindow{"Doublet::InnerTauWindow"};
  /// Outside the outer node's cluster width tau window.
  static constexpr GbtsCut OuterTauWindow{"Doublet::OuterTauWindow"};
  /// z0 not in the outer node's z0 histogram.
  static constexpr GbtsCut Z0Histogram{"Doublet::Z0Histogram"};
  /// z0 outside the geometry's z0 window.
  static constexpr GbtsCut Z0Range{"Doublet::Z0Range"};
  /// z at `maxOuterRadius` outside the RoI.
  static constexpr GbtsCut ZAtOuterRadius{"Doublet::ZAtOuterRadius"};
  /// |dphi/dr|, about half the curvature, above the curvature cut.
  static constexpr GbtsCut Curvature{"Doublet::Curvature"};
  /// No incoming edge of the outer node matched in tau.
  static constexpr GbtsCut MatchBeforeCreate{"Doublet::MatchBeforeCreate"};
  /// The edge storage was full.
  static constexpr GbtsCut EdgeLimit{"Doublet::EdgeLimit"};
  /// The edge's level, the longest chain outwards, is below the level its bin
  /// needs.
  static constexpr GbtsCut ShortChain{"Doublet::ShortChain"};

  /// Every doublet cut.
  static constexpr std::array all = {
      IsolatedOuterNode, ShortChainOuterNode, MinDeltaRadius, StripCrossing,
      MaxAbsTau,         InnerTauWindow,      OuterTauWindow, Z0Histogram,
      Z0Range,           ZAtOuterRadius,      Curvature,      MatchBeforeCreate,
      EdgeLimit,         ShortChain};
};

/// Link cuts, applied by `GbtsGraphBuilder` to a new edge and an incoming
/// edge of its outer node.
struct GbtsCut::Triplet {
  /// |tau ratio| above the looser of the two layer pairs' tau ratio cuts.
  static constexpr GbtsCut TauRatio{"Triplet::TauRatio"};
  /// |dPhi| above `cutDPhiMax`.
  static constexpr GbtsCut DeltaPhi{"Triplet::DeltaPhi"};
  /// The difference in dphi/dr above `cutDCurvMax`.
  static constexpr GbtsCut DeltaCurvature{"Triplet::DeltaCurvature"};
  /// The tau ratio, dPhi and dCurvature, each divided by its cut, add up to
  /// more than `sumRatioCutMax`.
  static constexpr GbtsCut SumRatio{"Triplet::SumRatio"};
  /// The barrel triplet validation could not fit the three points.
  static constexpr GbtsCut ValidationDegenerate{
      "Triplet::ValidationDegenerate"};
  /// The barrel triplet validation found |d0| above `d0Max`.
  static constexpr GbtsCut ValidationD0{"Triplet::ValidationD0"};
  /// The barrel triplet validation found pT below its minimum.
  static constexpr GbtsCut ValidationPt{"Triplet::ValidationPt"};
  /// The barrel triplet validation found a high pT triplet with a loose tau
  /// ratio.
  static constexpr GbtsCut ValidationHighPtTauRatio{
      "Triplet::ValidationHighPtTauRatio"};

  /// Every triplet cut.
  static constexpr std::array all = {TauRatio,
                                     DeltaPhi,
                                     DeltaCurvature,
                                     SumRatio,
                                     ValidationDegenerate,
                                     ValidationD0,
                                     ValidationPt,
                                     ValidationHighPtTauRatio};
};

/// What ends a path: the tracking filter's cuts, applied while it is extended
/// by one edge, the cuts on the complete path, and the path search's own.
struct GbtsCut::Filter {
  /// The track turns 90 degrees or more away from the head edge, in the
  /// prediction or in the updated state.
  static constexpr GbtsCut TurnedPastHeadFrame{"Filter::TurnedPastHeadFrame"};
  /// chi2 in the transverse plane above `maxDChi2Transverse`.
  static constexpr GbtsCut Chi2Transverse{"Filter::Chi2Transverse"};
  /// chi2 along the layer above `maxDChi2Longitudinal`.
  static constexpr GbtsCut Chi2Longitudinal{"Filter::Chi2Longitudinal"};
  /// |q/pT| of the updated state above the filter's largest |q/pT|, from
  /// `minPt` and `minPtFraction`.
  static constexpr GbtsCut QOverPt{"Filter::QOverPt"};
  /// z0 of the updated state outside the geometry's z0 window.
  static constexpr GbtsCut Z0{"Filter::Z0"};
  /// |q/pT| of a complete chain times `postFitQOverPtFactor` above the
  /// filter's largest |q/pT|.
  static constexpr GbtsCut PostFitQOverPt{"Filter::PostFitQOverPt"};
  /// The path is complete below the `minSeedLevel` of its innermost connection,
  /// or no way on from the edge can reach the smallest `minSeedLevel` of the
  /// connections: the value is the edges it has or could have, the threshold
  /// the level needed.
  static constexpr GbtsCut ShortChain{"Filter::ShortChain"};
  /// Another path from the same head has a better score per space point: the
  /// value is the quality of the complete path, or the best one an incomplete
  /// path could still reach, the threshold that of the path preferred to it.
  /// Lower is better, as for a candidate's quality.
  static constexpr GbtsCut WorseScore{"Filter::WorseScore"};

  /// Every tracking filter cut.
  static constexpr std::array all = {
      TurnedPastHeadFrame, Chi2Transverse, Chi2Longitudinal, QOverPt, Z0,
      PostFitQOverPt,      ShortChain,     WorseScore};
};

/// What became of an edge as the head of a path, known by its name. Only the
/// outcomes listed here exist, so that a record cannot hold a misspelt one.
class GbtsHeadOutcome {
 public:
  /// Its best path is a seed candidate.
  static const GbtsHeadOutcome Candidate;
  /// It lies in a chain longer than `maxChainLength`.
  static const GbtsHeadOutcome ChainTooLong;
  /// The longest path from it is shorter than the smallest `minSeedLevel` of
  /// the connections, or it has no inner neighbour, so no path from it reaches
  /// three space points.
  static const GbtsHeadOutcome ChainTooShort;
  /// It is further than `maxHeadsPerChain` edges from the end of its chain the
  /// heads are counted from, so no path is searched from it. Counted from the
  /// root, its outer space point is an outer hit, see `Candidate::nOuterHits`.
  static const GbtsHeadOutcome BeyondMaxHeads;
  /// The tracking filter rejected the edge itself.
  static const GbtsHeadOutcome FilterRejected;
  /// No path from it was accepted: the tracking filter cut it short, it ended
  /// below the `minSeedLevel` of its innermost connection, or the post-fit
  /// curvature cut rejected it.
  static const GbtsHeadOutcome NoPathSurvived;

  /// Every path head outcome.
  static const std::array<GbtsHeadOutcome, 6> all;

  /// No outcome, with an empty name.
  constexpr GbtsHeadOutcome() = default;

  /// @return The name, e.g. "Candidate". It points at a string literal.
  constexpr std::string_view name() const { return m_name; }

  /// Outcomes are equal if their names are.
  friend constexpr bool operator==(const GbtsHeadOutcome&,
                                   const GbtsHeadOutcome&) = default;

 private:
  explicit constexpr GbtsHeadOutcome(std::string_view name) : m_name(name) {}

  std::string_view m_name;
};

inline constexpr GbtsHeadOutcome GbtsHeadOutcome::Candidate{"Candidate"};
inline constexpr GbtsHeadOutcome GbtsHeadOutcome::ChainTooLong{"ChainTooLong"};
inline constexpr GbtsHeadOutcome GbtsHeadOutcome::ChainTooShort{
    "ChainTooShort"};
inline constexpr GbtsHeadOutcome GbtsHeadOutcome::BeyondMaxHeads{
    "BeyondMaxHeads"};
inline constexpr GbtsHeadOutcome GbtsHeadOutcome::FilterRejected{
    "FilterRejected"};
inline constexpr GbtsHeadOutcome GbtsHeadOutcome::NoPathSurvived{
    "NoPathSurvived"};
inline constexpr std::array<GbtsHeadOutcome, 6> GbtsHeadOutcome::all = {
    Candidate,      ChainTooLong,   ChainTooShort,
    BeyondMaxHeads, FilterRejected, NoPathSurvived};

/// What became of a seed candidate, known by its name. Only the fates listed
/// here exist, so that a record cannot hold a misspelt one.
class GbtsCandidateFate {
 public:
  /// Output as a seed.
  static const GbtsCandidateFate Seed;
  /// Removed as a clone of a better candidate.
  static const GbtsCandidateFate Clone;

  /// Every candidate fate.
  static const std::array<GbtsCandidateFate, 2> all;

  /// No fate, with an empty name.
  constexpr GbtsCandidateFate() = default;

  /// @return The name, e.g. "Seed". It points at a string literal.
  constexpr std::string_view name() const { return m_name; }

  /// Fates are equal if their names are.
  friend constexpr bool operator==(const GbtsCandidateFate&,
                                   const GbtsCandidateFate&) = default;

 private:
  explicit constexpr GbtsCandidateFate(std::string_view name) : m_name(name) {}

  std::string_view m_name;
};

inline constexpr GbtsCandidateFate GbtsCandidateFate::Seed{"Seed"};
inline constexpr GbtsCandidateFate GbtsCandidateFate::Clone{"Clone"};
inline constexpr std::array<GbtsCandidateFate, 2> GbtsCandidateFate::all = {
    Seed, Clone};

/// Why a check rejected a candidate, filled in by the check for the caller
/// to record.
struct GbtsCutFailure {
  /// The cut it failed.
  GbtsCut cut;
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
/// The cut a doublet, triplet or path failed is a `GbtsCut`, e.g.
/// `GbtsCut::Doublet::Curvature`, whose kind also lists every cut in `all`.
/// What became of a head or a candidate is a `GbtsHeadOutcome` or a
/// `GbtsCandidateFate`, e.g. `GbtsHeadOutcome::Candidate`, which also list
/// every value in `all`.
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
    /// The cut it failed, one of `GbtsCut::Doublet`.
    GbtsCut cut;
    /// The value cut on, e.g. |dphi/dr| for the `Curvature` cut.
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
    /// The cut it failed, one of `GbtsCut::Triplet`.
    GbtsCut cut;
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
    /// What became of it.
    GbtsHeadOutcome outcome;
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
    /// The cut it failed, one of `GbtsCut::Filter`.
    GbtsCut cut;
    /// Edges on the path before the failed one.
    std::uint32_t pathLength{};
    /// The value cut on, see `GbtsCut::Filter`.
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
    /// What became of it.
    GbtsCandidateFate fate;
    /// Its space points, other than outer hits, that better candidates own.
    std::uint32_t nShared{};
    /// Its outer hits: space points at the outer end of a `BeyondMaxHeads`
    /// edge, which the seed from the inner hits of that edge's chain takes. The
    /// clone removal counts each twice, so that it is a clone when `nShared +
    /// 2 * nOuterHits` is more than `shareThreshold` of `spacePoints`.
    std::uint32_t nOuterHits{};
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
