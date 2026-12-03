// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include <array>
#include <string_view>

namespace Acts::Experimental {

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

}  // namespace Acts::Experimental
