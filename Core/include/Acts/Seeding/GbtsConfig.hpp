// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Units.hpp"
#include "Acts/Seeding/GbtsTauLookupTable.hpp"

#include <array>
#include <cstdint>
#include <limits>
#include <optional>

namespace Acts::Experimental {

/// Cuts on the width of the pixel clusters. They need the cluster width and the
/// local position of the space points and the module length of the pixel barrel
/// layers.
struct GbtsClusterWidthConfig {
  /// Whether to cut at all: drop wide endcap clusters and narrow the
  /// |cot(theta)| range of barrel clusters.
  bool enabled = false;

  /// Accepted |cot(theta)| range per cluster width bin.
  GbtsTauLookupTable tauLookupTable;

  /// Cluster width covered by one bin of the tau lookup table.
  float tauLutBinWidth = 0.05f * UnitConstants::mm;

  /// Maximum width of a pixel endcap cluster.
  float maxEndcapClusterWidth = 0.35f * UnitConstants::mm;

  /// Distance along eta to the module edge, see
  /// `GbtsLayerDescription::moduleHalfLengthEta`, below which a cluster may be
  /// shortened, which switches to the near-edge bounds of the tau lookup table.
  float moduleEdgeTolerance = 0.3f * UnitConstants::mm;
};

/// Cuts and options of the GBTS doublet graph.
struct GbtsGraphConfig {
  /// Match seeds before creating them.
  bool matchBeforeCreate = false;

  /// Optional validation for barrel triplets.
  bool validateTriplets = true;

  /// Tau ratio scale of the `validateTriplets` high-pT check. The linking cut
  /// comes from the bin pairs, see `GbtsBinConnection`; change this one with
  /// `GbtsAdaptiveTauRatioCuts::tauRatioCut`.
  float tripletTauRatioCut = 0.007f;

  /// Tau ratio precut threshold.
  float tauRatioPrecut = 0.009f;

  /// Fraction of `GraphBasedTrackSeeder::Config::minPt` a triplet may fall to,
  /// allowing for three-point pT resolution.
  float tripletPtFraction = 0.8f;

  // Graph-building options

  /// Apply RZ cuts on doublets.
  bool doubletFilterRZ = true;

  /// Maximum number of GBTS edges/doublets per space point, on average over the
  /// event. Beyond it no more edges are made, which costs the innermost ones.
  float maxEdgesPerSP = 30.0f;

  /// Minimum delta radius between layers.
  float minDeltaRadius = 2.0f * UnitConstants::mm;

  /// Largest |cot(theta)| accepted for a doublet. The default corresponds to
  /// |eta| of about 4.3, beyond the acceptance of any current tracker.
  float maxAbsTau = 36.0f;

  /// Maximum |d0| of the circle through a pixel barrel triplet, with
  /// `validateTriplets`. Usually not what limits d0, see `maxDeltaPhi`.
  float d0Max = 3.0f * UnitConstants::mm;

  /// Maximum difference in azimuth between the directions of the two edges of a
  /// link. It also limits the d0 of a triplet, to about
  /// `maxDeltaPhi / (1 / r1 - 1 / r3)` with the radii of its inner and outer
  /// space point. It does not scale with `minPt` or the field.
  float maxDeltaPhi = 0.012f;

  /// Maximum difference in curvature, 1 / R, between candidate edge
  /// connections. With the defaults `maxDeltaPhi` is tighter for a middle space
  /// point beyond a radius of 12 mm, so this matters only as the scale of the
  /// curvature term of `sumRatioCutMax`.
  float maxDeltaCurvature = 2e-3f / UnitConstants::mm;

  /// Reject a candidate edge connection whose tau ratio, phi and curvature
  /// differences, each divided by its own cut, add up to more than this: a pair
  /// that is marginal in all three at once. Between 1 (only one difference can
  /// use its full cut) and 3 (no effect beyond the individual cuts), no such
  /// cut without a value.
  std::optional<float> sumRatioCutMax;

  /// pT at which the curvature cuts and phi window slopes below were tuned.
  /// They scale with the curvature of the softest track,
  /// `tuningPt / minPt * |B| / tuningField`, except without a field, which
  /// leaves no pT to cut on: they are then as wide as at `tuningField`.
  float tuningPt = 0.9f * UnitConstants::GeV;

  /// Field at which they were tuned.
  float tuningField = 2.0f * UnitConstants::T;

  /// Maximum |curvature|, 1 / R, above `curvatureSplitAbsTau`, before that
  /// scaling.
  float maxCurvatureHighEta = 9.5e-4f / UnitConstants::mm;

  /// Maximum |curvature|, 1 / R, below `curvatureSplitAbsTau`, before that
  /// scaling.
  float maxCurvatureLowEta = 7.5e-4f / UnitConstants::mm;

  /// |cot(theta)| separating the two curvature cuts, corresponding to |eta|
  /// of about 2.1.
  float curvatureSplitAbsTau = 4.0f;

  /// Radial separation splitting the two phi-window slopes below.
  float phiWindowSplitDeltaRadius = 60.0f * UnitConstants::mm;

  /// Phi window below `phiWindowSplitDeltaRadius`, as an offset plus a slope
  /// times the radial separation.
  float phiWindowNearOffset = 0.002f;

  /// Slope of the near phi window per unit radial separation, before that
  /// scaling.
  float phiWindowNearSlope = 4.33e-4f / UnitConstants::mm;

  /// Phi window above `phiWindowSplitDeltaRadius`, in the same form.
  float phiWindowFarOffset = 0.015f;

  /// Slope of the far phi window per unit radial separation, before that
  /// scaling.
  float phiWindowFarSlope = 2.2e-4f / UnitConstants::mm;

  /// Incoming edge count below which a node is accepted without a tau match.
  std::uint32_t matchBeforeCreateMaxEdges = 2;

  /// Highest pixel barrel layer, counted inside out, whose nodes are cut
  /// against the z0 histogram of their outer neighbourhood and whose isolated
  /// nodes are skipped. A negative value disables the cut.
  std::int32_t z0HistogramMaxBarrelOrder = 0;

  /// Highest pixel barrel layer, counted inside out, to which
  /// `matchBeforeCreate` applies when it is enabled. A negative value
  /// disables it.
  std::int32_t matchBeforeCreateMaxBarrelOrder = 1;

  /// Half-width of the z0 window against which a node is matched in the
  /// histogram.
  float z0Resolution = 2.5f * UnitConstants::mm;

  /// Resolve a doublet's strip endpoints against its own direction before
  /// cutting on them. Nothing is written back; the correction belongs to the
  /// pair.
  bool calibrateStrips = true;

  /// How far along a strip a crossing may land and still be recovered, as a
  /// multiple of the strip half-length, so 1 is the strip itself. This is the
  /// same quantity as `TripletSeedFinder::Config::toleranceParam`.
  float maxStripLengthFraction = 1.1f;
};

/// Cuts and options of the tracking filter, which follows the chains of the
/// graph.
struct GbtsFilterConfig {
  /// Measurement uncertainty of a pixel node in edgeFrameY.
  float sigmaTransverse = 0.08 * UnitConstants::mm;
  /// Measurement uncertainty of a pixel node in z (barrel) or r (endcap).
  float sigmaLongitudinal = 0.25 * UnitConstants::mm;

  /// Across the strips; along them it follows from the node's strip.
  float sigmaTransverseStrip = 0.03 * UnitConstants::mm;

  /// Weight of the edgeFrameY chi2 in the score.
  float weightTransverse = 0.5;
  /// Weight of the z chi2 in the score.
  float weightLongitudinal = 0.5;

  /// Maximum delta chi2 in edgeFrameY.
  float maxDChi2Transverse = 5.0;
  /// Maximum delta chi2 in z.
  float maxDChi2Longitudinal = 6.0;

  /// Score a hit adds to a path before its weighted chi2 is subtracted.
  float hitScore = 14.0;

  /// Softest track kept, as a fraction of
  /// `GraphBasedTrackSeeder::Config::minPt`.
  float minPtFraction = 0.5f;
  /// Initial variance of (y' (edgeFrameY), sin(phi), q/pT):
  /// - y' (edgeFrameY): 0.25 mm^2
  /// - sin(phi): 0.001
  /// - q/pT: 55.6 (e/GeV)^2
  std::array<float, 3> initialVarianceTransverse = {0.25f, 0.001f, 55.6f};
  /// Initial variance of (z, cot(theta)):
  /// - z: 1.5 mm^2
  /// - cot(theta): 0.001
  std::array<float, 2> initialVarianceLongitudinal = {1.5f, 0.001f};
};

/// Cuts and options of the seed extraction from the graph.
struct GbtsExtractionConfig {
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

  /// A candidate that lost more than this fraction of its own space points to
  /// better ones is a clone; the default drops it from half of them on.
  float hitShareThreshold = 0.49;

  /// Tighter |q/pT| cut on the fitted chain: the fitted |q/pT| times this may
  /// not exceed the filter's largest |q/pT|. Values up to 1 do nothing.
  float postFitQOverPtFactor = 0.0f;
};

}  // namespace Acts::Experimental
