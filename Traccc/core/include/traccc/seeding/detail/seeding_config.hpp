// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/definitions/common.hpp"
#include "traccc/definitions/primitives.hpp"
#include "traccc/definitions/qualifiers.hpp"

// System include(s).
#include <limits>
#include <numbers>

namespace traccc {

struct seedfinder_config {
  seedfinder_config() { setup(); }

  // limiting location of measurements
  float zMin = -2000.f * unit<float>::mm;
  float zMax = 2000.f * unit<float>::mm;
  float rMax = 200.f * unit<float>::mm;
  // WARNING: if rMin is smaller than impactMax, the bin size will be 2*pi,
  // which will make seeding very slow!
  float rMin = 33.f * unit<float>::mm;

  // Geometry Settings
  // Detector ROI
  // limiting location of collision region in z
  float collisionRegionMin = -250 * unit<float>::mm;
  float collisionRegionMax = +250 * unit<float>::mm;
  float phiMin = -std::numbers::pi_v<float>;
  float phiMax = std::numbers::pi_v<float>;

  // Seed Cuts
  // lower cutoff for seeds in MeV
  float minPt = 500.f * unit<float>::MeV;
  // cot of maximum theta angle
  // equivalent to 4 eta (pseudorapidity)
  float cotThetaMax = 27.2845f;
  // minimum distance in mm in r between two measurements within one seed
  float deltaRMin = 20 * unit<float>::mm;
  // maximum distance in mm in r between two measurements within one seed
  float deltaRMax = 80 * unit<float>::mm;

  // maximum distance in mm in z between measurements in one seed
  float deltaZMax = 450 * unit<float>::mm;
  // use the strip geometry of the spacepoints in the triplet finding: the
  // spacepoints are moved along their strips to the crossing of the triplet
  // direction, and triplets whose crossing falls outside a strip are
  // rejected
  bool useStripInfo = false;
  // tolerance of the strip crossing check, as a fraction of the strip half
  // length
  float toleranceParam = 1.1f;
  // reject strip doublets whose chord misses either strip pair, the doublet
  // level counterpart of useStripInfo
  bool doubletStripCalibrationCut = false;
  // tolerance of the doublet strip crossing check, as a fraction of the strip
  // half length
  float doubletStripCalibrationTolerance = 2.f;

  // minimum/maximum distance in mm in r between the middle and the bottom
  // spacepoint of a seed. Negative values fall back to deltaRMin/deltaRMax
  float deltaRMinBottomSP = -1.f;
  float deltaRMaxBottomSP = -1.f;
  // minimum/maximum distance in mm in r between the middle and the top
  // spacepoint of a seed. Negative values fall back to deltaRMin/deltaRMax
  float deltaRMinTopSP = -1.f;
  float deltaRMaxTopSP = -1.f;
  // radial range in mm in which spacepoints are considered as the middle
  // spacepoint of a seed
  float rMinMiddle = 0.f;
  float rMaxMiddle = std::numeric_limits<float>::infinity();
  // z range in mm in which spacepoints are considered as the middle
  // spacepoint of a seed
  float zMinMiddle = -std::numeric_limits<float>::infinity();
  float zMaxMiddle = std::numeric_limits<float>::infinity();
  // enable the cut on the compatibility between the interaction point and
  // the doublet, based on the minimum helix radius
  bool interactionPointCut = true;
  // enable the cut on the azimuthal separation of the two spacepoints of a
  // doublet, based on the maximum separation that a track with an impact
  // parameter up to doubletDPhiD0Max can produce
  bool doubletDPhiCut = false;
  // impact parameter in mm used in the azimuthal separation cut. Negative
  // values fall back to impactMax
  float doubletDPhiD0Max = -1.f;
  // constant term of the azimuthal separation bound
  float doubletDPhiConst = 0.015f;
  // radial slope of the azimuthal separation bound in 1/mm
  float doubletDPhiSlope = 2.0e-4f / unit<float>::mm;
  // upper limit of the impact parameter term of the azimuthal separation
  // bound
  float doubletDPhiCap = 10.f;
  // maximum difference of the cot(theta) of the two doublets of a triplet
  float cotThetaDiffMax = std::numeric_limits<float>::infinity();

  // FIXME: this is not used yet
  //        float upperPtResolutionPerSeed = 20* Acts::GeV;

  // the delta for inverse helix radius up to which compared seeds
  // are considered to have a compatible radius. delta of inverse radius
  // leads to this value being the cutoff. unit is 1/mm. default value
  // of 0.00003 leads to all helices with radius>33m to be considered
  // compatible

  // impact parameter in mm
  float impactMax = 10.f * unit<float>::mm;
  // how many sigmas of scattering angle should be considered?
  float sigmaScattering = 3.0f;
  // Upper pt limit for scattering calculation
  float maxPtScattering = 10.f * unit<float>::GeV;

  // for how many seeds can one SpacePoint be the middle SpacePoint?
  unsigned int maxSeedsPerSpM = 5;

  float bFieldInZ = 1.99724f * unit<float>::T;
  // location of beam in x,y plane.
  // used as offset for Space Points
  vector2 beamPos{-.0f * unit<float>::mm, -.0f * unit<float>::mm};

  // average radiation lengths of material on the length of a seed. used for
  // scattering.
  // default is 5%
  // TODO: necessary to make amount of material dependent on detector region?
  float radLengthPerSeed = 0.05f;
  // alignment uncertainties, used for uncertainties in the
  // non-measurement-plane of the modules
  // which otherwise would be 0
  // will be added to spacepoint measurement uncertainties (and therefore also
  // multiplied by sigmaError)
  // FIXME: call align1 and align2
  float zAlign = 0 * unit<float>::mm;
  float rAlign = 0 * unit<float>::mm;
  // used for measurement (+alignment) uncertainties.
  // find seeds within 5sigma error ellipse
  float sigmaError = 5;

  // derived values, set on Seedfinder construction
  float highland = 0;
  float maxScatteringAngle2 = 0;
  float pTPerHelixRadius = 0;
  float minHelixDiameter2 = 0;
  float minHelixRadius = 0;
  float pT2perRadius = 0;

  // Multiplicator for the number of phi-bins. The minimum number of phi-bins
  // depends on min_pt, magnetic field: 2*pi/(minPT particle
  // phi-deflection). phiBinDeflectionCoverage is a multiplier for this
  // number. If numPhiNeighbors (in the configuration of the BinFinders) is
  // configured to return 1 neighbor on either side of the current phi-bin
  // (and you want to cover the full phi-range of minPT), leave this at 1.
  int phiBinDeflectionCoverage = 1;

  std::array<unsigned int, 2> neighbor_scope{1, 1};

  // Replace the negative fallback values of the doublet radial windows and
  // of the azimuthal separation cut by the values they fall back to. The
  // device triplet seeding does this once, so that its kernels can read the
  // configuration directly.
  void resolve_fallbacks() {
    if (deltaRMinBottomSP < 0.f) {
      deltaRMinBottomSP = deltaRMin;
    }
    if (deltaRMaxBottomSP < 0.f) {
      deltaRMaxBottomSP = deltaRMax;
    }
    if (deltaRMinTopSP < 0.f) {
      deltaRMinTopSP = deltaRMin;
    }
    if (deltaRMaxTopSP < 0.f) {
      deltaRMaxTopSP = deltaRMax;
    }
    if (doubletDPhiD0Max < 0.f) {
      doubletDPhiD0Max = impactMax;
    }
  }

  TRACCC_HOST_DEVICE
  std::size_t get_num_rbins() const {
    return static_cast<std::size_t>(rMax + vector::norm(beamPos));
  }

  TRACCC_HOST_DEVICE
  unsigned int get_max_neighbor_bins() const {
    unsigned int t = neighbor_scope[0] + neighbor_scope[1] + 1;
    return t * t;
  }

  // Configure unset parameters
  TRACCC_HOST_DEVICE
  void setup() {
    highland = 13.6f * traccc::unit<float>::MeV * std::sqrt(radLengthPerSeed) *
               (1.f + 0.038f * std::log(radLengthPerSeed));

    float maxScatteringAngle = highland / minPt;
    maxScatteringAngle2 = maxScatteringAngle * maxScatteringAngle;

    pTPerHelixRadius = bFieldInZ;
    minHelixDiameter2 = std::pow(minPt * 2.f / pTPerHelixRadius, 2.f);
    minHelixRadius = std::sqrt(minHelixDiameter2) / 2.f;

    // @TODO: This is definitely a bug because highland / pTPerHelixRadius
    // is in length unit
    pT2perRadius = std::pow(highland / pTPerHelixRadius, 2.f);
  }
};

// spacepoint grid configuration
struct spacepoint_grid_config {
  spacepoint_grid_config() = delete;
  spacepoint_grid_config(const seedfinder_config& finder_config)
      : bFieldInZ(finder_config.bFieldInZ),
        minPt(finder_config.minPt),
        rMax(finder_config.rMax),
        zMax(finder_config.zMax),
        zMin(finder_config.zMin),
        deltaRMax(finder_config.deltaRMax),
        cotThetaMax(finder_config.cotThetaMax),
        impactMax(finder_config.impactMax),
        phiMin(finder_config.phiMin),
        phiMax(finder_config.phiMax),
        phiBinDeflectionCoverage(finder_config.phiBinDeflectionCoverage) {}

  // magnetic field in kTesla
  float bFieldInZ;
  // minimum pT to be found by seedfinder in MeV
  float minPt;
  // maximum extension of sensitive detector layer relevant for seeding as
  // distance from x=y=0 (i.e. in r) in mm
  float rMax;
  // maximum extension of sensitive detector layer relevant for seeding in
  // positive direction in z in mm
  float zMax;
  // maximum extension of sensitive detector layer relevant for seeding in
  // negative direction in z in mm
  float zMin;
  // maximum distance in r from middle space point to bottom or top spacepoint
  // in mm
  float deltaRMax;
  // maximum forward direction expressed as cot(theta)
  float cotThetaMax;
  // impact parameter in mm
  float impactMax;
  // minimum phi value for phiAxis construction
  float phiMin = -std::numbers::pi_v<float>;
  // maximum phi value for phiAxis construction
  float phiMax = std::numbers::pi_v<float>;
  // Multiplicator for the number of phi-bins. The minimum number of phi-bins
  // depends on min_pt, magnetic field: 2*pi/(minPT particle
  // phi-deflection). phiBinDeflectionCoverage is a multiplier for this
  // number. If numPhiNeighbors (in the configuration of the BinFinders) is
  // configured to return 1 neighbor on either side of the current phi-bin
  // (and you want to cover the full phi-range of minPT), leave this at 1.
  int phiBinDeflectionCoverage = 1;
};

/// Seed confirmation settings for a z region of the middle spacepoint
struct seed_confirmation_range {
  // z range of the middle spacepoint the settings apply to
  float zMinSeedConf = -std::numeric_limits<float>::infinity();
  float zMaxSeedConf = std::numeric_limits<float>::infinity();
  // bottom spacepoints below this radius need nTopForSmallR compatible top
  // spacepoints, above it nTopForLargeR
  float rMaxSeedConf = std::numeric_limits<float>::infinity();
  unsigned int nTopForLargeR = 0;
  unsigned int nTopForSmallR = 0;
  // seeds with a bottom spacepoint below this radius or a z origin beyond
  // seedConfMaxZOrigin need a compatible top spacepoint if their impact
  // parameter is above minImpactSeedConf
  float seedConfMinBottomRadius = 60.f * unit<float>::mm;
  float seedConfMaxZOrigin = 150.f * unit<float>::mm;
  float minImpactSeedConf = 1.f * unit<float>::mm;
};

struct seedfilter_config {
  // the allowed delta between two inverted seed radii for them to be
  // considered compatible.
  float deltaInvHelixDiameter = 0.00003f / unit<float>::mm;
  // the impact parameters (d0) is multiplied by this factor and subtracted
  // from weight
  float impactWeightFactor = 1.f;
  // seed weight increased by this value if a compatible seed has been found.
  float compatSeedWeight = 200.f;
  // minimum distance between compatible seeds to be considered for weight
  // boost
  float deltaRMin = 5.f * unit<float>::mm;
  // how often do you want to increase the weight of a seed for finding a
  // compatible seed?
  std::size_t compatSeedLimit = 2;

  // seed weight increase
  float good_spB_min_radius = 150.f * unit<float>::mm;
  float good_spB_weight_increase = 400.f;
  float good_spT_max_radius = 150.f * unit<float>::mm;
  float good_spT_weight_increase = 200.f;

  // bottom sp cut
  float good_spB_min_weight = 380.f;

  // seed cut
  float seed_min_weight = 200.f;
  float spB_min_radius = 43.f * unit<float>::mm;

  // Apply the seed weights and cuts above (good_spB_*, good_spT_*,
  // seed_min_weight, spB_min_radius). They are not part of the Acts seed
  // filter and are switched off for parity with it.
  bool useTracccSeedCuts = true;

  // the longitudinal impact parameter (z0) is multiplied by this factor and
  // subtracted from weight (only with seed confirmation)
  float zOriginWeightFactor = 1.f;
  // increment of the seed weight if the number of compatible seeds is larger
  // than numSeedIncrement
  float seedWeightIncrement = 0.f;
  float numSeedIncrement = std::numeric_limits<float>::infinity();
  // weight factor for the |delta eta| penalty between the seed direction and
  // the direction from the beam spot to the point of closest approach, applied
  // to seeds with an impact parameter above absDeltaEtaMinImpact
  float absDeltaEtaWeightFactor = 0.f;
  float absDeltaEtaMinImpact = 2.f * unit<float>::mm;
  // use the distance in r between top and middle spacepoint instead of the
  // top radius to search for compatible seeds
  bool useDeltaRinsteadOfTopRadius = false;

  // Seed confirmation: seeds with at least one compatible top spacepoint are
  // quality seeds, only quality seeds are kept per middle spacepoint if any
  // exist, and a seed is dropped when all three of its spacepoints belong to
  // seeds of a higher weight
  bool seedConfirmation = false;
  seed_confirmation_range centralSeedConfirmationRange;
  seed_confirmation_range forwardSeedConfirmationRange;
  // maximum number of non-quality and quality seed candidates kept per middle
  // spacepoint with seed confirmation
  unsigned int maxSeedsPerSpMConf = 5;
  unsigned int maxQualitySeedsPerSpMConf = 5;

  // Seed suppression: drop a seed when all three of its spacepoints belong to
  // seeds of a higher weight. Always done with seed confirmation.
  bool seedSuppression = false;
  // a seed is only dropped if the weights of these seeds are higher by more
  // than this margin
  float seedSuppressionWeightMargin = 0.f;

  // Number of triplets the seed selection keeps per middle spacepoint
  TRACCC_HOST_DEVICE
  unsigned int seed_candidates_per_spM(unsigned int maxSeedsPerSpM) const {
    return seedConfirmation ? (maxSeedsPerSpMConf + maxQualitySeedsPerSpMConf)
                            : maxSeedsPerSpM;
  }
};

}  // namespace traccc
