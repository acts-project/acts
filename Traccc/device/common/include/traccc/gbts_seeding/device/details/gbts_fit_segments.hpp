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
#include "traccc/definitions/math.hpp"
#include "traccc/definitions/qualifiers.hpp"
#include "traccc/gbts_seeding/gbts_seeding_config.hpp"
#include "traccc/gbts_seeding/gbts_types.hpp"

namespace traccc::device::details {

// State of the tracking filter at the current node of a path, as the state of
// the CPU Acts::Experimental::SpacePointKalmanFilter. Transverse: a circle in a
// frame with its x axis along the path's head edge, fitting the offset across
// that edge (edgeFrameY), the sine of the direction against it and q/pT.
// Longitudinal: z linear in the transverse arc length, fitting z and
// cot(theta).
struct edgeState {
  // Start at the outer node of the head edge.
  // @param inner Inner node of the head edge, (x, y, z, w)
  // @param outer Outer node of the head edge, (x, y, z, w)
  TRACCC_HOST_DEVICE inline void initialize(
      const traccc::float4& inner, const traccc::float4& outer,
      const gbts_fit_segments_params& params) {
    score = 0.f;

    // edgeFrameX points along the edge, inwards
    const float dx = inner.x - outer.x;
    const float dy = inner.y - outer.y;
    const float edgeLength = math::sqrt(dx * dx + dy * dy);
    cosAngle = dx / edgeLength;
    sinAngle = dy / edgeLength;

    const float innerRadius = math::sqrt(inner.x * inner.x + inner.y * inner.y);
    radius = math::sqrt(outer.x * outer.x + outer.y * outer.y);
    edgeFrameX = outer.x * cosAngle + outer.y * sinAngle;
    transverse[0] = -outer.x * sinAngle + outer.y * cosAngle;
    transverse[1] = 0.f;
    transverse[2] = 0.f;

    // cot(theta) over the chord of the edge, positive outwards
    longitudinal[0] = outer.z;
    longitudinal[1] =
        (inner.z - outer.z) / (innerRadius < radius ? -edgeLength : edgeLength);

    const float (&varT)[3] = params.initial_variance_transverse;
    const float (&varL)[2] = params.initial_variance_longitudinal;
    transverseCov[0] = varT[0];
    transverseCov[1] = 0.f;
    transverseCov[2] = 0.f;
    transverseCov[3] = varT[1];
    transverseCov[4] = 0.f;
    transverseCov[5] = varT[2];
    longitudinalCov[0] = varL[0];
    longitudinalCov[1] = 0.f;
    longitudinalCov[2] = varL[1];
  }

  // Score of the path so far
  float score;
  // (edgeFrameY, sin(phi) against the head edge, q/pT)
  float transverse[3];
  // (z, cot(theta))
  float longitudinal[2];
  // Covariance of `transverse`, upper triangle by rows: 00, 01, 02, 11, 12, 22
  float transverseCov[6];
  // Covariance of `longitudinal`, upper triangle by rows: 00, 01, 11
  float longitudinalCov[3];
  // Position of the state along the head edge
  float edgeFrameX;
  // Radius of the state
  float radius;
  // Cosine and sine of the direction of the head edge in x-y
  float cosAngle;
  float sinAngle;
};

// Highland angle squared times p^2 for radiation lengths crossed, path length
// included; no material does not scatter.
TRACCC_HOST_DEVICE inline float gbts_scattering_times_p2(const float radLen) {
  if (radLen <= 0.f) {
    return 0.f;
  }
  const float highland =
      0.0136f * unit<float>::GeV * (1.f + 0.038f * math::log(radLen));
  return highland * highland * radLen;
}

// Step the state to the inner node of an edge and update it with that node,
// as Acts::Experimental::GbtsTrackingFilter::update.
// @param state State at the outer node of the edge, updated in place only on
//        success
// @param inner Inner node of the edge, (x, y, z, w); w < 0 for an endcap node
// @param outer Outer node of the edge, (x, y, z, w)
// @param link Bin link of the edge, with its field and material
// @return False if the node is rejected
TRACCC_HOST_DEVICE inline bool gbts_kalman_update(
    edgeState& state, const traccc::float4& inner, const traccc::float4& outer,
    const gbts_bin_link& link, const gbts_fit_segments_params& params,
    const float min_z0, const float max_z0) {
  const float maxQOverPt = params.max_q_over_pt;

  // Highland scattering widens the direction in both planes
  const float cotTheta2 = state.longitudinal[1] * state.longitudinal[1];
  const float invSin2Theta = 1.f + cotTheta2;
  // while var(q/pT) > maxQOverPt^2, scatter like the softest track kept
  float invPt = math::fabs(state.transverse[2]);
  if (state.transverseCov[5] > maxQOverPt * maxQOverPt) {
    invPt = math::max(invPt, maxQOverPt);
  }
  const float scatteringVar =
      gbts_scattering_times_p2(link.rad_len) * invPt * invPt;
  const float sinPhiStart = state.transverse[1];
  const float cosPhiStart2 = 1.f - sinPhiStart * sinPhiStart;
  // var(sin(phi)) += cos^2(phi) var(phi),
  // var(cot(theta)) += var(phi) / sin^2(theta)
  float transverseCov[6];
  for (unsigned int i = 0u; i < 6u; ++i) {
    transverseCov[i] = state.transverseCov[i];
  }
  transverseCov[3] += scatteringVar * cosPhiStart2;
  const float varCotTheta =
      state.longitudinalCov[2] + scatteringVar * invSin2Theta;

  const float radius = math::sqrt(inner.x * inner.x + inner.y * inner.y);
  const float edgeFrameX = inner.x * state.cosAngle + inner.y * state.sinAngle;
  const float measuredY = -inner.x * state.sinAngle + inner.y * state.cosAngle;
  const float measuredZ = inner.z;
  const float edgeFrameStep = edgeFrameX - state.edgeFrameX;

  // bending field of the edge's bin link, Bz - cot(theta) * Br
  const float stepField =
      link.magnetic_field[0] - state.longitudinal[1] * link.magnetic_field[1];
  // k = q/pT * B
  const float stepCurvature = state.transverse[2] * stepField;

  // sin(phi1) = sin(phi0) + q/pT * B * dx'; a track turning past 90 degrees to
  // the head edge is rejected
  const float dSinPhidQOverPt = stepField * edgeFrameStep;
  const float sinPhiEnd = sinPhiStart + state.transverse[2] * dSinPhidQOverPt;
  if (!(math::fabs(sinPhiEnd) < 1.f)) {
    return false;
  }
  const float cosPhiStart = math::sqrt(cosPhiStart2);
  const float cosPhiEnd = math::sqrt(1.f - sinPhiEnd * sinPhiEnd);
  // edgeFrameY moves along the mean direction, also for a straight line
  const float tanMeanPhi =
      (sinPhiStart + sinPhiEnd) / (cosPhiStart + cosPhiEnd);
  // (y' + dx' * tan(phi_mean), sin(phi1), q/pT)
  const float predictedTransverse[3] = {
      state.transverse[0] + edgeFrameStep * tanMeanPhi, sinPhiEnd,
      state.transverse[2]};
  // Jacobian of the step: the elements that are neither 0 nor 1
  const float halfStepSec2 =
      0.5f * edgeFrameStep * (1.f + tanMeanPhi * tanMeanPhi);
  const float dYdSinPhi = halfStepSec2 * (1.f / cosPhiStart + 1.f / cosPhiEnd);
  const float dYdQOverPt = halfStepSec2 * dSinPhidQOverPt / cosPhiEnd;
  // J C J^T: C J^T first, then J (C J^T)
  const float cjt00 = transverseCov[0] + dYdSinPhi * transverseCov[1] +
                      dYdQOverPt * transverseCov[2];
  const float cjt10 = transverseCov[1] + dYdSinPhi * transverseCov[3] +
                      dYdQOverPt * transverseCov[4];
  const float cjt20 = transverseCov[2] + dYdSinPhi * transverseCov[4] +
                      dYdQOverPt * transverseCov[5];
  const float cjt11 = transverseCov[3] + dSinPhidQOverPt * transverseCov[4];
  const float cjt21 = transverseCov[4] + dSinPhidQOverPt * transverseCov[5];
  const float predictedTransverseCov[6] = {
      cjt00 + dYdSinPhi * cjt10 + dYdQOverPt * cjt20,
      cjt10 + dSinPhidQOverPt * cjt20,
      cjt20,
      cjt11 + dSinPhidQOverPt * cjt21,
      cjt21,
      transverseCov[5]};

  // z follows the transverse arc, 2 asin(chord k / 2) / k to second order,
  // signed with the step in r
  const float chordX = inner.x - outer.x;
  const float chordY = inner.y - outer.y;
  const float chord = math::sqrt(chordX * chordX + chordY * chordY);
  const float arc = chord * (1.f + chord * chord * stepCurvature *
                                       stepCurvature * (1.f / 24.f));
  const float arcStep = radius < state.radius ? -arc : arc;

  // (z + cot(theta) * s, cot(theta))
  const float predictedLongitudinal[2] = {
      state.longitudinal[0] + state.longitudinal[1] * arcStep,
      state.longitudinal[1]};
  const float predictedLongitudinalCov[3] = {
      state.longitudinalCov[0] + 2.f * state.longitudinalCov[1] * arcStep +
          arcStep * arcStep * varCotTheta,
      state.longitudinalCov[1] + arcStep * varCotTheta, varCotTheta};

  const float residualY = measuredY - predictedTransverse[0];
  const float residualZ = measuredZ - predictedLongitudinal[0];

  // measurement errors in y (edgeFrameY) and along the layer, sigmaZ (z in the
  // barrel, r in an endcap)
  const float sigmaY = params.sigma_transverse;
  const float sigmaZ = params.sigma_longitudinal;

  // variance of the measured z as scaledVarZ / rCosPsi2, so that the update
  // needs one division and stays finite at cos(psi) = 0
  float rCosPsi2 = 1.f;
  float scaledVarZ = sigmaZ * sigmaZ;
  if (inner.w < 0.f) {
    // an endcap node measures r, which turns into z with
    // dz/dr = cot(theta) / cos(psi), psi between the track and the radius
    const float directionX =
        cosPhiEnd * state.cosAngle - sinPhiEnd * state.sinAngle;
    const float directionY =
        cosPhiEnd * state.sinAngle + sinPhiEnd * state.cosAngle;
    const float rCosPsi = inner.x * directionX + inner.y * directionY;
    // sigmaZ * cot(theta) * r
    const float sigmaZTimesRCosPsi = sigmaZ * state.longitudinal[1] * radius;
    rCosPsi2 = rCosPsi * rCosPsi;
    scaledVarZ = sigmaZTimesRCosPsi * sigmaZTimesRCosPsi;
  }

  const float varY = sigmaY * sigmaY;
  const float invResidualVarY = 1.f / (predictedTransverseCov[0] + varY);
  const float invResidualVarZScaled =
      1.f / (rCosPsi2 * predictedLongitudinalCov[0] + scaledVarZ);
  const float invResidualVarZ = rCosPsi2 * invResidualVarZScaled;

  const float chi2Y = residualY * residualY * invResidualVarY;
  const float chi2Z = residualZ * residualZ * invResidualVarZ;
  if (!(chi2Y <= params.max_dchi2_transverse &&
        chi2Z <= params.max_dchi2_longitudinal)) {
    return false;
  }

  const float gainY[3] = {invResidualVarY * predictedTransverseCov[0],
                          invResidualVarY * predictedTransverseCov[1],
                          invResidualVarY * predictedTransverseCov[2]};
  const float gainZ[2] = {invResidualVarZ * predictedLongitudinalCov[0],
                          invResidualVarZ * predictedLongitudinalCov[1]};

  float updatedTransverse[3];
  for (unsigned int i = 0u; i < 3u; ++i) {
    updatedTransverse[i] = predictedTransverse[i] + gainY[i] * residualY;
  }
  // |sin(phi)| >= 1 or |q/pT| > maxQOverPt
  if (math::fabs(updatedTransverse[1]) >= 1.f ||
      math::fabs(updatedTransverse[2]) > maxQOverPt) {
    return false;
  }
  float updatedLongitudinal[2];
  for (unsigned int i = 0u; i < 2u; ++i) {
    updatedLongitudinal[i] = predictedLongitudinal[i] + gainZ[i] * residualZ;
  }

  // z - r * cot(theta)
  const float z0 = updatedLongitudinal[0] - radius * updatedLongitudinal[1];
  if (z0 < min_z0 || z0 > max_z0) {
    return false;
  }

  state.score += params.add_hit - chi2Y * params.weight_transverse -
                 chi2Z * params.weight_longitudinal;
  for (unsigned int i = 0u; i < 3u; ++i) {
    state.transverse[i] = updatedTransverse[i];
  }
  for (unsigned int i = 0u; i < 2u; ++i) {
    state.longitudinal[i] = updatedLongitudinal[i];
  }

  // C - K C for the measured first element; the measured row is scaled by
  // R / (C00 + R) instead of subtracted, which keeps its precision in float
  const float keepY = varY * invResidualVarY;
  state.transverseCov[0] = predictedTransverseCov[0] * keepY;
  state.transverseCov[1] = predictedTransverseCov[1] * keepY;
  state.transverseCov[2] = predictedTransverseCov[2] * keepY;
  state.transverseCov[3] =
      predictedTransverseCov[3] - gainY[1] * predictedTransverseCov[1];
  state.transverseCov[4] =
      predictedTransverseCov[4] - gainY[1] * predictedTransverseCov[2];
  state.transverseCov[5] =
      predictedTransverseCov[5] - gainY[2] * predictedTransverseCov[2];
  const float keepZ = scaledVarZ * invResidualVarZScaled;
  state.longitudinalCov[0] = predictedLongitudinalCov[0] * keepZ;
  state.longitudinalCov[1] = predictedLongitudinalCov[1] * keepZ;
  state.longitudinalCov[2] =
      predictedLongitudinalCov[2] - gainZ[1] * predictedLongitudinalCov[1];
  state.edgeFrameX = edgeFrameX;
  state.radius = radius;
  return true;
}

}  // namespace traccc::device::details
