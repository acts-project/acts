// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Seeding/GbtsTrackingFilter.hpp"

#include "Acts/Seeding/GbtsGeometry.hpp"
#include "Acts/Seeding/detail/GbtsProfiler.hpp"
#include "Acts/Utilities/MathHelpers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <utility>

namespace {

/// Highland angle squared times p^2 for radiation lengths crossed, path length
/// included; no material does not scatter
float scatteringTimesP2(const float radLen) {
  if (radLen <= 0) {
    return 0.f;
  }
  const float highland =
      0.0136f * Acts::UnitConstants::GeV * (1 + 0.038f * std::log(radLen));
  return highland * highland * radLen;
}

/// Jacobian of a circle step in (edgeFrameY, sin(phi), q/pT), end by start:
/// the elements that are neither 0 nor 1. Y in the names is edgeFrameY.
struct CircleJacobian {
  float dYdSinPhi{};
  float dYdQOverPt{};
  float dSinPhidQOverPt{};
};

/// J C J^T, covariances as upper triangles by rows: 00, 01, 02, 11, 12, 22.
inline std::array<float, 6> transportCovariance(const std::array<float, 6>& cov,
                                                const CircleJacobian& jac) {
  // C J^T first, then J (C J^T)
  const float cjt00 = cov[0] + jac.dYdSinPhi * cov[1] + jac.dYdQOverPt * cov[2];
  const float cjt10 = cov[1] + jac.dYdSinPhi * cov[3] + jac.dYdQOverPt * cov[4];
  const float cjt20 = cov[2] + jac.dYdSinPhi * cov[4] + jac.dYdQOverPt * cov[5];
  const float cjt11 = cov[3] + jac.dSinPhidQOverPt * cov[4];
  const float cjt21 = cov[4] + jac.dSinPhidQOverPt * cov[5];
  return {cjt00 + jac.dYdSinPhi * cjt10 + jac.dYdQOverPt * cjt20,
          cjt10 + jac.dSinPhidQOverPt * cjt20,
          cjt20,
          cjt11 + jac.dSinPhidQOverPt * cjt21,
          cjt21,
          cov[5]};
}

}  // namespace

namespace Acts::Experimental::detail {

void detail::GbtsEdgeState::initialize(
    const GbtsEdge& edge, const detail::GbtsNodeView& nodeView,
    const std::array<float, 3>& initialTransverseVar,
    const std::array<float, 2>& initialLongitudinalVar) {
  score = 0;

  // the state starts at the outer node of the head edge; edgeFrameX points
  // along the edge, inwards
  const detail::GbtsNodeProxy innerNode = nodeView[edge.n1];
  const detail::GbtsNodeProxy outerNode = nodeView[edge.n2];

  const float dx = innerNode.x() - outerNode.x();
  const float dy = innerNode.y() - outerNode.y();
  const float edgeLength = std::sqrt(dx * dx + dy * dy);

  edgeFrame = {.cosAngle = dx / edgeLength, .sinAngle = dy / edgeLength};

  radius = outerNode.r();
  const auto [outerEdgeFrameX, outerEdgeFrameY] =
      edgeFrame.transformToEdgeFrame(outerNode.x(), outerNode.y());
  edgeFrameX = outerEdgeFrameX;
  transverse[0] = outerEdgeFrameY;
  transverse[1] = 0;
  transverse[2] = 0;

  // cot(theta) over the chord of the edge, positive outwards
  longitudinal[0] = outerNode.z();
  longitudinal[1] = (innerNode.z() - outerNode.z()) /
                    std::copysign(edgeLength, innerNode.r() - outerNode.r());

  transverseCov = {initialTransverseVar[0], 0, 0,
                   initialTransverseVar[1], 0, initialTransverseVar[2]};
  longitudinalCov = {initialLongitudinalVar[0], 0, initialLongitudinalVar[1]};
}

}  // namespace Acts::Experimental::detail

namespace Acts::Experimental {

GbtsTrackingFilter::GbtsTrackingFilter(
    const Config& config, const std::shared_ptr<const GbtsGeometry>& geometry,
    const float minPt, std::unique_ptr<const Logger> logger)
    : m_cfg(config),
      m_geometry(geometry),
      m_maxQOverPt(1 / (minPt * config.minPtFraction)),
      m_logger(std::move(logger)) {}

bool GbtsTrackingFilter::update(const detail::GbtsNodeView& nodeView,
                                const GbtsEdge& edge,
                                detail::GbtsEdgeState& state) const {
  return updateImpl<false>(nodeView, edge, state, nullptr);
}

bool GbtsTrackingFilter::update(const detail::GbtsNodeView& nodeView,
                                const GbtsEdge& edge,
                                detail::GbtsEdgeState& state,
                                detail::GbtsCutFailure& failure) const {
  return updateImpl<true>(nodeView, edge, state, &failure);
}

template <bool doProfile>
bool GbtsTrackingFilter::updateImpl(const detail::GbtsNodeView& nodeView,
                                    const GbtsEdge& edge,
                                    detail::GbtsEdgeState& state,
                                    detail::GbtsCutFailure* failure) const {
  // scattering at the outer node, prediction to the inner node, chi2 cuts and
  // score, Kalman update, then the q/pT and z0 cuts
  const detail::GbtsNodeProxy innerNode = nodeView[edge.n1];
  const detail::GbtsNodeProxy outerNode = nodeView[edge.n2];

  // Highland scattering widens the direction in both planes
  const float cotTheta2 = state.longitudinal[1] * state.longitudinal[1];
  const float invSin2Theta = 1 + cotTheta2;
  // while var(q/pT) > maxQOverPt^2, scatter like the softest track kept
  float invPt = std::abs(state.transverse[2]);
  if (state.transverseCov[5] > m_maxQOverPt * m_maxQOverPt) {
    invPt = std::max(invPt, m_maxQOverPt);
  }
  const GbtsBinLink& link = m_geometry->binLink(edge.linkIndex);
  const float scatteringVar = scatteringTimesP2(link.radLen) * invPt * invPt;
  const float sinPhiStart = state.transverse[1];
  const float cosPhiStart2 = 1 - sinPhiStart * sinPhiStart;
  // var(sin(phi)) += cos^2(phi) var(phi),
  // var(cot(theta)) += var(phi) / sin^2(theta)
  state.transverseCov[3] += scatteringVar * cosPhiStart2;
  state.longitudinalCov[2] += scatteringVar * invSin2Theta;

  const float nodeX = innerNode.x();
  const float nodeY = innerNode.y();
  const float radius = innerNode.r();
  const auto [edgeFrameX, measuredY] =
      state.edgeFrame.transformToEdgeFrame(nodeX, nodeY);
  const float measuredZ = innerNode.z();
  const float edgeFrameStep = edgeFrameX - state.edgeFrameX;

  // bending field of the edge's bin link, Bz - cot(theta) * Br
  const float stepField =
      link.magneticField[0] - state.longitudinal[1] * link.magneticField[1];
  // k = q/pT * B
  const float stepCurvature = state.transverse[2] * stepField;

  // sin(phi1) = sin(phi0) + q/pT * B * dx'; a track turning past 90 degrees to
  // the head edge is rejected
  const float dSinPhidQOverPt = stepField * edgeFrameStep;
  const float sinPhiEnd = sinPhiStart + state.transverse[2] * dSinPhidQOverPt;
  if (!(std::abs(sinPhiEnd) < 1)) {
    if constexpr (doProfile) {
      *failure = {detail::GbtsCut::Filter::TurnedPastHeadFrame,
                  std::abs(sinPhiEnd), 1.f};
    }
    return false;
  }
  const float cosPhiStart = std::sqrt(cosPhiStart2);
  const float cosPhiEnd = std::sqrt(1 - sinPhiEnd * sinPhiEnd);
  // edgeFrameY moves along the mean direction, also for a straight line
  const float tanMeanPhi =
      (sinPhiStart + sinPhiEnd) / (cosPhiStart + cosPhiEnd);
  // (y' + dx' * tan(phi_mean), sin(phi1), q/pT)
  const std::array<float, 3> predictedTransverse = {
      state.transverse[0] + edgeFrameStep * tanMeanPhi, sinPhiEnd,
      state.transverse[2]};
  // Jacobian of the step
  const float halfStepSec2 =
      0.5f * edgeFrameStep * (1 + tanMeanPhi * tanMeanPhi);
  const std::array<float, 6> predictedTransverseCov = transportCovariance(
      state.transverseCov,
      {.dYdSinPhi = halfStepSec2 * (1 / cosPhiStart + 1 / cosPhiEnd),
       .dYdQOverPt = halfStepSec2 * dSinPhidQOverPt / cosPhiEnd,
       .dSinPhidQOverPt = dSinPhidQOverPt});

  // z follows the transverse arc, 2 asin(chord k / 2) / k to second order,
  // signed with the step in r
  const float chord =
      fastHypot(innerNode.x() - outerNode.x(), innerNode.y() - outerNode.y());
  const float arc =
      chord * (1 + chord * chord * stepCurvature * stepCurvature * (1.f / 24));
  const float arcStep = std::copysign(arc, radius - state.radius);

  // (z + cot(theta) * s, cot(theta))
  const std::array<float, 2> predictedLongitudinal = {
      state.longitudinal[0] + state.longitudinal[1] * arcStep,
      state.longitudinal[1]};
  // var(z) + 2 s cov(z, cot(theta)) + s^2 var(cot(theta)),
  // cov(z, cot(theta)) + s var(cot(theta)), var(cot(theta))
  const std::array<float, 3> predictedLongitudinalCov = {
      state.longitudinalCov[0] + 2 * state.longitudinalCov[1] * arcStep +
          arcStep * arcStep * state.longitudinalCov[2],
      state.longitudinalCov[1] + arcStep * state.longitudinalCov[2],
      state.longitudinalCov[2]};

  const float residualY = measuredY - predictedTransverse[0];
  const float residualZ = measuredZ - predictedLongitudinal[0];

  // measurement errors in y (edgeFrameY) and along the layer, sigmaZ (z in the
  // barrel, r in an endcap)
  const GbtsLayerType layerType = getLayerType(innerNode.layer());
  float sigmaY = m_cfg.sigmaTransverse;
  float sigmaZ = m_cfg.sigmaLongitudinal;
  if (const auto* strip = nodeView.strip(innerNode.index()); strip != nullptr) {
    // along its outer strip the node is uniform over the strip length
    constexpr float invSqrt3 = std::numbers::inv_sqrt3_v<float>;
    const std::array<float, 3>& halfStrip = strip->outerHalfVector;
    const float halfStripEdgeFrameY =
        state.edgeFrame.transformToEdgeFrame(halfStrip[0], halfStrip[1])[1];
    sigmaY =
        fastHypot(m_cfg.sigmaTransverseStrip, halfStripEdgeFrameY * invSqrt3);
    sigmaZ = (layerType == GbtsLayerType::Barrel
                  ? std::abs(halfStrip[2])
                  : fastHypot(halfStrip[0], halfStrip[1])) *
             invSqrt3;
  }

  // variance of the measured z as scaledVarZ / rCosPsi2, so that the update
  // needs one division and stays finite at cos(psi) = 0
  float rCosPsi2 = 1;
  float scaledVarZ = sigmaZ * sigmaZ;
  if (layerType == GbtsLayerType::Endcap) {
    // an endcap node measures r, which turns into z with
    // dz/dr = cot(theta) / cos(psi), psi between the track and the radius
    const auto [directionX, directionY] =
        state.edgeFrame.transformToGlobal(cosPhiEnd, sinPhiEnd);
    const float rCosPsi = nodeX * directionX + nodeY * directionY;
    // sigmaZ * cot(theta) * r
    const float sigmaZTimesRCosPsi = sigmaZ * state.longitudinal[1] * radius;
    rCosPsi2 = rCosPsi * rCosPsi;
    scaledVarZ = sigmaZTimesRCosPsi * sigmaZTimesRCosPsi;
  } else if (layerType != GbtsLayerType::Barrel) {
    throw std::runtime_error("invalid layer type");
  }

  const float varY = sigmaY * sigmaY;
  const float invResidualVarY = 1.0f / (predictedTransverseCov[0] + varY);
  const float invResidualVarZScaled =
      1.0f / (rCosPsi2 * predictedLongitudinalCov[0] + scaledVarZ);
  const float invResidualVarZ = rCosPsi2 * invResidualVarZScaled;

  const float chi2Y = residualY * residualY * invResidualVarY;
  const float chi2Z = residualZ * residualZ * invResidualVarZ;
  if (!(chi2Y <= m_cfg.maxDChi2Transverse &&
        chi2Z <= m_cfg.maxDChi2Longitudinal)) {
    if constexpr (doProfile) {
      if (!(chi2Y <= m_cfg.maxDChi2Transverse)) {
        *failure = {detail::GbtsCut::Filter::Chi2Transverse, chi2Y,
                    m_cfg.maxDChi2Transverse};
      } else {
        *failure = {detail::GbtsCut::Filter::Chi2Longitudinal, chi2Z,
                    m_cfg.maxDChi2Longitudinal};
      }
    }
    return false;
  }

  // GraphBasedTrackSeeder::extractBestPathPerEdge assumes a hit adds at most
  // addHit to the score
  state.score += m_cfg.addHit - chi2Y * m_cfg.weightTransverse -
                 chi2Z * m_cfg.weightLongitudinal;

  const std::array<float, 3> gainY = {
      invResidualVarY * predictedTransverseCov[0],
      invResidualVarY * predictedTransverseCov[1],
      invResidualVarY * predictedTransverseCov[2]};
  const std::array<float, 2> gainZ = {
      invResidualVarZ * predictedLongitudinalCov[0],
      invResidualVarZ * predictedLongitudinalCov[1]};

  for (std::uint32_t i = 0; i < 3; ++i) {
    state.transverse[i] = predictedTransverse[i] + gainY[i] * residualY;
  }
  // |sin(phi)| >= 1 or |q/pT| > maxQOverPt
  if (std::abs(state.transverse[1]) >= 1 ||
      std::abs(state.transverse[2]) > m_maxQOverPt) {
    if constexpr (doProfile) {
      if (std::abs(state.transverse[1]) >= 1) {
        *failure = {detail::GbtsCut::Filter::TurnedPastHeadFrame,
                    std::abs(state.transverse[1]), 1.f};
      } else {
        *failure = {detail::GbtsCut::Filter::QOverPt,
                    std::abs(state.transverse[2]), m_maxQOverPt};
      }
    }
    return false;
  }
  for (std::uint32_t i = 0; i < 2; ++i) {
    state.longitudinal[i] = predictedLongitudinal[i] + gainZ[i] * residualZ;
  }

  // z - r * cot(theta)
  const float z0 = state.longitudinal[0] - radius * state.longitudinal[1];
  const GbtsZ0Range& z0Range = m_geometry->z0Range();
  if (z0 < z0Range.min || z0 > z0Range.max) {
    if constexpr (doProfile) {
      *failure = {detail::GbtsCut::Filter::Z0, z0,
                  z0 < z0Range.min ? z0Range.min : z0Range.max};
    }
    return false;
  }

  // C - K C for the measured first element; the measured row is scaled by
  // R / (C00 + R) instead of subtracted, which keeps its precision in float
  const float keepY = varY * invResidualVarY;
  state.transverseCov = {
      predictedTransverseCov[0] * keepY,
      predictedTransverseCov[1] * keepY,
      predictedTransverseCov[2] * keepY,
      predictedTransverseCov[3] - gainY[1] * predictedTransverseCov[1],
      predictedTransverseCov[4] - gainY[1] * predictedTransverseCov[2],
      predictedTransverseCov[5] - gainY[2] * predictedTransverseCov[2]};
  const float keepZ = scaledVarZ * invResidualVarZScaled;
  state.longitudinalCov = {
      predictedLongitudinalCov[0] * keepZ, predictedLongitudinalCov[1] * keepZ,
      predictedLongitudinalCov[2] - gainZ[1] * predictedLongitudinalCov[1]};
  state.edgeFrameX = edgeFrameX;
  state.radius = radius;
  return true;
}

GbtsLayerType GbtsTrackingFilter::getLayerType(
    const GbtsLayerIndex layerIndex) const {
  return m_geometry->layerDescription(layerIndex).type;
}

}  // namespace Acts::Experimental
