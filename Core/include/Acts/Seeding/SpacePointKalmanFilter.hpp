// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Definitions/Units.hpp"
#include "Acts/EventData/StripSpacePointCalibrationDetails.hpp"
#include "Acts/SpacePointFormation/detail/StripSpacePointCalibrationImpl.hpp"
#include "Acts/Utilities/MathHelpers.hpp"
#include "Acts/Utilities/Result.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <optional>

namespace Acts::Experimental {

/// Space point as the space point Kalman filter reads it.
struct SpacePointKalmanFilterInput final {
  /// Global x.
  float x{};
  /// Global y.
  float y{};
  /// Global z.
  float z{};
  /// Transverse distance from the beamline.
  float r{};
  /// Whether r is measured at a known z (disc), instead of z at a known r
  /// (cylinder).
  bool measuresR{false};
  /// Half of the outer strip for a strip space point; the crossing is
  /// unconstrained along it.
  std::optional<std::array<float, 3>> stripHalfVector;
  /// Resolution along the outer strip, as a fraction of its half length:
  /// uniform over the strip unless the crossing is known better.
  float stripLengthFraction = std::numbers::inv_sqrt3_v<float>;
};

/// Field and material between two space points.
struct SpacePointKalmanFilterStep final {
  /// Axial field.
  float bz{};
  /// Radial field, for an axially symmetric field.
  float br{};
  /// Radiation lengths crossed, path length included.
  float radLen{};
};

/// Track parameters at the last space point of a fit.
struct SpacePointKalmanFilterParameters final {
  /// Position at the last space point.
  Eigen::Vector3f position{Eigen::Vector3f::Zero()};
  /// Transverse unit direction of the fit, (cos(phi), sin(phi)).
  Eigen::Vector2f direction{Eigen::Vector2f::UnitX()};
  /// cot(theta) of the direction going outwards in r.
  float cotTheta{};
  /// q/pT of a track moving against the direction of the fit, as a fit
  /// running inwards sees an outgoing track.
  float qOverPt{};
};

/// Kalman filter on space points for seeding, in float.
///
/// Transverse: a circle in a frame whose x' axis lies along the line from the
/// first to the second space point, fitting the offset y' across that line,
/// sin(phi) against it and q/pT, with d sin(phi) / dx' = q/pT * B: the charge
/// is that of a track moving against the fit. Longitudinal: z linear in the
/// transverse arc length, fitting z and cot(theta). Highland scattering at the
/// previous space point. The frame limits a fit to tracks turning less than 90
/// degrees against it.
///
/// `initialize` starts at one space point. `predict` steps to the next one and
/// gives the residuals and their chi2, `apply` takes the space point, and
/// `parameters` gives the track at the last one. Gates, cuts and scores belong
/// to the caller, which decides between `predict` and `apply`.
/// `initializeState` starts a new fit from an earlier one, and
/// `calibrateStrip` places a strip space point where the track crosses its
/// stereo pair.
class SpacePointKalmanFilter final {
 public:
  /// Configuration of the filter.
  struct Config {
    /// Pixel resolution in y'.
    float sigmaTransverse = 0.08f * UnitConstants::mm;
    /// Pixel resolution in z (cylinder) or r (disc).
    float sigmaLongitudinal = 0.25f * UnitConstants::mm;
    /// Strip resolution across the strips; along them it follows from the
    /// strip.
    float sigmaTransverseStrip = 0.03f * UnitConstants::mm;
    /// While var(q/pT) exceeds its square, scatter like a track of at least
    /// this |q/pT|.
    float maxQOverPt = std::numeric_limits<float>::infinity();
    /// Initial variance of (y', sin(phi), q/pT).
    std::array<float, 3> initialVarianceTransverse = {0.25f, 0.001f, 55.6f};
    /// Initial variance of (z, cot(theta)).
    std::array<float, 2> initialVarianceLongitudinal = {1.5f, 0.001f};
  };

  /// State at the last space point.
  struct State {
    /// (y', sin(phi), q/pT)
    std::array<float, 3> transverse{};
    /// (z, cot(theta))
    std::array<float, 2> longitudinal{};
    /// Covariance of `transverse`, upper triangle by rows: 00 01 02 11 12 22
    std::array<float, 6> transverseCov{};
    /// Covariance of `longitudinal`, upper triangle by rows: 00 01 11
    std::array<float, 3> longitudinalCov{};
    /// Global x of the last space point
    float x{};
    /// Global y of the last space point
    float y{};
    /// r of the last space point
    float radius{};
    /// x' of the last space point
    float frameX{};
    /// Cosine of the frame against the global x axis
    float cosFrame{1};
    /// Sine of the frame against the global x axis
    float sinFrame{0};
  };

  /// Prediction to a space point.
  struct Prediction {
    /// Predicted state at the measured space point
    State state;
    /// Transverse residual
    float residualTransverse{};
    /// Longitudinal residual
    float residualLongitudinal{};
    /// Inverse variance of the transverse residual
    float invResidualVarTransverse{};
    /// Inverse variance of the longitudinal residual
    float invResidualVarLongitudinal{};
    /// Fraction of the predicted variance of y' the update keeps
    float keepTransverse{};
    /// Fraction of the predicted variance of z the update keeps
    float keepLongitudinal{};

    /// @return chi2 of the transverse residual
    float chi2Transverse() const {
      return residualTransverse * residualTransverse * invResidualVarTransverse;
    }
    /// @return chi2 of the longitudinal residual
    float chi2Longitudinal() const {
      return residualLongitudinal * residualLongitudinal *
             invResidualVarLongitudinal;
    }
  };

  /// A step that turns the track past 90 degrees to the frame.
  struct TurnedPastFrame {
    /// sin(phi) at the end of the step, |sin(phi)| >= 1
    float sinPhi{};
  };

  /// @param config Configuration
  explicit SpacePointKalmanFilter(const Config& config) : m_cfg(config) {}

  /// State at `from`, in the frame along the line to `to`. The fit runs from
  /// `from` towards `to`.
  /// @param from First space point
  /// @param to Second space point
  /// @return Initial state
  State initialize(const SpacePointKalmanFilterInput& from,
                   const SpacePointKalmanFilterInput& to) const {
    const float dx = to.x - from.x;
    const float dy = to.y - from.y;
    const float chord = std::sqrt(dx * dx + dy * dy);

    State state;
    state.cosFrame = dx / chord;
    state.sinFrame = dy / chord;
    // over the chord, positive outwards
    state.longitudinal[1] =
        (to.z - from.z) / std::copysign(chord, to.r - from.r);
    return initializeState(state, from);
  }

  /// State at `from`, in the frame of `state` and with its direction and
  /// q/pT: a new fit that starts from an earlier one.
  /// @param state State of the earlier fit, carried to `from`
  /// @param from First space point
  /// @return Initial state
  State initializeState(const State& state,
                        const SpacePointKalmanFilterInput& from) const {
    State out = state;
    out.x = from.x;
    out.y = from.y;
    out.radius = from.r;
    const auto [frameX, frameY] = toFrame(out, from.x, from.y);
    out.frameX = frameX;
    out.transverse[0] = frameY;
    out.longitudinal[0] = from.z;
    out.transverseCov = {m_cfg.initialVarianceTransverse[0],
                         0,
                         0,
                         m_cfg.initialVarianceTransverse[1],
                         0,
                         m_cfg.initialVarianceTransverse[2]};
    out.longitudinalCov = {m_cfg.initialVarianceLongitudinal[0], 0,
                           m_cfg.initialVarianceLongitudinal[1]};
    return out;
  }

  /// Scatter at the last space point and step to `measured`.
  /// @param state State at the last space point
  /// @param measured Measured space point
  /// @param step Field and material between the two
  /// @return Prediction with the residuals
  Result<Prediction, TurnedPastFrame> predict(
      const State& state, const SpacePointKalmanFilterInput& measured,
      const SpacePointKalmanFilterStep& step) const {
    // Highland scattering widens the direction in both planes
    const float cotTheta2 = state.longitudinal[1] * state.longitudinal[1];
    const float invSin2Theta = 1 + cotTheta2;
    float invPt = std::abs(state.transverse[2]);
    if (state.transverseCov[5] > m_cfg.maxQOverPt * m_cfg.maxQOverPt) {
      invPt = std::max(invPt, m_cfg.maxQOverPt);
    }
    const float scatteringVar = scatteringTimesP2(step.radLen) * invPt * invPt;
    const float sinPhiStart = state.transverse[1];
    const float cosPhiStart2 = 1 - sinPhiStart * sinPhiStart;
    // var(sin(phi)) += cos^2(phi) var(phi),
    // var(cot(theta)) += var(phi) / sin^2(theta)
    std::array<float, 6> transverseCov = state.transverseCov;
    std::array<float, 3> longitudinalCov = state.longitudinalCov;
    transverseCov[3] += scatteringVar * cosPhiStart2;
    longitudinalCov[2] += scatteringVar * invSin2Theta;

    const auto [frameX, measuredY] = toFrame(state, measured.x, measured.y);
    const float frameStep = frameX - state.frameX;

    // bending field, Bz - cot(theta) * Br
    const float stepField = step.bz - state.longitudinal[1] * step.br;
    // k = q/pT * B
    const float stepCurvature = state.transverse[2] * stepField;

    // sin(phi1) = sin(phi0) + q/pT * B * dx'
    const float dSinPhidQOverPt = stepField * frameStep;
    const float sinPhiEnd = sinPhiStart + state.transverse[2] * dSinPhidQOverPt;
    if (!(std::abs(sinPhiEnd) < 1)) {
      return Result<Prediction, TurnedPastFrame>::failure(
          TurnedPastFrame{sinPhiEnd});
    }
    const float cosPhiStart = std::sqrt(cosPhiStart2);
    const float cosPhiEnd = std::sqrt(1 - sinPhiEnd * sinPhiEnd);
    // y' moves along the mean direction, also for a straight line
    const float tanMeanPhi =
        (sinPhiStart + sinPhiEnd) / (cosPhiStart + cosPhiEnd);

    Prediction p;
    State& out = p.state;
    out.cosFrame = state.cosFrame;
    out.sinFrame = state.sinFrame;
    out.x = measured.x;
    out.y = measured.y;
    out.radius = measured.r;
    out.frameX = frameX;

    out.transverse = {state.transverse[0] + frameStep * tanMeanPhi, sinPhiEnd,
                      state.transverse[2]};
    const float halfStepSec2 = 0.5f * frameStep * (1 + tanMeanPhi * tanMeanPhi);
    out.transverseCov = transportCovariance(
        transverseCov, halfStepSec2 * (1 / cosPhiStart + 1 / cosPhiEnd),
        halfStepSec2 * dSinPhidQOverPt / cosPhiEnd, dSinPhidQOverPt);

    // z follows the transverse arc, 2 asin(chord k / 2) / k to second order,
    // signed with the step in r
    const float chord = fastHypot(measured.x - state.x, measured.y - state.y);
    const float arc = chord * (1 + chord * chord * stepCurvature *
                                       stepCurvature * (1.f / 24));
    const float arcStep = std::copysign(arc, measured.r - state.radius);

    out.longitudinal = {state.longitudinal[0] + state.longitudinal[1] * arcStep,
                        state.longitudinal[1]};
    out.longitudinalCov = {
        longitudinalCov[0] + 2 * longitudinalCov[1] * arcStep +
            arcStep * arcStep * longitudinalCov[2],
        longitudinalCov[1] + arcStep * longitudinalCov[2], longitudinalCov[2]};

    p.residualTransverse = measuredY - out.transverse[0];
    p.residualLongitudinal = measured.z - out.longitudinal[0];

    float sigmaY = m_cfg.sigmaTransverse;
    float sigmaZ = m_cfg.sigmaLongitudinal;
    if (measured.stripHalfVector.has_value()) {
      // along its outer strip the space point is uniform over the strip,
      // unless the crossing is known better
      const float fraction = measured.stripLengthFraction;
      const std::array<float, 3>& halfStrip = *measured.stripHalfVector;
      const float halfStripY = toFrame(state, halfStrip[0], halfStrip[1])[1];
      sigmaY = fastHypot(m_cfg.sigmaTransverseStrip, halfStripY * fraction);
      sigmaZ = (measured.measuresR ? fastHypot(halfStrip[0], halfStrip[1])
                                   : std::abs(halfStrip[2])) *
               fraction;
    }

    // variance of the measured z as scaledVarZ / rCosPsi2, so that the update
    // needs one division and stays finite at cos(psi) = 0
    float rCosPsi2 = 1;
    float scaledVarZ = sigmaZ * sigmaZ;
    if (measured.measuresR) {
      // a measured r turns into z with dz/dr = cot(theta) / cos(psi), psi
      // between the track and the radius
      const float directionX =
          cosPhiEnd * state.cosFrame - sinPhiEnd * state.sinFrame;
      const float directionY =
          cosPhiEnd * state.sinFrame + sinPhiEnd * state.cosFrame;
      const float rCosPsi = measured.x * directionX + measured.y * directionY;
      const float sigmaZTimesRCosPsi =
          sigmaZ * state.longitudinal[1] * measured.r;
      rCosPsi2 = rCosPsi * rCosPsi;
      scaledVarZ = sigmaZTimesRCosPsi * sigmaZTimesRCosPsi;
    }

    const float varY = sigmaY * sigmaY;
    p.invResidualVarTransverse = 1.0f / (out.transverseCov[0] + varY);
    const float invResidualVarZScaled =
        1.0f / (rCosPsi2 * out.longitudinalCov[0] + scaledVarZ);
    p.invResidualVarLongitudinal = rCosPsi2 * invResidualVarZScaled;
    p.keepTransverse = varY * p.invResidualVarTransverse;
    p.keepLongitudinal = scaledVarZ * invResidualVarZScaled;
    return p;
  }

  /// `measured`, a strip space point, placed where the track of `state`, the
  /// state at it, crosses its stereo pair. Its error along the strip then
  /// follows from the resolution of the two strips and from how well the state
  /// knows its direction. Left as it is if the crossing lands farther along a
  /// strip than `maxStripLengthFraction`.
  /// @param state State at `measured`, e.g. of a `Prediction`
  /// @param measured Strip space point at its nominal position
  /// @param stripPair Stereo pair of `measured`
  /// @param maxStripLengthFraction How far along a strip a crossing may land,
  ///        in strip half lengths
  /// @return The space point, calibrated
  SpacePointKalmanFilterInput calibrateStrip(
      const State& state, const SpacePointKalmanFilterInput& measured,
      const OuterStripSpacePointCalibrationDetailsDerived& stripPair,
      const float maxStripLengthFraction) const {
    SpacePointKalmanFilterInput out = measured;
    const float sinPhi = state.transverse[1];
    const float cosPhi = std::sqrt(1 - sinPhi * sinPhi);
    // cot(theta) is taken outwards and the fit runs inwards
    const std::array<float, 3> direction = {
        cosPhi * state.cosFrame - sinPhi * state.sinFrame,
        cosPhi * state.sinFrame + sinPhi * state.cosFrame,
        -state.longitudinal[1]};
    std::array<float, 3> calibrated{};
    if (!Acts::detail::calibrateOuterStripSpacePoint(
            direction, stripPair, calibrated, maxStripLengthFraction)) {
      return out;
    }
    out.x = calibrated[0];
    out.y = calibrated[1];
    out.z = calibrated[2];
    out.r = fastHypot(calibrated[0], calibrated[1]);
    // var(phi) = var(sin(phi)) / cos^2(phi)
    out.stripLengthFraction = calibratedStripFraction(
        stripPair, std::sqrt(state.transverseCov[3]) / cosPhi);
    return out;
  }

  /// Take the measured space point of a prediction.
  /// @param prediction Prediction to the measured space point
  /// @return State at the measured space point
  State apply(const Prediction& prediction) const {
    const State& pr = prediction.state;
    const std::array<float, 6>& ct = pr.transverseCov;
    const std::array<float, 3>& cl = pr.longitudinalCov;
    const float dT = prediction.invResidualVarTransverse;
    const float dL = prediction.invResidualVarLongitudinal;
    const std::array<float, 3> gainT = {dT * ct[0], dT * ct[1], dT * ct[2]};
    const std::array<float, 2> gainL = {dL * cl[0], dL * cl[1]};

    State state = pr;
    for (std::size_t i = 0; i < 3; ++i) {
      state.transverse[i] =
          pr.transverse[i] + gainT[i] * prediction.residualTransverse;
    }
    for (std::size_t i = 0; i < 2; ++i) {
      state.longitudinal[i] =
          pr.longitudinal[i] + gainL[i] * prediction.residualLongitudinal;
    }
    // C - K C for the measured first element; the measured row is scaled by
    // R / (C00 + R) instead of subtracted, which keeps its precision in float
    const float kT = prediction.keepTransverse;
    const float kL = prediction.keepLongitudinal;
    state.transverseCov = {ct[0] * kT,
                           ct[1] * kT,
                           ct[2] * kT,
                           ct[3] - gainT[1] * ct[1],
                           ct[4] - gainT[1] * ct[2],
                           ct[5] - gainT[2] * ct[2]};
    state.longitudinalCov = {cl[0] * kL, cl[1] * kL, cl[2] - gainL[1] * cl[1]};
    return state;
  }

  /// @param state State at the last space point
  /// @return Track parameters at the last space point
  SpacePointKalmanFilterParameters parameters(const State& state) const {
    const float cosPhi =
        std::sqrt(1 - state.transverse[1] * state.transverse[1]);
    const float sinPhi = state.transverse[1];
    SpacePointKalmanFilterParameters out;
    out.position = Eigen::Vector3f(
        state.frameX * state.cosFrame - state.transverse[0] * state.sinFrame,
        state.frameX * state.sinFrame + state.transverse[0] * state.cosFrame,
        state.longitudinal[0]);
    out.direction =
        Eigen::Vector2f(cosPhi * state.cosFrame - sinPhi * state.sinFrame,
                        cosPhi * state.sinFrame + sinPhi * state.cosFrame);
    out.cotTheta = state.longitudinal[1];
    out.qOverPt = state.transverse[2];
    return out;
  }

  /// @return Configuration
  const Config& config() const { return m_cfg; }

 private:
  /// How well a calibrated strip space point is known along its strip, as a
  /// fraction of the strip half length: sqrt(2) times the resolution across
  /// the strips and the separation of the pair times the direction
  /// uncertainty, both over sin(stereo angle). Never worse than the strip
  /// itself, 1 / sqrt(3).
  /// @param stripPair Stereo pair of the space point
  /// @param sigmaPhi Uncertainty of the direction it was calibrated along
  /// @return The fraction
  float calibratedStripFraction(
      const OuterStripSpacePointCalibrationDetailsDerived& stripPair,
      const float sigmaPhi) const {
    const std::array<float, 3>& halfStrip = stripPair.outerHalfVector;
    const std::array<float, 3>& innerCrossOuterHalf =
        stripPair.innerCrossOuterHalfVector;
    const std::array<float, 3>& separationCrossOuterHalf =
        stripPair.innerToOuterSeparationCrossOuterHalfVector;
    const float halfLength2 = halfStrip[0] * halfStrip[0] +
                              halfStrip[1] * halfStrip[1] +
                              halfStrip[2] * halfStrip[2];
    const float halfLength = std::sqrt(halfLength2);
    const float sinStereo =
        fastHypot(innerCrossOuterHalf[0], innerCrossOuterHalf[1],
                  innerCrossOuterHalf[2]) /
        halfLength2;
    const float separation =
        fastHypot(separationCrossOuterHalf[0], separationCrossOuterHalf[1],
                  separationCrossOuterHalf[2]) /
        halfLength;
    const float sigmaAlong =
        fastHypot(std::numbers::sqrt2_v<float> * m_cfg.sigmaTransverseStrip,
                  separation * sigmaPhi) /
        sinStereo;
    return std::min(std::numbers::inv_sqrt3_v<float>, sigmaAlong / halfLength);
  }

  Config m_cfg;

  /// @return (x', y') of a global (x, y)
  static std::array<float, 2> toFrame(const State& state, const float x,
                                      const float y) {
    return {x * state.cosFrame + y * state.sinFrame,
            -x * state.sinFrame + y * state.cosFrame};
  }

  /// Highland angle squared times p^2 for radiation lengths crossed; no
  /// material does not scatter
  static float scatteringTimesP2(const float radLen) {
    if (radLen <= 0) {
      return 0.f;
    }
    const auto highland = static_cast<float>(0.0136f * UnitConstants::GeV *
                                             (1 + 0.038f * std::log(radLen)));
    return highland * highland * radLen;
  }

  /// J C J^T for a circle step in (y', sin(phi), q/pT), J given by its
  /// elements that are neither 0 nor 1
  static std::array<float, 6> transportCovariance(
      const std::array<float, 6>& cov, const float dYdSinPhi,
      const float dYdQOverPt, const float dSinPhidQOverPt) {
    // C J^T first, then J (C J^T)
    const float cjt00 = cov[0] + dYdSinPhi * cov[1] + dYdQOverPt * cov[2];
    const float cjt10 = cov[1] + dYdSinPhi * cov[3] + dYdQOverPt * cov[4];
    const float cjt20 = cov[2] + dYdSinPhi * cov[4] + dYdQOverPt * cov[5];
    const float cjt11 = cov[3] + dSinPhidQOverPt * cov[4];
    const float cjt21 = cov[4] + dSinPhidQOverPt * cov[5];
    return {cjt00 + dYdSinPhi * cjt10 + dYdQOverPt * cjt20,
            cjt10 + dSinPhidQOverPt * cjt20,
            cjt20,
            cjt11 + dSinPhidQOverPt * cjt21,
            cjt21,
            cov[5]};
  }
};

}  // namespace Acts::Experimental
