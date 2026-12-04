// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Library include(s).
#include "traccc/definitions/math.hpp"
#include "traccc/edm/measurement_collection.hpp"
#include "traccc/edm/seed_collection.hpp"
#include "traccc/edm/spacepoint_collection.hpp"
#include "traccc/edm/spacepoint_helpers.hpp"
#include "traccc/edm/track_parameters.hpp"

// Detray include(s).
#include <detray/geometry/tracking_surface.hpp>
#include <detray/tracks/free_track_parameters.hpp>

// System include(s).
#include <cassert>
#include <cmath>

namespace traccc {

/// helper functions (for both cpu and gpu) to perform conformal transformation
///
/// @param x is the x value
/// @param y is the y value
/// @return is the conformal transformation result
inline TRACCC_HOST_DEVICE vector2 uv_transform(const scalar& x,
                                               const scalar& y) {
  vector2 uv;
  scalar denominator = x * x + y * y;
  uv[0] = x / denominator;
  uv[1] = y / denominator;
  return uv;
}

// helper function to calculate the local phi of a point
// The radius vector from the circle centre, scaled by 2B, is
// (2B*x + A, 2B*y - 1) in the estimation frame.
inline TRACCC_HOST_DEVICE scalar local_phi(const scalar& A, const scalar& B,
                                           const point3& l) {
  return math::atan2(2.f * B * l[1] - 1.f, 2.f * B * l[0] + A);
}

/// helper function to estimate the direction and momentum of a seed from its
/// three spacepoints
///
/// @param [out] params the bound track parameter vector to be filled
/// @param [in] spB is the bottom spacepoint
/// @param [in] spM is the middle spacepoint
/// @param [in] spT is the top spacepoint
/// @param [in] bfield is the magnetic field
///
template <typename T1, typename T2, typename T3>
inline TRACCC_HOST_DEVICE void seed_direction_estimate(
    bound_track_parameters<>& params, const edm::spacepoint<T1>& spB,
    const edm::spacepoint<T2>& spM, const edm::spacepoint<T3>& spT,
    const vector3& bfield) {
  std::array<vector3, 3> sp_global_positions{
      edm::get_spacepoint_global<default_algebra>(spB),
      edm::get_spacepoint_global<default_algebra>(spM),
      edm::get_spacepoint_global<default_algebra>(spT)};

  // Define a new coordinate frame with its origin at the bottom space
  // point, z axis long the magnetic field direction and y axis
  // perpendicular to vector from the bottom to middle space point.
  // Hence, the projection of the middle space point on the transverse
  // plane will be located at the x axis of the new frame.
  vector3 relVec = sp_global_positions[1] - sp_global_positions[0];
  vector3 newZAxis = vector::normalize(bfield);
  vector3 newYAxis = vector::normalize(vector::cross(newZAxis, relVec));
  vector3 newXAxis = vector::cross(newYAxis, newZAxis);

  // The center of the new frame is at the bottom space point
  const vector3& translation = sp_global_positions[0];

  transform3 trans(translation, newXAxis, newYAxis, newZAxis);

  // The coordinate of the middle and top space point in the new frame
  const point3 local1 = trans.point_to_local(sp_global_positions[1]);
  const point3 local2 = trans.point_to_local(sp_global_positions[2]);

  // The uv1.y() should be zero
  vector2 uv1 = uv_transform(local1[0], local1[1]);
  vector2 uv2 = uv_transform(local2[0], local2[1]);

  // A,B are slope and intercept of the straight line in the u,v plane
  // connecting the three points
  scalar A = (uv2[1] - uv1[1]) / (uv2[0] - uv1[0]);
  scalar B = uv2[1] - A * uv2[0];

  // Radius (with a sign)
  scalar R = -vector::perp(vector2{1.f, A}) / (2.f * B);

  // dz/ds from middle and top SPs with sinc correction
  // taken from Acts::estimateTrackParamsFromSeed
  const scalar half_dphi =
      0.5f * (local_phi(A, B, local2) - local_phi(A, B, local1));
  const scalar sinc = (math::fabs(half_dphi) < 1e-3f)
                          ? 1.f - half_dphi * half_dphi / 6.f
                          : math::sin(half_dphi) / half_dphi;

  scalar invTanTheta =
      sinc * (local2[2] - local1[2]) /
      vector::perp(vector2{local2[0] - local1[0], local2[1] - local1[1]});

  // The momentum direction in the new frame (the center of the circle
  // has the coordinate (-1.*A/(2*B), 1./(2*B)))
  vector3 transDirection =
      vector3({1.f, A, scalar(vector::perp(vector2{1.f, A})) * invTanTheta});
  // Transform it back to the original frame
  vector3 direction =
      transform3::rotate(trans._data, vector::normalize(transDirection));

  // The estimated phi and theta
  params.set_phi(vector::phi(direction));
  params.set_theta(vector::theta(direction));

  // The estimated q/pt in [GeV/c]^-1 (note that the pt is the
  // projection of momentum on the transverse plane of the new frame)
  scalar qOverPt = 1.f / (R * vector::norm(bfield));
  // The estimated q/p in [GeV/c]^-1
  params.set_qop(qOverPt / vector::perp(vector2{1.f, invTanTheta}));
}

/// helper function to calculate bound track parameter at the bottom
/// spacepoint
///
/// @param [out] params the bound track parameter vector to be filled
/// @param [in] measurements is the measurement collection
/// @param [in] spacepoints is the spacepoint collection
/// @param [in] seed is the input seed
/// @param [in] bfield is the magnetic field
///
template <typename T>
inline TRACCC_HOST_DEVICE void seed_to_bound_param_vector(
    bound_track_parameters<>& params,
    const edm::measurement_collection::const_device& measurements,
    const edm::spacepoint_collection::const_device& spacepoints,
    const edm::seed<T>& seed, const vector3& bfield) {
  const edm::spacepoint_collection::const_device::const_proxy_type spB =
      spacepoints.at(seed.bottom_index());
  const edm::spacepoint_collection::const_device::const_proxy_type spM =
      spacepoints.at(seed.middle_index());
  const edm::spacepoint_collection::const_device::const_proxy_type spT =
      spacepoints.at(seed.top_index());

  seed_direction_estimate(params, spB, spM, spT, bfield);

  // The measured loc0 and loc1
  assert(spB.measurement_index_2() ==
         edm::spacepoint_collection::device::INVALID_MEASUREMENT_INDEX);
  const edm::measurement meas_for_spB =
      measurements.at(spB.measurement_index_1());
  params.set_surface_link(meas_for_spB.surface_link());
  params.set_bound_local(
      {meas_for_spB.local_position()[0], meas_for_spB.local_position()[1]});

  // Make sure the time is a finite value
  assert(std::isfinite(params.time()));
}

/// helper function to calculate bound track parameter at the bottom
/// spacepoint, for spacepoints made of one or two measurements
///
/// Spacepoints made of a single (2D) measurement are treated as in the
/// overload without a detector. Spacepoints made of two (1D) measurements are
/// projected onto the surface of their first measurement.
///
/// @param [out] params the bound track parameter vector to be filled
/// @param [in] det is the detector
/// @param [in] measurements is the measurement collection
/// @param [in] spacepoints is the spacepoint collection
/// @param [in] seed is the input seed
/// @param [in] bfield is the magnetic field
///
template <typename detector_t, typename T>
inline TRACCC_HOST_DEVICE void seed_to_bound_param_vector(
    bound_track_parameters<>& params, const detector_t& det,
    const edm::measurement_collection::const_device& measurements,
    const edm::spacepoint_collection::const_device& spacepoints,
    const edm::seed<T>& seed, const vector3& bfield) {
  const edm::spacepoint_collection::const_device::const_proxy_type spB =
      spacepoints.at(seed.bottom_index());

  if (spB.measurement_index_2() ==
      edm::spacepoint_collection::device::INVALID_MEASUREMENT_INDEX) {
    seed_to_bound_param_vector(params, measurements, spacepoints, seed, bfield);
    return;
  }

  const edm::spacepoint_collection::const_device::const_proxy_type spM =
      spacepoints.at(seed.middle_index());
  const edm::spacepoint_collection::const_device::const_proxy_type spT =
      spacepoints.at(seed.top_index());
  seed_direction_estimate(params, spB, spM, spT, bfield);

  // Project the spacepoint onto the surface of its first measurement
  const edm::measurement meas_for_spB =
      measurements.at(spB.measurement_index_1());
  const detray::tracking_surface sf{det, meas_for_spB.surface_link()};

  // The spacepoint lies between the two sides of the module. Move it along the
  // seed direction onto the plane of the first measurement, since a normal
  // projection is off by the side separation times the tangent of the incidence
  // angle, which is large for displaced tracks in the barrel.
  point3 pos = edm::get_spacepoint_global<default_algebra>(spB);
  const vector3 normal = sf.normal({}, point2{0.f, 0.f});
  const scalar cos_incidence = vector::dot(normal, params.dir());
  if (math::fabs(cos_incidence) > 1e-3f) {
    pos = pos + (vector::dot(normal, sf.center({}) - pos) / cos_incidence) *
                    params.dir();
  }

  detray::free_parameters_vector<default_algebra> free_vec;
  free_vec.set_pos(pos);
  free_vec.set_dir(params.dir());
  free_vec.set_time(0.f);
  free_vec.set_qop(params.qop());
  const auto bound_vec = sf.free_to_bound_vector({}, free_vec);

  params.set_surface_link(meas_for_spB.surface_link());
  params.set_bound_local(bound_vec.bound_local());

  // Make sure the time is a finite value
  assert(std::isfinite(params.time()));
}

}  // namespace traccc
