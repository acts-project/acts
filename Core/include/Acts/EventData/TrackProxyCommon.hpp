// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Common.hpp"
#include "Acts/Definitions/TrackParametrization.hpp"
#include "Acts/EventData/TrackParameterHelpers.hpp"
#include "Acts/EventData/Types.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Surfaces/Surface.hpp"
#include "Acts/Utilities/HashedString.hpp"
#include "Acts/Utilities/UnitVectors.hpp"

#include <type_traits>

namespace Acts {

namespace detail_tp {
inline constexpr HashedString kTipIndexKey = hashString("tipIndex");
inline constexpr HashedString kStemIndexKey = hashString("stemIndex");
inline constexpr HashedString kMeasurementsKey = hashString("nMeasurements");
inline constexpr HashedString kHolesKey = hashString("nHoles");
inline constexpr HashedString kOutliersKey = hashString("nOutliers");
inline constexpr HashedString kSharedHitsKey = hashString("nSharedHits");
inline constexpr HashedString kSplitHitsKey = hashString("nSplitHits");
inline constexpr HashedString kChi2Key = hashString("chi2");
inline constexpr HashedString kNdfKey = hashString("ndf");
inline constexpr HashedString kNextKey = hashString("next");
}  // namespace detail_tp

/// Shared accessors for concrete and type-erased track proxies.
class TrackProxyCommon {
 private:
  // A named self is an lvalue even when the proxy itself is temporary.
  template <typename T, HashedString key, typename Self>
  static std::conditional_t<Self::ReadOnly || std::is_const_v<Self>, T, T&>
  scalar(Self& self) {
    return self.template component<T, key>();
  }

 public:
  /// Index type used for referencing track states.
  using IndexType = TrackIndexType;

  /// Get the tip index, i.e. the entry point into the track state container.
  /// @param self The track proxy
  /// @return The value, or a reference for mutable access
  decltype(auto) tipIndex(this auto&& self) {
    return scalar<IndexType, detail_tp::kTipIndexKey>(self);
  }

  /// Get the stem index, i.e. the innermost track state in the track.
  /// @param self The track proxy
  /// @return The value, or a reference for mutable access
  decltype(auto) stemIndex(this auto&& self) {
    return scalar<IndexType, detail_tp::kStemIndexKey>(self);
  }

  /// Return whether the track is forward-linked, i.e. whether each track state
  /// has a valid next-state index. Forward-linking is required to use the
  /// inside-out @c trackStates() range.
  /// @param self The track proxy
  /// @return True if the track is forward-linked
  bool isForwardLinked(this const auto& self) {
    return self.stemIndex() != kTrackIndexInvalid;
  }

  /// Return the number of measurements assigned to this track.
  /// @param self The track proxy
  /// @return The value, or a reference for mutable access
  decltype(auto) nMeasurements(this auto&& self) {
    return scalar<unsigned int, detail_tp::kMeasurementsKey>(self);
  }

  /// Return the number of holes on this track.
  /// @param self The track proxy
  /// @return The value, or a reference for mutable access
  decltype(auto) nHoles(this auto&& self) {
    return scalar<unsigned int, detail_tp::kHolesKey>(self);
  }

  /// Return the number of outliers for this track.
  /// @param self The track proxy
  /// @return The value, or a reference for mutable access
  decltype(auto) nOutliers(this auto&& self) {
    return scalar<unsigned int, detail_tp::kOutliersKey>(self);
  }

  /// Return the number of shared hits for this track.
  /// @param self The track proxy
  /// @return The value, or a reference for mutable access
  decltype(auto) nSharedHits(this auto&& self) {
    return scalar<unsigned int, detail_tp::kSharedHitsKey>(self);
  }

  /// Return the number of split hits for this track.
  /// @param self The track proxy
  /// @return The value, or a reference for mutable access
  decltype(auto) nSplitHits(this auto&& self) {
    return scalar<unsigned int, detail_tp::kSplitHitsKey>(self);
  }

  /// Return the local chi-squared contribution.
  /// @param self The track proxy
  /// @return The value, or a reference for mutable access
  decltype(auto) chi2(this auto&& self) {
    return scalar<float, detail_tp::kChi2Key>(self);
  }

  /// Return the number of degrees of freedom.
  /// @param self The track proxy
  /// @return The value, or a reference for mutable access
  decltype(auto) nDoF(this auto&& self) {
    return scalar<unsigned int, detail_tp::kNdfKey>(self);
  }

  /// Access the theta parameter of the track at the reference surface
  /// @param self The track proxy
  /// @return The theta parameter
  double theta(this const auto& self) { return self.parameters()[eBoundDir1]; }

  /// Access the phi parameter of the track at the reference surface
  /// @param self The track proxy
  /// @return The phi parameter
  double phi(this const auto& self) { return self.parameters()[eBoundDir0]; }

  /// Access the loc0 parameter of the track at the reference surface
  /// @param self The track proxy
  /// @return The loc0 parameter
  double loc0(this const auto& self) { return self.parameters()[eBoundLoc0]; }

  /// Access the loc1 parameter of the track at the reference surface
  /// @param self The track proxy
  /// @return The loc1 parameter
  double loc1(this const auto& self) { return self.parameters()[eBoundLoc1]; }

  /// Access the time parameter of the track at the reference surface
  /// @param self The track proxy
  /// @return The time parameter
  double time(this const auto& self) { return self.parameters()[eBoundTime]; }

  /// Access the q/p (curvature) parameter of the track at the reference surface
  /// @param self The track proxy
  /// @return The q/p parameter
  double qOverP(this const auto& self) {
    return self.parameters()[eBoundQOverP];
  }

  /// Get the charge
  /// @param self The track proxy
  /// @return The charge value
  double charge(this const auto& self) {
    return self.particleHypothesis().extractCharge(self.qOverP());
  }

  /// Get the absolute momentum
  /// @param self The track proxy
  /// @return The absolute momentum value
  double absoluteMomentum(this const auto& self) {
    return self.particleHypothesis().extractMomentum(self.qOverP());
  }

  /// Get the transverse momentum
  /// @param self The track proxy
  /// @return The transverse momentum value
  double transverseMomentum(this const auto& self) {
    return std::sin(self.parameters()[eBoundDir1]) * self.absoluteMomentum();
  }

  /// Get a unit vector along the track direction at the reference surface
  /// @param self The track proxy
  /// @return The direction unit vector
  Vector3 direction(this const auto& self) { return self.canonicalDirection(); }

  /// Get the global momentum vector
  /// @param self The track proxy
  /// @return the global momentum vector
  Vector3 momentum(this const auto& self) {
    return self.absoluteMomentum() * self.canonicalDirection();
  }

  /// Global azimuthal direction angle in radians.
  /// @param self The track proxy
  /// @param geoCtx Geometry context for direction interpretation
  /// @return Global phi
  double phi(this const auto& self, const GeometryContext& geoCtx) {
    return self.boundParametrization(geoCtx).phi(self.parameters());
  }
  /// Global polar direction angle in radians.
  /// @param self The track proxy
  /// @param geoCtx Geometry context for direction interpretation
  /// @return Global theta
  double theta(this const auto& self, const GeometryContext& geoCtx) {
    return self.boundParametrization(geoCtx).theta(self.parameters());
  }
  /// Global unit direction vector.
  /// @anchor track-proxy-global-direction
  /// Uses @ref Acts::Surface::boundParametrization on the reference surface,
  /// or @ref Acts::BoundParametrization::globalSpherical for a surface-less track.
  /// @param self The track proxy
  /// @param geoCtx Geometry context for direction interpretation
  /// @return Normalized global direction
  Vector3 direction(this const auto& self, const GeometryContext& geoCtx) {
    return self.boundParametrization(geoCtx).direction(self.parameters());
  }
  /// Global momentum vector.
  /// @param self The track proxy
  /// @param geoCtx Geometry context for direction interpretation
  /// @return Global momentum
  Vector3 momentum(this const auto& self, const GeometryContext& geoCtx) {
    return self.absoluteMomentum() * self.direction(geoCtx);
  }
  /// Transverse momentum relative to the global z axis.
  /// @param self The track proxy
  /// @param geoCtx Geometry context for direction interpretation
  /// @return Transverse momentum magnitude
  double transverseMomentum(this const auto& self,
                            const GeometryContext& geoCtx) {
    return std::sin(self.theta(geoCtx)) * self.absoluteMomentum();
  }
  /// Global four-momentum vector: (px, py, pz, e).
  /// @param self The track proxy
  /// @param geoCtx Geometry context for direction interpretation
  /// @return Global four-momentum
  Vector4 fourMomentum(this const auto& self, const GeometryContext& geoCtx) {
    Vector4 p4;
    const Vector3 p3 = self.momentum(geoCtx);
    p4.template head<3>() = p3;
    const float m = self.particleHypothesis().mass();
    p4[eEnergy] = std::sqrt(m * m + p3.squaredNorm());
    return p4;
  }

  /// Get the four-momentum vector: (px, py, pz, e)
  /// @param self The track proxy
  /// @return the four-momentum vector
  Vector4 fourMomentum(this const auto& self) {
    Vector4 p4 = Vector4::Zero();

    const Vector3 p3 = self.absoluteMomentum() * self.canonicalDirection();
    p4[eMom0] = p3[eMom0];
    p4[eMom1] = p3[eMom1];
    p4[eMom2] = p3[eMom2];

    float m = self.particleHypothesis().mass();
    p4[eEnergy] = std::sqrt(m * m + p3.squaredNorm());

    return p4;
  }

 private:
  Vector3 canonicalDirection(this const auto& self) {
    const auto& parameters = self.parameters();
    return makeDirectionFromPhiTheta(parameters[eBoundDir0],
                                     parameters[eBoundDir1]);
  }

  BoundParametrization boundParametrization(this const auto& self,
                                            const GeometryContext& geoCtx) {
    // Tracks without a reference surface retain their canonical interpretation.
    if (!self.hasReferenceSurface()) {
      return BoundParametrization::globalSpherical();
    }
    return self.referenceSurface().boundParametrization(geoCtx);
  }
};

}  // namespace Acts
