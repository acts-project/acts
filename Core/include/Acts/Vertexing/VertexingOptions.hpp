// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/Utilities/Diagnostics.hpp"
#include "Acts/Vertexing/Vertex.hpp"

#include <functional>
#include <optional>
#include <stdexcept>

namespace Acts {

/// Per-call contexts, seeding reference and external fit prior.
///
/// The seeding reference and fit constraint are independent. A reference can
/// guide candidate finding without constraining the subsequent fit:
/// @code{.cpp}
/// Acts::VertexingOptions options(gctx, mctx);
/// options.seedReference = beamSpot;
/// auto vertices = finder.find(tracks, options, state);
/// @endcode
/// To also constrain the fitted positions, set @ref fitConstraint to the
/// desired vertex prior. This can differ from the seeding reference and can be
/// changed or cleared for each call. A position prior pulls the fitted vertex
/// towards that position; it does not impose a flight-direction constraint.
///
/// Legacy callers may continue to set @ref constraint and @ref useConstraintInFit
/// or use the constraint-taking constructors. The seed reference defaults to
/// @ref constraint. An explicit @ref fitConstraint takes precedence over the
/// external prior selected by @ref useConstraintInFit. For AMVF, that flag and
/// @ref AdaptiveMultiVertexFinder::Config::useSeedConstraint together request a
/// seed-derived prior, which cannot be combined with an explicit external
/// prior. To migrate that mode, supply @ref seedReference and enable
/// @ref AdaptiveMultiVertexFinder::Config::useSeedPrior on the finder.
///
/// @ref AdaptiveMultiVertexFitter uses only the contexts from these options; its
/// constraints are specified per candidate in @ref VertexFitProblem.
struct VertexingOptions {
  /// Default constructor is deleted
  VertexingOptions() = delete;

  // GCC and Clang diagnose generated operations on the deprecated fields.
  ACTS_PUSH_IGNORE_DEPRECATED()
  /// Copy the contexts and vertexing inputs.
  /// @param other Options to copy
  VertexingOptions(const VertexingOptions& other) = default;
  /// Move the contexts and vertexing inputs.
  /// @param other Options to move
  VertexingOptions(VertexingOptions&& other) = default;
  /// @param other Options to copy
  /// @return This options object
  VertexingOptions& operator=(const VertexingOptions& other) = default;
  /// @param other Options to move
  /// @return This options object
  VertexingOptions& operator=(VertexingOptions&& other) = default;
  ~VertexingOptions() = default;

  /// VertexingOptions with context and vertex constraint
  ///
  /// @param gctx Geometry context
  /// @param mctx Magnetic field context
  /// @param constr Vertex constraint
  /// @param useConstr Boolean indicating whether vertex constraint should be used during the vertex fit
  /// @deprecated Construct with the two contexts, then set the seeding and fit inputs.
  [[deprecated(
      "Set seedReference for seeding. For a constrained fit with the old AMVF "
      "default, enable AdaptiveMultiVertexFinder::Config::useSeedPrior. "
      "For an external prior, set fitConstraint")]]
  VertexingOptions(const GeometryContext& gctx,
                   const MagneticFieldContext& mctx, const Vertex& constr,
                   const bool useConstr = true)
      : geoContext(gctx),
        magFieldContext(mctx),
        constraint(constr),
        useConstraintInFit(useConstr) {
    if (useConstraintInFit && constraint.covariance().determinant() == 0.) {
      throw std::invalid_argument(
          "Vertex constraint covariance matrix must be invertible.");
    }
  }

  /// VertexingOptions with context and an optional vertex constraint
  ///
  /// @param gctx Geometry context
  /// @param mctx Magnetic field context
  /// @param constr Vertex constraint, or nullopt for an unconstrained fit
  /// @deprecated Construct with the two contexts, then set the seeding and fit inputs.
  [[deprecated(
      "Set seedReference for seeding. For a constrained fit with the old AMVF "
      "default, enable AdaptiveMultiVertexFinder::Config::useSeedPrior. "
      "For an external prior, set fitConstraint")]]
  VertexingOptions(const GeometryContext& gctx,
                   const MagneticFieldContext& mctx,
                   const std::optional<Vertex>& constr)
      : VertexingOptions(gctx, mctx, constr.value_or(Vertex{}),
                         constr.has_value()) {}

  /// VertexingOptions with context and without vertex constraint
  ///
  /// @param gctx Geometry context
  /// @param mctx Magnetic field context
  VertexingOptions(const GeometryContext& gctx,
                   const MagneticFieldContext& mctx)
      : geoContext(gctx), magFieldContext(mctx), useConstraintInFit(false) {}
  ACTS_POP_IGNORE_DEPRECATED()

  /// Context object for the geometry
  std::reference_wrapper<const GeometryContext> geoContext;
  /// Context object for the magnetic field
  std::reference_wrapper<const MagneticFieldContext> magFieldContext;
  /// Shared reference and prior used by the constraint-taking constructors.
  /// @ref seedReference and @ref fitConstraint override their respective inputs.
  /// @deprecated Set @ref seedReference and the desired fit prior independently.
  [[deprecated(
      "Use seedReference and the desired fit prior")]] Vertex constraint;
  /// Boolean indicating whether we use the constraint information during
  /// the vertex fit. If set to true, the covariance matrix of constraint must
  /// be invertible.
  /// @deprecated Set @ref fitConstraint for an external prior or enable
  /// @ref AdaptiveMultiVertexFinder::Config::useSeedPrior for a seed prior.
  [[deprecated(
      "Use fitConstraint for an external prior or AMVF Config::useSeedPrior "
      "for a seed-derived prior")]]
  bool useConstraintInFit;
  /// Optional reference for seeding, including its uncertainty. When absent,
  /// seeders use @ref constraint. With
  /// @ref AdaptiveMultiVertexFinder::Config::useSeedPrior enabled, reference
  /// covariance carried by the seed (such as beam-spot xy uncertainty)
  /// constrains the @ref AdaptiveMultiVertexFinder fit.
  std::optional<Vertex> seedReference;
  /// Optional external position and covariance prior for fitted vertices.
  /// Its covariance must satisfy the fitter's requirements. Seed-only finders
  /// reject this input. AMVF's internal numerical prior is configured
  /// independently and is not represented by this member.
  std::optional<Vertex> fitConstraint;

  /// @return The explicit seed reference, or the shared constraint as a fallback.
  const Vertex& seedingReference() const {
    ACTS_PUSH_IGNORE_DEPRECATED()
    return seedReference ? *seedReference : constraint;
    ACTS_POP_IGNORE_DEPRECATED()
  }

  /// @return True if an external fit constraint is set or @ref useConstraintInFit is enabled.
  bool hasFitConstraint() const {
    ACTS_PUSH_IGNORE_DEPRECATED()
    return fitConstraint.has_value() || useConstraintInFit;
    ACTS_POP_IGNORE_DEPRECATED()
  }

  /// @return The external fit prior, or std::nullopt for an unconstrained fit.
  std::optional<Vertex> externalFitConstraint() const {
    ACTS_PUSH_IGNORE_DEPRECATED()
    if (fitConstraint || !useConstraintInFit) {
      return fitConstraint;
    }
    return constraint;
    ACTS_POP_IGNORE_DEPRECATED()
  }
};

}  // namespace Acts
