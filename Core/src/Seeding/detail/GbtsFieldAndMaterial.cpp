// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Seeding/detail/GbtsFieldAndMaterial.hpp"

#include "Acts/EventData/BoundTrackParameters.hpp"
#include "Acts/EventData/ParticleHypothesis.hpp"
#include "Acts/Geometry/TrackingGeometry.hpp"
#include "Acts/MagneticField/MagneticFieldProvider.hpp"
#include "Acts/Propagator/ActorList.hpp"
#include "Acts/Propagator/DefaultActor.hpp"
#include "Acts/Propagator/MaterialInteractor.hpp"
#include "Acts/Propagator/Navigator.hpp"
#include "Acts/Propagator/Propagator.hpp"
#include "Acts/Propagator/StraightLineStepper.hpp"
#include "Acts/Seeding/GbtsGeometry.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace Acts::Experimental::detail {

namespace {

using StraightLinePropagator = Propagator<StraightLineStepper, Navigator>;
using Actors = ActorList<DefaultActor, MaterialInteractor>;

// past the material of a layer: half its thickness and this margin
constexpr double layerMargin = 20 * UnitConstants::mm;
// smallest cosine to a layer normal for the offsets past the layers
constexpr double minCosToNormal = 0.1;
// a line exactly along z makes the cylinder intersection divide by zero
constexpr double minTiltToZ = 1e-6;

/// A point of a bin, the layer normal there and how far the layer's material
/// reaches from it
struct BinPoint {
  Vector3 position;
  Vector3 normal;
  double reach{};
};

BinPoint binPointAt(const GbtsLayer& layer, const std::uint32_t bin,
                    const float fraction, const double phi) {
  const auto [r, z] = layer.binPoint(bin, fraction);
  const GbtsLayerDescription& description = layer.layerDescription();
  return {Vector3(r * std::cos(phi), r * std::sin(phi), z),
          description.type == GbtsLayerType::Barrel
              ? Vector3(std::cos(phi), std::sin(phi), 0)
              : Vector3(0, 0, 1),
          0.5 * description.layerThickness + layerMargin};
}

/// Radiation lengths on the straight line from start to end, none if the
/// propagation fails
std::optional<double> materialBetween(const StraightLinePropagator& propagator,
                                      const GeometryContext& gctx,
                                      const Vector3& start,
                                      const Vector3& end) {
  const Vector3 delta = end - start;
  const double length = delta.norm();
  StraightLinePropagator::Options<Actors> options(gctx, MagneticFieldContext{});
  options.pathLimit = length;
  auto& interactor = options.actor.get<MaterialInteractor>();
  interactor.multipleScattering = false;
  interactor.energyLoss = false;
  interactor.recordInteractions = true;
  const auto startParameters = BoundTrackParameters::createCurvilinear(
      Vector4(start.x(), start.y(), start.z(), 0), delta / length,
      1 / (1000 * UnitConstants::GeV), std::nullopt,
      ParticleHypothesis::pion());
  auto state = propagator.makeState(options);
  if (!propagator.propagate(state, startParameters).ok()) {
    return std::nullopt;
  }
  return state.actor.get<MaterialInteractor::State>().materialInX0;
}

/// (Bz, Br) averaged along five lines from points of the inner to points of
/// the outer bin, five points each, at eight azimuths, over the points the
/// field has a value at; none without any such point
std::optional<std::array<float, 2>> binPairField(
    const GbtsLayer& innerLayer, const std::uint32_t innerBin,
    const GbtsLayer& outerLayer, const std::uint32_t outerBin,
    const MagneticFieldProvider& field, const MagneticFieldContext& context) {
  auto cache = field.makeCache(context);
  constexpr std::array<float, 5> fractions = {0.1f, 0.3f, 0.5f, 0.7f, 0.9f};
  constexpr std::uint32_t nPhi = 8;
  double bz = 0;
  double br = 0;
  std::uint32_t nSamples = 0;
  for (const float fraction : fractions) {
    const auto [innerR, innerZ] = innerLayer.binPoint(innerBin, fraction);
    const auto [outerR, outerZ] = outerLayer.binPoint(outerBin, fraction);
    for (const float t : fractions) {
      const double r = innerR + t * (outerR - innerR);
      const double z = innerZ + t * (outerZ - innerZ);
      for (std::uint32_t phiIndex = 0; phiIndex < nPhi; ++phiIndex) {
        const double phi = 2 * std::numbers::pi * phiIndex / nPhi;
        const double cosPhi = std::cos(phi);
        const double sinPhi = std::sin(phi);
        const auto value =
            field.getField(Vector3(r * cosPhi, r * sinPhi, z), cache);
        if (!value.ok()) {
          continue;
        }
        bz += value->z();
        br += value->x() * cosPhi + value->y() * sinPhi;
        ++nSamples;
      }
    }
  }
  if (nSamples == 0) {
    return std::nullopt;
  }
  return std::array<float, 2>{static_cast<float>(bz / nSamples),
                              static_cast<float>(br / nSamples)};
}

/// Radiation lengths crossed from past the inner bin's layer to past the
/// outer bin's layer, on straight lines from three points of the inner to the
/// same points of the outer bin, at eight azimuths, over the lines with a
/// material result; none without any such line
std::optional<float> binPairRadLen(
    const GbtsLayer& innerLayer, const std::uint32_t innerBin,
    const GbtsLayer& outerLayer, const std::uint32_t outerBin,
    const std::shared_ptr<const TrackingGeometry>& trackingGeometry,
    const GeometryContext& gctx) {
  const StraightLinePropagator propagator(StraightLineStepper{},
                                          Navigator({trackingGeometry}));
  constexpr std::array<float, 3> fractions = {0.25f, 0.5f, 0.75f};
  constexpr std::uint32_t nPhi = 8;
  double sum = 0;
  std::uint32_t nLines = 0;
  for (const float fraction : fractions) {
    for (std::uint32_t phiIndex = 0; phiIndex < nPhi; ++phiIndex) {
      const double phi = 2 * std::numbers::pi * (phiIndex + 0.5) / nPhi;
      const BinPoint inner = binPointAt(innerLayer, innerBin, fraction, phi);
      const BinPoint outer = binPointAt(outerLayer, outerBin, fraction, phi);
      Vector3 delta = outer.position - inner.position;
      const double length = delta.norm();
      if (length <= 0) {
        continue;
      }
      if (delta.head<2>().norm() < minTiltToZ * length) {
        delta.x() += minTiltToZ * length;
      }
      const Vector3 direction = delta.normalized();
      // start past the inner layer's material, at most half way for close
      // layers, end past the outer one's
      const double startOffset =
          std::min(inner.reach / std::max(std::abs(direction.dot(inner.normal)),
                                          minCosToNormal),
                   0.5 * length);
      const double endOffset =
          outer.reach /
          std::max(std::abs(direction.dot(outer.normal)), minCosToNormal);
      const std::optional<double> material = materialBetween(
          propagator, gctx, inner.position + startOffset * direction,
          outer.position + endOffset * direction);
      if (!material.has_value()) {
        continue;
      }
      sum += *material;
      ++nLines;
    }
  }
  if (nLines == 0) {
    return std::nullopt;
  }
  return static_cast<float>(sum / nLines);
}

}  // namespace

std::vector<GbtsBinConnection> fillBinConnectionFieldAndMaterial(
    std::span<const GbtsBinConnection> connections,
    const GbtsGeometry& geometry, const MagneticFieldProvider* field,
    const MagneticFieldContext& fieldContext,
    const std::shared_ptr<const TrackingGeometry>& trackingGeometry,
    const GeometryContext& gctx) {
  const GbtsZ0Range& z0Range = geometry.z0Range();
  std::vector<GbtsBinConnection> filled;
  filled.reserve(connections.size());
  for (const GbtsBinConnection& connection : connections) {
    const GbtsLayer* inner = geometry.layerById(connection.dst.layer);
    const GbtsLayer* outer = geometry.layerById(connection.src.layer);
    // the bins of a side, all bins of its layer if it names none
    const auto binRange =
        [](const std::optional<std::uint32_t>& bin,
           const GbtsLayer& layer) -> std::pair<std::uint32_t, std::uint32_t> {
      if (bin.has_value()) {
        return {bin.value(), bin.value() + 1};
      }
      return {0, layer.binning().numBins};
    };
    if (inner == nullptr || outer == nullptr) {
      // left as it is: the geometry built from the table reports it
      filled.push_back(connection);
      continue;
    }
    const auto [firstInner, endInner] = binRange(connection.dst.bin, *inner);
    const auto [firstOuter, endOuter] = binRange(connection.src.bin, *outer);
    if (endInner > inner->binning().numBins ||
        endOuter > outer->binning().numBins) {
      filled.push_back(connection);
      continue;
    }
    const bool namesBothBins =
        connection.dst.bin.has_value() && connection.src.bin.has_value();
    // same order and compatibility check as the links the geometry builds
    for (std::uint32_t innerBin = firstInner; innerBin < endInner; ++innerBin) {
      for (std::uint32_t outerBin = firstOuter; outerBin < endOuter;
           ++outerBin) {
        if (!namesBothBins &&
            !inner->checkCompatibility(*outer, innerBin, outerBin, z0Range.min,
                                       z0Range.max)) {
          continue;
        }
        GbtsBinConnection& pair = filled.emplace_back(connection);
        pair.dst.bin = innerBin;
        pair.src.bin = outerBin;
        if (field != nullptr) {
          if (const auto value = binPairField(*inner, innerBin, *outer,
                                              outerBin, *field, fieldContext)) {
            pair.magneticField = *value;
          }
        }
        if (trackingGeometry != nullptr) {
          if (const auto value = binPairRadLen(
                  *inner, innerBin, *outer, outerBin, trackingGeometry, gctx)) {
            pair.radLen = *value;
          }
        }
      }
    }
  }
  return filled;
}

}  // namespace Acts::Experimental::detail
