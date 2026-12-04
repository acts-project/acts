// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Seeding/GbtsBinPair.hpp"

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
#include <iterator>
#include <numbers>

namespace Acts::Experimental {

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

BinPoint binPointAt(const detail::GbtsLayer& layer, const std::uint32_t bin,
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

/// Set the field and the radiation lengths of a bin connection or a bin link
/// to the pair's, where the field or the material gives a value
template <typename target_t>
void fillFieldAndMaterial(
    const GbtsBinPair& pair, target_t& target,
    const MagneticFieldProvider* field,
    const MagneticFieldContext& fieldContext,
    const std::shared_ptr<const TrackingGeometry>& trackingGeometry,
    const GeometryContext& gctx) {
  if (field != nullptr) {
    if (const auto value = pair.field(*field, fieldContext)) {
      target.magneticField = *value;
    }
  }
  if (trackingGeometry != nullptr) {
    if (const auto value = pair.radLen(trackingGeometry, gctx)) {
      target.radLen = *value;
    }
  }
}

}  // namespace

GbtsBinPair::GbtsBinPair(const detail::GbtsLayer& innerLayer,
                         const std::uint32_t innerBin,
                         const detail::GbtsLayer& outerLayer,
                         const std::uint32_t outerBin)
    : m_innerLayer(&innerLayer),
      m_innerBin(innerBin),
      m_outerLayer(&outerLayer),
      m_outerBin(outerBin) {}

std::optional<GbtsBinPair> GbtsBinPair::fromConnection(
    const GbtsBinConnection& connection, const GbtsGeometry& geometry) {
  if (!connection.src.bin.has_value() || !connection.dst.bin.has_value()) {
    return std::nullopt;
  }
  const detail::GbtsLayer* inner = geometry.layerById(connection.dst.layer);
  const detail::GbtsLayer* outer = geometry.layerById(connection.src.layer);
  if (inner == nullptr || outer == nullptr) {
    return std::nullopt;
  }
  return GbtsBinPair(*inner, *connection.dst.bin, *outer, *connection.src.bin);
}

GbtsBinPair GbtsBinPair::fromLink(const GbtsGeometry& geometry,
                                  const std::uint32_t innerBin,
                                  const std::uint32_t outerBin) {
  // the layers hold consecutive ranges of global bins, in order
  const auto layerOf =
      [&](const std::uint32_t bin) -> const detail::GbtsLayer& {
    return *std::prev(std::ranges::upper_bound(
        geometry.m_layers, bin, {}, [](const detail::GbtsLayer& layer) {
          return layer.binning().firstBin;
        }));
  };
  const detail::GbtsLayer& inner = layerOf(innerBin);
  const detail::GbtsLayer& outer = layerOf(outerBin);
  return GbtsBinPair(inner, innerBin - inner.binning().firstBin, outer,
                     outerBin - outer.binning().firstBin);
}

std::optional<std::array<float, 2>> GbtsBinPair::field(
    const MagneticFieldProvider& field,
    const MagneticFieldContext& context) const {
  auto cache = field.makeCache(context);
  constexpr std::array<float, 5> fractions = {0.1f, 0.3f, 0.5f, 0.7f, 0.9f};
  constexpr std::uint32_t nPhi = 8;
  double bz = 0;
  double br = 0;
  std::uint32_t nSamples = 0;
  for (const float fraction : fractions) {
    const auto [innerR, innerZ] = m_innerLayer->binPoint(m_innerBin, fraction);
    const auto [outerR, outerZ] = m_outerLayer->binPoint(m_outerBin, fraction);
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

std::optional<float> GbtsBinPair::radLen(
    const std::shared_ptr<const TrackingGeometry>& trackingGeometry,
    const GeometryContext& gctx) const {
  const StraightLinePropagator propagator(StraightLineStepper{},
                                          Navigator({trackingGeometry}));
  constexpr std::array<float, 3> fractions = {0.25f, 0.5f, 0.75f};
  constexpr std::uint32_t nPhi = 8;
  double sum = 0;
  std::uint32_t nLines = 0;
  for (const float fraction : fractions) {
    for (std::uint32_t phiIndex = 0; phiIndex < nPhi; ++phiIndex) {
      const double phi = 2 * std::numbers::pi * (phiIndex + 0.5) / nPhi;
      const BinPoint inner =
          binPointAt(*m_innerLayer, m_innerBin, fraction, phi);
      const BinPoint outer =
          binPointAt(*m_outerLayer, m_outerBin, fraction, phi);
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

void fillBinConnectionFieldAndMaterial(
    std::span<GbtsBinConnection> connections, const GbtsGeometry& geometry,
    const MagneticFieldProvider* field,
    const MagneticFieldContext& fieldContext,
    const std::shared_ptr<const TrackingGeometry>& trackingGeometry,
    const GeometryContext& gctx) {
  for (GbtsBinConnection& connection : connections) {
    if (const auto pair = GbtsBinPair::fromConnection(connection, geometry)) {
      fillFieldAndMaterial(*pair, connection, field, fieldContext,
                           trackingGeometry, gctx);
    }
  }
}

void GbtsBinPair::fillLinkFieldAndMaterial(
    GbtsGeometry& geometry, const MagneticFieldProvider* field,
    const MagneticFieldContext& fieldContext,
    const std::shared_ptr<const TrackingGeometry>& trackingGeometry,
    const GeometryContext& gctx) {
  for (GbtsBinGroup& group : geometry.m_binGroups) {
    for (GbtsBinLink& link : group.links) {
      fillFieldAndMaterial(fromLink(geometry, group.bin, link.bin), link, field,
                           fieldContext, trackingGeometry, gctx);
    }
  }
}

}  // namespace Acts::Experimental
