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

#include <cmath>
#include <cstddef>
#include <memory>
#include <optional>
#include <stdexcept>
#include <utility>

namespace Acts::Experimental {

GbtsTrackingFilter::GbtsTrackingFilter(
    const Config& config, const std::shared_ptr<const GbtsGeometry>& geometry,
    const float minPt, std::unique_ptr<const Logger> logger)
    : m_cfg(config),
      m_geometry(geometry),
      m_filter(
          {.sigmaTransverse = config.sigmaTransverse,
           .sigmaLongitudinal = config.sigmaLongitudinal,
           .sigmaTransverseStrip = config.sigmaTransverseStrip,
           .maxQOverPt = 1 / (minPt * config.minPtFraction),
           .initialVarianceTransverse = config.initialVarianceTransverse,
           .initialVarianceLongitudinal = config.initialVarianceLongitudinal}),
      m_logger(std::move(logger)) {}

namespace {

/// Node as the space point Kalman filter reads it
SpacePointKalmanFilterInput input(const GbtsGeometry& geometry,
                                  const detail::GbtsNodeView& nodeView,
                                  const SpacePointIndex index) {
  const detail::GbtsNodeProxy node = nodeView[index];
  const GbtsLayerType layerType = geometry.layerDescription(node.layer()).type;
  if (layerType != GbtsLayerType::Barrel &&
      layerType != GbtsLayerType::Endcap) {
    throw std::runtime_error("invalid layer type");
  }
  const auto* strip = nodeView.strip(index);
  return {.x = node.x(),
          .y = node.y(),
          .z = node.z(),
          .r = node.r(),
          .measuresR = layerType == GbtsLayerType::Endcap,
          .stripHalfVector = strip != nullptr
                                 ? std::optional(strip->outerHalfVector)
                                 : std::nullopt};
}

}  // namespace

detail::GbtsEdgeState GbtsTrackingFilter::initialize(
    const detail::GbtsNodeView& nodeView, const GbtsEdge& edge) const {
  // from the outer node of the head edge, inwards
  return {.score = 0,
          .filter = m_filter.initialize(input(*m_geometry, nodeView, edge.n2),
                                        input(*m_geometry, nodeView, edge.n1))};
}

bool GbtsTrackingFilter::update(const detail::GbtsNodeView& nodeView,
                                const GbtsEdge& edge,
                                detail::GbtsEdgeState& state) const {
  const SpacePointKalmanFilterInput innerNode =
      input(*m_geometry, nodeView, edge.n1);
  return updateImpl<false>(edge, innerNode, state, nullptr);
}

bool GbtsTrackingFilter::update(const detail::GbtsNodeView& nodeView,
                                const GbtsEdge& edge,
                                detail::GbtsEdgeState& state,
                                detail::GbtsCutFailure& failure) const {
  const SpacePointKalmanFilterInput innerNode =
      input(*m_geometry, nodeView, edge.n1);
  return updateImpl<true>(edge, innerNode, state, &failure);
}

std::optional<SpacePointKalmanFilter::State> GbtsTrackingFilter::refitChain(
    const detail::GbtsNodeView& nodeView,
    const std::vector<GbtsEdge>& edgeStorage,
    const std::vector<std::uint32_t>& chain,
    std::vector<SpacePointKalmanFilterInput>& nodes,
    const SpacePointKalmanFilter::State& fit, const bool calibrateStrips,
    const float maxStripLengthFraction) const {
  // nodes of the chain, the outer node of the head edge first
  nodes.resize(chain.size() + 1);

  // the fit carried back along its circle to the outer node of the head edge,
  // without scattering
  SpacePointKalmanFilter::State carried = fit;
  // a strip node where the fit, carried back to it, crosses its stereo pair
  const auto calibrate = [&](const SpacePointIndex index,
                             SpacePointKalmanFilterInput& node) {
    const auto* strip = nodeView.strip(index);
    if (calibrateStrips && strip != nullptr) {
      node = m_filter.calibrateStrip(carried, node, *strip,
                                     maxStripLengthFraction);
    }
  };
  nodes.back() = input(*m_geometry, nodeView, edgeStorage[chain.back()].n1);
  for (std::size_t k = chain.size(); k-- > 0;) {
    const GbtsEdge& edge = edgeStorage[chain[k]];
    calibrate(edge.n1, nodes[k + 1]);
    nodes[k] = input(*m_geometry, nodeView, edge.n2);
    const GbtsBinLink& link = m_geometry->binLink(edge.linkIndex);
    const auto back = m_filter.predict(carried, nodes[k],
                                       {.bz = link.magneticField[0],
                                        .br = link.magneticField[1],
                                        .radLen = 0});
    if (!back.ok()) {
      return std::nullopt;
    }
    carried = back->state;
  }
  calibrate(edgeStorage[chain.front()].n2, nodes.front());

  // a new fit from there, with the direction and q/pT of the first fit
  detail::GbtsEdgeState refitState{
      .score = 0, .filter = m_filter.initializeState(carried, nodes.front())};
  for (std::size_t k = 0; k < chain.size(); ++k) {
    if (!updateImpl<false>(edgeStorage[chain[k]], nodes[k + 1], refitState,
                           nullptr)) {
      return std::nullopt;
    }
  }
  return refitState.filter;
}

template <bool doProfile>
bool GbtsTrackingFilter::updateImpl(
    const GbtsEdge& edge, const SpacePointKalmanFilterInput& innerNode,
    detail::GbtsEdgeState& state, detail::GbtsCutFailure* failure) const {
  // step to the inner node, chi2 cuts and score, Kalman update, then the q/pT
  // and z0 cuts
  const GbtsBinLink& link = m_geometry->binLink(edge.linkIndex);
  const auto prediction = m_filter.predict(state.filter, innerNode,
                                           {.bz = link.magneticField[0],
                                            .br = link.magneticField[1],
                                            .radLen = link.radLen});
  if (!prediction.ok()) {
    if constexpr (doProfile) {
      *failure = {detail::GbtsCut::Filter::TurnedPastHeadFrame,
                  std::abs(prediction.error().sinPhi), 1.f};
    }
    return false;
  }

  const float chi2Y = prediction->chi2Transverse();
  const float chi2Z = prediction->chi2Longitudinal();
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

  SpacePointKalmanFilter::State& fs = state.filter;
  fs = m_filter.apply(*prediction);
  const float maxQOverPt = m_filter.config().maxQOverPt;
  if (std::abs(fs.transverse[1]) >= 1 ||
      std::abs(fs.transverse[2]) > maxQOverPt) {
    if constexpr (doProfile) {
      if (std::abs(fs.transverse[1]) >= 1) {
        *failure = {detail::GbtsCut::Filter::TurnedPastHeadFrame,
                    std::abs(fs.transverse[1]), 1.f};
      } else {
        *failure = {detail::GbtsCut::Filter::QOverPt,
                    std::abs(fs.transverse[2]), maxQOverPt};
      }
    }
    return false;
  }

  // z - r * cot(theta)
  const float z0 = fs.longitudinal[0] - fs.radius * fs.longitudinal[1];
  const GbtsZ0Range& z0Range = m_geometry->z0Range();
  if (z0 < z0Range.min || z0 > z0Range.max) {
    if constexpr (doProfile) {
      *failure = {detail::GbtsCut::Filter::Z0, z0,
                  z0 < z0Range.min ? z0Range.min : z0Range.max};
    }
    return false;
  }
  return true;
}

}  // namespace Acts::Experimental
