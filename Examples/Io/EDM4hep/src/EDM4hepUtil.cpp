// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "ActsExamples/Io/EDM4hep/EDM4hepUtil.hpp"

#include "Acts/Definitions/Common.hpp"
#include "Acts/Definitions/Units.hpp"
#include "Acts/EventData/MultiTrajectoryHelpers.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/MagneticField/ConstantBField.hpp"
#include "ActsExamples/Digitization/MeasurementCreation.hpp"
#include "ActsExamples/EventData/Index.hpp"
#include "ActsExamples/EventData/Measurement.hpp"
#include "ActsExamples/Validation/TrackClassification.hpp"
#include "ActsPlugins/DD4hep/DD4hepDetectorElement.hpp"
#include "ActsPlugins/EDM4hep/EDM4hepUtil.hpp"
#include <ActsPodioEdm/TrackerHitLocal.h>

#include <cstdint>

#include "edm4hep/TrackState.h"

using namespace Acts::UnitLiterals;

namespace ActsExamples {

SimParticle EDM4hepUtil::readParticle(const edm4hep::MCParticle& from,
                                      const MapParticleIdFrom& particleMapper) {
  SimBarcode particleId = particleMapper(from);

  SimParticle to(particleId, static_cast<Acts::PdgParticle>(from.getPDG()),
                 from.getCharge() * Acts::UnitConstants::e,
                 from.getMass() * Acts::UnitConstants::GeV);

  // TODO do we have that in EDM4hep?
  // particle.setProcess(static_cast<ActsFatras::ProcessType>(data.process));

  to.initialState().setPosition4(from.getVertex()[0] * Acts::UnitConstants::mm,
                                 from.getVertex()[1] * Acts::UnitConstants::mm,
                                 from.getVertex()[2] * Acts::UnitConstants::mm,
                                 from.getTime() * Acts::UnitConstants::ns);

  // Only used for direction; normalization/units do not matter
  Acts::Vector3 momentum = {from.getMomentum()[0], from.getMomentum()[1],
                            from.getMomentum()[2]};
  to.initialState().setDirection(momentum.normalized());

  to.initialState().setAbsoluteMomentum(momentum.norm() * 1_GeV);

  return to;
}

void EDM4hepUtil::writeParticle(const SimParticle& from,
                                edm4hep::MutableMCParticle to) {
  // TODO what about particleId?

  to.setPDG(from.pdg());
  to.setCharge(from.charge() / Acts::UnitConstants::e);
  to.setMass(from.mass() / Acts::UnitConstants::GeV);
  to.setVertex({from.position().x(), from.position().y(), from.position().z()});
  to.setMomentum({static_cast<float>(from.fourMomentum().x()),
                  static_cast<float>(from.fourMomentum().y()),
                  static_cast<float>(from.fourMomentum().z())});
  to.setMomentumAtEndpoint(
      {static_cast<float>(from.finalState().fourMomentum().x()),
       static_cast<float>(from.finalState().fourMomentum().y()),
       static_cast<float>(from.finalState().fourMomentum().z())});
}

ActsFatras::Hit EDM4hepUtil::readSimHit(const edm4hep::SimTrackerHit& from,
                                        const MapParticleIdFrom& particleMapper,
                                        const MapGeometryIdFrom& geometryMapper,
                                        std::uint32_t index) {
  auto particle = ActsPlugins::EDM4hepUtil::getParticle(from);
  SimBarcode particleId = particleMapper(particle);

  const auto mass = particle.getMass() * 1_GeV;
  const Acts::Vector3 momentum{
      from.getMomentum().x * 1_GeV,
      from.getMomentum().y * 1_GeV,
      from.getMomentum().z * 1_GeV,
  };
  const auto energy = std::hypot(momentum.norm(), mass);

  Acts::Vector4 pos4{
      from.getPosition().x * 1_mm,
      from.getPosition().y * 1_mm,
      from.getPosition().z * 1_mm,
      from.getTime() * 1_ns,
  };

  Acts::Vector4 mom4{
      momentum.x(),
      momentum.y(),
      momentum.z(),
      energy,
  };

  Acts::Vector4 delta4 = Acts::Vector4::Zero();
  delta4[Acts::eEnergy] = -from.getEDep() * Acts::UnitConstants::GeV;

  Acts::GeometryIdentifier geometryId = geometryMapper(from.getCellID());

  return ActsFatras::Hit(geometryId, particleId, pos4, mom4, mom4 + delta4,
                         index);
}

void EDM4hepUtil::writeSimHit(const ActsFatras::Hit& from,
                              edm4hep::MutableSimTrackerHit to,
                              const MapParticleIdTo& particleMapper,
                              const MapGeometryIdTo& geometryMapper) {
  const Acts::Vector4& globalPos4 = from.fourPosition();
  const Acts::Vector4& momentum4Before = from.momentum4Before();
  const auto delta4 = from.momentum4After() - momentum4Before;

  if (particleMapper) {
    ActsPlugins::EDM4hepUtil::setParticle(to,
                                          particleMapper(from.particleId()));
  }

  if (geometryMapper) {
    // TODO what about the digitization?
    to.setCellID(geometryMapper(from.geometryId()));
  }

  to.setTime(globalPos4[Acts::eTime] / Acts::UnitConstants::ns);

  to.setPosition({
      globalPos4[Acts::ePos0] / Acts::UnitConstants::mm,
      globalPos4[Acts::ePos1] / Acts::UnitConstants::mm,
      globalPos4[Acts::ePos2] / Acts::UnitConstants::mm,
  });

  to.setMomentum({
      static_cast<float>(momentum4Before[Acts::eMom0] /
                         Acts::UnitConstants::GeV),
      static_cast<float>(momentum4Before[Acts::eMom1] /
                         Acts::UnitConstants::GeV),
      static_cast<float>(momentum4Before[Acts::eMom2] /
                         Acts::UnitConstants::GeV),
  });

  to.setEDep(-delta4[Acts::eEnergy] / Acts::UnitConstants::GeV);
}

VariableBoundMeasurementProxy EDM4hepUtil::readMeasurement(
    MeasurementContainer& container, const edm4hep::TrackerHitPlane& from,
    const edm4hep::TrackerHit3DCollection* /*fromClusters*/,
    Cluster* /*toCluster*/, const MapGeometryIdFrom& geometryMapper) {
  // no need for digitization as we only want to identify the sensor
  Acts::GeometryIdentifier geometryId = geometryMapper(from.getCellID());

  auto pos = from.getPosition();
  auto cov = from.getCovMatrix();

  DigitizedParameters dParameters;

  dParameters.indices.push_back(Acts::eBoundLoc0);
  dParameters.values.push_back(pos.x);
  dParameters.variances.push_back(cov[0]);

  // TODO cut this out for 1D
  dParameters.indices.push_back(Acts::eBoundLoc1);
  dParameters.values.push_back(pos.y);
  dParameters.variances.push_back(cov[2]);

  dParameters.indices.push_back(Acts::eBoundTime);
  dParameters.values.push_back(pos.z);
  dParameters.variances.push_back(cov[5]);

  auto to = createMeasurement(container, geometryId, dParameters);

  // @TODO: Figure out if cell information is accessible

  return to;
}

void EDM4hepUtil::writeMeasurement(
    const Acts::GeometryContext& gctx,
    const ConstVariableBoundMeasurementProxy& from,
    ActsPodioEdm::MutableTrackerHitLocal& to, const Acts::Surface& surface) {
  long dim = from.size();

  const auto* placement = surface.surfacePlacement();
  if (placement == nullptr) {
    throw std::runtime_error("Surface placement not found");
  }
  const auto* dd4hepDetectorElement =
      dynamic_cast<const ActsPlugins::DD4hepDetectorElement*>(placement);
  if (dd4hepDetectorElement == nullptr) {
    throw std::runtime_error(
        "Surface placement is not a DD4hepDetectorElement");
  }

  std::uint64_t cellId = dd4hepDetectorElement->sourceElement().volumeID();

  ActsPlugins::EDM4hepUtil::writeMeasurement(
      gctx, {from.parameters().data(), dim},
      {from.covariance().data(), dim, dim}, from.subspaceHelper().indices(),
      cellId, surface, to);
}

VariableBoundMeasurementProxy EDM4hepUtil::readMeasurement(
    MeasurementContainer& container, const ActsPodioEdm::TrackerHitLocal& from,
    const MapGeometryIdFrom& geometryMapper) {
  auto data = ActsPlugins::EDM4hepUtil::readMeasurement(from);
  Acts::GeometryIdentifier geometryId = geometryMapper(data.cellId);

  const auto dim = data.indices.size();
  Acts::DynamicVector parameters(dim);
  Acts::DynamicMatrix covariance(dim, dim);
  for (std::size_t i = 0; i < dim; ++i) {
    parameters(i) = data.parameters(data.indices[i]);
    for (std::size_t j = 0; j < dim; ++j) {
      covariance(i, j) = data.covariance(data.indices[i], data.indices[j]);
    }
  }

  return container.emplaceMeasurement(static_cast<std::uint8_t>(dim),
                                      geometryId, data.indices, parameters,
                                      covariance);
}

void EDM4hepUtil::writeTrajectory(
    const Acts::GeometryContext& gctx, double Bz, const Trajectories& from,
    edm4hep::MutableTrack to, std::size_t fromIndex,
    const Acts::ParticleHypothesis& particleHypothesis,
    const MeasurementParticlesMap& measurementParticlesMap) {
  const auto& multiTrajectory = from.multiTrajectory();
  auto trajectoryState =
      Acts::MultiTrajectoryHelpers::trajectoryState(multiTrajectory, fromIndex);

  std::vector<ParticleHitCount> particleHitCount;
  identifyContributingParticles(measurementParticlesMap, from, fromIndex,
                                particleHitCount);
  // TODO use particles

  // TODO write track params
  // auto trackParameters = from.trackParameters(fromIndex);

  to.setChi2(trajectoryState.chi2Sum / trajectoryState.NDF);
  to.setNdf(trajectoryState.NDF);

  const Acts::ConstantBField magneticField{Acts::Vector3{0, 0, Bz}};
  auto fieldCache = magneticField.makeCache({});

  multiTrajectory.visitBackwards(fromIndex, [&](const auto& state) {
    // we only fill the track states with non-outlier measurement
    auto typeFlags = state.typeFlags();
    if (!typeFlags.isMeasurement()) {
      return true;
    }

    Acts::BoundTrackParameters parObj{state.referenceSurface().getSharedPtr(),
                                      state.parameters(), state.covariance(),
                                      particleHypothesis};

    to.addToTrackStates(ActsPlugins::EDM4hepUtil::writeTrackState(
        gctx, edm4hep::TrackState::AtOther, parObj, magneticField, fieldCache));

    return true;
  });
}

}  // namespace ActsExamples
