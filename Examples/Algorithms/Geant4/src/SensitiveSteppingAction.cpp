// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "ActsExamples/Geant4/SensitiveSteppingAction.hpp"

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Geometry/GeometryIdentifier.hpp"
#include "Acts/Propagator/detail/SteppingLogger.hpp"
#include "Acts/Surfaces/Surface.hpp"
#include "ActsExamples/EventData/SimParticle.hpp"
#include "ActsExamples/Geant4/AlgebraConverters.hpp"
#include "ActsExamples/Geant4/EventStore.hpp"
#include "ActsExamples/Geant4/SensitiveSurfaceMapper.hpp"
#include "ActsExamples/Geant4/UnitConversion.hpp"
#include "ActsFatras/EventData/Barcode.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>

#include <G4RunManager.hh>
#include <G4Step.hh>
#include <G4StepPoint.hh>
#include <G4Track.hh>
#include <G4UnitsTable.hh>
#include <G4VPhysicalVolume.hh>
#include <G4VTouchable.hh>
#include <boost/describe.hpp>

BOOST_DESCRIBE_ENUM(G4StepStatus, fWorldBoundary, fGeomBoundary,
                    fAtRestDoItProc, fAlongStepDoItProc, fPostStepDoItProc,
                    fUserDefinedLimit, fExclusivelyForcedProc, fUndefined);

BOOST_DESCRIBE_ENUM(G4ProcessType, fNotDefined, fTransportation,
                    fElectromagnetic, fOptical, fHadronic, fPhotolepton_hadron,
                    fDecay, fGeneral, fParameterisation, fUserDefined,
                    fParallel, fPhonon, fUCN);

BOOST_DESCRIBE_ENUM(G4TrackStatus, fAlive, fStopButAlive, fStopAndKill,
                    fKillTrackAndSecondaries, fSuspend, fPostponeToNextEvent);

namespace ActsExamples::Geant4 {

namespace {

std::array<Acts::Vector4, 4u> kinematicsOfStep(const G4Step& step) {
  assert(step.GetPreStepPoint() != nullptr);
  assert(step.GetPostStepPoint() != nullptr);
  const G4StepPoint& preStepPoint = *step.GetPreStepPoint();
  const G4StepPoint& postStepPoint = *step.GetPostStepPoint();

  const Acts::Vector4 preStepPosition =
      convertPosition(preStepPoint.GetPosition(), preStepPoint.GetGlobalTime());

  const Acts::Vector4 preStepMomentum = convertMomentum(
      preStepPoint.GetMomentum(), preStepPoint.GetTotalEnergy());
  const Acts::Vector4 postStepPosition = convertPosition(
      postStepPoint.GetPosition(), postStepPoint.GetGlobalTime());

  const Acts::Vector4 postStepMomentum = convertMomentum(
      postStepPoint.GetMomentum(), postStepPoint.GetTotalEnergy());

  return {preStepPosition, preStepMomentum, postStepPosition, postStepMomentum};
}

ActsFatras::Hit hitFromStep(const G4Step& step, SimBarcode particleId,
                            Acts::GeometryIdentifier geoId,
                            std::int32_t index) {
  const auto [preStepPosition, preStepMomentum, postStepPosition,
              postStepMomentum] = kinematicsOfStep(step);

  return ActsFatras::Hit(geoId, particleId,
                         0.5 * (preStepPosition + postStepPosition),
                         preStepMomentum, postStepMomentum, index);
}

Acts::detail::Step stepFromG4Step(const G4Step& step) {
  Acts::detail::Step pStep;
  const auto [preStepPosition, preStepMomentum, postStepPosition,
              postStepMomentum] = kinematicsOfStep(step);

  pStep.navDir = Acts::Direction::Forward();
  pStep.position = 0.5 * (preStepPosition + postStepPosition).block<3, 1>(0, 0);
  pStep.momentum = 0.5 * (preStepMomentum + postStepMomentum).block<3, 1>(0, 0);
  pStep.nTotalTrials = 1;
  return pStep;
}

}  // namespace

SensitiveSteppingAction::SensitiveSteppingAction(
    const Config& cfg, std::unique_ptr<const Acts::Logger> logger)
    : G4UserSteppingAction(), m_cfg(cfg), m_logger(std::move(logger)) {
  if (!m_cfg.eventContext) {
    throw std::invalid_argument(
        "SensitiveSteppingAction requires an event context");
  }
}

void SensitiveSteppingAction::UserSteppingAction(const G4Step* stepPtr) {
  assert(stepPtr != nullptr);
  const G4Step& step = *stepPtr;

  // The particle after the step
  assert(step.GetTrack() != nullptr);
  const G4Track& track = *step.GetTrack();
  G4PrimaryParticle* primaryParticle =
      track.GetDynamicParticle()->GetPrimaryParticle();

  // Get PreStepPoint and PostStepPoint
  assert(step.GetPreStepPoint() != nullptr);
  assert(step.GetPostStepPoint() != nullptr);
  const G4StepPoint& preStepPoint = *step.GetPreStepPoint();
  const G4StepPoint& postStepPoint = *step.GetPostStepPoint();

  // Bail out if charged & configured to do so
  const double absCharge =
      std::abs(track.GetParticleDefinition()->GetPDGCharge());
  if (!m_cfg.charged && absCharge > 0.) {
    return;
  }

  // Bail out if neutral & configured to do so
  if (!m_cfg.neutral && absCharge == 0.) {
    return;
  }

  // Bail out if it is a primary & configured to be ignored
  if (!m_cfg.primary && primaryParticle != nullptr) {
    return;
  }

  // Bail out if it is a secondary & configured to be ignored
  if (!m_cfg.secondary && primaryParticle == nullptr) {
    return;
  }

  // Get the physical volume & check if it has the sensitive string name
  const G4VPhysicalVolume* volume = track.GetVolume();
  if (volume == nullptr) {
    throw std::runtime_error("No volume found, terminate simulation");
  }
  const std::string volumeName = volume->GetName();
  ACTS_VERBOSE("Check whether volume " << volumeName << " is sensitive");
  if (!m_cfg.stepLogging &&
      volumeName.find(SensitiveSurfaceMapper::mappingPrefix) ==
          std::string::npos) {
    return;
  }

  // The G4Touchable for the matching
  const G4VTouchable* touchable = track.GetTouchable();

  Acts::GeometryIdentifier geoId{};
  const Acts::Surface* surface = nullptr;

  // Find the range of candidate surfaces for the current position in the map
  const auto surfaceMap_itr = m_surfaceMapping.find(volume);
  if (surfaceMap_itr != m_surfaceMapping.end()) {
    const auto& surfacesToG4Vol = surfaceMap_itr->second;
    ACTS_VERBOSE("Found " << surfacesToG4Vol.size()
                          << " candidate surfaces for volume " << volumeName);
    const Acts::Vector3 volumePos =
        convertPosition(touchable->GetTranslation());
    const auto lookUp_itr = surfacesToG4Vol.find(volumePos);
    if (lookUp_itr == surfacesToG4Vol.end() && !m_cfg.stepLogging) {
      ACTS_ERROR("No candidate surfaces found for volume " << volumeName);
      return;
    }
    surface = lookUp_itr->second;
    geoId = surface->geometryId();
    ACTS_VERBOSE("Replica assignment successful -> to surface " << geoId);
  } else if (!m_cfg.stepLogging) {
    ACTS_ERROR("No candidate surfaces found for volume " << volumeName);
    return;
  }
  // This is not the case if we have a particle-ID collision
  if (!eventStore().trackIdMapping.contains(track.GetTrackID())) {
    return;
  }

  // Output is only strictly valid if step logging is not enabled
  const SimBarcode particleId =
      eventStore().trackIdMapping.at(track.GetTrackID());
  if (!m_cfg.stepLogging && surface != nullptr) {
    ACTS_VERBOSE("Step of " << particleId << " in sensitive volume " << geoId);
  } else if (m_cfg.stepLogging) {
    if (!eventStore().result.propagationRecords.contains(track.GetTrackID())) {
      // Create the propagation summary
      const double absMomentum =
          track.GetMomentum().mag() * convertEnergyToActs;

      PropagationSummary iSummary(Acts::BoundTrackParameters::createCurvilinear(
          convertPosition(track.GetVertexPosition(), 0.),
          convertDirection(track.GetVertexMomentumDirection()),
          absCharge / absMomentum, std::nullopt,
          Acts::ParticleHypothesis::pion()));

      eventStore().result.propagationRecords.insert(
          {track.GetTrackID(), iSummary});
    }
    PropagationSummary& pSummary =
        eventStore().result.propagationRecords.at(track.GetTrackID());

    // Increase the step counter
    pSummary.nSteps += 1;

    const double currentTrackLength =
        track.GetTrackLength() * convertLengthToActs;
    const double currentStepLength = currentTrackLength - pSummary.pathLength;
    pSummary.pathLength = currentTrackLength;

    // Create a new step for the step logging
    Acts::detail::Step pStep = stepFromG4Step(step);
    pStep.geoID = geoId;
    pStep.surface = surface != nullptr ? surface->getSharedPtr() : nullptr;
    // Check if last step was on same surface
    if (!pSummary.steps.empty() && pSummary.steps.back().geoID == geoId &&
        pSummary.steps.back().surface != nullptr) {
      auto& lastStep = pSummary.steps.back();
      lastStep.stepSize = Acts::ConstrainedStep(currentStepLength);
      lastStep.position = 0.5 * (pStep.position + lastStep.position);
      lastStep.momentum = 0.5 * (pStep.momentum + lastStep.momentum);
    } else {
      // Record the propagation state
      pStep.stepSize = Acts::ConstrainedStep(currentStepLength);
      pSummary.steps.emplace_back(std::move(pStep));
    }
    // You have nothing to do from here
    return;
  }

  // Set particle hit count to zero, so we have this entry in the map later
  if (!eventStore().particleHitCount.contains(particleId)) {
    eventStore().particleHitCount[particleId] = 0;
  }

  // Extract if we are at volume boundaries
  const bool preOnBoundary = preStepPoint.GetStepStatus() == fGeomBoundary;
  const bool postOnBoundary = postStepPoint.GetStepStatus() == fGeomBoundary ||
                              postStepPoint.GetStepStatus() == fWorldBoundary;
  const bool particleStopped = (postStepPoint.GetKineticEnergy() == 0.0);
  const bool particleDecayed =
      (postStepPoint.GetProcessDefinedStep()->GetProcessType() == fDecay);

  const auto print = [](auto s) {
    return boost::describe::enum_to_string(s, "unmatched");
  };

  ACTS_VERBOSE("status: pre="
               << print(preStepPoint.GetStepStatus())
               << ", post=" << print(postStepPoint.GetStepStatus())
               << ", post E_kin=" << std::boolalpha
               << postStepPoint.GetKineticEnergy() << ", process_type="
               << print(postStepPoint.GetProcessDefinedStep()->GetProcessType())
               << ", particle="
               << track.GetParticleDefinition()->GetParticleName()
               << ", process_name="
               << postStepPoint.GetProcessDefinedStep()->GetProcessName()
               << ", track status=" << print(track.GetTrackStatus()));

  // Case A: The step starts at the entry of the volume and ends at the exit.
  // Add hit to collection.
  if (preOnBoundary && postOnBoundary) {
    ACTS_VERBOSE("-> merge single step to hit");
    ++eventStore().particleHitCount[particleId];
    eventStore().result.hits.push_back(
        hitFromStep(step, particleId, geoId,
                    eventStore().particleHitCount.at(particleId) - 1));

    eventStore().result.numberGeantSteps += 1ul;
    eventStore().result.maxStepsForHit =
        std::max(eventStore().result.maxStepsForHit, 1ul);
    return;
  }

  // Case B: The step ends at the exit of the volume. Add hit to hit buffer, and
  // then combine hit buffer
  if (postOnBoundary || particleStopped || particleDecayed) {
    ACTS_VERBOSE("-> merge buffer to hit");
    auto& buffer = eventStore().hitBuffer;
    buffer.push_back(hitFromStep(step, particleId, geoId, -1));

    const Acts::Vector4 pos4 =
        0.5 * (buffer.front().fourPosition() + buffer.back().fourPosition());

    ++eventStore().particleHitCount[particleId];
    eventStore().result.hits.emplace_back(
        geoId, particleId, pos4, buffer.front().momentum4Before(),
        buffer.back().momentum4After(),
        eventStore().particleHitCount.at(particleId) - 1);

    assert(std::ranges::all_of(
        buffer, [&](const auto& h) { return h.geometryId() == geoId; }));
    assert(std::ranges::all_of(
        buffer, [&](const auto& h) { return h.particleId() == particleId; }));

    eventStore().result.numberGeantSteps += buffer.size();
    eventStore().result.maxStepsForHit =
        std::max(eventStore().result.maxStepsForHit, buffer.size());

    buffer.clear();
    return;
  }

  // Case C: The step doesn't end at the exit of the volume. Add the hit to the
  // hit buffer.
  if (!postOnBoundary) {
    // ACTS_VERBOSE("-> add hit to buffer");
    eventStore().hitBuffer.push_back(hitFromStep(step, particleId, geoId, -1));
    return;
  }

  assert(false && "should never reach this");
}

}  // namespace ActsExamples::Geant4
