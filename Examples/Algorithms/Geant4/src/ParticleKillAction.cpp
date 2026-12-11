// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "ActsExamples/Geant4/ParticleKillAction.hpp"

#include "Acts/Definitions/Units.hpp"
#include "ActsExamples/Geant4/AlgebraConverters.hpp"
#include "ActsExamples/Geant4/UnitConversion.hpp"
#include "ActsFatras/EventData/SimulationOutcome.hpp"

#include <ostream>
#include <stdexcept>
#include <utility>

#include <G4RunManager.hh>
#include <G4Step.hh>
#include <G4StepPoint.hh>
#include <G4Track.hh>
#include <G4UnitsTable.hh>
#include <G4VPhysicalVolume.hh>

namespace ActsExamples::Geant4 {

ParticleKillAction::ParticleKillAction(
    const Config& cfg, std::unique_ptr<const Acts::Logger> logger)
    : G4UserSteppingAction(), m_cfg(cfg), m_logger(std::move(logger)) {
  if (!m_cfg.eventContext) {
    throw std::invalid_argument("ParticleKillAction requires an event context");
  }
}

void ParticleKillAction::UserSteppingAction(const G4Step* stepPtr) {
  assert(stepPtr != nullptr);
  const G4Step& step = *stepPtr;

  assert(step.GetTrack() != nullptr);
  G4Track& track = *step.GetTrack();

  const double time = convertTimeToActs * track.GetGlobalTime();
  const bool isSecondary =
      track.GetDynamicParticle()->GetPrimaryParticle() == nullptr;

  const bool outOfVolume =
      m_cfg.volume &&
      !m_cfg.volume->inside(eventStore().geoContext,
                            convertPosition(track.GetPosition()));
  const bool outOfTime = time > m_cfg.maxTime;
  const bool invalidSecondary = m_cfg.secondaries && isSecondary;

  if (outOfVolume || outOfTime || invalidSecondary) {
    ACTS_DEBUG("Kill track with internal track ID "
               << track.GetTrackID() << " at "
               << convertPosition(track.GetPosition()) << " and global time "
               << time / Acts::UnitConstants::ns << "ns and isSecondary "
               << isSecondary);
    track.SetTrackStatus(G4TrackStatus::fStopAndKill);
  }

  // store the outcome of the particle
  // check if we have a particle assigned to track
  if (const auto trackIt = eventStore().trackIdMapping.find(track.GetTrackID());
      trackIt != eventStore().trackIdMapping.end()) {
    // set the outcome of the particle
    const SimBarcode particleId = trackIt->second;
    if (outOfVolume) {
      eventStore().particleOutcome[particleId] =
          ActsFatras::SimulationOutcome::KilledVolumeExit;
    } else if (outOfTime) {
      eventStore().particleOutcome[particleId] =
          ActsFatras::SimulationOutcome::KilledTime;
    } else if (invalidSecondary) {
      eventStore().particleOutcome[particleId] =
          ActsFatras::SimulationOutcome::KilledSecondaryParticle;
    } else if (track.GetTrackStatus() == G4TrackStatus::fStopAndKill) {
      eventStore().particleOutcome[particleId] =
          ActsFatras::SimulationOutcome::KilledInteraction;
    }
  }
}

}  // namespace ActsExamples::Geant4
