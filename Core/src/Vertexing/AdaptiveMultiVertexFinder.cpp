// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Vertexing/AdaptiveMultiVertexFinder.hpp"

#include "Acts/Utilities/AlgebraHelpers.hpp"
#include "Acts/Vertexing/IVertexFinder.hpp"
#include "Acts/Vertexing/VertexingError.hpp"
#include "Acts/Vertexing/detail/VertexSeederCompatibility.hpp"

#include <algorithm>

#include "VertexingOptionsCompatibility.hpp"

namespace Acts {

bool AdaptiveMultiVertexFinder::usesLegacySeedPrior(
    const VertexingOptions& options) const {
  ACTS_PUSH_IGNORE_DEPRECATED()
  return options.useConstraintInFit && m_cfg.useSeedConstraint;
  ACTS_POP_IGNORE_DEPRECATED()
}

Result<std::vector<Vertex>> AdaptiveMultiVertexFinder::find(
    const std::vector<InputTrack>& allTracks,
    const VertexingOptions& vertexingOptions,
    IVertexFinder::State& anyState) const {
  const bool legacySeedPrior = usesLegacySeedPrior(vertexingOptions);
  const bool seedPrior = m_cfg.useSeedPrior || legacySeedPrior;
  const auto externalPrior =
      legacySeedPrior ? vertexingOptions.fitConstraint
                      : detail::externalFitConstraint(vertexingOptions);
  if (seedPrior && externalPrior) {
    ACTS_ERROR(
        "A seed-derived prior cannot be combined with an external fit "
        "constraint");
    return VertexingError::InvalidInput;
  }
  const auto hasPriorCovariance = [this](const Vertex& prior) {
    return m_cfg.vertexFitter.usesTime()
               ? prior.fullCovariance().fullPivLu().isInvertible()
               : prior.covariance().fullPivLu().isInvertible();
  };
  if (externalPrior && !hasPriorCovariance(*externalPrior)) {
    ACTS_ERROR("The external fit constraint covariance must be invertible");
    return VertexingError::InvalidInput;
  }

  if (allTracks.empty()) {
    ACTS_ERROR("Empty track collection handed to find method");
    return VertexingError::EmptyInput;
  }

  State& state = anyState.template as<State>();
  IVertexFinder::State& seedFinderState = state.seedFinderState;
  VertexFitProblem fitProblem;
  VertexFitter::Cache fitCache(*m_cfg.bField, vertexingOptions.magFieldContext);

  const std::vector<InputTrack>& origTracks = allTracks;
  std::vector<InputTrack> seedTracks = allTracks;
  std::vector<std::unique_ptr<Vertex>> allVertices;
  std::vector<Vertex*> allVerticesPtr;
  std::vector<Vertex*> newVerticesPtr;

  int iteration = 0;
  std::vector<InputTrack> removedSeedTracks;
  while (!seedTracks.empty() && iteration < m_cfg.maxIterations &&
         (m_cfg.addSingleTrackVertices || seedTracks.size() >= 2)) {
    // Retrieve seed vertex from all remaining seedTracks
    auto seedResult = doSeeding(seedTracks, vertexingOptions, seedFinderState,
                                removedSeedTracks);
    if (!seedResult.ok()) {
      return seedResult.error();
    }
    auto& seedVector = *seedResult;
    ACTS_DEBUG("Found " << seedVector.size() << " seeds");

    if (seedVector.empty()) {
      ACTS_DEBUG(
          "No seed found anymore. Break and stop primary vertex finding.");
      break;
    }

    newVerticesPtr.clear();
    for (const auto& seedVertex : seedVector) {
      allVertices.push_back(std::make_unique<Vertex>(seedVertex));
      allVerticesPtr.push_back(allVertices.back().get());
      newVerticesPtr.push_back(allVertices.back().get());
    }

    // Clear the seed track collection that has been removed in last iteration
    // now after seed finding is done
    removedSeedTracks.clear();

    // Tracks that are used for searching compatible tracks near a vertex
    // candidate
    std::vector<InputTrack> searchTracks;
    if (m_cfg.doRealMultiVertex) {
      searchTracks = origTracks;
    } else {
      searchTracks = seedTracks;
    }

    bool preparationFailed = false;
    for (Vertex* vtxPtr : newVerticesPtr) {
      if (seedPrior && !hasPriorCovariance(*vtxPtr)) {
        return VertexingError::InvalidInput;
      }
      Vertex currentConstraint =
          externalPrior.value_or(vertexingOptions.seedingReference());
      setConstraintAfterSeeding(currentConstraint, seedPrior,
                                externalPrior.has_value(), *vtxPtr);
      auto prepResult = canPrepareVertexForFit(searchTracks, seedTracks,
                                               *vtxPtr, currentConstraint,
                                               fitProblem, vertexingOptions);
      if (!prepResult.ok()) {
        return prepResult.error();
      }
      if (!(*prepResult)) {
        preparationFailed = true;
        break;
      }
      // Update fitter state with all vertices
      fitProblem.addVertexToMultiMap(*vtxPtr);
    }
    if (preparationFailed) {
      ACTS_DEBUG("Could not prepare for fit. Discarding the vertex candidate.");
      allVertices.erase(allVertices.end() - newVerticesPtr.size(),
                        allVertices.end());
      allVerticesPtr.erase(allVerticesPtr.end() - newVerticesPtr.size(),
                           allVerticesPtr.end());
      if (m_cfg.doNotBreakWhileSeeding) {
        continue;
      } else {
        break;
      }
    }

    // Perform the fit
    auto fitResult = m_cfg.vertexFitter.addVtxToFit(
        fitProblem, newVerticesPtr, vertexingOptions.geoContext,
        vertexingOptions.magFieldContext, fitCache);
    if (!fitResult.ok()) {
      return fitResult.error();
    }

    for (Vertex* newVertexPtr : newVerticesPtr) {
      Vertex& vtxCandidate = *newVertexPtr;

      ACTS_DEBUG("Position of vertex candidate after the fit: "
                 << vtxCandidate.fullPosition().transpose());
      // Check if vertex is good vertex
      auto [nCompatibleTracks, isGoodVertex] = checkVertexAndCompatibleTracks(
          vtxCandidate, seedTracks, fitProblem,
          externalPrior.has_value() || seedPrior);

      ACTS_DEBUG("Vertex is good vertex: " << isGoodVertex);
      if (nCompatibleTracks > 0) {
        removeCompatibleTracksFromSeedTracks(vtxCandidate, seedTracks,
                                             fitProblem, removedSeedTracks);
      } else {
        auto removedIncompatibleTrack = removeTrackIfIncompatible(
            vtxCandidate, seedTracks, fitProblem, removedSeedTracks,
            vertexingOptions.geoContext);
        if (!removedIncompatibleTrack.ok()) {
          return removedIncompatibleTrack.error();
        }
      }
      auto keepNewVertexResult =
          keepNewVertex(vtxCandidate, allVerticesPtr, fitProblem);
      if (!keepNewVertexResult.ok()) {
        return keepNewVertexResult.error();
      }
      bool keepVertex = isGoodVertex && *keepNewVertexResult;
      ACTS_DEBUG("New vertex will be saved: " << keepVertex);

      // Delete vertex from allVertices list again if it's not kept
      if (!keepVertex) {
        auto deleteVertexResult =
            deleteLastVertex(vtxCandidate, allVertices, allVerticesPtr,
                             fitProblem, vertexingOptions, fitCache);
        if (!deleteVertexResult.ok()) {
          return deleteVertexResult.error();
        }
      }
    }

    iteration++;
  }  // end while loop

  return getVertexOutputList(allVerticesPtr, fitProblem);
}

Result<std::vector<Vertex>> AdaptiveMultiVertexFinder::doSeeding(
    const std::vector<InputTrack>& trackVector,
    const VertexingOptions& vertexingOptions,
    IVertexFinder::State& seedFinderState,
    const std::vector<InputTrack>& removedSeedTracks) const {
  m_cfg.seedFinder->setTracksToRemove(seedFinderState, removedSeedTracks);

  // Run seed finder
  return m_seeder != nullptr
             ? m_seeder
                   ->seed(trackVector, detail::seedingOptions(vertexingOptions),
                          seedFinderState)
                   .transform(detail::seedVertices)
             : m_cfg.seedFinder->find(
                   trackVector, detail::legacySeedingOptions(vertexingOptions),
                   seedFinderState);
}

void AdaptiveMultiVertexFinder::setConstraintAfterSeeding(
    Vertex& currentConstraint, bool seedPrior, bool externalPrior,
    Vertex& seedVertex) const {
  if (seedPrior) {
    currentConstraint.setFullPosition(seedVertex.fullPosition());
    currentConstraint.setFullCovariance(seedVertex.fullCovariance());
  } else if (externalPrior) {
    // Keep the external prior unchanged and initialize the seed uncertainty
    // from it, independently of the reference used to find the seed.
    seedVertex.setFullCovariance(currentConstraint.fullCovariance());
  } else {
    currentConstraint.setFullPosition(seedVertex.fullPosition());
    currentConstraint.setFullCovariance(m_cfg.initialVariances.asDiagonal());
    currentConstraint.setFitQuality(m_cfg.defaultConstrFitQuality);
  }
}

Result<double> AdaptiveMultiVertexFinder::getIPSignificance(
    const InputTrack& track, const Vertex& vtx,
    const VertexingOptions& vertexingOptions) const {
  // TODO: In original implementation the covariance of the given vertex is set
  // to zero. I did the same here now, but consider removing this and just
  // passing the vtx object to the estimator without changing its covariance.
  // After all, the vertex seed does have a non-zero convariance in general and
  // it probably should be used.
  Vertex newVtx = vtx;
  if (!m_cfg.useVertexCovForIPEstimation) {
    newVtx.setFullCovariance(SquareMatrix4::Zero());
  }

  auto estRes = m_cfg.ipEstimator.getImpactParameters(
      m_cfg.extractParameters(track), newVtx, vertexingOptions.geoContext,
      vertexingOptions.magFieldContext, m_cfg.useTime);
  if (!estRes.ok()) {
    return estRes.error();
  }

  ImpactParametersAndSigma ipas = *estRes;

  // TODO: throw error when encountering negative standard deviations
  double chi2Time = 0;
  if (m_cfg.useTime) {
    if (ipas.sigmaDeltaT.value() > 0) {
      chi2Time = std::pow(ipas.deltaT.value() / ipas.sigmaDeltaT.value(), 2);
    }
  }

  double significance = 0.;
  if (ipas.sigmaD0 > 0 && ipas.sigmaZ0 > 0) {
    significance = std::sqrt(std::pow(ipas.d0 / ipas.sigmaD0, 2) +
                             std::pow(ipas.z0 / ipas.sigmaZ0, 2) + chi2Time);
  }

  return significance;
}

Result<void> AdaptiveMultiVertexFinder::addCompatibleTracksToVertex(
    const std::vector<InputTrack>& tracks, Vertex& vtx,
    VertexFitProblem& fitProblem,
    const VertexingOptions& vertexingOptions) const {
  for (const auto& trk : tracks) {
    auto params = m_cfg.extractParameters(trk);
    auto pos = params.position(vertexingOptions.geoContext);
    // If track is too far away from vertex, do not consider checking the IP
    // significance
    if (m_cfg.tracksMaxZinterval < std::abs(pos[eZ] - vtx.position()[eZ])) {
      continue;
    }
    auto sigRes = getIPSignificance(trk, vtx, vertexingOptions);
    if (!sigRes.ok()) {
      return sigRes.error();
    }
    double ipSig = *sigRes;
    if (ipSig < m_cfg.tracksMaxSignificance) {
      // Create TrackAtVertex objects, unique for each (track, vertex) pair
      fitProblem.tracksAtVertices.emplace(std::make_pair(trk, &vtx),
                                          TrackAtVertex(params, trk));

      // Add the original track parameters to the list for vtx
      fitProblem.candidates[&vtx].trackLinks.push_back(trk);
    }
  }
  return {};
}

Result<bool> AdaptiveMultiVertexFinder::canRecoverFromNoCompatibleTracks(
    const std::vector<InputTrack>& allTracks,
    const std::vector<InputTrack>& seedTracks, Vertex& vtx,
    const Vertex& currentConstraint, VertexFitProblem& fitProblem,
    const VertexingOptions& vertexingOptions) const {
  // Recover from cases where no compatible tracks to vertex
  // candidate were found
  // TODO: This is for now how it's done in athena... this look a bit
  // nasty to me
  if (fitProblem.candidates[&vtx].trackLinks.empty()) {
    // Find nearest track to vertex candidate
    double smallestDeltaZ = std::numeric_limits<double>::max();
    double newZ = 0;
    bool nearTrackFound = false;
    for (const auto& trk : seedTracks) {
      auto pos =
          m_cfg.extractParameters(trk).position(vertexingOptions.geoContext);
      auto zDistance = std::abs(pos[eZ] - vtx.position()[eZ]);
      if (zDistance < smallestDeltaZ) {
        smallestDeltaZ = zDistance;
        nearTrackFound = true;
        newZ = pos[eZ];
      }
    }
    if (nearTrackFound) {
      vtx.setFullPosition(Vector4(0., 0., newZ, 0.));

      // Update vertex info for current vertex
      fitProblem.candidates[&vtx] =
          VertexFitCandidate(currentConstraint, vtx.fullPosition());

      // Try to add compatible track with adapted vertex position
      auto res = addCompatibleTracksToVertex(allTracks, vtx, fitProblem,
                                             vertexingOptions);
      if (!res.ok()) {
        return Result<bool>::failure(res.error());
      }

      if (fitProblem.candidates[&vtx].trackLinks.empty()) {
        ACTS_DEBUG(
            "No tracks near seed were found, while at least one was "
            "expected. Break.");
        return Result<bool>::success(false);
      }

    } else {
      ACTS_DEBUG("No nearest track to seed found. Break.");
      return Result<bool>::success(false);
    }
  }

  return Result<bool>::success(true);
}

Result<bool> AdaptiveMultiVertexFinder::canPrepareVertexForFit(
    const std::vector<InputTrack>& allTracks,
    const std::vector<InputTrack>& seedTracks, Vertex& vtx,
    const Vertex& currentConstraint, VertexFitProblem& fitProblem,
    const VertexingOptions& vertexingOptions) const {
  // Add vertex info to fitter state
  fitProblem.candidates[&vtx] =
      VertexFitCandidate(currentConstraint, vtx.fullPosition());

  return addCompatibleTracksToVertex(allTracks, vtx, fitProblem,
                                     vertexingOptions)
      .andThen([&] {
        return canRecoverFromNoCompatibleTracks(allTracks, seedTracks, vtx,
                                                currentConstraint, fitProblem,
                                                vertexingOptions);
      });
}

std::pair<int, bool> AdaptiveMultiVertexFinder::checkVertexAndCompatibleTracks(
    Vertex& vtx, const std::vector<InputTrack>& seedTracks,
    VertexFitProblem& fitProblem, bool useVertexConstraintInFit) const {
  bool isGoodVertex = false;
  int nCompatibleTracks = 0;
  for (const auto& trk : fitProblem.candidates[&vtx].trackLinks) {
    const auto& trkAtVtx =
        fitProblem.tracksAtVertices.at(std::make_pair(trk, &vtx));
    if ((trkAtVtx.vertexCompatibility < m_cfg.maxVertexChi2 &&
         m_cfg.useFastCompatibility) ||
        (trkAtVtx.trackWeight > m_cfg.minWeight &&
         trkAtVtx.chi2Track < m_cfg.maxVertexChi2 &&
         !m_cfg.useFastCompatibility)) {
      // TODO: Understand why looking for compatible tracks only in seed tracks
      // and not also in all tracks
      if (rangeContainsValue(seedTracks, trk)) {
        nCompatibleTracks++;
        ACTS_DEBUG("Compatible track found.");

        if (m_cfg.addSingleTrackVertices && useVertexConstraintInFit) {
          isGoodVertex = true;
          break;
        }
        if (nCompatibleTracks > 1) {
          isGoodVertex = true;
          break;
        }
      }
    }
  }  // end loop over all tracks at vertex

  return {nCompatibleTracks, isGoodVertex};
}

void AdaptiveMultiVertexFinder::removeCompatibleTracksFromSeedTracks(
    Vertex& vtx, std::vector<InputTrack>& seedTracks,
    VertexFitProblem& fitProblem,
    std::vector<InputTrack>& removedSeedTracks) const {
  for (const auto& trk : fitProblem.candidates[&vtx].trackLinks) {
    const auto& trkAtVtx =
        fitProblem.tracksAtVertices.at(std::make_pair(trk, &vtx));
    if ((trkAtVtx.vertexCompatibility < m_cfg.maxVertexChi2 &&
         m_cfg.useFastCompatibility) ||
        (trkAtVtx.trackWeight > m_cfg.minWeight &&
         trkAtVtx.chi2Track < m_cfg.maxVertexChi2 &&
         !m_cfg.useFastCompatibility)) {
      // Find and remove track from seedTracks
      auto foundSeedIter = std::ranges::find(seedTracks, trk);
      if (foundSeedIter != seedTracks.end()) {
        seedTracks.erase(foundSeedIter);
        removedSeedTracks.push_back(trk);
      }
    }
  }
}

Result<void> AdaptiveMultiVertexFinder::removeTrackIfIncompatible(
    Vertex& vtx, std::vector<InputTrack>& seedTracks,
    VertexFitProblem& fitProblem, std::vector<InputTrack>& removedSeedTracks,
    const GeometryContext& geoCtx) const {
  // Try to find the track with highest compatibility
  double maxCompatibility = 0;

  auto maxCompSeedIt = seedTracks.end();
  std::optional<InputTrack> removedTrack = std::nullopt;
  for (const auto& trk : fitProblem.candidates[&vtx].trackLinks) {
    const auto& trkAtVtx =
        fitProblem.tracksAtVertices.at(std::make_pair(trk, &vtx));
    double compatibility = trkAtVtx.vertexCompatibility;
    if (compatibility > maxCompatibility) {
      // Try to find track in seed tracks
      auto foundSeedIter = std::ranges::find(seedTracks, trk);
      if (foundSeedIter != seedTracks.end()) {
        maxCompatibility = compatibility;
        maxCompSeedIt = foundSeedIter;
        removedTrack = trk;
      }
    }
  }
  if (maxCompSeedIt != seedTracks.end()) {
    // Remove track with highest compatibility from seed tracks
    seedTracks.erase(maxCompSeedIt);
    removedSeedTracks.push_back(removedTrack.value());
  } else {
    // Could not find any seed with compatibility > 0, use alternative
    // method to remove a track from seed tracks: Closest track in z to
    // vtx candidate
    double smallestDeltaZ = std::numeric_limits<double>::max();
    auto smallestDzSeedIter = seedTracks.end();
    for (unsigned int i = 0; i < seedTracks.size(); i++) {
      auto pos = m_cfg.extractParameters(seedTracks[i]).position(geoCtx);
      double zDistance = std::abs(pos[eZ] - vtx.position()[eZ]);
      if (zDistance < smallestDeltaZ) {
        smallestDeltaZ = zDistance;
        smallestDzSeedIter = seedTracks.begin() + i;
        removedTrack = seedTracks[i];
      }
    }
    if (smallestDzSeedIter != seedTracks.end()) {
      seedTracks.erase(smallestDzSeedIter);
      removedSeedTracks.push_back(removedTrack.value());
    } else {
      ACTS_ERROR("No track found to remove. Stop vertex finding now.");
      return Result<void>::failure(VertexingError::CouldNotRemoveTrack);
    }
  }
  return {};
}

Result<bool> AdaptiveMultiVertexFinder::keepNewVertex(
    Vertex& vtx, const std::vector<Vertex*>& allVertices,
    VertexFitProblem& fitProblem) const {
  double contamination = 0.;
  double contaminationNum = 0;
  double contaminationDeNom = 0;
  for (const auto& trk : fitProblem.candidates[&vtx].trackLinks) {
    const auto& trkAtVtx =
        fitProblem.tracksAtVertices.at(std::make_pair(trk, &vtx));
    double trackWeight = trkAtVtx.trackWeight;
    contaminationNum += trackWeight * (1. - trackWeight);
    // MARK: fpeMaskBegin(FLTUND, 1, #2590)
    contaminationDeNom += trackWeight * trackWeight;
    // MARK: fpeMaskEnd(FLTUND)
  }
  if (contaminationDeNom != 0) {
    contamination = contaminationNum / contaminationDeNom;
  }
  if (contamination > m_cfg.maximumVertexContamination) {
    return Result<bool>::success(false);
  }

  auto isMergedVertexResult = isMergedVertex(vtx, allVertices);
  if (!isMergedVertexResult.ok()) {
    return Result<bool>::failure(isMergedVertexResult.error());
  }

  if (*isMergedVertexResult) {
    return Result<bool>::success(false);
  }

  return Result<bool>::success(true);
}

Result<bool> AdaptiveMultiVertexFinder::isMergedVertex(
    const Vertex& vtx, const std::vector<Vertex*>& allVertices) const {
  const Vector4& candidatePos = vtx.fullPosition();
  const SquareMatrix4& candidateCov = vtx.fullCovariance();

  for (const auto otherVtx : allVertices) {
    if (&vtx == otherVtx) {
      continue;
    }
    const Vector4& otherPos = otherVtx->fullPosition();
    const SquareMatrix4& otherCov = otherVtx->fullCovariance();

    double significance = 0;
    if (!m_cfg.doFullSplitting) {
      if (m_cfg.useTime) {
        const Vector2 deltaZT = otherPos.tail<2>() - candidatePos.tail<2>();
        SquareMatrix2 sumCovZT = candidateCov.bottomRightCorner<2, 2>() +
                                 otherCov.bottomRightCorner<2, 2>();
        auto sumCovZTInverse = safeInverse(sumCovZT);
        if (!sumCovZTInverse) {
          ACTS_ERROR("Vertex z-t covariance matrix is singular.");
          ACTS_ERROR("sumCovZT:\n" << sumCovZT);
          return Result<bool>::failure(VertexingError::SingularMatrix);
        }
        significance = std::sqrt(deltaZT.dot(*sumCovZTInverse * deltaZT));
      } else {
        const double deltaZPos = otherPos[eZ] - candidatePos[eZ];
        const double sumVarZ = otherCov(eZ, eZ) + candidateCov(eZ, eZ);
        if (sumVarZ <= 0) {
          ACTS_ERROR("Variance of the vertex's z-coordinate is not positive.");
          ACTS_ERROR("sumVarZ:\n" << sumVarZ);
          return Result<bool>::failure(VertexingError::SingularMatrix);
        }
        // Use only z significance
        significance = std::abs(deltaZPos) / std::sqrt(sumVarZ);
      }
    } else {
      if (m_cfg.useTime) {
        // Use 4D information for significance
        const Vector4 deltaPos = otherPos - candidatePos;
        SquareMatrix4 sumCov = candidateCov + otherCov;
        auto sumCovInverse = safeInverse(sumCov);
        if (!sumCovInverse) {
          ACTS_ERROR("Vertex 4D covariance matrix is singular.");
          ACTS_ERROR("sumCov:\n" << sumCov);
          return Result<bool>::failure(VertexingError::SingularMatrix);
        }
        significance = std::sqrt(deltaPos.dot(*sumCovInverse * deltaPos));
      } else {
        // Use 3D information for significance
        const Vector3 deltaPos = otherPos.head<3>() - candidatePos.head<3>();
        SquareMatrix3 sumCov =
            candidateCov.topLeftCorner<3, 3>() + otherCov.topLeftCorner<3, 3>();
        auto sumCovInverse = safeInverse(sumCov);
        if (!sumCovInverse) {
          ACTS_ERROR("Vertex 3D covariance matrix is singular.");
          ACTS_ERROR("sumCov:\n" << sumCov);
          return Result<bool>::failure(VertexingError::SingularMatrix);
        }
        significance = std::sqrt(deltaPos.dot(*sumCovInverse * deltaPos));
      }
    }
    if (significance < 0.) {
      ACTS_ERROR(
          "Found a negative significance (i.e., a negative chi2) when checking "
          "if vertices are merged. This should never happen since the vertex "
          "covariance should be positive definite, and thus its inverse "
          "should be positive definite as well.");
      return Result<bool>::failure(VertexingError::MatrixNotPositiveDefinite);
    }
    if (significance < m_cfg.maxMergeVertexSignificance) {
      return Result<bool>::success(true);
    }
  }
  return Result<bool>::success(false);
}

Result<void> AdaptiveMultiVertexFinder::deleteLastVertex(
    Vertex& vtx, std::vector<std::unique_ptr<Vertex>>& allVertices,
    std::vector<Vertex*>& allVerticesPtr, VertexFitProblem& fitProblem,
    const VertexingOptions& vertexingOptions,
    VertexFitter::Cache& fitCache) const {
  Vertex* vtxPtr = &vtx;

  auto allVerticesPtrIt = std::ranges::find(allVerticesPtr, vtxPtr);
  if (allVerticesPtrIt == allVerticesPtr.end()) {
    ACTS_ERROR("vtx is not part of allVerticesPtr.");
    return VertexingError::ElementNotFound;
  }

  auto allVerticesIt = std::ranges::find_if(
      allVertices, [vtxPtr](const std::unique_ptr<Vertex>& vertex) {
        return vertex.get() == vtxPtr;
      });
  if (allVerticesIt == allVertices.end()) {
    ACTS_ERROR("vtx is not part of allVertices.");
    return VertexingError::ElementNotFound;
  }

  // Update fitter state with removed vertex candidate
  fitProblem.removeVertexFromMultiMap(vtx);
  // fitProblem.vertices contains all vertices that will be fit. When
  // we called addVtxToFit, vtx and all vertices that share tracks with vtx were
  // added to vertexCollection. Now, we want to refit the same set of vertices
  // excluding vtx. Therefore, we remove vtx from vertexCollection.
  auto removeResult = fitProblem.removeVertexFromCollection(vtx, logger());
  if (!removeResult.ok()) {
    return removeResult.error();
  }

  // Delete all track state for the rejected vertex.
  std::erase_if(fitProblem.tracksAtVertices, [vtxPtr](const auto& entry) {
    return entry.first.second == vtxPtr;
  });
  fitProblem.candidates.erase(vtxPtr);
  // Drop the fitter scratch data as well. The vertex object is about to be
  // destroyed and a later allocation may reuse its address, which would
  // otherwise resurrect stale linearization data.
  fitCache.invalidate(vtx);

  // If no vertices share tracks with vtx we don't need to refit
  if (!fitProblem.vertices.empty()) {
    // Refit after removing the rejected vertex.
    auto fitResult =
        m_cfg.vertexFitter.fit(fitProblem, vertexingOptions.geoContext,
                               vertexingOptions.magFieldContext, fitCache);
    if (!fitResult.ok()) {
      return fitResult.error();
    }
  }

  allVerticesPtr.erase(allVerticesPtrIt);
  allVertices.erase(allVerticesIt);

  return {};
}

Result<std::vector<Vertex>> AdaptiveMultiVertexFinder::getVertexOutputList(
    const std::vector<Vertex*>& allVerticesPtr,
    VertexFitProblem& fitProblem) const {
  std::vector<Vertex> outputVec;
  for (auto vtx : allVerticesPtr) {
    auto& outVtx = *vtx;
    std::vector<TrackAtVertex> tracksAtVtx;
    for (const auto& trk : fitProblem.candidates[vtx].trackLinks) {
      tracksAtVtx.push_back(
          fitProblem.tracksAtVertices.at(std::make_pair(trk, vtx)));
    }
    outVtx.setTracksAtVertex(std::move(tracksAtVtx));
    outputVec.push_back(outVtx);
  }
  return Result<std::vector<Vertex>>(outputVec);
}

}  // namespace Acts
