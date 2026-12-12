// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Geometry/GeometryIdentifier.hpp"
#include "Acts/Geometry/TrackingGeometry.hpp"
#include "Acts/Surfaces/Surface.hpp"

#include <unordered_map>

namespace ActsExamples {

/// @brief Base class for alignment stores which can retrieve contextual
/// transforms from specific surfaces.
///
/// Possible implementations may take the geometry identifier, access the
/// detector element or use other means to identify which transform is being
/// queried.
class IAlignmentStore {
 public:
  /// @brief  Virtual destructor
  virtual ~IAlignmentStore() = default;

  /// Clone the alignment store
  ///
  /// @return a unique pointer to the cloned store
  virtual std::shared_ptr<IAlignmentStore> clone() const = 0;

  /// Retrieve the contextual transform for a given surface
  ///
  /// @param surface the  surface for which the contextual transform is requested
  /// @return a pointer to the transform if found, otherwise nullptr
  virtual const Acts::Transform3* contextualTransform(
      const Acts::Surface& surface) const = 0;
};

/// A simple struct holding a store raw pointer, ownership should not be in the
/// Context as the store may expand lifetime beyond a context scope
struct AlignmentContext {
  /// The store pointer
  const IAlignmentStore* store{nullptr};
};

/// One possible implementation with a simple unordered map that relates a
/// surface via its geometry identifier to a transform within the store
///
/// To use this store, the GeometryContext of the corresponding geometry must
/// be decorated with such a store and equipped to use it.
class GeoIdAlignmentStore : public IAlignmentStore {
 public:
  using GeoIdTransformMap =
      std::unordered_map<Acts::GeometryIdentifier, Acts::Transform3>;
  /// Constructor from an unordered map of geometry ids and transforms
  /// @param transformMap the map of geometry ids and transforms
  explicit GeoIdAlignmentStore(
      std::unordered_map<Acts::GeometryIdentifier, Acts::Transform3>
          transformMap)
      : m_transformMap(std::move(transformMap)) {}

  /// Constructor from a tracking geometry and geometry context.
  /// Collects all sensitive surfaces with associated transforms,
  /// for use in combination
  /// with the alignment generators for on-the-fly misalignment.
  /// @param geo: Tracking geometry to load the surfaces from
  /// @param ctx: geometry context defining the starting transforms
  ///             that can then be modified by alignment generators
  explicit GeoIdAlignmentStore(const Acts::TrackingGeometry& geo,
                               const Acts::GeometryContext& ctx) {
    for (const auto& [id, surf] : geo.geoIdSurfaceMap()) {
      if (id.sensitive() != 0) {
        m_transformMap.emplace(id, surf->localToGlobalTransform(ctx));
      }
    }
  }
  /// @copydoc IAlignmentStore::clone
  std::shared_ptr<IAlignmentStore> clone() const override {
    return std::make_shared<GeoIdAlignmentStore>(m_transformMap);
  }

  /// Update or insert a transform for a given geometry ID
  /// @param geoId The geometry identifier
  /// @param transform The new transform to store
  void setTransform(Acts::GeometryIdentifier geoId,
                    const Acts::Transform3& transform) {
    m_transformMap[geoId] = transform;
  }

  /// Get const access to the transform map
  const GeoIdTransformMap& getTransformMap() const { return m_transformMap; }

  /// @copydoc IAlignmentStore::contextualTransform
  const Acts::Transform3* contextualTransform(
      const Acts::Surface& surface) const override {
    auto it = m_transformMap.find(surface.geometryId());
    if (it != m_transformMap.end()) {
      return &(it->second);
    }
    return nullptr;
  }

  /// @brief updator function
  /// Will attempt to modify the transform associated with id
  /// in-place by letting the updator function act on it.
  /// Returns whether the update was performed (i.e. if the ID was found
  /// and the updator a valid function)
  /// @param id: Geometry identifier of the surface to modify the associated transform for
  /// @param updator: function acting on the existing transform in order to modify it
  /// @return a boolean - true if the ID was found and the update successful, false else.
  bool updateTransform(const Acts::GeometryIdentifier& id,
                       const std::function<void(Acts::Transform3*)>& updator) {
    // invalid updator
    if (!updator) {
      return false;
    }
    auto foundIt = m_transformMap.find(id);
    // invalid / missing ID
    if (foundIt == m_transformMap.end()) {
      return false;
    }
    updator(&(foundIt->second));
    return true;
  }

 private:
  /// The geometry id map
  GeoIdTransformMap m_transformMap;
};

}  // namespace ActsExamples
