// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "ActsPlugins/DD4hep/DD4hepDetectorElement.hpp"

#include "Acts/Surfaces/LineBounds.hpp"

#include <utility>

#include <DD4hep/Alignments.h>
#include <DD4hep/DetElement.h>
#include <DD4hep/Volumes.h>

using namespace Acts;

namespace ActsPlugins {

DD4hepDetectorElement::DD4hepDetectorElement(
    const dd4hep::DetElement detElement, ActsPlugins::TGeoAxes axes,
    double scalor, std::shared_ptr<const ISurfaceMaterial> material)
    : TGeoDetectorElement(
          static_cast<TGeoDetectorElement::Identifier>(detElement.volumeID()),
          *(detElement.placement().ptr()),
          detElement.nominal().worldTransformation(), axes, scalor,
          std::move(material)),
      m_detElement(detElement) {}

DD4hepDetectorElement::DD4hepDetectorElement(
    const dd4hep::DetElement detElement, const Transform3& transform,
    const std::shared_ptr<const LineBounds>& bounds, double thickness)
    : TGeoDetectorElement(
          static_cast<TGeoDetectorElement::Identifier>(detElement.volumeID()),
          *(detElement.placement().ptr()), transform, bounds, thickness),
      m_detElement(detElement) {}

}  // namespace ActsPlugins
