// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Seeding/GbtsSeedFit.hpp"

#include "Acts/Utilities/MathHelpers.hpp"

#include <cmath>

namespace Acts::Experimental {

FreeVector freeParametersFromGbtsSeedFit(const GbtsSeedFit& fit) {
  const Vector3 direction =
      Vector3(std::cos(fit.phi), std::sin(fit.phi), fit.cotTheta).normalized();

  FreeVector params = FreeVector::Zero();
  params.segment<3>(eFreePos0) = fit.position;
  params.segment<3>(eFreeDir0) = direction;
  params[eFreeQOverP] = fit.qOverPt / fastHypot(1., fit.cotTheta);
  return params;
}

}  // namespace Acts::Experimental
