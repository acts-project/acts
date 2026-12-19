// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/unit_test.hpp>

#include "Acts/Material/ProtoSurfaceMaterial.hpp"
#include "Acts/Utilities/BinUtility.hpp"
#include "Acts/Utilities/BinningType.hpp"
#include "Acts/Utilities/MultiAxisSpec.hpp"

#include <optional>
#include <string>
#include <utility>

using namespace Acts;

namespace ActsTests {

BOOST_AUTO_TEST_SUITE(MaterialSuite)

/// Test the constructors
BOOST_AUTO_TEST_CASE(ProtoSurfaceMaterial_construction_test) {
  BinUtility smpBU(10, -10., 10., open, AxisDirection::AxisX);
  smpBU += BinUtility(10, -10., 10., open, AxisDirection::AxisY);

  // Constructor from arguments
  ProtoSurfaceMaterial smp(smpBU);
  // Copy constructor
  ProtoSurfaceMaterial smpCopy(smp);
  // Copy move constructor
  ProtoSurfaceMaterial smpCopyMoved(std::move(smpCopy));
}

/// Test the averaging mode
BOOST_AUTO_TEST_CASE(ProtoSurfaceMaterial_averaging_test) {
  BinUtility bu(10, -10., 10., open, AxisDirection::AxisX);
  ProtoSurfaceMaterial defaulted(bu);
  BOOST_CHECK(defaulted.averaging() == MaterialAveraging::Thickness);
  BOOST_CHECK(defaulted.toString().find("averaging") == std::string::npos);

  ProtoSurfaceMaterial electron(bu, MappingType::Default, "key",
                                MaterialAveraging::ElectronColumn);
  BOOST_CHECK(electron.averaging() == MaterialAveraging::ElectronColumn);
  BOOST_CHECK(electron.materialKey() == "key");
  BOOST_CHECK(electron.toString().find("electron column") != std::string::npos);
  ProtoSurfaceMaterial copy(electron);
  BOOST_CHECK(copy.averaging() == MaterialAveraging::ElectronColumn);

  ProtoGridSurfaceMaterial grid(
      MultiAxisSpec2D(
          {AxisSpec::DeferredEquidistant(2), AxisSpec::DeferredEquidistant(3)}),
      MappingType::Default, std::nullopt, MaterialAveraging::ElectronColumn);
  BOOST_CHECK(grid.averaging() == MaterialAveraging::ElectronColumn);
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace ActsTests
