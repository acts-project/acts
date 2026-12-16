// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/unit_test.hpp>

#include "Acts/Definitions/Units.hpp"
#include "Acts/Seeding/GbtsBinConnection.hpp"
#include "ActsPlugins/Json/GbtsConfigJsonConverter.hpp"

#include <array>

#include <nlohmann/json.hpp>

using namespace Acts::Experimental;

namespace ActsTests {

BOOST_AUTO_TEST_SUITE(JsonSuite)

BOOST_AUTO_TEST_CASE(GbtsLayerBinWithAndWithoutBin) {
  const auto withBin =
      nlohmann::json{{"layerId", 4}, {"bin", 2}}.get<GbtsLayerBin>();
  BOOST_CHECK_EQUAL(withBin.layer, 4u);
  BOOST_REQUIRE(withBin.bin.has_value());
  BOOST_CHECK_EQUAL(withBin.bin.value(), 2u);
  BOOST_CHECK_EQUAL(nlohmann::json(withBin)["bin"], 2);

  // a layer id alone stands for all bins of the layer, and is written back as
  // the layer id
  const auto layerOnly = nlohmann::json(4).get<GbtsLayerBin>();
  BOOST_CHECK_EQUAL(layerOnly.layer, 4u);
  BOOST_CHECK(!layerOnly.bin.has_value());
  BOOST_CHECK_EQUAL(nlohmann::json(layerOnly), 4);

  // so does an entry without a bin
  const auto withoutBin = nlohmann::json{{"layerId", 4}}.get<GbtsLayerBin>();
  BOOST_CHECK_EQUAL(withoutBin.layer, 4u);
  BOOST_CHECK(!withoutBin.bin.has_value());
  BOOST_CHECK_EQUAL(nlohmann::json(withoutBin), 4);
}

BOOST_AUTO_TEST_CASE(GbtsConnectionTableRoundTrip) {
  const GbtsConnectionTable table{
      .etaBinWidth = 0.25f,
      .useLayerTilt = true,
      .connections = {
          {.outer = {.layer = 81000, .bin = 3},
           .inner = {.layer = 80000},
           .minEdges = 2},
          {.outer = {.layer = 81000, .bin = 2},
           .inner = {.layer = 80000, .bin = 1},
           .magneticField = {{static_cast<float>(1.9 * Acts::UnitConstants::T),
                              static_cast<float>(-0.1 *
                                                 Acts::UnitConstants::T)}},
           .radLen = 0.045f}}};

  const auto read = nlohmann::json(table).get<GbtsConnectionTable>();
  BOOST_CHECK_EQUAL(read.etaBinWidth, table.etaBinWidth);
  BOOST_CHECK_EQUAL(read.useLayerTilt, table.useLayerTilt);
  BOOST_REQUIRE_EQUAL(read.connections.size(), 2u);
  BOOST_CHECK(read.connections.front().outer ==
              table.connections.front().outer);
  BOOST_CHECK(read.connections.front().inner ==
              table.connections.front().inner);
  BOOST_CHECK_EQUAL(read.connections.front().minEdges, 2u);

  // field and radiation lengths of a connection, the field written in tesla
  const auto& filled = read.connections.back();
  BOOST_REQUIRE(filled.magneticField.has_value());
  BOOST_CHECK_CLOSE((*filled.magneticField)[0], 1.9 * Acts::UnitConstants::T,
                    1e-4);
  BOOST_CHECK_CLOSE((*filled.magneticField)[1], -0.1 * Acts::UnitConstants::T,
                    1e-4);
  BOOST_CHECK_CLOSE(filled.radLen, 0.045f, 1e-4);

  // a table without them reads the defaults, and no field is written
  nlohmann::json withoutValues = table;
  BOOST_CHECK(!withoutValues["connections"][0].contains("magneticField"));
  withoutValues["connections"][0].erase("radLen");
  const GbtsBinConnection defaults{};
  const auto readDefaults =
      withoutValues.get<GbtsConnectionTable>().connections.front();
  BOOST_CHECK(readDefaults.magneticField == defaults.magneticField);
  BOOST_CHECK_EQUAL(readDefaults.radLen, defaults.radLen);
  BOOST_CHECK_CLOSE(nlohmann::json(table)
                        .at("connections")
                        .at(1)
                        .at("magneticField")
                        .at(0)
                        .get<float>(),
                    1.9f, 1e-4);

  // the eta binning the bins were cut with is required
  const nlohmann::json withoutBinning = {
      {"connections", nlohmann::json::array()}};
  BOOST_CHECK_THROW(withoutBinning.get<GbtsConnectionTable>(),
                    nlohmann::json::exception);
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace ActsTests
