// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/unit_test.hpp>

#include "Acts/Seeding/GbtsBinConnection.hpp"
#include "ActsPlugins/Json/GbtsConfigJsonConverter.hpp"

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
      .connections = {{.src = {.layer = 81000, .bin = 3},
                       .dst = {.layer = 80000},
                       .minSeedLevel = 2}}};

  const auto read = nlohmann::json(table).get<GbtsConnectionTable>();
  BOOST_CHECK_EQUAL(read.etaBinWidth, table.etaBinWidth);
  BOOST_CHECK_EQUAL(read.useLayerTilt, table.useLayerTilt);
  BOOST_REQUIRE_EQUAL(read.connections.size(), 1u);
  BOOST_CHECK(read.connections.front().src == table.connections.front().src);
  BOOST_CHECK(read.connections.front().dst == table.connections.front().dst);
  BOOST_CHECK_EQUAL(read.connections.front().minSeedLevel, 2u);

  // the eta binning the bins were cut with is required
  const nlohmann::json withoutBinning = {
      {"connections", nlohmann::json::array()}};
  BOOST_CHECK_THROW(withoutBinning.get<GbtsConnectionTable>(),
                    nlohmann::json::exception);
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace ActsTests
