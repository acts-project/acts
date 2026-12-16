// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "ActsPlugins/Json/GbtsConfigJsonConverter.hpp"

#include "Acts/Definitions/Units.hpp"
#include "ActsPlugins/Json/detail/JsonIo.hpp"

void Acts::Experimental::to_json(nlohmann::json& j, const GbtsLayerBin& bin) {
  // all bins of a layer are written as its layer id alone
  if (!bin.bin.has_value()) {
    j = bin.layer;
    return;
  }
  j["layerId"] = bin.layer;
  j["bin"] = bin.bin.value();
}

void Acts::Experimental::from_json(const nlohmann::json& j, GbtsLayerBin& bin) {
  // a layer id alone, or an entry without a bin, stands for all bins of the
  // layer
  if (j.is_number()) {
    bin.layer = j.get<GbtsExperimentLayerId>();
    bin.bin.reset();
    return;
  }
  bin.layer = j.at("layerId").get<GbtsExperimentLayerId>();
  if (j.contains("bin")) {
    bin.bin = j.at("bin").get<std::uint32_t>();
  }
}

void Acts::Experimental::to_json(nlohmann::json& j,
                                 const GbtsBinConnection& connection) {
  j["outer"] = connection.outer;
  j["inner"] = connection.inner;
  // the key existing tables use
  j["minSeedLevel"] = connection.minEdges;
  // in tesla
  if (connection.magneticField.has_value()) {
    const auto& [bz, br] = *connection.magneticField;
    j["magneticField"] = {bz / Acts::UnitConstants::T,
                          br / Acts::UnitConstants::T};
  }
  j["radLen"] = connection.radLen;
}

void Acts::Experimental::from_json(const nlohmann::json& j,
                                   GbtsBinConnection& connection) {
  connection.outer = j.at("outer").get<GbtsLayerBin>();
  connection.inner = j.at("inner").get<GbtsLayerBin>();
  connection.minEdges = j.value("minSeedLevel", GbtsBinConnection{}.minEdges);
  if (j.contains("magneticField")) {
    const auto field = j.at("magneticField").get<std::array<float, 2>>();
    connection.magneticField = {
        static_cast<float>(field[0] * Acts::UnitConstants::T),
        static_cast<float>(field[1] * Acts::UnitConstants::T)};
  }
  if (j.contains("radLen")) {
    connection.radLen = j.at("radLen").get<float>();
  }
}

void Acts::Experimental::to_json(nlohmann::json& j,
                                 const GbtsConnectionTable& table) {
  j["etaBinWidth"] = table.etaBinWidth;
  j["useLayerTilt"] = table.useLayerTilt;
  j["connections"] = table.connections;
}

void Acts::Experimental::from_json(const nlohmann::json& j,
                                   GbtsConnectionTable& table) {
  table.etaBinWidth = j.at("etaBinWidth").get<float>();
  table.useLayerTilt = j.at("useLayerTilt").get<bool>();
  table.connections = j.at("connections").get<std::vector<GbtsBinConnection>>();
}

void Acts::Experimental::to_json(nlohmann::json& j,
                                 const GbtsLayerConfig& layer) {
  j["id"] = layer.id;
  j["type"] = layer.type;
  j["technology"] = layer.technology;
  j["surfaces"] = layer.surfaces;
}

void Acts::Experimental::from_json(const nlohmann::json& j,
                                   GbtsLayerConfig& layer) {
  layer.id = j.at("id").get<GbtsExperimentLayerId>();
  layer.type = j.at("type").get<GbtsLayerType>();
  layer.technology = j.at("technology").get<GbtsLayerTechnology>();
  layer.surfaces = j.at("surfaces").get<std::vector<GeometryIdentifier>>();
}

void Acts::Experimental::to_json(nlohmann::json& j,
                                 const GbtsTauBounds& bounds) {
  j["minTau"] = bounds.minTau;
  j["maxTau"] = bounds.maxTau;
  j["minTauNearEdge"] = bounds.minTauNearEdge;
  j["maxTauNearEdge"] = bounds.maxTauNearEdge;
}

void Acts::Experimental::from_json(const nlohmann::json& j,
                                   GbtsTauBounds& bounds) {
  bounds.minTau = j.at("minTau").get<float>();
  bounds.maxTau = j.at("maxTau").get<float>();
  bounds.minTauNearEdge = j.at("minTauNearEdge").get<float>();
  bounds.maxTauNearEdge = j.at("maxTauNearEdge").get<float>();
}

std::vector<Acts::Experimental::GbtsLayerConfig>
Acts::Experimental::readGbtsLayers(const std::filesystem::path& path) {
  return Acts::detail::readJsonFile(path)
      .at("layers")
      .get<std::vector<GbtsLayerConfig>>();
}

Acts::Experimental::GbtsConnectionTable Acts::Experimental::readGbtsConnections(
    const std::filesystem::path& path) {
  return Acts::detail::readJsonFile(path).get<GbtsConnectionTable>();
}

void Acts::Experimental::writeGbtsConnections(
    const std::filesystem::path& path, const GbtsConnectionTable& table) {
  Acts::detail::writeJsonFile(path, nlohmann::json(table), 4, 0);
}

Acts::Experimental::GbtsTauLookupTable
Acts::Experimental::readGbtsTauLookupTable(const std::filesystem::path& path) {
  return Acts::detail::readJsonFile(path)
      .at("tauLookupTable")
      .get<GbtsTauLookupTable>();
}
