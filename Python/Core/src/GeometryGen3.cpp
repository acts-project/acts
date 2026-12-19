// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Definitions/Units.hpp"
#include "Acts/Geometry/Blueprint.hpp"
#include "Acts/Geometry/BlueprintNode.hpp"
#include "Acts/Geometry/ContainerBlueprintNode.hpp"
#include "Acts/Geometry/GeometryIdentifierBlueprintNode.hpp"
#include "Acts/Geometry/LayerBlueprintNode.hpp"
#include "Acts/Geometry/LinearVolumeLookup.hpp"
#include "Acts/Geometry/MaterialDesignatorBlueprintNode.hpp"
#include "Acts/Geometry/Portal.hpp"
#include "Acts/Geometry/PortalDesignatorBlueprintNode.hpp"
#include "Acts/Geometry/PortalLinkBase.hpp"
#include "Acts/Geometry/RzGridVolumeLookup.hpp"
#include "Acts/Geometry/StaticBlueprintNode.hpp"
#include "Acts/Geometry/VolumeAttachmentStrategy.hpp"
#include "Acts/Geometry/VolumeResizeStrategy.hpp"
#include "Acts/Navigation/INavigationPolicy.hpp"
#include "Acts/Navigation/NavigationStream.hpp"
#include "Acts/Surfaces/RegularSurface.hpp"
#include "Acts/Utilities/AxisDefinitions.hpp"
#include "Acts/Utilities/Diagnostics.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "ActsPython/Utilities/Macros.hpp"

#include <fstream>
#include <random>
#include <stdexcept>
#include <utility>

#include <pybind11/functional.h>
#include <pybind11/pybind11.h>
#include <pybind11/pytypes.h>
#include <pybind11/stl.h>
#include <pybind11/stl/filesystem.h>

namespace py = pybind11;
using namespace pybind11::literals;

using namespace Acts;

namespace ActsPython {
namespace {
using std::uniform_real_distribution;

VolumeLookupFactory wrapVolumeLookupFactory(py::function factory) {
  return [factory = std::move(factory)](const GeometryContext& gctx,
                                        const TrackingVolume& volume,
                                        const Logger& logger) {
    py::gil_scoped_acquire acquire;
    // Callback arguments are borrowed; the returned smart holder transfers
    // ownership of the Python-created lookup to the volume.
    return factory(py::cast(&gctx, py::return_value_policy::reference),
                   py::cast(&volume, py::return_value_policy::reference),
                   py::cast(&logger, py::return_value_policy::reference))
        .cast<std::unique_ptr<IVolumeLookup>>();
  };
}

// This is temporary!
void pseudoNavigation(const TrackingGeometry& trackingGeometry,
                      const GeometryContext& gctx, std::filesystem::path& path,
                      std::size_t runs, std::size_t substepsPerCm,
                      std::pair<double, double> etaRange,
                      Logging::Level logLevel) {
  using namespace Acts;
  using namespace UnitLiterals;

  ACTS_LOCAL_LOGGER(getDefaultLogger("pseudoNavigation", logLevel));

  std::ofstream csv{path};
  csv << "x,y,z,volume,boundary,sensitive,material" << std::endl;

  std::mt19937 rnd{42};

  std::uniform_real_distribution<> dist{-1, 1};
  std::uniform_real_distribution<> subStepDist{0.01, 0.99};

  // Theta decreases with eta, so the interval endpoints exchange roles.
  double thetaMin = 2 * std::atan(std::exp(-etaRange.second));
  double thetaMax = 2 * std::atan(std::exp(-etaRange.first));
  std::uniform_real_distribution<> thetaDist{thetaMin, thetaMax};

  using namespace UnitLiterals;

  for (std::size_t run = 0; run < runs; run++) {
    Vector3 position = Vector3::Zero();

    double theta = thetaDist(rnd);
    double phi = 2 * std::numbers::pi * dist(rnd);

    Vector3 direction;
    direction[0] = std::sin(theta) * std::cos(phi);
    direction[1] = std::sin(theta) * std::sin(phi);
    direction[2] = std::cos(theta);

    ACTS_VERBOSE("start navigation " << run);
    ACTS_VERBOSE("pos: " << position.transpose());
    ACTS_VERBOSE("dir: " << direction.transpose());
    ACTS_VERBOSE(direction.norm());

    std::mt19937 rng{static_cast<unsigned int>(run)};

    const auto* volume =
        trackingGeometry.resolveLowestTrackingVolume(gctx, position).value();
    assert(volume != nullptr);
    ACTS_VERBOSE(volume->volumeName());

    NavigationStream main;
    const TrackingVolume* currentVolume = volume;

    csv << run << "," << position[0] << "," << position[1] << ","
        << position[2];
    csv << "," << volume->geometryId().volume();
    csv << "," << volume->geometryId().boundary();
    csv << "," << volume->geometryId().sensitive();
    csv << "," << 0;
    csv << std::endl;

    ACTS_VERBOSE("start pseudo navigation");

    auto writeIntersection = [&](const Vector3& pos, const Surface& surface) {
      csv << run << "," << pos[0] << "," << pos[1] << "," << pos[2];
      csv << "," << surface.geometryId().volume();
      csv << "," << surface.geometryId().boundary();
      csv << "," << surface.geometryId().sensitive();
      csv << "," << (surface.hasMaterial() ? 1 : 0);
      csv << std::endl;
    };

    for (std::size_t i = 0; i < 100; i++) {
      assert(currentVolume != nullptr);
      main = NavigationStream{};

      AppendOnlyNavigationStream navStream{main};
      NavigationPolicyState policyState;
      currentVolume->initializeNavigationCandidates(
          gctx, {.position = position, .direction = direction}, policyState,
          navStream, logger());

      ACTS_VERBOSE(main.candidates().size() << " candidates");

      for (const auto& candidate : main.candidates()) {
        ACTS_VERBOSE(" -> " << candidate.surface().geometryId());
        ACTS_VERBOSE("    " << candidate.surface().toStream(gctx));
      }

      ACTS_VERBOSE("initializing candidates");
      main.initialize(gctx, {position, direction}, logger());

      ACTS_VERBOSE(main.candidates().size() << " candidates remaining");

      for (const auto& candidate : main.candidates()) {
        ACTS_VERBOSE(" -> " << candidate.surface().geometryId());
        ACTS_VERBOSE("    " << candidate.surface().toStream(gctx));
      }

      if (main.currentCandidate().surface().isOnSurface(gctx, position,
                                                        direction)) {
        ACTS_VERBOSE(
            "Already on surface at initialization, skipping candidate");

        writeIntersection(position, main.currentCandidate().surface());

        if (!main.switchToNextCandidate()) {
          ACTS_WARNING("candidates exhausted unexpectedly");
          break;
        }
      }

      bool terminated = false;
      while (main.remainingCandidates() > 0) {
        const auto& candidate = main.currentCandidate();

        ACTS_VERBOSE(candidate.position().transpose());

        ACTS_VERBOSE("moving to position: " << position.transpose() << " (r="
                                            << VectorHelpers::perp(position)
                                            << ")");

        Vector3 delta = candidate.position() - position;

        std::size_t substeps =
            std::max(1l, std::lround(delta.norm() / 10_cm * substepsPerCm));

        for (std::size_t j = 0; j < substeps; j++) {
          Vector3 subpos = position + subStepDist(rng) * delta;
          csv << run << "," << subpos[0] << "," << subpos[1] << ","
              << subpos[2];
          csv << "," << currentVolume->geometryId().volume();
          csv << ",0,0,0";  // zero boundary and sensitive ids
          csv << std::endl;
        }

        position = candidate.position();
        ACTS_VERBOSE("                 -> "
                     << position.transpose()
                     << " (r=" << VectorHelpers::perp(position) << ")");

        writeIntersection(position, candidate.surface());

        if (candidate.isPortalTarget()) {
          ACTS_VERBOSE("On portal: " << candidate.surface().toStream(gctx));
          currentVolume = candidate.portal()
                              .resolveVolume(gctx, position, direction)
                              .value();

          if (currentVolume == nullptr) {
            ACTS_VERBOSE("switched to nullptr -> we're done");
            terminated = true;
          }
          break;

        } else {
          ACTS_VERBOSE("Not on portal");
        }

        main.switchToNextCandidate();
      }

      if (terminated) {
        ACTS_VERBOSE("Terminate pseudo navigation");
        break;
      }

      ACTS_VERBOSE("switched to " << currentVolume->volumeName());

      ACTS_VERBOSE("-----");
    }
  }
}

}  // namespace

/// This adds the geometry building bindings for the Gen3 geometry
/// @param m the module to add the bindings to
void addGeometryGen3(py::module_& m) {
  using Acts::Blueprint;
  using Acts::BlueprintNode;
  using Acts::BlueprintOptions;
  using Acts::CuboidContainerBlueprintNode;
  using Acts::CylinderContainerBlueprintNode;
  using Acts::GeometryIdentifierBlueprintNode;
  using Acts::LayerBlueprintNode;
  using Acts::MaterialDesignatorBlueprintNode;
  using Acts::PortalDesignatorBlueprintNode;
  using Acts::StaticBlueprintNode;

  py::class_<Portal>(m, "Portal")
      .def_property_readonly(
          "surface",
          [](Portal& self) -> const Surface& { return self.surface(); },
          py::return_value_policy::reference_internal)
      .def_property_readonly("tags", [](const Portal& self) {
        return std::vector<std::string>(self.tags().begin(), self.tags().end());
      });

  auto blueprintNode =
      py::class_<BlueprintNode, std::shared_ptr<BlueprintNode>>(
          m, "BlueprintNode");

  auto rootNode =
      py::class_<Blueprint, BlueprintNode, std::shared_ptr<Blueprint>>(
          m, "Blueprint");

  rootNode.def(py::init<const Blueprint::Config&>())
      .def_property("volumeLookupFactory", &Blueprint::volumeLookupFactory,
                    [](Blueprint& self, py::function factory) {
                      self.setVolumeLookupFactory(
                          wrapVolumeLookupFactory(std::move(factory)));
                    })
      // Return value needs to be shared pointer because python otherwise
      // can't manage the lifetime
      .def(
          "construct",
          [](Blueprint& self, const BlueprintOptions& options,
             const GeometryContext& gctx,
             Logging::Level level) -> std::shared_ptr<TrackingGeometry> {
            return self.construct(options, gctx,
                                  *getDefaultLogger("Blueprint", level));
          },
          py::arg("options"), py::arg("gctx"),
          py::arg("level") = Logging::INFO);

  {
    auto c = py::class_<Blueprint::Config>(rootNode, "Config").def(py::init());
    ACTS_PYTHON_STRUCT(c, envelope);
  }

  auto addContextManagerProtocol = []<typename class_>(class_& cls) {
    using type = typename class_::type;
    cls.def("__enter__", [](type& self) -> type& { return self; })
        .def("__exit__", [](type& /*self*/, const py::object& /*exc_type*/,
                            const py::object& /*exc_value*/,
                            const py::object& /*traceback*/) {
          // No action needed on exit
        });
  };

  auto addNodeMethods = [&blueprintNode](
                            std::initializer_list<std::string> names,
                            auto&& callable, auto&&... args) {
    for (const auto& name : names) {
      blueprintNode.def(name.c_str(), callable, args...);
    }
  };

  blueprintNode
      .def("__str__",
           [](const BlueprintNode& self) {
             std::stringstream ss;
             ss << self;
             return ss.str();
           })
      .def("addChild", &BlueprintNode::addChild)
      .def_property_readonly("children",
                             py::overload_cast<>(&BlueprintNode::children))
      .def("clearChildren", &BlueprintNode::clearChildren)
      .def_property_readonly("name", &BlueprintNode::name)
      .def_property_readonly("depth", &BlueprintNode::depth)
      .def("graphviz", [](BlueprintNode& self, const py::object& fh) {
        std::stringstream ss;
        self.graphviz(ss);
        fh.attr("write")(ss.str());
      });

  py::class_<IVolumeLookup, py::smart_holder>(m, "IVolumeLookup");
  auto linearLookup =
      py::class_<LinearVolumeLookup, IVolumeLookup, py::smart_holder>(
          m, "LinearVolumeLookup");
  py::class_<LinearVolumeLookup::Config>(linearLookup, "Config")
      .def(py::init<>())
      .def_readwrite("warningThreshold",
                     &LinearVolumeLookup::Config::warningThreshold);
  linearLookup
      .def(py::init([](const LinearVolumeLookup::Config& config,
                       const TrackingVolume& volume, const Logger& logger) {
             return std::make_unique<LinearVolumeLookup>(volume, config,
                                                         logger);
           }),
           py::arg("config"), py::arg("volume"), py::arg("logger"))
      .def_property_readonly("config", [](const LinearVolumeLookup& self) {
        return self.config();
      });
  auto gridLookup =
      py::class_<RzGridVolumeLookup, IVolumeLookup, py::smart_holder>(
          m, "RzGridVolumeLookup");
  using GridConfig = RzGridVolumeLookup::Config;
  py::class_<GridConfig>(gridLookup, "Config")
      .def(py::init<>())
      .def_readwrite("maxTolerance", &GridConfig::maxTolerance)
      .def_readwrite("fallbackWarningFraction",
                     &GridConfig::fallbackWarningFraction)
      .def_readwrite("maxGridCells", &GridConfig::maxGridCells);
  gridLookup
      .def(py::init([](const GridConfig& config, const GeometryContext& gctx,
                       const TrackingVolume& volume, const Logger& logger) {
             return std::make_unique<RzGridVolumeLookup>(gctx, volume, config,
                                                         logger);
           }),
           py::arg("config"), py::arg("gctx"), py::arg("volume"),
           py::arg("logger"))
      .def_property_readonly("config", [](const RzGridVolumeLookup& self) {
        return self.config();
      });

  py::class_<BlueprintOptions>(m, "BlueprintOptions")
      .def(py::init<>())
      .def_readwrite("defaultNavigationPolicyFactory",
                     &BlueprintOptions::defaultNavigationPolicyFactory)
      .def_readwrite("keepGoingOnMaterialMergeFailure",
                     &BlueprintOptions::keepGoingOnMaterialMergeFailure);

  py::class_<BlueprintNode::MutableChildRange>(blueprintNode,
                                               "MutableChildRange")
      .def(
          "__iter__",
          [](BlueprintNode::MutableChildRange& self) {
            return py::make_iterator(self.begin(), self.end());
          },
          py::keep_alive<0, 1>())
      .def(
          "__getitem__",
          [](BlueprintNode::MutableChildRange& self, int i) -> BlueprintNode& {
            if (i < 0) {
              i += self.size();
            }
            return self.at(i);
          },
          py::return_value_policy::reference_internal)
      .def("__len__", [](const BlueprintNode::MutableChildRange& self) {
        return self.size();
      });

  auto staticNode =
      py::class_<StaticBlueprintNode, BlueprintNode,
                 std::shared_ptr<StaticBlueprintNode>>(m, "StaticBlueprintNode")
          .def(py::init([](const Transform3& transform,
                           const std::shared_ptr<VolumeBounds>& bounds,
                           const std::string& name) {
                 return std::make_shared<StaticBlueprintNode>(
                     std::make_unique<TrackingVolume>(transform, bounds, name));
               }),
               py::arg("transform"), py::arg("bounds"),
               py::arg("name") = "undefined")
          .def_property("volumeLookupFactory",
                        &StaticBlueprintNode::volumeLookupFactory,
                        [](StaticBlueprintNode& self, py::function factory) {
                          self.setVolumeLookupFactory(
                              wrapVolumeLookupFactory(std::move(factory)));
                        })
          .def_property("navigationPolicyFactory",
                        &StaticBlueprintNode::navigationPolicyFactory,
                        &StaticBlueprintNode::setNavigationPolicyFactory);

  addContextManagerProtocol(staticNode);

  addNodeMethods(
      {"StaticVolume", "addStaticVolume"},
      [](BlueprintNode& self, const Transform3& transform,
         const std::shared_ptr<VolumeBounds>& bounds, const std::string& name) {
        auto node = std::make_shared<StaticBlueprintNode>(
            std::make_unique<TrackingVolume>(transform, bounds, name));
        self.addChild(node);
        return node;
      },
      py::arg("transform"), py::arg("bounds"), py::arg("name") = "undefined");

  auto cylNode =
      py::class_<CylinderContainerBlueprintNode, BlueprintNode,
                 std::shared_ptr<CylinderContainerBlueprintNode>>(
          m, "CylinderContainerBlueprintNode")
          .def(py::init<const std::string&, AxisDirection,
                        VolumeAttachmentStrategy, VolumeResizeStrategy>(),
               py::arg("name"), py::arg("direction"),
               py::arg("attachmentStrategy") = VolumeAttachmentStrategy::Gap,
               py::arg("resizeStrategy") = VolumeResizeStrategy::Gap)
          .def_property("attachmentStrategy",
                        &CylinderContainerBlueprintNode::attachmentStrategy,
                        &CylinderContainerBlueprintNode::setAttachmentStrategy)
          .def_property("resizeStrategies",
                        &CylinderContainerBlueprintNode::resizeStrategies,
                        [](CylinderContainerBlueprintNode& self,
                           std::pair<VolumeResizeStrategy, VolumeResizeStrategy>
                               strategies) {
                          self.setResizeStrategies(strategies.first,
                                                   strategies.second);
                        })
          .def_property("direction", &CylinderContainerBlueprintNode::direction,
                        &CylinderContainerBlueprintNode::setDirection);

  addContextManagerProtocol(cylNode);

  addNodeMethods(
      {"CylinderContainer", "addCylinderContainer"},
      [](BlueprintNode& self, const std::string& name,
         AxisDirection direction) {
        auto cylinder =
            std::make_shared<CylinderContainerBlueprintNode>(name, direction);
        self.addChild(cylinder);
        return cylinder;
      },
      py::arg("name"), py::arg("direction"));

  auto boxNode =
      py::class_<CuboidContainerBlueprintNode, BlueprintNode,
                 std::shared_ptr<CuboidContainerBlueprintNode>>(
          m, "CuboidContainerBlueprintNode")
          .def(py::init<const std::string&, AxisDirection,
                        VolumeAttachmentStrategy, VolumeResizeStrategy>(),
               py::arg("name"), py::arg("direction"),
               py::arg("attachmentStrategy") = VolumeAttachmentStrategy::Gap,
               py::arg("resizeStrategy") = VolumeResizeStrategy::Gap)
          .def_property("attachmentStrategy",
                        &CuboidContainerBlueprintNode::attachmentStrategy,
                        &CuboidContainerBlueprintNode::setAttachmentStrategy)
          .def_property("resizeStrategies",
                        &CuboidContainerBlueprintNode::resizeStrategies,
                        &CuboidContainerBlueprintNode::setResizeStrategies)
          .def_property("direction", &CuboidContainerBlueprintNode::direction,
                        &CuboidContainerBlueprintNode::setDirection);

  addContextManagerProtocol(boxNode);

  addNodeMethods(
      {"CuboidContainer", "addCuboidContainer"},
      [](BlueprintNode& self, const std::string& name,
         AxisDirection direction) {
        auto cylinder =
            std::make_shared<CuboidContainerBlueprintNode>(name, direction);
        self.addChild(cylinder);
        return cylinder;
      },
      py::arg("name"), py::arg("direction"));

  auto matNode =
      py::class_<MaterialDesignatorBlueprintNode, BlueprintNode,
                 std::shared_ptr<MaterialDesignatorBlueprintNode>>(
          m, "MaterialDesignatorBlueprintNode")
          .def(py::init<const std::string&>(), "name"_a)
          .def("configureFace",
               py::overload_cast<CylinderVolumeBounds::Face, const AxisSpec&,
                                 const AxisSpec&, std::optional<std::string>,
                                 MaterialAveraging>(
                   &MaterialDesignatorBlueprintNode::configureFace),
               "face"_a, "loc0"_a, "loc1"_a, "materialKey"_a = py::none(),
               "averaging"_a = MaterialAveraging::Thickness)
          .def("configureFace",
               py::overload_cast<CuboidVolumeBounds::Face, const AxisSpec&,
                                 const AxisSpec&, std::optional<std::string>,
                                 MaterialAveraging>(
                   &MaterialDesignatorBlueprintNode::configureFace),
               "face"_a, "loc0"_a, "loc1"_a, "materialKey"_a = py::none(),
               "averaging"_a = MaterialAveraging::Thickness);

  ACTS_PUSH_IGNORE_DEPRECATED()
  matNode
      .def(
          "configureFace",
          py::overload_cast<CylinderVolumeBounds::Face,
                            const DirectedProtoAxis&, const DirectedProtoAxis&>(
              &MaterialDesignatorBlueprintNode::configureFace),
          "face"_a, "loc0"_a, "loc1"_a)
      .def("configureFace",
           py::overload_cast<CuboidVolumeBounds::Face, const DirectedProtoAxis&,
                             const DirectedProtoAxis&>(
               &MaterialDesignatorBlueprintNode::configureFace),
           "face"_a, "loc0"_a, "loc1"_a);
  ACTS_POP_IGNORE_DEPRECATED()

  addContextManagerProtocol(matNode);

  addNodeMethods(
      {"Material", "addMaterial"},
      [](BlueprintNode& self, const std::string& name) {
        auto child = std::make_shared<MaterialDesignatorBlueprintNode>(name);
        self.addChild(child);
        return child;
      },
      "name"_a);

  auto portalNode =
      py::class_<PortalDesignatorBlueprintNode, BlueprintNode,
                 std::shared_ptr<PortalDesignatorBlueprintNode>>(
          m, "PortalDesignatorBlueprintNode")
          .def(py::init<const std::string&>(), "name"_a)
          .def(
              "tagFace",
              py::overload_cast<CylinderVolumeBounds::Face, const std::string&>(
                  &PortalDesignatorBlueprintNode::tagFace),
              "face"_a, "label"_a)
          .def("tagFace",
               py::overload_cast<CuboidVolumeBounds::Face, const std::string&>(
                   &PortalDesignatorBlueprintNode::tagFace),
               "face"_a, "label"_a);

  addContextManagerProtocol(portalNode);

  addNodeMethods(
      {"PortalDesignator", "addPortalDesignator"},
      [](BlueprintNode& self, const std::string& name) {
        auto child = std::make_shared<PortalDesignatorBlueprintNode>(name);
        self.addChild(child);
        return child;
      },
      "name"_a);

  auto layerNode =
      py::class_<LayerBlueprintNode, StaticBlueprintNode,
                 std::shared_ptr<LayerBlueprintNode>>(m, "LayerBlueprintNode")
          .def(py::init<const std::string&>(), py::arg("name"))
          .def_property_readonly("name", &LayerBlueprintNode::name)
          .def_property("surfaces", &LayerBlueprintNode::surfaces,
                        &LayerBlueprintNode::setSurfaces)
          .def_property("transform", &LayerBlueprintNode::transform,
                        &LayerBlueprintNode::setTransform)
          .def_property("envelope", &LayerBlueprintNode::envelope,
                        &LayerBlueprintNode::setEnvelope)
          .def_property("layerType", &LayerBlueprintNode::layerType,
                        &LayerBlueprintNode::setLayerType)
          .def_property("navigationPolicyFactory",
                        &LayerBlueprintNode::navigationPolicyFactory,
                        &LayerBlueprintNode::setNavigationPolicyFactory);

  py::enum_<LayerBlueprintNode::LayerType>(layerNode, "LayerType")
      .value("Cylinder", LayerBlueprintNode::LayerType::Cylinder)
      .value("Disc", LayerBlueprintNode::LayerType::Disc)
      .value("Plane", LayerBlueprintNode::LayerType::Plane);

  addContextManagerProtocol(layerNode);

  addNodeMethods(
      {"Layer", "addLayer"},
      [](BlueprintNode& self, const std::string& name) {
        auto child = std::make_shared<LayerBlueprintNode>(name);
        self.addChild(child);
        return child;
      },
      py::arg("name"));

  auto geoIdNode =
      py::class_<GeometryIdentifierBlueprintNode, BlueprintNode,
                 std::shared_ptr<GeometryIdentifierBlueprintNode>>(
          m, "GeometryIdentifierBlueprintNode")
          .def(py::init<>())
          .def("setLayerIdTo", &GeometryIdentifierBlueprintNode::setLayerIdTo,
               py::arg("value"))
          .def("incrementLayerIds",
               &GeometryIdentifierBlueprintNode::incrementLayerIds,
               py::arg("start") = 0)
          .def("setDirectChildVolumeIdTo",
               &GeometryIdentifierBlueprintNode::setDirectChildVolumeIdTo,
               py::arg("value"), py::return_value_policy::reference_internal)
          .def("setAllVolumeIdsTo",
               &GeometryIdentifierBlueprintNode::setAllVolumeIdsTo,
               py::arg("value"))
          // Need to do some massaging to avoid copy issues
          .def(
              "sortBy",
              [](GeometryIdentifierBlueprintNode& self,
                 const py::function& func) -> GeometryIdentifierBlueprintNode& {
                if (func.is_none()) {
                  throw std::invalid_argument(
                      "sortBy requires a comparison function");
                }
                return self.sortBy(
                    [func](const TrackingVolume& a, const TrackingVolume& b) {
                      return func(&a, &b).cast<bool>();
                    });
              },
              py::arg("compare"));

  auto geoIdFactory = [](BlueprintNode& self) {
    auto child = std::make_shared<GeometryIdentifierBlueprintNode>();
    self.addChild(child);
    return child;
  };

  addNodeMethods({"GeometryIdentifier", "withGeometryIdentifier"},
                 geoIdFactory);
  addContextManagerProtocol(geoIdNode);

  // TEMPORARY
  m.def("pseudoNavigation", &pseudoNavigation, "trackingGeometry"_a, "gctx"_a,
        "path"_a, "runs"_a, "substepsPerCm"_a = 2,
        "etaRange"_a = std::pair{-4.5, 4.5}, "logLevel"_a = Logging::INFO);
}

}  // namespace ActsPython
