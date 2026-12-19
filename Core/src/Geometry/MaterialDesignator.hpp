// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Geometry/CuboidPortalShell.hpp"
#include "Acts/Geometry/CuboidVolumeBounds.hpp"
#include "Acts/Geometry/CylinderPortalShell.hpp"
#include "Acts/Geometry/CylinderVolumeBounds.hpp"
#include "Acts/Geometry/DiamondPortalShell.hpp"
#include "Acts/Geometry/DiamondVolumeBounds.hpp"
#include "Acts/Geometry/TrapezoidPortalShell.hpp"
#include "Acts/Geometry/TrapezoidVolumeBounds.hpp"
#include "Acts/Material/HomogeneousSurfaceMaterial.hpp"
#include "Acts/Material/ProtoSurfaceMaterial.hpp"
#include "Acts/Utilities/AxisSpec.hpp"
#include "Acts/Utilities/MultiAxisSpec.hpp"

#include <format>
#include <regex>
#include <sstream>
#include <string>
#include <variant>

#include <boost/core/demangle.hpp>

namespace Acts::detail {

const std::regex kPortalShellRegex{R"((\w+)PortalShell$)"};

/// Extract the shape name from a portal shell type name, e.g.
/// "Acts::CuboidPortalShell" -> "Cuboid". Falls back to full demangled name if
/// the "PortalShell" suffix is not found.
inline std::string portalShellShapeName(const std::type_info& type) {
  std::string full = boost::core::demangle(type.name());

  if (std::smatch match; std::regex_search(full, match, kPortalShellRegex)) {
    return match[1].str();
  }
  return full;
}

template <typename face_enum_t, typename shell_type_t>
class ProtoDesignator {
 public:
  using Face = face_enum_t;
  using ShellType = shell_type_t;

  ProtoDesignator(Face face, const AxisSpec& loc0, const AxisSpec& loc1,
                  const std::string& prefix,
                  std::optional<std::string> materialKey,
                  MaterialAveraging averaging) {
    if (materialKey && materialKey->empty()) {
      throw std::invalid_argument(prefix + "Material key must not be empty");
    }
    auto [expected0, expected1] = expectedDirections(face, prefix);
    validateDuplicate(face, prefix);
    m_binning.emplace_back(
        face,
        MultiAxisSpec2D({validateAxis(loc0, expected0, face, prefix),
                         validateAxis(loc1, expected1, face, prefix)}),
        std::move(materialKey), averaging);
  }

  std::string label() const {
    return std::format("{}ProtoDesignator",
                       portalShellShapeName(typeid(ShellType)));
  }

  void apply(PortalShellBase& shell, const Logger& logger,
             const std::string& prefix) const {
    auto* concreteShell = dynamic_cast<ShellType*>(&shell);
    if (concreteShell == nullptr) {
      throw std::invalid_argument(prefix +
                                  portalShellShapeName(typeid(ShellType)) +
                                  " faces must use a valid face");
    }

    ACTS_DEBUG(prefix << "Binning is set to compatible type");

    for (const auto& [face, binning, key, averaging] : m_binning) {
      auto* portal = concreteShell->portal(face).get();
      if (portal == nullptr) {
        ACTS_ERROR(prefix << "Portal is nullptr");
        throw std::runtime_error("Portal is nullptr");
      }

      ACTS_DEBUG(prefix << "Assigning material with binning: " << binning
                        << " to face " << face);

      portal->surface().assignSurfaceMaterial(
          std::make_shared<ProtoGridSurfaceMaterial>(
              binning, MappingType::Default, key, averaging));
    }
  }

  void graphvizLabel(std::ostream& os) const {
    os << "<br/><i>" << portalShellShapeName(typeid(ShellType))
       << " Binning</i>";
    for (const auto& [face, binning, key, averaging] : m_binning) {
      os << "<br/> at: " << face;
      for (std::size_t i = 0; i < binning.size(); ++i) {
        const AxisSpec& axisSpec = binning.axisSpec(i);
        os << (i == 0 ? ": " : ", ") << *axisSpec.direction() << "="
           << axisSpec.nBins();
      }
    }
  }

  ProtoDesignator merged(const ProtoDesignator& other) const {
    for (const auto& entry : other.m_binning) {
      validateDuplicate(std::get<0>(entry), "MaterialDesignator: ");
    }
    ProtoDesignator result = *this;
    std::ranges::copy(other.m_binning, std::back_inserter(result.m_binning));
    return result;
  }

 private:
  std::pair<AxisDirection, AxisDirection> expectedDirections(
      Face face, const std::string& prefix) const {
    using enum AxisDirection;

    if constexpr (std::is_same_v<ShellType, CylinderPortalShell>) {
      using enum CylinderVolumeBounds::Face;
      switch (face) {
        case NegativeDisc:
        case PositiveDisc:
          return {AxisR, AxisPhi};
        case OuterCylinder:
        case InnerCylinder:
          return {AxisRPhi, AxisZ};
        case NegativePhiPlane:
        case PositivePhiPlane:
          throw std::invalid_argument(prefix +
                                      "Phi plane faces are not supported");
        default:
          throw std::invalid_argument(prefix + "Unknown face type");
      }
    } else if constexpr (std::is_same_v<ShellType, CuboidPortalShell>) {
      return {AxisX, AxisY};
    } else {
      static_assert(std::is_same_v<ShellType, void>, "Unknown shell type");
    }
  }

  AxisSpec validateAxis(const AxisSpec& axisSpec, AxisDirection expected,
                        Face face, const std::string& prefix) const {
    // A spec equals its own deferred counterpart exactly when it fixes
    // nothing but the binning structure
    if (axisSpec.toDeferred() != axisSpec) {
      throw std::invalid_argument(
          prefix +
          "Material binning must leave range and boundary type to the "
          "surface, they are determined from its bounds");
    }
    if (axisSpec.direction().has_value() && axisSpec.direction() != expected) {
      std::stringstream ss;
      ss << prefix << "Face " << face << " must be binned along "
         << axisDirectionName(expected) << ", got "
         << axisDirectionName(*axisSpec.direction());
      throw std::invalid_argument(ss.str());
    }
    return axisSpec.withDirection(expected);
  }

  void validateDuplicate(Face face, const std::string& prefix) const {
    if (std::ranges::find_if(m_binning, [&](const auto& bin) {
          return std::get<0>(bin) == face;
        }) != m_binning.end()) {
      throw std::invalid_argument(prefix +
                                  portalShellShapeName(typeid(ShellType)) +
                                  " face already configured");
    }
  }

  std::vector<std::tuple<Face, MultiAxisSpec2D, std::optional<std::string>,
                         MaterialAveraging>>
      m_binning;
};

using CylinderProtoDesignator =
    ProtoDesignator<CylinderVolumeBounds::Face, CylinderPortalShell>;
using CuboidProtoDesignator =
    ProtoDesignator<CuboidVolumeBounds::Face, CuboidPortalShell>;

template <typename face_enum_t, typename shell_type_t>
class ISurfaceMaterialDesignator {
 public:
  using FaceType = face_enum_t;
  using ShellType = shell_type_t;

  ISurfaceMaterialDesignator(FaceType face,
                             std::shared_ptr<const ISurfaceMaterial> material) {
    m_materials.emplace_back(face, std::move(material));
  }

  std::string label() const {
    return std::format("{} ISurfaceMaterialDesignator",
                       portalShellShapeName(typeid(ShellType)));
  }

  void apply(PortalShellBase& shell, const Logger& logger,
             const std::string& prefix) const {
    auto* concreteShell = dynamic_cast<ShellType*>(&shell);
    if (concreteShell == nullptr) {
      ACTS_ERROR(prefix << "Concrete shell type mismatch: configured for "
                        << portalShellShapeName(typeid(ShellType))
                        << " but received "
                        << portalShellShapeName(typeid(shell)));

      throw std::invalid_argument(prefix + "Concrete shell type mismatch");
    }

    for (const auto& [face, material] : m_materials) {
      auto* portal = concreteShell->portal(face).get();
      if (portal == nullptr) {
        ACTS_ERROR(prefix << "Portal is nullptr");
        throw std::runtime_error("Portal is nullptr");
      }

      portal->surface().assignSurfaceMaterial(material);
    }
  }

  void graphvizLabel(std::ostream& os) const {
    os << "<br/><i>Homog. " << portalShellShapeName(typeid(ShellType))
       << " material</i>";
    for (const auto& [face, material] : m_materials) {
      os << "<br/> at: " << face;
    }
  }

  ISurfaceMaterialDesignator merged(
      const ISurfaceMaterialDesignator& other) const {
    ISurfaceMaterialDesignator result = *this;
    std::ranges::copy(other.m_materials,
                      std::back_inserter(result.m_materials));
    return result;
  }

 private:
  std::vector<std::pair<FaceType, std::shared_ptr<const ISurfaceMaterial>>>
      m_materials;
};

using CylinderHomogeneousMaterialDesignator =
    ISurfaceMaterialDesignator<CylinderVolumeBounds::Face, CylinderPortalShell>;

using CuboidHomogeneousMaterialDesignator =
    ISurfaceMaterialDesignator<CuboidVolumeBounds::Face, CuboidPortalShell>;

using TrapezoidHomogeneousMaterialDesignator =
    ISurfaceMaterialDesignator<TrapezoidVolumeBounds::Face,
                               TrapezoidPortalShell>;

using DiamondHomogeneousMaterialDesignator =
    ISurfaceMaterialDesignator<DiamondVolumeBounds::Face, DiamondPortalShell>;

/// Type-erased material designator. std::monostate represents the unconfigured
/// (null) state.
using Designator =
    std::variant<std::monostate, CylinderProtoDesignator, CuboidProtoDesignator,
                 CylinderHomogeneousMaterialDesignator,
                 CuboidHomogeneousMaterialDesignator,
                 TrapezoidHomogeneousMaterialDesignator,
                 DiamondHomogeneousMaterialDesignator>;

/// Merge two designators. std::monostate acts as the identity element.
/// Throws if the two active designator types are incompatible (e.g. cylinder
/// proto vs cuboid proto, or proto vs homogeneous).
inline Designator merge(const Designator& a, const Designator& b) {
  return std::visit(
      []<typename X, typename Y>(const X& x, const Y& y) -> Designator {
        if constexpr (std::is_same_v<X, std::monostate>) {
          return y;
        } else if constexpr (std::is_same_v<Y, std::monostate>) {
          return x;
        } else if constexpr (std::is_same_v<X, Y>) {
          return x.merged(y);
        } else {
          throw std::runtime_error(
              std::format("MaterialDesignator: Merging of {} with {} is not "
                          "supported. This means you are trying to configure "
                          "the same face with different binning or materials. "
                          "Please check your configuration.",
                          x.label(), y.label()));
        }
      },
      a, b);
}

/// Apply a designator to a portal shell.
inline void apply(const Designator& d, PortalShellBase& shell,
                  const Logger& logger, const std::string& prefix) {
  std::visit(
      [&]<typename T>(const T& des) {
        if constexpr (std::is_same_v<T, std::monostate>) {
          ACTS_WARNING(prefix << "MaterialDesignator was not configured with "
                              << "any material designation! Check your "
                              << "configuration.");
        } else {
          des.apply(shell, logger, prefix);
        }
      },
      d);
}

/// Write a Graphviz label for a designator to an output stream.
inline void graphvizLabel(const Designator& d, std::ostream& os) {
  std::visit(
      [&]<typename T>(const T& des) {
        if constexpr (std::is_same_v<T, std::monostate>) {
          os << "<br/><i>NullDesignator</i>";
        } else {
          des.graphvizLabel(os);
        }
      },
      d);
}

}  // namespace Acts::detail
