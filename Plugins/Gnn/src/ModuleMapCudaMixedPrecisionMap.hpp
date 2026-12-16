// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

/// The module map on the device, for ModuleMapCudaMixedPrecision.
///
/// The ModuleMapGraph headers define non-inline functions and kernels, so they
/// can only be included in one translation unit, ModuleMapCuda.cu. The module
/// map is therefore read and copied to the device there, and handed to
/// ModuleMapCudaMixedPrecision.cu as plain device pointers. This header must
/// not include any ModuleMapGraph header.
namespace ActsPlugins::detail::moduleMapMixedPrecision {

/// Device pointers to the cuts of one set of module doublets
struct DeviceDoublets {
  int size = 0;
  int *module1 = nullptr;
  int *module2 = nullptr;
  float *z0Min = nullptr;
  float *z0Max = nullptr;
  float *dphiMin = nullptr;
  float *dphiMax = nullptr;
  float *phiSlopeMin = nullptr;
  float *phiSlopeMax = nullptr;
  float *detaMin = nullptr;
  float *detaMax = nullptr;
};

/// Device pointers to the triplet cuts
struct DeviceTriplets {
  int size = 0;
  int *module12Map = nullptr;
  int *module23Map = nullptr;
  DeviceDoublets module12;
  DeviceDoublets module23;
  float *diffDydxMin = nullptr;
  float *diffDydxMax = nullptr;
  float *diffDzdrMin = nullptr;
  float *diffDzdrMax = nullptr;
};

/// The module map on the device. The pointers stay valid as long as `owner`
/// is alive.
struct DeviceModuleMap {
  /// Owns the ModuleMapGraph objects that hold the device memory
  std::shared_ptr<void> owner;
  DeviceDoublets doublets;
  DeviceTriplets triplets;
  /// Module identifier and module index of each module, on the host
  std::vector<std::pair<std::uint64_t, int>> modules;
};

/// Reads the module map from `path` and copies it to the current device.
/// Defined in ModuleMapCuda.cu. Throws if the module map cannot be read.
DeviceModuleMap loadDeviceModuleMap(const std::string &path);

}  // namespace ActsPlugins::detail::moduleMapMixedPrecision
