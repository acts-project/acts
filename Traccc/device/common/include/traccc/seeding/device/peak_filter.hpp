// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// System include(s).
#include <memory>
#include <string>

namespace traccc::device {

/// Hough seeding peak filter network, run with ONNX Runtime on GPU memory
///
/// The model takes device pointers to float images [n, 32, 32, 1] and
/// positions [n, 1], and writes float scores [n, 2] to device memory.
///
class peak_filter {
 public:
  static constexpr unsigned int image_size = 32 * 32;

  peak_filter(const std::string& model_path, int device_id, void* stream);

  void operator()(const float* images, const float* positions, unsigned int n,
                  float* scores) const;
  void operator()(const double* images, const double* positions, unsigned int n,
                  double* scores) const;

 private:
  struct impl;
  std::shared_ptr<impl> m_impl;
};

}  // namespace traccc::device
