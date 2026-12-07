// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Local include(s).
#include "traccc/seeding/device/peak_filter.hpp"

#include <stdexcept>
#include <string>

namespace traccc::device {

void peak_filter::operator()(const double*, const double*, unsigned int,
                             double*) const {
  throw std::runtime_error(
      "The Hough peak filter requires float scalar precision");
}

}  // namespace traccc::device

#ifndef TRACCC_USE_ONNXRUNTIME

namespace traccc::device {

peak_filter::peak_filter(const std::string&, int, void*) {}

void peak_filter::operator()(const float*, const float*, unsigned int,
                             float*) const {
  throw std::runtime_error(
      "The Hough seeder needs ONNX Runtime, build with ACTS_BUILD_PLUGIN_ONNX");
}

}  // namespace traccc::device

#else

// ONNX Runtime include(s).
#include <onnxruntime_cxx_api.h>

// System include(s).
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace traccc::device {
namespace {

/// Largest batch per network call, bounds the engine memory
constexpr unsigned int max_batch = 1024;

#if ORT_API_VERSION < 16
Ort::SessionOptions tensorrt_options(const int, void*) {
  throw std::runtime_error(
      "The Hough peak filter requires ONNX Runtime >= 1.16 for "
      "user_compute_stream");
}
#else
std::string profile_shape(const unsigned int batch) {
  const std::string n = std::to_string(batch);
  return "image:" + n + "x32x32x1,positions:" + n + "x1";
}

Ort::SessionOptions tensorrt_options(const int device_id, void* stream) {
  const std::string dev = std::to_string(device_id);
  const std::string min_shape = profile_shape(1);
  const std::string max_shape = profile_shape(max_batch);

  // trt_int8_enable requires a pre-quantised (Q/DQ) ONNX model.
  const std::array keys{"device_id",
                        "trt_int8_enable",
                        "trt_engine_cache_enable",
                        "trt_profile_min_shapes",
                        "trt_profile_opt_shapes",
                        "trt_profile_max_shapes"};
  const std::array values{
      dev.c_str(),      "1", "1", min_shape.c_str(), max_shape.c_str(),
      max_shape.c_str()};

  const auto& api = Ort::GetApi();
  OrtTensorRTProviderOptionsV2* trt_raw = nullptr;
  Ort::ThrowOnError(api.CreateTensorRTProviderOptions(&trt_raw));
  const std::unique_ptr<OrtTensorRTProviderOptionsV2,
                        decltype(api.ReleaseTensorRTProviderOptions)>
      trt_options(trt_raw, api.ReleaseTensorRTProviderOptions);
  Ort::ThrowOnError(api.UpdateTensorRTProviderOptions(
      trt_options.get(), keys.data(), values.data(), keys.size()));
  Ort::ThrowOnError(api.UpdateTensorRTProviderOptionsWithValue(
      trt_options.get(), "user_compute_stream", stream));

  Ort::SessionOptions options;
  options.AppendExecutionProvider_TensorRT_V2(*trt_options);
  return options;
}
#endif

void check_model_inputs(const Ort::Session& session) {
  Ort::AllocatorWithDefaultOptions allocator;
  bool found_image = false;
  bool found_positions = false;
  for (std::size_t i = 0; i < session.GetInputCount(); ++i) {
    const auto name = session.GetInputNameAllocated(i, allocator);
    const std::vector<std::int64_t> dims =
        session.GetInputTypeInfo(i).GetTensorTypeAndShapeInfo().GetShape();
    const std::string input_name(name.get());
    if (input_name == "image") {
      found_image = true;
      if (dims.size() != 4 || dims[0] != -1 || dims[1] != 32 || dims[2] != 32 ||
          dims[3] != 1) {
        throw std::invalid_argument(
            "Peak filter input 'image' must have shape [N, 32, 32, 1]");
      }
    }
    if (input_name == "positions") {
      found_positions = true;
      if (dims.size() != 2 || dims[0] != -1 || dims[1] != 1) {
        throw std::invalid_argument(
            "Peak filter input 'positions' must have shape [N, 1]");
      }
    }
  }
  if (!found_image || !found_positions) {
    throw std::invalid_argument(
        "Peak filter model needs inputs 'image' and 'positions'");
  }
}

}  // namespace

struct peak_filter::impl {
  Ort::Env env{ORT_LOGGING_LEVEL_WARNING, "traccc hough peak filter"};
  Ort::Session session{nullptr};
  Ort::MemoryInfo memory;

  explicit impl(const int device_id)
      : memory("Cuda", OrtDeviceAllocator, device_id, OrtMemTypeDefault) {}
};

peak_filter::peak_filter(const std::string& model_path, const int device_id,
                         void* stream) {
  if (model_path.empty()) {
    return;
  }
  if (stream == nullptr) {
    throw std::invalid_argument(
        "The Hough peak filter requires a non-null CUDA stream");
  }
  m_impl = std::make_shared<impl>(device_id);
  m_impl->session = Ort::Session(m_impl->env, model_path.c_str(),
                                 tensorrt_options(device_id, stream));
  check_model_inputs(m_impl->session);
}

void peak_filter::operator()(const float* images, const float* positions,
                             const unsigned int n, float* scores) const {
  if (!m_impl) {
    throw std::runtime_error("The Hough seeder needs a peak filter model");
  }

  for (unsigned int first = 0; first < n; first += max_batch) {
    const unsigned int count = std::min(max_batch, n - first);
    const std::size_t img_offset = static_cast<std::size_t>(first) * image_size;
    const std::size_t img_count = static_cast<std::size_t>(count) * image_size;
    const std::size_t score_offset = 2 * static_cast<std::size_t>(first);
    const std::size_t score_count = 2 * static_cast<std::size_t>(count);

    const std::array<std::int64_t, 4> image_shape{count, 32, 32, 1};
    const std::array<std::int64_t, 2> position_shape{count, 1};
    const std::array<std::int64_t, 2> score_shape{count, 2};

    Ort::Value image = Ort::Value::CreateTensor<float>(
        m_impl->memory, const_cast<float*>(images) + img_offset, img_count,
        image_shape.data(), image_shape.size());
    Ort::Value position = Ort::Value::CreateTensor<float>(
        m_impl->memory, const_cast<float*>(positions) + first, count,
        position_shape.data(), position_shape.size());
    Ort::Value score = Ort::Value::CreateTensor<float>(
        m_impl->memory, scores + score_offset, score_count, score_shape.data(),
        score_shape.size());

    Ort::IoBinding binding(m_impl->session);
    binding.BindInput("image", image);
    binding.BindInput("positions", position);
    binding.BindOutput("out", score);
    m_impl->session.Run(Ort::RunOptions{nullptr}, binding);
  }
}

}  // namespace traccc::device

#endif
