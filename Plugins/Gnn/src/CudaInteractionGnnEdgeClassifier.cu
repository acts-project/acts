// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "ActsPlugins/Gnn/CudaInteractionGnnEdgeClassifier.hpp"
#include "ActsPlugins/Gnn/Tensor.hpp"
#include "ActsPlugins/Gnn/detail/CudaUtils.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory_resource>
#include <mutex>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

#include <cub/device/device_radix_sort.cuh>
#include <cuda_fp16.h>
#include <cuda_runtime.h>
#include <mma.h>
#include <thrust/binary_search.h>
#include <thrust/execution_policy.h>
#include <thrust/iterator/counting_iterator.h>
#include <vecmem/containers/data/vector_buffer.hpp>
#include <vecmem/containers/data/vector_view.hpp>
#include <vecmem/memory/cuda/device_memory_resource.hpp>
#include <vecmem/utils/copy.hpp>

#include "CudaStream.hpp"

namespace ActsPlugins {

namespace {

using namespace nvcuda;

// ---------------------------------------------------------------------------
// Weight file
// ---------------------------------------------------------------------------

/// Hidden size the kernels are compiled for.
constexpr int kHiddenSize = 32;
/// Input feature counts the encoder kernels are compiled for.
constexpr int kNodeFeatures = 4;
constexpr int kEdgeFeatures = 6;

constexpr std::string_view kWeightFileMagic = "IGNNW001";

/// Header of the weight file, after the magic.
struct WeightFileHeader {
  std::uint32_t hiddenSize = 0;
  std::uint32_t nRounds = 0;
  std::uint32_t nNodeFeatures = 0;
  std::uint32_t nEdgeFeatures = 0;
};
static_assert(sizeof(WeightFileHeader) == 4 * sizeof(std::uint32_t));

/// Header of each linear layer in the weight file.
struct LayerHeader {
  std::uint32_t nOut = 0;
  std::uint32_t nIn = 0;
};
static_assert(sizeof(LayerHeader) == 2 * sizeof(std::uint32_t));

/// Reads trivially copyable values from a binary stream.
template <typename T, std::size_t N>
  requires std::is_trivially_copyable_v<T>
std::istream &readRaw(std::istream &in, std::span<T, N> values) {
  return in.read(reinterpret_cast<char *>(values.data()), values.size_bytes());
}

/// Reads a trivially copyable value from a binary stream.
template <typename T>
  requires std::is_trivially_copyable_v<T>
std::istream &readRaw(std::istream &in, T &value) {
  return readRaw(in, std::span<T, 1>(&value, 1));
}

struct LinearLayer {
  std::uint32_t nOut = 0;
  std::uint32_t nIn = 0;
  std::vector<float> weight;  // [nOut][nIn], PyTorch layout
  std::vector<float> bias;    // [nOut]
};

/// Layers in file order: node encoder (3), edge encoder (3), edge network of
/// each round (3 each), node network of each round but the last (3 each),
/// head (decoder, output transform 0 and 3).
struct ModelWeights {
  std::uint32_t nRounds = 0;
  std::vector<LinearLayer> layers;

  std::size_t nodeEncoderIndex() const { return 0; }
  std::size_t edgeEncoderIndex() const { return 3; }
  std::size_t edgeNetIndex(std::uint32_t round) const { return 6 + 3 * round; }
  std::size_t nodeNetIndex(std::uint32_t round) const {
    return 6 + 3 * nRounds + 3 * round;
  }
  std::size_t headIndex() const { return 6 + 3 * nRounds + 3 * (nRounds - 1); }
};

ModelWeights readWeights(const std::string &path) {
  std::ifstream file(path, std::ios::binary);
  if (!std::filesystem::is_regular_file(path) || !file) {
    throw std::runtime_error("Cannot open GNN weight file " + path);
  }
  std::array<char, kWeightFileMagic.size()> magic{};
  readRaw(file, std::span(magic));
  if (!file ||
      std::string_view(magic.data(), magic.size()) != kWeightFileMagic) {
    throw std::runtime_error(path + " is not an InteractionGNN weight file");
  }
  WeightFileHeader header;
  if (!readRaw(file, header)) {
    throw std::runtime_error("Truncated GNN weight file " + path);
  }
  if (header.hiddenSize != kHiddenSize ||
      header.nNodeFeatures != kNodeFeatures ||
      header.nEdgeFeatures != kEdgeFeatures || header.nRounds < 1) {
    throw std::runtime_error(
        "Unsupported InteractionGNN in " + path +
        ": hidden=" + std::to_string(header.hiddenSize) +
        " rounds=" + std::to_string(header.nRounds) +
        " nodeFeatures=" + std::to_string(header.nNodeFeatures) +
        " edgeFeatures=" + std::to_string(header.nEdgeFeatures) +
        " (supported: hidden=" + std::to_string(kHiddenSize) +
        " nodeFeatures=" + std::to_string(kNodeFeatures) +
        " edgeFeatures=" + std::to_string(kEdgeFeatures) + ")");
  }
  ModelWeights model;
  model.nRounds = header.nRounds;
  LayerHeader layerHeader;
  while (readRaw(file, layerHeader)) {
    LinearLayer layer;
    layer.nOut = layerHeader.nOut;
    layer.nIn = layerHeader.nIn;
    layer.weight.resize(std::size_t{layer.nOut} * layer.nIn);
    layer.bias.resize(layer.nOut);
    readRaw(file, std::span(layer.weight));
    readRaw(file, std::span(layer.bias));
    if (!file) {
      throw std::runtime_error("Truncated GNN weight file " + path);
    }
    model.layers.push_back(std::move(layer));
  }
  if (model.layers.size() != model.headIndex() + 3) {
    throw std::runtime_error("GNN weight file " + path + " has " +
                             std::to_string(model.layers.size()) +
                             " layers, expected " +
                             std::to_string(model.headIndex() + 3));
  }
  auto check = [&](std::size_t index, std::uint32_t nOut, std::uint32_t nIn) {
    const auto &layer = model.layers[index];
    if (layer.nOut != nOut || layer.nIn != nIn) {
      throw std::runtime_error(
          "GNN weight file " + path + ": layer " + std::to_string(index) +
          " is " + std::to_string(layer.nOut) + "x" +
          std::to_string(layer.nIn) + ", expected " + std::to_string(nOut) +
          "x" + std::to_string(nIn));
    }
  };
  check(model.nodeEncoderIndex(), kHiddenSize, kNodeFeatures);
  check(model.edgeEncoderIndex(), kHiddenSize, kEdgeFeatures);
  for (std::size_t i = 1; i < 3; ++i) {
    check(model.nodeEncoderIndex() + i, kHiddenSize, kHiddenSize);
    check(model.edgeEncoderIndex() + i, kHiddenSize, kHiddenSize);
  }
  for (std::uint32_t round = 0; round < model.nRounds; ++round) {
    check(model.edgeNetIndex(round), kHiddenSize, 6 * kHiddenSize);
    check(model.edgeNetIndex(round) + 1, kHiddenSize, kHiddenSize);
    check(model.edgeNetIndex(round) + 2, kHiddenSize, kHiddenSize);
  }
  for (std::uint32_t round = 0; round + 1 < model.nRounds; ++round) {
    check(model.nodeNetIndex(round), kHiddenSize, 4 * kHiddenSize);
    check(model.nodeNetIndex(round) + 1, kHiddenSize, kHiddenSize);
    check(model.nodeNetIndex(round) + 2, kHiddenSize, kHiddenSize);
  }
  check(model.headIndex(), kHiddenSize, kHiddenSize);
  check(model.headIndex() + 1, kHiddenSize, kHiddenSize);
  check(model.headIndex() + 2, 1, kHiddenSize);
  return model;
}

// ---------------------------------------------------------------------------
// fp32 helpers (encoders, one thread per row)
// ---------------------------------------------------------------------------

/// Number of floats of a linear layer in the fp32 device layout: the
/// transposed weight [nIn][nOut], then the bias [nOut].
__host__ __device__ constexpr int linearLayerSize(int nIn, int nOut) {
  return nIn * nOut + nOut;
}

/// out = weight^T . in + bias, with weight and bias in the fp32 device layout.
template <int nIn>
__device__ __forceinline__ void denseLayer(float (&out)[kHiddenSize],
                                           const float *__restrict__ weight,
                                           const float (&in)[nIn]) {
  const float *bias = weight + nIn * kHiddenSize;
#pragma unroll
  for (int j = 0; j < kHiddenSize; ++j) {
    out[j] = bias[j];
  }
#pragma unroll
  for (int k = 0; k < nIn; ++k) {
    const float value = in[k];
#pragma unroll
    for (int j = 0; j < kHiddenSize; ++j) {
      out[j] = fmaf(weight[k * kHiddenSize + j], value, out[j]);
    }
  }
}

/// LayerNorm (no affine parameters) followed by ReLU.
__device__ __forceinline__ void layerNormRelu(float (&values)[kHiddenSize]) {
  float mean = 0.f;
#pragma unroll
  for (int j = 0; j < kHiddenSize; ++j) {
    mean += values[j];
  }
  mean *= 1.f / kHiddenSize;
  float variance = 0.f;
#pragma unroll
  for (int j = 0; j < kHiddenSize; ++j) {
    const float diff = values[j] - mean;
    variance = fmaf(diff, diff, variance);
  }
  const float invStd = rsqrtf(variance * (1.f / kHiddenSize) + 1e-5f);
#pragma unroll
  for (int j = 0; j < kHiddenSize; ++j) {
    values[j] = fmaxf((values[j] - mean) * invStd, 0.f);
  }
}

/// The rest of an MLP after its first linear layer: LayerNorm-ReLU,
/// Linear-LayerNorm-ReLU, Linear-ReLU. weight points at the second layer.
__device__ __forceinline__ void mlpTail(float (&values)[kHiddenSize],
                                        const float *__restrict__ weight) {
  float hidden[kHiddenSize];
  layerNormRelu(values);
  denseLayer<kHiddenSize>(hidden, weight, values);
  layerNormRelu(hidden);
  denseLayer<kHiddenSize>(
      values, weight + linearLayerSize(kHiddenSize, kHiddenSize), hidden);
#pragma unroll
  for (int j = 0; j < kHiddenSize; ++j) {
    values[j] = fmaxf(values[j], 0.f);
  }
}

// ---------------------------------------------------------------------------
// Tensor-core helpers. A warp processes a tile of 16 rows (edges or nodes).
// Each lane holds half a row of a 16x32 tile: row = lane / 2, columns
// col0 .. col0 + 15 with col0 = 0 or 16.
// ---------------------------------------------------------------------------

/// Rows of a tile, set by the wmma fragment shape.
constexpr int kTileRows = 16;
/// Upper bound of the warps per block, used for the launch bounds.
constexpr int kMaxWarpsPerBlock = 8;
constexpr int kMaxThreadsPerBlock = kMaxWarpsPerBlock * 32;

/// Row strides (in elements) of the per-warp staging tiles in shared memory.
/// The padding beyond the row length avoids shared memory bank conflicts.
/// fp32 result of a matrix product: [16][kResultStride]
constexpr int kResultStride = kHiddenSize + 4;
/// fp16 input of the next layer in the edge kernel: [16][kEdgeInputStride]
constexpr int kEdgeInputStride = kHiddenSize + 8;
/// fp16 input of the node kernel, [in sum, out sum, h, hEnc]:
/// [16][kNodeInputStride]
constexpr int kNodeInputStride = 4 * kHiddenSize + 8;
constexpr int kResultTileBytes = kTileRows * kResultStride * sizeof(float);
constexpr int kEdgeInputTileBytes = kTileRows * kEdgeInputStride * sizeof(half);
constexpr int kNodeInputTileBytes = kTileRows * kNodeInputStride * sizeof(half);
static_assert(kResultTileBytes % 128 == 0 &&
                  (kResultTileBytes + kEdgeInputTileBytes) % 128 == 0 &&
                  (kResultTileBytes + kNodeInputTileBytes) % 128 == 0,
              "staging tiles must keep 128-byte alignment");

/// Number of fp16 weights in the shared memory weight blocks.
/// Edge network: first layer for [e, eEnc] [2H][H], second and third [H][H]
constexpr int kEdgeNetWeightCount = 4 * kHiddenSize * kHiddenSize;
/// Node network: first layer [4H][H], second and third [H][H]
constexpr int kNodeNetWeightCount = 6 * kHiddenSize * kHiddenSize;
/// Node projections: first edge layer for [h, hEnc] of the source node
/// [2H][H] and of the destination node [2H][H]
constexpr int kProjectionWeightCount = 4 * kHiddenSize * kHiddenSize;
/// Head: decoder [H][H], output transform 0 [H][H]
constexpr int kHeadWeightCount = 2 * kHiddenSize * kHiddenSize;
static_assert((kEdgeNetWeightCount * sizeof(half)) % 128 == 0 &&
                  (kNodeNetWeightCount * sizeof(half)) % 128 == 0 &&
                  (kProjectionWeightCount * sizeof(half)) % 128 == 0 &&
                  (kHeadWeightCount * sizeof(half)) % 128 == 0,
              "weight blocks must keep 128-byte alignment");

/// Number of fp32 biases in shared memory.
/// Three layers of an edge or node network
constexpr int kNetBiasCount = 3 * kHiddenSize;
/// Head: decoder bias, output transform 0 bias, then the weight and bias of
/// the last layer (one output)
constexpr int kHeadBiasCount = 3 * kHiddenSize + 1;
constexpr int kDecoderBiasOffset = kNetBiasCount;
constexpr int kOutputBiasOffset = kNetBiasCount + kHiddenSize;
constexpr int kLastWeightOffset = kNetBiasCount + 2 * kHiddenSize;
constexpr int kLastBiasOffset = kNetBiasCount + 3 * kHiddenSize;

__host__ __device__ constexpr int roundUp(int x, int multiple) {
  return (x + multiple - 1) / multiple * multiple;
}

/// Floats reserved for the biases, rounded up so that the staging tiles after
/// them keep 128-byte alignment.
constexpr int kFloatsPer128Bytes = 128 / sizeof(float);
__host__ __device__ constexpr int edgeBiasSlots(bool withHead) {
  return roundUp(kNetBiasCount + (withHead ? kHeadBiasCount : 0),
                 kFloatsPer128Bytes);
}
constexpr int kNodeBiasSlots = roundUp(kNetBiasCount, kFloatsPer128Bytes);

using FragmentInput =
    wmma::fragment<wmma::matrix_a, 16, 16, 16, half, wmma::row_major>;
using FragmentWeight =
    wmma::fragment<wmma::matrix_b, 16, 16, 16, half, wmma::row_major>;
using FragmentResult = wmma::fragment<wmma::accumulator, 16, 16, 16, float>;

/// result += input[16][K] . weight[K][32], in chunks of 16 columns of input
template <int K>
__device__ __forceinline__ void multiplyAccumulate(FragmentResult &resultLeft,
                                                   FragmentResult &resultRight,
                                                   const half *input,
                                                   int inputStride,
                                                   const half *weight) {
#pragma unroll
  for (int chunk = 0; chunk < K / 16; ++chunk) {
    FragmentInput inputChunk;
    wmma::load_matrix_sync(inputChunk, input + chunk * 16, inputStride);
    const half *weightChunk = weight + chunk * 16 * kHiddenSize;
    FragmentWeight weightLeft;
    FragmentWeight weightRight;
    wmma::load_matrix_sync(weightLeft, weightChunk, kHiddenSize);
    wmma::load_matrix_sync(weightRight, weightChunk + 16, kHiddenSize);
    wmma::mma_sync(resultLeft, inputChunk, weightLeft, resultLeft);
    wmma::mma_sync(resultRight, inputChunk, weightRight, resultRight);
  }
}

__device__ __forceinline__ void storeResult(float *sharedResult,
                                            const FragmentResult &resultLeft,
                                            const FragmentResult &resultRight) {
  wmma::store_matrix_sync(sharedResult, resultLeft, kResultStride,
                          wmma::mem_row_major);
  wmma::store_matrix_sync(sharedResult + 16, resultRight, kResultStride,
                          wmma::mem_row_major);
}

/// sharedResult = input[16][K] . weight[K][32]
template <int K>
__device__ __forceinline__ void matmulTile(float *sharedResult,
                                           const half *input, int inputStride,
                                           const half *weight) {
  FragmentResult resultLeft;
  FragmentResult resultRight;
  wmma::fill_fragment(resultLeft, 0.f);
  wmma::fill_fragment(resultRight, 0.f);
  multiplyAccumulate<K>(resultLeft, resultRight, input, inputStride, weight);
  storeResult(sharedResult, resultLeft, resultRight);
}

/// Loads the 16 values of a lane from the fp32 result tile.
__device__ __forceinline__ void loadResult(float (&values)[16],
                                           const float *sharedResult, int row,
                                           int col0) {
  const auto *rowValues = reinterpret_cast<const float4 *>(
      sharedResult + row * kResultStride + col0);
#pragma unroll
  for (int q = 0; q < 4; ++q) {
    const float4 packed = rowValues[q];
    values[4 * q] = packed.x;
    values[4 * q + 1] = packed.y;
    values[4 * q + 2] = packed.z;
    values[4 * q + 3] = packed.w;
  }
}

__device__ __forceinline__ void addBias16(float (&values)[16],
                                          const float *bias, int col0) {
#pragma unroll
  for (int i = 0; i < 16; ++i) {
    values[i] += bias[col0 + i];
  }
}

__device__ __forceinline__ void relu16(float (&values)[16]) {
#pragma unroll
  for (int i = 0; i < 16; ++i) {
    values[i] = fmaxf(values[i], 0.f);
  }
}

/// LayerNorm over the 32 columns held by a lane pair, then ReLU. All lanes of
/// the warp must call it.
__device__ __forceinline__ void layerNormRelu16(float (&values)[16]) {
  float sum = 0.f;
#pragma unroll
  for (int i = 0; i < 16; ++i) {
    sum += values[i];
  }
  sum += __shfl_xor_sync(0xffffffffu, sum, 1);
  const float mean = sum * (1.f / kHiddenSize);
  float variance = 0.f;
#pragma unroll
  for (int i = 0; i < 16; ++i) {
    const float diff = values[i] - mean;
    variance = fmaf(diff, diff, variance);
  }
  variance += __shfl_xor_sync(0xffffffffu, variance, 1);
  const float invStd = rsqrtf(variance * (1.f / kHiddenSize) + 1e-5f);
#pragma unroll
  for (int i = 0; i < 16; ++i) {
    values[i] = fmaxf((values[i] - mean) * invStd, 0.f);
  }
}

__device__ __forceinline__ void store16h(half *out, const float (&values)[16]) {
  uint4 packed[2];
  auto *pairs = reinterpret_cast<half2 *>(packed);
#pragma unroll
  for (int i = 0; i < 8; ++i) {
    pairs[i] = __floats2half2_rn(values[2 * i], values[2 * i + 1]);
  }
  reinterpret_cast<uint4 *>(out)[0] = packed[0];
  reinterpret_cast<uint4 *>(out)[1] = packed[1];
}

__device__ __forceinline__ void add16h(float (&values)[16], const half *in) {
  uint4 packed[2];
  packed[0] = __ldg(reinterpret_cast<const uint4 *>(in));
  packed[1] = __ldg(reinterpret_cast<const uint4 *>(in) + 1);
  const auto *pairs = reinterpret_cast<const half2 *>(packed);
#pragma unroll
  for (int i = 0; i < 8; ++i) {
    const float2 pair = __half22float2(pairs[i]);
    values[2 * i] += pair.x;
    values[2 * i + 1] += pair.y;
  }
}

__device__ __forceinline__ void copy16h(half *out, const half *in) {
  reinterpret_cast<uint4 *>(out)[0] =
      __ldg(reinterpret_cast<const uint4 *>(in));
  reinterpret_cast<uint4 *>(out)[1] =
      __ldg(reinterpret_cast<const uint4 *>(in) + 1);
}

__device__ __forceinline__ void zero16h(half *out) {
  reinterpret_cast<uint4 *>(out)[0] = make_uint4(0, 0, 0, 0);
  reinterpret_cast<uint4 *>(out)[1] = make_uint4(0, 0, 0, 0);
}

/// Block-wide copy of nBytes (a multiple of 16).
__device__ __forceinline__ void copyBytes(void *out, const void *in,
                                          int nBytes) {
  auto *outVec = reinterpret_cast<uint4 *>(out);
  const auto *inVec = reinterpret_cast<const uint4 *>(in);
  for (int i = threadIdx.x; i < nBytes / 16; i += blockDim.x) {
    outVec[i] = inVec[i];
  }
}

/// Offset of a row in a [rows][kHiddenSize] array.
__device__ __forceinline__ std::size_t rowOffset(int row) {
  return std::size_t{static_cast<unsigned>(row)} * kHiddenSize;
}

// ---------------------------------------------------------------------------
// Kernels
// ---------------------------------------------------------------------------

__global__ void convertEdgeIndex(int nEdges,
                                 const std::int64_t *__restrict__ edgeIndex,
                                 int *__restrict__ src, int *__restrict__ dst,
                                 int *__restrict__ identity) {
  const int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= nEdges) {
    return;
  }
  src[k] = static_cast<int>(edgeIndex[k]);
  dst[k] = static_cast<int>(edgeIndex[static_cast<std::size_t>(nEdges) + k]);
  identity[k] = k;
}

/// out[k] = in[order[k]]
__global__ void gatherEdges(int nEdges, const int *__restrict__ order,
                            const int *__restrict__ in, int *__restrict__ out) {
  const int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= nEdges) {
    return;
  }
  out[k] = in[order[k]];
}

/// Encoder MLP in fp32, one thread per row. Writes the result in fp16 to both
/// encoded and state. inputRow (optional) gives the input row of each output.
template <int nIn>
__global__ void encoderKernel(int nRows, const float *__restrict__ input,
                              const int *__restrict__ inputRow,
                              const float *__restrict__ weights, int nWeights,
                              half *__restrict__ encoded,
                              half *__restrict__ state) {
  extern __shared__ float sharedWeights[];
  for (int i = threadIdx.x; i < nWeights; i += blockDim.x) {
    sharedWeights[i] = weights[i];
  }
  __syncthreads();
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nRows) {
    return;
  }
  const std::size_t row = inputRow != nullptr ? inputRow[i] : i;
  float in[nIn];
#pragma unroll
  for (int k = 0; k < nIn; ++k) {
    in[k] = input[row * nIn + k];
  }
  float out[kHiddenSize];
  denseLayer<nIn>(out, sharedWeights, in);
  mlpTail(out, sharedWeights + linearLayerSize(nIn, kHiddenSize));
  float left[16];
  float right[16];
#pragma unroll
  for (int j = 0; j < 16; ++j) {
    left[j] = out[j];
    right[j] = out[16 + j];
  }
  half *encodedRow = encoded + rowOffset(i);
  half *stateRow = state + rowOffset(i);
  store16h(encodedRow, left);
  store16h(encodedRow + 16, right);
  store16h(stateRow, left);
  store16h(stateRow + 16, right);
}

/// One edge round. Edges are in dst-sorted order. The first layer is
/// edgeWeights . [e, eEnc] + bias + srcProjection[src] + dstProjection[dst].
/// In the last round the head is applied and the logit is written to
/// score[sortedToOriginal[k]]; otherwise the new edge state overwrites
/// edgeState.
template <bool kLast>
__global__ void __launch_bounds__(kMaxThreadsPerBlock) edgeRoundKernel(
    int nEdges, const int *__restrict__ src, const int *__restrict__ dst,
    half *__restrict__ edgeState, const half *__restrict__ edgeEncoded,
    const half *__restrict__ srcProjection,
    const half *__restrict__ dstProjection,
    const half *__restrict__ edgeWeights, const float *__restrict__ edgeBiases,
    const half *__restrict__ headWeights, const float *__restrict__ headBiases,
    const int *__restrict__ sortedToOriginal, float *__restrict__ score) {
  constexpr int nWeights = kEdgeNetWeightCount + (kLast ? kHeadWeightCount : 0);
  extern __shared__ __align__(128) unsigned char sharedRaw[];
  auto *sharedWeights = reinterpret_cast<half *>(sharedRaw);
  auto *sharedBiases = reinterpret_cast<float *>(sharedWeights + nWeights);
  auto *warpTiles =
      reinterpret_cast<unsigned char *>(sharedBiases + edgeBiasSlots(kLast));

  copyBytes(sharedWeights, edgeWeights, kEdgeNetWeightCount * sizeof(half));
  copyBytes(sharedBiases, edgeBiases, kNetBiasCount * sizeof(float));
  if constexpr (kLast) {
    copyBytes(sharedWeights + kEdgeNetWeightCount, headWeights,
              kHeadWeightCount * sizeof(half));
    for (int i = threadIdx.x; i < kHeadBiasCount; i += blockDim.x) {
      sharedBiases[kNetBiasCount + i] = headBiases[i];
    }
  }
  __syncthreads();

  const int nWarps = blockDim.x / 32;
  const int warp = threadIdx.x / 32;
  const int lane = threadIdx.x % 32;
  const int row = lane / 2;
  const int col0 = (lane % 2) * 16;
  unsigned char *warpTile =
      warpTiles + warp * (kResultTileBytes + kEdgeInputTileBytes);
  auto *sharedResult = reinterpret_cast<float *>(warpTile);
  auto *sharedInput = reinterpret_cast<half *>(warpTile + kResultTileBytes);
  half *inputRow = sharedInput + row * kEdgeInputStride;
  const int nTiles = (nEdges + kTileRows - 1) / kTileRows;

  for (int tile = blockIdx.x * nWarps + warp; tile < nTiles;
       tile += gridDim.x * nWarps) {
    const int firstEdge = tile * kTileRows;
    const int k = firstEdge + row;
    const bool valid = k < nEdges;
    float values[16];

    // First layer: the [e, eEnc] part on tensor cores, the node parts from
    // the projections.
    {
      FragmentResult resultLeft;
      FragmentResult resultRight;
      wmma::fill_fragment(resultLeft, 0.f);
      wmma::fill_fragment(resultRight, 0.f);
      multiplyAccumulate<kHiddenSize>(resultLeft, resultRight,
                                      edgeState + rowOffset(firstEdge),
                                      kHiddenSize, sharedWeights);
      multiplyAccumulate<kHiddenSize>(
          resultLeft, resultRight, edgeEncoded + rowOffset(firstEdge),
          kHiddenSize, sharedWeights + kHiddenSize * kHiddenSize);
      storeResult(sharedResult, resultLeft, resultRight);
    }
    __syncwarp();
    loadResult(values, sharedResult, row, col0);
    addBias16(values, sharedBiases, col0);
    if (valid) {
      add16h(values, srcProjection + rowOffset(src[k]) + col0);
      add16h(values, dstProjection + rowOffset(dst[k]) + col0);
    }
    layerNormRelu16(values);
    store16h(inputRow + col0, values);
    __syncwarp();

    matmulTile<kHiddenSize>(sharedResult, sharedInput, kEdgeInputStride,
                            sharedWeights + 2 * kHiddenSize * kHiddenSize);
    __syncwarp();
    loadResult(values, sharedResult, row, col0);
    addBias16(values, sharedBiases + kHiddenSize, col0);
    layerNormRelu16(values);
    store16h(inputRow + col0, values);
    __syncwarp();

    matmulTile<kHiddenSize>(sharedResult, sharedInput, kEdgeInputStride,
                            sharedWeights + 3 * kHiddenSize * kHiddenSize);
    __syncwarp();
    loadResult(values, sharedResult, row, col0);
    addBias16(values, sharedBiases + 2 * kHiddenSize, col0);
    relu16(values);

    if constexpr (!kLast) {
      if (valid) {
        store16h(edgeState + rowOffset(k) + col0, values);
      }
    } else {
      // Decoder: Linear-ReLU. Output transform: Linear-LN-ReLU-Linear(1).
      store16h(inputRow + col0, values);
      __syncwarp();
      matmulTile<kHiddenSize>(sharedResult, sharedInput, kEdgeInputStride,
                              sharedWeights + kEdgeNetWeightCount);
      __syncwarp();
      loadResult(values, sharedResult, row, col0);
      addBias16(values, sharedBiases + kDecoderBiasOffset, col0);
      relu16(values);
      store16h(inputRow + col0, values);
      __syncwarp();
      matmulTile<kHiddenSize>(
          sharedResult, sharedInput, kEdgeInputStride,
          sharedWeights + kEdgeNetWeightCount + kHiddenSize * kHiddenSize);
      __syncwarp();
      loadResult(values, sharedResult, row, col0);
      addBias16(values, sharedBiases + kOutputBiasOffset, col0);
      layerNormRelu16(values);
      float logit = 0.f;
#pragma unroll
      for (int i = 0; i < 16; ++i) {
        logit =
            fmaf(sharedBiases[kLastWeightOffset + col0 + i], values[i], logit);
      }
      logit += __shfl_xor_sync(0xffffffffu, logit, 1);
      if (valid && lane % 2 == 0) {
        score[sortedToOriginal[k]] = logit + sharedBiases[kLastBiasOffset];
      }
    }
    __syncwarp();
  }
}

/// srcProjection = W_src . [h, hEnc] and dstProjection = W_dst . [h, hEnc]
/// for the tile whose [h, hEnc] is in columns 2H .. 4H of sharedInput. All
/// lanes must call it.
__device__ __forceinline__ void projectTile(float *sharedResult,
                                            const half *sharedInput,
                                            const half *sharedProjectionWeights,
                                            int row, int col0, bool valid,
                                            int node,
                                            half *__restrict__ srcProjection,
                                            half *__restrict__ dstProjection) {
  float values[16];
  matmulTile<2 * kHiddenSize>(sharedResult, sharedInput + 2 * kHiddenSize,
                              kNodeInputStride, sharedProjectionWeights);
  __syncwarp();
  loadResult(values, sharedResult, row, col0);
  if (valid) {
    store16h(srcProjection + rowOffset(node) + col0, values);
  }
  __syncwarp();
  matmulTile<2 * kHiddenSize>(
      sharedResult, sharedInput + 2 * kHiddenSize, kNodeInputStride,
      sharedProjectionWeights + 2 * kHiddenSize * kHiddenSize);
  __syncwarp();
  loadResult(values, sharedResult, row, col0);
  if (valid) {
    store16h(dstProjection + rowOffset(node) + col0, values);
  }
}

/// Projections of round 0 from the encoded nodes.
__global__ void __launch_bounds__(kMaxThreadsPerBlock)
    projectKernel(int nNodes, const half *__restrict__ nodeState,
                  const half *__restrict__ nodeEncoded,
                  const half *__restrict__ projectionWeights,
                  half *__restrict__ srcProjection,
                  half *__restrict__ dstProjection) {
  extern __shared__ __align__(128) unsigned char sharedRaw[];
  auto *sharedProjectionWeights = reinterpret_cast<half *>(sharedRaw);
  unsigned char *warpTiles = sharedRaw + kProjectionWeightCount * sizeof(half);
  copyBytes(sharedProjectionWeights, projectionWeights,
            kProjectionWeightCount * sizeof(half));
  __syncthreads();

  const int nWarps = blockDim.x / 32;
  const int warp = threadIdx.x / 32;
  const int lane = threadIdx.x % 32;
  const int row = lane / 2;
  const int col0 = (lane % 2) * 16;
  unsigned char *warpTile =
      warpTiles + warp * (kResultTileBytes + kNodeInputTileBytes);
  auto *sharedResult = reinterpret_cast<float *>(warpTile);
  auto *sharedInput = reinterpret_cast<half *>(warpTile + kResultTileBytes);
  half *inputRow = sharedInput + row * kNodeInputStride;
  const int nTiles = (nNodes + kTileRows - 1) / kTileRows;

  for (int tile = blockIdx.x * nWarps + warp; tile < nTiles;
       tile += gridDim.x * nWarps) {
    const int node = tile * kTileRows + row;
    const bool valid = node < nNodes;
    if (valid) {
      copy16h(inputRow + 2 * kHiddenSize + col0,
              nodeState + rowOffset(node) + col0);
      copy16h(inputRow + 3 * kHiddenSize + col0,
              nodeEncoded + rowOffset(node) + col0);
    } else {
      zero16h(inputRow + 2 * kHiddenSize + col0);
      zero16h(inputRow + 3 * kHiddenSize + col0);
    }
    __syncwarp();
    projectTile(sharedResult, sharedInput, sharedProjectionWeights, row, col0,
                valid, node, srcProjection, dstProjection);
    __syncwarp();
  }
}

/// One node round: input [sum over incoming edges, sum over outgoing edges,
/// h, hEnc]. Writes the new h and the projections of the next round. Edges
/// are in dst-sorted order, so the incoming edges of node n are the rows
/// inPtr[n] .. inPtr[n+1]; outEdge lists the rows of the outgoing edges.
__global__ void __launch_bounds__(kMaxThreadsPerBlock) nodeRoundKernel(
    int nNodes, half *__restrict__ nodeState,
    const half *__restrict__ nodeEncoded, const half *__restrict__ edgeState,
    const int *__restrict__ inPtr, const int *__restrict__ outPtr,
    const int *__restrict__ outEdge, const half *__restrict__ nodeWeights,
    const float *__restrict__ nodeBiases,
    const half *__restrict__ projectionWeights,
    half *__restrict__ srcProjection, half *__restrict__ dstProjection) {
  extern __shared__ __align__(128) unsigned char sharedRaw[];
  // Node network weights, then the projection weights of the next round
  auto *sharedWeights = reinterpret_cast<half *>(sharedRaw);
  half *sharedProjectionWeights = sharedWeights + kNodeNetWeightCount;
  auto *sharedBiases = reinterpret_cast<float *>(sharedProjectionWeights +
                                                 kProjectionWeightCount);
  auto *warpTiles =
      reinterpret_cast<unsigned char *>(sharedBiases + kNodeBiasSlots);
  copyBytes(sharedWeights, nodeWeights, kNodeNetWeightCount * sizeof(half));
  copyBytes(sharedProjectionWeights, projectionWeights,
            kProjectionWeightCount * sizeof(half));
  copyBytes(sharedBiases, nodeBiases, kNetBiasCount * sizeof(float));
  __syncthreads();

  const int nWarps = blockDim.x / 32;
  const int warp = threadIdx.x / 32;
  const int lane = threadIdx.x % 32;
  const int row = lane / 2;
  const int col0 = (lane % 2) * 16;
  unsigned char *warpTile =
      warpTiles + warp * (kResultTileBytes + kNodeInputTileBytes);
  auto *sharedResult = reinterpret_cast<float *>(warpTile);
  auto *sharedInput = reinterpret_cast<half *>(warpTile + kResultTileBytes);
  half *inputRow = sharedInput + row * kNodeInputStride;
  const int nTiles = (nNodes + kTileRows - 1) / kTileRows;

  for (int tile = blockIdx.x * nWarps + warp; tile < nTiles;
       tile += gridDim.x * nWarps) {
    const int node = tile * kTileRows + row;
    const bool valid = node < nNodes;
    float values[16];

#pragma unroll
    for (int i = 0; i < 16; ++i) {
      values[i] = 0.f;
    }
    if (valid) {
      for (int j = inPtr[node]; j < inPtr[node + 1]; ++j) {
        add16h(values, edgeState + rowOffset(j) + col0);
      }
    }
    store16h(inputRow + col0, values);
#pragma unroll
    for (int i = 0; i < 16; ++i) {
      values[i] = 0.f;
    }
    if (valid) {
      for (int j = outPtr[node]; j < outPtr[node + 1]; ++j) {
        add16h(values, edgeState + rowOffset(outEdge[j]) + col0);
      }
    }
    store16h(inputRow + kHiddenSize + col0, values);
    if (valid) {
      copy16h(inputRow + 2 * kHiddenSize + col0,
              nodeState + rowOffset(node) + col0);
      copy16h(inputRow + 3 * kHiddenSize + col0,
              nodeEncoded + rowOffset(node) + col0);
    } else {
      zero16h(inputRow + 2 * kHiddenSize + col0);
      zero16h(inputRow + 3 * kHiddenSize + col0);
    }
    __syncwarp();

    matmulTile<4 * kHiddenSize>(sharedResult, sharedInput, kNodeInputStride,
                                sharedWeights);
    __syncwarp();
    loadResult(values, sharedResult, row, col0);
    addBias16(values, sharedBiases, col0);
    layerNormRelu16(values);
    store16h(inputRow + col0, values);
    __syncwarp();

    matmulTile<kHiddenSize>(sharedResult, sharedInput, kNodeInputStride,
                            sharedWeights + 4 * kHiddenSize * kHiddenSize);
    __syncwarp();
    loadResult(values, sharedResult, row, col0);
    addBias16(values, sharedBiases + kHiddenSize, col0);
    layerNormRelu16(values);
    store16h(inputRow + col0, values);
    __syncwarp();

    matmulTile<kHiddenSize>(sharedResult, sharedInput, kNodeInputStride,
                            sharedWeights + 5 * kHiddenSize * kHiddenSize);
    __syncwarp();
    loadResult(values, sharedResult, row, col0);
    addBias16(values, sharedBiases + 2 * kHiddenSize, col0);
    relu16(values);
    if (valid) {
      store16h(nodeState + rowOffset(node) + col0, values);
    }
    // [h_new, hEnc] in columns 2H .. 4H for the projections
    store16h(inputRow + 2 * kHiddenSize + col0, values);
    __syncwarp();

    projectTile(sharedResult, sharedInput, sharedProjectionWeights, row, col0,
                valid, node, srcProjection, dstProjection);
    __syncwarp();
  }
}

/// Dynamic shared memory of the kernels, in bytes.
constexpr std::size_t edgeSharedBytes(bool withHead, int nWarps) {
  return (kEdgeNetWeightCount + (withHead ? kHeadWeightCount : 0)) *
             sizeof(half) +
         edgeBiasSlots(withHead) * sizeof(float) +
         nWarps * (kResultTileBytes + kEdgeInputTileBytes);
}
constexpr std::size_t nodeSharedBytes(int nWarps) {
  return (kNodeNetWeightCount + kProjectionWeightCount) * sizeof(half) +
         kNodeBiasSlots * sizeof(float) +
         nWarps * (kResultTileBytes + kNodeInputTileBytes);
}
constexpr std::size_t projectSharedBytes(int nWarps) {
  return kProjectionWeightCount * sizeof(half) +
         nWarps * (kResultTileBytes + kNodeInputTileBytes);
}
/// The largest of the above, which sets how many warps per block fit.
constexpr std::size_t largestSharedBytes(int nWarps) {
  return std::max({edgeSharedBytes(false, nWarps),
                   edgeSharedBytes(true, nWarps), nodeSharedBytes(nWarps),
                   projectSharedBytes(nWarps)});
}

constexpr std::size_t alignUp(std::size_t x, std::size_t alignment = 256) {
  return (x + alignment - 1) / alignment * alignment;
}

/// Sets the current CUDA device for its lifetime.
class ScopedDevice {
 public:
  explicit ScopedDevice(int device) {
    ACTS_CUDA_CHECK(cudaGetDevice(&m_previous));
    ACTS_CUDA_CHECK(cudaSetDevice(device));
  }
  ~ScopedDevice() { static_cast<void>(cudaSetDevice(m_previous)); }
  ScopedDevice(const ScopedDevice &) = delete;
  ScopedDevice &operator=(const ScopedDevice &) = delete;

 private:
  int m_previous = 0;
};

}  // namespace

// ---------------------------------------------------------------------------
// Implementation
// ---------------------------------------------------------------------------

class CudaInteractionGnnEdgeClassifier::Impl {
 public:
  Impl(const Config &cfg, std::unique_ptr<const Acts::Logger> _logger)
      : m_cfg(cfg), m_logger(std::move(_logger)) {
    if (m_cfg.warpsPerBlock < 0 || m_cfg.warpsPerBlock > kMaxWarpsPerBlock) {
      throw std::invalid_argument(
          "CudaInteractionGnnEdgeClassifier: warpsPerBlock must be 0 (auto) "
          "or 1 to " +
          std::to_string(kMaxWarpsPerBlock));
    }
    packWeights(readWeights(m_cfg.weightsPath));
    ACTS_INFO("InteractionGNN with " << m_nRounds << " rounds from "
                                     << m_cfg.weightsPath);
  }

  /// Writes the logits of all edges, in the original edge order, to score.
  void forward(int nNodes, int nEdges, const float *nodeFeatures,
               const std::int64_t *edgeIndex, const float *edgeFeatures,
               float *score, const ExecutionContext &ctx) const {
    const DeviceWeights &weights = deviceWeights(ctx);
    cudaStream_t stream = detail::getCudaStream(ctx);
    vecmem::memory_resource &mr = *ctx.memoryResource;
    const vecmem::copy &copy = *ctx.copy;

    // The tile loads of the edge kernel read whole tiles of 16 rows of
    // edgeState and edgeEncoded, so these are padded to a multiple of 16.
    const auto nNodeValues = static_cast<unsigned>(nNodes) * kHiddenSize;
    const auto nEdgeRows = static_cast<unsigned>(nEdges);
    const auto nEdgeValues =
        static_cast<unsigned>(roundUp(nEdges, kTileRows)) * kHiddenSize;
    const auto nPtr = static_cast<unsigned>(nNodes) + 1;

    vecmem::data::vector_buffer<half> nodeEncoded(nNodeValues, mr);
    vecmem::data::vector_buffer<half> nodeState(nNodeValues, mr);
    vecmem::data::vector_buffer<half> srcProjection(nNodeValues, mr);
    vecmem::data::vector_buffer<half> dstProjection(nNodeValues, mr);
    vecmem::data::vector_buffer<half> edgeEncoded(nEdgeValues, mr);
    vecmem::data::vector_buffer<half> edgeState(nEdgeValues, mr);
    vecmem::data::vector_buffer<int> src(nEdgeRows, mr);
    vecmem::data::vector_buffer<int> dst(nEdgeRows, mr);
    vecmem::data::vector_buffer<int> identity(nEdgeRows, mr);
    vecmem::data::vector_buffer<int> sortedToOriginal(nEdgeRows, mr);
    vecmem::data::vector_buffer<int> srcSorted(nEdgeRows, mr);
    vecmem::data::vector_buffer<int> dstSorted(nEdgeRows, mr);
    vecmem::data::vector_buffer<int> srcOfOutEdge(nEdgeRows, mr);
    vecmem::data::vector_buffer<int> outEdge(nEdgeRows, mr);
    vecmem::data::vector_buffer<int> inPtr(nPtr, mr);
    vecmem::data::vector_buffer<int> outPtr(nPtr, mr);

    // Zero the padding rows of the edge arrays.
    const unsigned nPaddingValues = nEdgeValues - nEdgeRows * kHiddenSize;
    if (nPaddingValues > 0) {
      for (half *edgeArray : {edgeState.ptr(), edgeEncoded.ptr()}) {
        copy.memset(vecmem::ignore_event,
                    vecmem::data::vector_view<half>(
                        nPaddingValues,
                        edgeArray + std::size_t{nEdgeRows} * kHiddenSize),
                    0);
      }
    }

    // Edges in dst order: sortedToOriginal maps a sorted position to the
    // original edge. outEdge lists the sorted positions in src order.
    int endBit = 1;
    while (endBit < 31 && (1 << endBit) < nNodes) {
      ++endBit;
    }
    std::size_t sortTempBytes = 0;
    ACTS_CUDA_CHECK(cub::DeviceRadixSort::SortPairs(
        nullptr, sortTempBytes, dst.ptr(), dstSorted.ptr(), identity.ptr(),
        sortedToOriginal.ptr(), nEdges, 0, endBit, stream));
    vecmem::data::vector_buffer<unsigned char> sortTemp(
        static_cast<unsigned>(sortTempBytes), mr);

    const int edgeBlocks = (nEdges + 255) / 256;
    convertEdgeIndex<<<edgeBlocks, 256, 0, stream>>>(
        nEdges, edgeIndex, src.ptr(), dst.ptr(), identity.ptr());
    std::size_t tempBytes = sortTempBytes;
    ACTS_CUDA_CHECK(cub::DeviceRadixSort::SortPairs(
        sortTemp.ptr(), tempBytes, dst.ptr(), dstSorted.ptr(), identity.ptr(),
        sortedToOriginal.ptr(), nEdges, 0, endBit, stream));
    gatherEdges<<<edgeBlocks, 256, 0, stream>>>(nEdges, sortedToOriginal.ptr(),
                                                src.ptr(), srcSorted.ptr());
    tempBytes = sortTempBytes;
    ACTS_CUDA_CHECK(cub::DeviceRadixSort::SortPairs(
        sortTemp.ptr(), tempBytes, srcSorted.ptr(), srcOfOutEdge.ptr(),
        identity.ptr(), outEdge.ptr(), nEdges, 0, endBit, stream));
    // inPtr[n] (outPtr[n]) is the first sorted position with dst (src) >= n
    const auto policy =
        thrust::cuda::par_nosync(std::pmr::polymorphic_allocator(&mr))
            .on(stream);
    thrust::lower_bound(policy, dstSorted.ptr(), dstSorted.ptr() + nEdges,
                        thrust::counting_iterator<int>(0),
                        thrust::counting_iterator<int>(nNodes + 1),
                        inPtr.ptr());
    thrust::lower_bound(policy, srcOfOutEdge.ptr(), srcOfOutEdge.ptr() + nEdges,
                        thrust::counting_iterator<int>(0),
                        thrust::counting_iterator<int>(nNodes + 1),
                        outPtr.ptr());

    // Encoders: fp32 maths, fp16 storage.
    {
      const auto nWeights = static_cast<int>(m_edgeEncoderOffset);
      encoderKernel<kNodeFeatures>
          <<<(nNodes + 127) / 128, 128, nWeights * sizeof(float), stream>>>(
              nNodes, nodeFeatures, nullptr, weights.encoders.ptr(), nWeights,
              nodeEncoded.ptr(), nodeState.ptr());
    }
    {
      const auto nWeights =
          static_cast<int>(m_encoderWeights.size() - m_edgeEncoderOffset);
      encoderKernel<kEdgeFeatures>
          <<<(nEdges + 127) / 128, 128, nWeights * sizeof(float), stream>>>(
              nEdges, edgeFeatures, sortedToOriginal.ptr(),
              weights.encoders.ptr() + m_edgeEncoderOffset, nWeights,
              edgeEncoded.ptr(), edgeState.ptr());
    }

    const int nWarps = weights.warpsPerBlock;
    const int nThreads = nWarps * 32;
    auto gridSize = [&](int nRows) {
      const int nTiles = (nRows + kTileRows - 1) / kTileRows;
      return std::max(
          1, std::min((nTiles + nWarps - 1) / nWarps, 4 * weights.nSMs));
    };
    projectKernel<<<gridSize(nNodes), nThreads, projectSharedBytes(nWarps),
                    stream>>>(
        nNodes, nodeState.ptr(), nodeEncoded.ptr(),
        weights.halfAt(m_edgeRounds.front().projectionWeights),
        srcProjection.ptr(), dstProjection.ptr());

    for (std::uint32_t round = 0; round < m_nRounds; ++round) {
      const RoundOffsets &edgeRound = m_edgeRounds[round];
      if (round + 1 < m_nRounds) {
        edgeRoundKernel<false><<<gridSize(nEdges), nThreads,
                                 edgeSharedBytes(false, nWarps), stream>>>(
            nEdges, srcSorted.ptr(), dstSorted.ptr(), edgeState.ptr(),
            edgeEncoded.ptr(), srcProjection.ptr(), dstProjection.ptr(),
            weights.halfAt(edgeRound.weights),
            weights.floatAt(edgeRound.biases), nullptr, nullptr, nullptr,
            nullptr);
        const RoundOffsets &nodeRound = m_nodeRounds[round];
        nodeRoundKernel<<<gridSize(nNodes), nThreads, nodeSharedBytes(nWarps),
                          stream>>>(
            nNodes, nodeState.ptr(), nodeEncoded.ptr(), edgeState.ptr(),
            inPtr.ptr(), outPtr.ptr(), outEdge.ptr(),
            weights.halfAt(nodeRound.weights),
            weights.floatAt(nodeRound.biases),
            weights.halfAt(m_edgeRounds[round + 1].projectionWeights),
            srcProjection.ptr(), dstProjection.ptr());
      } else {
        edgeRoundKernel<true><<<gridSize(nEdges), nThreads,
                                edgeSharedBytes(true, nWarps), stream>>>(
            nEdges, srcSorted.ptr(), dstSorted.ptr(), edgeState.ptr(),
            edgeEncoded.ptr(), srcProjection.ptr(), dstProjection.ptr(),
            weights.halfAt(edgeRound.weights),
            weights.floatAt(edgeRound.biases), weights.halfAt(m_head.weights),
            weights.floatAt(m_head.biases), sortedToOriginal.ptr(), score);
      }
    }
    ACTS_CUDA_CHECK(cudaGetLastError());
    // The buffers go back to the memory resource in stream order.
  }

  const Config &config() const { return m_cfg; }
  const Acts::Logger &logger() const { return *m_logger; }

 private:
  /// Byte offsets of the blocks of one round in the packed round weights.
  struct RoundOffsets {
    std::size_t weights = 0;
    std::size_t biases = 0;
    std::size_t projectionWeights = 0;
  };

  /// The weights on one device, uploaded at its first event.
  struct DeviceWeights {
    DeviceWeights(int device, std::size_t nEncoderWeights,
                  std::size_t nRoundBytes)
        : memory(device),
          encoders(static_cast<unsigned>(nEncoderWeights), memory),
          rounds(static_cast<unsigned>(nRoundBytes), memory) {}

    const half *halfAt(std::size_t offset) const {
      return reinterpret_cast<const half *>(rounds.ptr() + offset);
    }
    const float *floatAt(std::size_t offset) const {
      return reinterpret_cast<const float *>(rounds.ptr() + offset);
    }

    vecmem::cuda::device_memory_resource memory;
    vecmem::data::vector_buffer<float> encoders;
    vecmem::data::vector_buffer<unsigned char> rounds;
    int nSMs = 0;
    int warpsPerBlock = 0;
  };

  /// Converts the weights to the device layout, on the host.
  void packWeights(const ModelWeights &model) {
    m_nRounds = model.nRounds;

    // Encoders, fp32: the transposed weight [nIn][nOut], then the bias, for
    // the first 6 layers.
    for (std::size_t i = 0; i < 6; ++i) {
      const auto &layer = model.layers[i];
      if (i == model.edgeEncoderIndex()) {
        m_edgeEncoderOffset = m_encoderWeights.size();
      }
      for (std::uint32_t k = 0; k < layer.nIn; ++k) {
        for (std::uint32_t j = 0; j < layer.nOut; ++j) {
          m_encoderWeights.push_back(
              layer.weight[std::size_t{j} * layer.nIn + k]);
        }
      }
      m_encoderWeights.insert(m_encoderWeights.end(), layer.bias.begin(),
                              layer.bias.end());
    }

    // Rounds and head: fp16 transposed weight blocks and fp32 biases, in one
    // byte array.
    auto &bytes = m_roundWeights;
    auto align = [&] {
      bytes.resize(alignUp(bytes.size()));
      return bytes.size();
    };
    // Columns [inBegin, inEnd) of the weight, transposed, in fp16.
    auto putWeight = [&](const LinearLayer &layer, std::uint32_t inBegin,
                         std::uint32_t inEnd) {
      for (std::uint32_t k = inBegin; k < inEnd; ++k) {
        for (std::uint32_t j = 0; j < layer.nOut; ++j) {
          const half value =
              __float2half_rn(layer.weight[std::size_t{j} * layer.nIn + k]);
          const auto *raw = reinterpret_cast<const unsigned char *>(&value);
          bytes.insert(bytes.end(), raw, raw + sizeof(half));
        }
      }
    };
    auto putFloats = [&](std::span<const float> values) {
      const auto *raw = reinterpret_cast<const unsigned char *>(values.data());
      bytes.insert(bytes.end(), raw, raw + values.size_bytes());
    };

    constexpr std::uint32_t H = kHiddenSize;
    for (std::uint32_t round = 0; round < m_nRounds; ++round) {
      const auto &layer0 = model.layers[model.edgeNetIndex(round)];
      const auto &layer1 = model.layers[model.edgeNetIndex(round) + 1];
      const auto &layer2 = model.layers[model.edgeNetIndex(round) + 2];
      // Input of the first layer: [e, eEnc, h_src, hEnc_src, h_dst, hEnc_dst]
      RoundOffsets offsets;
      offsets.weights = align();
      putWeight(layer0, 0, 2 * H);
      putWeight(layer1, 0, H);
      putWeight(layer2, 0, H);
      offsets.projectionWeights = align();
      putWeight(layer0, 2 * H, 4 * H);
      putWeight(layer0, 4 * H, 6 * H);
      offsets.biases = align();
      putFloats(layer0.bias);
      putFloats(layer1.bias);
      putFloats(layer2.bias);
      m_edgeRounds.push_back(offsets);
    }
    for (std::uint32_t round = 0; round + 1 < m_nRounds; ++round) {
      RoundOffsets offsets;
      offsets.weights = align();
      for (std::size_t i = 0; i < 3; ++i) {
        const auto &layer = model.layers[model.nodeNetIndex(round) + i];
        putWeight(layer, 0, layer.nIn);
      }
      offsets.biases = align();
      for (std::size_t i = 0; i < 3; ++i) {
        putFloats(model.layers[model.nodeNetIndex(round) + i].bias);
      }
      m_nodeRounds.push_back(offsets);
    }
    const auto &decoder = model.layers[model.headIndex()];
    const auto &output0 = model.layers[model.headIndex() + 1];
    const auto &output3 = model.layers[model.headIndex() + 2];
    m_head.weights = align();
    putWeight(decoder, 0, H);
    putWeight(output0, 0, H);
    m_head.biases = align();
    putFloats(decoder.bias);
    putFloats(output0.bias);
    putFloats(output3.weight);
    putFloats(output3.bias);
    align();
  }

  /// The weights on the device of the execution context, uploaded on first
  /// use.
  const DeviceWeights &deviceWeights(const ExecutionContext &ctx) const {
    std::lock_guard lock(m_deviceMutex);
    auto &entry = m_deviceWeights[ctx.device.index];
    if (entry) {
      return *entry;
    }
    const auto device = static_cast<int>(ctx.device.index);
    ScopedDevice scopedDevice(device);
    auto weights = std::make_unique<DeviceWeights>(
        device, m_encoderWeights.size(), m_roundWeights.size());
    const vecmem::copy &copy = *ctx.copy;
    copy(vecmem::data::vector_view<const float>(
             static_cast<unsigned>(m_encoderWeights.size()),
             m_encoderWeights.data()),
         weights->encoders, vecmem::copy::type::host_to_device)
        ->wait();
    copy(vecmem::data::vector_view<const unsigned char>(
             static_cast<unsigned>(m_roundWeights.size()),
             m_roundWeights.data()),
         weights->rounds, vecmem::copy::type::host_to_device)
        ->wait();

    ACTS_CUDA_CHECK(cudaDeviceGetAttribute(
        &weights->nSMs, cudaDevAttrMultiProcessorCount, device));
    int deviceSharedBytes = 0;
    ACTS_CUDA_CHECK(cudaDeviceGetAttribute(
        &deviceSharedBytes, cudaDevAttrMaxSharedMemoryPerBlockOptin, device));
    int nWarps = m_cfg.warpsPerBlock;
    if (nWarps == 0) {
      // Auto: 8 warps where they fit, else 4 (for example with the 64 KiB of
      // shared memory per block of compute capability 7.5).
      nWarps = largestSharedBytes(kMaxWarpsPerBlock) <=
                       static_cast<std::size_t>(deviceSharedBytes)
                   ? kMaxWarpsPerBlock
                   : kMaxWarpsPerBlock / 2;
    }
    if (largestSharedBytes(nWarps) >
        static_cast<std::size_t>(deviceSharedBytes)) {
      throw std::runtime_error(
          "CudaInteractionGnnEdgeClassifier: " + std::to_string(nWarps) +
          " warps per block need " +
          std::to_string(largestSharedBytes(nWarps)) +
          " bytes of shared memory, CUDA device " + std::to_string(device) +
          " has " + std::to_string(deviceSharedBytes));
    }
    weights->warpsPerBlock = nWarps;
    ACTS_CUDA_CHECK(cudaFuncSetAttribute(
        edgeRoundKernel<false>, cudaFuncAttributeMaxDynamicSharedMemorySize,
        edgeSharedBytes(false, nWarps)));
    ACTS_CUDA_CHECK(cudaFuncSetAttribute(
        edgeRoundKernel<true>, cudaFuncAttributeMaxDynamicSharedMemorySize,
        edgeSharedBytes(true, nWarps)));
    ACTS_CUDA_CHECK(cudaFuncSetAttribute(
        nodeRoundKernel, cudaFuncAttributeMaxDynamicSharedMemorySize,
        nodeSharedBytes(nWarps)));
    ACTS_CUDA_CHECK(cudaFuncSetAttribute(
        projectKernel, cudaFuncAttributeMaxDynamicSharedMemorySize,
        projectSharedBytes(nWarps)));
    ACTS_DEBUG("Weights uploaded to CUDA device " << device << ", " << nWarps
                                                  << " warps per block");
    entry = std::move(weights);
    return *entry;
  }

  Config m_cfg;
  std::unique_ptr<const Acts::Logger> m_logger;

  std::uint32_t m_nRounds = 0;
  /// Encoder weights in the fp32 device layout
  std::vector<float> m_encoderWeights;
  std::size_t m_edgeEncoderOffset = 0;
  /// Round and head weights in the device layout
  std::vector<unsigned char> m_roundWeights;
  std::vector<RoundOffsets> m_edgeRounds;
  std::vector<RoundOffsets> m_nodeRounds;
  RoundOffsets m_head;

  mutable std::mutex m_deviceMutex;
  mutable std::map<std::size_t, std::unique_ptr<DeviceWeights>> m_deviceWeights;
};

CudaInteractionGnnEdgeClassifier::CudaInteractionGnnEdgeClassifier(
    const Config &cfg, std::unique_ptr<const Acts::Logger> logger)
    : m_impl(std::make_unique<Impl>(cfg, std::move(logger))) {}

CudaInteractionGnnEdgeClassifier::~CudaInteractionGnnEdgeClassifier() = default;

const CudaInteractionGnnEdgeClassifier::Config &
CudaInteractionGnnEdgeClassifier::config() const {
  return m_impl->config();
}

PipelineTensors CudaInteractionGnnEdgeClassifier::operator()(
    PipelineTensors tensors, const ExecutionContext &execContext) {
  const auto &logger = m_impl->logger();
  if (!execContext.device.isCuda() || execContext.stream == nullptr ||
      execContext.memoryResource == nullptr || execContext.copy == nullptr) {
    throw std::invalid_argument(
        "CudaInteractionGnnEdgeClassifier needs a CUDA device, stream, memory "
        "resource and copy object");
  }
  if (!tensors.edgeFeatures.has_value()) {
    throw std::invalid_argument(
        "CudaInteractionGnnEdgeClassifier needs edge features");
  }
  if (tensors.nodeFeatures.device() != execContext.device ||
      tensors.edgeIndex.device() != execContext.device ||
      tensors.edgeFeatures->device() != execContext.device) {
    throw std::invalid_argument(
        "CudaInteractionGnnEdgeClassifier: input tensors must be on the "
        "execution device");
  }
  const std::size_t nNodes = tensors.nodeFeatures.shape()[0];
  const std::size_t nEdges = tensors.edgeIndex.shape()[1];
  if (tensors.nodeFeatures.shape()[1] != kNodeFeatures ||
      tensors.edgeFeatures->shape()[1] != kEdgeFeatures ||
      tensors.edgeIndex.shape()[0] != 2 ||
      tensors.edgeFeatures->shape()[0] != nEdges) {
    throw std::invalid_argument(
        "CudaInteractionGnnEdgeClassifier: unexpected tensor shapes");
  }
  if (nEdges == 0) {
    throw NoEdgesError{};
  }
  if (nNodes >= (1ul << 26) || nEdges >= (1ul << 26)) {
    throw std::invalid_argument(
        "CudaInteractionGnnEdgeClassifier: graph too large");
  }

  const auto t0 = std::chrono::high_resolution_clock::now();
  auto scores = Tensor<float>::Create({nEdges, 1ul}, execContext);
  m_impl->forward(static_cast<int>(nNodes), static_cast<int>(nEdges),
                  tensors.nodeFeatures.data(), tensors.edgeIndex.data(),
                  tensors.edgeFeatures->data(), scores.data(), execContext);
  sigmoid(scores, execContext);

  auto mask = scoreMask(scores, m_impl->config().cut, execContext);
  auto newScores = selectRows(scores, mask, execContext);
  auto newEdgeIndex = selectCols(tensors.edgeIndex, mask, execContext);
  auto newEdgeFeatures = selectRows(*tensors.edgeFeatures, mask, execContext);
  ACTS_VERBOSE("Edges after score cut: " << newEdgeIndex.shape()[1] << " of "
                                         << nEdges);
  const auto t1 = std::chrono::high_resolution_clock::now();
  using Ms = std::chrono::duration<double, std::milli>;
  const double ms = Ms(t1 - t0).count();
  ACTS_DEBUG("Time edge classifier: " << ms << " ms");

  return {std::move(tensors.nodeFeatures), std::move(newEdgeIndex),
          std::move(newEdgeFeatures), std::move(newScores)};
}

}  // namespace ActsPlugins
