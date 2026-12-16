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
#include <chrono>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include <cub/device/device_radix_sort.cuh>
#include <cuda_fp16.h>
#include <cuda_runtime.h>
#include <mma.h>

#include "CudaStream.hpp"

namespace ActsPlugins {

namespace {

using namespace nvcuda;

// ---------------------------------------------------------------------------
// Weights
// ---------------------------------------------------------------------------

/// Hidden size the kernels are compiled for.
constexpr int H = 32;
/// Input feature counts the encoder kernels are compiled for.
constexpr int kNodeIn = 4;
constexpr int kEdgeIn = 6;

struct Linear {
  std::uint32_t out = 0;
  std::uint32_t in = 0;
  std::vector<float> W;  // [out][in], PyTorch layout
  std::vector<float> b;  // [out]
};

/// Layers in file order: node encoder (3), edge encoder (3), edge network of
/// each round (3 each), node network of each round but the last (3 each),
/// head (decoder, output transform 0 and 3).
struct Weights {
  std::uint32_t nRounds = 0;
  std::vector<Linear> layers;

  std::size_t nodeEncIdx() const { return 0; }
  std::size_t edgeEncIdx() const { return 3; }
  std::size_t edgeNetIdx(std::uint32_t r) const { return 6 + 3 * r; }
  std::size_t nodeNetIdx(std::uint32_t r) const {
    return 6 + 3 * nRounds + 3 * r;
  }
  std::size_t headIdx() const { return 6 + 3 * nRounds + 3 * (nRounds - 1); }
};

Weights readWeights(const std::string &path) {
  std::ifstream f(path, std::ios::binary);
  if (!f) {
    throw std::runtime_error("Cannot open GNN weight file " + path);
  }
  char magic[8];
  f.read(magic, 8);
  if (!f || std::memcmp(magic, "IGNNW001", 8) != 0) {
    throw std::runtime_error(path + " is not an InteractionGNN weight file");
  }
  std::uint32_t hdr[4];
  f.read(reinterpret_cast<char *>(hdr), sizeof(hdr));
  const auto [hidden, nRounds, nodeIn, edgeIn] =
      std::tuple{hdr[0], hdr[1], hdr[2], hdr[3]};
  if (hidden != H || nodeIn != kNodeIn || edgeIn != kEdgeIn || nRounds < 1) {
    throw std::runtime_error("Unsupported InteractionGNN in " + path +
                             ": hidden=" + std::to_string(hidden) +
                             " rounds=" + std::to_string(nRounds) +
                             " nodeIn=" + std::to_string(nodeIn) +
                             " edgeIn=" + std::to_string(edgeIn) +
                             " (supported: hidden=" + std::to_string(H) +
                             " nodeIn=" + std::to_string(kNodeIn) +
                             " edgeIn=" + std::to_string(kEdgeIn) + ")");
  }
  Weights w;
  w.nRounds = nRounds;
  std::uint32_t dims[2];
  while (f.read(reinterpret_cast<char *>(dims), sizeof(dims))) {
    Linear l;
    l.out = dims[0];
    l.in = dims[1];
    l.W.resize(std::size_t{l.out} * l.in);
    l.b.resize(l.out);
    f.read(reinterpret_cast<char *>(l.W.data()), l.W.size() * sizeof(float));
    f.read(reinterpret_cast<char *>(l.b.data()), l.b.size() * sizeof(float));
    if (!f) {
      throw std::runtime_error("Truncated GNN weight file " + path);
    }
    w.layers.push_back(std::move(l));
  }
  if (w.layers.size() != w.headIdx() + 3) {
    throw std::runtime_error(
        "GNN weight file " + path + " has " + std::to_string(w.layers.size()) +
        " layers, expected " + std::to_string(w.headIdx() + 3));
  }
  auto check = [&](std::size_t i, std::uint32_t out, std::uint32_t in) {
    const auto &l = w.layers[i];
    if (l.out != out || l.in != in) {
      throw std::runtime_error(
          "GNN weight file " + path + ": layer " + std::to_string(i) + " is " +
          std::to_string(l.out) + "x" + std::to_string(l.in) + ", expected " +
          std::to_string(out) + "x" + std::to_string(in));
    }
  };
  check(w.nodeEncIdx(), H, kNodeIn);
  check(w.edgeEncIdx(), H, kEdgeIn);
  for (std::size_t i = 1; i < 3; ++i) {
    check(w.nodeEncIdx() + i, H, H);
    check(w.edgeEncIdx() + i, H, H);
  }
  for (std::uint32_t r = 0; r < nRounds; ++r) {
    check(w.edgeNetIdx(r), H, 6 * H);
    check(w.edgeNetIdx(r) + 1, H, H);
    check(w.edgeNetIdx(r) + 2, H, H);
  }
  for (std::uint32_t r = 0; r + 1 < nRounds; ++r) {
    check(w.nodeNetIdx(r), H, 4 * H);
    check(w.nodeNetIdx(r) + 1, H, H);
    check(w.nodeNetIdx(r) + 2, H, H);
  }
  check(w.headIdx(), H, H);
  check(w.headIdx() + 1, H, H);
  check(w.headIdx() + 2, 1, H);
  return w;
}

// ---------------------------------------------------------------------------
// fp32 helpers (encoders, one thread per row)
// ---------------------------------------------------------------------------

/// Size of a Linear in the fp32 device layout: Wt [in][out], then b [out].
__host__ __device__ constexpr int linSize(int in, int out) {
  return in * out + out;
}

template <int IN>
__device__ __forceinline__ void denseFromRegs(float (&o)[H],
                                              const float *__restrict__ Wt,
                                              const float (&x)[IN]) {
  const float *b = Wt + IN * H;
#pragma unroll
  for (int j = 0; j < H; ++j) {
    o[j] = b[j];
  }
#pragma unroll
  for (int k = 0; k < IN; ++k) {
    const float v = x[k];
#pragma unroll
    for (int j = 0; j < H; ++j) {
      o[j] = fmaf(Wt[k * H + j], v, o[j]);
    }
  }
}

__device__ __forceinline__ void lnRelu(float (&x)[H]) {
  float m = 0.f;
#pragma unroll
  for (int j = 0; j < H; ++j) {
    m += x[j];
  }
  m *= 1.f / H;
  float v = 0.f;
#pragma unroll
  for (int j = 0; j < H; ++j) {
    const float d = x[j] - m;
    v = fmaf(d, d, v);
  }
  const float r = rsqrtf(v * (1.f / H) + 1e-5f);
#pragma unroll
  for (int j = 0; j < H; ++j) {
    x[j] = fmaxf((x[j] - m) * r, 0.f);
  }
}

/// LN-ReLU, Linear-LN-ReLU, Linear-ReLU; W1 points at the second Linear.
__device__ __forceinline__ void mlpTail(float (&a)[H],
                                        const float *__restrict__ W1) {
  float c[H];
  lnRelu(a);
  denseFromRegs<H>(c, W1, a);
  lnRelu(c);
  denseFromRegs<H>(a, W1 + linSize(H, H), c);
#pragma unroll
  for (int j = 0; j < H; ++j) {
    a[j] = fmaxf(a[j], 0.f);
  }
}

// ---------------------------------------------------------------------------
// Tensor-core helpers. A warp processes a tile of 16 rows (edges or nodes).
// Lane view of a 16x32 tile: row = lane / 2, columns c0 .. c0 + 15.
// ---------------------------------------------------------------------------

constexpr int kWarps = 8;
constexpr int kThreads = kWarps * 32;
constexpr int LDC = 36;   // fp32 staging tile [16][LDC]
constexpr int LDA = 40;   // fp16 staging tile of the edge kernel [16][LDA]
constexpr int LDN = 136;  // fp16 staging tile of the node kernel [16][LDN]
constexpr int kCsBytes = 16 * LDC * 4;
constexpr int kAsBytes = 16 * LDA * 2;
constexpr int kAnBytes = 16 * LDN * 2;
static_assert(kCsBytes % 128 == 0 && (kCsBytes + kAsBytes) % 128 == 0 &&
                  (kCsBytes + kAnBytes) % 128 == 0,
              "staging tiles must keep 128-byte alignment");

// Weight block sizes in halves.
constexpr int kWE = 4 * H * H;     // W0e [64][32], W1, W2
constexpr int kWHead = 2 * H * H;  // decoder, output transform 0
constexpr int kWN = 6 * H * H;     // Wn0 [128][32], Wn1, Wn2
constexpr int kWP = 4 * H * H;     // W0s [64][32], W0d [64][32]
constexpr int kBHead = 3 * H + 1;  // bdec, bo0, wo3, bo3

using FragA = wmma::fragment<wmma::matrix_a, 16, 16, 16, half, wmma::row_major>;
using FragB = wmma::fragment<wmma::matrix_b, 16, 16, 16, half, wmma::row_major>;
using FragC = wmma::fragment<wmma::accumulator, 16, 16, 16, float>;

/// c += A[16][K] . B[K][32]
template <int K>
__device__ __forceinline__ void mmaAcc(FragC &c0, FragC &c1, const half *A,
                                       int lda, const half *B) {
#pragma unroll
  for (int kk = 0; kk < K / 16; ++kk) {
    FragA a;
    wmma::load_matrix_sync(a, A + kk * 16, lda);
    FragB b0;
    FragB b1;
    wmma::load_matrix_sync(b0, B + kk * 16 * H, H);
    wmma::load_matrix_sync(b1, B + kk * 16 * H + 16, H);
    wmma::mma_sync(c0, a, b0, c0);
    wmma::mma_sync(c1, a, b1, c1);
  }
}

__device__ __forceinline__ void storeC(float *Cs, const FragC &c0,
                                       const FragC &c1) {
  wmma::store_matrix_sync(Cs, c0, LDC, wmma::mem_row_major);
  wmma::store_matrix_sync(Cs + 16, c1, LDC, wmma::mem_row_major);
}

template <int K>
__device__ __forceinline__ void gemmTile(float *Cs, const half *A, int lda,
                                         const half *B) {
  FragC c0;
  FragC c1;
  wmma::fill_fragment(c0, 0.f);
  wmma::fill_fragment(c1, 0.f);
  mmaAcc<K>(c0, c1, A, lda, B);
  storeC(Cs, c0, c1);
}

__device__ __forceinline__ void readC(float (&v)[16], const float *Cs, int row,
                                      int c0) {
  const auto *p = reinterpret_cast<const float4 *>(Cs + row * LDC + c0);
#pragma unroll
  for (int q = 0; q < 4; ++q) {
    const float4 t = p[q];
    v[4 * q] = t.x;
    v[4 * q + 1] = t.y;
    v[4 * q + 2] = t.z;
    v[4 * q + 3] = t.w;
  }
}

__device__ __forceinline__ void addBias16(float (&v)[16], const float *b,
                                          int c0) {
#pragma unroll
  for (int i = 0; i < 16; ++i) {
    v[i] += b[c0 + i];
  }
}

__device__ __forceinline__ void relu16(float (&v)[16]) {
#pragma unroll
  for (int i = 0; i < 16; ++i) {
    v[i] = fmaxf(v[i], 0.f);
  }
}

/// LayerNorm over the 32 columns of a lane pair, then ReLU. All lanes of the
/// warp must call it.
__device__ __forceinline__ void lnRelu16(float (&v)[16]) {
  float s = 0.f;
#pragma unroll
  for (int i = 0; i < 16; ++i) {
    s += v[i];
  }
  s += __shfl_xor_sync(0xffffffffu, s, 1);
  const float m = s * (1.f / H);
  float q = 0.f;
#pragma unroll
  for (int i = 0; i < 16; ++i) {
    const float d = v[i] - m;
    q = fmaf(d, d, q);
  }
  q += __shfl_xor_sync(0xffffffffu, q, 1);
  const float r = rsqrtf(q * (1.f / H) + 1e-5f);
#pragma unroll
  for (int i = 0; i < 16; ++i) {
    v[i] = fmaxf((v[i] - m) * r, 0.f);
  }
}

__device__ __forceinline__ void store16h(half *p, const float (&v)[16]) {
  uint4 u[2];
  auto *h2 = reinterpret_cast<half2 *>(u);
#pragma unroll
  for (int i = 0; i < 8; ++i) {
    h2[i] = __floats2half2_rn(v[2 * i], v[2 * i + 1]);
  }
  reinterpret_cast<uint4 *>(p)[0] = u[0];
  reinterpret_cast<uint4 *>(p)[1] = u[1];
}

__device__ __forceinline__ void add16h(float (&v)[16], const half *p) {
  uint4 u[2];
  u[0] = __ldg(reinterpret_cast<const uint4 *>(p));
  u[1] = __ldg(reinterpret_cast<const uint4 *>(p) + 1);
  const auto *h2 = reinterpret_cast<const half2 *>(u);
#pragma unroll
  for (int i = 0; i < 8; ++i) {
    const float2 f = __half22float2(h2[i]);
    v[2 * i] += f.x;
    v[2 * i + 1] += f.y;
  }
}

__device__ __forceinline__ void copy16h(half *dst, const half *src) {
  reinterpret_cast<uint4 *>(dst)[0] =
      __ldg(reinterpret_cast<const uint4 *>(src));
  reinterpret_cast<uint4 *>(dst)[1] =
      __ldg(reinterpret_cast<const uint4 *>(src) + 1);
}

__device__ __forceinline__ void zero16h(half *p) {
  reinterpret_cast<uint4 *>(p)[0] = make_uint4(0, 0, 0, 0);
  reinterpret_cast<uint4 *>(p)[1] = make_uint4(0, 0, 0, 0);
}

/// Block-wide copy of n bytes (a multiple of 16).
__device__ __forceinline__ void copyBytes(void *dst, const void *src, int n) {
  auto *d = reinterpret_cast<uint4 *>(dst);
  const auto *s = reinterpret_cast<const uint4 *>(src);
  for (int i = threadIdx.x; i < n / 16; i += blockDim.x) {
    d[i] = s[i];
  }
}

// ---------------------------------------------------------------------------
// Kernels
// ---------------------------------------------------------------------------

__global__ void convertIdx(int E, const std::int64_t *__restrict__ edgeIndex,
                           int *__restrict__ src, int *__restrict__ dst,
                           int *__restrict__ iota) {
  const int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= E) {
    return;
  }
  src[k] = static_cast<int>(edgeIndex[k]);
  dst[k] = static_cast<int>(edgeIndex[static_cast<std::size_t>(E) + k]);
  iota[k] = k;
}

/// srcSorted[k] = src[perm[k]]
__global__ void gatherIdx(int E, const int *__restrict__ perm,
                          const int *__restrict__ src,
                          int *__restrict__ srcSorted) {
  const int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= E) {
    return;
  }
  srcSorted[k] = src[perm[k]];
}

/// ptr[n] = first position of the sorted keys with key >= n, n in [0, N]
__global__ void ptrKernel(int N, int E, const int *__restrict__ keys,
                          int *__restrict__ ptr) {
  const int n = blockIdx.x * blockDim.x + threadIdx.x;
  if (n > N) {
    return;
  }
  int lo = 0;
  int hi = E;
  while (lo < hi) {
    const int mid = (lo + hi) >> 1;
    if (keys[mid] < n) {
      lo = mid + 1;
    } else {
      hi = mid;
    }
  }
  ptr[n] = lo;
}

/// Encoder MLP in fp32, one thread per row, writes the result in fp16 to
/// both enc and cur. rowIdx (optional) gives the input row of each output.
template <int IN>
__global__ void encoderKernel(int n, const float *__restrict__ in,
                              const int *__restrict__ rowIdx,
                              const float *__restrict__ w, int nw,
                              half *__restrict__ enc, half *__restrict__ cur) {
  extern __shared__ float smf[];
  for (int i = threadIdx.x; i < nw; i += blockDim.x) {
    smf[i] = w[i];
  }
  __syncthreads();
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) {
    return;
  }
  const std::size_t r = rowIdx != nullptr ? rowIdx[i] : i;
  float x[IN];
#pragma unroll
  for (int k = 0; k < IN; ++k) {
    x[k] = in[r * IN + k];
  }
  float a[H];
  denseFromRegs<IN>(a, smf, x);
  mlpTail(a, smf + linSize(IN, H));
  float lo[16];
  float hi[16];
#pragma unroll
  for (int j = 0; j < 16; ++j) {
    lo[j] = a[j];
    hi[j] = a[16 + j];
  }
  half *pe = enc + std::size_t{static_cast<unsigned>(i)} * H;
  half *pc = cur + std::size_t{static_cast<unsigned>(i)} * H;
  store16h(pe, lo);
  store16h(pe + 16, hi);
  store16h(pc, lo);
  store16h(pc + 16, hi);
}

/// One edge round. Edges are in dst-sorted order. Layer 0 is
/// W0e . [e, eEnc] + b0 + Ps[src] + Pd[dst]. In the last round the head is
/// applied and the logit is written to score[perm[k]] (original order);
/// otherwise the new edge state overwrites e.
template <bool kLast>
__global__ void __launch_bounds__(kThreads)
    edgeRoundKernel(int E, const int *__restrict__ src,
                    const int *__restrict__ dst, half *__restrict__ e,
                    const half *__restrict__ eEnc, const half *__restrict__ ps,
                    const half *__restrict__ pd, const half *__restrict__ wH,
                    const float *__restrict__ wB,
                    const half *__restrict__ headH,
                    const float *__restrict__ headB,
                    const int *__restrict__ perm, float *__restrict__ score) {
  constexpr int nWh = kWE + (kLast ? kWHead : 0);
  constexpr int nB = kLast ? 224 : 96;  // keeps 128-byte alignment after it
  extern __shared__ __align__(128) unsigned char smraw[];
  auto *sW = reinterpret_cast<half *>(smraw);
  auto *sB = reinterpret_cast<float *>(sW + nWh);
  auto *warpBase = reinterpret_cast<unsigned char *>(sB + nB);

  copyBytes(sW, wH, kWE * 2);
  copyBytes(sB, wB, 3 * H * 4);
  if constexpr (kLast) {
    copyBytes(sW + kWE, headH, kWHead * 2);
    for (int i = threadIdx.x; i < kBHead; i += blockDim.x) {
      sB[3 * H + i] = headB[i];
    }
  }
  __syncthreads();

  const int warp = threadIdx.x >> 5;
  const int lane = threadIdx.x & 31;
  auto *Cs = reinterpret_cast<float *>(warpBase + warp * (kCsBytes + kAsBytes));
  auto *As = reinterpret_cast<half *>(warpBase + warp * (kCsBytes + kAsBytes) +
                                      kCsBytes);
  const int row = lane >> 1;
  const int c0 = (lane & 1) * 16;
  const int nTiles = (E + 15) / 16;

  for (int t = blockIdx.x * kWarps + warp; t < nTiles;
       t += gridDim.x * kWarps) {
    const int k0 = t * 16;
    const int k = k0 + row;
    const bool valid = k < E;
    float v[16];

    {
      FragC f0;
      FragC f1;
      wmma::fill_fragment(f0, 0.f);
      wmma::fill_fragment(f1, 0.f);
      mmaAcc<H>(f0, f1, e + std::size_t{static_cast<unsigned>(k0)} * H, H, sW);
      mmaAcc<H>(f0, f1, eEnc + std::size_t{static_cast<unsigned>(k0)} * H, H,
                sW + H * H);
      storeC(Cs, f0, f1);
    }
    __syncwarp();
    readC(v, Cs, row, c0);
    addBias16(v, sB, c0);
    if (valid) {
      add16h(v, ps + std::size_t{static_cast<unsigned>(src[k])} * H + c0);
      add16h(v, pd + std::size_t{static_cast<unsigned>(dst[k])} * H + c0);
    }
    lnRelu16(v);
    store16h(As + row * LDA + c0, v);
    __syncwarp();

    gemmTile<H>(Cs, As, LDA, sW + 2 * H * H);
    __syncwarp();
    readC(v, Cs, row, c0);
    addBias16(v, sB + H, c0);
    lnRelu16(v);
    store16h(As + row * LDA + c0, v);
    __syncwarp();

    gemmTile<H>(Cs, As, LDA, sW + 3 * H * H);
    __syncwarp();
    readC(v, Cs, row, c0);
    addBias16(v, sB + 2 * H, c0);
    relu16(v);

    if constexpr (!kLast) {
      if (valid) {
        store16h(e + std::size_t{static_cast<unsigned>(k)} * H + c0, v);
      }
    } else {
      // Decoder: Linear-ReLU. Output transform: Linear-LN-ReLU-Linear(1).
      store16h(As + row * LDA + c0, v);
      __syncwarp();
      gemmTile<H>(Cs, As, LDA, sW + kWE);
      __syncwarp();
      readC(v, Cs, row, c0);
      addBias16(v, sB + 3 * H, c0);
      relu16(v);
      store16h(As + row * LDA + c0, v);
      __syncwarp();
      gemmTile<H>(Cs, As, LDA, sW + kWE + H * H);
      __syncwarp();
      readC(v, Cs, row, c0);
      addBias16(v, sB + 4 * H, c0);
      lnRelu16(v);
      float o = 0.f;
#pragma unroll
      for (int i = 0; i < 16; ++i) {
        o = fmaf(sB[5 * H + c0 + i], v[i], o);
      }
      o += __shfl_xor_sync(0xffffffffu, o, 1);
      if (valid && (lane & 1) == 0) {
        score[perm[k]] = o + sB[6 * H];
      }
    }
    __syncwarp();
  }
}

/// Ps = W0s . [h, hEnc] and Pd = W0d . [h, hEnc] for the tile whose
/// [h, hEnc] is in columns 64..127 of An. All lanes must call it.
__device__ __forceinline__ void projectTile(float *Cs, const half *An,
                                            const half *sP, int row, int c0,
                                            bool valid, std::size_t n,
                                            half *__restrict__ ps,
                                            half *__restrict__ pd) {
  float v[16];
  gemmTile<2 * H>(Cs, An + 2 * H, LDN, sP);
  __syncwarp();
  readC(v, Cs, row, c0);
  if (valid) {
    store16h(ps + n * H + c0, v);
  }
  __syncwarp();
  gemmTile<2 * H>(Cs, An + 2 * H, LDN, sP + 2 * H * H);
  __syncwarp();
  readC(v, Cs, row, c0);
  if (valid) {
    store16h(pd + n * H + c0, v);
  }
}

/// Ps/Pd of round 0 from the encoded nodes.
__global__ void __launch_bounds__(kThreads)
    projectKernel(int N, const half *__restrict__ h,
                  const half *__restrict__ hEnc, const half *__restrict__ wP,
                  half *__restrict__ ps, half *__restrict__ pd) {
  extern __shared__ __align__(128) unsigned char smraw[];
  auto *sP = reinterpret_cast<half *>(smraw);
  unsigned char *warpBase = smraw + kWP * 2;
  copyBytes(sP, wP, kWP * 2);
  __syncthreads();
  const int warp = threadIdx.x >> 5;
  const int lane = threadIdx.x & 31;
  auto *Cs = reinterpret_cast<float *>(warpBase + warp * (kCsBytes + kAnBytes));
  auto *An = reinterpret_cast<half *>(warpBase + warp * (kCsBytes + kAnBytes) +
                                      kCsBytes);
  const int row = lane >> 1;
  const int c0 = (lane & 1) * 16;
  const int nTiles = (N + 15) / 16;
  for (int t = blockIdx.x * kWarps + warp; t < nTiles;
       t += gridDim.x * kWarps) {
    const std::size_t n = std::size_t{static_cast<unsigned>(t)} * 16 + row;
    const bool valid = n < static_cast<std::size_t>(N);
    half *arow = An + row * LDN;
    if (valid) {
      copy16h(arow + 2 * H + c0, h + n * H + c0);
      copy16h(arow + 3 * H + c0, hEnc + n * H + c0);
    } else {
      zero16h(arow + 2 * H + c0);
      zero16h(arow + 3 * H + c0);
    }
    __syncwarp();
    projectTile(Cs, An, sP, row, c0, valid, n, ps, pd);
    __syncwarp();
  }
}

/// One node round: input [sum over incoming edges, sum over outgoing edges,
/// h, hEnc], writes the new h and the Ps/Pd of the next round. Edges are in
/// dst-sorted order, so the incoming edges of node n are the rows
/// inPtr[n] .. inPtr[n+1]; outEdge lists the rows of the outgoing edges.
__global__ void __launch_bounds__(kThreads)
    nodeRoundKernel(int N, half *__restrict__ h, const half *__restrict__ hEnc,
                    const half *__restrict__ e, const int *__restrict__ inPtr,
                    const int *__restrict__ outPtr,
                    const int *__restrict__ outEdge,
                    const half *__restrict__ wH, const float *__restrict__ wB,
                    const half *__restrict__ wP, half *__restrict__ ps,
                    half *__restrict__ pd) {
  extern __shared__ __align__(128) unsigned char smraw[];
  auto *sW = reinterpret_cast<half *>(smraw);  // Wn0 Wn1 Wn2 W0s W0d
  auto *sB = reinterpret_cast<float *>(sW + kWN + kWP);
  auto *warpBase = reinterpret_cast<unsigned char *>(sB + 96);
  copyBytes(sW, wH, kWN * 2);
  copyBytes(sW + kWN, wP, kWP * 2);
  copyBytes(sB, wB, 3 * H * 4);
  __syncthreads();

  const int warp = threadIdx.x >> 5;
  const int lane = threadIdx.x & 31;
  auto *Cs = reinterpret_cast<float *>(warpBase + warp * (kCsBytes + kAnBytes));
  auto *An = reinterpret_cast<half *>(warpBase + warp * (kCsBytes + kAnBytes) +
                                      kCsBytes);
  const int row = lane >> 1;
  const int c0 = (lane & 1) * 16;
  const int nTiles = (N + 15) / 16;

  for (int t = blockIdx.x * kWarps + warp; t < nTiles;
       t += gridDim.x * kWarps) {
    const std::size_t n = std::size_t{static_cast<unsigned>(t)} * 16 + row;
    const bool valid = n < static_cast<std::size_t>(N);
    half *arow = An + row * LDN;
    float v[16];

#pragma unroll
    for (int i = 0; i < 16; ++i) {
      v[i] = 0.f;
    }
    if (valid) {
      for (int j = inPtr[n]; j < inPtr[n + 1]; ++j) {
        add16h(v, e + std::size_t{static_cast<unsigned>(j)} * H + c0);
      }
    }
    store16h(arow + c0, v);
#pragma unroll
    for (int i = 0; i < 16; ++i) {
      v[i] = 0.f;
    }
    if (valid) {
      for (int j = outPtr[n]; j < outPtr[n + 1]; ++j) {
        add16h(v, e + std::size_t{static_cast<unsigned>(outEdge[j])} * H + c0);
      }
    }
    store16h(arow + H + c0, v);
    if (valid) {
      copy16h(arow + 2 * H + c0, h + n * H + c0);
      copy16h(arow + 3 * H + c0, hEnc + n * H + c0);
    } else {
      zero16h(arow + 2 * H + c0);
      zero16h(arow + 3 * H + c0);
    }
    __syncwarp();

    gemmTile<4 * H>(Cs, An, LDN, sW);
    __syncwarp();
    readC(v, Cs, row, c0);
    addBias16(v, sB, c0);
    lnRelu16(v);
    store16h(arow + c0, v);
    __syncwarp();

    gemmTile<H>(Cs, An, LDN, sW + 4 * H * H);
    __syncwarp();
    readC(v, Cs, row, c0);
    addBias16(v, sB + H, c0);
    lnRelu16(v);
    store16h(arow + c0, v);
    __syncwarp();

    gemmTile<H>(Cs, An, LDN, sW + 5 * H * H);
    __syncwarp();
    readC(v, Cs, row, c0);
    addBias16(v, sB + 2 * H, c0);
    relu16(v);
    if (valid) {
      store16h(h + n * H + c0, v);
    }
    store16h(arow + 2 * H + c0, v);  // [h_new, hEnc] in columns 64..127
    __syncwarp();

    projectTile(Cs, An, sW + kWN, row, c0, valid, n, ps, pd);
    __syncwarp();
  }
}

constexpr std::size_t edgeSmem(bool last) {
  return (kWE + (last ? kWHead : 0)) * 2 + (last ? 224 : 96) * 4 +
         kWarps * (kCsBytes + kAsBytes);
}
constexpr std::size_t nodeSmem() {
  return (kWN + kWP) * 2 + 96 * 4 + kWarps * (kCsBytes + kAnBytes);
}
constexpr std::size_t projectSmem() {
  return kWP * 2 + kWarps * (kCsBytes + kAnBytes);
}

constexpr std::size_t alignUp(std::size_t x, std::size_t a = 256) {
  return (x + a - 1) / a * a;
}

}  // namespace

// ---------------------------------------------------------------------------
// Implementation
// ---------------------------------------------------------------------------

class CudaInteractionGnnEdgeClassifier::Impl {
 public:
  Impl(const Config &cfg, std::unique_ptr<const Acts::Logger> _logger)
      : m_cfg(cfg), m_logger(std::move(_logger)) {
    const Weights w = readWeights(m_cfg.weightsPath);
    m_nRounds = w.nRounds;
    ACTS_INFO("InteractionGNN with " << m_nRounds << " rounds from "
                                     << m_cfg.weightsPath);

    ACTS_CUDA_CHECK(cudaSetDevice(m_cfg.deviceId));

    // Encoders, fp32: Wt [in][out] then b, for the first 6 layers.
    std::vector<float> p32;
    for (std::size_t i = 0; i < 6; ++i) {
      const auto &l = w.layers[i];
      if (i == 3) {
        m_edgeEncOffset = p32.size();
      }
      for (std::uint32_t k = 0; k < l.in; ++k) {
        for (std::uint32_t j = 0; j < l.out; ++j) {
          p32.push_back(l.W[std::size_t{j} * l.in + k]);
        }
      }
      p32.insert(p32.end(), l.b.begin(), l.b.end());
    }
    m_encFloats = p32.size();

    // Rounds: fp16 transposed weight blocks and fp32 biases in one buffer.
    std::vector<unsigned char> blob;
    auto align = [&] { blob.resize(alignUp(blob.size())); };
    auto putT = [&](const Linear &l, std::uint32_t k0, std::uint32_t k1) {
      for (std::uint32_t k = k0; k < k1; ++k) {
        for (std::uint32_t j = 0; j < l.out; ++j) {
          const half hv = __float2half_rn(l.W[std::size_t{j} * l.in + k]);
          const auto *c = reinterpret_cast<const unsigned char *>(&hv);
          blob.insert(blob.end(), c, c + sizeof(half));
        }
      }
    };
    auto putF = [&](const float *f, std::size_t n) {
      const auto *c = reinterpret_cast<const unsigned char *>(f);
      blob.insert(blob.end(), c, c + n * sizeof(float));
    };
    struct Off {
      std::size_t h = 0, b = 0, p = 0;
    };
    std::vector<Off> eOff(m_nRounds);
    std::vector<Off> nOff(m_nRounds - 1);
    for (std::uint32_t r = 0; r < m_nRounds; ++r) {
      const auto &L0 = w.layers[w.edgeNetIdx(r)];
      const auto &L1 = w.layers[w.edgeNetIdx(r) + 1];
      const auto &L2 = w.layers[w.edgeNetIdx(r) + 2];
      // Input order of the first layer: [e, eEnc, x_src, x_dst], x=[h, hEnc]
      align();
      eOff[r].h = blob.size();
      putT(L0, 0, 2 * H);
      putT(L1, 0, H);
      putT(L2, 0, H);
      align();
      eOff[r].p = blob.size();
      putT(L0, 2 * H, 4 * H);
      putT(L0, 4 * H, 6 * H);
      align();
      eOff[r].b = blob.size();
      putF(L0.b.data(), H);
      putF(L1.b.data(), H);
      putF(L2.b.data(), H);
    }
    for (std::uint32_t r = 0; r + 1 < m_nRounds; ++r) {
      align();
      nOff[r].h = blob.size();
      for (std::size_t i = 0; i < 3; ++i) {
        const auto &L = w.layers[w.nodeNetIdx(r) + i];
        putT(L, 0, L.in);
      }
      align();
      nOff[r].b = blob.size();
      for (std::size_t i = 0; i < 3; ++i) {
        putF(w.layers[w.nodeNetIdx(r) + i].b.data(), H);
      }
    }
    const auto &D = w.layers[w.headIdx()];
    const auto &O0 = w.layers[w.headIdx() + 1];
    const auto &O3 = w.layers[w.headIdx() + 2];
    align();
    const std::size_t headH = blob.size();
    putT(D, 0, H);
    putT(O0, 0, H);
    align();
    const std::size_t headB = blob.size();
    putF(D.b.data(), H);
    putF(O0.b.data(), H);
    putF(O3.W.data(), H);
    putF(O3.b.data(), 1);
    align();

    ACTS_CUDA_CHECK(cudaMalloc(&m_dEnc, m_encFloats * sizeof(float)));
    ACTS_CUDA_CHECK(cudaMemcpy(m_dEnc, p32.data(), m_encFloats * sizeof(float),
                               cudaMemcpyHostToDevice));
    ACTS_CUDA_CHECK(cudaMalloc(&m_dRounds, blob.size()));
    ACTS_CUDA_CHECK(cudaMemcpy(m_dRounds, blob.data(), blob.size(),
                               cudaMemcpyHostToDevice));
    auto *base = static_cast<unsigned char *>(m_dRounds);
    for (std::uint32_t r = 0; r < m_nRounds; ++r) {
      m_edgeW.push_back({reinterpret_cast<const half *>(base + eOff[r].h),
                         reinterpret_cast<const float *>(base + eOff[r].b),
                         reinterpret_cast<const half *>(base + eOff[r].p)});
    }
    for (std::uint32_t r = 0; r + 1 < m_nRounds; ++r) {
      m_nodeW.push_back({reinterpret_cast<const half *>(base + nOff[r].h),
                         reinterpret_cast<const float *>(base + nOff[r].b),
                         nullptr});
    }
    m_headH = reinterpret_cast<const half *>(base + headH);
    m_headB = reinterpret_cast<const float *>(base + headB);

    ACTS_CUDA_CHECK(cudaFuncSetAttribute(
        nodeRoundKernel, cudaFuncAttributeMaxDynamicSharedMemorySize,
        nodeSmem()));
    ACTS_CUDA_CHECK(cudaFuncSetAttribute(
        projectKernel, cudaFuncAttributeMaxDynamicSharedMemorySize,
        projectSmem()));
    ACTS_CUDA_CHECK(cudaDeviceGetAttribute(
        &m_numSMs, cudaDevAttrMultiProcessorCount, m_cfg.deviceId));

    // Own memory pool for the scratch buffers, which keeps freed memory up to
    // the configured size for the next event (the default pool of the device
    // returns it to the driver at every stream synchronization).
    cudaMemPoolProps props{};
    props.allocType = cudaMemAllocationTypePinned;
    props.location.type = cudaMemLocationTypeDevice;
    props.location.id = m_cfg.deviceId;
    ACTS_CUDA_CHECK(cudaMemPoolCreate(&m_pool, &props));
    std::uint64_t keep = m_cfg.memPoolReleaseThreshold;
    ACTS_CUDA_CHECK(cudaMemPoolSetAttribute(
        m_pool, cudaMemPoolAttrReleaseThreshold, &keep));
  }

  ~Impl() {
    cudaFree(m_dEnc);
    cudaFree(m_dRounds);
    if (m_pool != nullptr) {
      cudaMemPoolDestroy(m_pool);
    }
  }

  Impl(const Impl &) = delete;
  Impl &operator=(const Impl &) = delete;

  /// Writes the logits of all edges, in the original edge order, to score.
  void forward(int N, int E, const float *x, const std::int64_t *edgeIndex,
               const float *attr, float *score,
               const ExecutionContext &ctx) const {
    cudaStream_t stream = detail::getCudaStream(ctx);
    const std::size_t Np = alignUp(N, 16);
    const std::size_t Ep = alignUp(E, 16);

    std::size_t cubBytes = 0;
    ACTS_CUDA_CHECK(cub::DeviceRadixSort::SortPairs(
        nullptr, cubBytes, static_cast<const int *>(nullptr),
        static_cast<int *>(nullptr), static_cast<const int *>(nullptr),
        static_cast<int *>(nullptr), E));

    // One stream-ordered scratch allocation, carved into buffers.
    std::size_t off = 0;
    auto take = [&](std::size_t bytes) {
      const std::size_t o = off;
      off = alignUp(off + bytes);
      return o;
    };
    const std::size_t oHEnc = take(Np * H * 2);
    const std::size_t oH = take(Np * H * 2);
    const std::size_t oPs = take(Np * H * 2);
    const std::size_t oPd = take(Np * H * 2);
    const std::size_t oEEnc = take(Ep * H * 2);
    const std::size_t oE = take(Ep * H * 2);
    const std::size_t oSrc = take(Ep * 4);
    const std::size_t oDst = take(Ep * 4);
    const std::size_t oIota = take(Ep * 4);
    const std::size_t oPerm = take(Ep * 4);
    const std::size_t oSrcS = take(Ep * 4);
    const std::size_t oDstS = take(Ep * 4);
    const std::size_t oKeys = take(Ep * 4);
    const std::size_t oOut = take(Ep * 4);
    const std::size_t oInP = take((Np + 1) * 4);
    const std::size_t oOutP = take((Np + 1) * 4);
    const std::size_t oCub = take(cubBytes);
    void *scratch = nullptr;
    ACTS_CUDA_CHECK(cudaMallocFromPoolAsync(&scratch, off, m_pool, stream));
    // Returns scratch to the pool in stream order, also on an exception.
    struct ScratchGuard {
      void *ptr;
      cudaStream_t stream;
      ~ScratchGuard() { static_cast<void>(cudaFreeAsync(ptr, stream)); }
    } scratchGuard{scratch, stream};
    auto *b = static_cast<unsigned char *>(scratch);
    auto *hEnc = reinterpret_cast<half *>(b + oHEnc);
    auto *h = reinterpret_cast<half *>(b + oH);
    auto *ps = reinterpret_cast<half *>(b + oPs);
    auto *pd = reinterpret_cast<half *>(b + oPd);
    auto *eEnc = reinterpret_cast<half *>(b + oEEnc);
    auto *e = reinterpret_cast<half *>(b + oE);
    auto *src = reinterpret_cast<int *>(b + oSrc);
    auto *dst = reinterpret_cast<int *>(b + oDst);
    auto *iota = reinterpret_cast<int *>(b + oIota);
    auto *perm = reinterpret_cast<int *>(b + oPerm);
    auto *srcS = reinterpret_cast<int *>(b + oSrcS);
    auto *dstS = reinterpret_cast<int *>(b + oDstS);
    auto *keys = reinterpret_cast<int *>(b + oKeys);
    auto *outEdge = reinterpret_cast<int *>(b + oOut);
    auto *inPtr = reinterpret_cast<int *>(b + oInP);
    auto *outPtr = reinterpret_cast<int *>(b + oOutP);
    void *cubTmp = b + oCub;

    // The tile loads of the edge kernel read up to Ep rows of e and eEnc.
    ACTS_CUDA_CHECK(
        cudaMemsetAsync(e + std::size_t{static_cast<unsigned>(E)} * H, 0,
                        (Ep - E) * H * 2, stream));
    ACTS_CUDA_CHECK(
        cudaMemsetAsync(eEnc + std::size_t{static_cast<unsigned>(E)} * H, 0,
                        (Ep - E) * H * 2, stream));

    // Edges in dst order: perm maps a sorted position to the original edge.
    int endBit = 1;
    while (endBit < 31 && (1 << endBit) < N) {
      ++endBit;
    }
    convertIdx<<<(E + 255) / 256, 256, 0, stream>>>(E, edgeIndex, src, dst,
                                                    iota);
    std::size_t cb = cubBytes;
    ACTS_CUDA_CHECK(cub::DeviceRadixSort::SortPairs(
        cubTmp, cb, dst, dstS, iota, perm, E, 0, endBit, stream));
    ptrKernel<<<(N + 256) / 256, 256, 0, stream>>>(N, E, dstS, inPtr);
    gatherIdx<<<(E + 255) / 256, 256, 0, stream>>>(E, perm, src, srcS);
    cb = cubBytes;
    ACTS_CUDA_CHECK(cub::DeviceRadixSort::SortPairs(
        cubTmp, cb, srcS, keys, iota, outEdge, E, 0, endBit, stream));
    ptrKernel<<<(N + 256) / 256, 256, 0, stream>>>(N, E, keys, outPtr);

    // Encoders: fp32 maths, fp16 storage.
    {
      const int n = static_cast<int>(m_edgeEncOffset);
      encoderKernel<kNodeIn><<<(N + 127) / 128, 128, n * 4, stream>>>(
          N, x, nullptr, m_dEnc, n, hEnc, h);
    }
    {
      const int n = static_cast<int>(m_encFloats - m_edgeEncOffset);
      encoderKernel<kEdgeIn><<<(E + 127) / 128, 128, n * 4, stream>>>(
          E, attr, perm, m_dEnc + m_edgeEncOffset, n, eEnc, e);
    }

    auto grid = [&](int rows) {
      const int tiles = (rows + 15) / 16;
      return std::max(1, std::min((tiles + kWarps - 1) / kWarps, 4 * m_numSMs));
    };
    projectKernel<<<grid(N), kThreads, projectSmem(), stream>>>(
        N, h, hEnc, m_edgeW[0].p, ps, pd);

    for (std::uint32_t r = 0; r < m_nRounds; ++r) {
      const auto &ew = m_edgeW[r];
      if (r + 1 < m_nRounds) {
        edgeRoundKernel<false><<<grid(E), kThreads, edgeSmem(false), stream>>>(
            E, srcS, dstS, e, eEnc, ps, pd, ew.h, ew.b, nullptr, nullptr,
            nullptr, nullptr);
        const auto &nw = m_nodeW[r];
        nodeRoundKernel<<<grid(N), kThreads, nodeSmem(), stream>>>(
            N, h, hEnc, e, inPtr, outPtr, outEdge, nw.h, nw.b, m_edgeW[r + 1].p,
            ps, pd);
      } else {
        edgeRoundKernel<true><<<grid(E), kThreads, edgeSmem(true), stream>>>(
            E, srcS, dstS, e, eEnc, ps, pd, ew.h, ew.b, m_headH, m_headB, perm,
            score);
      }
    }
    ACTS_CUDA_CHECK(cudaGetLastError());
    // scratchGuard returns scratch to the pool in stream order.
  }

  const Config &config() const { return m_cfg; }
  const Acts::Logger &logger() const { return *m_logger; }

 private:
  struct RoundW {
    const half *h = nullptr;
    const float *b = nullptr;
    const half *p = nullptr;
  };

  Config m_cfg;
  std::unique_ptr<const Acts::Logger> m_logger;
  std::uint32_t m_nRounds = 0;
  float *m_dEnc = nullptr;
  std::size_t m_edgeEncOffset = 0;
  std::size_t m_encFloats = 0;
  void *m_dRounds = nullptr;
  std::vector<RoundW> m_edgeW;
  std::vector<RoundW> m_nodeW;
  const half *m_headH = nullptr;
  const float *m_headB = nullptr;
  int m_numSMs = 0;
  cudaMemPool_t m_pool = nullptr;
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
  if (!execContext.device.isCuda() || execContext.stream == nullptr) {
    throw std::invalid_argument(
        "CudaInteractionGnnEdgeClassifier needs a CUDA device and stream");
  }
  if (execContext.device.index !=
      static_cast<std::size_t>(m_impl->config().deviceId)) {
    throw std::invalid_argument(
        "CudaInteractionGnnEdgeClassifier: weights are on CUDA device " +
        std::to_string(m_impl->config().deviceId) +
        ", but the execution context is on device " +
        std::to_string(execContext.device.index));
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
  if (tensors.nodeFeatures.shape()[1] != kNodeIn ||
      tensors.edgeFeatures->shape()[1] != kEdgeIn ||
      tensors.edgeIndex.shape()[0] != 2 ||
      tensors.edgeFeatures->shape()[0] != nEdges) {
    throw std::invalid_argument(
        "CudaInteractionGnnEdgeClassifier: unexpected tensor shapes");
  }
  if (nEdges == 0) {
    throw NoEdgesError{};
  }
  if (nNodes >= (1ul << 30) || nEdges >= (1ul << 30)) {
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
