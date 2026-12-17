// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Utilities/Logger.hpp"
#include "ActsPlugins/Gnn/Stages.hpp"

#include <cstdint>
#include <memory>
#include <string>

namespace ActsPlugins {
/// @addtogroup gnn_plugin
/// @{

/// Edge classifier for the recurrent InteractionGNN2 architecture, written
/// directly in CUDA without TensorRT or ONNX Runtime.
///
/// Each message passing round runs as one fused edge kernel and one fused
/// node kernel. The MLPs use fp16 tensor cores with fp32 accumulation, and
/// LayerNorm is computed in fp32. The first edge layer is split, so that its
/// node part is computed once per node rather than once per edge. The sums
/// into the nodes run over sorted edge lists instead of using atomics, so the
/// result does not depend on thread scheduling.
///
/// Supported architecture: hidden size 32, 4 node features and 6 edge
/// features. Node and edge encoders, and the edge and node networks of each
/// round, are three linear layers, with LayerNorm (no affine parameters,
/// epsilon 1e-5) and ReLU after the first two and ReLU after the third. Each
/// round has its own weights. Round r computes, for every edge,
///   e' = edge_net_r([e, e_enc, h[src], h_enc[src], h[dst], h_enc[dst]])
/// and then, except in the last round, for every node,
///   h' = node_net_r([sum of e' over incoming edges,
///                    sum of e' over outgoing edges, h, h_enc]),
/// starting from h = h_enc and e = e_enc. The edge score is
/// sigmoid(Linear(ReLU(LayerNorm(Linear(ReLU(Linear(e'))))))).
///
/// Weight file format (little endian):
///   - char[8] magic "IGNNW001"
///   - uint32 hidden size, number of rounds R, node features, edge features
///   - the linear layers, each as uint32 out, uint32 in, float32 W[out][in]
///     (row-major, as in PyTorch), float32 b[out], in this order:
///     node encoder (3), edge encoder (3), edge network of rounds 0..R-1
///     (3 each), node network of rounds 0..R-2 (3 each), decoder (1),
///     output transform (2, the last one with out = 1).
/// A file that does not match the supported architecture is rejected at
/// construction.
class CudaInteractionGnnEdgeClassifier final : public EdgeClassificationBase {
 public:
  /// Configuration struct for the CUDA InteractionGNN edge classifier
  struct Config {
    /// Path to the weight file
    std::string weightsPath;
    /// Classification score threshold for edge filtering
    float cut = 0.5;
    /// CUDA device the weights are loaded on
    int deviceId = 0;
    /// Bytes of GPU memory the stage's own memory pool keeps between events.
    /// The per-event scratch buffers (about 160 bytes per edge and 256 bytes
    /// per node, for each event in flight) come from this pool. Memory up to
    /// this size is reused by the next event instead of being returned to the
    /// driver at every stream synchronization and allocated again, which
    /// takes milliseconds per event. 0 returns all of it every time.
    std::uint64_t memPoolReleaseThreshold = 1ull << 30;
  };

  /// Constructor
  /// @param cfg Configuration parameters
  /// @param logger Logging instance
  CudaInteractionGnnEdgeClassifier(const Config &cfg,
                                   std::unique_ptr<const Acts::Logger> logger);
  ~CudaInteractionGnnEdgeClassifier() override;

  PipelineTensors operator()(PipelineTensors tensors,
                             const ExecutionContext &execContext = {}) override;

  /// Get the configuration
  /// @return Reference to the configuration struct
  const Config &config() const;

 private:
  class Impl;
  std::unique_ptr<Impl> m_impl;
};

/// @}
}  // namespace ActsPlugins
