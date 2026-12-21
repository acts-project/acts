// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include <cstdint>
#include <utility>

#include <cuda_runtime_api.h>
#include <vecmem/containers/data/vector_buffer.hpp>
#include <vecmem/memory/memory_resource.hpp>
#include <vecmem/utils/copy.hpp>

namespace ActsPlugins::detail {

/// Function to perform the basic junction removal algorithm on a graph with
/// scored edges: In case a node has more than one in/out edge, only the
/// edge with the largest score is kept. Ties go to the smallest edge index,
/// NaN scores lose against every number.
/// NOTE: The function expects pointers on the device
/// @return The remaining source nodes followed by the remaining target nodes
///         in device memory from @p mr, and the number of remaining edges
std::pair<vecmem::data::vector_buffer<std::int64_t>, std::size_t>
junctionRemovalCuda(std::size_t nEdges, std::size_t nNodes, const float *scores,
                    const std::int64_t *srcNodes, const std::int64_t *dstNodes,
                    vecmem::memory_resource &mr, const vecmem::copy &copy,
                    cudaStream_t stream);

/// Junction removal as above, without host synchronization. The kept edges
/// are written in their original order to the first entries of
/// @p srcNodesOut and @p dstNodesOut (capacity @p nEdges each), and their
/// number to @p numEdgesOut (device memory). The remaining entries are set to
/// the self-loop (0, 0), so the full arrays can be passed on as a graph with
/// @p nEdges edges without changing its connected components.
/// Temporary memory comes from @p mr, memsets go through @p copy (which should
/// be asynchronous on @p stream to avoid synchronization).
void junctionRemovalCudaAsync(std::size_t nEdges, std::size_t nNodes,
                              const float *scores, const std::int64_t *srcNodes,
                              const std::int64_t *dstNodes,
                              std::int64_t *srcNodesOut,
                              std::int64_t *dstNodesOut, int *numEdgesOut,
                              vecmem::memory_resource &mr,
                              const vecmem::copy &copy, cudaStream_t stream);

}  // namespace ActsPlugins::detail
