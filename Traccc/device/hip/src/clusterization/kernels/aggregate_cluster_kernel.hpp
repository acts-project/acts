// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/clusterization/clustering_config.hpp"
#include "traccc/clusterization/device/ccl_kernel_definitions.hpp"
#include "traccc/edm/measurement_collection.hpp"
#include "traccc/edm/silicon_cell_collection.hpp"
#include "traccc/geometry/detector_conditions_description.hpp"
#include "traccc/geometry/detector_design_description.hpp"

// VecMem include(s).
#include <vecmem/containers/data/vector_view.hpp>

// System include(s).
#include <cstdint>

namespace traccc::hip::kernels {

/// HIP kernel for running @c traccc::device::aggregate_cluster_kernel
__global__ void aggregate_cluster_kernel(
    const clustering_config cfg, const unsigned int n_measurements,
    const edm::silicon_cell_collection::const_view cells_view,
    const detector_design_description::const_view det_descr_view,
    const detector_conditions_description::const_view det_cond_view,
    const vecmem::data::vector_view<const device::details::index_t>
        cluster_linked_list_view,
    const vecmem::data::vector_view<const std::uint64_t> cluster_keys_view,
    edm::measurement_collection::view measurements_view,
    vecmem::data::vector_view<unsigned int> disjoint_set_view,
    vecmem::data::vector_view<unsigned int> cluster_size_view);

}  // namespace traccc::hip::kernels
