// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include <mutex>

#include <vecmem/memory/device_atomic_ref.hpp>

#include "traccc/clusterization/clustering_config.hpp"
#include "traccc/clusterization/device/ccl_kernel_definitions.hpp"
#include "traccc/clusterization/device/reduce_problem_cell.hpp"
#include "traccc/device/concepts/barrier.hpp"
#include "traccc/device/concepts/thread_id.hpp"
#include "traccc/device/mutex.hpp"
#include "traccc/device/unique_lock.hpp"
#include "traccc/edm/silicon_cell_collection.hpp"
#include "traccc/geometry/detector_conditions_description.hpp"

namespace traccc::device {

/// Implementation of a FastSV algorithm with the following steps:
///   1) mix of stochastic and aggressive hooking
///   2) shortcutting
///
/// The implementation corresponds to an adapted versiion of Algorithm 3 of
/// the following paper:
/// https://www.sciencedirect.com/science/article/pii/S0743731520302689
///
///                     This array only gets updated at the end of the iteration
///                     to prevent race conditions.
/// @param[in] adjc     The number of adjacent cells
/// @param[in] adjv     Vector of adjacent cells
/// @param[in] tid      The thread index
/// @param[in] blckDim  The block size
/// @param[in,out] f     array holding the parent cell ID for the current
///                     iteration.
/// @param[in,out] gf    array holding grandparent cell ID from the previous
///                     iteration.
/// @param[in] barrier  A generic object for block-wide synchronisation
///
template <device::concepts::barrier barrier_t,
          device::concepts::thread_id1 thread_id_t, typename index_t>
TRACCC_HOST_DEVICE void fast_sv_1(const thread_id_t& thread_id,
                                  vecmem::device_vector<index_t>& f,
                                  vecmem::device_vector<index_t>& gf,
                                  unsigned char* adjc, index_t* adjv,
                                  unsigned int thread_cell_count,
                                  barrier_t& barrier) {
  /*
   * The algorithm finishes if an iteration leaves the arrays unchanged.
   * This variable will be set if a change is made, and dictates if another
   * loop is necessary.
   */
  unsigned int gf_changed;

  do {
    /*
     * Reset the end-parameter to false, so we can set it to true if we
     * make a change to the gf array.
     */
    gf_changed = 0u;

    /*
     * The algorithm executes in a loop of three distinct parallel
     * stages. In this first one, a mix of stochastic and aggressive
     * hooking, we examine adjacent cells and copy their grand parents
     * cluster ID if it is lower than ours, essentially merging the two
     * together.
     */
    for (unsigned int tst = 0; tst < thread_cell_count; ++tst) {
      const unsigned int cid =
          tst * thread_id.getBlockDimX() + thread_id.getLocalThreadIdX();

      TRACCC_ASSUME(adjc[tst] <= 4);
      for (unsigned int k = 0; k < adjc[tst]; ++k) {
        const auto cid2 = adjv[4 * tst + k];

        index_t q2 = gf.at(cid2);
        index_t q1 = gf.at(cid);

        if (gf.at(cid) > q2) {
          f.at(f.at(cid)) = q2;
          f.at(cid) = q2;
        }
        if (gf.at(cid2) > q1) {
          f.at(f.at(cid2)) = q1;
          f.at(cid2) = q1;
        }
      }
    }

    /*
     * Each stage in this algorithm must be preceded by a
     * synchronization barrier!
     */
    barrier.blockBarrier();

    for (unsigned int tst = 0; tst < thread_cell_count; ++tst) {
      const unsigned int cid =
          tst * thread_id.getBlockDimX() + thread_id.getLocalThreadIdX();
      /*
       * The second stage is shortcutting, which is an optimisation that
       * allows us to look at any shortcuts in the cluster IDs that we
       * can merge without adjacency information.
       */
      if (f.at(cid) > gf.at(cid)) {
        f.at(cid) = gf.at(cid);
      }
    }

    /*
     * Synchronize before the final stage.
     */
    barrier.blockBarrier();

    for (unsigned int tst = 0; tst < thread_cell_count; ++tst) {
      const unsigned int cid =
          tst * thread_id.getBlockDimX() + thread_id.getLocalThreadIdX();
      /*
       * Update the array for the next generation, keeping track of any
       * changes we make.
       */
      if (gf.at(cid) != f.at(f.at(cid))) {
        gf.at(cid) = f.at(f.at(cid));
        gf_changed = 1u;
      }
    }

    /*
     * To determine whether we need another iteration, we use block
     * voting mechanics. Each thread checks if it has made any changes
     * to the arrays, and votes. If any thread votes true, all threads
     * will return a true value and go to the next iteration. Only if
     * all threads return false will the loop exit.
     */
  } while (barrier.blockOr(gf_changed != 0u));
}

template <device::concepts::barrier barrier_t,
          device::concepts::thread_id1 thread_id_t, typename index_t>
TRACCC_HOST_DEVICE inline void ccl_core(
    const thread_id_t& thread_id, const unsigned int partition_start,
    const unsigned int partition_end, vecmem::device_vector<index_t> f,
    vecmem::device_vector<index_t> gf, index_t* adjv, unsigned char* adjc,
    const edm::silicon_cell_collection::const_device& cells_device,
    const detector_conditions_description::const_device& det_cond,
    const barrier_t& barrier,
    vecmem::device_vector<details::index_t>& cluster_linked_list,
    vecmem::device_vector<std::uint64_t>& cluster_keys) {
  const unsigned int size = partition_end - partition_start;

  assert(size <= f.size());
  assert(size <= gf.size());

  const unsigned int thread_cell_count =
      (size - thread_id.getLocalThreadIdX() + thread_id.getBlockDimX() - 1) /
      thread_id.getBlockDimX();

  for (unsigned int tst = 0; tst < thread_cell_count; ++tst) {
    /*
     * Look for adjacent cells to the current one.
     */
    const unsigned int cid =
        tst * thread_id.getBlockDimX() + thread_id.getLocalThreadIdX();
    adjc[tst] = 0;

    reduce_problem_cell(cells_device, cid, partition_start, partition_end,
                        adjc[tst], &adjv[4 * tst]);

    f.at(cid) = static_cast<index_t>(cid);
    gf.at(cid) = static_cast<index_t>(cid);
  }

  /*
   * Now that the data has initialized, we synchronize again before we
   * move onto the actual processing part.
   */
  barrier.blockBarrier();

  /*
   * Run FastSV algorithm, which will update the father index to that of
   * the cell belonging to the same cluster with the lowest index.
   */
  fast_sv_1(thread_id, f, gf, adjc, adjv, thread_cell_count, barrier);

  barrier.blockBarrier();

  /*
   * We'll now convert the parent array `f` into a linked list equivalent
   * stored in array `gf`. The point of this linked list is that the ID of
   * each cell is either:
   *
   * - The maximum value of the index type if there is no later cell in the
   *   same cluster; or
   * - The (partition-local) index of the next cell belonging to the same
   *   cluster.
   *
   * If, for example, f would look like this:
   *
   *        0  1  2  3  4  5  6  7  8
   * f  = [ 0, 0, 2, 0, 2, 5, 2, 5, 8]
   *
   * We would compute (writing M for the maximum value):
   *
   * gf = [ 1, 3, 4, M, 6, 7, M, M, M]
   *
   * At the end of this function, the list is written to global memory with
   * each index replaced by its distance to the current cell, so that the list
   * can be followed without knowing the partition boundaries:
   *
   * ll = [ 1, 2, 2, M, 2, 2, M, M, M]
   *
   * This makes aggregating the clusters trivial.
   *
   * WARNING: After this point, the `gf` vector no longer contains the
   * grandparent information it held before. Do not use it as such!
   *
   * First, we start out by marking all cells as the end of their list...
   */
  for (unsigned int i = thread_id.getLocalThreadIdX(); i < size;
       i += thread_id.getBlockDimX()) {
    gf.at(i) = std::numeric_limits<index_t>::max();
  }

  barrier.blockBarrier();

  /*
   * Now we construct the actual linked list. We move backwards here,
   * because we are much more likely to be able to exit our loop early
   * compared to looping forwards.
   */
  for (unsigned int i = thread_id.getLocalThreadIdX(); i < size;
       i += thread_id.getBlockDimX()) {
    const unsigned int effi = (partition_end - partition_start) - (i + 1);

    const auto fid = f.at(effi);

    if (fid != effi) {
      for (unsigned int j = effi - 1; j < size; --j) {
        if (fid == f.at(j)) {
          gf.at(j) = static_cast<index_t>(effi);
          break;
        }
      }
    }
  }

  barrier.blockBarrier();

  for (unsigned int tst = 0; tst < thread_cell_count; ++tst) {
    const unsigned int cid =
        tst * thread_id.getBlockDimX() + thread_id.getLocalThreadIdX();

    if (f.at(cid) == cid) {
      const auto module_idx =
          cells_device.module_index().at(cid + partition_start);
      const auto surface_idx = det_cond.geometry_id().at(module_idx).index();
      assert(static_cast<std::uint64_t>(surface_idx) <=
             std::numeric_limits<std::uint32_t>::max());
      cluster_keys.push_back(static_cast<std::uint64_t>(surface_idx) << 32 |
                             static_cast<std::uint64_t>(cid + partition_start));
    }
  }

  barrier.blockBarrier();

  /*
   * We write, as our final output, the gf array to global memory; to fit in
   * the same integer width we always store the delta in position rather than
   * the position directly.
   */
  for (unsigned int i = thread_id.getLocalThreadIdX(); i < size;
       i += thread_id.getBlockDimX()) {
    const index_t local_val = gf.at(i);
    details::index_t global_val;

    if (local_val == std::numeric_limits<index_t>::max()) {
      global_val = std::numeric_limits<details::index_t>::max();
    } else {
      assert(local_val > i);
      /*
       * The delta to the next cell of the same cluster is bounded by the
       * module width in channel0. The delta must stay below the end-of-list
       * sentinel, also on the fallback path, where index_t is wider than the
       * stored type.
       */
      assert(local_val - i < static_cast<index_t>(
                                 std::numeric_limits<details::index_t>::max()));
      global_val = static_cast<details::index_t>(local_val - i);
    }

    cluster_linked_list.at(partition_start + i) = global_val;
  }
}

template <device::concepts::barrier barrier_t,
          device::concepts::thread_id1 thread_id_t>
TRACCC_HOST_DEVICE inline void ccl_kernel(
    const clustering_config cfg, const thread_id_t& thread_id,
    const edm::silicon_cell_collection::const_view& cells_view,
    const detector_conditions_description::const_view& det_cond_view,
    unsigned int& partition_start, unsigned int& partition_end,
    vecmem::data::vector_view<details::index_t> f_view,
    vecmem::data::vector_view<details::index_t> gf_view,
    vecmem::data::vector_view<details::fallback_index_t> f_backup_view,
    vecmem::data::vector_view<details::fallback_index_t> gf_backup_view,
    vecmem::data::vector_view<unsigned char> adjc_backup_view,
    vecmem::data::vector_view<details::fallback_index_t> adjv_backup_view,
    vecmem::device_atomic_ref<std::uint32_t> backup_mutex,
    const barrier_t& barrier,
    vecmem::data::vector_view<details::index_t> cluster_linked_list_view,
    vecmem::data::vector_view<std::uint64_t> cluster_keys_view) {
  // Construct device containers around the views.
  const edm::silicon_cell_collection::const_device cells_device(cells_view);
  const detector_conditions_description::const_device det_cond(det_cond_view);
  vecmem::device_vector<details::index_t> f_primary(f_view);
  vecmem::device_vector<details::index_t> gf_primary(gf_view);
  vecmem::device_vector<details::fallback_index_t> f_backup(f_backup_view);
  vecmem::device_vector<details::fallback_index_t> gf_backup(gf_backup_view);
  vecmem::device_vector<unsigned char> adjc_backup(adjc_backup_view);
  vecmem::device_vector<details::fallback_index_t> adjv_backup(
      adjv_backup_view);
  vecmem::device_vector<details::index_t> cluster_linked_list(
      cluster_linked_list_view);
  vecmem::device_vector<std::uint64_t> cluster_keys(cluster_keys_view);

  mutex<std::uint32_t> mutex(backup_mutex);
  unique_lock lock(mutex, std::defer_lock);

  const unsigned int num_cells = cells_device.size();

  /*
   * First, we determine the exact range of cells that is to be examined
   * by this block of threads. We start from an initial range determined
   * by the block index multiplied by the target number of cells per
   * block. We then shift both the start and the end of the block forward
   * (to a later point in the array); start and end may be moved different
   * amounts.
   */
  if (thread_id.getLocalThreadIdX() == 0) {
    unsigned int start = thread_id.getBlockIdX() * cfg.target_partition_size();
    assert(start < num_cells);
    unsigned int end = std::min(num_cells, start + cfg.target_partition_size());

    /*
     * Next, shift the starting point to a position further in the
     * array; the purpose of this is to ensure that we are not operating
     * on any cells that have been claimed by the previous block (if
     * any).
     */
    while (start != 0 && start < num_cells &&
           cells_device.module_index().at(start - 1) ==
               cells_device.module_index().at(start) &&
           cells_device.channel1().at(start) <=
               cells_device.channel1().at(start - 1) + 1) {
      ++start;
    }

    /*
     * Then, claim as many cells as we need past the naive end of the
     * current block to ensure that we do not end our partition on a
     * cell that is not a possible boundary!
     */
    while (end < num_cells &&
           cells_device.module_index().at(end - 1) ==
               cells_device.module_index().at(end) &&
           cells_device.channel1().at(end) <=
               cells_device.channel1().at(end - 1) + 1) {
      ++end;
    }
    partition_start = start;
    partition_end = end;
    assert(partition_start <= partition_end);
  }

  barrier.blockBarrier();

  // It seems that sycl runs into undefined behaviour when calling
  // group synchronisation functions when some threads have already run
  // into a return. As such, we cannot use returns in this kernel.

  // Get partition for this thread group
  const unsigned int size = partition_end - partition_start;

  // If the size is zero, we can just retire the whole block.
  if (size == 0) {
    return;
  }

  /*
   * If our partition is too large, we need to handle this specific edge
   * case. The first thread of the block will attempt to enter a critical
   * section by obtaining a lock on a mutex in global memory. When this is
   * obtained, we can use some memory in global memory instead of the shared
   * memory. This can be done more efficiently, but this should be a very
   * rare edge case.
   */
  if (size > cfg.max_partition_size()) [[unlikely]] {
    if (thread_id.getLocalThreadIdX() == 0) {
      lock.lock();
    }

    barrier.blockBarrier();

    unsigned char* adjc = adjc_backup.data() + (thread_id.getLocalThreadIdX() *
                                                cfg.max_cells_per_thread *
                                                cfg.backup_size_multiplier);
    details::fallback_index_t* adjv =
        adjv_backup.data() +
        (thread_id.getLocalThreadIdX() * 4 * cfg.max_cells_per_thread *
         cfg.backup_size_multiplier);
    ccl_core(thread_id, partition_start, partition_end, f_backup, gf_backup,
             adjv, adjc, cells_device, det_cond, barrier, cluster_linked_list,
             cluster_keys);

  } else {
    /*
     * Vector of indices of the adjacent cells.
     */
    details::index_t adjv[details::CELLS_PER_THREAD_STACK_LIMIT * 4];

    /*
     * The number of adjacent cells for each cell must start at zero, to
     * avoid uninitialized memory. adjv does not need to be zeroed, as
     * we will only access those values if adjc indicates that the value
     * is set.
     */
    unsigned char adjc[details::CELLS_PER_THREAD_STACK_LIMIT];

    ccl_core(thread_id, partition_start, partition_end, f_primary, gf_primary,
             adjv, adjc, cells_device, det_cond, barrier, cluster_linked_list,
             cluster_keys);
  }

  barrier.blockBarrier();
}
}  // namespace traccc::device
