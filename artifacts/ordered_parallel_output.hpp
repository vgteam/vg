#ifndef VG_ORDERED_PARALLEL_OUTPUT_HPP_INCLUDED
#define VG_ORDERED_PARALLEL_OUTPUT_HPP_INCLUDED

/// \file ordered_parallel_output.hpp
///
/// Build output items on several threads and write them in order.

/*
  Maybe this is a more general utility, but for now I'm leaving it in
  artifacts. -Jouni
*/

#include <atomic>
#include <cstddef>
#include <exception>
#include <limits>
#include <vector>

namespace vg {

/**
 * Build an item for each index from 0 to count - 1, and write the items in
 * the order of the indexes.
 *
 * write(i, item) always runs in the calling thread. With more than one thread,
 * we take the indexes in batches. Worker threads build one batch while the
 * calling thread writes the batch before it and then helps to build.
 *
 * Each index has a cost, such as the size of its item. The costs in a batch
 * add up to at most threads * batch_cost_per_thread, unless the batch is a
 * single index with a larger cost. At most two batches of items are in memory
 * at once. Larger batches balance the work better when items differ in cost.
 * Give each index a positive cost to bound the number of items in a batch.
 *
 * If cost(), build() or write() throws, we stop building and writing, and
 * rethrow the first exception after the threads finish.
 *
 * @pre With more than one thread, cost(i) and build(i) are safe to call from
 * several threads at once.
 *
 * @tparam Item Must be default-constructible and move-assignable.
 *
 * @param count The number of items.
 * @param threads The number of threads. 0 or 1 means one thread.
 * @param batch_cost_per_thread The cost limit of a batch, divided by threads.
 * @param cost Returns the cost of index i as a size_t.
 * @param build Returns the Item for index i.
 * @param write Takes index i and a const reference to its Item.
 */
template<class Item, class Cost, class Build, class Write>
void build_and_write_in_order(
    size_t count, size_t threads, size_t batch_cost_per_thread,
    const Cost& cost, const Build& build, const Write& write
) {
    if (threads <= 1) {
        for (size_t i = 0; i < count; i++) {
            Item item = build(i);
            write(i, item);
        }
        return;
    }

    // The first exception thrown in a parallel region. An exception must not
    // leave the region, so we rethrow it after the region ends. failed tells
    // the other threads to stop.
    std::exception_ptr failure;
    std::atomic<bool> failed(false);
    auto record_failure = [&]() {
        #pragma omp critical (build_and_write_in_order_failure)
        {
            if (!failure) {
                failure = std::current_exception();
            }
        }
        failed = true;
    };

    std::vector<size_t> costs(count);
    #pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
    for (size_t i = 0; i < count; i++) {
        if (failed) {
            continue;
        }
        try {
            costs[i] = cost(i);
        } catch (...) {
            record_failure();
        }
    }
    if (failure) {
        std::rethrow_exception(failure);
    }

    // If threads * batch_cost_per_thread overflows, batches have no cost limit.
    size_t max_batch_cost = std::numeric_limits<size_t>::max();
    if (batch_cost_per_thread <= max_batch_cost / threads) {
        max_batch_cost = threads * batch_cost_per_thread;
    }

    // `ready` holds the built items for the indexes from `ready_start` on.
    // `building` receives the items for the next batch.
    std::vector<Item> ready;
    size_t ready_start = 0;
    std::vector<Item> building;
    while (ready_start < count) {
        // Take indexes into the batch while their costs fit, and always at
        // least one index.
        size_t build_start = ready_start + ready.size();
        size_t build_end = build_start;
        size_t batch_cost = 0;
        while (build_end < count &&
               (build_end == build_start ||
                (batch_cost <= max_batch_cost && costs[build_end] <= max_batch_cost - batch_cost))) {
            batch_cost += costs[build_end];
            build_end++;
        }

        building.clear();
        building.resize(build_end - build_start);
        #pragma omp parallel num_threads(threads)
        {
            // The master thread is the calling thread.
            #pragma omp master
            {
                try {
                    for (size_t i = 0; i < ready.size() && !failed; i++) {
                        write(ready_start + i, static_cast<const Item&>(ready[i]));
                    }
                } catch (...) {
                    record_failure();
                }
            }
            // The other threads start building at once. The master thread
            // joins them when it has written its batch.
            #pragma omp for schedule(dynamic, 1) nowait
            for (size_t i = build_start; i < build_end; i++) {
                if (failed) {
                    continue;
                }
                try {
                    building[i - build_start] = build(i);
                } catch (...) {
                    record_failure();
                }
            }
        }
        if (failure) {
            std::rethrow_exception(failure);
        }
        ready_start = build_start;
        ready.swap(building);
    }
}

}

#endif
