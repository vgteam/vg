/// \file unittest/ordered_parallel_output.cpp
///
/// Unit tests for build_and_write_in_order().

#include <algorithm>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <vector>

#include "../../src/unittest/catch.hpp"
#include "../ordered_parallel_output.hpp"

namespace vg {
namespace unittest {

using namespace std;

/// The result of one run of build_and_write_in_order().
struct OrderedRun {
    /// The indexes and items, in the order they were written.
    vector<pair<size_t, size_t>> written;
    /// The largest total cost of the items that were built or being built,
    /// and not yet written.
    size_t max_cost_in_memory = 0;
    /// True if every write ran in the thread that started the run.
    bool written_in_calling_thread = true;
};

/// Run build_and_write_in_order() with the given costs, where the item for
/// index i is i * i.
static OrderedRun run_in_order(const vector<size_t>& costs, size_t threads, size_t batch_cost_per_thread) {
    OrderedRun run;
    mutex lock;
    size_t cost_in_memory = 0;
    thread::id calling_thread = this_thread::get_id();
    build_and_write_in_order<size_t>(
        costs.size(), threads, batch_cost_per_thread,
        [&](size_t i) {
            return costs[i];
        },
        [&](size_t i) {
            lock_guard<mutex> guard(lock);
            cost_in_memory += costs[i];
            run.max_cost_in_memory = std::max(run.max_cost_in_memory, cost_in_memory);
            return i * i;
        },
        [&](size_t i, const size_t& item) {
            lock_guard<mutex> guard(lock);
            cost_in_memory -= costs[i];
            run.written.emplace_back(i, item);
            if (this_thread::get_id() != calling_thread) {
                run.written_in_calling_thread = false;
            }
        }
    );
    return run;
}

/// Return true if the run wrote the item of every index once, in order.
static bool written_in_order(const OrderedRun& run, size_t count) {
    if (run.written.size() != count) {
        return false;
    }
    for (size_t i = 0; i < count; i++) {
        if (run.written[i] != make_pair(i, i * i)) {
            return false;
        }
    }
    return true;
}

TEST_CASE("Items are written in the order of their indexes, in the calling thread", "[ordered_parallel_output]") {
    // Costs of 0 to 3, so that some items are free.
    vector<size_t> costs;
    for (size_t i = 0; i < 100; i++) {
        costs.push_back(i % 4);
    }

    for (size_t threads : {0, 1, 2, 3, 8}) {
        for (size_t batch_cost_per_thread : {1, 3, 10, 1000}) {
            INFO("threads " << threads << ", batch cost per thread " << batch_cost_per_thread);
            OrderedRun run = run_in_order(costs, threads, batch_cost_per_thread);
            REQUIRE(written_in_order(run, costs.size()));
            REQUIRE(run.written_in_calling_thread);
        }
    }
}

TEST_CASE("Two batches of items at most are in memory at once", "[ordered_parallel_output]") {
    vector<size_t> costs;
    for (size_t i = 0; i < 200; i++) {
        costs.push_back(1 + i % 5);
    }

    for (size_t threads : {2, 4}) {
        size_t batch_cost_per_thread = 5;
        INFO("threads " << threads);
        OrderedRun run = run_in_order(costs, threads, batch_cost_per_thread);
        REQUIRE(written_in_order(run, costs.size()));
        REQUIRE(run.max_cost_in_memory <= 2 * threads * batch_cost_per_thread);
    }
}

TEST_CASE("An item that costs more than a batch gets a batch of its own", "[ordered_parallel_output]") {
    // With 2 threads and a cost of 3 per thread, a batch costs at most 6. The
    // batches are {1, 2}, {50}, {1, 1}, {100}, {1, 1}, {100} and {1}, and two
    // batches next to each other cost at most 102.
    vector<size_t> costs = {1, 2, 50, 1, 1, 100, 1, 1, 100, 1};
    OrderedRun run = run_in_order(costs, 2, 3);
    REQUIRE(written_in_order(run, costs.size()));
    REQUIRE(run.max_cost_in_memory <= 102);
}

TEST_CASE("No items means no writes", "[ordered_parallel_output]") {
    for (size_t threads : {1, 4}) {
        REQUIRE(run_in_order({}, threads, 10).written.empty());
    }
}

TEST_CASE("A cost per thread too large to multiply means one batch", "[ordered_parallel_output]") {
    // 4 * 2^62 wraps to 0, which would put each item in a batch of its own.
    vector<size_t> costs = {5, 5, 5};
    OrderedRun run = run_in_order(costs, 4, size_t(1) << 62);
    REQUIRE(written_in_order(run, costs.size()));
    REQUIRE(run.max_cost_in_memory == 15);
}

TEST_CASE("An exception from cost, build or write reaches the caller", "[ordered_parallel_output]") {
    // Throw at index 37 in step fail_in: 0 for cost, 1 for build, 2 for write.
    auto run_with_failure = [](size_t threads, size_t fail_in) {
        auto fail_at = [&](size_t step, size_t i) {
            if (step == fail_in && i == 37) {
                throw runtime_error("failure");
            }
        };
        build_and_write_in_order<size_t>(100, threads, 2,
            [&](size_t i) {
                fail_at(0, i);
                return size_t(1);
            },
            [&](size_t i) {
                fail_at(1, i);
                return i;
            },
            [&](size_t i, const size_t&) {
                fail_at(2, i);
            });
    };

    for (size_t threads : {1, 4}) {
        for (size_t fail_in : {0, 1, 2}) {
            if (threads == 1 && fail_in == 0) {
                // One thread never asks for costs.
                continue;
            }
            INFO("threads " << threads << ", step " << fail_in);
            REQUIRE_THROWS_AS(run_with_failure(threads, fail_in), runtime_error);
        }
    }
}

}
}
