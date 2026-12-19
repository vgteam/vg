/// \file assembly_job_dispatcher.cpp
///
/// Unit tests for the dispatcher that says which of the assembly proposer's jobs starts next, and on
/// how many threads.

#include "../../src/unittest/catch.hpp"
#include "../assembly_job_dispatcher.hpp"

#include <algorithm>
#include <chrono>
#include <set>
#include <utility>
#include <vector>

namespace vg::unittest {

using namespace std;
using multipass::AssemblerDatasheet;
using multipass::AssemblyJobDispatcher;
using multipass::WindowFootprint;
using Job = AssemblyJobDispatcher::Job;
using Kind = AssemblyJobDispatcher::Job::Kind;
using Order = AssemblyJobDispatcher::Order;
using OrderKind = AssemblyJobDispatcher::Order::Kind;

/// The time `minutes` minutes after the dispatcher's clock starts.
static AssemblyJobDispatcher::Clock::time_point at(int minutes) {
    return AssemblyJobDispatcher::Clock::time_point() + std::chrono::minutes(minutes);
}

/// A unit's footprint with `window_bases` window bases and, where `far_more`, a stretch of 2 Mb of
/// reference, all of it high-copy.
static WindowFootprint footprint(double window_bases, bool far_more = false) {
    WindowFootprint made;
    made.window_bases = window_bases;
    if (far_more) {
        made.span_bases = 2e6;
        made.repeats.repeated = 2000000;
        made.repeats.high_copy = 2000000;
    }
    return made;
}

/// A datasheet whose run costs grow as the bases of their reads, 8 times for a stretch of only
/// repeated bases, where 1 Mb of high-copy bases marks runs that may cost far more, and runs on 50
/// bases of reads or fewer are short.
static AssemblerDatasheet test_datasheet() {
    AssemblerDatasheet sheet;
    sheet.cost_size_power = 1.0;
    sheet.cost_repeat_factor = 8.0;
    sheet.far_more_high_copy_bases = 1e6;
    sheet.short_run_bases = 50.0;
    return sheet;
}

/// Limits of `threads` threads, at least 4 for a run or a finish, at most 16 for a finish, and 8
/// units' reads written at once.
static AssemblyJobDispatcher::Limits limits(int threads) {
    return AssemblyJobDispatcher::Limits{.threads = threads, .least = 4, .finish_most = 16, .writers = 8};
}

/// Start the writing of `units` units' reads in `dispatcher` at time 0, and return the jobs in the
/// order they started.
static vector<Job> start_writing(AssemblyJobDispatcher& dispatcher, size_t units) {
    vector<Job> started;
    for (size_t i = 0; i < units; ++i) {
        const Order next = dispatcher.next(at(0), false);
        REQUIRE(next.kind == OrderKind::start);
        REQUIRE(next.job.kind == Kind::write_reads);
        started.push_back(next.job);
    }
    return started;
}

/// End the job of `writing` that writes `unit`'s reads, which come to `bases` bases for each of its
/// assemblies.
static void write(AssemblyJobDispatcher& dispatcher, const vector<Job>& writing, size_t unit,
                  const vector<double>& bases) {
    const auto job = std::ranges::find(writing, unit, &Job::unit);
    REQUIRE(job != writing.end());
    dispatcher.release(*job, job->held);
    dispatcher.reads_written(unit, bases);
}

/// End the run `job`, stopped where `stopped`, and return what follows.
static AssemblyJobDispatcher::RunEnd end_run(AssemblyJobDispatcher& dispatcher, const Job& job,
                                             bool stopped = false) {
    dispatcher.release(job, job.held);
    return dispatcher.run_ended(job, stopped);
}

/// Return the units of `jobs`, in their order.
static vector<size_t> units_of(const vector<Job>& jobs) {
    vector<size_t> units;
    for (const Job& job : jobs) {
        units.push_back(job.unit);
    }
    return units;
}

/// Require that `order` starts a run of `unit`'s assembly `assembly` on `threads` threads, in the
/// lane where `lane`, and return the job.
static Job require_run(const Order& order, size_t unit, int threads, bool lane = false,
                       int assembly = 0) {
    REQUIRE(order.kind == OrderKind::start);
    REQUIRE(order.job.kind == Kind::assemble);
    REQUIRE(order.job.unit == unit);
    REQUIRE(order.job.assembly == assembly);
    REQUIRE(order.job.threads == threads);
    REQUIRE(order.job.lane == lane);
    return order.job;
}

/// Require that `order` starts `unit`'s finish on `threads` threads, and return the job.
static Job require_finish(const Order& order, size_t unit, int threads) {
    REQUIRE(order.kind == OrderKind::start);
    REQUIRE(order.job.kind == Kind::finish);
    REQUIRE(order.job.unit == unit);
    REQUIRE(order.job.threads == threads);
    return order.job;
}

/// Says no run is well under way.
static bool never_under_way(size_t, int) {
    return false;
}

TEST_CASE("Units' reads are written the largest window first, eight units at once",
          "[assembly_job_dispatcher]") {
    vector<WindowFootprint> footprints;
    for (int u = 0; u < 10; ++u) {
        footprints.push_back(footprint(u + 1));
    }
    AssemblyJobDispatcher dispatcher(footprints, test_datasheet(), limits(64), never_under_way);
    const vector<Job> writing = start_writing(dispatcher, 8);
    REQUIRE(units_of(writing) == vector<size_t>{9, 8, 7, 6, 5, 4, 3, 2});
    REQUIRE(dispatcher.next(at(0), false).kind == OrderKind::wait);
    // As one unit's reads are written, the next unit's reads start before any run.
    write(dispatcher, writing, 9, {50.0});
    const Order next = dispatcher.next(at(0), false);
    REQUIRE(next.kind == OrderKind::start);
    REQUIRE(next.job.kind == Kind::write_reads);
    REQUIRE(next.job.unit == 1);
}

TEST_CASE("Runs start costliest first, each on its share of the threads by its predicted cost",
          "[assembly_job_dispatcher]") {
    AssemblyJobDispatcher dispatcher({footprint(10), footprint(20), footprint(30)}, test_datasheet(),
                                     limits(64), never_under_way);
    const vector<Job> writing = start_writing(dispatcher, 3);
    write(dispatcher, writing, 0, {300.0});
    write(dispatcher, writing, 1, {200.0});
    write(dispatcher, writing, 2, {100.0});
    // 64 threads by costs of 300, 200 and 100 out of 600: 32, 21 and 11. The windows grow the other
    // way, so the order is by cost.
    require_run(dispatcher.next(at(0), false), 0, 32);
    require_run(dispatcher.next(at(0), false), 1, 21);
    require_run(dispatcher.next(at(0), false), 2, 11);
    REQUIRE(dispatcher.next(at(0), false).kind == OrderKind::wait);
}

TEST_CASE("With the default datasheet, a run's cost is the bases of its reads, and no run gets the lane",
          "[assembly_job_dispatcher]") {
    AssemblyJobDispatcher dispatcher({footprint(10, true), footprint(5)}, AssemblerDatasheet(),
                                     limits(64), never_under_way);
    const vector<Job> writing = start_writing(dispatcher, 2);
    write(dispatcher, writing, 0, {100.0});
    write(dispatcher, writing, 1, {300.0});
    // Costs of 300 and 100 out of 400: 48 and 16.
    require_run(dispatcher.next(at(0), false), 1, 48);
    require_run(dispatcher.next(at(0), false), 0, 16);
}

TEST_CASE("A run that may cost far more starts in the lane, taking its share beyond the lane's from the free threads",
          "[assembly_job_dispatcher]") {
    AssemblyJobDispatcher dispatcher({footprint(10, true), footprint(5)}, test_datasheet(), limits(64),
                                     never_under_way);
    REQUIRE(dispatcher.lane_threads() == 32);
    const vector<Job> writing = start_writing(dispatcher, 2);
    write(dispatcher, writing, 0, {100.0});
    write(dispatcher, writing, 1, {100.0});
    // Costs of 800 and 100 out of 900: the first's share, 57 of 64, is the lane's 32 and 25 free
    // ones; the other's share, 7, is what is left.
    const Job lane = require_run(dispatcher.next(at(0), false), 0, 57, true);
    REQUIRE(lane.held == 25);
    require_run(dispatcher.next(at(0), false), 1, 7);
    REQUIRE(dispatcher.next(at(0), false).kind == OrderKind::wait);
}

TEST_CASE("While runs of giraffe wait for threads, only a run in the lane starts, on the lane's threads alone",
          "[assembly_job_dispatcher]") {
    AssemblyJobDispatcher dispatcher({footprint(10, true), footprint(5)}, test_datasheet(), limits(64),
                                     never_under_way);
    const vector<Job> writing = start_writing(dispatcher, 2);
    write(dispatcher, writing, 0, {100.0});
    write(dispatcher, writing, 1, {100.0});
    require_run(dispatcher.next(at(0), true), 0, 32, true);
    REQUIRE(dispatcher.next(at(0), true).kind == OrderKind::wait);
    require_run(dispatcher.next(at(0), false), 1, 7);
}

TEST_CASE("A run that may cost far more gets a quarter of the threads off the lane, or half where there is no lane",
          "[assembly_job_dispatcher]") {
    SECTION("With a lane") {
        AssemblyJobDispatcher dispatcher({footprint(10, true), footprint(5, true)}, test_datasheet(),
                                         limits(64), never_under_way);
        const vector<Job> writing = start_writing(dispatcher, 2);
        write(dispatcher, writing, 0, {100.0});
        write(dispatcher, writing, 1, {10.0});
        require_run(dispatcher.next(at(0), true), 0, 32, true);
        // Its share by its cost of 80 out of 880 is 6 threads.
        require_run(dispatcher.next(at(0), false), 1, 16);
    }
    SECTION("With too few threads for a lane") {
        AssemblyJobDispatcher dispatcher({footprint(10, true), footprint(5, true)}, test_datasheet(),
                                         limits(12), never_under_way);
        REQUIRE(dispatcher.lane_threads() == 0);
        const vector<Job> writing = start_writing(dispatcher, 2);
        write(dispatcher, writing, 1, {10.0});
        // The first unit's reads are not written yet. At the other's 2 bases of reads per window
        // base, its window predicts 20 bases, a cost of 160. So the written unit's share by its cost
        // of 80 out of 240 is 4 threads.
        require_run(dispatcher.next(at(0), false), 1, 6);
    }
}

TEST_CASE("While the lane is open, a run or finish outside it holds at most the threads outside the lane",
          "[assembly_job_dispatcher]") {
    AssemblyJobDispatcher dispatcher({footprint(10), footprint(5, true)}, test_datasheet(), limits(16),
                                     never_under_way);
    REQUIRE(dispatcher.lane_threads() == 8);
    const vector<Job> writing = start_writing(dispatcher, 2);
    write(dispatcher, writing, 0, {300.0});
    write(dispatcher, writing, 1, {5.0});
    require_run(dispatcher.next(at(0), false), 1, 8, true);
    // Costs of 300 and 40 out of 340: the first unit's share is 14 threads, but only 8 are outside
    // the lane.
    const Job run = require_run(dispatcher.next(at(0), false), 0, 8);
    end_run(dispatcher, run);
    require_finish(dispatcher.next(at(0), false), 0, 8);
}

TEST_CASE("A second run that may cost far more starts off the lane, and moves to the lane once it is free",
          "[assembly_job_dispatcher]") {
    set<pair<size_t, int>> well_along;
    size_t asks = 0;
    AssemblyJobDispatcher dispatcher(
        {footprint(30, true), footprint(20, true), footprint(10)}, test_datasheet(), limits(64),
        [&well_along, &asks](size_t unit, int assembly) {
            ++asks;
            return well_along.contains({unit, assembly});
        });
    const vector<Job> writing = start_writing(dispatcher, 3);
    write(dispatcher, writing, 0, {100.0});
    write(dispatcher, writing, 1, {50.0});
    write(dispatcher, writing, 2, {10.0});
    // Costs of 800, 400 and 10 out of 1210: the costliest runs in the lane on its share of 42
    // threads, 10 of them free ones, and the second off the lane on its share of 21, more than a
    // quarter of the threads. The third's 4 threads are more than the 1 left.
    const Job lane = require_run(dispatcher.next(at(0), false), 0, 42, true);
    const Job off_lane = require_run(dispatcher.next(at(0), false), 1, 21);
    REQUIRE(dispatcher.next(at(0), false).kind == OrderKind::wait);
    REQUIRE(end_run(dispatcher, lane).contigs);
    // 11 threads are free now.

    SECTION("A run not yet well under way moves to the lane, and its copy gives the contigs once the first run is stopped") {
        const Order moved = dispatcher.next(at(12), false);
        REQUIRE(moved.kind == OrderKind::start);
        REQUIRE(moved.job.kind == Kind::move_to_lane);
        REQUIRE(moved.job.unit == 1);
        REQUIRE(moved.job.threads == 32);
        REQUIRE(moved.job.held == 0);
        const AssemblyJobDispatcher::RunEnd first_end = end_run(dispatcher, off_lane, true);
        REQUIRE(!first_end.contigs);
        REQUIRE(!first_end.last);
        const AssemblyJobDispatcher::RunEnd copy_end = end_run(dispatcher, moved.job);
        REQUIRE(copy_end.contigs);
        REQUIRE(!copy_end.stop_other);
        REQUIRE(copy_end.last);
        // The lane has closed, as its last unit is assembled, and its threads went to the other
        // jobs: 36 threads, more than the 32 outside the lane.
        require_finish(dispatcher.next(at(12), false), 0, 16);
        require_finish(dispatcher.next(at(12), false), 1, 16);
        require_run(dispatcher.next(at(12), false), 2, 4);
    }

    SECTION("A run moved to the lane that ends before it sees its stop flag gives the contigs, and its copy stops") {
        const Order moved = dispatcher.next(at(12), false);
        REQUIRE(moved.job.kind == Kind::move_to_lane);
        const AssemblyJobDispatcher::RunEnd first_end = end_run(dispatcher, off_lane);
        REQUIRE(first_end.contigs);
        REQUIRE(first_end.stop_other);
        REQUIRE(!first_end.last);
        // The second unit's finish waits for its copy to end; the copy holds the lane.
        require_finish(dispatcher.next(at(12), false), 0, 16);
        require_run(dispatcher.next(at(12), false), 2, 4);
        REQUIRE(dispatcher.next(at(12), false).kind == OrderKind::wait);
        const AssemblyJobDispatcher::RunEnd copy_end = end_run(dispatcher, moved.job, true);
        REQUIRE(!copy_end.contigs);
        REQUIRE(copy_end.last);
        require_finish(dispatcher.next(at(12), false), 1, 16);
    }

    SECTION("A run that has not run long enough does not move, and the assembler is asked at most every half minute") {
        // At 9 minutes the run off the lane has run for less than the 10 it needs. The first unit's
        // finish asks for 16 threads, more than the 11 free. The assembler is asked whether the run
        // is well under way to see whether the lane can close, not whether the run can move.
        REQUIRE(dispatcher.next(at(9), false).kind == OrderKind::wait);
        REQUIRE(asks == 1);
        REQUIRE(dispatcher.next(at(9) + std::chrono::seconds(10), false).kind == OrderKind::wait);
        REQUIRE(asks == 1);
        REQUIRE(dispatcher.next(at(9) + std::chrono::seconds(40), false).kind == OrderKind::wait);
        REQUIRE(asks == 2);
    }

    SECTION("A run well under way stays where it is, and the lane's threads go to the other jobs") {
        well_along.insert({1, 0});
        REQUIRE(dispatcher.next(at(12), false).kind == OrderKind::lane_closed);
        // The first unit's finish starts on 16 threads, more than the 11 free before the lane
        // closed, and the third unit's run, which waited for threads, starts after it.
        require_finish(dispatcher.next(at(12), false), 0, 16);
        require_run(dispatcher.next(at(12), false), 2, 4);
        REQUIRE(asks == 1);
    }
}

TEST_CASE("A run off the lane on as many threads as the lane has stays where it is",
          "[assembly_job_dispatcher]") {
    AssemblyJobDispatcher dispatcher({footprint(20, true), footprint(10, true)}, test_datasheet(),
                                     limits(64), never_under_way);
    const vector<Job> writing = start_writing(dispatcher, 2);
    write(dispatcher, writing, 0, {100.0});
    write(dispatcher, writing, 1, {100.0});
    // Costs of 800 and 800: each run's share is 32 threads.
    const Job lane = require_run(dispatcher.next(at(0), false), 0, 32, true);
    require_run(dispatcher.next(at(0), false), 1, 32);
    end_run(dispatcher, lane);
    // A copy in the lane would run on no more threads, so the run stays where it is. No unit left
    // can use the lane, so it closes, and the first unit's finish starts on its threads.
    REQUIRE(dispatcher.next(at(12), false).kind == OrderKind::lane_closed);
    require_finish(dispatcher.next(at(12), false), 0, 16);
}

TEST_CASE("A run's cost grows geometrically with the repeated share of its stretch, and only high-copy bases put it in the lane",
          "[assembly_job_dispatcher]") {
    // Half of the first unit's stretch is repeated, and none of it is high-copy.
    WindowFootprint half_repeated = footprint(20);
    half_repeated.span_bases = 2e6;
    half_repeated.repeats.repeated = 1000000;
    AssemblyJobDispatcher dispatcher({half_repeated, footprint(10)}, test_datasheet(), limits(64),
                                     never_under_way);
    const vector<Job> writing = start_writing(dispatcher, 2);
    write(dispatcher, writing, 0, {100.0});
    write(dispatcher, writing, 1, {100.0});
    // Costs of 100 x 8^0.5 = 283 and 100: 47 of the 64 threads for the first run, off the lane,
    // where cost growing linearly with the share (450) would give 52, cost from the high-copy share
    // (100) 32, and a lane taken by repeated bases would hold the run.
    require_run(dispatcher.next(at(0), false), 0, 47);
    require_run(dispatcher.next(at(0), false), 1, 17);
}

TEST_CASE("A short run starts on free threads while the costliest ready run waits for more, for at most the short-run wait",
          "[assembly_job_dispatcher]") {
    AssemblyJobDispatcher dispatcher({footprint(30), footprint(20), footprint(10), footprint(5)},
                                     test_datasheet(), limits(16), never_under_way);
    const vector<Job> writing = start_writing(dispatcher, 4);
    // The first unit's reads are written first. The other units' windows predict their weights at
    // its 100 bases of reads per 30 window bases, so its share is 16 x 100 / (65 x 100 / 30) = 7.4
    // threads.
    write(dispatcher, writing, 0, {100.0});
    require_run(dispatcher.next(at(0), false), 0, 7);
    write(dispatcher, writing, 1, {400.0});
    write(dispatcher, writing, 2, {10.0});
    write(dispatcher, writing, 3, {10.0});
    // Costs of 100, 400, 10 and 10 out of 520: the second unit's run asks for 12 threads, more than
    // the 9 free, and waits; a short run starts meanwhile.
    const Order short_run = dispatcher.next(at(0), false);
    require_run(short_run, 2, 4);
    REQUIRE(short_run.job.short_run);

    SECTION("Within the wait, another short run starts") {
        const Order next = dispatcher.next(at(4), false);
        require_run(next, 3, 4);
        REQUIRE(next.job.short_run);
    }

    SECTION("After the wait, nothing starts ahead of the costliest ready run") {
        REQUIRE(dispatcher.next(at(6), false).kind == OrderKind::wait);
    }
}

TEST_CASE("A finish holds at most the finish limit",
          "[assembly_job_dispatcher]") {
    AssemblyJobDispatcher dispatcher({footprint(10), footprint(20)}, test_datasheet(), limits(64),
                                     never_under_way);
    const vector<Job> writing = start_writing(dispatcher, 2);
    write(dispatcher, writing, 0, {100.0});
    write(dispatcher, writing, 1, {300.0});
    const Job first = require_run(dispatcher.next(at(0), false), 1, 48);
    require_run(dispatcher.next(at(0), false), 0, 16);
    end_run(dispatcher, first);
    // Its share is 48 threads.
    require_finish(dispatcher.next(at(0), false), 1, 16);
}

TEST_CASE("A finish starts before a ready run", "[assembly_job_dispatcher]") {
    AssemblyJobDispatcher dispatcher({footprint(10), footprint(20), footprint(30)}, test_datasheet(),
                                     limits(16), never_under_way);
    const vector<Job> writing = start_writing(dispatcher, 3);
    write(dispatcher, writing, 0, {100.0});
    write(dispatcher, writing, 1, {300.0});
    write(dispatcher, writing, 2, {600.0});
    // Costs of 600, 300 and 100 out of 1000: 10 and 5 threads start, and the last run's 4 are more
    // than the 1 left.
    const Job first = require_run(dispatcher.next(at(0), false), 2, 10);
    require_run(dispatcher.next(at(0), false), 1, 5);
    REQUIRE(dispatcher.next(at(0), false).kind == OrderKind::wait);
    end_run(dispatcher, first);
    // 11 threads are free, enough for the waiting run, but the finish starts first.
    require_finish(dispatcher.next(at(0), false), 2, 10);
}

TEST_CASE("A finish's share is among the units left to finish, so the last finish gets the most threads",
          "[assembly_job_dispatcher]") {
    AssemblyJobDispatcher dispatcher({footprint(10), footprint(20), footprint(30)}, test_datasheet(),
                                     limits(32), never_under_way);
    const vector<Job> writing = start_writing(dispatcher, 3);
    write(dispatcher, writing, 0, {100.0});
    write(dispatcher, writing, 1, {100.0});
    write(dispatcher, writing, 2, {200.0});
    // Costs of 200, 100 and 100 out of 400: 16, 8 and 8 threads.
    const Job third_run = require_run(dispatcher.next(at(0), false), 2, 16);
    const Job first_run = require_run(dispatcher.next(at(0), false), 0, 8);
    const Job second_run = require_run(dispatcher.next(at(0), false), 1, 8);
    end_run(dispatcher, third_run);
    const Job third_finish = require_finish(dispatcher.next(at(0), false), 2, 16);
    end_run(dispatcher, first_run);
    const Job first_finish = require_finish(dispatcher.next(at(0), false), 0, 8);
    dispatcher.release(third_finish, third_finish.held);
    dispatcher.finish_ended(2);
    dispatcher.release(first_finish, first_finish.held);
    dispatcher.finish_ended(0);
    end_run(dispatcher, second_run);
    // The last unit's share among all units would be 8 threads; among the units left, it is all 32,
    // held to the finish limit.
    require_finish(dispatcher.next(at(0), false), 1, 16);
}

TEST_CASE("A unit's weight is the sum of its assemblies' costs, and its finish waits for all of them",
          "[assembly_job_dispatcher]") {
    AssemblyJobDispatcher dispatcher({footprint(10), footprint(20)}, test_datasheet(), limits(64),
                                     never_under_way);
    const vector<Job> writing = start_writing(dispatcher, 2);
    write(dispatcher, writing, 0, {100.0, 50.0});
    write(dispatcher, writing, 1, {150.0});
    // Costs of 150, 100 and 50 out of 300: 32, 21 and 11 threads.
    require_run(dispatcher.next(at(0), false), 1, 32);
    const Job first = require_run(dispatcher.next(at(0), false), 0, 21, false, 0);
    const Job second = require_run(dispatcher.next(at(0), false), 0, 11, false, 1);
    // `last` says that no run of this assembly is left running; the unit's other assembly runs on.
    REQUIRE(end_run(dispatcher, first).last);
    REQUIRE(dispatcher.next(at(0), false).kind == OrderKind::wait);
    end_run(dispatcher, second);
    require_finish(dispatcher.next(at(0), false), 0, 16);
}

TEST_CASE("A run of giraffe starts on the threads it asks for, or on all the free ones where at least the fewest a run holds are free",
          "[assembly_job_dispatcher]") {
    AssemblyJobDispatcher dispatcher({footprint(10)}, test_datasheet(), limits(16), never_under_way);
    REQUIRE(dispatcher.lend(10) == 10);
    // 6 threads are free.
    REQUIRE(dispatcher.can_lend(32));
    REQUIRE(dispatcher.lend(32) == 6);
    REQUIRE(!dispatcher.can_lend(32));
    dispatcher.give_back(3);
    REQUIRE(!dispatcher.can_lend(32));
    REQUIRE(dispatcher.can_lend(2));
}

TEST_CASE("The dispatcher is done once every unit is finished and no run of giraffe waits",
          "[assembly_job_dispatcher]") {
    AssemblyJobDispatcher dispatcher({footprint(10)}, test_datasheet(), limits(64), never_under_way);
    const vector<Job> writing = start_writing(dispatcher, 1);
    // A unit with no reads to assemble has its finish ready at once.
    write(dispatcher, writing, 0, {});
    const Order finish = dispatcher.next(at(0), false);
    REQUIRE(finish.kind == OrderKind::start);
    REQUIRE(finish.job.kind == Kind::finish);
    dispatcher.release(finish.job, finish.job.held);
    dispatcher.finish_ended(0);
    REQUIRE(dispatcher.next(at(0), true).kind == OrderKind::wait);
    REQUIRE(dispatcher.next(at(0), false).kind == OrderKind::done);
}

}
