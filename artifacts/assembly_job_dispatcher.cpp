/**
 * \file assembly_job_dispatcher.cpp
 * Implementations for the assembly proposer's job dispatcher and assembler datasheets.
 */

#include "assembly_job_dispatcher.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <numeric>
#include <stdexcept>
#include <string>

namespace vg::multipass {

/// How often the dispatcher asks the assembler whether a run is well under way, at most.
static constexpr std::chrono::seconds ask_every{30};

double AssemblerDatasheet::predicted_cost(double bases, double repeat_share) const {
    return std::pow(bases, cost_size_power) * std::pow(cost_repeat_factor, repeat_share);
}

bool AssemblerDatasheet::may_cost_far_more(double high_copy_bases) const {
    return far_more_high_copy_bases > 0.0 && high_copy_bases >= far_more_high_copy_bases;
}

AssemblyJobDispatcher::AssemblyJobDispatcher(
    const std::vector<WindowFootprint>& footprints, const AssemblerDatasheet& datasheet,
    const Limits& limits, std::function<bool(size_t unit, int assembly)> well_under_way)
    : datasheet(datasheet), limits(limits), asks_well_under_way(std::move(well_under_way)) {
    if (limits.least < 1 || limits.least > limits.threads) {
        throw std::invalid_argument("AssemblyJobDispatcher: the fewest threads of a job, "
                                    + std::to_string(limits.least) + ", must be from 1 to all "
                                    + std::to_string(limits.threads) + " threads");
    }
    units.reserve(footprints.size());
    for (const WindowFootprint& footprint : footprints) {
        units.push_back(Unit{.footprint = footprint,
                             .far_more = datasheet.may_cost_far_more((double)footprint.repeats.high_copy)});
    }
    write_order.resize(units.size());
    std::iota(write_order.begin(), write_order.end(), 0);
    std::ranges::stable_sort(write_order, std::greater<>(),
                             [this](size_t u) { return units[u].footprint.window_bases; });
    // Half the threads are kept for the lane where they are four jobs' worth or more.
    lane.threads = limits.threads >= 4 * limits.least ? limits.threads / 2 : 0;
    if (lane.threads > 0) {
        for (size_t u = 0; u < units.size(); ++u) {
            if (units[u].far_more) {
                lane.units.push_back(u);
            }
        }
    }
    lane.units_left = lane.units.size();
    lane.open = lane.units_left > 0;
    free_threads = lane.open ? limits.threads - lane.threads : limits.threads;
}

double AssemblyJobDispatcher::weight_of(size_t unit) const {
    const Unit& planned = units[unit];
    if (planned.written) {
        return planned.weight;
    }
    const double bases = written_window_bases > 0.0
                             ? planned.footprint.window_bases * written_bases / written_window_bases
                             : 0.0;
    return datasheet.predicted_cost(bases, planned.footprint.repeat_share());
}

double AssemblyJobDispatcher::all_weight() const {
    double total = 0.0;
    for (size_t u = 0; u < units.size(); ++u) {
        total += weight_of(u);
    }
    return total;
}

double AssemblyJobDispatcher::unfinished_weight() const {
    double total = 0.0;
    for (size_t u = 0; u < units.size(); ++u) {
        total += units[u].finished ? 0.0 : weight_of(u);
    }
    return total;
}

int AssemblyJobDispatcher::share(double weight, double total) const {
    if (total <= 0.0) {
        return limits.least;
    }
    return std::clamp((int)std::lround(limits.threads * weight / total), limits.least, limits.threads);
}

int AssemblyJobDispatcher::most_off_lane() const {
    // At least two jobs' worth, since the lane is half the threads and there is one only where they
    // are four jobs' worth or more.
    return limits.threads - (lane.open ? lane.threads : 0);
}

int AssemblyJobDispatcher::threads_off_lane(const ReadyRun& run, double total) const {
    int given = share(-run.negated_cost, total);
    if (units[run.unit].far_more) {
        given = std::max(given, lane.threads > 0 ? limits.threads / 4 : limits.threads / 2);
    }
    return std::min(given, most_off_lane());
}

bool AssemblyJobDispatcher::under_way(const std::pair<size_t, int>& assembly, Running& running_one,
                                      Clock::time_point now) const {
    if (!running_one.under_way && (!running_one.asked || now - *running_one.asked >= ask_every)) {
        running_one.asked = now;
        running_one.under_way = asks_well_under_way(assembly.first, assembly.second);
    }
    return running_one.under_way;
}

std::optional<std::pair<size_t, int>> AssemblyJobDispatcher::assembly_to_move(Clock::time_point now) {
    std::optional<std::pair<size_t, int>> first;
    Clock::time_point first_started;
    for (auto& [key, one] : running) {
        if (one.ended || one.moved || one.in_lane || !units[key.first].far_more
            || one.threads >= lane.threads || now - one.started < datasheet.lane_after
            || under_way(key, one, now)) {
            continue;
        }
        if (!first || one.started < first_started) {
            first = key;
            first_started = one.started;
        }
    }
    return first;
}

bool AssemblyJobDispatcher::lane_unusable(Clock::time_point now) {
    if (!std::ranges::all_of(lane.units, [this](size_t u) { return units[u].written; })) {
        return false;
    }
    if (std::ranges::any_of(ready_runs, [this](const ReadyRun& run) { return units[run.unit].far_more; })) {
        return false;
    }
    for (auto& [key, one] : running) {
        // A run off the lane can use it only by moving into it, which `assembly_to_move` allows only
        // on fewer threads than the lane has and before the run is well under way.
        if (!one.ended && units[key.first].far_more
            && (one.in_lane || one.moved
                || (one.threads < lane.threads && !under_way(key, one, now)))) {
            return false;
        }
    }
    return true;
}

void AssemblyJobDispatcher::close_lane() {
    lane.open = false;
    // A run that holds the lane gives its threads back as it ends.
    if (!lane.taken) {
        free_threads += lane.threads;
    }
}

std::optional<AssemblyJobDispatcher::Job> AssemblyJobDispatcher::lane_job(Clock::time_point now,
                                                                          bool giraffe_waiting) {
    if (const std::optional<std::pair<size_t, int>> moving = assembly_to_move(now)) {
        return Job{.kind = Job::Kind::move_to_lane, .unit = moving->first, .assembly = moving->second,
                   .threads = lane.threads, .lane = true};
    }
    const auto costliest = std::ranges::find_if(ready_runs, [this](const ReadyRun& run) {
        return units[run.unit].far_more;
    });
    if (costliest == ready_runs.end()) {
        return std::nullopt;
    }
    // Where its share is more than the lane, it takes the difference from the free threads, unless
    // runs of giraffe wait for them.
    const int extra = giraffe_waiting ? 0
                                      : std::clamp(share(-costliest->negated_cost, all_weight()) - lane.threads,
                                                   0, free_threads);
    return Job{.kind = Job::Kind::assemble, .unit = costliest->unit, .assembly = costliest->assembly,
               .threads = lane.threads + extra, .lane = true};
}

std::optional<AssemblyJobDispatcher::Job> AssemblyJobDispatcher::job_off_lane(Clock::time_point now) {
    if (!ready_finishes.empty()) {
        const size_t unit = ready_finishes.begin()->second;
        return Job{.kind = Job::Kind::finish, .unit = unit,
                   .threads = std::min({limits.finish_most, share(units[unit].weight, unfinished_weight()),
                                        most_off_lane()})};
    }
    if (next_write < units.size() && writing < (size_t)limits.writers) {
        return Job{.kind = Job::Kind::write_reads, .unit = write_order[next_write], .threads = 1};
    }
    if (ready_runs.empty()) {
        return std::nullopt;
    }
    const double total = all_weight();
    auto picked = ready_runs.begin();
    int given = threads_off_lane(*picked, total);
    if (given > free_threads) {
        if (waiting_run != *picked) {
            waiting_run = *picked;
            waiting_since = now;
        }
        if (now - waiting_since < datasheet.short_run_wait) {
            const auto shorter = std::find_if(std::next(picked), ready_runs.end(), [this, total](const ReadyRun& run) {
                return datasheet.short_run_bases > 0.0 && !units[run.unit].far_more
                       && units[run.unit].run_bases[run.assembly] <= datasheet.short_run_bases
                       && threads_off_lane(run, total) <= free_threads;
            });
            if (shorter != ready_runs.end()) {
                picked = shorter;
                given = threads_off_lane(*shorter, total);
            }
        }
    }
    return Job{.kind = Job::Kind::assemble, .unit = picked->unit, .assembly = picked->assembly,
               .threads = given, .short_run = picked != ready_runs.begin()};
}

AssemblyJobDispatcher::Order AssemblyJobDispatcher::start(Job job, Clock::time_point now) {
    job.held = job.lane ? job.threads - lane.threads : job.threads;
    if (job.held > free_threads) {
        return Order{.kind = Order::Kind::wait};
    }
    switch (job.kind) {
    case Job::Kind::write_reads:
        ++next_write;
        ++writing;
        break;
    case Job::Kind::move_to_lane: {
        Running& moved = running.at({job.unit, job.assembly});
        moved.moved = true;
        ++moved.runs;
        break;
    }
    case Job::Kind::finish:
        ready_finishes.erase(ready_finishes.begin());
        break;
    case Job::Kind::assemble:
        ready_runs.erase(std::ranges::find_if(ready_runs, [&job](const ReadyRun& run) {
            return run.unit == job.unit && run.assembly == job.assembly;
        }));
        running.try_emplace({job.unit, job.assembly},
                            Running{.started = now, .threads = job.threads, .in_lane = job.lane});
        break;
    }
    if (job.lane) {
        lane.taken = true;
    }
    free_threads -= job.held;
    return Order{.kind = Order::Kind::start, .job = job};
}

AssemblyJobDispatcher::Order AssemblyJobDispatcher::next(Clock::time_point now, bool giraffe_waiting) {
    if (!giraffe_waiting && units_finished == units.size()) {
        return Order{.kind = Order::Kind::done};
    }
    if (lane.open && !lane.taken) {
        if (const std::optional<Job> job = lane_job(now, giraffe_waiting)) {
            return start(*job, now);
        }
        if (lane_unusable(now)) {
            close_lane();
            return Order{.kind = Order::Kind::lane_closed};
        }
    }
    // Runs of giraffe that wait for free threads go before any job but one in the lane, which takes
    // none of the threads they wait for.
    if (giraffe_waiting) {
        return Order{.kind = Order::Kind::wait};
    }
    if (const std::optional<Job> job = job_off_lane(now)) {
        return start(*job, now);
    }
    return Order{.kind = Order::Kind::wait};
}

void AssemblyJobDispatcher::release(const Job& job, int held) {
    free_threads += held;
    if (job.lane) {
        lane.taken = false;
        if (!lane.open) {
            free_threads += lane.threads;
        }
    }
}

void AssemblyJobDispatcher::unit_assembled(size_t unit) {
    ready_finishes.emplace(-units[unit].weight, unit);
    if (!lane.open || !units[unit].far_more) {
        return;
    }
    --lane.units_left;
    if (lane.units_left == 0) {
        close_lane();
    }
}

void AssemblyJobDispatcher::reads_written(size_t unit, const std::vector<double>& bases) {
    --writing;
    Unit& written_unit = units[unit];
    for (size_t a = 0; a < bases.size(); ++a) {
        const double cost = datasheet.predicted_cost(bases[a], written_unit.footprint.repeat_share());
        written_unit.weight += cost;
        ready_runs.insert(ReadyRun{.negated_cost = -cost, .unit = unit, .assembly = (int)a});
        written_bases += bases[a];
    }
    written_unit.run_bases = bases;
    written_unit.written = true;
    written_window_bases += written_unit.footprint.window_bases;
    written_unit.assemblies_left = bases.size();
    if (written_unit.assemblies_left == 0) {
        unit_assembled(unit);
    }
}

AssemblyJobDispatcher::RunEnd AssemblyJobDispatcher::run_ended(const Job& job, bool stopped) {
    const std::pair<size_t, int> key{job.unit, job.assembly};
    Running& ended_one = running.at(key);
    --ended_one.runs;
    RunEnd end;
    if (!ended_one.ended && !stopped) {
        ended_one.ended = true;
        end.contigs = true;
        end.stop_other = ended_one.runs > 0;
    }
    if (ended_one.runs > 0) {
        return end;
    }
    // The unit's finish waits for every run of its assemblies to end, so that none still runs in
    // the unit's directory.
    running.erase(key);
    end.last = true;
    if (--units[job.unit].assemblies_left == 0) {
        unit_assembled(job.unit);
    }
    return end;
}

void AssemblyJobDispatcher::finish_ended(size_t unit) {
    units[unit].finished = true;
    ++units_finished;
}

bool AssemblyJobDispatcher::can_lend(int wanted) const {
    return free_threads >= std::min(wanted, limits.least);
}

int AssemblyJobDispatcher::lend(int wanted) {
    const int given = std::min(wanted, free_threads);
    free_threads -= given;
    return given;
}

void AssemblyJobDispatcher::give_back(int threads) {
    free_threads += threads;
}

}
