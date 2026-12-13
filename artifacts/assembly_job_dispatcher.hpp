#ifndef VG_ARTIFACTS_ASSEMBLY_JOB_DISPATCHER_HPP_INCLUDED
#define VG_ARTIFACTS_ASSEMBLY_JOB_DISPATCHER_HPP_INCLUDED

/**
 * \file assembly_job_dispatcher.hpp
 * The dispatcher that says which of the assembly proposer's jobs starts next, and on how many
 * threads, and the datasheet an assembler gives it about its runs.
 */

#include <chrono>
#include <compare>
#include <cstddef>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <utility>
#include <vector>

#include "repeat_content.hpp"

namespace vg::multipass {

/**
 * An assembler's datasheet: how the cost of its runs grows with their reads and with the repeat
 * content of the stretch of reference their read windows span, fitted to its past runs, and how the
 * dispatcher treats the runs that may cost far more than predicted. A run's predicted cost sets its
 * share of the threads and when it starts.
 *
 * The default datasheet predicts a run's cost from the bases of its reads alone, marks no run as
 * one that may cost far more, and lets no run start ahead of a costlier one.
 */
struct AssemblerDatasheet {
    /// The power of the bases of a run's reads that its predicted cost grows as.
    double cost_size_power = 1.0;
    /// The factor by which a run's predicted cost grows from a stretch with no repeated bases to
    /// one of only repeated bases. In between, the cost grows geometrically with the share of
    /// repeated bases.
    double cost_repeat_factor = 1.0;
    /// The fewest high-copy bases in the stretch that mark a unit's runs as ones that may cost
    /// far more than predicted. 0 marks no run.
    double far_more_high_copy_bases = 0.0;
    /// How long such a run runs off the lane before it may move to the lane. It is long enough for
    /// most such runs to end first.
    std::chrono::minutes lane_after{10};
    /// The most bases of reads of a run short enough to start ahead of the costliest ready run,
    /// while that run waits for threads. 0 lets no run start ahead.
    double short_run_bases = 0.0;
    /// How long short runs may start ahead of the costliest ready run while it waits for threads.
    /// After that, nothing starts ahead of it.
    std::chrono::minutes short_run_wait{5};

    /// Return the predicted cost of a run on `bases` bases of reads, from a stretch with
    /// `repeat_share` of its bases repeated.
    double predicted_cost(double bases, double repeat_share) const;

    /// Return whether a run from a stretch with `high_copy_bases` high-copy bases may cost far
    /// more than predicted.
    bool may_cost_far_more(double high_copy_bases) const;
};

/**
 * The footprint of an assembly unit's read windows on the reference. Only the windows' bases are
 * measured where the unit's reference path visits none of the windows' nodes.
 */
struct WindowFootprint {
    /// The bases of the windows' nodes.
    double window_bases = 0.0;
    /// The length of the stretch of the unit's reference path from the first window node it visits
    /// to the last. In a satellite array the strands' walks leave the reference path for most of
    /// their bases, so the window nodes on the path alone would miss most of the stretch.
    double span_bases = 0.0;
    /// The repeat content of that stretch.
    RepeatContent repeats;

    /// Return the share of the stretch that is repeated, or 0 where there is no stretch.
    double repeat_share() const {
        return span_bases > 0.0 ? (double)repeats.repeated / span_bases : 0.0;
    }
};

/**
 * A dispatcher that says which of the assembly proposer's jobs starts next, and on how many threads.
 *
 * Each assembly unit has three kinds of job. A job writes the unit's reads. Then the unit's
 * assemblies run, one of all its reads or one of each strand's reads. Once every run of them has
 * ended, the unit's finish runs: its alleles are built and placed, and its reads are realigned in
 * runs of giraffe, which borrow free threads. The dispatcher holds the jobs that wait to start, and
 * counts the threads no job holds. Asked what to do next, it names a job to start and the threads
 * that job holds, or says to wait. It runs no job itself, and it knows the time only from its
 * callers.
 *
 * For each job it starts, the caller calls `release()` as the job ends, with the threads the job
 * still holds, and then the one of `reads_written()`, `run_ended()` and `finish_ended()` that fits
 * the job. A finish may give its threads back early with `give_back()`. The free threads, the
 * threads that jobs and runs of giraffe hold, and the lane's threads while the lane is open or a
 * run holds it, always add up to all the threads.
 *
 * Where the threads are four jobs' worth or more, half of them make up the lane. The lane runs one
 * run at a time of the units whose runs may cost far more than predicted. Nothing measured before
 * such a run says whether it is costly: most such runs take minutes, and a few take hours. So each
 * such run starts on many threads: in the lane, or on a quarter of the threads or more while the
 * lane is taken. Where the threads are too few for a lane, such a run gets half of them or more.
 * The other jobs never wait for the lane's threads: while the lane is open, a job outside it holds
 * at most the threads outside the lane.
 *
 * Jobs start in this order:
 * - While the lane is free, a run starts in it. First choice is a run that has run off the lane
 *   for the datasheet's `lane_after`, on fewer threads than the lane has, and that the assembler
 *   does not yet call well under way. A copy of that run starts in the lane, on the lane's threads
 *   alone, and the run itself is stopped, since it could hold its threads for hours. Otherwise the
 *   costliest ready run of a unit for the lane starts there.
 * - While runs of giraffe wait for threads, nothing else starts.
 * - A finish whose unit's assemblies have all ended starts, the heaviest unit first.
 * - The next unit's reads are written, the largest window first, while fewer units than
 *   `Limits::writers` are being written.
 * - The costliest ready run starts. While it waits for threads, for at most the datasheet's
 *   `short_run_wait`, a short run of a unit outside the lane can start on the free threads.
 *
 * A unit's weight is the sum of its runs' predicted costs. Until its reads are written, we predict
 * their bases from its window, at the bases of reads per window base of the units written so far. A
 * run gets a share of the threads by its cost among the weights of all units. A finish gets a share
 * by its unit's weight among the units left to finish, so the last finishes get the most threads,
 * up to `Limits::finish_most`. Every run and finish gets at least `Limits::least` threads, and a job
 * that writes a unit's reads holds one. A run that starts in the lane takes the difference between
 * its share and the lane from the free threads, as many as are free, and none while runs of giraffe
 * wait.
 *
 * The lane closes, and its threads go to the other jobs, once every unit for the lane has its reads
 * written and each of their runs has ended, or runs off the lane where it will not move into it:
 * well under way, or on as many threads as the lane has.
 *
 * The assembler makes the same contigs on any number of threads. So the contigs are the same
 * whatever order the jobs start in and whatever threads they hold.
 */
class AssemblyJobDispatcher {
public:
    using Clock = std::chrono::steady_clock;

    /// The limits on the threads the jobs hold.
    struct Limits {
        /// The threads of all the jobs together.
        int threads = 1;
        /// The fewest threads a run or a finish holds, and the fewest a run of giraffe starts on:
        /// at least 1 and at most `threads`.
        int least = 1;
        /// The most threads a finish holds.
        int finish_most = 1;
        /// The most units whose reads are written at once.
        int writers = 1;
    };

    /// A job the dispatcher starts.
    struct Job {
        enum class Kind {
            /// Write a unit's reads.
            write_reads,
            /// Run one of a unit's assemblies.
            assemble,
            /// Run a copy of one of a unit's assemblies in the lane, its first run to stop.
            move_to_lane,
            /// Finish a unit.
            finish
        };
        Kind kind = Kind::write_reads;
        /// The unit, by its index among the footprints the dispatcher was made with.
        size_t unit = 0;
        /// The assembly, among the unit's, that the job runs or moves; -1 for other jobs.
        int assembly = -1;
        /// The threads the job runs on, the lane's among them where it runs in the lane.
        int threads = 0;
        /// The threads it holds besides the lane's. A run gives them back as it ends, and a finish
        /// may give them back as it first hands out runs of giraffe.
        int held = 0;
        /// Whether it runs in the lane.
        bool lane = false;
        /// Whether it started on free threads while the costliest ready run waited for more.
        bool short_run = false;
    };

    /// What the dispatcher says to do next.
    struct Order {
        enum class Kind {
            /// Start `job`.
            start,
            /// No unit left can use the lane: its threads went to the other jobs.
            lane_closed,
            /// Wait for a job to end, or for time to pass.
            wait,
            /// Every unit is finished and no run of giraffe waits.
            done
        };
        Kind kind = Kind::wait;
        Job job;
    };

    /// What follows from a run of an assembly that ended.
    struct RunEnd {
        /// Whether its contigs are the assembly's. They are where it is the first of the
        /// assembly's runs to end without being stopped.
        bool contigs = false;
        /// Whether the assembly's other run, which is still running, is to stop. It is where this
        /// run's contigs are the assembly's.
        bool stop_other = false;
        /// Whether none of the assembly's runs is left running.
        bool last = false;
    };

    /**
     * Make a dispatcher for units with `footprints`, whose runs it plans by `datasheet`, within
     * `limits`.
     *
     * `well_under_way` says whether the first run of a unit's assembly, which may still be
     * running, is well under way, a quarter or more done. The dispatcher calls it with the
     * caller's lock held, at most every half minute for each run, until it says so.
     *
     * @throws std::invalid_argument where `limits.least` is less than 1 or more than
     * `limits.threads`.
     */
    AssemblyJobDispatcher(const std::vector<WindowFootprint>& footprints,
                          const AssemblerDatasheet& datasheet, const Limits& limits,
                          std::function<bool(size_t unit, int assembly)> well_under_way);

    /**
     * Say what to do next at `now`, where `giraffe_waiting` is whether runs of giraffe wait for free
     * threads. A job it says to start holds its threads from then on.
     */
    Order next(Clock::time_point now, bool giraffe_waiting);

    /// Take back `held`, the threads `job` still holds besides the lane's, and the lane, where the
    /// job ran there, as the job ends.
    void release(const Job& job, int held);

    /// Ready `unit`'s assemblies, whose reads are `bases` bases each, as its reads are written.
    void reads_written(size_t unit, const std::vector<double>& bases);

    /// Record that a run of `job`, which started or moved one of a unit's assemblies, ended, stopped
    /// where `stopped`, and say what follows.
    RunEnd run_ended(const Job& job, bool stopped);

    /// Record that `unit`'s finish ended.
    void finish_ended(size_t unit);

    /// Return whether a run of giraffe that asks for `wanted` threads can start. It can where
    /// `wanted` threads are free, or `Limits::least` of them.
    bool can_lend(int wanted) const;

    /// Lend a run of giraffe `wanted` of the free threads, or all of them where fewer are free, and
    /// return how many.
    int lend(int wanted);

    /// Take back `threads` threads lent to a run of giraffe, or given up by a finish.
    void give_back(int threads);

    /// Get the footprint of `unit`.
    const WindowFootprint& footprint(size_t unit) const { return units.at(unit).footprint; }

    /// Get the threads of all the jobs together.
    int threads() const { return limits.threads; }

    /// Get the threads kept for the lane while it is open: half the threads, where they are four
    /// jobs' worth or more, and otherwise none.
    int lane_threads() const { return lane.threads; }

private:
    /// A unit, as the dispatcher plans its jobs.
    struct Unit {
        WindowFootprint footprint;
        /// Whether its runs may cost far more than predicted.
        bool far_more = false;
        /// Whether its reads are written.
        bool written = false;
        /// The bases of each of its assemblies' reads.
        std::vector<double> run_bases;
        /// The sum of its assemblies' predicted costs.
        double weight = 0.0;
        /// How many of its assemblies still have a run running or ready.
        size_t assemblies_left = 0;
        /// Whether its finish ended.
        bool finished = false;
    };

    /// A unit's assembly that is running.
    struct Running {
        /// When its first run started.
        Clock::time_point started;
        /// The threads its first run holds.
        int threads = 0;
        /// Whether its first run is in the lane.
        bool in_lane = false;
        /// Whether it was moved to the lane: a copy runs there, and the first run is to stop.
        bool moved = false;
        /// Whether its first run is well under way, which it stays once it is.
        bool under_way = false;
        /// When the assembler was last asked whether its first run is well under way.
        std::optional<Clock::time_point> asked;
        /// Whether one of its runs has ended and given its contigs.
        bool ended = false;
        /// How many of its runs are still running.
        int runs = 1;
    };

    /// The lane, as the dispatcher keeps it.
    struct Lane {
        /// Its threads, or 0 where the threads are too few for a lane.
        int threads = 0;
        /// The units for it.
        std::vector<size_t> units;
        /// How many of the units for it have assemblies left.
        size_t units_left = 0;
        /// Whether it is open. It stays open until no unit left can use it.
        bool open = false;
        /// Whether a run holds it.
        bool taken = false;
    };

    /// A run whose reads are written, ready to start. The ready runs are ordered costliest first.
    struct ReadyRun {
        /// Its predicted cost, negated so that the costliest comes first.
        double negated_cost = 0.0;
        size_t unit = 0;
        int assembly = 0;

        auto operator<=>(const ReadyRun&) const = default;
    };

    /// Return the weight of `unit`.
    double weight_of(size_t unit) const;
    /// Return the weight of all units.
    double all_weight() const;
    /// Return the weight of the units not yet finished.
    double unfinished_weight() const;
    /// Return the share of the threads of a job of `weight` among jobs of `total` weight.
    int share(double weight, double total) const;
    /// Return the most threads a job outside the lane can hold: all the threads, less the lane's
    /// while it is open.
    int most_off_lane() const;
    /// Return the threads a ready run gets off the lane, among jobs of `total` weight.
    int threads_off_lane(const ReadyRun& run, double total) const;
    /// Return whether the first run of `assembly`, whose record is `running_one`, is well under way
    /// at `now`. Ask the assembler at most every half minute until it says so, and keep its answer
    /// and the time of the asking in the record.
    bool under_way(const std::pair<size_t, int>& assembly, Running& running_one,
                   Clock::time_point now) const;
    /// Return the running assembly to move to the lane at `now`, if any: of those that may cost far
    /// more, not in the lane, not moved, on fewer threads than the lane has, run for `lane_after`
    /// or longer and not well under way, the one that started first.
    std::optional<std::pair<size_t, int>> assembly_to_move(Clock::time_point now);
    /// Return whether no unit left can use the lane at `now`: every unit for it has its reads
    /// written, none of their runs is ready, and each of their runs has ended, or runs off the lane
    /// where it will not move into it.
    bool lane_unusable(Clock::time_point now);
    /// Close the lane. Its threads go to the free threads now, or as the run that holds it ends.
    void close_lane();
    /// Return the job to start in the free lane at `now`, if any: a run to move there, or the
    /// costliest ready run of a unit for it.
    std::optional<Job> lane_job(Clock::time_point now, bool giraffe_waiting);
    /// Return the job to start off the lane at `now`, if any: a finish, a unit's reads, or a run.
    std::optional<Job> job_off_lane(Clock::time_point now);
    /// Start `job`, which then holds its threads, at `now`, where enough threads are free.
    Order start(Job job, Clock::time_point now);
    /// Ready `unit`'s finish, as every run of its assemblies has ended, and close the lane when
    /// the unit is the last one for it.
    void unit_assembled(size_t unit);

    AssemblerDatasheet datasheet;
    Limits limits;
    /// Says whether the first run of a unit's assembly is well under way.
    std::function<bool(size_t, int)> asks_well_under_way;
    std::vector<Unit> units;
    /// The units in the order their reads are written, the largest window first.
    std::vector<size_t> write_order;
    /// The index in `write_order` of the next unit to write.
    size_t next_write = 0;
    /// How many units are being written.
    size_t writing = 0;
    /// How many units are finished.
    size_t units_finished = 0;
    /// The runs ready to start.
    std::set<ReadyRun> ready_runs;
    /// The finishes ready to start, by their unit's negated weight, the heaviest first.
    std::set<std::pair<double, size_t>> ready_finishes;
    /// The costliest ready run while it waits for threads.
    std::optional<ReadyRun> waiting_run;
    /// When it began to wait.
    Clock::time_point waiting_since;
    /// The assemblies running, by unit and assembly.
    std::map<std::pair<size_t, int>, Running> running;
    Lane lane;
    /// The threads no job holds. While the lane is open or a run holds it, the lane's threads are
    /// not among them.
    int free_threads = 0;
    /// The bases of reads of the units whose reads are written.
    double written_bases = 0.0;
    /// The window bases of those units.
    double written_window_bases = 0.0;
};

}

#endif
