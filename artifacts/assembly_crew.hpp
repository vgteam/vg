#ifndef VG_ASSEMBLY_CREW_HPP_INCLUDED
#define VG_ASSEMBLY_CREW_HPP_INCLUDED

/** \file assembly_crew.hpp
 *
 * The crew of threads that runs the assemblies of the units, and the alignment of their
 * contigs, beside the threads that prepare the units.
 */

#include <atomic>
#include <condition_variable>
#include <deque>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

#include "assembly_proposer_internal.hpp"
#include "allele_proposal.hpp"
#include "allele_realign.hpp"
#include "assembly_job_dispatcher.hpp"
#include "assembly_proposer.hpp"
#include "assembly_report.hpp"
#include "read_assembler.hpp"
#include "staged_site.hpp"

namespace vg::multipass {

using namespace std;

/// Run `work` on `count` threads at once, and return once each has returned. The threads are
/// made once and kept until the process ends. A thread that runs OpenMP code is an OpenMP root,
/// and when it ends libomp frees the memory of the tasks it made, though threads of its teams
/// that ran those tasks still list that memory as theirs to give back, and give it back on a
/// later task: so a thread of the scheduler must not end.
void run_on_kept_threads(size_t count, const function<void()>& work);

/**
 * The crew of worker threads that runs the jobs of one call of `propose()`, in the order and on the
 * threads that its dispatcher says.
 *
 * Each worker asks the dispatcher for a job, runs it with the lock let go, and then tells the
 * dispatcher that it ended. A finish hands its runs of giraffe to the crew's queue and helps run
 * them. It gives its threads back to the dispatcher as it first queues runs, and does not take them
 * back. A worker runs a queued run of giraffe, on threads the dispatcher lends, before it asks for a
 * job. Each unit's proposals and counts are kept apart and taken in the order of the units, whenever
 * each unit ended. The units' report lines on their reads are written in the order of the units once
 * all are written, and a finish writes its unit's other report lines as the unit ends.
 */
class AssemblyProposer::Crew {
public:
    /**
     * Make a crew for `proposer` that runs the jobs of `units`, the units of `selected` made from
     * `sites`, as `dispatcher` orders them. `build` makes each proposal's site. The genome size
     * given to each assembly is computed from `coverage`.
     */
    Crew(const AssemblyProposer& proposer, const Parts& parts, const vector<StagedSite*>& sites,
         const Selected& selected, const function<void(SiteProposals&)>& build,
         const vector<Unit*>& units, AssemblyJobDispatcher&& dispatcher, double coverage);

    /// Run every job on `workers` worker threads, and return once every unit is finished. The
    /// worker threads are made once and live until the process ends (`run_on_kept_threads`).
    void run(size_t workers);

    /// Add each unit's proposals to `proposed`, and what its jobs did to `counts`, in the order of
    /// the units.
    void take_results(vector<SiteProposals>& proposed, AssemblyCounts& counts);

private:
    using Job = AssemblyJobDispatcher::Job;
    using Order = AssemblyJobDispatcher::Order;

    /// What a job made: the bases of each assembly's reads, where it wrote a unit's reads, and the
    /// contigs, where it ran an assembly.
    struct JobResult {
        vector<double> read_bases;
        ReadAssembler::Contigs contigs;
    };

    /// What a unit's jobs made: its proposals, what its finish did, and its report lines on its
    /// reads.
    struct UnitResult {
        vector<SiteProposals> proposed;
        AssemblyCounts counts;
        string reads_report;
    };

    /// The stop flags of a running assembly: its first run's, and its copy's, where it moved to the
    /// lane.
    struct StopFlags {
        shared_ptr<std::atomic<bool>> first = make_shared<std::atomic<bool>>(false);
        shared_ptr<std::atomic<bool>> copy;
    };

    /// A run of giraffe that a finish handed out: the run, the threads it asks for, and the count of
    /// the finish's runs not yet ended.
    struct QueuedRun {
        RealignTask* task = nullptr;
        int threads = 0;
        size_t* left = nullptr;
    };

    /// Run queued runs of giraffe, and the jobs the dispatcher orders, until it says all are done.
    void work();

    /// Return the stop flag of the assembler run that `job` starts, or nothing for a job that runs
    /// no assembler. A move to the lane sets the stop flag of the assembly's first run. The lock is
    /// held.
    shared_ptr<std::atomic<bool>> stop_flag_for(const Job& job);

    /**
     * Run `job` with the lock let go, holding `held` of the threads besides the lane's. Its
     * assembler run, where it has one, stops once `stop` is true. A finish sets `held` to 0 as it
     * gives its threads back.
     *
     * @return The bases of the reads of the unit's assemblies, where the job wrote them, and the
     * run's contigs, where it ran an assembly.
     */
    JobResult run_job(const Job& job, int& held, const std::atomic<bool>* stop);

    /// Tell the dispatcher that `job` ended, and keep what it made, `made`: the bases of a unit's
    /// reads, or a run's contigs. The caller has given back the job's threads and holds the lock.
    /// Return the report lines to write once the lock is let go, if any.
    string job_ended(const Job& job, JobResult& made);

    /// Queue `tasks`, the runs of giraffe of a finish that holds `held` threads, give the finish's
    /// threads back to the dispatcher, and help run the queue until all of `tasks` have ended.
    /// TODO: the rest of the finish runs on its job's threads, which the dispatcher counts as free
    /// from then on. Should the finish take them back once its runs of giraffe end?
    void run_giraffe(vector<RealignTask>& tasks, int& held);

    /// Return whether the first queued run of giraffe can start: on the threads it asks for, or on
    /// fewer that are free, since giraffe aligns a read the same way on any number. The lock is
    /// held.
    bool giraffe_can_start() const;

    /// Run the first queued run of giraffe on this thread. The lock is held on entry and on return.
    void run_first_giraffe(std::unique_lock<std::mutex>& lock);

    const AssemblyProposer& proposer;
    const Parts& parts;
    const vector<StagedSite*>& sites;
    const Selected& selected;
    const function<void(SiteProposals&)>& build;
    /// The units, by their index among the dispatcher's.
    vector<Unit*> units;
    /// The dispatcher that says which job starts next, and on how many threads.
    AssemblyJobDispatcher dispatcher;
    /// The coverage that the genome size given to each assembly is computed from.
    const double coverage;
    /// What each unit's jobs made, by unit.
    vector<UnitResult> results;
    /// How many units' reads are written.
    size_t units_written = 0;
    /// How many assemblies the written units' reads make.
    size_t assemblies = 0;
    /// The stop flags of each running assembly, by unit and assembly.
    std::map<pair<size_t, int>, StopFlags> stop_flags;
    /// The runs of giraffe handed out, in the order they were handed out.
    std::deque<QueuedRun> queued;
    /// Held while the dispatcher, the queue, the stop flags, the counts of units written and of
    /// assemblies, or the units' report lines on their reads are used, and while the assemblies'
    /// contigs are set.
    std::mutex guard;
    /// Signalled when a job or a run of giraffe ends, runs of giraffe are queued, or the lane
    /// closes.
    std::condition_variable changed;
    /// Held while report lines are written, so that each unit's lines stay together.
    std::mutex reporting;
};

}

#endif
