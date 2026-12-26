#include "assembly_crew.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <filesystem>
#include <functional>
#include <iostream>
#include <iterator>
#include <memory>
#include <mutex>
#include <ostream>
#include <sstream>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace vg::multipass {

using namespace std;

void run_on_kept_threads(size_t count, const function<void()>& work) {
    struct Kept {
        std::mutex guard;
        std::condition_variable changed;
        const function<void()>* work = nullptr;
        size_t to_start = 0;
        size_t running = 0;
        size_t made = 0;
    };
    // Never destroyed, since its threads wait on it until the process ends.
    static Kept* const kept = new Kept();
    static std::mutex one_call;
    std::scoped_lock one_at_a_time(one_call);
    std::unique_lock<std::mutex> lock(kept->guard);
    for (; kept->made < count; ++kept->made) {
        std::thread([]() {
            std::unique_lock<std::mutex> waiting(kept->guard);
            while (true) {
                kept->changed.wait(waiting, []() { return kept->to_start > 0; });
                --kept->to_start;
                const function<void()>& given = *kept->work;
                waiting.unlock();
                given();
                waiting.lock();
                --kept->running;
                kept->changed.notify_all();
            }
        }).detach();
    }
    kept->work = &work;
    kept->to_start = count;
    kept->running = count;
    kept->changed.notify_all();
    kept->changed.wait(lock, []() { return kept->running == 0; });
}

/// Return the report line on a run of an assembly that `job` starts, of the unit named
/// `unit_name` with `footprint`.
static string assembly_start_line(const string& unit_name, const AssemblyJobDispatcher::Job& job,
                                  const WindowFootprint& footprint) {
    const bool moved = job.kind == AssemblyJobDispatcher::Job::Kind::move_to_lane;
    std::ostringstream line;
    line << "[vg call] assembly unit " << unit_name
         << (moved ? ": moved to the lane, on " : ": assembled on ") << job.threads << " threads";
    if (moved) {
        line << ", its run off the lane stopped";
    } else if (job.lane) {
        line << ", in the lane";
    }
    if (job.short_run) {
        line << ", while a costlier assembly waits for threads";
    }
    line << " (reference span " << (size_t)footprint.span_bases << " bp, repeated "
         << footprint.repeats.repeated << " bp, high-copy " << footprint.repeats.high_copy << " bp)";
    return line.str();
}

AssemblyProposer::Crew::Crew(const AssemblyProposer& proposer, const Parts& parts,
                             const vector<StagedSite*>& sites, const Selected& selected,
                             const function<void(SiteProposals&)>& build,
                             const vector<Unit*>& units, AssemblyJobDispatcher&& dispatcher,
                             double coverage)
    : proposer(proposer), parts(parts), sites(sites), selected(selected), build(build),
      units(units), dispatcher(std::move(dispatcher)), coverage(coverage),
      results(units.size()) {}

void AssemblyProposer::Crew::run(size_t workers) {
    run_on_kept_threads(workers, [this]() { work(); });
}

void AssemblyProposer::Crew::take_results(vector<SiteProposals>& proposed, AssemblyCounts& counts) {
    counts.assemblies += assemblies;
    for (UnitResult& result : results) {
        counts += result.counts;
        std::ranges::move(result.proposed, std::back_inserter(proposed));
    }
}

void AssemblyProposer::Crew::work() {
    std::unique_lock<std::mutex> lock(guard);
    while (true) {
        if (giraffe_can_start()) {
            run_first_giraffe(lock);
            continue;
        }
        const Order order = dispatcher.next(AssemblyJobDispatcher::Clock::now(), !queued.empty());
        if (order.kind == Order::Kind::done) {
            return;
        }
        if (order.kind == Order::Kind::lane_closed) {
            changed.notify_all();
            if (proposer.options.report) {
                // The line is written with the lock let go, so that no other worker waits on it.
                const int lane_threads = dispatcher.lane_threads();
                lock.unlock();
                {
                    std::scoped_lock writing_lines(reporting);
                    cerr << "[vg call] assembly: no unit left to assemble can use the lane, so its "
                         << lane_threads << " threads go to the other jobs" << endl;
                }
                lock.lock();
            }
            continue;
        }
        if (order.kind == Order::Kind::wait) {
            // A wait ends at least every half minute, to see an assembly that has run off the lane
            // long enough to move to it.
            changed.wait_for(lock, std::chrono::seconds(30));
            continue;
        }
        const Job job = order.job;
        const shared_ptr<std::atomic<bool>> stop = stop_flag_for(job);
        // The report line on a run is made with the lock held, and written after it is let go.
        string start_line;
        if (stop && proposer.options.report) {
            start_line = assembly_start_line(units[job.unit]->name, job, dispatcher.footprint(job.unit));
        }
        int held = job.held;
        lock.unlock();
        if (!start_line.empty()) {
            std::scoped_lock writing_lines(reporting);
            cerr << start_line << endl;
        }
        JobResult made = run_job(job, held, stop.get());
        lock.lock();
        dispatcher.release(job, held);
        const string lines = job_ended(job, made);
        changed.notify_all();
        if (!lines.empty()) {
            lock.unlock();
            {
                std::scoped_lock writing_lines(reporting);
                cerr << lines;
            }
            lock.lock();
        }
    }
}

shared_ptr<std::atomic<bool>> AssemblyProposer::Crew::stop_flag_for(const Job& job) {
    if (job.kind == Job::Kind::assemble) {
        return stop_flags[{job.unit, job.assembly}].first;
    }
    if (job.kind == Job::Kind::move_to_lane) {
        // The first run stops, and the copy's contigs are kept, unless the first run ends before it
        // sees its flag.
        StopFlags& flags = stop_flags.at({job.unit, job.assembly});
        flags.copy = make_shared<std::atomic<bool>>(false);
        flags.first->store(true);
        return flags.copy;
    }
    return nullptr;
}

AssemblyProposer::Crew::JobResult AssemblyProposer::Crew::run_job(const Job& job, int& held,
                                                                  const std::atomic<bool>* stop) {
    // What the job runs on OpenMP, the placement of an allele and the indexes of an allele, takes
    // the job's threads.
    omp_set_num_threads(job.threads);
    Unit& unit = *units[job.unit];
    JobResult made;
    if (job.kind == Job::Kind::write_reads) {
        proposer.prepare(parts, sites, unit);
        for (const Assembly& assembly : unit.assemblies) {
            made.read_bases.push_back((double)assembly.bases);
        }
    } else if (job.kind == Job::Kind::finish) {
        UnitResult& result = results[job.unit];
        std::ostringstream report;
        proposer.finish(parts, sites, unit, selected, result.proposed, build, result.counts, report,
                        // As many runs of giraffe can go at once as there are threads for runs
                        // that ask for the most.
                        RealignRunner{[this, &held](vector<RealignTask>& tasks) {
                                          run_giraffe(tasks, held);
                                      },
                                      (size_t)std::max(1, (dispatcher.threads() + realign_threads
                                                           - 1) / realign_threads)});
        // The unit's windows and contigs are let go once its alleles are made.
        unit = Unit();
        // Each unit's report lines are written together, as the unit ends.
        const string lines = report.str();
        if (!lines.empty()) {
            std::scoped_lock writing_lines(reporting);
            cerr << lines;
        }
    } else {
        // A copy moved to the lane runs in a directory of its own under the assembly's, on its
        // reads.
        const Assembly& assembly = unit.assemblies[job.assembly];
        const bool copy = job.kind == Job::Kind::move_to_lane;
        const string directory = copy ? assembly.directory + "/lane" : assembly.directory;
        if (copy) {
            std::error_code failed;
            std::filesystem::create_directories(directory, failed);
            if (failed) {
                made.contigs.error = "could not make " + directory + ": " + failed.message();
                return made;
            }
        }
        made.contigs = proposer.assemble(assembly, directory, job.threads, coverage, stop);
    }
    return made;
}

string AssemblyProposer::Crew::job_ended(const Job& job, JobResult& made) {
    Unit& unit = *units[job.unit];
    string lines;
    if (job.kind == Job::Kind::write_reads) {
        dispatcher.reads_written(job.unit, made.read_bases);
        assemblies += made.read_bases.size();
        results[job.unit].reads_report = std::move(unit.report);
        results[job.unit].counts.short_reads += unit.short_reads;
        // The units' report lines on their reads are written once all are, in the order of the
        // units.
        if (++units_written == units.size()) {
            for (const UnitResult& result : results) {
                lines += result.reads_report;
            }
        }
    } else if (job.kind == Job::Kind::finish) {
        dispatcher.finish_ended(job.unit);
    } else {
        // The first run of the assembly to end without being stopped gives the contigs, and stops
        // the other run where one still runs. The first run of an assembly moved to the lane can
        // end before it sees its stop flag.
        const AssemblyJobDispatcher::RunEnd end = dispatcher.run_ended(job, made.contigs.stopped);
        const StopFlags& flags = stop_flags.at({job.unit, job.assembly});
        if (end.contigs) {
            unit.assemblies[job.assembly].result = std::move(made.contigs);
        }
        if (end.stop_other) {
            (job.kind == Job::Kind::move_to_lane ? flags.first : flags.copy)->store(true);
        }
        if (end.last) {
            stop_flags.erase({job.unit, job.assembly});
        }
    }
    return lines;
}

void AssemblyProposer::Crew::run_giraffe(vector<RealignTask>& tasks, int& held) {
    std::unique_lock<std::mutex> waiting(guard);
    dispatcher.give_back(held);
    held = 0;
    size_t left = tasks.size();
    for (RealignTask& task : tasks) {
        queued.push_back(QueuedRun{&task,
                                   std::min(dispatcher.threads(),
                                            std::clamp((int)(task.reads / 125), assembler_threads,
                                                       realign_threads)),
                                   &left});
    }
    changed.notify_all();
    while (left > 0) {
        if (giraffe_can_start()) {
            run_first_giraffe(waiting);
        } else {
            changed.wait(waiting);
        }
    }
}

bool AssemblyProposer::Crew::giraffe_can_start() const {
    return !queued.empty() && dispatcher.can_lend(queued.front().threads);
}

void AssemblyProposer::Crew::run_first_giraffe(std::unique_lock<std::mutex>& lock) {
    const QueuedRun one = queued.front();
    queued.pop_front();
    const int given = dispatcher.lend(one.threads);
    lock.unlock();
    one.task->run((size_t)given);
    lock.lock();
    dispatcher.give_back(given);
    --*one.left;
    changed.notify_all();
}

}
