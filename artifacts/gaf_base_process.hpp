#ifndef VG_GAF_BASE_PROCESS_HPP_INCLUDED
#define VG_GAF_BASE_PROCESS_HPP_INCLUDED

#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

#include <sys/types.h>

#include "../src/handle.hpp"

/** \file
 * A `gaf-base batch` process, which answers queries for the alignments in a GAF-Base.
 */

namespace vg {

using namespace std;

/// How to start a `gaf-base batch`.
struct GafBaseCommand {
    /// The gaf-base executable, as a path or a name to look up on PATH.
    string binary;
    /// Extra arguments.
    vector<string> arguments;
    /// The database argument: a plain path, or `file:<path>?immutable=1`.
    string database;
    /// The directory the process's stderr is kept in, with its progress lines
    /// (--gaf-base-progress-dir), or empty, when stderr goes to a temporary file.
    string progress_dir;
};

/**
 * A running `gaf-base batch`, and the ends of the pipes vg talks to it through.
 *
 * One thread at a time can use it. Call `stop` before it is destroyed, which does not stop it.
 */
class GafBaseProcess {
public:
    /// What a stopped process used: its CPU time, and its peak memory in bytes where known.
    struct Usage {
        uint64_t user_us = 0;
        uint64_t system_us = 0;
        size_t peak_rss = 0;
    };

    /// The size of an answer, and the time spent waiting for it.
    struct Answer {
        size_t lines = 0;
        size_t bytes = 0;
        uint64_t waited_us = 0;
    };

    /// Start `command` as process `number`. Throws if it cannot be started.
    GafBaseProcess(const GafBaseCommand& command, size_t number);

    GafBaseProcess(const GafBaseProcess&) = delete;
    GafBaseProcess& operator=(const GafBaseProcess&) = delete;

    /// Return which process this is, counting from 0 in the order they were started.
    size_t number() const { return process_number; }

    /// Ask for the alignments with a node from `first` to `last`, neither below 0, and hand each
    /// line of the answer to `visit`, without its newline.
    ///
    /// A line is valid only during its visit. Throws if the process fails.
    Answer query(nid_t first, nid_t last, const function<void(const char*, size_t)>& visit);

    /// Stop the process, and set `usage` to what it used. Return what went wrong, or "" if it ended
    /// cleanly.
    string stop(Usage& usage);

    /// Return what the process wrote to stderr, to quote in an error.
    string errors() const;

private:
    /// Read the next line of an answer into `line` and `length`, without its newline, and return
    /// false at end of file. Adds the time spent waiting for it to `wait_time_us`.
    bool read_line(const char*& line, size_t& length, uint64_t& wait_time_us);

    string binary;
    size_t process_number;
    pid_t pid = 0;
    /// Where queries are written: a socket that is the process's stdin.
    ///
    /// A socket rather than a pipe, so that writing to a process that has died is an error
    /// rather than a SIGPIPE, which would end vg without a word.
    int query_fd = -1;
    /// Where answers are read from: a pipe that is the process's stdout.
    int answer_fd = -1;
    /// The file the process's stderr goes to.
    string err_path;
    /// Whether `err_path` is kept when the process stops (see `GafBaseCommand::progress_dir`).
    bool keep_err = false;
    /// Answer bytes read and not yet handed out, in `buffer[begin, end)`.
    vector<char> buffer;
    size_t begin = 0;
    size_t end = 0;
    /// How far from `begin` the buffer is known to hold no newline.
    size_t scanned = 0;
};

}

#endif
