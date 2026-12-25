#ifndef VG_EXTERNAL_PROGRAM_HPP_INCLUDED
#define VG_EXTERNAL_PROGRAM_HPP_INCLUDED

/** \file
 * Running another program from the caller: its arguments are passed as they are, with no shell,
 * and what it writes goes to files.
 */

#include <atomic>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace vg {

using namespace std;

/// One run of another program.
struct ExternalProgram {
    /// The program and its arguments. The first is a path, or a name looked up on PATH where
    /// it has no slash. A relative path is from the caller's directory, not from `directory`.
    vector<string> arguments;
    /// The directory the program runs in, or the caller's own where it is empty.
    string directory;
    /// The files its standard output and standard error are written to, replacing what they
    /// held. They are relative to `directory`, unless they begin with a slash.
    string stdout_file = "stdout.txt";
    string stderr_file = "stderr.txt";
    /// Variables set in the program's environment, each in place of any of the same name. The
    /// program gets the rest of this process's environment as it is.
    vector<pair<string, string>> environment;
    /// Where this points to a flag, the program is ended as soon as the flag becomes true, or not
    /// started where it already is, and the run says it was stopped. Only the program started is
    /// ended, so a script that starts another program must replace itself with it.
    const std::atomic<bool>* stop = nullptr;
};

/// How a run of another program ended.
struct ExternalProgramResult {
    /// Empty where the program exited with status 0, and otherwise what went wrong, naming the
    /// program. Where it ran and failed, the last lines of its standard error are in it.
    string error;
    /// Whether the program was ended because its stop flag became true.
    bool stopped = false;

    /// Return whether the program ran and exited with status 0.
    bool ok() const { return error.empty(); }
};

/// Return the path that `program` names: itself where it has a slash, and otherwise the first
/// executable file of that name in a directory of PATH. Return nothing where there is none.
optional<string> find_program(const string& program);

/// Return the path of the program this process is running, or nothing where it cannot be told.
optional<string> own_executable();

/// Run `program` and wait for it to end.
ExternalProgramResult run_program(const ExternalProgram& program);

/// Copy `directory`, the temporary directory of a program that failed, to a new directory beside
/// this process's temporary files, which is not removed when the process ends. Return what became
/// of it, to follow "its files are" in a message: the directory it is kept in, or why it is not.
string keep_failed_run(const string& directory);

}

#endif
