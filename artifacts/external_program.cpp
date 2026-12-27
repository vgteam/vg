#include <algorithm>
#include <chrono>
#include <csignal>
#include <thread>
#include <cerrno>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <filesystem>
#include <fstream>

#include <climits>
#include <fcntl.h>
#ifdef __APPLE__
#include <mach-o/dyld.h>
#endif
#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>

#include "../src/utility.hpp"
#include "external_program.hpp"

extern char** environ;

namespace vg {

using namespace std;

optional<string> find_program(const string& program) {
    if (program.empty()) {
        return std::nullopt;
    }
    if (program.find('/') != string::npos) {
        return access(program.c_str(), X_OK) == 0 ? optional<string>(program) : std::nullopt;
    }
    const char* path = getenv("PATH");
    const string directories = path != nullptr ? path : "";
    size_t begin = 0;
    while (begin <= directories.size()) {
        size_t end = directories.find(':', begin);
        if (end == string::npos) {
            end = directories.size();
        }
        const string directory = end > begin ? directories.substr(begin, end - begin) : ".";
        const string candidate = directory + "/" + program;
        if (access(candidate.c_str(), X_OK) == 0) {
            return candidate;
        }
        begin = end + 1;
    }
    return std::nullopt;
}

optional<string> own_executable() {
#ifdef __APPLE__
    uint32_t size = PATH_MAX;
    string path(size, '\0');
    if (_NSGetExecutablePath(path.data(), &size) != 0) {
        path.resize(size);
        if (_NSGetExecutablePath(path.data(), &size) != 0) {
            return std::nullopt;
        }
    }
    path.resize(strlen(path.c_str()));
#else
    string path(PATH_MAX, '\0');
    const ssize_t length = readlink("/proc/self/exe", path.data(), path.size());
    if (length <= 0) {
        return std::nullopt;
    }
    path.resize((size_t)length);
#endif
    char resolved[PATH_MAX];
    return realpath(path.c_str(), resolved) != nullptr ? optional<string>(resolved)
                                                       : optional<string>(path);
}

/// How a wait for a program ended.
enum class ProgramEnd {
    /// The program ended, and its status is known.
    ended,
    /// The program was killed because its stop flag became true.
    stopped,
    /// The program could not be waited for.
    lost
};

/// Wait for the program `child` to end, and put its wait status in `status`. Where `stop` points
/// to a flag, look every tenth of a second for the program's end and for the flag, and kill the
/// program once the flag is true. Return how the wait ended. Where the program could not be waited
/// for, put the error number of the failed wait in `wait_error`, before anything else can change
/// `errno`.
static ProgramEnd wait_for_end(pid_t child, int& status, const std::atomic<bool>* stop,
                               int& wait_error) {
    bool killed = false;
    while (stop != nullptr && !killed) {
        if (const pid_t ended = waitpid(child, &status, WNOHANG); ended == child) {
            return ProgramEnd::ended;
        } else if (ended < 0 && errno != EINTR) {
            wait_error = errno;
            return ProgramEnd::lost;
        }
        if (stop->load()) {
            kill(child, SIGKILL);
            killed = true;
        } else {
            std::this_thread::sleep_for(std::chrono::milliseconds(100));
        }
    }
    while (waitpid(child, &status, 0) < 0) {
        if (errno != EINTR) {
            wait_error = errno;
            return ProgramEnd::lost;
        }
        // A signal came before the program ended: wait again.
    }
    // A program that ended on its own just before the kill keeps its own status.
    return killed && WIFSIGNALED(status) && WTERMSIG(status) == SIGKILL ? ProgramEnd::stopped
                                                                        : ProgramEnd::ended;
}

/// Return the last lines of the file at `path`, each on a line of its own after a line saying that
/// they are the end of a program's standard error, or nothing where the file is empty.
static string last_lines(const string& path) {
    constexpr size_t LINES = 10;
    ifstream in(path);
    std::deque<string> lines;
    for (string line; getline(in, line);) {
        lines.push_back(line);
        if (lines.size() > LINES) {
            lines.pop_front();
        }
    }
    string text = lines.empty() ? "" : "\nThe end of its standard error:";
    for (const string& line : lines) {
        text += "\n    " + line;
    }
    return text;
}

/// Return what went wrong with the program `name`, which ended with wait status `status` and wrote
/// its standard error to `stderr_file`, or nothing where it exited with status 0.
static string status_error(const string& name, int status, const string& stderr_file) {
    if (WIFEXITED(status)) {
        if (WEXITSTATUS(status) == 0) {
            return "";
        }
        return name + ": exited with status " + to_string(WEXITSTATUS(status))
               + " (its standard error is in " + stderr_file + ")";
    }
    if (WIFSIGNALED(status)) {
        return name + ": killed by signal " + to_string(WTERMSIG(status));
    }
    return name + ": ended without an exit status";
}

ExternalProgramResult run_program(const ExternalProgram& program) {
    ExternalProgramResult result;
    const string name = program.arguments.empty() ? string("(no program)")
                                                  : program.arguments.front();
    optional<string> path = program.arguments.empty() ? std::nullopt : find_program(name);
    if (!path) {
        result.error = name + ": program not found";
        return result;
    }
    // A relative path is from this process's directory, not the one the program runs in.
    std::error_code unresolved;
    path = std::filesystem::absolute(*path, unresolved).string();
    if (unresolved) {
        result.error = name + ": could not find its path: " + unresolved.message();
        return result;
    }
    if (program.stop != nullptr && program.stop->load()) {
        result.stopped = true;
        result.error = name + ": stopped";
        return result;
    }
    vector<char*> argv;
    for (const string& argument : program.arguments) {
        argv.push_back(const_cast<char*>(argument.c_str()));
    }
    argv.push_back(nullptr);
    // The program runs in its directory, with its output in its files. On a Mac it gets no other
    // descriptor of this process but standard input. Elsewhere it inherits every descriptor that
    // is not marked close-on-exec.
    posix_spawn_file_actions_t actions;
    posix_spawn_file_actions_init(&actions);
    if (!program.directory.empty()) {
        posix_spawn_file_actions_addchdir_np(&actions, program.directory.c_str());
    }
    const int flags = O_WRONLY | O_CREAT | O_TRUNC;
    posix_spawn_file_actions_addopen(&actions, STDOUT_FILENO, program.stdout_file.c_str(), flags,
                                     0644);
    posix_spawn_file_actions_addopen(&actions, STDERR_FILENO, program.stderr_file.c_str(), flags,
                                     0644);
    posix_spawnattr_t attributes;
    posix_spawnattr_init(&attributes);
#ifdef __APPLE__
    posix_spawn_file_actions_addinherit_np(&actions, STDIN_FILENO);
    posix_spawnattr_setflags(&attributes, POSIX_SPAWN_CLOEXEC_DEFAULT);
#endif
    // This process's environment, with the variables the program is given in place of any of
    // the same name.
    vector<string> settings;
    vector<char*> envp;
    if (!program.environment.empty()) {
        for (char** variable = environ; *variable != nullptr; ++variable) {
            const string entry(*variable);
            const string inherited = entry.substr(0, entry.find('='));
            if (std::none_of(program.environment.begin(), program.environment.end(),
                             [&](const pair<string, string>& set) { return set.first == inherited; })) {
                settings.push_back(entry);
            }
        }
        for (const auto& [given, value] : program.environment) {
            settings.push_back(given + "=" + value);
        }
        for (string& setting : settings) {
            envp.push_back(setting.data());
        }
        envp.push_back(nullptr);
    }
    pid_t child = 0;
    const int failure = posix_spawn(&child, path->c_str(), &actions, &attributes, argv.data(),
                                    envp.empty() ? environ : envp.data());
    posix_spawn_file_actions_destroy(&actions);
    posix_spawnattr_destroy(&attributes);
    if (failure != 0) {
        result.error = name + ": could not start: " + strerror(failure);
        return result;
    }
    int status = 0;
    int wait_error = 0;
    const ProgramEnd end = wait_for_end(child, status, program.stop, wait_error);
    if (end == ProgramEnd::stopped) {
        result.stopped = true;
        result.error = name + ": stopped";
        return result;
    }
    if (end == ProgramEnd::lost) {
        result.error = name + ": could not wait for it to end: " + strerror(wait_error);
        return result;
    }
    result.error = status_error(name, status, program.stderr_file);
    if (!result.ok()) {
        // An absolute `stderr_file` replaces the directory.
        result.error += last_lines(std::filesystem::path(program.directory) / program.stderr_file);
    }
    return result;
}

string keep_failed_run(const string& directory) {
    string kept = temp_file::get_dir() + "/vg-failed-XXXXXX";
    if (mkdtemp(kept.data()) == nullptr) {
        return string("not kept: ") + strerror(errno);
    }
    std::error_code error;
    std::filesystem::copy(directory, kept, std::filesystem::copy_options::recursive, error);
    return error ? "not all kept in " + kept + ": " + error.message() : "kept in " + kept;
}

}
