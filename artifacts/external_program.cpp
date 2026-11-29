#include <cerrno>
#include <cstdlib>
#include <cstring>

#include <climits>
#include <fcntl.h>
#include <mutex>
#ifdef __APPLE__
#include <mach-o/dyld.h>
#endif
#include <sys/wait.h>
#include <unistd.h>

#include "external_program.hpp"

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

ExternalProgramResult run_program(const ExternalProgram& program) {
    ExternalProgramResult result;
    const string name = program.arguments.empty() ? string("(no program)")
                                                  : program.arguments.front();
    const optional<string> path = program.arguments.empty() ? std::nullopt
                                                            : find_program(name);
    if (!path) {
        result.error = name + ": program not found";
        return result;
    }
    // Everything the child needs is made before the fork, so that it only calls functions that
    // are safe between a fork and an exec.
    vector<char*> argv;
    for (const string& argument : program.arguments) {
        argv.push_back(const_cast<char*>(argument.c_str()));
    }
    argv.push_back(nullptr);
    // The child writes the error number to this pipe where it cannot start the program. The
    // pipe closes, empty, when the program starts.
    // Another thread's fork between making the pipe and marking it close-on-exec would hand its
    // program this pipe's write end, so that this read waited for that program too.
    static std::mutex forking;
    std::unique_lock<std::mutex> forked(forking);
    int report[2];
    if (pipe(report) != 0) {
        result.error = name + ": could not make a pipe: " + strerror(errno);
        return result;
    }
    fcntl(report[1], F_SETFD, FD_CLOEXEC);
    const pid_t child = fork();
    if (child != 0) {
        forked.unlock();
    }
    if (child < 0) {
        const int failure = errno;
        close(report[0]);
        close(report[1]);
        result.error = name + ": could not fork: " + strerror(failure);
        return result;
    }
    if (child == 0) {
        close(report[0]);
        int failure = 0;
        if (!program.directory.empty() && chdir(program.directory.c_str()) != 0) {
            failure = errno;
        }
        const int flags = O_WRONLY | O_CREAT | O_TRUNC;
        const int out = failure == 0 ? open(program.stdout_file.c_str(), flags, 0644) : -1;
        const int err = failure == 0 && out >= 0 ? open(program.stderr_file.c_str(), flags, 0644)
                                                 : -1;
        if (failure == 0 && (out < 0 || err < 0)) {
            failure = errno;
        }
        if (failure == 0 && (dup2(out, STDOUT_FILENO) < 0 || dup2(err, STDERR_FILENO) < 0)) {
            failure = errno;
        }
        if (failure == 0) {
            execv(path->c_str(), argv.data());
            failure = errno;
        }
        (void)!write(report[1], &failure, sizeof(failure));
        _exit(127);
    }
    close(report[1]);
    int failure = 0;
    ssize_t got;
    do {
        got = read(report[0], &failure, sizeof(failure));
    } while (got < 0 && errno == EINTR);
    close(report[0]);
    int status = 0;
    while (waitpid(child, &status, 0) < 0 && errno == EINTR) {
    }
    if (got == (ssize_t)sizeof(failure)) {
        result.error = name + ": could not start: " + strerror(failure);
    } else if (WIFEXITED(status)) {
        result.exit_status = WEXITSTATUS(status);
        if (result.exit_status != 0) {
            result.error = name + ": exited with status " + to_string(result.exit_status)
                           + " (its standard error is in " + program.stderr_file + ")";
        }
    } else if (WIFSIGNALED(status)) {
        result.error = name + ": killed by signal " + to_string(WTERMSIG(status));
    } else {
        result.error = name + ": ended without an exit status";
    }
    return result;
}

}
