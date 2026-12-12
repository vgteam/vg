#include <algorithm>
#include <cerrno>
#include <cstdlib>
#include <cstring>

#include <climits>
#include <fcntl.h>
#ifdef __APPLE__
#include <mach-o/dyld.h>
#endif
#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>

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
    vector<char*> argv;
    for (const string& argument : program.arguments) {
        argv.push_back(const_cast<char*>(argument.c_str()));
    }
    argv.push_back(nullptr);
    // The program runs in its directory, with its output in its files and no other descriptor of
    // this process open.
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
            const string name = entry.substr(0, entry.find('='));
            if (std::none_of(program.environment.begin(), program.environment.end(),
                             [&](const pair<string, string>& set) { return set.first == name; })) {
                settings.push_back(entry);
            }
        }
        for (const auto& [name, value] : program.environment) {
            settings.push_back(name + "=" + value);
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
    while (waitpid(child, &status, 0) < 0 && errno == EINTR) {
    }
    if (WIFEXITED(status)) {
        if (WEXITSTATUS(status) != 0) {
            result.error = name + ": exited with status " + to_string(WEXITSTATUS(status))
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
