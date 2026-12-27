#include "gaf_base_process.hpp"
#include "gaf_fetch.hpp"
#include "../src/utility.hpp"

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cstring>
#include <fstream>
#include <mutex>
#include <sstream>
#include <stdexcept>

#include <fcntl.h>
#include <spawn.h>
#include <sys/resource.h>
#include <sys/socket.h>
#include <sys/time.h>
#include <sys/wait.h>
#include <unistd.h>

/** \file
 * Implements the `gaf-base batch` process.
 */

/// The environment to hand a spawned gaf-base.
///
/// It is declared rather than included because the header that provides it differs between
/// platforms.
extern char** environ;

namespace vg {

namespace {

/// Write all of `text` to a socket, and return false, with errno set, if that fails.
///
/// A socket whose other end has closed fails the write rather than raising SIGPIPE.
bool send_all(int fd, const string& text) {
#ifdef MSG_NOSIGNAL
    const int flags = MSG_NOSIGNAL;
#else
    // The socket was set up with SO_NOSIGPIPE instead.
    const int flags = 0;
#endif
    size_t sent = 0;
    while (sent < text.size()) {
        ssize_t n = send(fd, text.data() + sent, text.size() - sent, flags);
        if (n < 0) {
            if (errno == EINTR) {
                continue;
            }
            return false;
        }
        sent += (size_t)n;
    }
    return true;
}

/// Guards the making of the descriptors for a gaf-base process until the process has started.
///
/// They are made close-on-exec in a separate step, which is not atomic everywhere, so no other
/// process may start in between and inherit them. A process that inherited the end of another's
/// query socket would keep that process from ever seeing the end of its input.
std::mutex spawn_mutex;

/// Make a descriptor close in any process started from now on.
void close_on_exec(int fd) {
    fcntl(fd, F_SETFD, fcntl(fd, F_GETFD) | FD_CLOEXEC);
}

} // namespace

GafBaseProcess::GafBaseProcess(const GafBaseCommand& command, size_t number) :
    binary(command.binary), process_number(number) {
    if (!command.progress_dir.empty()) {
        err_path = command.progress_dir + "/gaf-base." + to_string(process_number) + ".log";
        keep_err = true;
    } else {
        // temp_file::create holds a lock, so threads can create files at the same time.
        err_path = temp_file::create("vg-gafbase-err-");
    }

    // Ask for each line's position in the database, which keys the reads.
    vector<string> args{binary, "batch", "--ids"};
    if (!command.progress_dir.empty()) {
        args.emplace_back("--progress");
    }
    args.insert(args.end(), command.arguments.begin(), command.arguments.end());
    args.push_back(command.database);
    vector<char*> argv;
    argv.reserve(args.size() + 1);
    for (string& arg : args) {
        argv.push_back(arg.data());
    }
    argv.push_back(nullptr);

    int query_sockets[2] = {-1, -1};
    int answer_pipe[2] = {-1, -1};
    int spawn_err = 0;
    {
        std::scoped_lock guard(spawn_mutex);
        if (socketpair(AF_UNIX, SOCK_STREAM, 0, query_sockets) != 0) {
            throw runtime_error("cannot make a socket for gaf-base: " + string(strerror(errno)));
        }
        if (pipe(answer_pipe) != 0) {
            int err = errno;
            close(query_sockets[0]);
            close(query_sockets[1]);
            throw runtime_error("cannot make a pipe for gaf-base: " + string(strerror(err)));
        }
        for (int fd : {query_sockets[0], query_sockets[1], answer_pipe[0], answer_pipe[1]}) {
            close_on_exec(fd);
        }

        // Use posix_spawn rather than fork and exec. fork() in a process whose threads are
        // allocating makes libc hold a lock around malloc, stalling the other threads. posix_spawn
        // does not copy the address space, so there is no such lock, and no stdio buffers need
        // flushing. dup2 gives the process its ends without the close-on-exec flag.
        posix_spawn_file_actions_t actions;
        if (posix_spawn_file_actions_init(&actions) != 0) {
            spawn_err = errno;
        } else {
            posix_spawn_file_actions_adddup2(&actions, query_sockets[1], STDIN_FILENO);
            posix_spawn_file_actions_adddup2(&actions, answer_pipe[1], STDOUT_FILENO);
            // Capture stderr so a failure can say why, rather than just reporting a code.
            posix_spawn_file_actions_addopen(&actions, STDERR_FILENO, err_path.c_str(),
                                             O_WRONLY | O_CREAT | O_TRUNC, 0600);
            spawn_err = posix_spawnp(&pid, binary.c_str(), &actions, nullptr, argv.data(), environ);
            posix_spawn_file_actions_destroy(&actions);
        }
    }
    // The process has its own copies of its ends.
    close(query_sockets[1]);
    close(answer_pipe[1]);
    if (spawn_err != 0) {
        close(query_sockets[0]);
        close(answer_pipe[0]);
        if (!keep_err) {
            temp_file::remove(err_path);
        }
        if (spawn_err == ENOENT) {
            throw runtime_error("could not execute '" + binary + "'. Install gbz-base "
                                "(https://github.com/jltsiren/gbz-base), which provides gaf-base, "
                                "and put gaf-base on your PATH, or pass --gaf-base-binary with its "
                                "location.");
        }
        throw runtime_error("posix_spawnp() failed for " + binary + ": " + strerror(spawn_err));
    }
#ifdef SO_NOSIGPIPE
    // Where send() has no MSG_NOSIGNAL, the socket itself is set not to raise SIGPIPE.
    int on = 1;
    setsockopt(query_sockets[0], SOL_SOCKET, SO_NOSIGPIPE, &on, sizeof(on));
#endif
#ifdef F_SETPIPE_SZ
    // A bigger pipe lets the process run further ahead of the parsing. Failing to grow it is fine.
    fcntl(answer_pipe[0], F_SETPIPE_SZ, 1 << 20);
#endif
    query_fd = query_sockets[0];
    answer_fd = answer_pipe[0];
    buffer.resize(1 << 20);
}

string GafBaseProcess::errors() const {
    string message;
    {
        ifstream err_in(err_path);
        stringstream contents;
        contents << err_in.rdbuf();
        message = contents.str();
    }
    // Keep the end, which says what failed, and drop the trailing newline.
    constexpr size_t MOST = 2000;
    if (message.size() > MOST) {
        message = "..." + message.substr(message.size() - MOST);
    }
    while (!message.empty() && (message.back() == '\n' || message.back() == '\r')) {
        message.pop_back();
    }
    return message;
}

string GafBaseProcess::stop(Usage& usage) {
    // The peak memory of gaf-base, read while the process is still there. wait4's ru_maxrss would
    // count vg's memory too: posix_spawn runs the new process in vg's address space until it
    // starts gaf-base, and the kernel keeps the larger peak. VmHWM belongs to gaf-base's own
    // address space. Where there is no /proc, it stays 0.
    size_t peak = 0;
    {
        ifstream status("/proc/" + to_string(pid) + "/status");
        for (string line; getline(status, line);) {
            if (line.rfind("VmHWM:", 0) == 0) {
                istringstream fields(line.substr(6));
                size_t kib = 0;
                fields >> kib;
                peak = kib * 1024;
                break;
            }
        }
    }

    // The end of its input ends gaf-base batch, as an empty query would.
    close(query_fd);
    query_fd = -1;
    // Read what it still writes, so it is not left blocked on a full pipe.
    while (true) {
        ssize_t got = read(answer_fd, buffer.data(), buffer.size());
        if (got > 0 || (got < 0 && errno == EINTR)) {
            continue;
        }
        break;
    }
    close(answer_fd);
    answer_fd = -1;

    int child_stat = 0;
    // wait4 rather than waitpid, since it also reports the process's CPU time.
    struct rusage used;
    memset(&used, 0, sizeof(used));
    while (wait4(pid, &child_stat, 0, &used) == -1) {
        if (errno != EINTR) {
            return "wait4() failed for " + binary + ": " + strerror(errno);
        }
    }
    auto tv_micros = [](const struct timeval& tv) {
        return (uint64_t)tv.tv_sec * 1000000 + (uint64_t)tv.tv_usec;
    };
    usage = Usage{tv_micros(used.ru_utime), tv_micros(used.ru_stime), peak};

    string problem;
    if (!WIFEXITED(child_stat) || WEXITSTATUS(child_stat) != 0) {
        const string said = errors();
        problem = binary + " batch process " + to_string(process_number) + " ended with " +
                  (WIFEXITED(child_stat) ? "exit code " + to_string(WEXITSTATUS(child_stat))
                                         : "signal " + to_string(WTERMSIG(child_stat))) +
                  (said.empty() ? "" : ": " + said);
    }
    if (!keep_err) {
        temp_file::remove(err_path);
    }
    return problem;
}

bool GafBaseProcess::read_line(const char*& line, size_t& length, uint64_t& wait_time_us) {
    while (true) {
        char* data = buffer.data();
        const auto* newline = (const char*)memchr(data + begin + scanned, '\n',
                                                  end - begin - scanned);
        if (newline != nullptr) {
            line = data + begin;
            length = (size_t)(newline - line);
            begin += length + 1;
            scanned = 0;
            return true;
        }
        scanned = end - begin;
        // Move the unfinished line to the front, and make room if it fills the buffer.
        if (begin > 0) {
            memmove(data, data + begin, end - begin);
            end -= begin;
            begin = 0;
        }
        if (end == buffer.size()) {
            buffer.resize(buffer.size() * 2);
            data = buffer.data();
        }
        auto wait_start = std::chrono::steady_clock::now();
        ssize_t got = read(answer_fd, data + end, buffer.size() - end);
        wait_time_us += micros_since(wait_start);
        if (got < 0) {
            if (errno == EINTR) {
                continue;
            }
            throw runtime_error("cannot read the answer of " + binary + ": " + strerror(errno));
        }
        if (got == 0) {
            return false;
        }
        end += (size_t)got;
    }
}

GafBaseProcess::Answer GafBaseProcess::query(nid_t first, nid_t last,
                                             const function<void(const char*, size_t)>& visit) {
    const string request = to_string(first) + "\t" + to_string(last) + "\n";
    const string where = "node IDs " + to_string(first) + "-" + to_string(last);
    if (!send_all(query_fd, request)) {
        const string said = errors();
        throw runtime_error(binary + " batch stopped before a query for " + where + " (" +
                            strerror(errno) + ")" + (said.empty() ? "" : ": " + said));
    }

    Answer answer;
    const char* line = nullptr;
    size_t length = 0;
    while (true) {
        if (!read_line(line, length, answer.waited_us)) {
            const string said = errors();
            throw runtime_error(binary + " batch stopped in its answer for " + where +
                                (said.empty() ? "" : ": " + said));
        }
        if (length == 0) {
            // An empty line ends the answer.
            break;
        }
        ++answer.lines;
        answer.bytes += length + 1;
        visit(line, length);
    }
    return answer;
}

}
