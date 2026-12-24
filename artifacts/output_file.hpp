#ifndef VG_ARTIFACTS_OUTPUT_FILE_HPP_INCLUDED
#define VG_ARTIFACTS_OUTPUT_FILE_HPP_INCLUDED

/** \file
 * Opening and closing the files `vg call` writes besides the VCF, so that a file that cannot be
 * written is an error.
 */

#include <cerrno>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>

namespace vg {

/// Return whether the file `path` can be written. This creates the file if there is none, and does
/// not change one that exists.
inline bool can_write_file(const std::string& path) {
    return (bool)std::ofstream(path, std::ios::app);
}

/// Throw a `std::runtime_error` saying that `path` cannot be written, and why where `errno` says.
[[noreturn]] inline void throw_cannot_write(const std::string& path) {
    const int cause = errno;
    throw std::runtime_error("cannot write " + path
                             + (cause != 0 ? std::string(": ") + std::strerror(cause) : ""));
}

/// Open the file `path` to be written from its start. Throw where it cannot be opened.
inline std::ofstream open_output_file(const std::string& path) {
    errno = 0;
    std::ofstream out(path);
    if (!out) {
        throw_cannot_write(path);
    }
    return out;
}

/// Close `out`, the file `path`. Throw where anything written to it was not stored.
inline void close_output_file(std::ofstream& out, const std::string& path) {
    // Closing tries again to store what an earlier write could not, so it gives the cause.
    errno = 0;
    out.close();
    if (!out) {
        throw_cannot_write(path);
    }
}

}

#endif
