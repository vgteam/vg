#ifndef VG_UNITTEST_CAPTURED_STDERR_HPP_INCLUDED
#define VG_UNITTEST_CAPTURED_STDERR_HPP_INCLUDED

/** \file
 * A way to get what a function writes to `cerr`, for tests of reports.
 */

#include <functional>
#include <iostream>
#include <sstream>
#include <string>

namespace vg {
namespace unittest {

/// Run `run`, and return what it wrote to `cerr` instead of writing it there.
inline std::string captured_stderr(const std::function<void()>& run) {
    /// Puts the buffer of `cerr` back, also where `run` throws.
    struct Redirect {
        std::ostringstream text;
        std::streambuf* old = std::cerr.rdbuf(text.rdbuf());
        ~Redirect() { std::cerr.rdbuf(old); }
    } redirect;
    run();
    return redirect.text.str();
}

}
}

#endif
