/// \file external_program.cpp
///
/// Unit tests for running another program with its output in files.

#include <atomic>
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <thread>

#include "../../src/unittest/catch.hpp"
#include "../../src/utility.hpp"
#include "../external_program.hpp"

namespace vg {
namespace unittest {

/// Return what the file at `path` holds.
static string contents(const string& path) {
    ifstream in(path);
    stringstream held;
    held << in.rdbuf();
    return held.str();
}

TEST_CASE("A program is found on PATH, or by its path", "[external_program]") {
    REQUIRE(find_program("sh"));
    REQUIRE(find_program("/bin/sh") == optional<string>("/bin/sh"));
    REQUIRE(!find_program("vg-no-such-program-here"));
    REQUIRE(!find_program("/no/such/directory/sh"));
    REQUIRE(!find_program(""));
}

TEST_CASE("A program is ended once its stop flag becomes true, and says it was stopped", "[external_program]") {
    const string directory = temp_file::create_directory();
    std::atomic<bool> stop = false;
    ExternalProgram program{.arguments = {"sleep", "30"}, .directory = directory, .stop = &stop};
    const auto start = std::chrono::steady_clock::now();
    std::thread stopper([&stop]() {
        std::this_thread::sleep_for(std::chrono::milliseconds(300));
        stop = true;
    });
    const ExternalProgramResult result = run_program(program);
    stopper.join();
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    REQUIRE(!result.ok());
    REQUIRE(result.stopped);
    // The program would sleep for 30 seconds; killed, it ends at once.
    REQUIRE(seconds < 10.0);
    temp_file::remove(directory);
}

TEST_CASE("A program whose stop flag is already true is not started", "[external_program]") {
    const string directory = temp_file::create_directory();
    std::atomic<bool> stop = true;
    ExternalProgram program{.arguments = {"sh", "-c", "touch started"}, .directory = directory,
                            .stop = &stop};
    const ExternalProgramResult result = run_program(program);
    REQUIRE(result.stopped);
    // A started program has its standard output file opened for it before it runs, so the file
    // is there exactly where the program was started; a program killed at once would leave it.
    REQUIRE(!std::ifstream(directory + "/" + program.stdout_file));
    REQUIRE(!std::ifstream(directory + "/started"));
    temp_file::remove(directory);
}

TEST_CASE("A program that ends before its stop flag becomes true ends as it would without one", "[external_program]") {
    const string directory = temp_file::create_directory();
    std::atomic<bool> never = false;
    ExternalProgram program{.arguments = {"sh", "-c", "exit 3"}, .directory = directory, .stop = &never};
    const ExternalProgramResult result = run_program(program);
    REQUIRE(!result.ok());
    REQUIRE(!result.stopped);
    REQUIRE(result.error.rfind("sh: exited with status 3", 0) == 0);
    temp_file::remove(directory);
}

TEST_CASE("A program runs in its directory, with its output in files", "[external_program]") {
    const string directory = temp_file::create_directory();
    ExternalProgram program{.arguments = {"sh", "-c", "pwd; echo said >&2", "ignored"},
                            .directory = directory};
    const ExternalProgramResult result = run_program(program);
    REQUIRE(result.ok());
    // The directory can be reached by another name, such as through a link, so compare the
    // last part.
    const string printed = contents(directory + "/stdout.txt");
    REQUIRE(printed.find(directory.substr(directory.rfind('/'))) != string::npos);
    REQUIRE(contents(directory + "/stderr.txt") == "said\n");
    temp_file::remove(directory);
}

TEST_CASE("A program given by a relative path is found from this process's directory",
          "[external_program]") {
    const string directory = temp_file::create_directory();
    {
        ofstream script(directory + "/tool");
        script << "#!/bin/sh\necho ran\n";
    }
    std::filesystem::permissions(directory + "/tool", std::filesystem::perms::owner_all);
    const string relative = std::filesystem::relative(directory).string() + "/tool";
    REQUIRE(relative.front() != '/');
    ExternalProgram program{.arguments = {relative}, .directory = directory, .stdout_file = "out"};
    const ExternalProgramResult result = run_program(program);
    REQUIRE(result.error == "");
    REQUIRE(contents(directory + "/out") == "ran\n");
    temp_file::remove(directory);
}

TEST_CASE("Arguments reach a program as they are, with no shell", "[external_program]") {
    const string directory = temp_file::create_directory();
    ExternalProgram program{.arguments = {"echo", "two words", "$HOME", "*"},
                            .directory = directory, .stdout_file = "out"};
    REQUIRE(run_program(program).ok());
    REQUIRE(contents(directory + "/out") == "two words $HOME *\n");
    temp_file::remove(directory);
}

TEST_CASE("A failing or missing program gives an error that names it", "[external_program]") {
    const string directory = temp_file::create_directory();
    SECTION("A non-zero exit status") {
        ExternalProgram program{.arguments = {"sh", "-c", "exit 3"}, .directory = directory};
        const ExternalProgramResult result = run_program(program);
        REQUIRE(!result.ok());
        REQUIRE(result.error.find("sh: exited with status 3") == 0);
    }
    SECTION("The end of what a failing program wrote to its standard error") {
        ExternalProgram program{.arguments = {"sh", "-c", "seq 1 30 >&2; echo out of memory >&2; exit 3"},
                                .directory = directory};
        const ExternalProgramResult result = run_program(program);
        REQUIRE(result.error.find("\n    22\n") != string::npos);
        REQUIRE(result.error.find("\n    21\n") == string::npos);
        REQUIRE(result.error.ends_with("\n    30\n    out of memory"));
    }
    SECTION("A program that is not on PATH") {
        ExternalProgram program{.arguments = {"vg-no-such-program-here"}, .directory = directory};
        const ExternalProgramResult result = run_program(program);
        REQUIRE(!result.ok());
        REQUIRE(result.error == "vg-no-such-program-here: program not found");
    }
    SECTION("A directory that does not exist") {
        ExternalProgram program{.arguments = {"sh", "-c", "true"},
                                .directory = directory + "/missing"};
        const ExternalProgramResult result = run_program(program);
        REQUIRE(!result.ok());
        REQUIRE(result.error.find("sh: could not start") == 0);
    }
    SECTION("A program killed by a signal") {
        ExternalProgram program{.arguments = {"sh", "-c", "kill -9 $$"}, .directory = directory};
        const ExternalProgramResult result = run_program(program);
        REQUIRE(!result.ok());
        REQUIRE(result.error == "sh: killed by signal 9");
    }
    temp_file::remove(directory);
}


TEST_CASE("A program gets this process's environment, with the variables it is given",
          "[external_program]") {
    const string directory = temp_file::create_directory();
    setenv("VG_EXTERNAL_PROGRAM_OWN", "own", 1);
    unsetenv("VG_EXTERNAL_PROGRAM_NEW");
    ExternalProgram program{
        .arguments = {"sh", "-c",
                      "echo \"$VG_EXTERNAL_PROGRAM_OWN $VG_EXTERNAL_PROGRAM_NEW\"; "
                      "env | grep -c '^VG_EXTERNAL_PROGRAM_OWN='"},
        .directory = directory, .stdout_file = "out"};
    SECTION("With none given, as it is") {
        REQUIRE(run_program(program).ok());
        REQUIRE(contents(directory + "/out") == "own \n1\n");
    }
    SECTION("With one given in place of the process's, and one new") {
        program.environment = {{"VG_EXTERNAL_PROGRAM_OWN", "given"},
                               {"VG_EXTERNAL_PROGRAM_NEW", "new"}};
        REQUIRE(run_program(program).ok());
        REQUIRE(contents(directory + "/out") == "given new\n1\n");
        // The process's own is left as it was.
        REQUIRE(string(std::getenv("VG_EXTERNAL_PROGRAM_OWN")) == "own");
    }
    unsetenv("VG_EXTERNAL_PROGRAM_OWN");
    temp_file::remove(directory);
}

}
}
