// Runs a program with its stdout caught in a file, for the tests that compare printed output.
#pragma once

#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <functional>
#include <string>
#include <system_error>

#ifdef _WIN32
#include <io.h>
#include <process.h>
#else
#include <unistd.h>
#endif

namespace camclip {
namespace test {

// Runs program with stdout redirected to a file and returns what it printed; rc is its return
// value, or -1 with an empty text when no file could be made. No CHECK may run in program:
// check.h prints. The file is made in the temporary directory, else in the working directory
// (std::tmpfile makes it in the root of the current drive on Windows, which can be closed to the
// user), and is removed.
inline std::string captureStdout(const std::function<int()>& program, int& rc)
{
#ifdef _WIN32
    const auto dupFd = [](int fd) { return _dup(fd); };
    const auto dup2Fd = [](int from, int to) { return _dup2(from, to); };
    const auto closeFd = [](int fd) { return _close(fd); };
    const auto numberOf = [](std::FILE* f) { return _fileno(f); };
    const int pid = _getpid();
#else
    const auto dupFd = [](int fd) { return dup(fd); };
    const auto dup2Fd = [](int from, int to) { return dup2(from, to); };
    const auto closeFd = [](int fd) { return close(fd); };
    const auto numberOf = [](std::FILE* f) { return fileno(f); };
    const int pid = static_cast<int>(getpid());
#endif
    rc = -1;
    std::string text;
    // The process id keeps tests that run at once apart.
    const std::string name = "camclip-capture-" + std::to_string(pid) + ".txt";
    std::error_code ec;
    const std::filesystem::path dir = std::filesystem::temp_directory_path(ec);
    std::filesystem::path file = ec ? std::filesystem::path(name) : dir / name;
    std::FILE* t = std::fopen(file.string().c_str(), "w+b");
    if (t == nullptr) {
        file = name;
        t = std::fopen(file.string().c_str(), "w+b");
    }
    if (t == nullptr)
        return text;
    std::fflush(stdout);
    const int saved = dupFd(numberOf(stdout));
    if (saved >= 0) {
        if (dup2Fd(numberOf(t), numberOf(stdout)) >= 0) {
            rc = program();
            std::fflush(stdout);
            dup2Fd(saved, numberOf(stdout));
            std::rewind(t);
            char buf[4096];
            std::size_t n = 0;
            while ((n = std::fread(buf, 1, sizeof buf, t)) > 0)
                text.append(buf, n);
        }
        closeFd(saved);
    }
    std::fclose(t);
    std::filesystem::remove(file, ec);
    return text;
}

} // namespace test
} // namespace camclip
