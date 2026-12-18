// CamClip v1. SPDX-License-Identifier: MIT
//
// Replays captured cases.
//
//   ccl_run [--list] [--quiet] <file.ccl | directory>...
//
// A directory stands for every *.ccl in it, in name order (not its subdirectories). Each
// case is read, written back and read again (the format must reproduce itself), then run by
// the runner registered for its op and compared with its expect record. Prints one line per
// case and "N cases, M failures"; returns non-zero if a case failed or a path does not exist.
// --list prints the names of the operations that have a runner.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <string>
#include <vector>

#include "ccl.h"

using namespace camclip::test;

namespace {

bool sameBits(double a, double b)
{
    // The same 64 bits: the sign of a zero and the sign and payload of a NaN included.
    return std::memcmp(&a, &b, sizeof a) == 0;
}

bool sameCase(const CclCase& a, const CclCase& b)
{
    if (a.op != b.op || a.args != b.args || a.hasExpect != b.hasExpect || a.expect != b.expect
        || a.comments != b.comments || a.paths.size() != b.paths.size())
        return false;
    for (std::size_t i = 0; i < a.paths.size(); ++i) {
        const camclip::Path& p = a.paths[i].path;
        const camclip::Path& q = b.paths[i].path;
        if (a.paths[i].operand != b.paths[i].operand || p.closed != q.closed
            || p.v.size() != q.v.size())
            return false;
        for (std::size_t k = 0; k < p.v.size(); ++k) {
            const camclip::Vertex& u = p.v[k];
            const camclip::Vertex& w = q.v[k];
            if (!sameBits(u.p.x, w.p.x) || !sameBits(u.p.y, w.p.y) || !sameBits(u.bulge, w.bulge)
                || u.tag.path != w.tag.path || u.tag.seg != w.tag.seg || u.tag.user != w.tag.user
                || u.tag.kind != w.tag.kind || u.tag.flags != w.tag.flags)
                return false;
        }
    }
    return true;
}

// Returns true if the case passed.
bool runFile(const std::string& file, bool quiet)
{
    CclCase c;
    std::string message;
    bool ok = readCclFile(file, c, &message);
    if (ok) {
        CclCase again;
        std::string error;
        if (!readCcl(writeCcl(c), again, &error) || !sameCase(c, again)) {
            ok = false;
            message = "the case does not survive being written and read again";
        }
    }
    if (ok)
        ok = runCcl(c, message);
    if (!ok || !quiet)
        std::printf("%s %s: %s%s%s\n", ok ? "PASS" : "FAIL", file.c_str(),
                    c.op.empty() ? "" : c.op.c_str(), c.op.empty() ? "" : ": ", message.c_str());
    return ok;
}

} // namespace

int main(int argc, char** argv)
{
    namespace fs = std::filesystem;
    bool quiet = false;
    std::vector<std::string> files;
    long failures = 0;
    bool anyPath = false;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--list") {
            for (const std::string& name : cclOpNames())
                std::printf("%s\n", name.c_str());
            return 0;
        }
        if (arg == "--quiet") {
            quiet = true;
            continue;
        }
        anyPath = true;
        std::error_code ec;
        const fs::path path(arg);
        if (fs::is_directory(path, ec)) {
            std::vector<std::string> found;
            for (const fs::directory_entry& e : fs::directory_iterator(path, ec)) {
                if (e.is_regular_file(ec) && e.path().extension() == ".ccl")
                    found.push_back(e.path().generic_string());
            }
            std::sort(found.begin(), found.end());
            files.insert(files.end(), found.begin(), found.end());
        } else if (fs::is_regular_file(path, ec)) {
            files.push_back(path.generic_string());
        } else {
            std::printf("FAIL %s: no such file or directory\n", arg.c_str());
            ++failures;
        }
    }
    if (!anyPath) {
        std::printf("usage: %s [--list] [--quiet] <file.ccl | directory>...\n", argv[0]);
        return 2;
    }
    for (const std::string& file : files) {
        if (!runFile(file, quiet))
            ++failures;
    }
    std::printf("%zu cases, %ld failures\n", files.size(), failures);
    return failures == 0 ? 0 : 1;
}
