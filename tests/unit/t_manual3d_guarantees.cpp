// CamClip v1. SPDX-License-Identifier: MIT
//
// The listings of the manual's chapter "3D Guarantees, Limits, and Speed"
// (docs/manual/chapters/ch18-3d-guarantees.tex) compile, run and print what the chapter shows.
//
// Every lstlisting of the chapter is one of three kinds, set by a LaTeX comment on the line
// before \begin{lstlisting}:
//   no marker                       a program: its lines appear, normalised and consecutive, in
//                                   this file, inside code that the test compiles and runs;
//   % listing: header <file>        an excerpt of include/<file>: its lines appear there;
//   % listing: output <id>          the printed output of program <id>, compared exactly.
// Normalised lines drop blank lines and leading and trailing blanks, as in t_readme.

#include <camclip/camclip3d.h>
using namespace camclip;

#include <cstdio>
#include <fstream>
#include <functional>
#include <map>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#ifdef _WIN32
#include <io.h>
#else
#include <unistd.h>
#endif

#include "check.h"
#include "gen.h"

// ---- Worked example 18.1 (lst:ch18-threads). The chapter's program, with its main renamed.
// Its headers are included above, so the includes in the block change nothing.
namespace lst_ch18_threads {
#define main run
#include <camclip/camclip3d.h>
#include <cstdio>
#include <thread>
#include <vector>
using namespace camclip;

int main()
{
    // A plate 100 x 60 over Z [-10, 0), a ramp in (not flagged) and a slot at Z -3.
    Result3<LayeredSolid> plate = extrude(makeRegion(rect(0, 0, 100, 60)), -10, 0);
    Result3<Segment3> ramp = line3({0, 30, 2}, {10, 30, -3});
    Result3<Segment3> feed = line3({10, 30, -3}, {90, 30, -3});
    if (!plate.hasValue() || !ramp.hasValue() || !feed.hasValue()) return 1;
    Result3<Path3> path = makePath3(plate.value->frame(), {*ramp.value, *feed.value});
    if (!path.hasValue()) return 1;
    const std::vector<bool> cutting = {false, true};
    Cutter3 cutter;
    cutter.radius = 3;
    cutter.length = 20;

    LayeredSolid serial = *plate.value;                   // one thread first
    Result3<std::size_t> one = cutStock(serial, *path.value, cutting, cutter);
    if (!one.hasValue()) return 1;
    std::printf("serial: %s, %zu slabs\n", statusText(one.status), *one.value);

    std::vector<LayeredSolid> copies(8, *plate.value);   // a copy of the plate per thread
    std::vector<int> ok(8, 0);
    std::vector<std::thread> threads;
    for (std::size_t i = 0; i < 8; ++i)
        threads.emplace_back([&, i] {
            ok[i] = cutStock(copies[i], *path.value, cutting, cutter).hasValue() ? 1 : 0;
        });
    for (std::thread& t : threads) t.join();
    bool same = true, asSerial = true;
    for (std::size_t i = 0; i < 8; ++i) {
        if (ok[i] != 1) return 1;
        same = same && copies[i] == copies[0];             // bit for bit
        asSerial = asSerial && copies[i] == serial;
    }
    std::printf("threads equal: %s\n", same ? "yes" : "no");
    std::printf("equal to the serial result: %s\n", asSerial ? "yes" : "no");
    return 0;
}
#undef main
} // namespace lst_ch18_threads

namespace {

// What the chapter says of example 18.1 beyond its output: the ramp is not flagged and removes
// nothing, the slot leaves the plate under Z -3 whole, and the volume is that of the plate less
// the slot's footprint (80 x 6 and a disc of radius 3) over 3 mm.
void threadsExample()
{
    const Region plateRegion = makeRegion(rect(0, 0, 100, 60));
    LayeredSolid s = *extrude(plateRegion, -10, 0).value;
    const Path3 path = *makePath3(s.frame(), {*line3({0, 30, 2}, {10, 30, -3}).value,
                                              *line3({10, 30, -3}, {90, 30, -3}).value})
                            .value;
    Cutter3 cutter;
    cutter.radius = 3;
    cutter.length = 20;
    const Result3<std::size_t> r = cutStock(s, path, {false, true}, cutter);
    CHECK(r.status == Status3::Ok && r.reason == Reason3::None && r.hasValue() && *r.value == 2);
    CHECK(s.size() == 2 && s.slabs()[0].zLow == -10 && s.slabs()[0].zHigh == -3 && s.slabs()[1].zHigh == 0);
    CHECK(equalRegions(s.slabs()[0].region, plateRegion));
    CHECK(s.slabs()[1].region.size() == 2 && s.slabs()[1].region[1].isHole());
    const double pi = 3.14159265358979323846;
    const double want = 60000.0 - 3.0 * (480.0 + 9.0 * pi);
    CHECK_NEAR(*volume(s).value, want, 1e-6);
    // The tolerance of the call: the XY box of the plate and the grown slot, half diagonal
    // under 64, so 2^-26.
    CHECK(r.tolerance.length == 0x1p-26);
    // The same batch with the ramp flagged is refused, and the plate does not change.
    LayeredSolid t = *extrude(plateRegion, -10, 0).value;
    const LayeredSolid before = t;
    const Result3<std::size_t> refused = cutStock(t, path, {true, true}, cutter);
    CHECK(refused.status == Status3::Unsupported && refused.reason == Reason3::NotConstantLevel &&
          refused.segment == 0 && refused.operation == 0 && !refused.hasValue());
    CHECK(t == before);
}

// ---- The chapter and this file agree.

std::string readFile(const std::string& name)
{
    std::ifstream in(name, std::ios::binary);
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

std::vector<std::string> normalisedLines(const std::string& text)
{
    std::vector<std::string> out;
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        const std::size_t a = line.find_first_not_of(" \t\r");
        if (a == std::string::npos)
            continue;
        const std::size_t b = line.find_last_not_of(" \t\r");
        out.push_back(line.substr(a, b - a + 1));
    }
    return out;
}

bool contains(const std::vector<std::string>& hay, const std::vector<std::string>& needle)
{
    if (needle.empty())
        return true;
    for (std::size_t i = 0; i + needle.size() <= hay.size(); ++i) {
        std::size_t j = 0;
        while (j < needle.size() && hay[i + j] == needle[j])
            ++j;
        if (j == needle.size())
            return true;
    }
    return false;
}

enum class Kind { Program, Header, Output, Other };

struct Listing {
    Kind kind = Kind::Program;
    std::string id;                    // the header file or the program id
    std::vector<std::string> lines;    // normalised
    std::size_t texLine = 0;           // the line of \begin{lstlisting}, from 1
};

std::vector<Listing> parseListings(const std::string& tex)
{
    std::vector<std::string> raw;
    {
        std::istringstream in(tex);
        std::string line;
        while (std::getline(in, line)) {
            if (!line.empty() && line.back() == '\r')
                line.pop_back();
            raw.push_back(line);
        }
    }
    std::vector<Listing> out;
    for (std::size_t i = 0; i < raw.size(); ++i) {
        const std::string& l = raw[i];
        const std::size_t a = l.find_first_not_of(" \t");
        if (a == std::string::npos || l.compare(a, 18, "\\begin{lstlisting}") != 0)
            continue;
        Listing li;
        li.texLine = i + 1;
        const bool console = l.find("language=console") != std::string::npos;
        const bool other = l.find("language=") != std::string::npos && !console;
        std::string marker;
        if (i > 0) {
            const std::string& p = raw[i - 1];
            const std::size_t m = p.find("% listing:");
            if (m != std::string::npos)
                marker = p.substr(m + 10);
        }
        const std::vector<std::string> words = normalisedLines(marker);
        std::istringstream ws(words.empty() ? std::string() : words[0]);
        std::string what, id;
        ws >> what >> id;
        if (other)
            li.kind = Kind::Other;
        else if (what == "header" && !console)
            li.kind = Kind::Header;
        else if (what == "output" && console)
            li.kind = Kind::Output;
        else if (what.empty() && !console)
            li.kind = Kind::Program;
        else
            li.kind = Kind::Other;
        li.id = id;
        std::string body;
        std::size_t j = i + 1;
        for (; j < raw.size(); ++j) {
            if (raw[j].find("\\end{lstlisting}") != std::string::npos)
                break;
            body += raw[j];
            body += '\n';
        }
        li.lines = normalisedLines(body);
        out.push_back(li);
        i = j;
    }
    return out;
}

// Runs program with stdout redirected to a temporary file and returns what it printed. No
// CHECK runs while stdout is redirected, since check.h prints.
std::string captureStdout(const std::function<int()>& program, int& rc)
{
    std::fflush(stdout);
#ifdef _WIN32
    const int fd = _dup(_fileno(stdout));
    std::FILE* t = std::tmpfile();
    if (fd < 0 || t == nullptr) {
        rc = -1;
        return std::string();
    }
    _dup2(_fileno(t), _fileno(stdout));
    rc = program();
    std::fflush(stdout);
    _dup2(fd, _fileno(stdout));
    _close(fd);
#else
    const int fd = dup(fileno(stdout));
    std::FILE* t = std::tmpfile();
    if (fd < 0 || t == nullptr) {
        rc = -1;
        return std::string();
    }
    dup2(fileno(t), fileno(stdout));
    rc = program();
    std::fflush(stdout);
    dup2(fd, fileno(stdout));
    close(fd);
#endif
    std::rewind(t);
    std::string text;
    char buf[4096];
    std::size_t n;
    while ((n = std::fread(buf, 1, sizeof buf, t)) > 0)
        text.append(buf, n);
    std::fclose(t);
    return text;
}

void checkChapter(const std::string& texFile, const std::string& selfFile,
                  const std::map<std::string, std::function<int()>>& programs, std::size_t wantPrograms,
                  std::size_t wantHeaders, std::size_t wantOutputs)
{
    const std::string dir = test::sourceDir();
    const std::string tex = readFile(dir + "/docs/manual/chapters/" + texFile);
    const std::string self = readFile(dir + "/tests/unit/" + selfFile);
    CHECK(!tex.empty() && !self.empty());
    const std::vector<std::string> mine = normalisedLines(self);
    std::size_t nProg = 0, nHead = 0, nOut = 0, nOther = 0;
    for (const Listing& li : parseListings(tex)) {
        const std::string where = texFile + ":" + std::to_string(li.texLine);
        const std::string first = li.lines.empty() ? std::string() : li.lines[0];
        switch (li.kind) {
        case Kind::Program:
            ++nProg;
            CHECK_MSG(contains(mine, li.lines), "listing at " + where + " is not in " + selfFile + ": " + first);
            break;
        case Kind::Header: {
            ++nHead;
            const std::vector<std::string> header = normalisedLines(readFile(dir + "/include/" + li.id));
            CHECK_MSG(!header.empty(), "header excerpt at " + where + ": no file include/" + li.id);
            CHECK_MSG(contains(header, li.lines),
                      "header excerpt at " + where + " is not in include/" + li.id + ": " + first);
            break;
        }
        case Kind::Output: {
            ++nOut;
            const auto p = programs.find(li.id);
            CHECK_MSG(p != programs.end(), "output at " + where + " names no program of this test: " + li.id);
            if (p == programs.end())
                break;
            int rc = 0;
            const std::string printed = captureStdout(p->second, rc);
            CHECK_MSG(rc == 0, "program " + li.id + " returned " + std::to_string(rc));
            const std::vector<std::string> got = normalisedLines(printed);
            CHECK_MSG(got == li.lines, "output at " + where + " differs from what " + li.id + " prints:\n" + printed);
            break;
        }
        case Kind::Other:
            ++nOther;
            CHECK_MSG(false, "listing at " + where + " has no allowed kind (a program, a header excerpt or an output)");
            break;
        }
    }
    std::printf("manual %s: %zu programs, %zu header excerpts, %zu outputs, each checked\n", texFile.c_str(), nProg,
                nHead, nOut);
    CHECK(nProg == wantPrograms);
    CHECK(nHead == wantHeaders);
    CHECK(nOut == wantOutputs);
    CHECK(nOther == 0);
}

} // namespace

int main(int argc, char** argv)
{
    test::parseArgs(argc, argv, 1, 1);
    threadsExample();
    checkChapter("ch18-3d-guarantees.tex", "t_manual3d_guarantees.cpp",
                 {{"lst:ch18-threads", [] { return lst_ch18_threads::run(); }}}, 1, 2, 1);
    return test::finish();
}
