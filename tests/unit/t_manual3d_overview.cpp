// CamClip 1.1. SPDX-License-Identifier: MIT
//
// The listings of chapter 13 of the manual (docs/manual/chapters/ch13-3d-overview.tex) compile,
// run and print what the manual shows.
//
// Every lstlisting of the chapter is one of three kinds, set by the LaTeX comment on the line
// before \begin{lstlisting}:
//
//   no marker                    a program: its lines appear in this file, normalised and
//                                consecutive (blank lines and indentation aside), inside code
//                                that this test compiles and runs;
//   % listing: header <file>     an excerpt of include/<file>: its lines appear there,
//                                consecutive;
//   % listing: output <id>       the printed output of program <id>: the test runs the program
//                                with stdout captured and compares the lines exactly.
//
// Each program is pasted below between "#define main run" and "#undef main" in a namespace of
// its own. Its headers are included first, so the #include lines inside the namespace do
// nothing. The helpers follow tests/unit/t_readme.cpp.

#include <camclip/camclip3d.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#ifdef _WIN32
#include <io.h>
#else
#include <unistd.h>
#endif

#include "check.h"
#include "gen.h"

// ---- Listing 13.1: a first 3D program.
namespace lst_ch13_first {
#define main run
#include <camclip/camclip3d.h>
#include <cmath>
#include <cstdio>
using namespace camclip;

int main()
{
    // A plate 60 x 40, 20 thick, its top face at z = 0.
    Result3<LayeredSolid> plate = extrude(makeRegion(rect(0, 0, 60, 40)), -20, 0);
    std::printf("extrude: %s, tolerance %.17g\n", statusText(plate.status),
                plate.tolerance.length);
    if (!plate.hasValue())
        return 1;
    LayeredSolid stock = *plate.value;
    std::printf("plate: slabs %zu\n", stock.size());

    // A round pocket: radius 10 about (30, 20), 8 deep.
    Region disc = makeRegion(circle(Point{30, 20}, 10));
    Result3<std::size_t> pocket = removePrism(stock, disc, -8, 0);
    std::printf("removePrism: %s, reason %s\n", statusText(pocket.status),
                reasonText(pocket.reason));
    if (!pocket.hasValue())
        return 1;
    for (const Slab3& s : stock.slabs())
        std::printf("slab [%g, %g): contours %zu\n", s.zLow, s.zHigh, s.region.size());

    Result3<double> v = volume(stock);
    if (!v.hasValue())
        return 1;
    const double exact = 48000 - 800 * 3.14159265358979323846;   // 60 40 20 - pi 10^2 8
    std::printf("volume %.10g, closed form %.10g\n", *v.value, exact);
    std::printf("within 1e-9 of the closed form: %s\n",
                std::fabs(*v.value - exact) <= 1e-9 ? "yes" : "no");
    return 0;
}
#undef main
} // namespace lst_ch13_first

// ---- Listing 13.2: the tolerances of a box of work.
namespace lst_ch13_tolerances {
#define main run
#include <camclip/camclip3d.h>
#include <cstdio>
using namespace camclip;

int main()
{
    // The box of work of the plate of listing 13.1: 60 x 40 x 20.
    const Box3 plate{0, 0, -20, 60, 40, 0};
    Options3 own;
    own.eps = 1e-6;
    Result3<Tolerance3> automatic = tolerances3(plate);
    Result3<Tolerance3> chosen = tolerances3(plate, own);
    Result3<double> smallest = minTolerance3(plate);
    if (!automatic.hasValue() || !chosen.hasValue() || !smallest.hasValue())
        return 1;
    const Tolerance3& a = *automatic.value;
    std::printf("plate, automatic: length %.17g, angle %.17g, parameter %g\n", a.length,
                a.angle, a.parameter);
    std::printf("plate, smallest eps honoured: %.17g\n", *smallest.value);
    std::printf("plate, eps 1e-6: length %g, angle %g\n", chosen.value->length,
                chosen.value->angle);

    // The helix of listing 15.1: radius 10 about z, three turns, 12 down.
    Result3<Segment3> helix = arc3(Point3{10, 0, 0}, Point3{10, 0, -12}, Point3{0, 0, 0},
                                   false, 3);
    if (!helix.hasValue())
        return 1;
    Result3<double> L = length(*helix.value);
    if (!L.hasValue())
        return 1;
    const Tolerance3& h = L.tolerance;
    std::printf("helix: length %.10g\n", *L.value);
    std::printf("helix: length %.17g, angle %.17g, parameter %.17g\n", h.length, h.angle,
                h.parameter);
    return 0;
}
#undef main
} // namespace lst_ch13_tolerances

// ---- Listing 13.3: a failure, an empty answer, and the nested reports of a cut.
namespace lst_ch13_failure {
#define main run
#include <camclip/camclip3d.h>
#include <cstdio>
using namespace camclip;

const char* planarText(Status s)
{
    if (s == Status::Ok) return "Ok";
    if (s == Status::Repaired) return "Repaired";
    return s == Status::Fallback ? "Fallback" : "InvalidInput";
}

int main()
{
    // An arc whose centre is its start: an invalid request, with no value.
    Result3<Segment3> arc = arc3(Point3{10, 0, 0}, Point3{0, 10, 0}, Point3{10, 0, 0}, false);
    std::printf("arc3: %s, %s, value %s\n", statusText(arc.status), reasonText(arc.reason),
                arc.hasValue() ? "yes" : "no");

    // A section above the top of the plate: a valid empty answer.
    Result3<LayeredSolid> plate = extrude(makeRegion(rect(0, 0, 60, 40)), -20, 0);
    if (!plate.hasValue())
        return 1;
    LayeredSolid stock = *plate.value;
    Result3<Region> above = sectionAt(stock, 5);
    std::printf("sectionAt(5): %s, value %s, contours %zu\n", statusText(above.status),
                above.hasValue() ? "yes" : "no", above.hasValue() ? above.value->size() : 0);

    // A slot: a cutter of radius 3 plunges at (10, 20) to z = -5, then moves to (50, 20).
    Result3<Segment3> plunge = line3(Point3{10, 20, 5}, Point3{10, 20, -5});
    Result3<Segment3> feed = line3(Point3{10, 20, -5}, Point3{50, 20, -5});
    if (!plunge.hasValue() || !feed.hasValue())
        return 1;
    Result3<Path3> path = makePath3(stock.frame(), {*plunge.value, *feed.value});
    if (!path.hasValue())
        return 1;
    Cutter3 cutter;
    cutter.radius = 3;
    cutter.length = 20;
    Result3<std::size_t> cut = cutStock(stock, *path.value, {true, true}, cutter);
    std::printf("cutStock: %s, tolerance %.17g, worst %s\n", statusText(cut.status),
                cut.tolerance.length, planarText(cut.totals.status));
    for (const NestedReport& n : cut.nested)
        std::printf("  slab %lld, operation %lld: %s\n", static_cast<long long>(n.slab),
                    static_cast<long long>(n.operation), planarText(n.report.status));
    return cut.hasValue() ? 0 : 1;
}
#undef main
} // namespace lst_ch13_failure

using namespace camclip;

namespace {

const double kPi = 3.14159265358979323846;

// ---- What the text and the comments of the listings say.

void firstProgram()
{
    Result3<LayeredSolid> plate = extrude(makeRegion(rect(0, 0, 60, 40)), -20, 0);
    CHECK(plate.status == Status3::Ok && plate.hasValue() && plate.value->size() == 1);
    // The XY half diagonal of the plate, 36.06, rounds up to M = 64: 64 2^-32 = 2^-26.
    CHECK(plate.tolerance.length == std::ldexp(1.0, -26));
    LayeredSolid stock = *plate.value;
    Result3<std::size_t> pocket = removePrism(stock, makeRegion(circle(Point{30, 20}, 10)), -8, 0);
    CHECK(pocket.status == Status3::Ok && pocket.hasValue() && *pocket.value == 2);
    CHECK(pocket.reason == Reason3::None);
    CHECK(stock.slabs()[0].zLow == -20 && stock.slabs()[0].zHigh == -8 && stock.slabs()[1].zHigh == 0);
    const Result3<double> v = volume(stock);
    CHECK(v.hasValue());
    CHECK_NEAR(*v.value, 48000 - 800 * kPi, 1e-9);
}

void tolerancesProgram()
{
    const Box3 plate{0, 0, -20, 60, 40, 0};
    const Result3<Tolerance3> a = tolerances3(plate);
    CHECK(a.hasValue() && a.value->length == std::ldexp(1.0, -26) && a.value->angle == std::ldexp(1.0, -32) &&
          a.value->parameter == 0);
    const Result3<double> t = tolerance3(plate);
    CHECK(t.hasValue() && *t.value == std::ldexp(1.0, -26));
    const Result3<double> m = minTolerance3(plate);
    CHECK(m.hasValue() && *m.value == std::ldexp(1.0, -30));
    Options3 own;
    own.eps = 1e-6;
    const Result3<Tolerance3> c = tolerances3(plate, own);
    CHECK(c.hasValue() && c.value->length == 1e-6 && c.value->angle == 1e-6 / 64);
    // Below minTolerance3 the caller's eps is raised to it.
    own.eps = std::ldexp(1.0, -40);
    const Result3<Tolerance3> low = tolerances3(plate, own);
    CHECK(low.hasValue() && low.value->length == std::ldexp(1.0, -30));
    // An eps outside [2^-250, 2^250] is refused; a box of one point has no extent.
    own.eps = std::ldexp(1.0, -260);
    const Result3<Tolerance3> bad = tolerances3(plate, own);
    CHECK(bad.status == Status3::InvalidInput && !bad.hasValue());
    const Result3<double> point = tolerance3(Box3{1, 2, 3, 1, 2, 3});
    CHECK(point.status == Status3::Ok && point.hasValue() && *point.value == 0);
    const Result3<double> nan = tolerance3(Box3{std::nan(""), 0, 0, 1, 1, 1});
    CHECK(nan.status == Status3::InvalidInput && nan.reason == Reason3::NonFinite && !nan.hasValue());

    // The helix: box 20 x 20 x 12, half diagonal 15.4, M = 16.
    const Result3<Segment3> helix = arc3(Point3{10, 0, 0}, Point3{10, 0, -12}, Point3{0, 0, 0}, false, 3);
    CHECK(helix.hasValue() && helix.value->kind() == SegmentKind3::Helix);
    const Result3<double> L = length(*helix.value);
    CHECK(L.hasValue());
    CHECK_NEAR(*L.value, std::hypot(60 * kPi, 12.0), 1e-9);
    CHECK(L.tolerance.length == std::ldexp(1.0, -28) && L.tolerance.angle == std::ldexp(1.0, -32));
    // epsT = epsL / L = 1.97e-11, rounded down to a power of two.
    CHECK(L.tolerance.parameter == std::ldexp(1.0, -36));
}

void failureProgram()
{
    const Result3<Segment3> arc = arc3(Point3{10, 0, 0}, Point3{0, 10, 0}, Point3{10, 0, 0}, false);
    CHECK(arc.status == Status3::InvalidInput && arc.reason == Reason3::ZeroRadius && !arc.hasValue());
    const LayeredSolid stock = *extrude(makeRegion(rect(0, 0, 60, 40)), -20, 0).value;
    const Result3<Region> above = sectionAt(stock, 5);
    CHECK(above.status == Status3::Ok && above.hasValue() && above.value->empty());
    // sectionAt at the top is empty too (half-open slabs); sectionBelow at the top is the top face.
    CHECK(sectionAt(stock, 0).value->empty() && sectionBelow(stock, 0).value->size() == 1);
    // The slot: five nested reports (the disc, the plunge's footprint and subtraction, the
    // feed's sweep and subtraction), all Ok, with the slab and the move of each.
    LayeredSolid cutCopy = stock;
    const Path3 path = *makePath3(stock.frame(), {*line3(Point3{10, 20, 5}, Point3{10, 20, -5}).value,
                                                  *line3(Point3{10, 20, -5}, Point3{50, 20, -5}).value})
                            .value;
    Cutter3 cutter;
    cutter.radius = 3;
    cutter.length = 20;
    const Result3<std::size_t> cut = cutStock(cutCopy, path, {true, true}, cutter);
    CHECK(cut.status == Status3::Ok && cut.hasValue() && cut.nested.size() == 5);
    CHECK(cut.totals.status == Status::Ok && cut.tolerance.length == std::ldexp(1.0, -26));
    const std::int64_t slabs[5] = {-1, -1, 1, -1, 1}, ops[5] = {-1, 0, 0, 1, 1};
    for (std::size_t i = 0; i < cut.nested.size() && i < 5; ++i)
        CHECK(cut.nested[i].slab == slabs[i] && cut.nested[i].operation == ops[i] &&
              cut.nested[i].report.status == Status::Ok);
    // The slot lies inside the plate: it removes (40 x 6 + 9 pi) x 5.
    CHECK_NEAR(*volume(cutCopy).value, 48000 - 5 * (40 * 6 + 9 * kPi), 1e-6);
    // A refused batch (a tilted cutter) leaves the stock unchanged bit for bit.
    LayeredSolid refusedCopy = stock;
    Cutter3 tilted = cutter;
    tilted.axis = Vector3{0, 1e-9, 1};
    const Result3<std::size_t> no = cutStock(refusedCopy, path, {true, true}, tilted);
    CHECK(no.status == Status3::Unsupported && no.reason == Reason3::TiltedAxis && !no.hasValue());
    CHECK(refusedCopy == stock);
    const Result3<Region> nan = sectionAt(stock, std::nan(""));
    CHECK(nan.status == Status3::InvalidInput && !nan.hasValue());
    // The reason texts: 26 values, each with its own text.
    std::map<std::string, int> texts;
    for (int r = 0; r <= static_cast<int>(Reason3::CutterBelowTolerance); ++r)
        ++texts[reasonText(static_cast<Reason3>(r))];
    CHECK(texts.size() == 26 && static_cast<int>(Reason3::CutterBelowTolerance) == 25);
    CHECK(std::string(statusText(Status3::NumericFailure)) == "NumericFailure");
}

// ---- The chapter and this file agree.

std::string readFile(const std::string& name)
{
    std::ifstream in(name, std::ios::binary);
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

std::string trimmed(const std::string& line)
{
    const std::size_t a = line.find_first_not_of(" \t\r");
    if (a == std::string::npos)
        return std::string();
    const std::size_t b = line.find_last_not_of(" \t\r");
    return line.substr(a, b - a + 1);
}

std::vector<std::string> normalisedLines(const std::string& text)
{
    std::vector<std::string> out;
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        const std::string t = trimmed(line);
        if (!t.empty())
            out.push_back(t);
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

enum class Kind { Program, Header, Output, Bad };

struct Listing {
    Kind kind = Kind::Program;
    std::string id;                  // the label of a program, the file of a header, the program of an output
    std::vector<std::string> lines;  // normalised
    std::size_t texLine = 0;         // the line of \begin{lstlisting}, from 1
};

std::vector<Listing> parseListings(const std::string& tex)
{
    std::vector<std::string> raw;
    std::istringstream in(tex);
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        raw.push_back(line);
    }
    std::vector<Listing> out;
    const std::string begin = "\\begin{lstlisting}", end = "\\end{lstlisting}";
    const std::string header = "% listing: header ", output = "% listing: output ";
    for (std::size_t i = 0; i < raw.size(); ++i) {
        if (raw[i].compare(0, begin.size(), begin) != 0)
            continue;
        Listing l;
        l.texLine = i + 1;
        const std::string marker = i > 0 ? trimmed(raw[i - 1]) : std::string();
        const std::string options = raw[i].substr(begin.size());
        if (marker.compare(0, header.size(), header) == 0) {
            l.kind = Kind::Header;
            l.id = trimmed(marker.substr(header.size()));
        } else if (marker.compare(0, output.size(), output) == 0) {
            l.kind = options.find("language=console") != std::string::npos ? Kind::Output : Kind::Bad;
            l.id = trimmed(marker.substr(output.size()));
        } else {
            l.kind = options.find("language=") != std::string::npos ? Kind::Bad : Kind::Program;
            const std::size_t lab = options.find("label={");
            if (lab != std::string::npos) {
                const std::size_t close = options.find('}', lab);
                l.id = options.substr(lab + 7, close - lab - 7);
            }
        }
        std::string body;
        std::size_t j = i + 1;
        for (; j < raw.size() && raw[j].find(end) == std::string::npos; ++j)
            body += raw[j] + "\n";
        l.lines = normalisedLines(body);
        out.push_back(l);
        i = j;
    }
    return out;
}

// Runs program with stdout redirected to a temporary file and returns what it printed. No CHECK
// may run here: check.h prints.
std::string captureStdout(const std::function<int()>& program, int& status)
{
    std::fflush(stdout);
#ifdef _WIN32
    const int fd = _dup(_fileno(stdout));
    std::FILE* t = std::tmpfile();
    if (fd < 0 || t == nullptr) {
        status = -1;
        return std::string();
    }
    _dup2(_fileno(t), _fileno(stdout));
    status = program();
    std::fflush(stdout);
    _dup2(fd, _fileno(stdout));
    _close(fd);
#else
    const int fd = dup(fileno(stdout));
    std::FILE* t = std::tmpfile();
    if (fd < 0 || t == nullptr) {
        status = -1;
        return std::string();
    }
    dup2(fileno(t), fileno(stdout));
    status = program();
    std::fflush(stdout);
    dup2(fd, fileno(stdout));
    close(fd);
#endif
    std::rewind(t);
    std::string text;
    char buffer[4096];
    std::size_t n = 0;
    while ((n = std::fread(buffer, 1, sizeof buffer, t)) > 0)
        text.append(buffer, n);
    std::fclose(t);
    return text;
}

void checkChapter(const std::string& texFile, const std::string& selfFile,
                  const std::map<std::string, std::function<int()>>& programs, std::size_t wantPrograms,
                  std::size_t wantHeaders, std::size_t wantOutputs)
{
    const std::string root = test::sourceDir();
    const std::string tex = readFile(root + "/docs/manual/chapters/" + texFile);
    const std::vector<std::string> self = normalisedLines(readFile(root + "/" + selfFile));
    CHECK_MSG(!self.empty(), "cannot read " + selfFile);
    CHECK_MSG(!tex.empty(), "cannot read docs/manual/chapters/" + texFile);
    if (tex.empty()) {
        // The chapter is part of the repository, so this fails; the programs still run.
        for (const auto& program : programs) {
            int status = 0;
            captureStdout(program.second, status);
            CHECK_MSG(status == 0, "program " + program.first + " returned " + std::to_string(status));
        }
        return;
    }
    std::size_t nPrograms = 0, nHeaders = 0, nOutputs = 0;
    for (const Listing& l : parseListings(tex)) {
        const std::string where = texFile + ":" + std::to_string(l.texLine);
        const std::string first = l.lines.empty() ? std::string() : l.lines[0];
        switch (l.kind) {
        case Kind::Program:
            ++nPrograms;
            CHECK_MSG(contains(self, l.lines), "listing at " + where + " is not in " + selfFile + ": " + first);
            break;
        case Kind::Header: {
            ++nHeaders;
            const std::vector<std::string> header = normalisedLines(readFile(root + "/include/" + l.id));
            CHECK_MSG(!header.empty(), "header excerpt at " + where + ": cannot read include/" + l.id);
            CHECK_MSG(contains(header, l.lines), "header excerpt at " + where + " is not in include/" + l.id + ": " + first);
            break;
        }
        case Kind::Output: {
            ++nOutputs;
            const auto program = programs.find(l.id);
            CHECK_MSG(program != programs.end(), "output at " + where + ": no program " + l.id);
            if (program == programs.end())
                break;
            int status = 0;
            const std::string printed = captureStdout(program->second, status);
            CHECK_MSG(status == 0, "program " + l.id + " returned " + std::to_string(status));
            const std::vector<std::string> got = normalisedLines(printed);
            CHECK_MSG(got == l.lines, "output at " + where + " differs from what " + l.id + " prints:\n" + printed);
            break;
        }
        case Kind::Bad:
            CHECK_MSG(false, "listing at " + where + " is of no checked kind (a console block needs a marker; no shell)");
            break;
        }
    }
    std::printf("manual %s: %zu programs, %zu header excerpts, %zu outputs, each checked\n", texFile.c_str(),
                nPrograms, nHeaders, nOutputs);
    CHECK(nPrograms == wantPrograms);
    CHECK(nHeaders == wantHeaders);
    CHECK(nOutputs == wantOutputs);
}

// The 3D consumer of chapter 2 (section "The 3D Headers") is the program that
// cmake/InstallTest.cmake writes as main3d.cpp; config_install and config_subdirectory build and
// run it. Its listing must appear there line for line, and the printed line shown after it is
// the line those tests require.
void checkConsumerListing()
{
    const std::string root = test::sourceDir();
    const std::string tex = readFile(root + "/docs/manual/chapters/ch02-building.tex");
    const std::vector<std::string> install = normalisedLines(readFile(root + "/cmake/InstallTest.cmake"));
    CHECK_MSG(!tex.empty() && !install.empty(), "cannot read ch02-building.tex or cmake/InstallTest.cmake");
    std::size_t found = 0;
    for (const Listing& l : parseListings(tex)) {
        if (l.kind != Kind::Program || !contains(l.lines, {"#include <camclip/camclip3d.h>"}))
            continue;
        ++found;
        CHECK_MSG(contains(install, l.lines),
                  "the 3D consumer at ch02-building.tex:" + std::to_string(l.texLine) +
                      " is not the main3d.cpp of cmake/InstallTest.cmake");
    }
    CHECK(found == 1);
}

} // namespace

int main(int argc, char** argv)
{
    test::parseArgs(argc, argv, 1, 1);
    firstProgram();
    tolerancesProgram();
    failureProgram();
    const std::map<std::string, std::function<int()>> programs = {
        {"lst:ch13-first", lst_ch13_first::run},
        {"lst:ch13-tolerances", lst_ch13_tolerances::run},
        {"lst:ch13-failure", lst_ch13_failure::run},
    };
    checkChapter("ch13-3d-overview.tex", "tests/unit/t_manual3d_overview.cpp", programs, 3, 4, 3);
    checkConsumerListing();
    return test::finish();
}
