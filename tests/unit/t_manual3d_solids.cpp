// CamClip 1.1. SPDX-License-Identifier: MIT
//
// The listings of the manual chapter "Layered Solids" (docs/manual/chapters/ch16-3d-solids.tex)
// compile, run and print what the manual shows.
//
// Every lstlisting of the chapter is one of three kinds, set by the LaTeX comment on the line
// before its \begin{lstlisting}:
//
//   no marker                     a program or a fragment: its lines appear in this file, line
//                                 for line (blank lines and indentation aside), in code that is
//                                 compiled and run here;
//   % listing: header <file>      a signature block of include/<file>: its lines appear there,
//                                 in order, with only whole comment lines of the header between;
//   % listing: output <id>        the printed output of program <id>: the program runs here with
//                                 stdout captured, and its lines must equal the block's.
//
// A program of the chapter is pasted between "#define main run" and "#undef main" inside a
// namespace of its own. Its headers are included at the top of this file first, so the include
// lines inside the namespace change nothing. The test also checks the geometry that the
// chapter's figures draw.

#include <camclip/camclip3d.h>
using namespace camclip;

#include <cmath>
#include <cstdint>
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

// ---- Example 16.1 (lst:ch16-build).
namespace lst_ch16_build {
#define main run
#include <camclip/camclip3d.h>
#include <cmath>
#include <cstdio>
using namespace camclip;

int main()
{
    const Region sq = makeRegion(rect(0, 0, 1, 1));   // the unit square

    // [0, 2) and [1, 3) overlap: refused.
    Result3<LayeredSolid> bad =
        makeLayeredSolid(Frame3(), {{0, 2, sq}, {1, 3, sq}});
    std::printf("overlap: %s, '%s', slab %d\n", statusText(bad.status),
                reasonText(bad.reason), static_cast<int>(bad.slab));

    // [0, 2) and [2, 3) touch and hold equal regions: one slab.
    Result3<LayeredSolid> one =
        makeLayeredSolid(Frame3(), {{0, 2, sq}, {2, 3, sq}});
    if (!one.hasValue()) return 1;
    std::printf("touching: %zu slab, [%.17g, %.17g)\n", one.value->size(),
                one.value->bottom(), one.value->top());

    // The second slab starts one ulp above 2: two slabs and a gap.
    const double next = std::nextafter(2.0, 3.0);
    Result3<LayeredSolid> two =
        makeLayeredSolid(Frame3(), {{0, 2, sq}, {next, 3, sq}});
    if (!two.hasValue()) return 1;
    std::printf("one ulp apart: %zu slabs, gap %.17g\n", two.value->size(),
                next - 2.0);

    // extrude keeps the region bit for bit; an empty region gives an empty solid.
    Result3<LayeredSolid> prism = extrude(sq, 0, 3);
    Result3<LayeredSolid> none = extrude(Region(), 0, 3);
    if (!prism.hasValue() || !none.hasValue()) return 1;
    std::printf("extrude: %zu slab, region equal: %s\n", prism.value->size(),
                equalRegions(prism.value->slabs()[0].region, sq) ? "yes" : "no");
    std::printf("extrude of an empty region: %s, %zu slabs\n",
                statusText(none.status), none.value->size());
    return 0;
}
#undef main
} // namespace lst_ch16_build

// ---- Example 16.2 (lst:ch16-separated).
namespace lst_ch16_separated {
#define main run
#include <camclip/camclip3d.h>
#include <cstdio>
using namespace camclip;

int main()
{
    const Region square = makeRegion(rect(-5, -5, 5, 5));
    Result3<LayeredSolid> made = extrude(square, 0, 3);
    if (!made.hasValue()) return 1;
    LayeredSolid solid = *made.value;
    // Remove all material over [1, 2): the slabs [0, 1) and [2, 3) stay.
    const Region all = makeRegion(rect(-10, -10, 10, 10));
    if (!removePrism(solid, all, 1, 2).hasValue()) return 1;
    for (const Slab3& s : solid.slabs())
        std::printf("slab [%.17g, %.17g): area %.17g\n", s.zLow, s.zHigh,
                    s.region.area());

    Result3<Region> at = sectionAt(solid, 1.5);
    Result3<Region> above = materialAbove(solid, 1.5);
    Result3<Region> air = airAbove(solid, 1.5, makeRegion(rect(-20, -20, 20, 20)));
    if (!at.hasValue() || !above.hasValue() || !air.hasValue()) return 1;
    std::printf("sectionAt(1.5): area %.17g\n", at.value->area());
    std::printf("materialAbove(1.5): area %.17g, equal to the square: %s\n",
                above.value->area(),
                equalRegions(*above.value, square) ? "yes" : "no");
    std::printf("airAbove(1.5): area %.17g, %zu contours\n", air.value->area(),
                air.value->size());

    const double levels[2] = {1, 3};
    for (double z : levels) {
        Result3<Region> a = sectionAt(solid, z);
        Result3<Region> b = sectionBelow(solid, z);
        if (!a.hasValue() || !b.hasValue()) return 1;
        std::printf("z = %.17g: sectionAt %.17g, sectionBelow %.17g\n", z,
                    a.value->area(), b.value->area());
    }
    Result3<double> v = volume(solid);
    if (!v.hasValue()) return 1;
    std::printf("volume %.17g, tolerance %.17g\n", *v.value, v.tolerance.length);
    return 0;
}
#undef main
} // namespace lst_ch16_separated

// ---- Example 16.3 (lst:ch16-booleans).
namespace lst_ch16_booleans {
#define main run
#include <camclip/camclip3d.h>
#include <cstdio>
using namespace camclip;

namespace {
void show(const char* name, const Result3<LayeredSolid>& r)
{
    if (!r.hasValue()) {
        std::printf("%s: %s, '%s'\n", name, statusText(r.status),
                    reasonText(r.reason));
        return;
    }
    std::printf("%s: slabs %zu, volume %.17g\n", name, r.value->size(),
                *volume(*r.value).value);
    for (const Slab3& s : r.value->slabs())
        std::printf("  [%.17g, %.17g) area %.17g, contours %zu\n", s.zLow, s.zHigh,
                    s.region.area(), s.region.size());
}
} // namespace

int main()
{
    Result3<LayeredSolid> a = extrude(makeRegion(rect(0, 0, 10, 10)), 0, 10);
    Result3<LayeredSolid> b = extrude(makeRegion(rect(5, 5, 15, 15)), 5, 15);
    Result3<LayeredSolid> c = extrude(makeRegion(rect(10, 0, 20, 10)), 0, 10);
    Result3<Frame3> f =
        makeFrame(Point3{100, 0, 50}, Vector3{0, 0, 1}, Vector3{1, 1, 0});
    if (!a.hasValue() || !b.hasValue() || !c.hasValue() || !f.hasValue()) return 1;
    Result3<LayeredSolid> d =
        extrude(makeRegion(rect(0, 0, 10, 10)), 0, 10, *f.value);
    if (!d.hasValue()) return 1;

    show("unite(A, B)", unite(*a.value, *b.value));
    show("intersect(A, B)", intersect(*a.value, *b.value));
    show("subtract(A, B)", subtract(*a.value, *b.value));
    show("exclusiveOr(A, B)", exclusiveOr(*a.value, *b.value));
    show("intersect(A, C)", intersect(*a.value, *c.value));   // a shared face
    show("unite(A, C)", unite(*a.value, *c.value));
    show("unite(A, D)", unite(*a.value, *d.value));           // another frame
    return 0;
}
#undef main
} // namespace lst_ch16_booleans

// ---- Example 16.4 (lst:ch16-apply).
namespace lst_ch16_apply {
#define main run
#include <camclip/camclip3d.h>
#include <cstdio>
using namespace camclip;

int main()
{
    Result3<LayeredSolid> a = extrude(makeRegion(rect(0, 0, 10, 10)), 0, 10);
    Result3<LayeredSolid> b = extrude(makeRegion(rect(5, 5, 15, 15)), 5, 15);
    if (!a.hasValue() || !b.hasValue()) return 1;
    LayeredSolid solid = *a.value;
    const LayeredSolid copy = solid;

    Limits3 limits;
    limits.slabs = 2;   // the union needs 3 slabs
    Result3<std::size_t> r =
        applyBoolean(solid, BoolOp::Union, *b.value, Options3(), limits);
    std::printf("slabs = 2: %s, slab %d, reason '%s', planar reports %zu\n",
                statusText(r.status), static_cast<int>(r.slab), reasonText(r.reason),
                r.nested.size());
    std::printf("  solid unchanged: %s\n", solid == copy ? "yes" : "no");

    limits.slabs = 3;
    r = applyBoolean(solid, BoolOp::Union, *b.value, Options3(), limits);
    if (!r.hasValue()) return 1;
    std::printf("slabs = 3: %s, value %zu, volume %.17g\n", statusText(r.status),
                *r.value, *volume(solid).value);
    std::printf("  solid unchanged: %s\n", solid == copy ? "yes" : "no");
    return 0;
}
#undef main
} // namespace lst_ch16_apply

namespace {

// ---- The listing helpers (as in t_readme).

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

// A header excerpt of the manual is a signature block: its lines appear in the header in order,
// consecutively except for whole comment lines of the header between them, which the manual
// leaves to its text.
bool containsSignatures(const std::vector<std::string>& hay, const std::vector<std::string>& needle)
{
    if (needle.empty())
        return false;
    for (std::size_t i = 0; i < hay.size(); ++i) {
        if (hay[i] != needle[0])
            continue;
        std::size_t j = 1, k = i + 1;
        while (j < needle.size() && k < hay.size()) {
            if (hay[k] == needle[j]) {
                ++j;
                ++k;
            } else if (hay[k].compare(0, 2, "//") == 0) {
                ++k;
            } else {
                break;
            }
        }
        if (j == needle.size())
            return true;
    }
    return false;
}

enum class Kind { Program, Header, Output, Bad };

struct Listing {
    Kind kind = Kind::Program;
    std::string id;                    // the header file or the program id
    std::vector<std::string> lines;    // normalised
    std::size_t texLine = 0;           // of the \begin{lstlisting}
};

// Every lstlisting of a chapter, with the kind its marker sets.
std::vector<Listing> parseListings(const std::string& tex)
{
    std::vector<std::string> raw;
    {
        std::istringstream in(tex);
        std::string line;
        while (std::getline(in, line))
            raw.push_back(line);
    }
    const std::string begin = "\\begin{lstlisting}", end = "\\end{lstlisting}";
    const std::string header = "% listing: header ", output = "% listing: output ";
    std::vector<Listing> out;
    for (std::size_t i = 0; i < raw.size(); ++i) {
        const std::string t = trimmed(raw[i]);
        if (t.compare(0, begin.size(), begin) != 0)
            continue;
        Listing l;
        l.texLine = i + 1;
        const bool console = t.find("language=console") != std::string::npos;
        const bool shell = t.find("language=shell") != std::string::npos;
        const std::string marker = i > 0 ? trimmed(raw[i - 1]) : std::string();
        if (marker.compare(0, header.size(), header) == 0) {
            l.kind = console || shell ? Kind::Bad : Kind::Header;
            l.id = trimmed(marker.substr(header.size()));
        } else if (marker.compare(0, output.size(), output) == 0) {
            l.kind = console ? Kind::Output : Kind::Bad;
            l.id = trimmed(marker.substr(output.size()));
        } else {
            l.kind = console || shell ? Kind::Bad : Kind::Program;
        }
        std::string body;
        std::size_t k = i + 1;
        for (; k < raw.size() && trimmed(raw[k]).compare(0, end.size(), end) != 0; ++k)
            body += raw[k] + "\n";
        l.lines = normalisedLines(body);
        out.push_back(l);
        i = k;
    }
    return out;
}

// Runs program with stdout captured into the returned text; rc is its return value. No CHECK
// may run while stdout is redirected: check.h prints.
std::string captureStdout(const std::function<int()>& program, int& rc)
{
    std::fflush(stdout);
#ifdef _WIN32
    const int fd = _dup(_fileno(stdout));
#else
    const int fd = dup(fileno(stdout));
#endif
    std::FILE* t = std::tmpfile();
    if (fd < 0 || t == nullptr) {
        rc = -1;
        if (t != nullptr)
            std::fclose(t);
        return std::string();
    }
#ifdef _WIN32
    _dup2(_fileno(t), _fileno(stdout));
#else
    dup2(fileno(t), fileno(stdout));
#endif
    rc = program();
    std::fflush(stdout);
#ifdef _WIN32
    _dup2(fd, _fileno(stdout));
    _close(fd);
#else
    dup2(fd, fileno(stdout));
    close(fd);
#endif
    std::rewind(t);
    std::string text;
    char buf[4096];
    std::size_t n = 0;
    while ((n = std::fread(buf, 1, sizeof buf, t)) > 0)
        text.append(buf, n);
    std::fclose(t);
    return text;
}

std::string at(const std::string& file, const Listing& l)
{
    return file + ":" + std::to_string(l.texLine) + ": " + (l.lines.empty() ? std::string() : l.lines[0]);
}

void checkChapter(const std::string& texFile, const std::string& selfFile,
                  const std::map<std::string, std::function<int()>>& programs, std::size_t wantPrograms,
                  std::size_t wantHeaders, std::size_t wantOutputs)
{
    const std::string root = test::sourceDir();
    const std::string tex = readFile(root + "/docs/manual/chapters/" + texFile);
    const std::string self = readFile(root + "/" + selfFile);
    CHECK_MSG(!tex.empty() && !self.empty(), "cannot read " + texFile + " or " + selfFile);
    const std::vector<std::string> mine = normalisedLines(self);
    std::map<std::string, std::vector<std::string>> headers;
    std::size_t nPrograms = 0, nHeaders = 0, nOutputs = 0;
    for (const Listing& l : parseListings(tex)) {
        switch (l.kind) {
        case Kind::Program:
            ++nPrograms;
            CHECK_MSG(contains(mine, l.lines), "a listing is not in " + selfFile + ": " + at(texFile, l));
            break;
        case Kind::Header: {
            ++nHeaders;
            auto it = headers.find(l.id);
            if (it == headers.end())
                it = headers.emplace(l.id, normalisedLines(readFile(root + "/include/" + l.id))).first;
            CHECK_MSG(!it->second.empty(), "no header include/" + l.id);
            CHECK_MSG(containsSignatures(it->second, l.lines), "a header excerpt is not in include/" + l.id + ": " + at(texFile, l));
            break;
        }
        case Kind::Output: {
            ++nOutputs;
            const auto p = programs.find(l.id);
            CHECK_MSG(p != programs.end(), "no program '" + l.id + "' for " + at(texFile, l));
            if (p == programs.end())
                break;
            int rc = 0;
            const std::string printed = captureStdout(p->second, rc);
            CHECK_MSG(rc == 0, "program '" + l.id + "' returned " + std::to_string(rc));
            const std::vector<std::string> got = normalisedLines(printed);
            const bool same = got == l.lines;
            std::string diff;
            for (std::size_t i = 0; !same && i < std::max(got.size(), l.lines.size()); ++i) {
                const std::string g = i < got.size() ? got[i] : "(none)";
                const std::string w = i < l.lines.size() ? l.lines[i] : "(none)";
                if (g != w) {
                    diff = "line " + std::to_string(i + 1) + ": printed '" + g + "', manual '" + w + "'";
                    break;
                }
            }
            CHECK_MSG(same, "output of '" + l.id + "' differs from " + at(texFile, l) + ": " + diff);
            break;
        }
        case Kind::Bad:
            CHECK_MSG(false, "a listing of no known kind (shell, or console without a marker): " + at(texFile, l));
            break;
        }
    }
    std::printf("manual %s: %zu programs, %zu header excerpts, %zu outputs, each checked\n", texFile.c_str(),
                nPrograms, nHeaders, nOutputs);
    CHECK_MSG(nPrograms == wantPrograms, "programs: " + std::to_string(nPrograms));
    CHECK_MSG(nHeaders == wantHeaders, "header excerpts: " + std::to_string(nHeaders));
    CHECK_MSG(nOutputs == wantOutputs, "outputs: " + std::to_string(nOutputs));
}

// ---- The geometry of the figures.

// fig:ch16-halfopen: the plate of example 13.1, 60 x 40 over [-20, 0), with a round pocket of radius 10
// about (30, 20) over [-8, 0).
void halfOpenFigure()
{
    const Region plate = makeRegion(rect(0, 0, 60, 40));
    Result3<LayeredSolid> s = extrude(plate, -20, 0);
    CHECK(s.hasValue());
    if (!s.hasValue())
        return;
    LayeredSolid stock = *s.value;
    CHECK(removePrism(stock, makeRegion(circle(Point{30, 20}, 10)), -8, 0).hasValue());
    CHECK(stock.size() == 2);
    if (stock.size() != 2)
        return;
    CHECK(stock.slabs()[0].zLow == -20 && stock.slabs()[0].zHigh == -8 && stock.slabs()[1].zHigh == 0);
    CHECK(equalRegions(stock.slabs()[0].region, plate));
    const Region& holed = stock.slabs()[1].region;
    const double pi = 3.14159265358979323846;
    CHECK(holed.size() == 2);
    CHECK_NEAR(holed.area(), 2400.0 - 100.0 * pi, 1e-9);
    CHECK(equalRegions(*sectionAt(stock, -8).value, holed));      // the floor: the slab above
    CHECK(equalRegions(*sectionBelow(stock, -8).value, plate));   // the material of the floor
    CHECK(sectionAt(stock, 0).value->empty());                    // the top: no slab
    CHECK(equalRegions(*sectionBelow(stock, 0).value, holed));    // the top face
    CHECK_NEAR(*volume(stock).value, 48000.0 - 800.0 * pi, 1e-8);
}

// fig:ch16-separated and fig:ch16-refinement: the hole of the air is the square, and the levels.
void separatedFigure()
{
    Result3<LayeredSolid> s = extrude(makeRegion(rect(-5, -5, 5, 5)), 0, 3);
    CHECK(s.hasValue());
    if (!s.hasValue())
        return;
    LayeredSolid solid = *s.value;
    CHECK(removePrism(solid, makeRegion(rect(-10, -10, 10, 10)), 1, 2).hasValue());
    const Result3<Region> air = airAbove(solid, 1.5, makeRegion(rect(-20, -20, 20, 20)));
    CHECK(air.hasValue() && air.value->size() == 2 && air.value->area() == 1500.0);
    if (air.hasValue() && air.value->size() == 2)
        CHECK((*air.value)[1].isHole() && area((*air.value)[1].path) == -100.0);
}

// fig:ch16-materialabove-rounds: 40 distinct regions above a level are united in 2 rounds, and
// the result is their union.
void roundsFigure()
{
    std::vector<Slab3> slabs;
    for (int i = 0; i < 40; ++i) {
        Slab3 s;
        s.zLow = i;
        s.zHigh = i + 1;
        s.region = makeRegion(rect(0, 0, 41 - i, 1 + i));   // a staircase: no two equal
        slabs.push_back(s);
    }
    Result3<LayeredSolid> stair = makeLayeredSolid(Frame3(), slabs);
    CHECK(stair.hasValue() && stair.value->size() == 40);
    if (!stair.hasValue())
        return;
    const Result3<Region> m = materialAbove(*stair.value, 0);
    CHECK(m.hasValue());
    if (!m.hasValue())
        return;
    // 16 + 16 + 8 regions in round 1 (three planar unions), the three results in round 2.
    CHECK(m.nested.size() == 4);
    for (std::size_t k = 0; k < m.nested.size(); ++k)
        CHECK(m.nested[k].slab == -1 && m.nested[k].operation == static_cast<std::int64_t>(k));
    // The union of the staircase: sum over the columns x in [j, j + 1) of the tallest step.
    double area = 0;
    for (int j = 0; j < 41; ++j) {
        int h = 0;
        for (int i = 0; i < 40; ++i)
            if (j < 41 - i && 1 + i > h)
                h = 1 + i;
        area += h;
    }
    CHECK(m.value->area() == area);
}

} // namespace

int main(int argc, char** argv)
{
    test::parseArgs(argc, argv, 1, 1);
    halfOpenFigure();
    separatedFigure();
    roundsFigure();
    const std::map<std::string, std::function<int()>> programs = {
        {"build", lst_ch16_build::run},
        {"separated", lst_ch16_separated::run},
        {"booleans", lst_ch16_booleans::run},
        {"apply", lst_ch16_apply::run},
    };
    checkChapter("ch16-3d-solids.tex", "tests/unit/t_manual3d_solids.cpp", programs, 4, 10, 4);
    return test::finish();
}
