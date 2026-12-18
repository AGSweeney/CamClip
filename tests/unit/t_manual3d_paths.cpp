// CamClip 1.1. SPDX-License-Identifier: MIT
//
// The listings of the manual's chapter "3D Paths: Lines, Arcs, and Helices"
// (docs/manual/chapters/ch15-3d-paths.tex) compile, run, and print what the manual shows.
//
// Each lstlisting of the chapter is one of three kinds, set by the LaTeX comment on the line
// before \begin{lstlisting}:
//
//   no marker                        a program or a fragment: its lines appear in this file,
//                                    consecutive (blank lines and indentation aside), inside
//                                    code that this test compiles and runs
//   % listing: header <file>         a signature block of include/<file>, its lines consecutive
//                                    there but for whole comment lines of the header
//   % listing: output <id>           the printed output of program <id>, compared line for line
//
// Every program of the chapter is pasted below between "#define main run" and "#undef main" in
// a namespace of its own. Its headers are included at the top of this file first, so the
// #include lines inside the namespace do nothing.

#include <camclip/camclip3d.h>
using namespace camclip;

#include <cmath>
#include <cstdio>
#include <functional>
#include <fstream>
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

// ---- Example 15.1: a helix split at a level.
namespace lst_ch15_helix_split {
#define main run
#include <camclip/camclip3d.h>
#include <cstdio>
using namespace camclip;

int main()
{
    // Radius 10 about +z, from (10, 0, 0), three whole turns counter-clockwise
    // (sweep 6 pi), rise -12. The planar ends are equal: the turns are explicit.
    Result3<Segment3> h = arc3({10, 0, 0}, {10, 0, -12}, {0, 0, 0}, false, 3);
    if (!h.hasValue()) return 1;
    std::printf("helix: turns %d, length %.10g\n", h.value->turns(),
                *length(*h.value).value);

    Result3<std::pair<Segment3, Segment3>> parts = splitAtLevel(*h.value, -6.0);
    if (!parts.hasValue()) return 1;
    const Segment3& a = parts.value->first;
    const Segment3& b = parts.value->second;
    const Point3 p = a.end();
    const double eps = parts.tolerance.length;
    std::printf("split point: z = %.17g, shared bit for bit: %s\n", p.z,
                p == b.start() ? "yes" : "no");
    std::printf("within epsL/4 of (-10, 0, -6): %s\n",
                distance(p, Point3{-10, 0, -6}) <= eps / 4 ? "yes" : "no");
    std::printf("pieces: turns %d and %d, lengths %.10g and %.10g\n", a.turns(),
                b.turns(), *length(a).value, *length(b).value);

    Result3<Segment3> joined = join(a, b);
    std::printf("join(pieces) == helix: %s\n",
                joined.hasValue() && *joined.value == *h.value ? "yes" : "no");
    std::printf("reversed(reversed(helix)) == helix: %s\n",
                reversed(reversed(*h.value)) == *h.value ? "yes" : "no");

    Result3<std::pair<Segment3, Segment3>> top = splitAtLevel(*h.value, 0.0);
    std::printf("split at 0: %s, %s\n", statusText(top.status),
                reasonText(top.reason));
    return 0;
}
#undef main
} // namespace lst_ch15_helix_split

// ---- Example 15.2: turns are explicit.
namespace lst_ch15_turns {
#define main run
#include <camclip/camclip3d.h>
#include <cstdio>
using namespace camclip;

int main()
{
    const Point3 s{10, 0, 0}, c{0, 0, 0};
    // Equal ends and no turn: a segment of zero length, refused.
    Result3<Segment3> none = arc3(s, s, c, false, 0);
    std::printf("equal ends, turns 0: %s, %s\n", statusText(none.status),
                reasonText(none.reason));
    // Equal ends and one turn: a full circle.
    Result3<Segment3> full = arc3(s, s, c, false, 1);
    if (!full.hasValue()) return 1;
    std::printf("equal ends, turns 1: kind %d, length %.10g\n",
                static_cast<int>(full.value->kind()), *length(*full.value).value);
    // Equal planar ends with a rise and no turn: a line along the axis.
    Result3<Segment3> down = arc3(s, {10, 0, -5}, c, false, 0);
    if (!down.hasValue()) return 1;
    std::printf("equal planar ends, rise -5, turns 0: kind %d\n",
                static_cast<int>(down.value->kind()));
    // An end 0.001 off the radius: the segment is made and the mismatch reported.
    double mismatch = 0;
    Result3<Segment3> off = arc3(s, {0, 10.001, 0}, c, false, 0, Axis3::Z, Tag(),
                                 &mismatch);
    std::printf("end off the radius: %s, mismatch %.6g\n", statusText(off.status),
                mismatch);
    if (mismatch > 1e-4)                       // your limit: the decision is yours
        std::printf("refused by your program\n");
    return 0;
}
#undef main
} // namespace lst_ch15_turns

// ---- Example 15.3: a path from program moves.
namespace lst_ch15_moves {
#define main run
#include <camclip/camclip3d.h>
#include <cmath>
#include <cstdio>
#include <vector>
using namespace camclip;

int main()
{
    // From (0, 0, 5): G0 X4; G1 Z-4; G3 X4 Y0 I0 J0 P1; G1 Z5 (I and J absolute).
    const Point3 start{0, 0, 5}, top{4, 0, 5}, bottom{4, 0, -4};
    std::vector<Result3<Segment3>> made = {
        line3(start, top),                           // G0: a segment, never a cut
        line3(top, bottom),                          // G1: the plunge
        arc3(bottom, bottom, {0, 0, -4}, false, 1),  // G3 P1, equal ends: k = P
        line3(bottom, top)};                         // G1: the retract
    std::vector<Segment3> segs;
    for (const Result3<Segment3>& m : made) {
        if (!m.hasValue()) return 1;
        segs.push_back(*m.value);
    }
    Result3<Path3> path = makePath3(Frame3(), segs);
    if (!path.hasValue()) return 1;
    for (std::size_t i = 0; i < segs.size(); ++i)
        std::printf("segment %zu: kind %d, turns %d\n", i,
                    static_cast<int>(segs[i].kind()), segs[i].turns());
    std::printf("length %.10g\n", *length(*path.value).value);

    // The plunge ends one ulp above the start of the arc: a gap, never bridged.
    segs[1] = *line3(top, {4, 0, std::nextafter(-4.0, 0.0)}).value;
    Result3<Path3> gap = makePath3(Frame3(), segs);
    std::printf("gap: %s, %s, segment %lld\n", statusText(gap.status),
                reasonText(gap.reason), static_cast<long long>(gap.segment));
    return 0;
}
#undef main
} // namespace lst_ch15_moves

// ---- Example 15.4: contacts of a helix with four planes.
namespace lst_ch15_contacts {
#define main run
#include <camclip/camclip3d.h>
#include <cstdio>
using namespace camclip;

int main()
{
    Result3<Segment3> h = arc3({10, 0, 0}, {10, 0, -12}, {0, 0, 0}, false, 3);
    if (!h.hasValue()) return 1;
    const char* name[] = {"Crossing", "Tangent", "Coincident"};
    const Plane3 planes[] = {
        {{0, 0, -6}, {0, 0, 1}},      // z = -6: perpendicular to the axis
        {{0, 0, 0}, {0, 1, 0}},       // y = 0: through the axis
        {{10, 0, 0}, {1, 0, 0}},      // x = 10: tangent to the cylinder
        {{0, 0, -6}, {0.2, 0, 1}}};   // oblique
    for (const Plane3& plane : planes) {
        Result3<std::vector<Contact3>> c = intersect(*h.value, plane);
        if (!c.hasValue()) {          // UnresolvedContact: [tLow, tHigh] may hold one
            std::printf("%s, %s, t in [%.9f, %.9f]\n", statusText(c.status),
                        reasonText(c.reason), c.tLow, c.tHigh);
            continue;
        }
        const double epsT = c.tolerance.parameter;
        std::printf("%s: %zu contacts\n", statusText(c.status), c.value->size());
        for (const Contact3& k : *c.value)
            std::printf("  %s t = %.9f, bracket below epsT/4: %s\n",
                        name[static_cast<int>(k.kind)], k.t,
                        k.tHigh - k.tLow <= epsT / 4 ? "yes" : "no");
    }
    return 0;
}
#undef main
} // namespace lst_ch15_contacts

// ---- Example 15.5: a planar slot in a tilted frame and back.
namespace lst_ch15_lift {
#define main run
#include <camclip/camclip3d.h>
#include <cstdio>
using namespace camclip;

int main()
{
    // The slot of chapter 5: two lines and two half circles, 40 by 10.
    Path slot;
    slot.moveTo({0, 0}).lineTo({40, 0}).bulgeTo({40, 10}, 1.0).lineTo({0, 10})
        .bulgeTo({0, 0}, 1.0).close();
    // The setup frame of example 14.1: origin (100, 0, 50), x axis along (1, 1, 0).
    Result3<Frame3> frame = makeFrame({100, 0, 50}, {0, 0, 1}, {1, 1, 0});
    if (!frame.hasValue()) return 1;
    Result3<Path3> lifted = liftPath(slot, *frame.value, -3.0);
    if (!lifted.hasValue()) return 1;
    std::printf("liftPath: %s, %zu segments, closed: %s\n", statusText(lifted.status),
                lifted.value->size(), lifted.value->closed() ? "yes" : "no");

    Result3<Path> back = planarPath(*lifted.value, *frame.value, -3.0);
    bool same = back.hasValue() && back.value->closed &&
                back.value->v.size() == slot.v.size();
    for (std::size_t i = 0; same && i < slot.v.size(); ++i) {
        const Vertex& v = back.value->v[i];
        same = v.p.x == slot.v[i].p.x && v.p.y == slot.v[i].p.y &&
               v.bulge == slot.v[i].bulge;
    }
    std::printf("planarPath: the slot bit for bit: %s\n", same ? "yes" : "no");
    std::printf("lengths: planar %.10g, lifted %.10g\n", length(slot),
                *length(*lifted.value).value);

    Result3<Path> above = planarPath(*lifted.value, *frame.value, -2.9);
    std::printf("planarPath at -2.9: %s, %s\n", statusText(above.status),
                reasonText(above.reason));
    return 0;
}
#undef main
} // namespace lst_ch15_lift

// ---- Example 15.6: tessellation for a back-plot.
namespace lst_ch15_tessellate {
#define main run
#include <camclip/camclip3d.h>
#include <cstdio>
using namespace camclip;

int main()
{
    Result3<Segment3> h = arc3({10, 0, 0}, {10, 0, -12}, {0, 0, 0}, false, 3);
    if (!h.hasValue()) return 1;
    for (double deviation : {0.01, 0.001}) {
        Result3<std::vector<Point3>> pts = tessellate(*h.value, deviation);
        if (!pts.hasValue()) return 1;
        std::printf("deviation %g: %zu points\n", deviation, pts.value->size());
    }
    Result3<double> t = parameterAt(*h.value, 50.0);   // 50 mm along the helix
    if (!t.hasValue()) return 1;
    std::printf("parameterAt(50) = %.9f\n", *t.value);
    Result3<Segment3> middle = trim(*h.value, 0.25, 0.75);
    if (!middle.hasValue()) return 1;
    std::printf("trim(0.25, 0.75): kind %d, turns %d, length %.10g\n",
                static_cast<int>(middle.value->kind()), middle.value->turns(),
                *length(*middle.value).value);
    return 0;
}
#undef main
} // namespace lst_ch15_tessellate

namespace {

// ---- The fragment of section "Contacts with a Plane": a world plane brought into the frame of
// a path. It runs here on the path of example 15.3 moved into a tilted frame.
std::size_t projectedContacts(const Path3& path, const Plane3& worldPlane)
{
    // A plane given in world coordinates, brought into the frame of the path.
    Result3<Plane3> local = project(path.frame(), worldPlane);
    if (!local.hasValue()) return 0;   // the status and the reason say why
    Result3<std::vector<Contact3>> hits = intersect(path, *local.value);
    return hits.hasValue() ? hits.value->size() : 0;
}

void fragments()
{
    // The path of example 15.3 in a frame at (100, 0, 50) tilted 45 degrees about x. The world
    // plane through the lifted local point (0, 0, -1) with the lifted local z axis as its normal
    // is the local plane z = -1: the plunge and the retract cross it once each, the full circle
    // at z = -4 does not, and the rapid at z = 5 does not.
    const Result3<Frame3> f = makeFrame({100, 0, 50}, {0, -1, 1}, {1, 0, 0});
    CHECK(f.hasValue());
    const Point3 top{4, 0, 5}, bottom{4, 0, -4};
    std::vector<Segment3> segs = {*line3({0, 0, 5}, top).value, *line3(top, bottom).value,
                                  *arc3(bottom, bottom, {0, 0, -4}, false, 1).value,
                                  *line3(bottom, top).value};
    const Result3<Path3> p = makePath3(*f.value, segs);
    CHECK(p.hasValue());
    const Result3<Point3> q = lift(*f.value, Point3{0, 0, -1});
    CHECK(q.hasValue());
    CHECK(projectedContacts(*p.value, Plane3{*q.value, f.value->zAxis()}) == 2);

    // Figure fig:ch15-tessellate: one turn of radius 10 and rise -4 at the deviation 0.5 has
    // ceil(2 pi / D) = 10 chords, D = sqrt(8 (0.5 - E) / 10) (1 - 2^-40) = 0.632..., 11 points.
    const Result3<Segment3> turn = arc3({10, 0, 0}, {10, 0, -4}, {0, 0, 0}, false, 1);
    CHECK(turn.hasValue() && turn.value->kind() == SegmentKind3::Helix);
    const Result3<std::vector<Point3>> chords = tessellate(*turn.value, 0.5);
    CHECK(chords.hasValue() && chords.value->size() == 11);
    const double D = std::sqrt(8 * 0.5 / 10);
    CHECK(std::ceil(2 * 3.14159265358979323846 / D) == 10);
    // The sagitta of a chord of a tenth of a turn: 10 (1 - cos(pi / 10)) = 0.489 < 0.5.
    CHECK(10 * (1 - std::cos(3.14159265358979323846 / 10)) < 0.5);

    // Figure fig:ch15-split-join and the text of section "Split, Trim, Join, and Reverse": the
    // turning angles of the pieces at -6 are 3 pi - e and 3 pi + e: beta1 = pi - e, beta2 =
    // pi + e, and the carry is 1, so k = 1 + 1 + 1 = 3 (join gives it back: example 15.1).
    const Result3<Segment3> h = arc3({10, 0, 0}, {10, 0, -12}, {0, 0, 0}, false, 3);
    CHECK(h.hasValue());
    const auto parts = splitAtLevel(*h.value, -6.0);
    CHECK(parts.hasValue());
    const Result3<HelixForm3> f1 = helixForm(parts.value->first), f2 = helixForm(parts.value->second);
    CHECK(f1.hasValue() && f2.hasValue());
    CHECK(f1.value->sweep < 3 * 3.14159265358979323846 + 1e-9 && f2.value->sweep > 3 * 3.14159265358979323846 - 1e-9);
    CHECK(parts.value->first.end().y > 0);   // beta1 = pi - e: the point lies just past y = 0
    // Figure fig:ch15-segment: the arc of radius 10 with its end at radius 10.5 at 60 degrees:
    // the mismatch is 0.5 and the exact curve ends at (5, 8.660...) on the ray through E.
    double mm = 0;
    const double c60 = 0.5, s60 = std::sqrt(3.0) / 2;
    const Result3<Segment3> arc = arc3({10, 0, 0}, {10.5 * c60, 10.5 * s60, 0}, {0, 0, 0}, false, 0, Axis3::Z,
                                       Tag(), &mm);
    CHECK(arc.hasValue() && arc.value->kind() == SegmentKind3::Arc);
    CHECK_NEAR(mm, 0.5, 1e-12);
    const Result3<Point3> e = pointAt(*arc.value, 1.0);
    CHECK(e.hasValue() && distance(*e.value, Point3{5, 10 * s60, 0}) < 1e-12);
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
    std::size_t texLine = 0;           // the line of \begin{lstlisting}, from 1
};

std::string trimmed(const std::string& s)
{
    const std::size_t a = s.find_first_not_of(" \t\r");
    if (a == std::string::npos)
        return std::string();
    return s.substr(a, s.find_last_not_of(" \t\r") - a + 1);
}

std::vector<Listing> parseListings(const std::string& tex)
{
    std::vector<std::string> raw;
    {
        std::istringstream in(tex);
        std::string line;
        while (std::getline(in, line))
            raw.push_back(line);
    }
    std::vector<Listing> out;
    for (std::size_t i = 0; i < raw.size(); ++i) {
        const std::string head = trimmed(raw[i]);
        if (head.rfind("\\begin{lstlisting}", 0) != 0)
            continue;
        Listing l;
        l.texLine = i + 1;
        const std::string marker = i > 0 ? trimmed(raw[i - 1]) : std::string();
        const bool console = head.find("language=console") != std::string::npos;
        const bool otherLanguage = head.find("language=") != std::string::npos && !console;
        const std::string hdr = "% listing: header ", outp = "% listing: output ";
        if (marker.rfind(hdr, 0) == 0) {
            l.kind = console || otherLanguage ? Kind::Bad : Kind::Header;
            l.id = trimmed(marker.substr(hdr.size()));
        } else if (marker.rfind(outp, 0) == 0) {
            l.kind = console ? Kind::Output : Kind::Bad;
            l.id = trimmed(marker.substr(outp.size()));
        } else {
            l.kind = console || otherLanguage ? Kind::Bad : Kind::Program;
        }
        std::string body;
        std::size_t j = i + 1;
        for (; j < raw.size() && trimmed(raw[j]).rfind("\\end{lstlisting}", 0) != 0; ++j)
            body += raw[j] + "\n";
        l.lines = normalisedLines(body);
        out.push_back(l);
        i = j;
    }
    return out;
}

// Runs program with stdout captured; returns its output and its return value. No CHECK runs
// while stdout is redirected, because check.h prints.
std::string captureStdout(const std::function<int()>& program, int& rc)
{
#ifdef _WIN32
    const auto dupFd = _dup;
    const auto dup2Fd = _dup2;
    const auto filenoOf = [](FILE* f) { return _fileno(f); };
    const auto closeFd = _close;
#else
    const auto dupFd = dup;
    const auto dup2Fd = dup2;
    const auto filenoOf = [](FILE* f) { return fileno(f); };
    const auto closeFd = close;
#endif
    std::fflush(stdout);
    const int saved = dupFd(filenoOf(stdout));
    FILE* t = std::tmpfile();
    if (saved < 0 || t == nullptr) {
        rc = -1;
        if (t)
            std::fclose(t);
        if (saved >= 0)
            closeFd(saved);
        return std::string();
    }
    dup2Fd(filenoOf(t), filenoOf(stdout));
    rc = program();
    std::fflush(stdout);
    dup2Fd(saved, filenoOf(stdout));
    closeFd(saved);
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
    const std::string root = test::sourceDir();
    const std::string tex = readFile(root + "/docs/manual/chapters/" + texFile);
    const std::string self = readFile(root + "/tests/unit/" + selfFile);
    CHECK_MSG(!tex.empty(), "docs/manual/chapters/" + texFile + " is not readable");
    CHECK(!self.empty());
    if (tex.empty()) {
        // A tree without the manual: still run every program and show what it prints, so that
        // its output on this platform can be compared with the chapter by hand.
        for (const auto& p : programs) {
            int rc = 0;
            const std::string printed = captureStdout(p.second, rc);
            std::printf("printed by %s (returned %d):\n", p.first.c_str(), rc);
            for (const std::string& s : normalisedLines(printed))
                std::printf("  | %s\n", s.c_str());
        }
        return;
    }
    const std::vector<std::string> mine = normalisedLines(self);
    std::map<std::string, std::vector<std::string>> headerLines;
    std::size_t nProg = 0, nHead = 0, nOut = 0;
    for (const Listing& l : parseListings(tex)) {
        const std::string where = texFile + ":" + std::to_string(l.texLine);
        const std::string first = l.lines.empty() ? std::string() : l.lines[0];
        switch (l.kind) {
        case Kind::Program:
            ++nProg;
            CHECK_MSG(contains(mine, l.lines), "listing at " + where + " is not in " + selfFile + ": " + first);
            break;
        case Kind::Header: {
            ++nHead;
            auto it = headerLines.find(l.id);
            if (it == headerLines.end())
                it = headerLines.emplace(l.id, normalisedLines(readFile(root + "/include/" + l.id))).first;
            CHECK_MSG(!it->second.empty(), "header " + l.id + " of the listing at " + where + " is not readable");
            CHECK_MSG(containsSignatures(it->second, l.lines), "header excerpt at " + where + " is not in include/" + l.id +
                                                         ": " + first);
            break;
        }
        case Kind::Output: {
            ++nOut;
            const auto p = programs.find(l.id);
            CHECK_MSG(p != programs.end(), "output at " + where + " names no program: " + l.id);
            if (p == programs.end())
                break;
            int rc = 0;
            const std::string printed = captureStdout(p->second, rc);
            CHECK_MSG(rc == 0, "program " + l.id + " returned " + std::to_string(rc));
            const std::vector<std::string> got = normalisedLines(printed);
            CHECK_MSG(got == l.lines, "the output of " + l.id + " differs from the listing at " + where);
            if (got != l.lines) {
                std::printf("printed by %s:\n", l.id.c_str());
                for (const std::string& s : got)
                    std::printf("  | %s\n", s.c_str());
            }
            break;
        }
        case Kind::Bad:
            CHECK_MSG(false, "listing at " + where + " is of no allowed kind (a console or shell listing "
                             "without its marker, or a marker on the wrong language): " + first);
            break;
        }
    }
    std::printf("manual %s: %zu programs, %zu header excerpts, %zu outputs, each checked\n", texFile.c_str(), nProg,
                nHead, nOut);
    CHECK(nProg == wantPrograms);
    CHECK(nHead == wantHeaders);
    CHECK(nOut == wantOutputs);
}

} // namespace

int main(int argc, char** argv)
{
    test::parseArgs(argc, argv, 1, 1);
    fragments();
    const std::map<std::string, std::function<int()>> programs = {
        {"lst:ch15-helix-split", lst_ch15_helix_split::run},
        {"lst:ch15-turns", lst_ch15_turns::run},
        {"lst:ch15-moves", lst_ch15_moves::run},
        {"lst:ch15-contacts", lst_ch15_contacts::run},
        {"lst:ch15-lift", lst_ch15_lift::run},
        {"lst:ch15-tessellate", lst_ch15_tessellate::run}};
    checkChapter("ch15-3d-paths.tex", "t_manual3d_paths.cpp", programs, 7, 20, 6);
    return test::finish();
}
