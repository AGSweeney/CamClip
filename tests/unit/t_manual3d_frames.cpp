// CamClip 1.1. SPDX-License-Identifier: MIT
//
// The listings of the manual chapter "Frames, Transforms, and 3D Primitives"
// (docs/manual/chapters/ch14-3d-frames.tex) compile, run and print what the chapter shows.
//
// The test reads the chapter and sorts each lstlisting by the LaTeX comment on the line before it:
//   no marker                    a program or a fragment: its lines (blank lines and the
//                                indentation aside) appear in this file, consecutively, in code
//                                that is compiled and run here;
//   % listing: header <file>     a signature block of include/<file>: its lines appear there in order,
//                                consecutively but for whole comment lines of the header;
//   % listing: output <id>       the printed output of the program with label lst:<id>, which runs
//                                here with stdout captured and must print exactly those lines.
// Any other listing fails. A worked example is pasted below between "#define main run" and
// "#undef main" inside a namespace of its own; its headers are included first, so the includes
// inside the namespace change nothing.

#include <camclip/camclip3d.h>
#include <cmath>
#include <cstdio>

#include <fstream>
#include <functional>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#ifdef _WIN32
#include <io.h>
#else
#include <unistd.h>
#endif

#include "check.h"
#include "gen.h"

// ---- Listing lst:ch14-lift, a tilted setup frame.
namespace lst_ch14_lift {
#define main run
#include <camclip/camclip3d.h>
#include <cmath>
#include <cstdio>
using namespace camclip;

// A setup frame at (100, 0, 50) whose x axis points along (1, 1, 0).
int main()
{
    Result3<Frame3> f = makeFrame({100, 0, 50}, {0, 0, 1}, {1, 1, 0});
    if (f.status != Status3::Ok) return 1;
    const Vector3 x = f.value->xAxis();
    std::printf("x axis    (%.17g, %.17g, %.17g)\n", x.x, x.y, x.z);

    const Point3 q{10, 0, -2};
    Result3<Point3> w = lift(*f.value, q);                  // local to world
    if (w.status != Status3::Ok) return 1;
    const Point3 W = *w.value;
    std::printf("lift      (%.17g, %.17g, %.17g)\n", W.x, W.y, W.z);
    std::printf("tolerance %.17g\n", w.tolerance.length);
    Result3<Point3> back = project(*f.value, W);            // world to local
    if (back.status != Status3::Ok) return 1;
    const Point3 B = *back.value;
    std::printf("project   (%.17g, %.17g, %.17g)\n", B.x, B.y, B.z);

    // V1.1: 36 u D + 2 ulp(X) + 2^-1071, D = |q|, X the largest coordinate W.x.
    const double u = std::ldexp(1.0, -53);
    const double ulpX = std::ldexp(1.0, std::ilogb(W.x) - 52);
    const double bound = 36 * u * norm(q - Point3{}) + 2 * ulpX + std::ldexp(1.0, -1071);
    std::printf("error     %.2g of bound %.2g\n", distance(B, q), bound);
    return 0;
}
#undef main
} // namespace lst_ch14_lift

// ---- Listing lst:ch14-compose, composition order.
namespace lst_ch14_compose {
#define main run
#include <camclip/camclip3d.h>
#include <cmath>
#include <cstdio>
using namespace camclip;

static void show(const char* what, Point3 p)
{
    std::printf("%-10s (%.9f, %.9f, %.9f)\n", what, p.x, p.y, p.z);
}

int main()
{
    const double pi = 3.141592653589793;
    Result3<RigidTransform3> R = rotation3({0, 0, 1}, pi / 2);   // a quarter turn
    Result3<RigidTransform3> T = translation3({10, 0, 0});
    if (R.status != Status3::Ok || T.status != Status3::Ok) return 1;
    Result3<RigidTransform3> RT = compose(*R.value, *T.value);   // T, then R
    Result3<RigidTransform3> TR = compose(*T.value, *R.value);   // R, then T
    if (RT.status != Status3::Ok || TR.status != Status3::Ok) return 1;
    const Point3 p{1, 0, 0};
    Result3<Point3> a = apply(*RT.value, p), b = apply(*TR.value, p);
    if (a.status != Status3::Ok || b.status != Status3::Ok) return 1;
    show("R after T", *a.value);
    show("T after R", *b.value);

    // Back with the inverse, within V2.2: 64 u (|p| + |t|) + 2 ulp(X) + 3 2^-1072.
    Result3<RigidTransform3> inv = inverse(*TR.value);
    if (inv.status != Status3::Ok) return 1;
    Result3<Point3> back = apply(*inv.value, *b.value);
    if (back.status != Status3::Ok) return 1;
    show("back", *back.value);
    const double u = std::ldexp(1.0, -53);
    const double ulpX = std::ldexp(1.0, std::ilogb(b.value->x) - 52);
    const double t = norm(TR.value->translation());                // |p| is 1
    const double bound = 64 * u * (1 + t) + 2 * ulpX + 3 * std::ldexp(1.0, -1072);
    const bool within = distance(*back.value, p) <= bound;
    std::printf("bound %.3g, within: %s\n", bound, within ? "yes" : "no");
    return 0;
}
#undef main
} // namespace lst_ch14_compose

// ---- Listing lst:ch14-exact, refusals and exact decisions.
namespace lst_ch14_exact {
#define main run
#include <camclip/camclip3d.h>
#include <cmath>
#include <cstdio>
using namespace camclip;

int main()
{
    // Three axes with z reversed, and a hint along the normal: both refused.
    Result3<Frame3> a = makeFrame({0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, -1});
    Result3<Frame3> b = makeFrame({0, 0, 0}, {0, 0, 2}, {0, 0, -5});
    std::printf("left:      %s, %s\n", statusText(a.status), reasonText(a.reason));
    std::printf("collinear: %s, %s\n", statusText(b.status), reasonText(b.reason));

    // The plane x + y + z = 0. Its normal is not a unit vector.
    const Plane3 p{{0, 0, 0}, {1, 1, 1}};
    Result3<int> s1 = sideOf(p, {1, -1, 0});
    Result3<int> s2 = sideOf(p, {0.1, 0.2, -0.3});       // the doubles
    Result3<double> d2 = signedDistance(p, {0.1, 0.2, -0.3});
    Result3<LineRelation3> l = relation(Line3{{1, -1, 0}, {2, 0, -2}}, p);
    if (s1.status != Status3::Ok || s2.status != Status3::Ok) return 1;
    if (d2.status != Status3::Ok || l.status != Status3::Ok) return 1;
    std::printf("sideOf (1, -1, 0):        %d\n", *s1.value);
    std::printf("sideOf (0.1, 0.2, -0.3):  %d\n", *s2.value);
    std::printf("signed distance:          %.17g\n", *d2.value);
    const bool inPlane = *l.value == LineRelation3::InPlane;
    std::printf("line:                     %s\n", inPlane ? "InPlane" : "other");

    // The plane z = 1, the plane one ulp above it, and the first plane reversed.
    const Plane3 lo{{0, 0, 1}, {0, 0, 1}};
    const Plane3 hi{{5, 7, std::nextafter(1.0, 2.0)}, {0, 0, 3}};
    const Plane3 flip{{5, 7, 1}, {0, 0, -3}};
    Result3<PlaneRelation3> r1 = relation(lo, hi), r2 = relation(lo, flip);
    if (r1.status != Status3::Ok || r2.status != Status3::Ok) return 1;
    const bool par = *r1.value == PlaneRelation3::Parallel;
    const bool opp = *r2.value == PlaneRelation3::CoincidentOpposite;
    std::printf("one ulp apart: %s\n", par ? "Parallel" : "other");
    std::printf("reversed:      %s\n", opp ? "CoincidentOpposite" : "other");
    return 0;
}
#undef main
} // namespace lst_ch14_exact

namespace {

using namespace camclip;

// ---- The fragments of the chapter, each run here with checks of what its comments say.

void frameEquality()
{
    Result3<Frame3> f1 = makeFrame({100, 0, 50}, {0, 0, 1}, {1, 0, 0});
    Result3<Frame3> f2 = makeFrame({100, 0, 50}, {0, 0, 2}, {3, 0, 0});
    bool same = *f1.value == *f2.value;          // true: the same derived axes
    const double x1 = std::nextafter(100.0, 200.0);      // one ulp above 100
    Result3<Frame3> f3 = makeFrame({x1, 0, 50}, {0, 0, 1}, {1, 0, 0});
    bool moved = *f1.value == *f3.value;         // false: the origins are one ulp apart
    CHECK(f1.status == Status3::Ok && f2.status == Status3::Ok && f3.status == Status3::Ok);
    CHECK(same);
    CHECK(!moved);
    CHECK(x1 > 100.0 && std::nextafter(x1, 0.0) == 100.0);
}

void matrixDeviation()
{
    const double m[9] = {0, -1, 0, 1, 0, 0, 0, 0, 1};    // a quarter turn about z
    double dev = -1;
    Result3<RigidTransform3> t = rigidTransform3(m, {5, 0, 0}, &dev);   // Ok, dev 0
    const double s[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1.001};  // a scale in z: not rigid
    Result3<RigidTransform3> bad = rigidTransform3(s, {}, &dev);  // dev near 0.002
    CHECK(t.status == Status3::Ok);
    double dev0 = -1;                       // the first call alone: an exact rotation, deviation 0
    CHECK(rigidTransform3(m, {5, 0, 0}, &dev0).status == Status3::Ok && dev0 == 0.0);
    CHECK(bad.status == Status3::InvalidInput && bad.reason == Reason3::NotOrthonormal && !bad.hasValue());
    CHECK(std::fabs(dev - 0.002001) < 1e-12);
    // The quarter turn takes (1, 0, 0) to (0, 1, 0), then adds (5, 0, 0): exact for this matrix.
    const Result3<Point3> q = apply(*t.value, Point3{1, 0, 0});
    CHECK(q.status == Status3::Ok && *q.value == (Point3{5, 1, 0}));
}

// ---- Statements of the chapter's text that the listings do not print.
void chapterStatements()
{
    // Lift and project: the frame of listing lst:ch14-lift.
    const Result3<Frame3> f = makeFrame({100, 0, 50}, {0, 0, 1}, {1, 1, 0});
    CHECK(f.status == Status3::Ok);
    const Frame3& frame = *f.value;
    // y = z x x, and the reported tolerance is 2^-26 with the angle 2^-32.
    CHECK(frame.yAxis() == (Vector3{-frame.xAxis().y, frame.xAxis().x, 0.0}));
    const Result3<Point3> w = lift(frame, Point3{10, 0, -2});
    CHECK(w.status == Status3::Ok && w.tolerance.length == std::ldexp(1.0, -26));
    CHECK(w.tolerance.angle == std::ldexp(1.0, -32) && w.tolerance.parameter == 0.0);
    // apply(toWorld(), q) is lift(q) bit for bit, and toLocal() is inverse(toWorld()) bit for bit.
    const Result3<Point3> viaT = apply(frame.toWorld(), Point3{10, 0, -2});
    CHECK(viaT.status == Status3::Ok && *viaT.value == *w.value);
    const Result3<RigidTransform3> toL = frame.toLocal();
    const Result3<RigidTransform3> inv = inverse(frame.toWorld());
    CHECK(toL.status == Status3::Ok && inv.status == Status3::Ok && *toL.value == *inv.value);
    // A vector only rotates: the origin does not enter.
    const Result3<Vector3> v = lift(frame, Vector3{10, 0, -2});
    const Result3<Frame3> atZero = makeFrame({0, 0, 0}, {0, 0, 1}, {1, 1, 0});
    CHECK(v.status == Status3::Ok && atZero.status == Status3::Ok);
    const Result3<Point3> p0 = lift(*atZero.value, Point3{10, 0, -2});
    CHECK(p0.status == Status3::Ok && *p0.value - Point3{} == *v.value);

    // toLocal of a frame at (2^250, 2^250, 2^250) whose x axis is (1, 1, 0)/sqrt 2: OutsideDomain.
    const double big = std::ldexp(1.0, 250);
    const Result3<Frame3> farFrame = makeFrame({big, big, big}, {0, 0, 1}, {1, 1, 0});
    CHECK(farFrame.status == Status3::Ok);
    const Result3<RigidTransform3> farLocal = farFrame.value->toLocal();
    CHECK(farLocal.status == Status3::InvalidInput && farLocal.reason == Reason3::OutsideDomain);

    // Three axes: the caller's y decides only the acceptance; the stored y is z x x.
    const Result3<Frame3> three = makeFrame({0, 0, 0}, {2, 0, 0}, {0, 7, 0}, {0, 0, 3});
    CHECK(three.status == Status3::Ok && *three.value == Frame3());
    const Result3<Frame3> skew = makeFrame({0, 0, 0}, {1, 0, 0}, {1e-6, 1, 0}, {0, 0, 1});
    CHECK(skew.status == Status3::InvalidInput && skew.reason == Reason3::NotOrthonormal);
    const Result3<Frame3> flat = makeFrame({0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1, 1, 0});
    CHECK(flat.status == Status3::InvalidInput && flat.reason == Reason3::CollinearAxes);
    // The refusals of makeFrame.
    const Result3<Frame3> zero = makeFrame({0, 0, 0}, {0, 0, 0}, {1, 0, 0});
    CHECK(zero.status == Status3::InvalidInput && zero.reason == Reason3::ZeroVector);
    const Result3<Frame3> nanHint = makeFrame({0, 0, 0}, {0, 0, 1}, {std::nan(""), 0, 0});
    CHECK(nanHint.status == Status3::InvalidInput && nanHint.reason == Reason3::NonFinite);
    const Result3<Frame3> out = makeFrame({std::nextafter(big, 2 * big), 0, 0}, {0, 0, 1}, {1, 0, 0});
    CHECK(out.status == Status3::InvalidInput && out.reason == Reason3::OutsideDomain);

    // The doubles 0.1, 0.2 and -0.3 sum to 2^-54 exactly.
    CHECK((0.1 + 0.2) - 0.3 == std::ldexp(1.0, -54));
    // handedness allows a zero vector; parallel refuses it.
    const Result3<int> h0 = handedness({1, 0, 0}, {0, 0, 0}, {0, 0, 1});
    CHECK(h0.status == Status3::Ok && *h0.value == 0 && h0.tolerance.length == 0.0);
    const Result3<bool> pz = parallel({0, 0, 0}, {1, 0, 0});
    CHECK(pz.status == Status3::InvalidInput && pz.reason == Reason3::ZeroVector);
    // A line that misses a plane is Ok, Missing; a zero-length line off the plane is Parallel.
    const Plane3 floor{{0, 0, 0}, {0, 0, 1}};
    const Result3<LineRelation3> miss = relation(Line3{{0, 0, 1}, {1, 0, 2}}, floor);
    CHECK(miss.status == Status3::Ok && *miss.value == LineRelation3::Missing);
    const Result3<LineRelation3> dot1 = relation(Line3{{0, 0, 1}, {0, 0, 1}}, floor);
    CHECK(dot1.status == Status3::Ok && *dot1.value == LineRelation3::Parallel);
    const Result3<LineRelation3> touch = relation(Line3{{0, 0, 0}, {1, 0, 2}}, floor);
    CHECK(touch.status == Status3::Ok && *touch.value == LineRelation3::Crossing);
    // The five plane relations of the figure.
    const Plane3 a{{0, 0, 1}, {0, 0, 1}};
    const Result3<PlaneRelation3> cross45 = relation(a, Plane3{{1, 0, 1}, {-1, 0, 1}});
    const Result3<PlaneRelation3> anti = relation(a, Plane3{{0, 0, 0.5}, {0, 0, -1}});
    const Result3<PlaneRelation3> coin = relation(a, Plane3{{3, 4, 1}, {0, 0, 3}});
    CHECK(cross45.status == Status3::Ok && *cross45.value == PlaneRelation3::Crossing);
    CHECK(anti.status == Status3::Ok && *anti.value == PlaneRelation3::AntiParallel);
    CHECK(coin.status == Status3::Ok && *coin.value == PlaneRelation3::Coincident);
    // bounds3 of no points is Ok and empty; a box of one point has the tolerance 0.
    const Result3<Box3> none = bounds3(std::vector<Point3>());
    CHECK(none.status == Status3::Ok && none.value->empty());
    const Result3<double> onePoint = tolerance3(Box3{1, 2, 3, 1, 2, 3});
    CHECK(onePoint.status == Status3::Ok && *onePoint.value == 0.0);
    // norm of a vector beyond the squares' range, exact for a power of two.
    CHECK(norm(Vector3{0, std::ldexp(1.0, 1000), 0}) == std::ldexp(1.0, 1000));
    CHECK(norm(Vector3{3e-320, 4e-320, 0}) > 0.0);
    // rigidTransform3: a reflection, a singular matrix, NaN deviation for a NaN.
    const double refl[9] = {1, 0, 0, 0, 1, 0, 0, 0, -1};
    const double sing[9] = {1, 0, 0, 0, 1, 0, 0, 0, 0};
    const double nanm[9] = {1, 0, 0, 0, 1, 0, 0, 0, std::nan("")};
    double dev = 0.0;
    CHECK(rigidTransform3(refl, {}, &dev).reason == Reason3::LeftHanded && dev == 0.0);
    CHECK(rigidTransform3(sing, {}, &dev).reason == Reason3::CollinearAxes && dev == 1.0);
    CHECK(rigidTransform3(nanm, {}, &dev).reason == Reason3::NonFinite && std::isnan(dev));
}

// ---- The listings of the chapter against this file, the headers and the programs' output.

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

struct Listing {
    std::string kind;      // "program", "header" or "output"
    std::string id;        // the header file, the program of an output, or the program's label
    std::string options;   // the [..] argument of \begin{lstlisting}
    std::vector<std::string> lines;   // normalised
    int texLine = 0;
};

bool startsWith(const std::string& s, const std::string& prefix)
{
    return s.compare(0, prefix.size(), prefix) == 0;
}

std::vector<Listing> parseListings(const std::string& tex)
{
    std::vector<std::string> raw;
    std::istringstream in(tex);
    std::string line;
    while (std::getline(in, line))
        raw.push_back(line);
    std::vector<Listing> out;
    const std::string begin = "\\begin{lstlisting}", end = "\\end{lstlisting}";
    for (std::size_t i = 0; i < raw.size(); ++i) {
        const std::string t = trimmed(raw[i]);
        if (!startsWith(t, begin))
            continue;
        Listing l;
        l.texLine = static_cast<int>(i) + 1;
        l.options = t.substr(begin.size());
        const std::string marker = i > 0 ? trimmed(raw[i - 1]) : std::string();
        if (startsWith(marker, "% listing: header ")) {
            l.kind = "header";
            l.id = trimmed(marker.substr(18));
        } else if (startsWith(marker, "% listing: output ")) {
            l.kind = "output";
            l.id = trimmed(marker.substr(18));
        } else {
            l.kind = "program";
            const std::size_t lab = l.options.find("label={lst:");
            if (lab != std::string::npos)
                l.id = l.options.substr(lab + 11, l.options.find('}', lab) - lab - 11);
        }
        std::size_t j = i + 1;
        std::string body;
        while (j < raw.size() && !startsWith(trimmed(raw[j]), end))
            body += raw[j++] + "\n";
        l.lines = normalisedLines(body);
        out.push_back(l);
        i = j;
    }
    return out;
}

struct Captured {
    bool ok = false;
    int rc = -1;
    std::string text;
};

// Runs a program with stdout redirected to a temporary file. Nothing may print in between.
Captured captureStdout(const std::function<int()>& program)
{
    Captured c;
    std::fflush(stdout);
    // std::tmpfile can fail where its directory is not writable (the root of a Windows drive): a
    // file in the working directory (the build tree under CTest) is used then, and removed.
    const char* spare = "t_manual3d_frames.capture";
    std::FILE* t = std::tmpfile();
    const bool named = t == nullptr;
    if (named)
        t = std::fopen(spare, "w+b");
    if (!t)
        return c;
#ifdef _WIN32
    const int fd = _dup(_fileno(stdout));
    if (fd < 0 || _dup2(_fileno(t), _fileno(stdout)) != 0) {
        std::fclose(t);
        return c;
    }
#else
    const int fd = dup(fileno(stdout));
    if (fd < 0 || dup2(fileno(t), fileno(stdout)) < 0) {
        std::fclose(t);
        return c;
    }
#endif
    c.rc = program();
    std::fflush(stdout);
#ifdef _WIN32
    _dup2(fd, _fileno(stdout));
    _close(fd);
#else
    dup2(fd, fileno(stdout));
    close(fd);
#endif
    std::rewind(t);
    char buf[4096];
    std::size_t n = 0;
    while ((n = std::fread(buf, 1, sizeof buf, t)) > 0)
        c.text.append(buf, n);
    std::fclose(t);
    if (named)
        std::remove(spare);
    c.ok = true;
    return c;
}

void checkChapter(const std::string& texFile, const std::string& selfFile,
                  const std::map<std::string, std::function<int()>>& programs, std::size_t wantPrograms,
                  std::size_t wantHeaders, std::size_t wantOutputs)
{
    const std::string dir = std::string(test::sourceDir());
    const std::string tex = readFile(dir + "/docs/manual/chapters/" + texFile);
    const std::string self = readFile(dir + "/" + selfFile);
    CHECK(!tex.empty() && !self.empty());
    const std::vector<std::string> mine = normalisedLines(self);
    std::size_t nPrograms = 0, nHeaders = 0, nOutputs = 0;
    std::map<std::string, int> outputsOf;
    for (const Listing& l : parseListings(tex)) {
        const std::string where = texFile + ":" + std::to_string(l.texLine) + ": ";
        const std::string first = l.lines.empty() ? std::string() : l.lines[0];
        if (l.kind == "program") {
            ++nPrograms;
            CHECK_MSG(l.options.find("language=") == std::string::npos,
                      where + "a listing without a marker must be C++: " + l.options);
            CHECK_MSG(contains(mine, l.lines), where + "listing not in " + selfFile + ": " + first);
            if (!l.id.empty())
                CHECK_MSG(programs.count(l.id) == 1, where + "no program runs listing lst:" + l.id);
        } else if (l.kind == "header") {
            ++nHeaders;
            const std::vector<std::string> header = normalisedLines(readFile(dir + "/include/" + l.id));
            CHECK_MSG(!header.empty(), where + "no header include/" + l.id);
            CHECK_MSG(containsSignatures(header, l.lines), where + "excerpt not in include/" + l.id + ": " + first);
        } else {
            ++nOutputs;
            CHECK_MSG(l.options.find("language=console") != std::string::npos,
                      where + "an output must be language=console");
            const auto it = programs.find(l.id);
            CHECK_MSG(it != programs.end(), where + "no program " + l.id);
            if (it == programs.end())
                continue;
            ++outputsOf[l.id];
            const Captured c = captureStdout(it->second);
            CHECK_MSG(c.ok, where + "stdout could not be captured");
            CHECK_MSG(c.rc == 0, where + "program " + l.id + " returned " + std::to_string(c.rc));
            const std::vector<std::string> got = normalisedLines(c.text);
            CHECK_MSG(got == l.lines, where + "the output of " + l.id + " differs from the chapter:\n" + c.text);
        }
    }
    for (const auto& p : programs)
        CHECK_MSG(outputsOf[p.first] == 1, "program " + p.first + " has no single output block in " + texFile);
    std::printf("manual %s: %zu programs, %zu header excerpts, %zu outputs, each checked\n", texFile.c_str(),
                nPrograms, nHeaders, nOutputs);
    CHECK(nPrograms == wantPrograms);
    CHECK(nHeaders == wantHeaders);
    CHECK(nOutputs == wantOutputs);
}

} // namespace

int main(int argc, char** argv)
{
    camclip::test::parseArgs(argc, argv, 1, 1);
    frameEquality();
    matrixDeviation();
    chapterStatements();
    const std::map<std::string, std::function<int()>> programs = {
        {"ch14-lift", lst_ch14_lift::run},
        {"ch14-compose", lst_ch14_compose::run},
        {"ch14-exact", lst_ch14_exact::run},
    };
    checkChapter("ch14-3d-frames.tex", "tests/unit/t_manual3d_frames.cpp", programs, 5, 9, 3);
    return camclip::test::finish();
}
