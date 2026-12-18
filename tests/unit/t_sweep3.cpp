// CamClip 1.1. SPDX-License-Identifier: MIT
//
// Constant-depth cutter sweeps and stock updates (camclip/sweep3.h; docs/geometry3d.md V20 to
// V23).
//
//   V20.1 the cutter: radius and length finite, positive, inside the domain; axis finite and not
//         zero (InvalidInput); a profile other than a flat end and an axis other than +z
//         Unsupported
//   V20.2 cutting moves: lines at one level, arcs about z (any turns) and plunges accepted;
//         ramps, helices with rise and arcs about x or y Unsupported (NotConstantLevel) with the
//         segment and operation index; non-cutting moves of any kind accepted and not swept
//   V20.3 a refused batch (a ramp first, in the middle or last) leaves the stock unchanged bit
//         for bit
//   V20.4 frames, flag counts, the top level and the grown box (of a move and of a standing
//         cutter) against the domain; valid empty batches; reason texts
//   V20.5 the lower end of the domain: removal, cutStock and removePrism at scales 2^-250 to
//         2^-196 (automatic tolerances below 2^-250) accepted, with the closed forms of V21 and
//         V22.4 there
//   V20.6 the reported tolerance: that of the stock and the grown moves, raised to the largest
//         eps a nested operation used (a footprint box across 2^20), never below a nested eps
//   V20.7 a cutter radius at most twice the reported tolerance: Ok with CutterBelowTolerance;
//         one a double above it: not flagged
//   V21.1 a straight move of length L: footprint area pi r^2 + 2 r L
//   V21.2 a full circle of centreline radius R: 4 pi R r (R > r), pi (R + r)^2 (R <= r); a
//         quarter arc of R >= 2 r: pi r^2 + pi R r
//   V21.3 a stationary cutter and a plunge: pi r^2
//   V21.4 the removal volume is the footprint over [low, top), top the smallest double not
//         below the exact zmax + length; its volume against area times thickness
//   V21.5 the planar centreline of an arc within 4 E of the exact curve (E the V6 evaluation bound);
//         a centreline collapsed to its chord or a point within 2 R + E < 7 E (Hausdorff) and
//         within the reported eps
//   V22.1 stock updates: membership exact farther than 9 m eps from the exact footprints and the
//         stock curves (m cutting moves)
//   V22.2 every boundary point of a cut slab within 9 m eps of a stock curve or a footprint
//   V22.3 levels outside every cut keep their regions bit for bit
//   V22.4 closed forms: partial overlap in XY and in Z, no contact, repeated cuts, stationary
//         cuts, a plunge, a full circle, non-cutting moves
//   V23.1 an injected failure in the footprint of any move publishes nothing, names the move and
//         keeps its report; an injected Repaired gives the result with status Repaired; an
//         allocation failure leaves the stock unchanged
//   V23.2 a failure in the subtraction names the move and the interval; caps refuse below the
//         count and accept it; every planar report carries its move
//   V23.3 removePrism: the tool-free primitive, its refusals and its transaction
//   V23.4 determinism, and 8 threads at once give the results of one bit for bit

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <map>
#include <new>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "camclip/camclip3d.h"
#include "check.h"
#include "gen.h"
#include "real.h"

// The fault hooks of the stock updates (V23) and the planar centreline (V21.5).
#include "layered/solid3.h"
#include "sweep3/cut3.h"

using namespace camclip;
using camclip::test::DD;
using camclip::test::Rng;

namespace {

constexpr double kU = 0x1p-53;
const double kPi = 3.14159265358979323846;
const double kInf = std::numeric_limits<double>::infinity();
const DD kPiDD(0x1.921fb54442d18p+1, 0x1.1a62633145c07p-53, 0);

// ---- Worst cases with their reproducing input (as t_layered).

std::string g_case;
std::map<std::string, std::pair<double, std::string>> g_worst;

void setCase(const char* section, std::uint64_t seed, long c)
{
    char buf[160];
    std::snprintf(buf, sizeof buf, "%s seed %llu case %ld", section, static_cast<unsigned long long>(seed), c);
    g_case = buf;
    camclip::test::setContext(g_case);
}

bool GW(const char* id, double measured, double bound)
{
    const bool ok = GUARANTEE(id, measured, bound);
    double f = bound > 0.0 ? measured / bound : (measured == 0.0 ? 0.0 : HUGE_VAL);
    if (std::isnan(f))
        f = HUGE_VAL;
    auto it = g_worst.find(id);
    if (it == g_worst.end() || f > it->second.first)
        g_worst[id] = {f, g_case};
    return ok;
}

void printWorst()
{
    for (const auto& kv : g_worst)
        std::printf("WORST %s: %.4f of the bound at %s\n", kv.first.c_str(), kv.second.first, kv.second.second.c_str());
}

double toD(const DD& x) { return static_cast<double>(x); }

// ---- Shapes and builders.

Region rectR(double x0, double y0, double x1, double y1) { return makeRegion(rect(x0, y0, x1, y1)); }
Region discR(double cx, double cy, double r) { return makeRegion(circle(Point{cx, cy}, r)); }

LayeredSolid solidOf(const Result3<LayeredSolid>& r)
{
    CHECK(r.hasValue());
    return r.hasValue() ? *r.value : LayeredSolid();
}

Segment3 seg(const Result3<Segment3>& r)
{
    CHECK(r.hasValue());
    return r.hasValue() ? *r.value : Segment3();
}

Segment3 lineS(Point3 a, Point3 b) { return seg(line3(a, b)); }
Segment3 arcS(Point3 a, Point3 b, Point3 c, bool cw, std::int32_t turns = 0, Axis3 axis = Axis3::Z)
{
    return seg(arc3(a, b, c, cw, turns, axis));
}

Path3 pathOf(const std::vector<Segment3>& s, const Frame3& f = Frame3())
{
    const Result3<Path3> p = makePath3(f, s);
    CHECK(p.hasValue());
    return p.hasValue() ? *p.value : Path3();
}

Cutter3 flat(double r, double h)
{
    Cutter3 c;
    c.radius = r;
    c.length = h;
    return c;
}

template <class T>
bool refusedAs(const Result3<T>& r, Status3 st, Reason3 why)
{
    return !r.hasValue() && r.status == st && r.reason == why;
}

// The smallest double not below the exact a + b, independently of the library: the exact sum
// is s + e (TwoSum); top >= s + e and the double below top is < s + e.
bool isUpwardSum(double a, double b, double top)
{
    const double s = a + b, bb = s - a, e = (a - (s - bb)) + (b - bb);
    // top is s or the next double above s, so top - s is exact.
    const double above = top - s;
    if (!(above >= e))
        return false;
    const double below = std::nextafter(top, -kInf) - s;
    return below < e;
}

// ---- The exact footprint of a move (independent of the library): the points within r of the
// projected exact centreline of section 2.3.

struct RefMove {
    int kind = 0;           // 0 a line, 1 a point (plunge), 2 an arc
    Point a, b;             // line ends; the point; the arc's exact ends (on its circle)
    Point c;                // arc centre
    double R = 0.0;         // arc radius
    double sx = 0.0, sy = 0.0;   // the unit direction toward the start (arc)
    double beta = 0.0;      // the turning angle in [0, 2 pi) (arc)
    int dir = 1;
    bool full = false;      // whole turns: the full circle
    double low = 0.0, high = 0.0;
};

double angleIn(double ux, double uy, double vx, double vy, int dir)
{
    // The angle from u to v turning in dir, in [0, 2 pi).
    double a = std::atan2(ux * vy - uy * vx, ux * vx + uy * vy) * dir;
    if (a < 0.0)
        a += 2.0 * kPi;
    return a;
}

RefMove refOf(const Segment3& s, double length)
{
    RefMove m;
    const Point3 S = s.start(), E = s.end();
    double zmax = S.z;
    m.low = S.z;
    if (s.kind() == SegmentKind3::Line) {
        if (S.z == E.z) {
            m.kind = 0;
            m.a = Point{S.x, S.y};
            m.b = Point{E.x, E.y};
        } else {
            m.kind = 1;
            m.a = Point{S.x, S.y};
            m.low = std::min(S.z, E.z);
            zmax = std::max(S.z, E.z);
        }
    } else {
        m.kind = 2;
        const Point3 c = s.centre(), an = s.anchor();
        m.c = Point{c.x, c.y};
        m.R = toD(camclip::test::ddn::hypot(DD(an.x) - DD(c.x), DD(an.y) - DD(c.y)));
        const double ds = std::hypot(S.x - c.x, S.y - c.y), de = std::hypot(E.x - c.x, E.y - c.y);
        m.sx = (S.x - c.x) / ds;
        m.sy = (S.y - c.y) / ds;
        const double ex = (E.x - c.x) / de, ey = (E.y - c.y) / de;
        m.a = Point{c.x + m.R * m.sx, c.y + m.R * m.sy};
        m.b = Point{c.x + m.R * ex, c.y + m.R * ey};
        m.dir = s.direction();
        m.beta = angleIn(m.sx, m.sy, ex, ey, m.dir);
        m.full = s.turns() >= 1;
    }
    // The top: the exact zmax + length rounded upward.
    const double t = zmax + length, bb = t - zmax, e = (zmax - (t - bb)) + (length - bb);
    m.high = e > 0.0 ? std::nextafter(t, kInf) : t;
    return m;
}

// The distance from p to the projected exact centreline. Doubles: its error is a few u of the
// coordinates, far below the eps of the checks that use it (2^-29 of the work at least).
double centreDistance(const RefMove& m, Point p)
{
    if (m.kind == 1)
        return std::hypot(p.x - m.a.x, p.y - m.a.y);
    if (m.kind == 0) {
        const double dx = m.b.x - m.a.x, dy = m.b.y - m.a.y;
        const double l2 = dx * dx + dy * dy;
        double t = l2 > 0.0 ? ((p.x - m.a.x) * dx + (p.y - m.a.y) * dy) / l2 : 0.0;
        t = std::min(1.0, std::max(0.0, t));
        return std::hypot(p.x - (m.a.x + t * dx), p.y - (m.a.y + t * dy));
    }
    const double vx = p.x - m.c.x, vy = p.y - m.c.y;
    const double d = std::hypot(vx, vy);
    if (d == 0.0)
        return m.R;
    if (m.full || angleIn(m.sx, m.sy, vx / d, vy / d, m.dir) <= m.beta)
        return std::fabs(d - m.R);
    return std::min(std::hypot(p.x - m.a.x, p.y - m.a.y), std::hypot(p.x - m.b.x, p.y - m.b.y));
}

// ---- Bounds.

// Section 4.7: the area of the rho-tube of curves of total length P in C components, plus G11
// of a computed area A with arc terms of total size S.
double areaBound(double rho, double P, double C, double A, double S)
{
    return 2.0 * rho * P + kPi * rho * rho * C + 1e-13 * (std::fabs(A) + S);
}

// The evaluation bound E of V6 for an arc about z at h = 0 with mu_S = 0 (a builder's arc) and
// X the largest coordinate size of the stored points, in its own frame.
double evalBound(double R, double theta, double X)
{
    const double ulpX = X > 0.0 ? std::ldexp(1.0, std::ilogb(X) - 52) : 0.0;
    const double eloc = 256.0 * kU * (R * std::min(std::fabs(theta), 2.0)) + ulpX + 0x1p-1060;
    return (1.0 + 0x1p-40) * eloc + ulpX + 0x1p-1072;
}

double largest(Point3 a, Point3 b, Point3 c)
{
    return std::max({std::fabs(a.x), std::fabs(a.y), std::fabs(b.x), std::fabs(b.y), std::fabs(c.x), std::fabs(c.y)});
}

// The largest eps of the nested reports of a result.
double nestedMost(const Result3Info& r)
{
    double most = 0.0;
    for (const NestedReport& n : r.nested)
        most = std::max(most, n.report.eps);
    return most;
}

// ---- V20: validation.

void t20Validation()
{
    setCase("t20Validation", 0, 0);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const LayeredSolid stock = solidOf(extrude(rectR(0, 0, 10, 10), -5, 0));
    const Path3 one = pathOf({lineS({1, 1, -1}, {9, 1, -1})});
    const std::vector<bool> yes{true};
    long wrong = 0;
    auto cutWith = [&](const Cutter3& c) {
        LayeredSolid s = stock;
        const Result3<std::size_t> r = cutStock(s, one, yes, c);
        wrong += (r.hasValue() || s == stock) ? 0 : 1;
        return r;
    };
    // V20.1 the cutter.
    {
        long w0 = wrong;
        Cutter3 c = flat(1, 2);
        wrong += cutWith(c).hasValue() ? 0 : 1;
        c.radius = nan;
        wrong += refusedAs(cutWith(c), Status3::InvalidInput, Reason3::NonFinite) ? 0 : 1;
        c.radius = kInf;
        wrong += refusedAs(cutWith(c), Status3::InvalidInput, Reason3::NonFinite) ? 0 : 1;
        c.radius = 0;
        wrong += refusedAs(cutWith(c), Status3::InvalidInput, Reason3::BadParameter) ? 0 : 1;
        c.radius = -1;
        wrong += refusedAs(cutWith(c), Status3::InvalidInput, Reason3::BadParameter) ? 0 : 1;
        c.radius = std::nextafter(0x1p250, kInf);
        wrong += refusedAs(cutWith(c), Status3::InvalidInput, Reason3::OutsideDomain) ? 0 : 1;
        c = flat(1, nan);
        wrong += refusedAs(cutWith(c), Status3::InvalidInput, Reason3::NonFinite) ? 0 : 1;
        c = flat(1, 0);
        wrong += refusedAs(cutWith(c), Status3::InvalidInput, Reason3::BadParameter) ? 0 : 1;
        c = flat(1, -2);
        wrong += refusedAs(cutWith(c), Status3::InvalidInput, Reason3::BadParameter) ? 0 : 1;
        c = flat(1, 2);
        c.axis = Vector3{0, 0, 0};
        wrong += refusedAs(cutWith(c), Status3::InvalidInput, Reason3::ZeroVector) ? 0 : 1;
        c.axis = Vector3{0, nan, 1};
        wrong += refusedAs(cutWith(c), Status3::InvalidInput, Reason3::NonFinite) ? 0 : 1;
        c.axis = Vector3{0, 0, -1};
        wrong += refusedAs(cutWith(c), Status3::Unsupported, Reason3::TiltedAxis) ? 0 : 1;
        c.axis = Vector3{0x1p-1074, 0, 1};
        wrong += refusedAs(cutWith(c), Status3::Unsupported, Reason3::TiltedAxis) ? 0 : 1;
        c.axis = Vector3{0, 1, 0};
        wrong += refusedAs(cutWith(c), Status3::Unsupported, Reason3::TiltedAxis) ? 0 : 1;
        c.axis = Vector3{0, 0, 0x1p-1000};   // any positive length along +z
        const Result3<std::size_t> tiny = cutWith(c);
        c.axis = Vector3{0, 0, 7};
        const Result3<std::size_t> seven = cutWith(c);
        wrong += tiny.hasValue() && seven.hasValue() ? 0 : 1;
        for (CutterProfile3 p : {CutterProfile3::BallEnd, CutterProfile3::BullNose, CutterProfile3::Drill}) {
            c = flat(1, 2);
            c.profile = p;
            wrong += refusedAs(cutWith(c), Status3::Unsupported, Reason3::UnsupportedProfile) ? 0 : 1;
            wrong += refusedAs(removal(lineS({0, 0, 0}, {1, 0, 0}), c), Status3::Unsupported, Reason3::UnsupportedProfile) ? 0 : 1;
            wrong += refusedAs(removal(Point3{0, 0, 0}, c), Status3::Unsupported, Reason3::UnsupportedProfile) ? 0 : 1;
        }
        // Numbers are checked before the profile: a ball end of NaN radius is invalid input.
        c = flat(nan, 2);
        c.profile = CutterProfile3::BallEnd;
        wrong += refusedAs(cutWith(c), Status3::InvalidInput, Reason3::NonFinite) ? 0 : 1;
        GW("V20.1 the cutter: invalid numbers, profiles and axes refused (wrong)", static_cast<double>(wrong - w0), 0.0);
    }
    // V20.2 the moves.
    {
        long w = 0;
        const Cutter3 c = flat(0.5, 2);
        struct Case {
            Segment3 s;
            bool ok;
        };
        const std::vector<Case> cases = {
            {lineS({1, 1, -1}, {9, 2, -1}), true},                       // a line at one level
            {lineS({5, 5, 1}, {5, 5, -3}), true},                        // a plunge
            {lineS({5, 5, -3}, {5, 5, 1}), true},                        // a retract
            {arcS({8, 5, -1}, {5, 8, -1}, {5, 5, 0}, false), true},      // an arc about +z
            {arcS({8, 5, -1}, {5, 2, -1}, {5, 5, 0}, true), true},       // clockwise
            {arcS({8, 5, -1}, {8, 5, -1}, {5, 5, 0}, false, 1), true},   // a full turn
            {arcS({8, 5, -1}, {5, 8, -1}, {5, 5, 0}, false, 3), true},   // three turns and a quarter
            {lineS({1, 1, -1}, {9, 1, -2}), false},                      // a ramp
            {lineS({1, 1, -1}, {1, 1.5, -1.0000000000000002}), false},   // a ramp one ulp deep
            {arcS({8, 5, -1}, {5, 8, -2}, {5, 5, 0}, false), false},     // a helix with rise
            {arcS({8, 5, -1}, {8, 5, -3}, {5, 5, 0}, true, 2), false},   // a helix of whole turns
            {arcS({5, 8, -1}, {5, 5, -4}, {0, 5, -1}, false, 0, Axis3::X), false},   // an arc about x
            {arcS({8, 5, -1}, {5, 5, -4}, {5, 0, -1}, true, 0, Axis3::Y), false},    // an arc about y
            {arcS({5, 8, -1}, {5, 2, -1}, {5, 5, -1}, false, 0, Axis3::X), false},   // about x, ends at one level
        };
        for (std::size_t i = 0; i < cases.size(); ++i) {
            const Path3 p = pathOf({cases[i].s});
            LayeredSolid s = stock;
            const Result3<std::size_t> r = cutStock(s, p, yes, c);
            const Result3<Removal3> rm = removal(cases[i].s, c);
            if (cases[i].ok) {
                w += r.hasValue() && rm.hasValue() ? 0 : 1;
            } else {
                w += refusedAs(r, Status3::Unsupported, Reason3::NotConstantLevel) && r.segment == 0 &&
                             r.operation == 0 && s == stock
                         ? 0
                         : 1;
                w += refusedAs(rm, Status3::Unsupported, Reason3::NotConstantLevel) && rm.segment == 0 ? 0 : 1;
                // As a non-cutting move it is neither checked nor swept.
                LayeredSolid s2 = stock;
                const Result3<std::size_t> nc = cutStock(s2, p, std::vector<bool>{false}, c);
                w += nc.hasValue() && s2 == stock && nc.nested.empty() ? 0 : 1;
            }
        }
        GW("V20.2 cutting moves: constant level, arcs about z and plunges accepted, others refused (wrong)", static_cast<double>(w), 0.0);
    }
    // V20.3 a refused batch leaves the stock unchanged: the ramp first, in the middle, last.
    {
        long w = 0;
        const Cutter3 c = flat(1, 3);
        const Point3 p0{1, 1, -2}, p1{5, 1, -2}, p2{9, 1, -3}, p3{9, 9, -3};
        const std::vector<std::vector<Segment3>> batches = {
            {lineS(p0, {5, 1, -1}), lineS({5, 1, -1}, {9, 1, -1}), lineS({9, 1, -1}, {9, 9, -1})},   // ramp first
            {lineS(p0, p1), lineS(p1, p2), lineS(p2, p3)},                                         // ramp in the middle
            {lineS(p0, p1), lineS(p1, {9, 1, -2}), lineS({9, 1, -2}, {9, 9, -4})},                 // ramp last
        };
        for (std::size_t b = 0; b < batches.size(); ++b) {
            const Path3 p = pathOf(batches[b]);
            LayeredSolid s = stock;
            const Result3<std::size_t> r = cutStock(s, p, {true, true, true}, c);
            const std::int64_t want = static_cast<std::int64_t>(b);
            w += refusedAs(r, Status3::Unsupported, Reason3::NotConstantLevel) && r.segment == want &&
                         r.operation == want && s == stock && r.nested.empty()
                     ? 0
                     : 1;
            // Without the ramp cutting, the batch is applied.
            std::vector<bool> flags{true, true, true};
            flags[b] = false;
            LayeredSolid s2 = stock;
            const Result3<std::size_t> ok = cutStock(s2, p, flags, c);
            w += ok.hasValue() && !(s2 == stock) ? 0 : 1;
        }
        GW("V20.3 a refused move leaves the stock unchanged bit for bit (wrong)", static_cast<double>(w), 0.0);
    }
    // V20.4 frames, flags, the domain, valid empty batches, texts.
    {
        long w = 0;
        const Cutter3 c = flat(1, 2);
        const Result3<Frame3> tilted = makeFrame(Point3{1, 2, 3}, Vector3{0, 1, 1}, Vector3{1, 0, 0});
        if (CHECK(tilted.hasValue())) {
            LayeredSolid s = stock;
            const Path3 other = pathOf({lineS({1, 1, -1}, {9, 1, -1})}, *tilted.value);
            w += refusedAs(cutStock(s, other, yes, c), Status3::InvalidInput, Reason3::FrameMismatch) && s == stock ? 0 : 1;
            // In the same frame, stock and path combine.
            LayeredSolid st = solidOf(extrude(rectR(0, 0, 10, 10), -5, 0, *tilted.value));
            const LayeredSolid before = st;
            w += cutStock(st, other, yes, c).hasValue() && !(st == before) ? 0 : 1;
        }
        LayeredSolid s = stock;
        w += refusedAs(cutStock(s, one, std::vector<bool>{}, c), Status3::InvalidInput, Reason3::BadParameter) ? 0 : 1;
        w += refusedAs(cutStock(s, one, std::vector<bool>{true, false}, c), Status3::InvalidInput, Reason3::BadParameter) ? 0 : 1;
        // The top beyond the domain: 2^250 + 1 rounds to 2^250, the upward rounding leaves.
        const Segment3 high = lineS({0, 0, 0x1p250}, {1, 0, 0x1p250});
        const Result3<std::size_t> top = cutStock(s, pathOf({lineS({0, 0, 0}, {0, 0, 0x1p250}), high}), {false, true}, c);
        w += refusedAs(top, Status3::InvalidInput, Reason3::OutsideDomain) && top.segment == 1 ? 0 : 1;
        w += refusedAs(removal(Point3{0, 0, 0x1p250}, c), Status3::InvalidInput, Reason3::OutsideDomain) ? 0 : 1;
        // A tip at 2^250 - 2^200 with length 2: the exact top rounds upward to the next double,
        // 2^250 - 2^200 + 2^197, inside the domain.
        w += removal(Point3{0, 0, 0x1p250 - 0x1p200}, c).hasValue() ? 0 : 1;
        // The grown box beyond the domain, of a move and of a standing cutter (2^250 + 2^200 is
        // a double beyond 2^250).
        const Result3<Removal3> wide = removal(lineS({0x1p250, 0, 0}, {0x1p249, 0, 0}), flat(0x1p249, 1));
        w += refusedAs(wide, Status3::InvalidInput, Reason3::OutsideDomain) ? 0 : 1;
        const Result3<Removal3> wideTip = removal(Point3{0x1p250, 0, 0}, flat(0x1p200, 1));
        w += refusedAs(wideTip, Status3::InvalidInput, Reason3::OutsideDomain) && wideTip.nested.empty() ? 0 : 1;
        w += removal(Point3{0x1p250 - 0x1p200, 0, 0}, flat(0x1p200, 1)).hasValue() ? 0 : 1;
        w += refusedAs(removal(Point3{nan, 0, 0}, c), Status3::InvalidInput, Reason3::NonFinite) ? 0 : 1;
        w += refusedAs(removal(Point3{0, 0, -kInf}, c), Status3::InvalidInput, Reason3::NonFinite) ? 0 : 1;
        // A segment refused by the path rules (zero length).
        w += !removal(Segment3(), c).hasValue() ? 0 : 1;
        // Valid empty work: no moves, an empty stock, a cut above the stock.
        LayeredSolid e = stock;
        const Result3<std::size_t> none = cutStock(e, Path3(), std::vector<bool>{}, c);
        w += none.hasValue() && none.status == Status3::Ok && *none.value == 1 && e == stock ? 0 : 1;
        LayeredSolid empty;
        const Result3<std::size_t> onEmpty = cutStock(empty, one, yes, c);
        w += onEmpty.hasValue() && onEmpty.status == Status3::Ok && empty.empty() && *onEmpty.value == 0 ? 0 : 1;
        for (Reason3 r : {Reason3::NotConstantLevel, Reason3::UnsupportedProfile, Reason3::TiltedAxis,
                          Reason3::CutterBelowTolerance})
            w += std::string(reasonText(r)) != "?" ? 0 : 1;
        w += std::string(reasonText(Reason3::NotConstantLevel)) != reasonText(Reason3::TiltedAxis) ? 0 : 1;
        GW("V20.4 frames, flags, domain, valid empty batches, texts (wrong)", static_cast<double>(w), 0.0);
    }
}

// ---- V21: closed forms of the footprint and the removal volume.

// Checks one removal against its closed-form area (DD) with the tube width rho and the
// footprint's perimeter P in C components and arc terms S; also V21.4.
void checkRemoval(const char* id, const Result3<Removal3>& rm, const DD& area, double rho, double P, double C,
                  double S, double zmax, double length)
{
    if (!CHECK(rm.hasValue()))
        return;
    const double a = rm.value->footprint.area();
    const double err = std::fabs(toD(DD(a) - area));
    GW(id, err, areaBound(rho, P, C, toD(area), S));
    // V21.4: the levels and the volume of the prism.
    long wrongTop = isUpwardSum(zmax, length, rm.value->high) ? 0 : 1;
    GW("V21.4 the top is the exact zmax + length rounded upward (wrong)", static_cast<double>(wrongTop), 0.0);
    const Result3<LayeredSolid> prism = extrude(rm.value->footprint, rm.value->low, rm.value->high);
    if (!CHECK(prism.hasValue()))
        return;
    const Result3<double> v = volume(*prism.value);
    const DD t = DD(rm.value->high) - DD(rm.value->low);
    const DD want = area * t;
    const double verr = std::fabs(toD(DD(*v.value) - want));
    const double vb = areaBound(rho, P, C, toD(area), S) * toD(t) + 0x1p-53 * std::fabs(toD(want)) + 0x1p-1074;
    GW("V21.4 removal volume against area times thickness", verr, vb);
}

void t21Closed(std::uint64_t seed, long count)
{
    Rng rng(seed);
    // Fixed cases first (case -1), then random scales and positions.
    for (long cs = -1; cs < count; ++cs) {
        setCase("t21Closed", seed, cs);
        Rng r = rng.fork(static_cast<std::uint64_t>(cs + 1));
        const double scale = cs < 0 ? 1.0 : std::ldexp(1.0, r.range(-20, 20));
        const double off = cs < 0 ? 0.0 : std::ldexp(r.uniform(-1, 1), r.range(0, 24)) * scale;
        // Coordinates on a grid of 2^-12 of the scale, so that the closed forms are exact data.
        auto grid = [&](double v) { return std::ldexp(std::round(std::ldexp(v, 12)), -12) * scale; };
        const double cx = cs < 0 ? 5.0 : grid(off / scale + r.uniform(-4, 4));
        const double cy = cs < 0 ? 5.0 : grid(off / scale + r.uniform(-4, 4));
        const double z = cs < 0 ? -2.0 : grid(r.uniform(-8, 8));
        const double rad = cs < 0 ? 1.0 : grid(r.uniform(0.05, 3));
        const double len = cs < 0 ? 2.0 : grid(r.uniform(0.1, 6));
        const Cutter3 c = flat(rad, len);
        // V21.1 a straight move of length L.
        {
            const double dx = cs < 0 ? 6.0 : grid(r.uniform(-8, 8)), dy = cs < 0 ? 0.0 : grid(r.uniform(-8, 8));
            const Point3 a{cx, cy, z}, b{cx + dx, cy + dy, z};
            if (!(a == b)) {
                const Result3<Removal3> rm = removal(lineS(a, b), c);
                const DD L = camclip::test::ddn::hypot(DD(b.x) - DD(a.x), DD(b.y) - DD(a.y));
                const DD area = kPiDD * DD(rad) * DD(rad) + DD(2.0) * DD(rad) * L;
                const double eps = rm.tolerance.length;
                checkRemoval("V21.1 straight move: area pi r^2 + 2 r L", rm, area, 4.0 * eps,
                             2.0 * kPi * rad + 2.0 * toD(L), 1, kPi * rad * rad, z, len);
            }
        }
        // V21.2 a full circle of centreline radius R, by a full turn and by whole turns, and a
        // quarter arc.
        {
            const double R = cs < 0 ? 3.0 : grid(r.uniform(0.02, 6));
            const Point3 cen{cx, cy, 0};
            const Point3 s{cx + R, cy, z};
            for (std::int32_t turns : {1, 2}) {
                const bool cw = r.coin();
                const Point3 e = turns == 1 ? s : Point3{cx, cy + (cw ? -R : R), z};
                const Result3<Removal3> rm = removal(arcS(s, e, cen, cw, turns), c);
                const double eps = rm.tolerance.length;
                DD area;
                double P = 0, C = 1;
                if (R > rad) {
                    area = DD(4.0) * kPiDD * DD(R) * DD(rad);
                    P = 4.0 * kPi * R;
                    C = 2;
                } else {
                    area = kPiDD * (DD(R) + DD(rad)) * (DD(R) + DD(rad));
                    P = 2.0 * kPi * (R + rad);
                }
                checkRemoval("V21.2 full circle: area 4 pi R r (R > r), pi (R + r)^2 (R <= r)", rm, area, 5.0 * eps, P, C,
                             2.0 * kPi * (R + rad) * (R + rad), z, len);
            }
            if (R >= 2.0 * rad) {
                const bool cw = r.coin();
                const Point3 e{cx, cy + (cw ? -R : R), z};
                const Result3<Removal3> rm = removal(arcS(s, e, cen, cw), c);
                const double eps = rm.tolerance.length;
                // The annular sector of a quarter turn and two half discs beyond its ends.
                const DD area = kPiDD * DD(rad) * DD(rad) + kPiDD * DD(R) * DD(rad);
                checkRemoval("V21.2 quarter arc of R >= 2 r: area pi r^2 + pi R r", rm, area, 5.0 * eps,
                             kPi * R + 2.0 * kPi * rad + 4.0 * rad, 1, 2.0 * kPi * (R + rad) * (R + rad), z, len);
            }
        }
        // V21.3 a stationary cutter and a plunge.
        {
            const Result3<Removal3> st = removal(Point3{cx, cy, z}, c);
            const DD area = kPiDD * DD(rad) * DD(rad);
            const double eps = st.tolerance.length;
            checkRemoval("V21.3 stationary cutter and plunge: area pi r^2", st, area, 4.0 * eps, 2.0 * kPi * rad, 1,
                         kPi * rad * rad, z, len);
            const double depth = cs < 0 ? 3.0 : grid(r.uniform(0.1, 5));
            const Result3<Removal3> pl = removal(lineS({cx, cy, z}, {cx, cy, z - depth}), c);
            checkRemoval("V21.3 stationary cutter and plunge: area pi r^2", pl, area, 4.0 * pl.tolerance.length,
                         2.0 * kPi * rad, 1, kPi * rad * rad, z, len);
            if (CHECK(pl.hasValue()))
                GW("V21.3 a plunge spans its lower tip level (wrong)", pl.value->low == z - depth ? 0.0 : 1.0, 0.0);
        }
    }
}

// V21.5: the planar centreline of random arcs against the exact curve. The points of a planar
// arc of bulge q from a to b are formed in double-double: its middle is the chord's middle plus
// q / 2 times the chord turned right, and each half is an arc of bulge q / (1 + sqrt(1 + q^2));
// three halvings give 9 points per arc, each measured against the exact circle (centre c,
// radius R = |a - c| of the stored doubles). The ends are pointAt values (V6).
struct PDD {
    DD x, y;
};

// Whether a centreline collapsed to its chord (a straight piece) or to a point.
bool collapsed(const Path& line)
{
    if (line.v.size() == 1)
        return true;
    for (std::size_t i = 0; i + 1 < line.v.size(); ++i)
        if (line.v[i].bulge == 0.0)
            return true;
    return false;
}

void sampleArc(const PDD& a, const PDD& b, const DD& q, int depth, std::vector<PDD>& out)
{
    const DD dx = b.x - a.x, dy = b.y - a.y;
    const PDD m{(a.x + b.x) * DD(0.5) + dy * q * DD(0.5), (a.y + b.y) * DD(0.5) - dx * q * DD(0.5)};
    out.push_back(m);
    if (depth == 0)
        return;
    const DD qh = q / (DD(1.0) + camclip::test::ddn::sqrt(DD(1.0) + q * q));
    sampleArc(a, m, qh, depth - 1, out);
    sampleArc(m, b, qh, depth - 1, out);
}

DD distToChord(const PDD& p, const PDD& a, const PDD& b)
{
    const DD dx = b.x - a.x, dy = b.y - a.y;
    const DD l2 = dx * dx + dy * dy;
    DD t = toD(l2) > 0.0 ? ((p.x - a.x) * dx + (p.y - a.y) * dy) / l2 : DD(0.0);
    if (toD(t) < 0.0)
        t = DD(0.0);
    if (toD(t) > 1.0)
        t = DD(1.0);
    return camclip::test::ddn::hypot(p.x - (a.x + t * dx), p.y - (a.y + t * dy));
}

// The Hausdorff check of one collapsed centreline (see t21Collapsed).
void checkCollapsed(const Segment3& sgv, const Path& line)
{
    const Point3 c3 = sgv.centre(), an = sgv.anchor(), st = sgv.start();
    const DD Rx = camclip::test::ddn::hypot(DD(an.x) - DD(c3.x), DD(an.y) - DD(c3.y));
    const Result3<HelixForm3> hf = helixForm(sgv);
    if (!CHECK(hf.hasValue()))
        return;
    const double theta = hf.value->sweep;
    const double X = largest(st, sgv.end(), c3);
    const double E = evalBound(toD(Rx), theta, X);
    const double u = std::ldexp(1.0, std::ilogb(X) - 52);
    // The exact arc: from the stored start's direction (an exact difference) by theta.
    const double alpha = std::atan2(st.y - c3.y, st.x - c3.x);
    std::vector<PDD> arc;
    for (int k = 0; k <= 64; ++k) {
        const double ang = alpha + theta * static_cast<double>(k) / 64.0;
        arc.push_back(PDD{DD(c3.x) + Rx * DD(std::cos(ang)), DD(c3.y) + Rx * DD(std::sin(ang))});
    }
    const PDD a{DD(line.v.front().p.x), DD(line.v.front().p.y)};
    const PDD b = line.v.size() > 1 ? PDD{DD(line.v.back().p.x), DD(line.v.back().p.y)} : a;
    double h = 0.0;
    for (const PDD& p : arc)
        h = std::max(h, toD(distToChord(p, a, b)));
    for (int j = 0; j <= 16; ++j) {
        const DD t(static_cast<double>(j) / 16.0);
        const PDD q{a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t};
        double d = kInf;
        for (const PDD& p : arc)
            d = std::min(d, toD(camclip::test::ddn::hypot(q.x - p.x, q.y - p.y)));
        h = std::max(h, d);
    }
    GW("V21.5 a collapsed centreline within 2 R + E < 7 E of the exact arc (Hausdorff)", h, 7.0 * E);
    const Result3<Removal3> rm = removal(sgv, flat(8 * u, 1));
    if (CHECK(rm.hasValue()))
        GW("V21.5 a collapsed centreline within the reported eps of the exact arc (eps)", h / rm.tolerance.length, 1.0);
}

void t21Centreline(std::uint64_t seed, long count)
{
    Rng rng(seed);
    long arcs = 0, chords = 0;
    for (long cs = 0; cs < count; ++cs) {
        setCase("t21Centreline", seed, cs);
        Rng r = rng.fork(static_cast<std::uint64_t>(cs));
        const double scale = std::ldexp(1.0, r.range(-30, 30));
        const double off = r.coin(0.3) ? std::ldexp(r.uniform(-1, 1), r.range(0, 30)) * scale : 0.0;
        const double R = r.uniform(0.01, 10) * scale;
        const Point3 cen{off + r.uniform(-5, 5) * scale, off + r.uniform(-5, 5) * scale, 0};
        const double a0 = r.uniform(0, 2 * kPi);
        double sweepAngle = r.uniform(1e-6, 2 * kPi);
        if (r.coin(0.1))
            sweepAngle = std::ldexp(r.uniform(1, 2), r.range(-40, -10));
        const bool cw = r.coin();
        const std::int32_t turns = r.coin(0.2) ? r.range(1, 3) : 0;
        const double z = r.uniform(-5, 5) * scale;
        const Point3 s{cen.x + R * std::cos(a0), cen.y + R * std::sin(a0), z};
        const double a1 = a0 + (cw ? -sweepAngle : sweepAngle);
        const Point3 e{cen.x + R * std::cos(a1), cen.y + R * std::sin(a1), z};
        const Result3<Segment3> sg = arc3(s, e, cen, cw, turns);
        if (!sg.hasValue() || sg.value->kind() != SegmentKind3::Arc)
            continue;
        Path line;
        if (!CHECK(detail3::centreline(*sg.value, line)))
            continue;
        ++arcs;
        const Point3 c3 = sg.value->centre(), an = sg.value->anchor();
        const DD Rx = camclip::test::ddn::hypot(DD(an.x) - DD(c3.x), DD(an.y) - DD(c3.y));
        const Result3<HelixForm3> hf = helixForm(*sg.value);
        const double theta = hf.hasValue() ? hf.value->sweep : 2 * kPi;
        const double E = evalBound(toD(Rx), turns > 0 ? 2.0 : theta, largest(sg.value->start(), sg.value->end(), c3));
        if (collapsed(line)) {
            ++chords;
            checkCollapsed(*sg.value, line);
            continue;
        }
        double worst = 0.0;
        for (std::size_t i = 0; i + 1 < line.v.size(); ++i) {
            std::vector<PDD> pts;
            sampleArc(PDD{DD(line.v[i].p.x), DD(line.v[i].p.y)}, PDD{DD(line.v[i + 1].p.x), DD(line.v[i + 1].p.y)},
                      DD(line.v[i].bulge), 3, pts);
            for (const PDD& p : pts) {
                const DD d = camclip::test::ddn::hypot(p.x - DD(c3.x), p.y - DD(c3.y)) - Rx;
                worst = std::max(worst, std::fabs(toD(d)));
            }
        }
        GW("V21.5 planar centreline of an arc within 4 E of the exact curve", worst, 4.0 * E);
    }
    std::printf("V21.5: %ld arcs, %ld collapsed to a chord or a point\n", arcs, chords);
}

// V21.5, collapsed arcs: arcs a few ulp in radius about a centre at a power of two, where two
// pointAt values of the centreline coincide and the centreline is the chord from pointAt(0) to
// pointAt(1) (or the point pointAt(0)). The Hausdorff distance between it and the projected
// exact arc is measured in double-double: 65 points of the exact arc (angles from the stored
// start about the centre, radius Rx of the anchor) against the chord, and 17 points of the chord
// against those arc points (an overestimate by at most the spacing, 2 pi Rx / 64 / 2). Bound:
// 2 Rx + E < 7 E, and within the reported eps of the removal.
void t21Collapsed(std::uint64_t seed, long count)
{
    Rng rng(seed);
    long arcs = 0, chords = 0;
    for (long cs = 0; cs < count; ++cs) {
        setCase("t21Collapsed", seed, cs);
        Rng r = rng.fork(static_cast<std::uint64_t>(cs));
        const double X = std::ldexp(1.0, r.range(-20, 40));
        const double u = std::ldexp(1.0, std::ilogb(X) - 52);
        const double cx = X, cy = r.coin() ? 0.0 : X;
        const double a0 = r.uniform(0, 2 * kPi), th = r.uniform(0.2, 6.2), R = r.uniform(0.5, 3) * u;
        const bool cw = r.coin();
        const double a1 = a0 + (cw ? -th : th);
        const Point3 c{cx, cy, 0};
        const Point3 s{cx + std::round(R * std::cos(a0) / u) * u, cy + R * std::sin(a0), 0};
        const Point3 e{cx + std::round(R * std::cos(a1) / u) * u, cy + R * std::sin(a1), 0};
        const Result3<Segment3> sg = arc3(s, e, c, cw, 0);
        if (!sg.hasValue() || sg.value->kind() != SegmentKind3::Arc)
            continue;
        Path line;
        if (!CHECK(detail3::centreline(*sg.value, line)))
            continue;
        ++arcs;
        if (!collapsed(line))
            continue;
        ++chords;
        checkCollapsed(*sg.value, line);
    }
    std::printf("V21.5: %ld arcs a few ulp in radius, %ld collapsed to a chord or a point\n", arcs, chords);
}

// ---- V22: stock updates against the exact footprints.

struct Pool {
    std::vector<Region> regions;
};

Pool makePool()
{
    Pool p;
    p.regions.push_back(rectR(-8, -8, 8, 8));
    p.regions.push_back(discR(0, 0, 7));
    p.regions.push_back(subtract(discR(0, 0, 8), discR(1, 0.5, 3)));
    p.regions.push_back(unite(rectR(-8, -3, 0, 6), discR(2, 0, 5)));
    p.regions.push_back(subtract(rectR(-7, -7, 7, 7), rectR(-2, -2, 3, 2)));
    return p;
}

LayeredSolid randomStock(Rng& r, const Pool& pool)
{
    std::vector<Slab3> slabs;
    double zl = -static_cast<double>(r.range(5, 8));
    const int n = r.range(1, 3);
    for (int i = 0; i < n; ++i) {
        const double zh = zl + static_cast<double>(r.range(1, 3)) * (r.coin(0.2) ? 0.5 : 1.0);
        Region reg = pool.regions[static_cast<std::size_t>(r.range(0, static_cast<int>(pool.regions.size()) - 1))];
        if (r.coin(0.3))
            reg = rectR(r.uniform(-8, -1), r.uniform(-8, -1), r.uniform(1, 8), r.uniform(1, 8));
        slabs.push_back(Slab3{zl, zh, reg});
        zl = zh + (r.coin(0.2) ? 1.0 : 0.0);
    }
    return solidOf(makeLayeredSolid(Frame3(), slabs));
}

double randomLevel(Rng& r)
{
    const double fixedLevels[] = {-7, -5.5, -4, -3, -2, -1, 0, 0.5};
    return r.coin(0.6) ? fixedLevels[r.range(0, 7)] : r.uniform(-8, 1);
}

// A continuous path of 1 to 3 moves with cutting flags (a ramp never cuts).
Path3 randomPath(Rng& r, std::vector<bool>& cutting)
{
    std::vector<Segment3> segs;
    cutting.clear();
    Point3 s{r.uniform(-8, 8), r.uniform(-8, 8), randomLevel(r)};
    const int n = r.range(1, 3);
    for (int i = 0; i < n; ++i) {
        const int kind = r.range(0, 9);
        Result3<Segment3> next;
        bool cuts = r.coin(0.85);
        if (kind <= 3) {
            next = line3(s, Point3{s.x + r.uniform(-6, 6), s.y + r.uniform(-6, 6), s.z});
        } else if (kind == 4) {
            next = line3(s, Point3{s.x, s.y, s.z + (r.coin() ? 1 : -1) * r.uniform(0.5, 3)});
        } else if (kind <= 8) {
            const double ang = r.uniform(0, 2 * kPi), d = r.uniform(0.3, 6);
            const Point3 cen{s.x + d * std::cos(ang), s.y + d * std::sin(ang), 0};
            const bool cw = r.coin();
            const double turn = r.uniform(0.05, 6.2) * (cw ? -1 : 1);
            const double vx = s.x - cen.x, vy = s.y - cen.y;
            const Point3 e{cen.x + vx * std::cos(turn) - vy * std::sin(turn), cen.y + vx * std::sin(turn) + vy * std::cos(turn), s.z};
            next = arc3(s, e, cen, cw, r.coin(0.2) ? r.range(1, 2) : 0);
        } else {
            next = line3(s, Point3{s.x + r.uniform(-4, 4), s.y + r.uniform(-4, 4), s.z - r.uniform(0.2, 2)});
            cuts = false;   // a ramp: a non-cutting move
        }
        if (!next.hasValue())
            continue;
        segs.push_back(*next.value);
        cutting.push_back(cuts);
        s = next.value->end();
    }
    const Result3<Path3> p = makePath3(Frame3(), segs);
    CHECK(p.hasValue());
    return p.hasValue() ? *p.value : Path3();
}

long g_memberPoints = 0, g_boundaryPoints = 0;

// The arc's middle point of a planar segment (bulge q from a to b).
Point midOf(Point a, Point b, double q)
{
    const double dx = b.x - a.x, dy = b.y - a.y;
    return Point{(a.x + b.x) * 0.5 + dy * q * 0.5, (a.y + b.y) * 0.5 - dx * q * 0.5};
}

// Checks V22.1 to V22.3 for one applied batch.
void checkUpdate(const LayeredSolid& before, const LayeredSolid& after, const std::vector<RefMove>& refs, double rad,
                 double eps, Rng& r)
{
    const double m = static_cast<double>(refs.size());
    const double rho = 9.0 * m * eps;
    auto covering = [&](double z) {
        std::vector<const RefMove*> out;
        for (const RefMove& x : refs)
            if (x.low <= z && z < x.high)
                out.push_back(&x);
        return out;
    };
    // The levels: every level of both solids and of the cuts, their neighbours, random levels.
    std::vector<double> levels;
    for (const LayeredSolid* s : {&before, &after})
        for (const Slab3& x : s->slabs())
            for (double v : {x.zLow, x.zHigh})
                for (double w : {v, std::nextafter(v, -kInf), std::nextafter(v, kInf)})
                    levels.push_back(w);
    for (const RefMove& x : refs)
        for (double v : {x.low, x.high})
            for (double w : {v, std::nextafter(v, -kInf), std::nextafter(v, kInf)})
                levels.push_back(w);
    for (int i = 0; i < 6; ++i)
        levels.push_back(r.uniform(-9, 2));
    long keepWrong = 0, memberWrong = 0;
    for (double z : levels) {
        const Region b0 = *sectionAt(before, z).value;
        const Region a0 = *sectionAt(after, z).value;
        const std::vector<const RefMove*> cov = covering(z);
        if (cov.empty()) {
            // V22.3: nothing cuts this level.
            keepWrong += equalRegions(a0, b0) && a0.empty() == b0.empty() ? 0 : 1;
            continue;
        }
        // V22.1: random points of the box, and points near the footprints' edges.
        for (int k = 0; k < 40; ++k) {
            Point p{r.uniform(-11, 11), r.uniform(-11, 11)};
            if (k >= 20) {
                // Near a footprint edge: a point of the centreline moved by r +- a little.
                const RefMove& x = *cov[static_cast<std::size_t>(r.range(0, static_cast<int>(cov.size()) - 1))];
                const double ang = r.uniform(0, 2 * kPi), d = rad + r.uniform(-30, 30) * eps;
                const Point base = x.kind == 2 ? Point{x.c.x + x.R * std::cos(ang), x.c.y + x.R * std::sin(ang)} : x.a;
                p = Point{base.x + d * std::cos(ang * 3.0), base.y + d * std::sin(ang * 3.0)};
            }
            bool skip = !b0.empty() && locate(b0, p, rho) == Location::OnBoundary;
            bool inside = !b0.empty() && locate(b0, p, 0.0) == Location::Inside;
            for (const RefMove* x : cov) {
                const double df = centreDistance(*x, p) - rad;
                if (std::fabs(df) <= rho)
                    skip = true;
                if (df < 0.0)
                    inside = false;
            }
            if (skip)
                continue;
            ++g_memberPoints;
            const Location got = a0.empty() ? Location::Outside : locate(a0, p, 0.0);
            memberWrong += (got == Location::Inside) == inside && got != Location::OnBoundary ? 0 : 1;
        }
    }
    GW("V22.1 membership exact away from 9 m eps of the footprints and stock curves (wrong)", static_cast<double>(memberWrong), 0.0);
    GW("V22.3 levels outside every cut keep their regions bit for bit (wrong)", static_cast<double>(keepWrong), 0.0);
    // V22.2: every boundary point of a cut slab near a stock curve or a footprint, at every level
    // of the refinement inside the slab.
    for (const Slab3& sl : after.slabs()) {
        std::vector<double> zs{sl.zLow};
        for (const Slab3& x : before.slabs())
            for (double v : {x.zLow, x.zHigh})
                if (sl.zLow < v && v < sl.zHigh)
                    zs.push_back(v);
        for (const RefMove& x : refs)
            for (double v : {x.low, x.high})
                if (sl.zLow < v && v < sl.zHigh)
                    zs.push_back(v);
        for (double z : zs) {
            const std::vector<const RefMove*> cov = covering(z);
            if (cov.empty())
                continue;
            const Region b0 = *sectionAt(before, z).value;
            for (const Contour& ct : sl.region.contours()) {
                const Path& pth = ct.path;
                for (std::size_t i = 0; i < pth.v.size(); ++i) {
                    const Point a = pth.v[i].p, b = pth.v[(i + 1) % pth.v.size()].p;
                    for (const Point p : {a, midOf(a, b, pth.v[i].bulge)}) {
                        double d = b0.empty() ? kInf : distance(b0, p);
                        for (const RefMove* x : cov)
                            d = std::min(d, std::fabs(centreDistance(*x, p) - rad));
                        ++g_boundaryPoints;
                        GW("V22.2 boundary of a cut slab within 9 m eps of a stock curve or a footprint (eps)", d / eps,
                           9.0 * m);
                    }
                }
            }
        }
    }
}

void t22Random(std::uint64_t seed, long count, const Pool& pool)
{
    Rng rng(seed);
    long batches = 0, moves = 0;
    for (long cs = 0; cs < count; ++cs) {
        setCase("t22Random", seed, cs);
        Rng r = rng.fork(static_cast<std::uint64_t>(cs));
        const LayeredSolid before = randomStock(r, pool);
        std::vector<bool> cutting;
        const Path3 path = randomPath(r, cutting);
        const Cutter3 c = flat(r.uniform(0.2, 3), r.uniform(0.3, 4));
        LayeredSolid after = before;
        const Result3<std::size_t> res = cutStock(after, path, cutting, c);
        if (!CHECK(res.hasValue()))
            continue;
        ++batches;
        std::vector<RefMove> refs;
        for (std::size_t i = 0; i < path.size(); ++i)
            if (cutting[i])
                refs.push_back(refOf(path.segments()[i], c.length));
        moves += static_cast<long>(refs.size());
        checkUpdate(before, after, refs, c.radius, res.tolerance.length, r);
        // Every planar report belongs to a cutting move (or is the disc's, -1).
        long repWrong = 0;
        for (const NestedReport& n : res.nested)
            repWrong += n.operation == -1 || (n.operation >= 0 && n.operation < static_cast<std::int64_t>(path.size()) &&
                                              cutting[static_cast<std::size_t>(n.operation)])
                            ? 0
                            : 1;
        GW("V23.2 every planar report carries a cutting move (wrong)", static_cast<double>(repWrong), 0.0);
        GW("V20.6 the reported tolerance is at least every nested eps; radius 0.2 and up not flagged (wrong)",
           res.tolerance.length >= nestedMost(res) && res.reason == Reason3::None ? 0.0 : 1.0, 0.0);
    }
    std::printf("V22: %ld batches, %ld cutting moves, %ld points classified, %ld boundary points\n", batches, moves,
                g_memberPoints, g_boundaryPoints);
}

// ---- V22.4: closed forms of stock updates.

double volOf(const LayeredSolid& s)
{
    const Result3<double> v = volume(s);
    CHECK(v.hasValue());
    return v.hasValue() ? *v.value : 0.0;
}

// The bound of a remaining volume against its closed form: the tube of section 4.7 at rho over
// curves of length P in C components on each of the cut levels' total thickness t, G11 of the
// areas involved (A, arc terms S) and V17.
double volBound(double rho, double P, double C, double A, double S, double t, double V)
{
    return areaBound(rho, P, C, A, S) * t + 0x1p-52 * std::fabs(V);
}

void t22Fixed()
{
    setCase("t22Fixed", 0, 0);
    const Region sq = rectR(0, 0, 10, 10);
    const LayeredSolid stock = solidOf(extrude(sq, -5, 0));
    const double V0 = 500.0;
    long wrong = 0;
    auto cut = [&](const LayeredSolid& s, const std::vector<Segment3>& moves, const std::vector<bool>& flags,
                   const Cutter3& c, double& eps) {
        LayeredSolid out = s;
        const Result3<std::size_t> r = cutStock(out, pathOf(moves), flags, c);
        wrong += r.hasValue() ? 0 : 1;
        eps = r.tolerance.length;
        return out;
    };
    double eps = 0;
    const Cutter3 c1 = flat(1, 5);
    // Partial overlap in XY: a slot along the edge y = 0, half of it inside the stock, cut over
    // [-2, 0) of the stock: (pi / 2 + 6) * 2 removed.
    {
        const LayeredSolid s = cut(stock, {lineS({2, 0, -2}, {8, 0, -2})}, {true}, c1, eps);
        const double want = V0 - (kPi + 12.0);
        GW("V22.4 partial overlap in XY", std::fabs(volOf(s) - want),
           volBound(9 * eps, 40 + 2 * kPi + 12, 2, 100 + kPi + 12, 2 * kPi, 2, V0));
    }
    // Partial overlap in Z: the tip below the bottom, the cut over [-6, -1), of which [-5, -1)
    // is in the stock.
    {
        const LayeredSolid s = cut(stock, {lineS({2, 0, -6}, {8, 0, -6})}, {true}, c1, eps);
        const double want = V0 - 4.0 * (kPi / 2 + 6.0);
        GW("V22.4 partial overlap in Z (through the bottom)", std::fabs(volOf(s) - want),
           volBound(9 * eps, 40 + 2 * kPi + 12, 2, 100 + kPi + 12, 2 * kPi, 4, V0));
        // Through: no section of the cut stock holds the slot's half.
        const Region bottom = *sectionAt(s, -5).value;
        wrong += locate(bottom, Point{5, 0.5}, 0.0) == Location::Outside ? 0 : 1;
    }
    // No contact: beside the stock in XY, and above it in Z (bit for bit).
    {
        const LayeredSolid beside = cut(stock, {lineS({20, 20, -2}, {30, 20, -2})}, {true}, c1, eps);
        GW("V22.4 no contact beside the stock", std::fabs(volOf(beside) - V0), volBound(9 * eps, 40, 1, 100, 0, 5, V0));
        const LayeredSolid above = cut(stock, {lineS({2, 5, 0}, {8, 5, 0})}, {true}, c1, eps);
        wrong += above == stock ? 0 : 1;   // the tip at the top level: [0, 5) misses [-5, 0)
    }
    // Repeated cuts: the same move twice in one batch and in two batches removes what one does.
    {
        const Segment3 mv = lineS({2, 5, -2}, {8, 5, -2});
        const LayeredSolid once = cut(stock, {mv}, {true}, c1, eps);
        const double want = V0 - 2.0 * (kPi + 12.0);
        const double vb = volBound(9 * 2 * eps, 40 + 2 * kPi + 12, 2, 100 + kPi + 12, 2 * kPi, 2, V0);
        GW("V22.4 one cut", std::fabs(volOf(once) - want), vb);
        const Segment3 back = lineS({8, 5, -2}, {2, 5, -2});
        const LayeredSolid twiceOne = cut(stock, {mv, back}, {true, true}, c1, eps);
        GW("V22.4 repeated cuts in one batch", std::fabs(volOf(twiceOne) - want), vb);
        const LayeredSolid twice = cut(once, {mv}, {true}, c1, eps);
        GW("V22.4 repeated cuts in two batches", std::fabs(volOf(twice) - want), vb);
    }
    // Stationary cuts: a standing cutter through removePrism, and a plunge.
    {
        const Result3<Removal3> st = removal(Point3{5, 5, -3}, flat(1, 2));
        LayeredSolid s = stock;
        if (CHECK(st.hasValue())) {
            const Result3<std::size_t> rp = removePrism(s, st.value->footprint, st.value->low, st.value->high);
            wrong += rp.hasValue() ? 0 : 1;
            GW("V22.4 stationary cutter (removePrism)", std::fabs(volOf(s) - (V0 - 2 * kPi)),
               volBound(9 * rp.tolerance.length, 40 + 2 * kPi, 2, 100 + kPi, kPi, 2, V0));
        }
        const LayeredSolid pl = cut(stock, {lineS({5, 5, 1}, {5, 5, -3})}, {true}, flat(1, 2), eps);
        GW("V22.4 plunge from above the stock to -3", std::fabs(volOf(pl) - (V0 - 3 * kPi)),
           volBound(9 * eps, 40 + 2 * kPi, 2, 100 + kPi, kPi, 3, V0));
        // The plunge and a level move from its bottom, as one batch.
        const LayeredSolid both = cut(stock, {lineS({5, 5, 1}, {5, 5, -3}), lineS({5, 5, -3}, {8, 5, -3})}, {true, true},
                                      flat(1, 2), eps);
        GW("V22.4 plunge then a level move", std::fabs(volOf(both) - (V0 - 3 * kPi - 2 * 3 * 2)),
           volBound(9 * 2 * eps, 40 + 2 * kPi + 6, 2, 100 + kPi + 6, kPi, 3, V0));
    }
    // A full circle: an annulus of R = 3, r = 1 over [-1, 0).
    {
        const LayeredSolid s = cut(stock, {arcS({8, 5, -1}, {8, 5, -1}, {5, 5, 0}, false, 1)}, {true}, c1, eps);
        GW("V22.4 full circle", std::fabs(volOf(s) - (V0 - 12 * kPi)),
           volBound(9 * eps, 40 + 12 * kPi, 3, 100 + 16 * kPi, 32 * kPi, 1, V0));
    }
    // Non-cutting moves remove nothing, a ramp among them.
    {
        LayeredSolid s = stock;
        const Path3 p = pathOf({lineS({2, 5, -2}, {8, 5, -2}), lineS({8, 5, -2}, {8, 8, -4}), lineS({8, 8, -4}, {8, 8, 2})});
        const Result3<std::size_t> r = cutStock(s, p, {false, false, false}, c1);
        wrong += r.hasValue() && s == stock && r.nested.empty() ? 0 : 1;
        // Only the flagged move cuts: the retract from -4 to 2, a disc over [-4, 7) of which
        // [-4, 0) is in the stock.
        LayeredSolid s2 = stock;
        const Result3<std::size_t> r2 = cutStock(s2, p, {false, false, true}, c1);
        GW("V22.4 only the cutting move removes (a retract through the stock)", std::fabs(volOf(s2) - (V0 - 4 * kPi)),
           volBound(9 * r2.tolerance.length, 40 + 2 * kPi, 2, 100 + kPi, kPi, 4, V0));
    }
    GW("V22.4 closed-form fixtures run and hold their structure (wrong)", static_cast<double>(wrong), 0.0);
}

// ---- V20.5 to V20.7: the lower end of the domain, the tolerance of a call, small cutters.

// V20.5: work whose box of work has a half diagonal down to 2^-250 (the lower end of the domain
// of section 4.5) is accepted, and the closed forms of V21 and V22.4 hold there. The automatic
// tolerance M 2^-32 of such work is below 2^-250, the smallest eps a caller may give a planar
// operation.
void t20Scale()
{
    long wrong = 0, calls = 0;
    for (int k = -250; k <= -196; ++k) {
        setCase("t20Scale", 0, k);
        const double S = std::ldexp(1.0, k);
        const Cutter3 c = flat(S, S);
        // A straight move of length 4 S at level 0 (grown box half diagonal sqrt(10) S).
        const Segment3 mv = lineS({0, 0, 0}, {4 * S, 0, 0});
        const Result3<Removal3> rm = removal(mv, c);
        wrong += rm.hasValue() && rm.status == Status3::Ok ? 0 : 1;
        checkRemoval("V21.1 straight move: area pi r^2 + 2 r L", rm, kPiDD * DD(S) * DD(S) + DD(8.0) * DD(S) * DD(S),
                     4.0 * rm.tolerance.length, 2.0 * kPi * S + 8.0 * S, 1, kPi * S * S, 0.0, S);
        // A full circle of centreline radius 3 S.
        const Result3<Removal3> fc = removal(arcS({3 * S, 0, 0}, {3 * S, 0, 0}, {0, 0, 0}, false, 1), c);
        wrong += fc.hasValue() ? 0 : 1;
        checkRemoval("V21.2 full circle: area 4 pi R r (R > r), pi (R + r)^2 (R <= r)", fc,
                     DD(12.0) * kPiDD * DD(S) * DD(S), 5.0 * fc.tolerance.length, 12.0 * kPi * S, 2,
                     2.0 * kPi * 16.0 * S * S, 0.0, S);
        // A standing cutter (box half diagonal sqrt(2) S).
        const Result3<Removal3> st = removal(Point3{0, 0, 0}, c);
        wrong += st.hasValue() ? 0 : 1;
        checkRemoval("V21.3 stationary cutter and plunge: area pi r^2", st, kPiDD * DD(S) * DD(S),
                     4.0 * st.tolerance.length, 2.0 * kPi * S, 1, kPi * S * S, 0.0, S);
        // The slot through a stock 16 S square over [-S, S): the cut is over [0, S).
        const Result3<LayeredSolid> made = extrude(rectR(-8 * S, -8 * S, 8 * S, 8 * S), -S, S);
        if (!CHECK(made.hasValue()))
            continue;
        const LayeredSolid stock = *made.value;
        LayeredSolid s = stock;
        const Result3<std::size_t> r = cutStock(s, pathOf({mv}), {true}, c);
        wrong += r.hasValue() && r.status == Status3::Ok && r.reason == Reason3::None && !(s == stock) ? 0 : 1;
        const double V0 = 512.0 * S * S * S;
        const double want = V0 - (kPi + 8.0) * S * S * S;
        GW("V22.4 a slot at the lower end of the domain", std::fabs(volOf(s) - want),
           volBound(9 * r.tolerance.length, 64 * S + 2 * kPi * S + 8 * S, 2, 256 * S * S, kPi * S * S, S, V0));
        // The standing cutter's removal through removePrism.
        if (st.hasValue()) {
            LayeredSolid s2 = stock;
            const Result3<std::size_t> rp = removePrism(s2, st.value->footprint, st.value->low, st.value->high);
            wrong += rp.hasValue() && !(s2 == stock) ? 0 : 1;
        }
        calls += 5;
    }
    GW("V20.5 cuts at the lower end of the domain (scales 2^-250 to 2^-196) accepted (wrong)",
       static_cast<double>(wrong), 0.0);
    std::printf("V20.5: %ld calls at scales 2^-250 to 2^-196\n", calls);
}

// V20.6: the length tolerance a call reports. cutStock: that of the XY box of the stock and of
// every cutting move grown by the radius, raised to the largest eps a nested operation used; a
// footprint reaching past its grown box across a power of two raises it (the fixture: the
// subtraction of a footprint whose box reaches 2^20 while the box of work stays below).
void t20Tolerance()
{
    setCase("t20Tolerance", 0, 0);
    long wrong = 0;
    // The stock decides: a 2^21 square stock and a small cut near its middle.
    {
        const double H = 0x1p20;
        const LayeredSolid stock = solidOf(extrude(rectR(-H, -H, H, H), -5, 0));
        LayeredSolid s = stock;
        const Result3<std::size_t> r = cutStock(s, pathOf({lineS({0, 0, -1}, {3, 0, -1})}), {true}, flat(1, 2));
        const Result3<Tolerance3> want = tolerances3(Box3{-H, -H, 0, H, H, 0});
        const Result3<Tolerance3> movesOnly = tolerances3(Box3{-1, -1, 0, 4, 1, 0});
        wrong += r.hasValue() && want.hasValue() && r.tolerance.length == want.value->length ? 0 : 1;
        wrong += movesOnly.hasValue() && movesOnly.value->length < want.value->length ? 0 : 1;   // the fixture decides
        wrong += r.tolerance.length >= nestedMost(r) ? 0 : 1;
        // removal: the move's grown box alone.
        const Result3<Removal3> rm = removal(lineS({0, 0, -1}, {3, 0, -1}), flat(1, 2));
        wrong += rm.hasValue() && rm.tolerance.length == movesOnly.value->length ? 0 : 1;
    }
    // A subtraction whose box crosses 2^20: the box of work (stock and grown move) stays below
    // 2^20, where 32 ulp(X) = 2^-28 decides; the footprint's box reaches 2^20 (2^-27).
    {
        const double X = 0x1p20;
        const LayeredSolid stock = solidOf(extrude(rectR(X - 16, -8, X - 4, 8), -5, 0));
        const Point3 a{0x1.ffffde7501963p+19, 0x1.289c60b13462p+1, -1}, b{0x1.ffffec5cf3d0ap+19, -0x1.4d5b38ea7761ep-1, -1};
        const Cutter3 c = flat(0x1.3a30c2f4a0a46p-1, 2);
        LayeredSolid s = stock;
        const Result3<std::size_t> r = cutStock(s, pathOf({lineS(a, b)}), {true}, c);
        const Result3<Box3> mb = bounds3(lineS(a, b));
        double boxEps = 0.0;
        if (CHECK(mb.hasValue())) {
            const Box3 work{X - 16, std::min(-8.0, mb.value->ymin - c.radius), 0,
                            std::max(X - 4, mb.value->xmax + c.radius), std::max(8.0, mb.value->ymax + c.radius), 0};
            boxEps = tolerances3(work).value->length;
        }
        wrong += boxEps == 0x1p-28 ? 0 : 1;
        wrong += r.hasValue() && nestedMost(r) == 0x1p-27 && r.tolerance.length == 0x1p-27 ? 0 : 1;
        // The subtraction is the operation that used it.
        double subMost = 0.0;
        for (const NestedReport& n : r.nested)
            if (n.slab >= 0)
                subMost = std::max(subMost, n.report.eps);
        wrong += subMost == 0x1p-27 ? 0 : 1;
    }
    GW("V20.6 the reported tolerance: the box of the stock and the grown moves, raised to every nested eps (wrong)",
       static_cast<double>(wrong), 0.0);
}

// V20.7: a cutter of radius at most twice the reported length tolerance is accepted and says
// so (reason CutterBelowTolerance with Ok); one a double above is not flagged.
void t20Small()
{
    setCase("t20Small", 0, 0);
    long wrong = 0;
    // A standing cutter at x = 2^40: 32 ulp(2^40) = 2^-7 decides the tolerance.
    {
        const Result3<Removal3> at = removal(Point3{0x1p40, 0, 0}, flat(0x1p-6, 1));
        wrong += at.hasValue() && at.status == Status3::Ok && at.tolerance.length == 0x1p-7 &&
                         at.reason == Reason3::CutterBelowTolerance
                     ? 0
                     : 1;
        const Result3<Removal3> above = removal(Point3{0x1p40, 0, 0}, flat(std::nextafter(0x1p-6, 1.0), 1));
        wrong += above.hasValue() && above.tolerance.length == 0x1p-7 && above.reason == Reason3::None ? 0 : 1;
    }
    // A cutter of 1e-9 in a stock of 2e6: Ok, flagged, the stock unchanged or cut within its
    // tolerance; the same cutter in a stock of 20 cuts and is not flagged.
    {
        const LayeredSolid big = solidOf(extrude(rectR(-1e6, -1e6, 1e6, 1e6), -5, 0));
        LayeredSolid s = big;
        const Path3 p = pathOf({lineS({0, 0, -1}, {10, 0, -1})});
        const Result3<std::size_t> r = cutStock(s, p, {true}, flat(1e-9, 1));
        wrong += r.hasValue() && r.status == Status3::Ok && r.reason == Reason3::CutterBelowTolerance ? 0 : 1;
        const Result3<Removal3> rm = removal(lineS({0, 0, -1}, {10, 0, -1}), flat(1e-9, 1));
        // Its own box (half diagonal about 5): eps 2^-29, 2 eps above 1e-9.
        wrong += rm.hasValue() && rm.tolerance.length == 0x1p-29 && rm.reason == Reason3::CutterBelowTolerance ? 0 : 1;
        const LayeredSolid small = solidOf(extrude(rectR(-10, -10, 10, 10), -5, 0));
        LayeredSolid s2 = small;
        const Result3<std::size_t> r2 = cutStock(s2, p, {true}, flat(1e-6, 1));
        wrong += r2.hasValue() && r2.reason == Reason3::None && !(s2 == small) ? 0 : 1;
    }
    GW("V20.7 a cutter radius at most 2 eps is accepted and flagged CutterBelowTolerance (wrong)",
       static_cast<double>(wrong), 0.0);
}

// ---- V23: transactions, reports, caps, the primitive, threads.

void t23Transactions()
{
    setCase("t23Transactions", 0, 0);
    const LayeredSolid stock = solidOf(makeLayeredSolid(Frame3(), {{-6, -3, rectR(0, 0, 10, 10)}, {-3, 0, discR(5, 5, 5)}}));
    const Path3 p = pathOf({lineS({2, 2, -2}, {8, 2, -2}), lineS({8, 2, -2}, {8, 2, 1}), lineS({8, 2, 1}, {2, 8, 1}),
                            lineS({2, 8, 1}, {2, 8, -4}), arcS({2, 8, -4}, {8, 8, -4}, {5, 8, 0}, true)});
    const std::vector<bool> flags{true, false, false, true, true};
    const Cutter3 c = flat(1, 2);
    LayeredSolid clean = stock;
    const Result3<std::size_t> ok = cutStock(clean, p, flags, c);
    long wrong = 0;
    wrong += ok.hasValue() && ok.status == Status3::Ok && !(clean == stock) ? 0 : 1;
    // V23.1: an injected failure in the footprint of each cutting move.
    long injected = 0;
    for (std::int64_t mv : {0, 3, 4}) {
        for (Status st : {Status::Fallback, Status::InvalidInput, Status::Repaired}) {
            detail3::SweepFaultForTest f;
            f.move = mv;
            f.status = st;
            detail3::setSweepFaultForTest(f);
            LayeredSolid s = stock;
            const Result3<std::size_t> r = cutStock(s, p, flags, c);
            detail3::setSweepFaultForTest(detail3::SweepFaultForTest());
            ++injected;
            if (st == Status::Repaired) {
                wrong += r.hasValue() && r.status == Status3::Repaired && s == clean ? 0 : 1;
                continue;
            }
            const Reason3 want = st == Status::Fallback ? Reason3::NestedFallback : Reason3::NestedInvalidInput;
            wrong += refusedAs(r, Status3::NumericFailure, want) && r.operation == mv && r.segment == mv && s == stock ? 0 : 1;
            bool found = false;
            for (const NestedReport& n : r.nested)
                found = found || (n.operation == mv && n.report.status == st);
            wrong += found ? 0 : 1;
        }
        // An allocation failure there.
        detail3::SweepFaultForTest f;
        f.move = mv;
        f.badAlloc = true;
        detail3::setSweepFaultForTest(f);
        LayeredSolid s = stock;
        bool thrown = false;
        try {
            (void)cutStock(s, p, flags, c);
        } catch (const std::bad_alloc&) {
            thrown = true;
        }
        detail3::setSweepFaultForTest(detail3::SweepFaultForTest());
        wrong += thrown && s == stock ? 0 : 1;
    }
    GW("V23.1 an injected failure in a move's footprint publishes nothing and names it (wrong)", static_cast<double>(wrong), 0.0);
    std::printf("V23.1: %ld injected failures\n", injected);
    // V23.2: a failure in the subtraction (the layered hook: the interval of every Boolean) names
    // the first cutting move and the interval; caps.
    long w2 = 0;
    for (std::int64_t k = 0; k < 3; ++k) {
        detail3::LayeredFaultForTest f;
        f.slab = k;
        f.status = Status::Fallback;
        detail3::setLayeredFaultForTest(f);
        LayeredSolid s = stock;
        const Result3<std::size_t> r = cutStock(s, p, flags, c);
        detail3::setLayeredFaultForTest(detail3::LayeredFaultForTest());
        w2 += refusedAs(r, Status3::NumericFailure, Reason3::NestedFallback) && r.operation == 0 && r.segment == 0 &&
                      r.slab == k && s == stock
                  ? 0
                  : 1;
    }
    {
        const std::int64_t n = static_cast<std::int64_t>(clean.size());
        Limits3 lim;
        lim.slabs = n;
        LayeredSolid s = stock;
        w2 += cutStock(s, p, flags, c, Options3(), lim).hasValue() && s == clean ? 0 : 1;
        lim.slabs = n - 1;
        LayeredSolid s2 = stock;
        const Result3<std::size_t> below = cutStock(s2, p, flags, c, Options3(), lim);
        w2 += !below.hasValue() && below.status == Status3::ResourceLimit && below.operation >= 0 && s2 == stock ? 0 : 1;
        Limits3 lb;
        lb.bytes = storedBytes(clean);
        // The cap applies to the stock after each move: the largest intermediate stock decides.
        LayeredSolid s3 = stock;
        std::int64_t most = storedBytes(stock);
        for (std::size_t i = 0; i < p.size(); ++i) {
            if (!flags[i])
                continue;
            std::vector<bool> only(p.size(), false);
            for (std::size_t j = 0; j <= i; ++j)
                only[j] = flags[j];
            LayeredSolid t = stock;
            if (cutStock(t, p, only, c).hasValue())
                most = std::max(most, storedBytes(t));
        }
        lb.bytes = most;
        w2 += cutStock(s3, p, flags, c, Options3(), lb).hasValue() ? 0 : 1;
        lb.bytes = most - 1;
        LayeredSolid s4 = stock;
        const Result3<std::size_t> bb = cutStock(s4, p, flags, c, Options3(), lb);
        w2 += !bb.hasValue() && bb.status == Status3::ResourceLimit && s4 == stock ? 0 : 1;
    }
    // Every report of the clean batch: the disc (-1) or a cutting move; one footprint each.
    {
        std::vector<int> per(p.size(), 0);
        for (const NestedReport& nr : ok.nested)
            if (nr.operation >= 0 && nr.slab == -1)
                ++per[static_cast<std::size_t>(nr.operation)];
        for (std::size_t i = 0; i < p.size(); ++i)
            w2 += per[i] == (flags[i] ? 1 : 0) ? 0 : 1;
    }
    GW("V23.2 subtraction failures name move and interval; caps; reports per move (wrong)", static_cast<double>(w2), 0.0);
    // V23.3: removePrism.
    long w3 = 0;
    {
        const double nan = std::numeric_limits<double>::quiet_NaN();
        const Region fp = discR(5, 5, 2);
        LayeredSolid s = stock;
        w3 += refusedAs(removePrism(s, fp, nan, 0), Status3::InvalidInput, Reason3::NonFinite) && s == stock ? 0 : 1;
        w3 += refusedAs(removePrism(s, fp, 0, 0), Status3::InvalidInput, Reason3::BadParameter) && s == stock ? 0 : 1;
        w3 += refusedAs(removePrism(s, fp, -1, 0x1p251), Status3::InvalidInput, Reason3::OutsideDomain) && s == stock ? 0 : 1;
        Path bad = rect(0, 0, 1, 1);
        bad.v[1].p.x = nan;
        w3 += refusedAs(removePrism(s, makeRegion(bad), -1, 0), Status3::InvalidInput, Reason3::UnusableRegion) && s == stock ? 0 : 1;
        const Result3<std::size_t> emptyCut = removePrism(s, Region(), -1, 0);
        w3 += emptyCut.hasValue() && s == stock ? 0 : 1;
        const Result3<std::size_t> rp = removePrism(s, fp, -4, -1);
        const Result3<LayeredSolid> ref = subtract(stock, solidOf(extrude(fp, -4, -1)));
        w3 += rp.hasValue() && ref.hasValue() && s == *ref.value ? 0 : 1;
        detail3::LayeredFaultForTest f;
        f.slab = 1;
        f.status = Status::Fallback;
        detail3::setLayeredFaultForTest(f);
        LayeredSolid s2 = stock;
        const Result3<std::size_t> failed = removePrism(s2, fp, -4, -1);
        detail3::setLayeredFaultForTest(detail3::LayeredFaultForTest());
        w3 += refusedAs(failed, Status3::NumericFailure, Reason3::NestedFallback) && failed.slab == 1 && s2 == stock ? 0 : 1;
        LayeredSolid other(*makeFrame(Point3{0, 0, 1}, Vector3{0, 0, 1}, Vector3{1, 0, 0}).value);
        const Result3<std::size_t> mism = removePrism(other, fp, -4, -1);
        w3 += mism.hasValue() ? 0 : 1;   // the prism takes the stock's frame
    }
    GW("V23.3 removePrism: refusals, transaction, the subtraction of a prism (wrong)", static_cast<double>(w3), 0.0);
}

std::vector<double> workload(std::uint64_t seed, const Pool& pool)
{
    std::vector<double> out;
    Rng rng(seed);
    for (int i = 0; i < 6; ++i) {
        Rng r = rng.fork(static_cast<std::uint64_t>(i));
        LayeredSolid s = randomStock(r, pool);
        std::vector<bool> cutting;
        const Path3 path = randomPath(r, cutting);
        const Result3<std::size_t> res = cutStock(s, path, cutting, flat(r.uniform(0.2, 3), r.uniform(0.3, 4)));
        out.push_back(res.hasValue() ? static_cast<double>(*res.value) : -1.0);
        out.push_back(volOf(s));
        for (const Slab3& x : s.slabs()) {
            out.push_back(x.zLow);
            out.push_back(x.zHigh);
            for (const Contour& ct : x.region.contours())
                for (const Vertex& v : ct.path.v) {
                    out.push_back(v.p.x);
                    out.push_back(v.p.y);
                    out.push_back(v.bulge);
                }
        }
    }
    return out;
}

void t23Threads(std::uint64_t seed, const Pool& pool)
{
    setCase("t23Threads", seed, 0);
    const std::vector<double> one = workload(seed, pool);
    const std::vector<double> again = workload(seed, pool);
    GW("V23.4 the same calls twice give the same bits (differing)", one == again ? 0.0 : 1.0, 0.0);
    std::vector<std::vector<double>> results(8);
    std::vector<std::thread> threads;
    for (int i = 0; i < 8; ++i)
        threads.emplace_back([&results, &pool, i, seed] {
            for (int rep = 0; rep < 2; ++rep)
                results[static_cast<std::size_t>(i)] = workload(seed, pool);
        });
    for (std::thread& t : threads)
        t.join();
    long differ = 0;
    for (const std::vector<double>& x : results)
        differ += x == one ? 0 : 1;
    GW("V23.4 8 threads give the results of one (differing)", static_cast<double>(differ), 0.0);
}

} // namespace

int main(int argc, char** argv)
{
    const camclip::test::Args args = camclip::test::parseArgs(argc, argv, 20261517, 300);
    const Pool pool = makePool();
    t20Validation();
    t21Closed(args.seed, args.count);
    t21Centreline(args.seed + 1, 10 * args.count);
    t21Collapsed(args.seed + 4, 10 * args.count);
    t22Fixed();
    t20Scale();
    t20Tolerance();
    t20Small();
    t22Random(args.seed + 2, args.count, pool);
    t23Transactions();
    t23Threads(args.seed + 3, pool);
    camclip::test::setContext("");
    printWorst();
    return camclip::test::finish();
}
