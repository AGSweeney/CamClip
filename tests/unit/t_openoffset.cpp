// CamClip v1. SPDX-License-Identifier: MIT
//
// Open offsets (G4 G5 G7, P9 P12):
// offsetOpen of open paths, bands and points, offsetSide, and the miter and square
// joins of offsetOpen. Every offsetOpen result is checked for P4 (structure), the policy
// (Ok at attempt 0, no tie, no doubtful face, no rejected edge) and P9 (every result segment at
// 11 points within [w, w + 6 eps] of the paths, brute force; with safeSide = false within
// w +/- 3 eps); the closed forms and the cases named below also against the exact band
// (openoffset_oracle.h, P12: xor area under 8 eps times the perimeters of the two).
//
//   OO1  closed forms in 8 orientations at the scales 2^-4, 1 and 2^6: a segment (a stadium), an
//        arc, a point (a disc; G7: one circle about the point, radius within 3/2 eps of
//        w + 4 eps), a circle as a band (an annulus), two crossing segments (a plus); areas in the
//        Steiner brackets [S(w), S(w + 6 eps)]; caps tagged Cap, offsets Offset.
//   OO2  points: a one-point path, a path whose points lie within eps / 2 of each other, several
//        points and a point with a segment: discs and their union, P12.
//   OO3  self-crossing paths: a figure eight, a star polyline, a spiral of arcs that crosses
//        itself, a path that retraces itself (A-B-A equals the band of A-B), an interior cusp,
//        paths that cross each other; P12 on each.
//   OO4  bands: the band of a simple loop equals offset(R, +w) minus offset(R, -w) (xor under
//        8 eps times the perimeter); open and closed paths together; safeSide = false.
//   OO5  offsetSide closed forms: a line (both sides), an L corner on its convex side (line, join
//        arc, line) and its concave side (two lines trimmed at the corner point), a groove
//        narrower than 2 |delta| (the bottom dropped, its tag reported), delta = 0, a point, the
//        order and direction of the pieces. S3 is not empty: on the line and on the convex
//        side of the L every point of the elementary offset is at distance d from the source (a
//        point of the true one-sided offset), so every sample of it is asked for.
//   OO6  lathe profiles (genLatheProfile): offsetSide on both sides at tool radii 0.2 to 3 mm
//        against the definition (openoffset_oracle.h, sideChecks: S1 the distance band, S2 the
//        side, S3 completeness, S4 order and direction, S5 dropped segments), and offsetOpen of
//        each profile with P12.
//   OO7  miter and square joins of offsetOpen: an L path, its corner at the closed form; the
//        miter limit; never closer than w (P9 lower bound); an interior cusp (A-B-A) squared in
//        all 8 orientations, and offsetSide past a cusp the same in all 8.
//   OO8  refused input and edge values: NaN, negative and infinite half widths, offsetSide of a
//        closed path, empty input, w = 0, w <= 3 eps without safeSide.
//   OO9  drawings: every contour of bird1 and bird2 (sample directory) as a band at 0.25 mm and
//        the main outline of bird1 opened at one vertex, offsetSide of it both ways at 0.5 mm;
//        P9 on a stride of the result; also at 1 mm and 5 mm, and the outline of Breakme both ways
//        at 1 mm.
//   OO10 G14: determinism, and exactness under scaling by 2^k, of offsetOpen (each join type)
//        and offsetSide (both sides) on lathe profiles, a self-crossing path with arcs, a band.
//   OO11 pencils (item 1): a densely flattened arc offset at its
//        radius with each join, and a 3000-gon shrunk by its radius: clean, quick, the area.
//   OO12 the main outline of bird1 as a band at 1.5, 2 and 3 mm: equal to offset(R, +w)
//        minus offset(R, -w), its hole kept.
//   OO13 the offsetSide cases of the million-case fuzz run: dropped of a chorded arc
//        (each source segment once, S5), and an offset covered to its end by 0.31 eps (dropped).
//
// Every offsetOpen result is also checked for G2 and G7 on its arcs; every offsetSide result for
// S1 to S6, P4 of its pieces, and G2 and G7 on their arcs (openoffset_oracle.h).
//
// Arguments: seed, count (random cases of OO3 and OO6).

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "../unit/boolean_oracle.h"
#include "../unit/offset_oracle.h"
#include "../unit/openoffset_oracle.h"
#include "camclip/boolean.h"
#include "camclip/measure.h"
#include "camclip/offset.h"
#include "camclip/openoffset.h"
#include "check.h"
#include "dxfmin.h"
#include "gen.h"
#include "timing.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;
using offsetcheck::mkpt;

namespace {

const double kPi = 3.14159265358979323846;

boolcheck::P4Counts g4;
long g_results = 0, g_notClean = 0, g_p12 = 0, g_side = 0, g_arcs = 0;

OffsetOptions exactOpt(bool safe = true)
{
    OffsetOptions o;
    o.check = OffsetCheck::Exact;
    o.safeSide = safe;
    return o;
}

bool clean(const Report& r)
{
    return r.status == Status::Ok && r.attempt == 0 && r.fanTies == 0 && r.doubtfulFaces == 0 &&
           r.rejectedEdges == 0;
}

std::string statusText(const Report& r)
{
    return "status " + std::to_string(static_cast<int>(r.status)) + " attempt " + std::to_string(r.attempt) +
           " doubtful " + std::to_string(r.doubtfulFaces) + " rejected " + std::to_string(r.rejectedEdges) + " ties " +
           std::to_string(r.fanTies);
}

Path openPath(const std::vector<Point>& pts, const std::vector<double>& bulges = {})
{
    Path p;
    p.closed = false;
    for (std::size_t i = 0; i < pts.size(); ++i) {
        camclip::Vertex v;
        v.p = pts[i];
        v.bulge = i < bulges.size() ? bulges[i] : 0.0;
        p.v.push_back(v);
    }
    return p;
}

Paths stampAll(const Paths& ps)
{
    Paths out;
    for (std::size_t i = 0; i < ps.size(); ++i)
        out.push_back(stamped(ps[i], static_cast<std::int32_t>(i)));
    return out;
}

// P4, the policy, P9 and (optionally) P12 on one offsetOpen result.
void checkOpen(const std::string& name, const Paths& paths, const Region& out, const Report& rep, double w, bool safe,
               bool p12, std::size_t stride = 1)
{
    ++g_results;
    if (!clean(rep))
        ++g_notClean;
    CHECK_MSG(clean(rep), name + ": report not clean (" + statusText(rep) + ")");
    const long f0 = g4.faults();
    boolcheck::checkStructure(out, rep.eps, g4);
    CHECK_MSG(g4.faults() == f0, name + ": P4");
    CHECK_MSG(!out.empty(), name + ": empty");
    const offsetcheck::SourceDistance sd(openoffsetcheck::distanceSource(paths));
    offsetcheck::P9Stats st;
    const double lo = safe ? 0.0 : -3.0, hi = safe ? 6.0 : 3.0;
    if (stride <= 1) {
        offsetcheck::p9(out, sd, w, rep.eps, lo, hi, st);
    } else {
        // A stride of the result's segments (the drawings).
        Paths sel;
        std::size_t idx = 0;
        for (const Contour& c : out.contours())
            for (std::size_t i = 0; i < refSegmentCount(c.path); ++i, ++idx)
                if (idx % stride == 0) {
                    Path s;
                    s.closed = false;
                    s.v.push_back(c.path.v[i]);
                    camclip::Vertex e;
                    e.p = c.path.v[(i + 1) % c.path.v.size()].p;
                    s.v.push_back(e);
                    sel.push_back(s);
                }
        const double ad = w;
        for (const Path& s : sel)
            for (int k = 0; k <= 10; ++k) {
                const Point p = refPointOn(s, 0, k / 10.0);
                const double m = static_cast<double>((sd(p, ad + (hi + 64.0) * rep.eps) - ad) / rep.eps);
                ++st.points;
                st.worstLo = std::min(st.worstLo, m);
                st.worstHi = std::max(st.worstHi, m);
                st.below += m < lo;
                st.above += m > hi;
            }
    }
    CHECK_MSG(st.below == 0 && st.above == 0,
              name + ": P9 " + std::to_string(st.worstLo) + " .. " + std::to_string(st.worstHi));
    if (st.points > 0) {
        if (safe) {
            GUARANTEE_AT_LEAST("G4 P9 open (distance - w) / eps, safeSide", st.worstLo, 0.0);
            GUARANTEE("G5 P9 open (distance - w) / eps, safeSide", st.worstHi, 6.0);
        } else {
            GUARANTEE_AT_LEAST("G6 P9 open (distance - w) / eps, no safeSide", st.worstLo, -3.0);
            GUARANTEE("G6 P9 open (distance - w) / eps, no safeSide, upper", st.worstHi, 3.0);
        }
    }
    {
        openoffsetcheck::ArcStats as;
        openoffsetcheck::arcChecks(out, paths, w + (safe ? 4.0 * rep.eps : rep.bias), rep.eps, as);
        CHECK_MSG(as.g2Faults == 0 && as.g7Faults == 0,
                  name + ": G2 / G7 worst " + std::to_string(as.worstG2) + " / " + std::to_string(as.worstG7));
        if (as.arcs > 0) {
            GUARANTEE("G2 offsetOpen arc ends from arcOf centre, units of 2 ulp r + 4 ulp xy", as.worstG2, 1.0);
            GUARANTEE("G7 offsetOpen arc from its exact offset circle or join circle, eps", as.worstG7, 1.5);
        }
        openoffsetcheck::LineTagStats ls;
        openoffsetcheck::lineTagChecks(out, paths, w + (safe ? 4.0 * rep.eps : rep.bias), rep.eps, ls);
        CHECK_MSG(ls.faults == 0, name + ": G7 line tags worst " + std::to_string(ls.worst));
        if (ls.lines > 0)
            GUARANTEE("G7 T offsetOpen line from the set its tag names (offset or join circle), eps", ls.worst, 1.5);
        CHECK_MSG(ls.chordFaults == 0, name + ": G7 line tags of a chorded arc worst " + std::to_string(ls.chordWorst));
        if (ls.chordLines > 0)
            GUARANTEE("G7 T offsetOpen line of an arc above Rmax from distance d to the arc, eps", ls.chordWorst, 2.0);
        g_arcs += as.arcs;
    }
    if (p12) {
        const double d = w + (safe ? 4.0 * rep.eps : rep.bias);
        Report rr;
        const Region ref = openoffsetcheck::openReference(openoffsetcheck::distanceSource(paths), d, &rr);
        CHECK_MSG(rr.status == Status::Ok, name + ": the reference band");
        const double per = offsetcheck::perimeter(out) + offsetcheck::perimeter(ref);
        const double x = offsetcheck::xorArea(out, ref) / (rep.eps * std::max(per, 1e-300));
        CHECK_MSG(x <= 8.0, name + ": P12 " + std::to_string(x));
        GUARANTEE("P12 open xor(offsetOpen, exact band) / (eps perimeter)", x, 8.0);
        ++g_p12;
    }
}

// The Steiner bracket of an area: S(w) <= area <= S(w + 6 eps) (safeSide, d = w + 4 eps).
void bracket(const std::string& name, double area, double lo, double hi)
{
    const double tol = 1e-12 * std::max(1.0, std::fabs(hi));
    CHECK_MSG(area >= lo - tol && area <= hi + tol,
              name + ": area " + std::to_string(area) + " outside [" + std::to_string(lo) + ", " + std::to_string(hi) + "]");
    GUARANTEE("OO1 area outside its Steiner bracket, relative", std::max(lo - area, area - hi) / std::max(1.0, hi), 0.0);
}

Path xform(const Path& p, int o, int s) { return scalePow2(orient8(p, o), s); }

// ---- OO1.

void oo1()
{
    for (int o = 0; o < 8; ++o)
        for (const int s : {-4, 0, 6}) {
            const double k = std::ldexp(1.0, s);
            const std::string at = " o" + std::to_string(o) + " s" + std::to_string(s);
            // A segment of length 10: S(x) = 20 x + pi x^2.
            {
                const Path P = stamped(xform(openPath({mkpt(1, 2), mkpt(11, 2)}), o, s), 0);
                const double w = 1.5 * k;
                Report rep;
                const Region O = offsetOpen(P, w, exactOpt(), &rep);
                checkOpen("OO1 segment" + at, {P}, O, rep, w, true, o == 0);
                const double e = rep.eps, L = 10 * k;
                bracket("OO1 segment" + at, O.area(), 2 * w * L + kPi * w * w,
                        2 * (w + 6 * e) * L + kPi * (w + 6 * e) * (w + 6 * e));
                long caps = 0, offs = 0;
                for (const Contour& c : O.contours())
                    for (const camclip::Vertex& v : c.path.v) {
                        caps += v.tag.kind == SegKind::Cap;
                        offs += v.tag.kind == SegKind::Offset;
                    }
                CHECK_MSG(O.size() == 1 && caps >= 2 && offs == 2, "OO1 segment" + at + ": one loop, two caps, two offsets");
            }
            // An arc of radius 5 and a quarter turn, w = 1: S(x) = 2 x L + pi x^2 (x < r).
            {
                const Path P = stamped(xform(openPath({mkpt(5, 0), mkpt(0, 5)}, {std::tan(kPi / 8)}), o, s), 0);
                const double w = 1.0 * k;
                Report rep;
                const Region O = offsetOpen(P, w, exactOpt(), &rep);
                checkOpen("OO1 arc" + at, {P}, O, rep, w, true, o == 0);
                const double e = rep.eps, L = 5 * k * kPi / 2;
                bracket("OO1 arc" + at, O.area(), 2 * w * L + kPi * w * w,
                        2 * (w + 6 * e) * L + kPi * (w + 6 * e) * (w + 6 * e));
                long arcs = 0;
                for (const Contour& c : O.contours())
                    for (std::size_t i = 0; i < c.path.v.size(); ++i)
                        if (c.path.v[i].tag.kind == SegKind::Offset)
                            arcs += c.path.v[i].bulge != 0.0;
                CHECK_MSG(arcs == 2, "OO1 arc" + at + ": both offsets are arcs");
            }
            // A point: a disc about it (G7).
            {
                Path P;
                P.v.push_back(camclip::Vertex());
                P.v[0].p = orient8(mkpt(3 * k, -2 * k), o);
                const double w = 0.75 * k;
                Report rep;
                const Region O = offsetOpen(P, w, exactOpt(), &rep);
                checkOpen("OO1 point" + at, {P}, O, rep, w, true, o == 0);
                CHECK_MSG(O.size() == 1, "OO1 point: one loop");
                const double e = rep.eps;
                for (const Contour& c : O.contours())
                    for (std::size_t i = 0; i < c.path.v.size(); ++i) {
                        ArcInfo a;
                        const bool isArc = arcOf(c.path, i, a);
                        CHECK_MSG(isArc, "OO1 point: arcs only");
                        if (!isArc)
                            continue;
                        const double dc = std::hypot(a.centre.x - P.v[0].p.x, a.centre.y - P.v[0].p.y);
                        GUARANTEE("G7 OO1 disc: centre from the point, eps", dc / e, 1.5);
                        GUARANTEE("G7 OO1 disc: radius from w + 4 eps, eps", std::fabs(a.radius - (w + 4 * e)) / e, 1.5);
                        CHECK_MSG(c.path.v[i].tag.kind == SegKind::Cap, "OO1 point: tagged Cap");
                    }
            }
            // A circle of radius 4 as a band of half width 1: an annulus, 4 pi R x.
            {
                const Path P = stamped(xform(genCircle(mkpt(0, 0), 4), o, s), 0);
                const double w = 1.0 * k, R = 4 * k;
                Report rep;
                const Region O = offsetOpen(P, w, exactOpt(), &rep);
                checkOpen("OO1 band" + at, {P}, O, rep, w, true, o == 0);
                const double e = rep.eps;
                bracket("OO1 band" + at, O.area(), 4 * kPi * R * w, 4 * kPi * R * (w + 6 * e));
                CHECK_MSG(O.size() == 2, "OO1 band: a loop and a hole");
            }
            // Two segments of length 20 crossing at their middles: 2 S(x) - (2 x)^2.
            {
                const Paths P = stampAll({xform(openPath({mkpt(-10, 0), mkpt(10, 0)}), o, s),
                                          xform(openPath({mkpt(0, -10), mkpt(0, 10)}), o, s)});
                const double w = 2.0 * k, L = 20 * k;
                Report rep;
                const Region O = offsetOpen(P, w, exactOpt(), &rep);
                checkOpen("OO1 plus" + at, P, O, rep, w, true, o == 0);
                const double e = rep.eps;
                auto S = [&](double x) { return 2 * (2 * x * L + kPi * x * x) - 4 * x * x; };
                bracket("OO1 plus" + at, O.area(), S(w), S(w + 6 * e));
            }
        }
}

// ---- OO2.

void oo2()
{
    // A path whose points lie within eps / 2 of one another is its first point.
    {
        Path P = openPath({mkpt(1, 1), mkpt(1 + 1e-17, 1), mkpt(1, 1 + 1e-17)});
        Report rep;
        const Region O = offsetOpen(P, 0.5, exactOpt(), &rep);
        checkOpen("OO2 collapsed path", {P}, O, rep, 0.5, true, true);
        const double e = rep.eps;
        bracket("OO2 collapsed path", O.area(), kPi * 0.25, kPi * (0.5 + 6 * e) * (0.5 + 6 * e));
    }
    // Points: separate, overlapping, with a segment.
    {
        Paths P(3);
        for (int i = 0; i < 3; ++i) {
            P[static_cast<std::size_t>(i)].v.push_back(camclip::Vertex());
            P[static_cast<std::size_t>(i)].v[0].p = mkpt(i * 1.5, 0.3 * i);
        }
        Report rep;
        const Region O = offsetOpen(P, 1.0, exactOpt(), &rep);
        checkOpen("OO2 three points", P, O, rep, 1.0, true, true);
        CHECK_MSG(O.size() == 1, "OO2 three overlapping discs are one loop");
        P.push_back(openPath({mkpt(5, 5), mkpt(8, 6)}));
        P.push_back(Path());
        P.back().v.push_back(camclip::Vertex());
        P.back().v[0].p = mkpt(20, 0);
        const Region O2 = offsetOpen(P, 1.0, exactOpt(), &rep);
        checkOpen("OO2 points and a segment", P, O2, rep, 1.0, true, true);
        CHECK_MSG(O2.size() == 3, "OO2 three separate parts");
    }
}

// ---- OO3.

void oo3(long count, std::uint64_t seed)
{
    struct Named {
        std::string name;
        Paths       p;
        double      w;
    };
    std::vector<Named> cases;
    // A figure eight of lines.
    cases.push_back({"figure eight", {openPath({mkpt(0, 0), mkpt(10, 10), mkpt(10, 0), mkpt(0, 10), mkpt(0, 1)})}, 0.8});
    // A star polyline: five crossings.
    {
        std::vector<Point> s;
        for (int i = 0; i <= 5; ++i) {
            const double a = kPi / 2 + i * 4 * kPi / 5;
            s.push_back(mkpt(10 * std::cos(a), 10 * std::sin(a)));
        }
        cases.push_back({"star", {openPath(s)}, 1.25});
    }
    // A spiral of half-turn arcs (ends on the x axis at 1, -1.6, 2.2, ...) and a line across it.
    {
        std::vector<Point> s;
        std::vector<double> b;
        for (int i = 0; i < 6; ++i) {
            const double r = 1.0 + 0.6 * i;
            s.push_back(mkpt(i % 2 == 0 ? r : -r, 0));
            b.push_back(1.0);
        }
        b.back() = 0.0;
        s.push_back(mkpt(-30, 3));
        b.push_back(0.0);
        s.push_back(mkpt(30, -2));
        cases.push_back({"spiral crossing", {openPath(s, b)}, 0.6});
    }
    // A path that retraces itself, and an interior cusp with an arc.
    cases.push_back({"retrace", {openPath({mkpt(0, 0), mkpt(10, 3), mkpt(0, 0)})}, 1.0});
    // The arc leaves (10, 0) along -x, tangent to the line it came in on: a cusp.
    cases.push_back({"cusp", {openPath({mkpt(0, 0), mkpt(10, 0), mkpt(7, -3)}, {0.0, std::tan(kPi / 8)})}, 0.7});
    // Paths crossing each other, one with arcs.
    cases.push_back({"crossing paths",
                     {openPath({mkpt(-5, -5), mkpt(5, 5), mkpt(5, -5)}, {0.3, -0.5}), openPath({mkpt(-6, 2), mkpt(6, 1)}),
                      openPath({mkpt(0, -8), mkpt(1, 8)}, {0.2})},
                     0.9});
    // A narrow zig-zag whose bands overlap (w above half the pitch).
    {
        std::vector<Point> z;
        for (int i = 0; i < 12; ++i)
            z.push_back(mkpt(i * 0.8, (i % 2) * 5.0));
        cases.push_back({"zig-zag", {openPath(z)}, 0.7});
    }
    for (const Named& c : cases) {
        const Paths P = stampAll(c.p);
        Report rep;
        const Region O = offsetOpen(P, c.w, exactOpt(), &rep);
        checkOpen("OO3 " + c.name, P, O, rep, c.w, true, true);
    }
    // The retraced path gives the band of its first leg.
    {
        Report r1, r2;
        const Region A = offsetOpen(openPath({mkpt(0, 0), mkpt(10, 3), mkpt(0, 0)}), 1.0, exactOpt(), &r1);
        const Region B = offsetOpen(openPath({mkpt(0, 0), mkpt(10, 3)}), 1.0, exactOpt(), &r2);
        const double x = offsetcheck::xorArea(A, B) / (r1.eps * offsetcheck::perimeter(B));
        GUARANTEE("OO3 retraced path against its first leg, xor / (eps perimeter)", x, 8.0);
    }
    // Random self-crossing paths with arcs, w from 0.02 to 2 of a 20-wide box.
    Rng base(seed);
    for (long k = 0; k < count; ++k) {
        Rng rng = base.fork(static_cast<std::uint64_t>(k) + 1000);
        Box b;
        b.xmin = -10;
        b.ymin = -10;
        b.xmax = 10;
        b.ymax = 10;
        const Path P = stamped(randomOpenPath(rng, rng.range(2, 30), b, rng.uniform(0.0, 0.6), 0.8), 0);
        const double w = std::exp(rng.uniform(std::log(0.02), std::log(2.0)));
        const bool safe = rng.uniform() < 0.75;
        Report rep;
        const Region O = offsetOpen(P, w, exactOpt(safe), &rep);
        checkOpen("OO3 random " + std::to_string(k), {P}, O, rep, w, safe, safe);
    }
}

// ---- OO4.

void oo4()
{
    const std::vector<Path> loops = {genRect(0, 0, 10, 6), genRoundedRect(mkpt(0, 0), 8, 5, 2),
                                     genRegularPolygon(7, mkpt(1, 1), 6, 0.2), genSlot(mkpt(0, 0), 10, 4)};
    for (std::size_t i = 0; i < loops.size(); ++i) {
        const Path P = stamped(loops[i], 0);
        for (const double w : {0.3, 1.0}) {
            Report rep;
            const Region O = offsetOpen(P, w, exactOpt(), &rep);
            const std::string name = "OO4 band " + std::to_string(i) + " w " + std::to_string(w);
            checkOpen(name, {P}, O, rep, w, true, true);
            const Region R = makeRegion({P});
            const Region G = offset(R, w, exactOpt()), S = offset(R, -w, exactOpt());
            const Region D = subtract(G, S);
            const double x = offsetcheck::xorArea(O, D) / (rep.eps * offsetcheck::perimeter(O));
            GUARANTEE("OO4 band against offset(R, w) minus offset(R, -w), xor / (eps perimeter)", x, 8.0);
        }
    }
    // Open and closed paths together, and without safeSide.
    {
        const Paths P = stampAll({genCircle(mkpt(0, 0), 3), openPath({mkpt(-6, 0), mkpt(6, 0.5)}, {0.1})});
        for (const bool safe : {true, false}) {
            Report rep;
            const Region O = offsetOpen(P, 0.5, exactOpt(safe), &rep);
            checkOpen(std::string("OO4 circle and path") + (safe ? "" : " no safeSide"), P, O, rep, 0.5, safe, safe);
        }
    }
}

// ---- OO5.

void sideCase(const std::string& name, const Path& P, double delta, bool safe, openoffsetcheck::SideStats& total,
              SideOffset* keep = nullptr, std::size_t stride = 1)
{
    Report rep;
    const SideOffset so = offsetSide(P, delta, exactOpt(safe), &rep);
    ++g_side;
    CHECK_MSG(rep.status == Status::Ok && so.status == Status::Ok, name + ": " + statusText(rep));
    openoffsetcheck::SideStats s;
    openoffsetcheck::sideChecks(P, delta, so, rep.eps, safe, s, stride);
    CHECK_MSG(s.below == 0 && s.above == 0,
              name + ": S1 " + std::to_string(s.worstLo) + " .. " + std::to_string(s.worstHi));
    CHECK_MSG(s.offSide == 0, name + ": S2 " + std::to_string(s.offSide) + " points off the side, worst " +
                                  std::to_string(s.worstOff) + " eps");
    CHECK_MSG(s.missed == 0, name + ": S3 " + std::to_string(s.missed) + " samples missed, worst " +
                                 std::to_string(s.worstMiss) + " eps");
    CHECK_MSG(s.orderFaults == 0, name + ": S4 order or direction");
    CHECK_MSG(s.droppedFaults == 0, name + ": S5 dropped");
    if (s.points > 0) {
        if (safe) {
            GUARANTEE_AT_LEAST("G4 S1 offsetSide (distance - |delta|) / eps, safeSide", s.worstLo, 0.0);
            GUARANTEE("G5 S1 offsetSide (distance - |delta|) / eps, safeSide", s.worstHi, 6.0);
        } else {
            GUARANTEE_AT_LEAST("G6 S1 offsetSide (distance - |delta|) / eps, no safeSide", s.worstLo, -3.0);
            GUARANTEE("G6 S1 offsetSide (distance - |delta|) / eps, no safeSide, upper", s.worstHi, 3.0);
        }
        GUARANTEE("S2 offsetSide piece from the elementary offset of its side, eps", s.worstOff, 4.0);
    }
    if (s.validSamples > 0)
        GUARANTEE("S3 offsetSide point of the true one-sided offset from the pieces, eps", s.worstMiss, 6.0);
    GUARANTEE("S4 offsetSide order or direction faults", static_cast<double>(s.orderFaults), 0.0);
    GUARANTEE("S5 offsetSide dropped faults", static_cast<double>(s.droppedFaults), 0.0);
    CHECK_MSG(s.splits == 0, name + ": S6 " + std::to_string(s.splits) + " pieces end where the next starts");
    GUARANTEE("S6 offsetSide consecutive pieces that touch (one run split)", static_cast<double>(s.splits), 0.0);
    if (s.joints > 0)
        GUARANTEE_AT_LEAST("S6 offsetSide least gap between consecutive pieces, eps", s.leastGap, 8.0);
    CHECK_MSG(s.p4Faults == 0, name + ": P4 of the pieces");
    GUARANTEE("P4 offsetSide piece structure faults", static_cast<double>(s.p4Faults), 0.0);
    if (s.arcs.arcs > 0) {
        GUARANTEE("G2 offsetSide arc ends from arcOf centre, units of 2 ulp r + 4 ulp xy", s.arcs.worstG2, 1.0);
        GUARANTEE("G7 offsetSide arc from its exact offset circle or join circle, eps", s.arcs.worstG7, 1.5);
    }
    CHECK_MSG(s.lines.faults == 0, name + ": G7 line tags of the pieces worst " + std::to_string(s.lines.worst));
    if (s.lines.lines > 0)
        GUARANTEE("G7 T offsetSide line from the set its tag names (offset or join circle), eps", s.lines.worst, 1.5);
    CHECK_MSG(s.lines.chordFaults == 0, name + ": G7 line tags of a chorded arc in the pieces worst " + std::to_string(s.lines.chordWorst));
    if (s.lines.chordLines > 0)
        GUARANTEE("G7 T offsetSide line of an arc above Rmax from distance d to the arc, eps", s.lines.chordWorst, 2.0);
    total.points += s.points;
    total.arcs.arcs += s.arcs.arcs;
    total.splits += s.splits;
    total.validSamples += s.validSamples;
    total.samples += s.samples;
    if (keep)
        *keep = so;
}

void oo5()
{
    openoffsetcheck::SideStats t;
    // The samples S3 asks for on the line and the convex side of the L: all of them.
    long exactSamples = 0, exactAsked = 0;
    auto exactFrom = [&](long samples0, long valid0) {
        exactSamples += t.samples - samples0;
        exactAsked += t.validSamples - valid0;
    };
    // A line: one piece, the line moved by d, both sides.
    {
        const long samples0 = t.samples, valid0 = t.validSamples;
        const Path P = stamped(openPath({mkpt(0, 0), mkpt(10, 0)}), 0);
        for (const double delta : {1.0, -1.0}) {
            SideOffset so;
            sideCase("OO5 line " + std::to_string(delta), P, delta, true, t, &so);
            CHECK_MSG(so.pieces.size() == 1 && so.pieces[0].v.size() == 2 && so.dropped.empty(), "OO5 line: one segment");
            if (so.pieces.size() == 1) {
                const Path& q = so.pieces[0];
                CHECK_MSG(q.v[0].p.x == 0.0 && q.v[1].p.x == 10.0 && (q.v[0].p.y > 0) == (delta > 0),
                          "OO5 line: ends and side");
            }
        }
        exactFrom(samples0, valid0);
    }
    // An L: (0,0) -> (10,0) -> (10,10) turns left; its right side is convex (join), its left
    // side concave (trim at (10 - d, d)).
    {
        const Path P = stamped(openPath({mkpt(0, 0), mkpt(10, 0), mkpt(10, 10)}), 0);
        SideOffset so;
        const long samples0 = t.samples, valid0 = t.validSamples;
        sideCase("OO5 L right", P, -1.0, true, t, &so);
        exactFrom(samples0, valid0);
        CHECK_MSG(so.pieces.size() == 1 && refSegmentCount(so.pieces[0]) == 3, "OO5 L right: line, join, line");
        if (so.pieces.size() == 1 && so.pieces[0].v.size() == 4)
            CHECK_MSG(so.pieces[0].v[1].tag.kind == SegKind::Join && so.pieces[0].v[1].bulge > 0.0, "OO5 L right: the join");
        sideCase("OO5 L left", P, 1.0, true, t, &so);
        CHECK_MSG(so.pieces.size() == 1 && refSegmentCount(so.pieces[0]) == 2, "OO5 L left: two lines");
        if (so.pieces.size() == 1 && so.pieces[0].v.size() == 3) {
            const Point X = so.pieces[0].v[1].p;
            CHECK_MSG(std::fabs(X.x - 9.0) < 1e-6 && std::fabs(X.y - 1.0) < 1e-6, "OO5 L left: the trim point");
        }
    }
    // A groove of width 1.5 and depth 3 in a line (the open side is the left, +y, which holds the
    // groove): offset by 1 into it, the bottom is dropped; on the material side nothing is.
    {
        const Path P = stamped(openPath({mkpt(0, 0), mkpt(10, 0), mkpt(10, -3), mkpt(11.5, -3), mkpt(11.5, 0), mkpt(20, 0)}), 0);
        SideOffset so;
        sideCase("OO5 groove, material side", P, -1.0, true, t, &so);
        CHECK_MSG(so.dropped.empty() && so.pieces.size() == 1, "OO5 groove: the material side keeps every segment");
        sideCase("OO5 groove, into it", P, 1.0, true, t, &so);
        bool bottom = false;
        for (const Tag& tag : so.dropped)
            bottom = bottom || tag.seg == 2;
        CHECK_MSG(bottom && so.pieces.size() == 1, "OO5 groove: the bottom segment dropped, one piece across the groove");
        // With a tool that fits (radius 0.5) nothing is dropped.
        sideCase("OO5 groove, a tool that fits", P, 0.5, true, t, &so);
        CHECK_MSG(so.dropped.empty() && so.pieces.size() == 1, "OO5 groove: the tool fits");
    }
    // Arcs: a quarter circle with a line, both sides; without safeSide.
    {
        const Path P = stamped(openPath({mkpt(0, 0), mkpt(5, 0), mkpt(10, 5), mkpt(10, 12)}, {0.0, std::tan(kPi / 8)}), 0);
        sideCase("OO5 arc left", P, 2.0, true, t);
        sideCase("OO5 arc right", P, -2.0, true, t);
        sideCase("OO5 arc right inverted", P, -7.0, true, t);
        sideCase("OO5 arc left no safeSide", P, 2.0, false, t);
    }
    // delta = 0 gives the path; a point gives nothing; a cusp path.
    {
        const Path P = stamped(openPath({mkpt(0, 0), mkpt(3, 1)}), 0);
        Report rep;
        const SideOffset so = offsetSide(P, 0.0, exactOpt(), &rep);
        CHECK(so.status == Status::Ok && so.pieces.size() == 1 && so.pieces[0].v.size() == 2);
        Path pt1;
        pt1.v.push_back(camclip::Vertex());
        const SideOffset sp = offsetSide(pt1, 1.0, exactOpt(), &rep);
        CHECK(sp.status == Status::Ok && sp.pieces.empty() && sp.dropped.empty());
        sideCase("OO5 self-crossing", stamped(openPath({mkpt(0, 0), mkpt(10, 10), mkpt(10, 0), mkpt(0, 10)}), 0), 1.0, true, t);
        sideCase("OO5 self-crossing right", stamped(openPath({mkpt(0, 0), mkpt(10, 10), mkpt(10, 0), mkpt(0, 10)}), 0), -1.0, true, t);
    }
    // Vertices whose turn is zero to rounding: a line meeting a tangent fillet, collinear
    // breaks. Each side is one run of the valid curve, so one piece (S6): the raw curve puts no
    // connector of 1 ulp there to cut it in two.
    {
        Path q = genRoundedRect(mkpt(10, 5), 10, 5, 2);
        q.closed = false;
        q.v.push_back(q.v[0]);
        q.v.back().bulge = 0.0;
        q = stamped(q, 0);
        for (const double delta : {2.0, -0.8, 0.5, -1.5}) {
            SideOffset so;
            sideCase("OO5 rounded rectangle opened " + std::to_string(delta), q, delta, true, t, &so);
            CHECK_MSG(so.pieces.size() == 1, "OO5 rounded rectangle opened: one piece at " + std::to_string(delta));
        }
        std::vector<Point> pts;
        for (int i = 0; i <= 10; ++i) {
            const double x = i * 4.0 + (i % 3) * 0.1234567;
            pts.push_back(mkpt(x, 0.37 * x));
        }
        const Path line = stamped(openPath(pts), 0);
        for (const double delta : {0.5, -0.5, 1.5, -1.5}) {
            SideOffset so;
            sideCase("OO5 collinear breaks " + std::to_string(delta), line, delta, true, t, &so);
            CHECK_MSG(so.pieces.size() == 1, "OO5 collinear breaks: one piece at " + std::to_string(delta));
        }
        Rng r(1002);
        const Path lathe = stamped(genLatheProfile(r, 5), 0);
        SideOffset so;
        sideCase("OO5 lathe profile 1002 at -0.4", lathe, -0.4, true, t, &so);
        CHECK_MSG(so.pieces.size() == 1, "OO5 lathe profile 1002 at -0.4: one piece");
    }
    std::printf("OO5: %ld piece points, %ld valid reference samples; line and convex L: %ld of %ld samples asked for\n",
                t.points, t.validSamples, exactAsked, exactSamples);
    CHECK_MSG(exactSamples > 0, "OO5: samples of the line and the convex L");
    GUARANTEE("OO5 S3 samples of the true offset (line, convex L) not asked for",
              static_cast<double>(exactSamples - exactAsked), 0.0);
}

// ---- OO6.

void oo6(long count, std::uint64_t seed)
{
    openoffsetcheck::SideStats t;
    Rng base(seed);
    long dropped = 0;
    for (long k = 0; k < count; ++k) {
        Rng rng = base.fork(static_cast<std::uint64_t>(k) + 2000);
        const Path P = stamped(genLatheProfile(rng, rng.range(3, 10)), 0);
        for (const double tool : {0.2, 0.8, 3.0}) {
            const std::string name = "OO6 profile " + std::to_string(k) + " tool " + std::to_string(tool);
            SideOffset so;
            sideCase(name + " outside", P, -tool, true, t, &so);
            dropped += static_cast<long>(so.dropped.size());
            sideCase(name + " inside", P, tool, true, t);
        }
        Report rep;
        const double w = 0.4;
        const Region O = offsetOpen(P, w, exactOpt(), &rep);
        checkOpen("OO6 profile band " + std::to_string(k), {P}, O, rep, w, true, true);
    }
    std::printf("OO6: %ld profiles, %ld piece points, %ld valid reference samples, %ld dropped segments\n", count, t.points,
                t.validSamples, dropped);
    CHECK_MSG(count < 4 || dropped > 0, "OO6: grooves narrower than the tool drop segments");
}

// ---- OO7.

void oo7()
{
    const Path P = stamped(openPath({mkpt(0, 0), mkpt(10, 0), mkpt(10, 10)}), 0);
    const double w = 1.0;
    // Miter: strips 20 + 20, their overlap 1, the outer corner square 1, two half discs.
    {
        OffsetOptions o = exactOpt();
        o.join = JoinType::Miter;
        Report rep;
        const Region O = offsetOpen(P, w, o, &rep);
        CHECK_MSG(rep.status == Status::Ok && O.size() == 1, "OO7 miter: " + statusText(rep));
        const double e = rep.eps;
        auto S = [&](double x) { return 2 * (10 * 2 * x) - x * x + x * x + kPi * x * x; };
        bracket("OO7 miter", O.area(), S(w), S(w + 6 * e));
        const Box b = O.bounds();
        CHECK_NEAR(b.xmax, 10 + w + 4 * e, 4 * e);
        CHECK_NEAR(b.ymin, -(w + 4 * e), 4 * e);
        offsetcheck::P9Stats st;
        offsetcheck::p9(O, offsetcheck::SourceDistance({P}), w, e, 0.0, 1e300, st);
        GUARANTEE_AT_LEAST("G4 OO7 miter and square (distance - w) / eps", st.worstLo, 0.0);
    }
    // Square: the corner cut at d from the vertex: the square corner less a triangle of legs
    // (d - k), k = d tan(pi / 8).
    {
        OffsetOptions o = exactOpt();
        o.join = JoinType::Square;
        Report rep;
        const Region O = offsetOpen(P, w, o, &rep);
        CHECK_MSG(rep.status == Status::Ok && O.size() == 1, "OO7 square: " + statusText(rep));
        const double e = rep.eps;
        auto S = [&](double x) {
            const double kk = x * std::tan(kPi / 8);
            return 2 * (10 * 2 * x) + kPi * x * x - (x - kk) * (x - kk) / 2;
        };
        bracket("OO7 square", O.area(), S(w), S(w + 6 * e));
        offsetcheck::P9Stats st;
        offsetcheck::p9(O, offsetcheck::SourceDistance({P}), w, e, 0.0, 1e300, st);
        GUARANTEE_AT_LEAST("G4 OO7 miter and square (distance - w) / eps", st.worstLo, 0.0);
    }
    // An interior cusp (item 2): A-B-A with square and miter joins
    // has a square in front of the tip B in every orientation, also in orientations 1, 2, 5 and 6
    // (else area 20 + pi), where the tangents are exactly opposite, the
    // cross product a zero of the same sign on both walks of the band, and a walk must take the
    // corner all the same. Area: the strip 20, the round end at A pi / 2, the square tip 2 (width 1).
    for (const JoinType j : {JoinType::Square, JoinType::Miter})
        for (int k = 0; k < 8; ++k) {
            const Path T = stamped(xform(openPath({mkpt(0, 0), mkpt(10, 0), mkpt(0, 0)}), k, 0), 0);
            OffsetOptions o = exactOpt();
            o.join = j;
            Report rep;
            const Region O = offsetOpen(T, w, o, &rep);
            const std::string name = std::string("OO7 interior cusp ") + (j == JoinType::Square ? "square" : "miter") +
                                     " orientation " + std::to_string(k);
            CHECK_MSG(clean(rep) && O.size() == 1, name + ": " + statusText(rep));
            auto S = [&](double x) { return 2 * x * 10 + kPi * x * x / 2 + 2 * x * x; };
            bracket(name, O.area(), S(w), S(w + 6 * rep.eps));
        }
    // offsetSide past an interior cusp (item 3): the half-turn arc at the tip is on
    // the side asked for in every orientation: one piece, of the same length in all 8.
    for (const double d : {0.2, 2.0, -0.2, -2.0}) {
        double lo = 1e300, hi = -1e300;
        for (int k = 0; k < 8; ++k) {
            const Path T = stamped(xform(openPath({mkpt(0, 0), mkpt(10, 0), mkpt(0, 0), mkpt(0, 5)}), k, 0), 0);
            Report rep;
            // Orientations 4 to 7 are mirrored: the side asked for is mirrored with them.
            const SideOffset so = offsetSide(T, k >= 4 ? -d : d, exactOpt(), &rep);
            CHECK_MSG(so.status == Status::Ok && so.pieces.size() == 1,
                      "OO7 offsetSide past a cusp, d " + std::to_string(d) + ": " + statusText(rep));
            double L = 0;
            for (const Path& q : so.pieces)
                L += length(q);
            lo = std::min(lo, L);
            hi = std::max(hi, L);
        }
        CHECK_MSG(hi - lo <= 1e-9 * hi, "OO7 offsetSide past a cusp: lengths " + std::to_string(lo) + " to " +
                                            std::to_string(hi));
    }
    // The miter limit: a sharp turn is squared.
    {
        const Path T = stamped(openPath({mkpt(0, 0), mkpt(10, 0), mkpt(0, 1)}), 0);
        OffsetOptions o = exactOpt();
        o.join = JoinType::Miter;
        o.miterLimit = 2.0;
        Report rep;
        const Region O = offsetOpen(T, 0.5, o, &rep);
        CHECK_MSG(rep.status == Status::Ok, "OO7 miter limit: " + statusText(rep));
        CHECK_MSG(O.bounds().xmax < 10 + 2 * 0.5 + 1e-6, "OO7 the miter limit holds the tip");
        offsetcheck::P9Stats st;
        offsetcheck::p9(O, offsetcheck::SourceDistance({T}), 0.5, rep.eps, 0.0, 1e300, st);
        GUARANTEE_AT_LEAST("G4 OO7 miter and square (distance - w) / eps", st.worstLo, 0.0);
    }
}

// ---- OO8.

void oo8()
{
    const Path P = openPath({mkpt(0, 0), mkpt(1, 0)});
    Report rep;
    for (const double w : {std::nan(""), -1.0, static_cast<double>(INFINITY)}) {
        const Region O = offsetOpen(P, w, exactOpt(), &rep);
        CHECK(rep.status == Status::InvalidInput && O.empty());
        const SideOffset so = offsetSide(P, w == -1.0 ? std::nan("") : w, exactOpt(), &rep);
        CHECK(so.status == Status::InvalidInput && so.pieces.empty());
    }
    {
        OffsetOptions o = exactOpt();
        o.miterLimit = 0.5;
        const Region O = offsetOpen(P, 1.0, o, &rep);
        CHECK(rep.status == Status::InvalidInput && O.empty());
    }
    {
        const SideOffset so = offsetSide(genRect(0, 0, 1, 1), 0.1, exactOpt(), &rep);
        CHECK_MSG(so.status == Status::InvalidInput, "OO8 offsetSide of a closed path");
    }
    CHECK(offsetOpen(Paths(), 1.0, exactOpt(), &rep).empty() && rep.status == Status::Ok);
    CHECK(offsetOpen(P, 0.0, exactOpt(), &rep).empty() && rep.status == Status::Ok);
    {
        Region O = offsetOpen(P, 1e-300, exactOpt(false), &rep);
        CHECK_MSG(O.empty() && rep.status == Status::Ok, "OO8 w under 3 eps without safeSide: empty");
        O = offsetOpen(P, 1e-300, exactOpt(true), &rep);
        CHECK_MSG(!O.empty() && clean(rep), "OO8 w under 3 eps with safeSide: the band at 4 eps");
    }
}

// ---- OO9.

void oo9()
{
    long drawings = 0;
    for (const char* file : {"bird1.dxf", "bird2.dxf"}) {
        const std::string path = std::string(sampleDir()) + "/" + file;
        if (!fileExists(path.c_str())) {
            SKIP(std::string("OO9: ") + path + " is missing");
            continue;
        }
        DxfDrawing dw;
        std::string error;
        if (!readDxf(path, dw, &error)) {
            CHECK_MSG(false, std::string("OO9: ") + file + " not read: " + error);
            continue;
        }
        ++drawings;
        Paths P;
        std::size_t main = 0, mainSize = 0;
        for (const DxfContour& c : dw.contours) {
            if (c.path.v.size() > mainSize) {
                mainSize = c.path.v.size();
                main = P.size();
            }
            P.push_back(stamped(c.path, static_cast<std::int32_t>(P.size())));
        }
        const double mm = 1.0 / dw.toMm;
        const auto t0 = std::chrono::steady_clock::now();
        Report rep;
        const Region O = offsetOpen(P, 0.25 * mm, exactOpt(), &rep);
        const double s1 = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        checkOpen(std::string("OO9 ") + file + " bands at 0.25 mm", P, O, rep, 0.25 * mm, true, false, 7);
        std::printf("OO9 %s: %zu contours, bands at 0.25 mm: %zu loops in %.2f s\n", file, P.size(), O.size(), s1);
        if (std::string(file) == "bird1.dxf") {
            // The main outline opened at one vertex, each side at 0.5 mm.
            Path open = P[main];
            open.closed = false;
            open.v.push_back(open.v[0]);
            open.v.back().bulge = 0.0;
            open = stamped(open, 0);
            // Ordinary tool radii; at 1 mm and 5 mm a covered stretch follows a shallow crossing, and
            // it must not vote valid.
            openoffsetcheck::SideStats t;
            for (const double r : {0.5, 1.0, 5.0})
                for (const double delta : {r * mm, -r * mm}) {
                    const auto t1 = std::chrono::steady_clock::now();
                    SideOffset so;
                    sideCase(std::string("OO9 bird1 outline side ") + (delta > 0 ? "left " : "right ") + std::to_string(r) +
                                 " mm",
                             open, delta, true, t, &so, 7);
                    const double s2 = std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count();
                    std::printf("OO9 bird1 outline (%zu vertices), offsetSide %s at %g mm: %zu pieces, with its checks %.2f s\n",
                                open.v.size(), delta > 0 ? "left" : "right", r, so.pieces.size(), s2);
                }
        }
    }
    // Breakme (sample directory): the main contour, lines and tangent arcs, opened at its first
    // vertex, both sides at 1 mm, each in one piece.
    {
        const std::string path = std::string(sampleDir()) + "/Breakme.dxf";
        DxfDrawing dw;
        std::string error;
        if (!fileExists(path.c_str())) {
            SKIP("OO9: " + path + " is missing");
        } else if (!readDxf(path, dw, &error)) {
            CHECK_MSG(false, "OO9: Breakme.dxf not read: " + error);
        } else {
            ++drawings;
            std::size_t main = 0;
            for (std::size_t i = 0; i < dw.contours.size(); ++i)
                if (dw.contours[i].path.v.size() > dw.contours[main].path.v.size())
                    main = i;
            Path open = dw.contours[main].path;
            open.closed = false;
            open.v.push_back(open.v[0]);
            open.v.back().bulge = 0.0;
            open = stamped(open, 0);
            openoffsetcheck::SideStats t;
            for (const double delta : {1.0 / dw.toMm, -1.0 / dw.toMm}) {
                SideOffset so;
                sideCase(std::string("OO9 Breakme outline side ") + (delta > 0 ? "left" : "right"), open, delta, true, t, &so);
                std::printf("OO9 Breakme outline (%zu vertices), offsetSide %s at 1 mm: %zu pieces\n", open.v.size(),
                            delta > 0 ? "left" : "right", so.pieces.size());
            }
        }
    }
    std::printf("OO9: %ld drawings\n", drawings);
}

// ---- OO10.

// Whether b is a scaled by 2^k bit for bit (coordinates, bulges, tags).
bool samePathScaled(const Path& a, const Path& b, int k)
{
    if (a.closed != b.closed || a.v.size() != b.v.size())
        return false;
    for (std::size_t i = 0; i < a.v.size(); ++i) {
        const camclip::Vertex& x = a.v[i];
        const camclip::Vertex& y = b.v[i];
        if (std::ldexp(x.p.x, k) != y.p.x || std::ldexp(x.p.y, k) != y.p.y || x.bulge != y.bulge ||
            x.tag.path != y.tag.path || x.tag.seg != y.tag.seg || x.tag.kind != y.tag.kind)
            return false;
    }
    return true;
}

bool sameRegionScaled(const Region& a, const Region& b, int k)
{
    if (a.size() != b.size())
        return false;
    for (std::size_t i = 0; i < a.size(); ++i)
        if (!samePathScaled(a[i].path, b[i].path, k))
            return false;
    return true;
}

bool sameSideScaled(const SideOffset& a, const SideOffset& b, int k)
{
    if (a.status != b.status || a.pieces.size() != b.pieces.size() || a.dropped.size() != b.dropped.size())
        return false;
    for (std::size_t i = 0; i < a.pieces.size(); ++i)
        if (!samePathScaled(a.pieces[i], b.pieces[i], k))
            return false;
    for (std::size_t i = 0; i < a.dropped.size(); ++i)
        if (a.dropped[i].seg != b.dropped[i].seg)
            return false;
    return true;
}

// G14: the same input twice gives the same result bit for bit, and the input scaled by 2^k (k = -3
// and 5) gives the result scaled by 2^k bit for bit; offsetOpen with each join type and
// offsetSide on both sides, on lathe profiles, a self-crossing path with arcs and a band.
void oo10(std::uint64_t seed)
{
    std::vector<Paths> inputs;
    Rng base(seed);
    for (int k = 0; k < 6; ++k) {
        Rng rng = base.fork(static_cast<std::uint64_t>(k) + 9000);
        inputs.push_back(Paths(1, stamped(genLatheProfile(rng, rng.range(3, 9)), 0)));
    }
    inputs.push_back(Paths(1, stamped(openPath({mkpt(0, 0), mkpt(10, 10), mkpt(10, 0), mkpt(0, 10), mkpt(4, -2)},
                                               {0.3, 0.0, -0.5, 0.0}), 0)));
    {
        Path ring = genRoundedRect(mkpt(3, 2), 6, 4, 1.5);
        inputs.push_back(Paths(1, stamped(ring, 0)));
    }
    long cases = 0, notSame = 0, notScaled = 0;
    for (std::size_t c = 0; c < inputs.size(); ++c) {
        const Paths& P = inputs[c];
        for (const double w : {0.3, 1.7}) {
            for (const JoinType jt : {JoinType::Round, JoinType::Miter, JoinType::Square}) {
                OffsetOptions o = exactOpt();
                o.join = jt;
                const Region a = offsetOpen(P, w, o), a2 = offsetOpen(P, w, o);
                ++cases;
                notSame += sameRegionScaled(a, a2, 0) ? 0 : 1;
                for (const int k : {-3, 5}) {
                    const Region b = offsetOpen(scalePow2(P, k), std::ldexp(w, k), o);
                    notScaled += sameRegionScaled(a, b, k) ? 0 : 1;
                    CHECK_MSG(sameRegionScaled(a, b, k), "OO10 offsetOpen case " + std::to_string(c) + " not exact under 2^" +
                                                             std::to_string(k));
                }
            }
            if (P[0].closed)
                continue;
            for (const double delta : {w, -w}) {
                const SideOffset a = offsetSide(P[0], delta, exactOpt()), a2 = offsetSide(P[0], delta, exactOpt());
                ++cases;
                notSame += sameSideScaled(a, a2, 0) ? 0 : 1;
                for (const int k : {-3, 5}) {
                    const SideOffset b = offsetSide(scalePow2(P[0], k), std::ldexp(delta, k), exactOpt());
                    notScaled += sameSideScaled(a, b, k) ? 0 : 1;
                    CHECK_MSG(sameSideScaled(a, b, k), "OO10 offsetSide case " + std::to_string(c) + " not exact under 2^" +
                                                           std::to_string(k));
                }
            }
        }
    }
    std::printf("OO10: %ld cases, %ld not deterministic, %ld not exact under 2^k\n", cases, notSame, notScaled);
    GUARANTEE("G14 OO10 open offsets not deterministic (cases)", static_cast<double>(notSame), 0.0);
    GUARANTEE("G14 OO10 open offsets not exact under 2^k scaling (cases)", static_cast<double>(notScaled), 0.0);
}

// ---- OO11.

// An open polyline that densely flattens an arc of radius 5
// (points 5 (cos(i 0.0002), sin(i 0.0002)), i = 0 .. N), offset at a half width equal to the
// radius, so that every inner offset line passes within a few eps of the centre (a pencil of N
// lines). Without the trims of rawcurve.cpp, N = 1000 would use tens of gigabytes and N = 300
// would take minutes. Each case must be clean, quick, within the distance band (P9)
// and of the closed-form area; a closed 3000-gon shrunk by its radius and by a little less, likewise.
void oo11()
{
    auto arcPath = [](int n) {
        std::vector<Point> pts;
        for (int i = 0; i <= n; ++i)
            pts.push_back(mkpt(5.0 * std::cos(i * 0.0002), 5.0 * std::sin(i * 0.0002)));
        return stamped(openPath(pts), 0);
    };
    double worst = 0.0;
    SlowdownProbe probe;   // reference loops before and after each timed case (timing.h)
    for (int n : {300, 1000}) {
        const Path P = arcPath(n);
        for (JoinType j : {JoinType::Round, JoinType::Miter, JoinType::Square}) {
            OffsetOptions o = exactOpt();
            o.join = j;
            Report rep;
            probe.sample();
            const auto t0 = std::chrono::steady_clock::now();
            const Region O = offsetOpen(P, 5.0, o, &rep);
            const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            probe.sample();
            worst = std::max(worst, s);
            const std::string name = "OO11 flattened arc N = " + std::to_string(n) + " join " +
                                     std::to_string(static_cast<int>(j));
            std::printf("%s: %zu loops, area %.9f, %.2f s\n", name.c_str(), O.size(), O.area(), s);
            if (j == JoinType::Round) {
                // P9 and the area below; not P12: the reference band is a union of N strips whose
                // inner edges form the same pencil, which the boolean of the reference resolves
                // only slowly.
                checkOpen(name, {P}, O, rep, 5.0, true, false);
            } else {
                CHECK_MSG(clean(rep) && O.size() == 1, name + ": " + statusText(rep));
                offsetcheck::P9Stats st;
                offsetcheck::p9(O, offsetcheck::SourceDistance({P}), 5.0, rep.eps, 0.0, 1e300, st);
                GUARANTEE_AT_LEAST("G4 OO11 miter and square (distance - w) / eps", st.worstLo, 0.0);
            }
            // The band of an arc of radius r and sweep phi at half width r is the annular sector
            // 2 r^2 phi and the two end discs; the polyline lies within 2.5e-8 of the arc.
            const double phi = n * 0.0002, exact = 2.0 * 25.0 * phi + kPi * 25.0;
            CHECK_MSG(std::fabs(O.area() - exact) < 1e-4, name + ": area " + std::to_string(O.area()));
        }
    }
    for (double delta : {-5.0, -4.9}) {
        std::vector<Point> pts;
        for (int i = 0; i < 3000; ++i)
            pts.push_back(mkpt(5.0 * std::cos(2.0 * kPi * i / 3000), 5.0 * std::sin(2.0 * kPi * i / 3000)));
        const Region R = makeRegion(Paths{polyline(pts, true)});
        Report rep;
        probe.sample();
        const auto t0 = std::chrono::steady_clock::now();
        const Region O = offset(R, delta, exactOpt(), &rep);
        const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        probe.sample();
        worst = std::max(worst, s);
        std::printf("OO11 3000-gon of radius 5 by %g: %zu loops, area %.9f, %.2f s\n", delta, O.size(), O.area(), s);
        CHECK_MSG(clean(rep), "OO11 3000-gon: " + statusText(rep));
        const double r = 5.0 * std::cos(kPi / 3000) + delta;    // the inradius less |delta|
        const double want = r > 0 ? kPi * r * r : 0.0;
        CHECK_MSG(std::fabs(O.area() - want) < 1e-3, "OO11 3000-gon area " + std::to_string(O.area()));
    }
    std::printf("OO11: slowest case %.2f s\n", worst);
    // The budget is that of a quiet reference PC (CAMCLIP_TIMING_GATES): elsewhere, and
    // on a loaded PC, the time is printed against it. The areas and P9 above are the gate of
    // the pencils' correctness everywhere. Over the bound on a host that is not quiet the time is
    // printed too (timing.h).
    TIMING_GATE("OO11 slowest pencil offset, seconds (was a crash or 222 s)", worst, 10.0, probe.slowdown());
}

// ---- OO12.

// the band of the main outline of bird1 (18,046 vertices, inches) at the
// half width of a 4 mm cutter came back Ok with its hole of 43.2 square inches filled: a hair of
// the noding (two offset pieces with a join of no length between them, laid on one edge both ways)
// covered both sides of its edge, and the hole was one face. The band must equal offset(R, +w)
// minus offset(R, -w) (xor under 8 eps times the perimeter, as OO4) and keep its hole.
void oo12()
{
    const std::string path = std::string(sampleDir()) + "/bird1.dxf";
    if (!fileExists(path.c_str())) {
        SKIP("OO12: " + path + " is missing");
        return;
    }
    DxfDrawing dw;
    std::string error;
    if (!readDxf(path, dw, &error)) {
        CHECK_MSG(false, "OO12: bird1.dxf not read: " + error);
        return;
    }
    std::size_t main = 0;
    for (std::size_t i = 0; i < dw.contours.size(); ++i)
        if (dw.contours[i].path.closed && dw.contours[i].path.v.size() > dw.contours[main].path.v.size())
            main = i;
    const Path P = stamped(dw.contours[main].path, 0);
    const Region R = makeRegion({P});
    const double mm = 1.0 / dw.toMm;
    for (const double r : {1.5, 2.0, 3.0}) {
        const double w = r * mm;
        Report rep;
        const auto t0 = std::chrono::steady_clock::now();
        const Region O = offsetOpen(P, w, exactOpt(), &rep);
        const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        const std::string name = "OO12 bird1 outline (" + std::to_string(P.v.size()) + " vertices) band at " +
                                 std::to_string(r) + " mm";
        checkOpen(name, {P}, O, rep, w, true, false, 7);
        const Region D = subtract(offset(R, w, exactOpt()), offset(R, -w, exactOpt()));
        const double x = offsetcheck::xorArea(O, D) / (rep.eps * offsetcheck::perimeter(O));
        double holes = 0.0;
        for (const Contour& c : O.contours())
            if (c.depth % 2 == 1)
                holes += c.area;
        std::printf("%s: %zu loops, area %.6f (offset(R, w) - offset(R, -w): %.6f), holes %.6f, xor %.3g eps "
                    "perimeter, %.2f s\n",
                    name.c_str(), O.size(), O.area(), D.area(), holes, x, s);
        GUARANTEE("OO12 band against offset(R, w) minus offset(R, -w), xor / (eps perimeter)", x, 8.0);
    }
}

// ---- OO13.

// the two offsetSide cases of the million-case fuzz run (d_fuzz seed
// 12, cases 538505 and 48455), on the right side (delta < 0) with safeSide.
//   538505: segment 5 is an arc of bulge 3.8e-5, above the radius cap: normalizePath chords it,
//   and segment j of the chorded path is not segment j of the source. dropped listed segment 5
//   (some chords covered) while a piece named it, listed the following segments by the wrong
//   numbers, and listed 30 entries for 9 segments. Now each source segment is dropped once, when
//   none of its chords survived: S5 holds and no tag is listed twice.
//   48455: the path turns back at vertex 6 by pi - 3e-4 towards the right side; segment 6 covers
//   the right offset of segment 5 along its whole length, its end by only 0.31 eps. offsetSide
//   drops segment 5, which is right: no point of it is in the true one-sided offset. S3 asked for
//   samples down to d - eps / 2 and counted that end as missed; it now asks for the points of the
//   true offset (distance >= d, computed >= d + eps / 16). Measured here: the end of segment 5's
//   offset is closer than d to the source, and segment 5 is dropped.
Path fromRows(const std::vector<std::array<double, 3>>& rows)
{
    Path p;
    p.closed = false;
    for (const auto& r : rows) {
        camclip::Vertex v;
        v.p = mkpt(r[0], r[1]);
        v.bulge = r[2];
        p.v.push_back(v);
    }
    return stamped(p, 0);
}

void oo13()
{
    openoffsetcheck::SideStats total;
    {
        const Path P = fromRows({{8.4630046228254869, 31.475300555805909, 0},
                                 {7.0273441754258634, 31.447174851039556, 0},
                                 {11.058950668447906, 29.057170431195736, 0},
                                 {9.5813223218963977, 28.42259517262876, 0},
                                 {-1.6803744212776746, 15.772756743499095, 0},
                                 {5.6508514417497153, 13.334631927882089, 3.7587946166928177e-05},
                                 {-8.4924095071200441, 12.610988243330208, 0},
                                 {12.466116540353379, 27.271419853793912, 0},
                                 {6.137481658003054, 34.436498155697521, 0},
                                 {-4.2391448956363078, 28.613507106285304, 0}});
        // S1 to S6 and P4 as sideCase; not G2 and G7, which measure an arc of a piece against the
        // offset or join circle of the source as given: here the joins are those of the chords
        // (Report::chordedArcs), about vertices the source does not have.
        const double delta = -0.12957426253654153;
        Report rep;
        const SideOffset so = offsetSide(P, delta, exactOpt(true), &rep);
        openoffsetcheck::SideStats s;
        openoffsetcheck::sideChecks(P, delta, so, rep.eps, true, s);
        CHECK_MSG(rep.status == Status::Ok && rep.chordedArcs == 1, "OO13 538505: " + statusText(rep));
        GUARANTEE_AT_LEAST("OO13 538505 S1 (distance - |delta|) / eps", s.worstLo, 0.0);
        GUARANTEE("OO13 538505 S1 (distance - |delta|) / eps, upper", s.worstHi, 6.0);
        GUARANTEE("OO13 538505 S2, S3, S4, S6 and P4 faults",
                  static_cast<double>(s.offSide + s.missed + s.orderFaults + s.splits + s.p4Faults), 0.0);
        GUARANTEE("OO13 538505 S5 offsetSide dropped faults (a chorded arc)", static_cast<double>(s.droppedFaults), 0.0);
        std::vector<int> seen(P.v.size(), 0);
        long twice = 0;
        for (const Tag& t : so.dropped)
            if (t.seg >= 0 && static_cast<std::size_t>(t.seg) < seen.size() && seen[static_cast<std::size_t>(t.seg)]++ > 0)
                ++twice;
        std::printf("OO13 538505: %zu pieces, %zu dropped (%ld listed twice), S3 asked for %ld of %ld samples\n",
                    so.pieces.size(), so.dropped.size(), twice, s.validSamples, s.samples);
        CHECK_MSG(s.validSamples > 0, "OO13 538505: S3 asks for no sample");
        GUARANTEE("OO13 offsetSide dropped: a source segment listed more than once", static_cast<double>(twice), 0.0);
    }
    {
        const Path P = fromRows({{-12.967921580231941, -21.710882397581159, 0},
                                 {33.134192385976903, -30.323528357445355, 0},
                                 {-5.8928152110402579, -69.345493336417704, 0},
                                 {38.399669864656985, -91.038419791364447, 0},
                                 {47.051390329525134, -78.028911469696851, 0},
                                 {30.616738195876366, -37.792371621615253, 0},
                                 {13.636618042647449, -49.5550295501574, 0},
                                 {40.578559763667712, -30.879732404131701, 0.40742273990276323},
                                 {52.865533496032597, -48.069159113514367, -0.28226417926336045},
                                 {-0.52209576948212444, -42.996377878551762, 0},
                                 {-2.4954432054690265, -93.236749722656697, 0}});
        const double delta = -0.10476047722099273;
        SideOffset so;
        sideCase("OO13 fuzz 48455 (an offset covered to its end)", P, delta, true, total, &so);
        CHECK_MSG(total.validSamples > 0, "OO13 48455: S3 asks for no sample");
        bool dropped5 = false;
        for (const Tag& t : so.dropped)
            dropped5 = dropped5 || t.seg == 5;
        // The end of the right offset of segment 5 and its exact distance from the source.
        Report rep;
        offsetSide(P, delta, exactOpt(true), &rep);
        const double d = -delta + 4.0 * rep.eps;
        const Point a = P.v[5].p, b = P.v[6].p;
        const double len = std::hypot(b.x - a.x, b.y - a.y);
        const Point end = mkpt(b.x + d * (b.y - a.y) / len, b.y - d * (b.x - a.x) / len);
        const double margin = static_cast<double>((refDistance(P, end) - d) / rep.eps);
        std::printf("OO13 48455: segment 5 %s; the end of its offset at %.3f eps from d; S3 asked for %ld of %ld samples\n",
                    dropped5 ? "dropped" : "kept", margin, total.validSamples, total.samples);
        CHECK_MSG(dropped5, "OO13 48455: segment 5, covered along its whole offset, is not dropped");
        GUARANTEE("OO13 48455 end of the covered offset of segment 5, (distance - d) / eps", margin, 0.0);
    }
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 9, 12);
    const auto t0 = std::chrono::steady_clock::now();
    auto lap = [&](const char* what) {
        std::printf("%s done at %.1f s\n", what,
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        std::fflush(stdout);
    };
    oo1();
    lap("OO1");
    oo2();
    lap("OO2");
    oo3(args.count, args.seed);
    lap("OO3");
    oo4();
    lap("OO4");
    oo5();
    lap("OO5");
    oo6(args.count, args.seed);
    lap("OO6");
    oo7();
    lap("OO7");
    oo8();
    lap("OO8");
    oo9();
    lap("OO9");
    oo10(args.seed);
    lap("OO10");
    oo11();
    lap("OO11");
    oo12();
    lap("OO12");
    oo13();
    lap("OO13");
    std::printf("offsetOpen results %ld (P12 on %ld), not clean %ld; offsetSide results %ld; P4 %ld regions %ld faults\n",
                g_results, g_p12, g_notClean, g_side, g4.regions, g4.faults());
    GUARANTEE("P4 structure faults", static_cast<double>(g4.faults()), 0.0);
    GUARANTEE("Policy: offsetOpen results not clean", static_cast<double>(g_notClean), 0.0);
    return finish();
}
