// CamClip v1. SPDX-License-Identifier: MIT
//
// Properties of sweep on random input (G3, policy).
// Case k draws from its own generator (Rng::fork(k)), so that a part of the run
// repeats exactly. The families, in turn:
//
//   k % 4 == 0  a star loop with arcs (3 to 16 vertices) or a rounded convex polygon as the shape,
//               along a random open path that crosses itself freely (1 to 16 segments, lines and
//               arcs of up to 0.8 bulge) in a box of side 2 s, s from 1 to 500 (1 mm to 1 m), the
//               shape from 0.5 % to 40 % of s;
//   k % 4 == 1  a shape with holes (a star loop with up to 3 star holes) along a short or a long
//               random path, or along a closed loop;
//   k % 4 == 2  a lathe insert (included angle 35 to 90 degrees, nose radius 0.1 to 1.6) or a
//               grooving tool along a lathe profile (genLatheProfile, 3 to 10 features);
//   k % 4 == 3  a disc at or off the origin: the shortcut against the patches (xor area under
//               8 eps times the perimeters), along any of the paths above.
//
//   P21  random points and points beside every result edge, classified against the definition
//        with a margin of 4 eps (sweep_oracle.h): none on the wrong side (G3).
//   G3   every result boundary point within 4 eps of the exact sweep.
//   T1   every result segment lies on the set its tag names (within 4 eps); T2 its kind is a
//        sweep kind and a line is parallel to the line it copies.
//   P4   structure of every result.
//   Policy: every result Ok at attempt 0 with no fan tie; no Fallback.
//
// Arguments: seed, cases, and optionally "long k/n": cases k * count / n .. (k + 1) * count / n,
// or "case k": case k alone (of any run with this seed: case k depends on the seed and k only).
// Every failure names its case and family; the parameters of the case are printed with it.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "../unit/boolean_oracle.h"
#include "../unit/offset_oracle.h"
#include "../unit/sweep_oracle.h"
#include "camclip/boolean.h"
#include "camclip/measure.h"
#include "camclip/sweep.h"
#include "check.h"
#include "gen.h"
#include "oracle.h"
#include "sweep/patches.h"

using namespace camclip;
using namespace camclip::test;
using offsetcheck::mkpt;

namespace {

const double kPi = 3.14159265358979323846;

boolcheck::P4Counts g4;
sweepcheck::Stats g_st;
long g_cases = 0, g_policy = 0, g_fallback = 0, g_shortcut = 0, g_loopSegs = 0;
Paths g_caseShape;   // the inputs of the case that runs, printed with a failure of it
Path g_casePath;

void printPath(const char* what, const Path& p)
{
    std::printf("  %s: %s, %zu vertices (x, y, bulge):\n", what, p.closed ? "closed" : "open", p.v.size());
    for (const camclip::Vertex& v : p.v)
        std::printf("    %.17g %.17g %.17g\n", v.p.x, v.p.y, v.bulge);
}

Path loopOf(const std::vector<Point>& pts, const std::vector<double>& bulges, std::int32_t id)
{
    Path p;
    p.closed = true;
    for (std::size_t i = 0; i < pts.size(); ++i) {
        camclip::Vertex v;
        v.p = pts[i];
        v.bulge = i < bulges.size() ? bulges[i] : 0.0;
        p.v.push_back(v);
    }
    return stamped(p, id);
}

// A convex polygon (counter-clockwise) with every corner rounded by rn.
Path roundedPolygon(const std::vector<Point>& v, double rn, std::int32_t id)
{
    std::vector<Point> pts;
    std::vector<double> bu;
    const std::size_t n = v.size();
    for (std::size_t i = 0; i < n; ++i) {
        const Point a = v[(i + n - 1) % n], c = v[i], b = v[(i + 1) % n];
        const double ux = a.x - c.x, uy = a.y - c.y, ul = std::hypot(ux, uy);
        const double wx = b.x - c.x, wy = b.y - c.y, wl = std::hypot(wx, wy);
        const double theta = std::acos(std::max(-1.0, std::min(1.0, (ux * wx + uy * wy) / (ul * wl))));
        const double t = rn / std::tan(theta / 2);
        pts.push_back(mkpt(c.x + t * ux / ul, c.y + t * uy / ul));
        bu.push_back(std::tan((kPi - theta) / 4));
        pts.push_back(mkpt(c.x + t * wx / wl, c.y + t * wy / wl));
        bu.push_back(0.0);
    }
    return loopOf(pts, bu, id);
}

// A regular-ish convex polygon of n corners about the origin, radius r, corners rounded.
Path convexShape(Rng& rng, double r)
{
    const int n = rng.range(3, 8);
    std::vector<double> ang;
    for (int i = 0; i < n; ++i)
        ang.push_back(2 * kPi * (i + rng.uniform(0.0, 0.6)) / n);
    std::vector<Point> v;
    for (double a : ang)
        v.push_back(mkpt(r * std::cos(a), r * std::sin(a)));
    // A corner radius below a fifth of the shortest side keeps every tangent point on its side.
    double side = 1e300;
    for (int i = 0; i < n; ++i)
        side = std::min(side, std::hypot(v[static_cast<std::size_t>((i + 1) % n)].x - v[static_cast<std::size_t>(i)].x,
                                              v[static_cast<std::size_t>((i + 1) % n)].y - v[static_cast<std::size_t>(i)].y));
    return roundedPolygon(v, rng.coin(0.3) ? 0.0001 * side : rng.uniform(0.02, 0.2) * side, 100);
}

Path insertShape(Rng& rng)
{
    const double a = rng.uniform(35.0, 90.0) * kPi / 180.0, side = rng.uniform(3.0, 8.0), rn = rng.uniform(0.1, 1.6);
    std::vector<Point> v = {mkpt(0, 0), mkpt(side * std::cos(a / 2), -side * std::sin(a / 2)), mkpt(2 * side * std::cos(a / 2), 0),
                            mkpt(side * std::cos(a / 2), side * std::sin(a / 2))};
    const double cx = std::min(rn, 0.2 * side) / std::sin(a / 2);
    const double rot = rng.uniform(180.0, 270.0) * kPi / 180.0, c = std::cos(rot), s = std::sin(rot);
    for (Point& p : v) {
        const double x = p.x - cx, y = p.y;
        p = mkpt(x * c - y * s, x * s + y * c);
    }
    return roundedPolygon(v, std::min(rn, 0.2 * side), 100);
}

Box boxOf(double s)
{
    Box b;
    b.xmin = b.ymin = -s;
    b.xmax = b.ymax = s;
    return b;
}

void runCase(long k, Rng& rng)
{
    ++g_cases;
    const int fam = static_cast<int>(k % 4);
    const double s = std::exp(rng.uniform(0.0, std::log(500.0)));
    const double r = s * std::exp(rng.uniform(std::log(0.005), std::log(0.4)));
    Paths shape;
    Path path;
    bool disc = false;
    auto anyPath = [&]() {
        const int which = rng.range(0, 3);
        if (which == 0)
            return stamped(randomOpenPath(rng, rng.range(1, 16), boxOf(s), rng.uniform(0.0, 0.6), 0.8), 0);
        if (which == 1)
            return stamped(randomCrossingLoop(rng, rng.range(2, 10), boxOf(s), rng.uniform(0.0, 0.6), 0.8), 0);
        if (which == 2)
            return stamped(scalePow2(genLatheProfile(rng, rng.range(3, 8)), 0), 0);
        return stamped(randomOpenPath(rng, rng.range(1, 3), boxOf(0.2 * r), 0.5, 0.8), 0);   // short
    };
    switch (fam) {
    case 0:
        shape.push_back(rng.coin() ? stamped(randomStarLoop(rng, rng.range(3, 16), mkpt(0, 0), 0.3 * r, r, rng.uniform(0.0, 0.7)), 100)
                                   : convexShape(rng, r));
        path = stamped(randomOpenPath(rng, rng.range(1, 16), boxOf(s), rng.uniform(0.0, 0.6), 0.8), 0);
        break;
    case 1: {
        Paths h = randomLoopWithHoles(rng, rng.range(4, 14), mkpt(0, 0), 0.5 * r, r, rng.uniform(0.0, 0.5), 3);
        for (std::size_t i = 0; i < h.size(); ++i)
            shape.push_back(stamped(h[i], static_cast<std::int32_t>(100 + i)));
        const int which = rng.range(0, 2);
        if (which == 0)
            path = stamped(randomOpenPath(rng, rng.range(1, 4), boxOf(0.3 * r), 0.4, 0.8), 0);
        else if (which == 1)
            path = stamped(randomOpenPath(rng, rng.range(2, 10), boxOf(s), 0.4, 0.8), 0);
        else
            path = stamped(randomStarLoop(rng, rng.range(3, 10), mkpt(0, 0), 0.5 * s, s, 0.4), 0);
        break;
    }
    case 2:
        if (rng.coin(0.75)) {
            shape.push_back(insertShape(rng));
        } else {
            const double w = rng.uniform(1.0, 4.0);
            shape.push_back(roundedPolygon({mkpt(-w / 2, 0), mkpt(w / 2, 0), mkpt(w / 2, 10), mkpt(-w / 2, 10)}, rng.uniform(0.05, 0.4) * w,
                                           100));
        }
        path = stamped(genLatheProfile(rng, rng.range(3, 10)), 0);
        break;
    default: {
        disc = true;
        Point c = mkpt(0, 0);
        if (rng.coin())
            c = mkpt(rng.uniform(-0.5, 0.5) * r, rng.uniform(-0.5, 0.5) * r);
        shape.push_back(stamped(genCircle(c, r), 100));
        path = anyPath();
        break;
    }
    }
    g_caseShape = shape;
    g_casePath = path;
    Report rep0;
    const Region S = makeRegion(shape, FillRule::NonZero, Options(), &rep0);
    if (rep0.status != Status::Ok || S.empty()) {
        CHECK_MSG(false, "case " + std::to_string(k) + ": the shape is not a region");
        return;
    }
    Report rep;
    const Region R = sweep(S, path, Options(), &rep);
    g_loopSegs += detail::sweepStats().loopSegments;
    const std::string name = "case " + std::to_string(k) + " family " + std::to_string(fam);
    const bool clean = rep.status == Status::Ok && rep.attempt == 0 && rep.fanTies == 0;
    if (!clean) {
        ++g_policy;
        std::printf("%s: status %d attempt %d ties %d\n", name.c_str(), static_cast<int>(rep.status), rep.attempt, rep.fanTies);
    }
    if (rep.status == Status::Fallback)
        ++g_fallback;
    CHECK_MSG(clean, name + ": not Ok at attempt 0");
    boolcheck::P4Counts c;
    boolcheck::checkStructure(R, rep.eps, c);
    CHECK_MSG(c.faults() == 0, name + ": P4 structure");
    g4.closed += c.closed;
    g4.simple += c.simple;
    g4.repeated += c.repeated;
    g4.bulge += c.bulge;
    g4.shortSeg += c.shortSeg;
    g4.orient += c.orient;
    g4.tree += c.tree;
    g4.start += c.start;
    g4.order += c.order;
    g4.g12 += c.g12;
    const sweepcheck::Ref ref(S, path, 16, 400);
    std::string fault;
    const long wrong = sweepcheck::membership(ref, R, rep.eps, rng, 100, g_st, &fault);
    CHECK_MSG(wrong == 0, name + ": P21 " + fault);
    GUARANTEE("P21 G3 points classified against the sweep beyond 4 eps", static_cast<double>(wrong), 0.0);
    const double b = sweepcheck::boundary(ref, R, rep.eps, g_st);
    CHECK_MSG(b <= 4.0, name + ": G3 boundary " + std::to_string(b) + " eps");
    GUARANTEE("G3 sweep boundary from the exact sweep (eps)", b, 4.0);
    sweepcheck::TagStats t;
    sweepcheck::tags(ref, R, rep.eps, t);
    CHECK_MSG(t.wrongKind == 0 && t.unnamed == 0 && t.notParallel == 0, name + ": tags");
    CHECK_MSG(t.worst <= 4.0, name + ": T1 tag " + std::to_string(t.worst) + " eps");
    GUARANTEE("T1 sweep tags: segment off the set its tag names (eps)", t.worst, 4.0);
    GUARANTEE("T2 sweep tags: wrong kind, unnamed, not parallel", static_cast<double>(t.wrongKind + t.unnamed + t.notParallel),
              0.0);
    if (disc) {
        ++g_shortcut;
        CHECK_MSG(detail::sweepStats().shortcut, name + ": the shortcut");
        detail::setSweepShortcutForTest(false);
        Report r2;
        const Region B = sweep(S, path, Options(), &r2);
        detail::setSweepShortcutForTest(true);
        CHECK_MSG(r2.status == Status::Ok && r2.attempt == 0, name + ": patches of the disc not Ok");
        const double x = exclusiveOr(R, B).area();
        const double lim = 8 * std::max(rep.eps, r2.eps) * (offsetcheck::perimeter(R) + offsetcheck::perimeter(B));
        CHECK_MSG(x <= lim, name + ": the shortcut against the patches");
        GUARANTEE("P21 disc: shortcut xor patches (eps times the perimeters)", lim > 0 ? x / lim * 8 : 0.0, 8.0);
    }
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 10, 48);
    long first = 0, last = args.count;
    if (argc >= 5 && std::strcmp(argv[3], "case") == 0) {
        first = std::strtol(argv[4], nullptr, 10);
        last = first + 1;
    } else if (argc >= 5 && std::strcmp(argv[3], "long") == 0) {
        int part = 0, parts = 1;
        if (std::sscanf(argv[4], "%d/%d", &part, &parts) == 2 && parts > 0 && part >= 0 && part < parts) {
            first = args.count * part / parts;
            last = args.count * (part + 1) / parts;
        }
    }
    const auto t0 = std::chrono::steady_clock::now();
    const Rng base(args.seed);
    for (long k = first; k < last; ++k) {
        Rng rng = base.fork(static_cast<std::uint64_t>(k));
        setContext("p_sweep seed " + std::to_string(args.seed) + " case " + std::to_string(k) + "; rerun: p_sweep " +
                   std::to_string(args.seed) + " 1 case " + std::to_string(k));
        const long failures = state().failures;
        g_caseShape.clear();
        g_casePath = Path();
        runCase(k, rng);
        setContext("");
        if (state().failures > failures) {
            std::printf("case %ld failed; its inputs (the shape loops, then the path):\n", k);
            for (const Path& q : g_caseShape)
                printPath("shape loop", q);
            printPath("path", g_casePath);
        }
    }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("%ld cases (%ld discs by both ways), %ld loop segments in, in %.1f s; policy: %ld not clean, %ld Fallback; "
                "P21: %ld points, %ld classified (%ld inside, %ld outside), %ld wrong; boundary %ld points, worst %.3g eps\n",
                g_cases, g_shortcut, g_loopSegs, secs, g_policy, g_fallback, g_st.points, g_st.classified, g_st.inside, g_st.outside,
                g_st.wrong, g_st.boundaryPoints, g_st.worstBoundary);
    GUARANTEE("P4 sweep results: structure faults", static_cast<double>(g4.faults()), 0.0);
    GUARANTEE("Policy sweep: results not Ok at attempt 0", static_cast<double>(g_policy), 0.0);
    GUARANTEE("Policy sweep: Fallback", static_cast<double>(g_fallback), 0.0);
    return finish();
}
