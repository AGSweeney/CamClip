// CamClip v1. SPDX-License-Identifier: MIT
//
// Sweep (G3, 10.4, P21).
// Every result is checked for P4 (structure), the policy (Ok at attempt 0, no tie), P21
// against the definition (sweep_oracle.h: random points and points beside every result edge
// classified with a margin of 4 eps, the boundary within 4 eps of the exact sweep: G3) and the
// tags (every segment a SweepShape, SweepPath or SweepEnvelope copy lying on the set its tag
// names).
//
//   SW1  closed forms in 8 orientations at the scales 2^-4, 1 and 2^6, by the patches and by the
//        circle shortcut where it applies: a rectangle and a rounded rectangle along a line
//        (area(K) + |v| width(K)), a disc along a line (a stadium) and along an arc (an annular
//        sector with two caps), a one-point path (the translated shape).
//   SW2  the four kinds of patch one by one: line-line (parallel and not), line-arc (an arc
//        crossing the parallel of a line), arc-line, arc-arc (equal and opposite normals, equal
//        radii: a degenerate envelope), with P21.
//   SW3  lathe tools along lathe moves: a rhombic insert of 80 degrees and a 35 degree diamond
//        with nose radius 0.4 along one move (a line, a 90 degree arc), along lathe profiles
//        (genLatheProfile); a grooving tool; P21 and the tags.
//   SW4  concave shapes and shapes with holes: an L, a star with arcs, a frame (its hole open on a
//        short path, filled on a long one), a pocket outline with islands; self-crossing paths
//        (a figure eight of arcs), closed paths (a circle, a rounded rectangle), a path that
//        retraces itself, a path with arcs over half a turn.
//   SW5  the circle shortcut: discs at and off the origin along lines, arcs, profiles and
//        self-crossing paths, against the patches (xor area under 8 eps times the perimeters);
//        the tags of the shortcut.
//   SW6  safe results (P19 for sweep): with the checks failing on purpose the result
//        is the rounded box with Status::Fallback, tagged Generated, and contains the sweep.
//   SW7  refused input and edge values: NaN, an empty shape or path, a caller's eps.
//   SW8  G14: the same input twice gives the same bits; scaled by 2^-3 and 2^5 the result scales
//        exactly.
//   SW9  drawings: a stretch of the bird1 and bird2 outlines (sample directory) as the path of a
//        lathe insert and of a square tool; a pocket of bird2 swept along a short move.
//   SW10 the targets for one move, measured and printed (not a gate):
//        sweep of an insert along one move, subtract(stock, swept),
//        intersectionArea(swept, part), a back-plot frame of 8 cuts.
//   SW11 the tags of round joins written as lines in the circle shortcut
//        (p_sweep_long seed 10 case 1803): a disc (two half circles) at and off the origin along
//        three-point paths in 16 directions that turn by 1e-6 to 2e-5 rad either way, so that the
//        round join about the middle vertex has a sagitta under eps and is written as its chord;
//        every such line is tagged with the half circle its outward direction lies in (T1), at
//        least one line join a case.
//   SW12 the shared sides of the patches (cancelSharedSides): on random closed loops over a few
//        points (many equal, reversed and repeated segments), the count of every directed segment
//        less that of its reverse is the same before and after, no segment is left with its
//        reverse, and the first of equal segments stays (its tag); the sweeps of SW3 and SW4 with
//        the sides taken out and with them left in: the same set (xor area under 8 eps times the
//        perimeters), both checked against the definition.
//
// Arguments: seed, count (random paths of SW3, SW4 and SW12).

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "../unit/boolean_oracle.h"
#include "../unit/offset_oracle.h"
#include "../unit/sweep_oracle.h"
#include "arr/topology.h"
#include "offset/offset_impl.h"
#include "camclip/boolean.h"
#include "camclip/measure.h"
#include "camclip/openoffset.h"
#include "camclip/sweep.h"
#include "check.h"
#include "dxfmin.h"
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
sweepcheck::TagStats g_tags;
long g_results = 0, g_notClean = 0;

bool clean(const Report& r)
{
    return r.status == Status::Ok && r.attempt == 0 && r.fanTies == 0 && r.doubtfulFaces == 0 && r.rejectedEdges == 0;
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

Path openOf(const std::vector<Point>& pts, const std::vector<double>& bulges, std::int32_t id)
{
    Path p = loopOf(pts, bulges, id);
    p.closed = false;
    return stamped(p, id);
}

Region regionOf(const Paths& loops)
{
    Report rep;
    const Region R = makeRegion(loops, FillRule::NonZero, Options(), &rep);
    CHECK_MSG(rep.status == Status::Ok, "shape region");
    return R;
}

// A convex polygon (counter-clockwise) with every corner rounded by rn (0: sharp), the tangent
// arcs inside the corners.
Path roundedPolygon(const std::vector<Point>& v, double rn, std::int32_t id)
{
    std::vector<Point> pts;
    std::vector<double> bu;
    const std::size_t n = v.size();
    for (std::size_t i = 0; i < n; ++i) {
        const Point a = v[(i + n - 1) % n], c = v[i], b = v[(i + 1) % n];
        if (rn <= 0.0) {
            pts.push_back(c);
            bu.push_back(0.0);
            continue;
        }
        const double ux = a.x - c.x, uy = a.y - c.y, ul = std::hypot(ux, uy);
        const double wx = b.x - c.x, wy = b.y - c.y, wl = std::hypot(wx, wy);
        const double cosT = (ux * wx + uy * wy) / (ul * wl);
        const double theta = std::acos(std::max(-1.0, std::min(1.0, cosT)));   // interior angle
        const double t = rn / std::tan(theta / 2);
        pts.push_back(mkpt(c.x + t * ux / ul, c.y + t * uy / ul));
        bu.push_back(std::tan((kPi - theta) / 4));
        pts.push_back(mkpt(c.x + t * wx / wl, c.y + t * wy / wl));
        bu.push_back(0.0);
    }
    return loopOf(pts, bu, id);
}

// A lathe insert: a rhombus of the given included angle at the cutting corner and side length,
// all corners rounded by rn, the centre of the nose arc of the cutting corner at the origin, the
// insert pointing down and to the left (the cutting corner lowest-left), as on a turning tool.
Path insert(double includedDeg, double side, double rn, double rotDeg, std::int32_t id)
{
    const double a = includedDeg * kPi / 180.0;
    // Rhombus with the cutting corner at the origin, its bisector along +x.
    std::vector<Point> v = {mkpt(0, 0), mkpt(side * std::cos(a / 2), -side * std::sin(a / 2)),
                            mkpt(2 * side * std::cos(a / 2), 0), mkpt(side * std::cos(a / 2), side * std::sin(a / 2))};
    // The nose centre of the cutting corner lies on the bisector at rn / sin(a / 2).
    const double cx = rn / std::sin(a / 2);
    const double rot = rotDeg * kPi / 180.0, c = std::cos(rot), s = std::sin(rot);
    for (Point& p : v) {
        const double x = p.x - cx, y = p.y;
        p = mkpt(x * c - y * s, x * s + y * c);
    }
    return roundedPolygon(v, rn, id);
}

Paths orient(const Paths& ps, int k) { return orient8(ps, k); }

// Every check of one result.
void checkResult(const std::string& name, const Region& S, const Path& P, const Region& R, const Report& rep, Rng& rng,
                 int randomPoints = 150, int stride = 1, int samplesPerSegment = 24)
{
    ++g_results;
    if (!clean(rep)) {
        ++g_notClean;
        CHECK_MSG(false, name + ": status " + std::to_string(static_cast<int>(rep.status)) + " attempt " +
                             std::to_string(rep.attempt) + " ties " + std::to_string(rep.fanTies));
    }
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
    const sweepcheck::Ref ref(S, P, samplesPerSegment, 600);
    std::string fault;
    const long wrong = sweepcheck::membership(ref, R, rep.eps, rng, randomPoints, g_st, &fault, stride);
    CHECK_MSG(wrong == 0, name + ": P21 " + fault);
    GUARANTEE("P21 G3 points classified against the sweep beyond 4 eps", static_cast<double>(wrong), 0.0);
    const double b = sweepcheck::boundary(ref, R, rep.eps, g_st, stride);
    CHECK_MSG(b <= 4.0, name + ": G3 boundary " + std::to_string(b) + " eps");
    GUARANTEE("G3 sweep boundary from the exact sweep (eps)", b, 4.0);
    sweepcheck::TagStats t;
    sweepcheck::tags(ref, R, rep.eps, t, stride);
    CHECK_MSG(t.wrongKind == 0 && t.unnamed == 0 && t.notParallel == 0,
              name + ": tags: " + std::to_string(t.wrongKind) + " of a wrong kind, " + std::to_string(t.unnamed) +
                  " unnamed, " + std::to_string(t.notParallel) + " not parallel");
    CHECK_MSG(t.worst <= 4.0, name + ": T1 tag " + std::to_string(t.worst) + " eps");
    GUARANTEE("T1 sweep tags: segment off the set its tag names (eps)", t.worst, 4.0);
    GUARANTEE("T2 sweep tags: wrong kind, unnamed, not parallel", static_cast<double>(t.wrongKind + t.unnamed + t.notParallel),
              0.0);
    g_tags.segments += t.segments;
    g_tags.shapeCopies += t.shapeCopies;
    g_tags.pathCopies += t.pathCopies;
    g_tags.envelopes += t.envelopes;
}

Region runSweep(const Region& S, const Path& P, Report& rep, bool shortcut = true, const Options& opt = Options())
{
    detail::setSweepShortcutForTest(shortcut);
    Region R = sweep(S, P, opt, &rep);
    detail::setSweepShortcutForTest(true);
    return R;
}

double xorArea(const Region& a, const Region& b)
{
    return exclusiveOr(a, b).area();
}

// ---- SW1.

void sw1()
{
    Rng rng(101);
    for (int e : {-4, 0, 6})
        for (int k = 0; k < 8; ++k) {
            const double sc = std::ldexp(1.0, e);
            auto t = [&](const Paths& ps) { return scalePow2(orient(ps, k), e); };
            auto tp = [&](const Path& p) { return scalePow2(orient8(p, k), e); };
            const std::string tag = " k" + std::to_string(k) + " e" + std::to_string(e);
            // A rectangle w x h along v: area w h + |vx| h + |vy| w (exact in every orientation).
            {
                const double w = 3, h = 1.25, vx = 7, vy = 2.5;
                const Region S = regionOf(t({loopOf({mkpt(-1, -0.5), mkpt(2, -0.5), mkpt(2, 0.75), mkpt(-1, 0.75)}, {}, 100)}));
                const Path P = tp(openOf({mkpt(1, 2), mkpt(1 + vx, 2 + vy)}, {}, 0));
                Report rep;
                const Region R = runSweep(S, P, rep);
                const double A = (w * h + vx * h + vy * w) * sc * sc;
                CHECK_NEAR(R.area(), A, 1e-12 * A);
                GUARANTEE("SW1 rectangle along a line, area relative", std::fabs(R.area() - A) / A, 1e-12);
                checkResult("SW1 rectangle" + tag, S, P, R, rep, rng, 60);
            }
            // A rounded rectangle (half sizes hx, hy, corners rc) along v.
            {
                const double hx = 2, hy = 1, rc = 0.5, vx = -4, vy = 6;
                const Path rr = genRoundedRect(mkpt(0.25, -0.5), hx, hy, rc);
                const Region S = regionOf(t({stamped(rr, 100)}));
                const Path P = tp(openOf({mkpt(-3, 1), mkpt(-3 + vx, 1 + vy)}, {}, 0));
                Report rep;
                const Region R = runSweep(S, P, rep);
                const double A0 = 4 * hx * hy - (4 - kPi) * rc * rc;
                const double A = (A0 + 2 * ((hx - rc) * std::fabs(vy) + (hy - rc) * std::fabs(vx)) + 2 * rc * std::hypot(vx, vy)) *
                                 sc * sc;
                CHECK_NEAR(R.area(), A, 1e-12 * A);
                GUARANTEE("SW1 rounded rectangle along a line, area relative", std::fabs(R.area() - A) / A, 1e-12);
                checkResult("SW1 rounded rectangle" + tag, S, P, R, rep, rng, 60);
            }
            // A disc along a line (stadium) and along an arc (annular sector and two caps), by
            // the shortcut and by the patches.
            for (bool shortcut : {true, false}) {
                const double r = 0.75;
                const Region S = regionOf(t({stamped(genCircle(mkpt(0, 0), r), 100)}));
                const std::string how = shortcut ? " shortcut" : " patches";
                {
                    const Path P = tp(openOf({mkpt(-2, 1), mkpt(5, 4)}, {}, 0));
                    Report rep;
                    const Region R = runSweep(S, P, rep, shortcut);
                    const double A = (kPi * r * r + 2 * r * std::hypot(7.0, 3.0)) * sc * sc;
                    // The shortcut is the band without safeSide: within 3 eps of the stadium.
                    const double slack = (2 * kPi * r + 2 * std::hypot(7.0, 3.0)) * sc * 4 * rep.eps;
                    CHECK_MSG(std::fabs(R.area() - A) <= slack, "SW1 stadium area" + how + tag);
                    GUARANTEE("SW1 stadium area, in eps times the perimeter", std::fabs(R.area() - A) / slack * 4, 4.0);
                    checkResult("SW1 stadium" + how + tag, S, P, R, rep, rng, 60);
                }
                {
                    // An arc of radius rho = 4 about (1, 1), 135 degrees.
                    const double rho = 4, al = 0.75 * kPi;
                    const Path P = tp(openOf({mkpt(1 + rho, 1), mkpt(1 + rho * std::cos(al), 1 + rho * std::sin(al))},
                                             {std::tan(al / 4)}, 0));
                    Report rep;
                    const Region R = runSweep(S, P, rep, shortcut);
                    const double A = (2 * al * rho * r + kPi * r * r) * sc * sc;
                    const double slack = (2 * kPi * r + 2 * al * rho) * sc * 4 * rep.eps;
                    CHECK_MSG(std::fabs(R.area() - A) <= slack, "SW1 annular sector area" + how + tag);
                    GUARANTEE("SW1 annular sector area, in eps times the perimeter", std::fabs(R.area() - A) / slack * 4, 4.0);
                    checkResult("SW1 annular sector" + how + tag, S, P, R, rep, rng, 60);
                }
            }
            // A one-point path: the translated shape, every vertex the shape's plus p0.
            {
                const Path rr = genRoundedRect(mkpt(0.25, -0.5), 2, 1, 0.5);
                const Region S = regionOf(t({stamped(rr, 100)}));
                const Path P = tp(openOf({mkpt(3, -1)}, {}, 0));
                Report rep;
                const Region R = runSweep(S, P, rep);
                const Point p0 = P.v[0].p;
                bool same = R.size() == S.size();
                for (std::size_t i = 0; same && i < R.size(); ++i) {
                    same = R[i].path.v.size() == S[i].path.v.size();
                    for (std::size_t j = 0; same && j < R[i].path.v.size(); ++j) {
                        const Point a = R[i].path.v[j].p, b = S[i].path.v[j].p;
                        same = a.x == b.x + p0.x && a.y == b.y + p0.y && R[i].path.v[j].bulge == S[i].path.v[j].bulge &&
                               R[i].path.v[j].tag.kind == SegKind::SweepShape;
                    }
                }
                CHECK_MSG(same, "SW1 one-point path: the shape plus p0 bit for bit" + tag);
                checkResult("SW1 one-point path" + tag, S, P, R, rep, rng, 40);
            }
        }
}

// ---- SW2.

void sw2()
{
    Rng rng(202);
    struct Pair {
        const char* name;
        Paths shape;
        Path path;
    };
    std::vector<Pair> cases;
    // line-line: a triangle along a line parallel to one of its sides and not.
    const Path tri = loopOf({mkpt(0, 0), mkpt(2, 0), mkpt(0.5, 1.5)}, {}, 100);
    cases.push_back({"line-line, a side parallel", {tri}, openOf({mkpt(0, 0), mkpt(5, 0)}, {}, 0)});
    cases.push_back({"line-line, oblique", {tri}, openOf({mkpt(0, 0), mkpt(3, -2), mkpt(6, 1)}, {}, 0)});
    // line-arc: a square along arcs that turn through the parallels of its sides.
    const Path sq = loopOf({mkpt(-0.5, -0.5), mkpt(0.5, -0.5), mkpt(0.5, 0.5), mkpt(-0.5, 0.5)}, {}, 100);
    cases.push_back({"line-arc, quarter turns", {sq}, openOf({mkpt(3, 0), mkpt(0, 3), mkpt(-3, 0)}, {0.4142135623730951, 0.4142135623730951}, 0)});
    cases.push_back({"line-arc, half turn clockwise", {sq}, openOf({mkpt(-3, 0.2), mkpt(3, 0.2)}, {-1.0}, 0)});
    cases.push_back({"line-arc, arc over half a turn", {sq}, openOf({mkpt(2, 0), mkpt(0, -2)}, {std::tan(1.5 * kPi / 4)}, 0)});
    // arc-line: a lens and a D shape along polylines.
    cases.push_back({"arc-line, a lens", {stamped(genLens(mkpt(0, 0), 2, 3), 100)}, openOf({mkpt(0, 0), mkpt(4, 1), mkpt(4, 5)}, {}, 0)});
    cases.push_back({"arc-line, a D", {stamped(genDShape(mkpt(0, 0), 1.5, 0.5), 100)}, openOf({mkpt(0, 0), mkpt(-3, 2), mkpt(1, 4)}, {}, 0)});
    // arc-arc: a disc of 4 arcs (not a circle loop for the shortcut: two radii) along arcs.
    const Path blob = loopOf({mkpt(1, 0), mkpt(0, 1), mkpt(-1, 0), mkpt(0, -1)}, {0.4142135623730951, 0.3, 0.4142135623730951, 0.5}, 100);
    cases.push_back({"arc-arc, convex shape", {blob}, openOf({mkpt(3, 0), mkpt(0, 3), mkpt(-2, 1)}, {0.4142135623730951, -0.3}, 0)});
    // arc-arc with equal radii (the inner envelope of radius 0): a disc of radius 1 as 3 arcs
    // (the shortcut off) along an arc of radius 1.
    cases.push_back({"arc-arc, equal radii", {stamped(genCircle(mkpt(0, 0), 1), 100)}, openOf({mkpt(1, 0), mkpt(-1, 0)}, {1.0}, 0)});
    cases.push_back({"arc-arc, path radius below the shape's", {stamped(genCircle(mkpt(0, 0), 1), 100)},
                     openOf({mkpt(0.5, 0), mkpt(0, 0.5), mkpt(-0.5, 0)}, {0.4142135623730951, 0.4142135623730951}, 0)});
    // A concave arc in the shape (a crescent) along an arc.
    cases.push_back({"arc-arc, a crescent", {loopOf({mkpt(-1, 0), mkpt(1, 0)}, {1.0, -0.4}, 100)},
                     openOf({mkpt(0, 0), mkpt(2, 2)}, {0.6}, 0)});
    for (const Pair& c : cases)
        for (bool shortcut : {true, false}) {
            const Region S = regionOf(c.shape);
            Report rep;
            const Region R = runSweep(S, c.path, rep, shortcut);
            checkResult(std::string("SW2 ") + c.name + (shortcut ? "" : " (patches)"), S, c.path, R, rep, rng, 300);
        }
}

// ---- SW3.

void sw3(long count)
{
    Rng rng(303);
    const double rn = 0.4;
    const std::vector<Path> tools = {insert(80, 12.7 / 2, rn, 225, 100), insert(35, 11.0 / 2, rn, 210, 101),
                                     roundedPolygon({mkpt(-1.5, 0), mkpt(1.5, 0), mkpt(1.5, 12), mkpt(-1.5, 12)}, 0.2, 102)};
    const char* toolName[] = {"80 degree insert", "35 degree diamond", "grooving tool"};
    for (std::size_t ti = 0; ti < tools.size(); ++ti) {
        const Region S = regionOf({tools[ti]});
        const std::string tn = toolName[ti];
        // One move: a facing line, a taper, a 90 degree arc (G2 and G3).
        const std::vector<Path> moves = {openOf({mkpt(40, 20), mkpt(40, 2)}, {}, 0), openOf({mkpt(30, 10), mkpt(10, 14)}, {}, 0),
                                         openOf({mkpt(20, 10), mkpt(10, 20)}, {-0.4142135623730951}, 0),
                                         openOf({mkpt(20, 10), mkpt(10, 20)}, {0.4142135623730951}, 0)};
        for (std::size_t m = 0; m < moves.size(); ++m) {
            Report rep;
            const Region R = runSweep(S, moves[m], rep);
            checkResult("SW3 " + tn + " move " + std::to_string(m), S, moves[m], R, rep, rng, 300);
        }
        // Lathe profiles: the finishing chain as the path of the tool.
        for (long k = 0; k < count; ++k) {
            const Path prof = stamped(genLatheProfile(rng, rng.range(3, 8)), 0);
            Report rep;
            const Region R = runSweep(S, prof, rep);
            checkResult("SW3 " + tn + " profile " + std::to_string(k), S, prof, R, rep, rng, 150);
        }
    }
}

// ---- SW4.

void sw4(long count)
{
    Rng rng(404);
    const Path L = loopOf({mkpt(0, 0), mkpt(3, 0), mkpt(3, 1), mkpt(1, 1), mkpt(1, 3), mkpt(0, 3)}, {}, 100);
    const Path star = stamped(randomStarLoop(rng, 9, mkpt(0, 0), 0.8, 2.0, 0.5), 100);
    const Paths frame = {loopOf({mkpt(-2, -2), mkpt(2, -2), mkpt(2, 2), mkpt(-2, 2)}, {}, 100),
                         loopOf({mkpt(-1, -1), mkpt(-1, 1), mkpt(1, 1), mkpt(1, -1)}, {}, 101)};
    // A pocket outline with two islands: a rounded rectangle with a circular and a square island.
    const Paths pocket = {stamped(genRoundedRect(mkpt(0, 0), 4, 2.5, 0.8), 100), stamped(reversedCopy(genCircle(mkpt(-2, 0), 0.7)), 101),
                          stamped(reversedCopy(genRect(1, -1, 2.5, 1)), 102)};
    const std::vector<std::pair<std::string, Paths>> shapes = {
        {"L", {L}}, {"star", {star}}, {"frame", frame}, {"pocket", pocket}};
    std::vector<std::pair<std::string, Path>> paths = {
        {"short line", openOf({mkpt(0, 0), mkpt(0.6, 0.3)}, {}, 0)},
        {"long line", openOf({mkpt(0, 0), mkpt(6, 3)}, {}, 0)},
        {"figure eight of arcs", openOf({mkpt(0, 0), mkpt(4, 0), mkpt(0, 0)}, {1.0, -1.0}, 0)},
        {"closed circle", stamped(genCircle(mkpt(1, 1), 3), 0)},
        {"closed rounded rectangle", stamped(genRoundedRect(mkpt(0, 0), 5, 3, 1), 0)},
        {"retraced", openOf({mkpt(0, 0), mkpt(5, 2), mkpt(0, 0)}, {}, 0)},
        {"arc over half a turn", openOf({mkpt(3, 0), mkpt(0, -3)}, {std::tan(1.5 * kPi / 4)}, 0)},
        {"tangent fillets", openOf({mkpt(0, 0), mkpt(4, 0), mkpt(5, 1), mkpt(5, 4)}, {0.0, 0.4142135623730951, 0.0}, 0)},
    };
    Box box;
    box.xmin = box.ymin = -6;
    box.xmax = box.ymax = 6;
    for (long k = 0; k < count; ++k)
        paths.push_back({"random " + std::to_string(k), stamped(randomOpenPath(rng, rng.range(2, 12), box, 0.4, 0.8), 0)});
    for (const auto& s : shapes) {
        const Region S = regionOf(s.second);
        for (const auto& p : paths) {
            Report rep;
            const Region R = runSweep(S, p.second, rep);
            checkResult("SW4 " + s.first + " along " + p.first, S, p.second, R, rep, rng, 120);
            if (s.first == "frame" && p.first == "short line")
                CHECK_MSG(R.size() == 2, "SW4 frame along a short line keeps its hole");
            if (s.first == "frame" && p.first == "long line")
                CHECK_MSG(R.size() == 1, "SW4 frame along a long line: the hole is filled");
        }
    }
}

// ---- SW5.

void sw5(long count)
{
    Rng rng(505);
    std::vector<Path> paths = {openOf({mkpt(0, 0), mkpt(6, 2)}, {}, 0), openOf({mkpt(4, 0), mkpt(-4, 0)}, {0.7}, 0),
                               openOf({mkpt(0, 0), mkpt(4, 0), mkpt(0, 0)}, {1.0, -1.0}, 0), stamped(genCircle(mkpt(0, 0), 2), 0),
                               openOf({mkpt(0, 0)}, {}, 0)};
    for (long k = 0; k < count; ++k)
        paths.push_back(stamped(genLatheProfile(rng, rng.range(3, 7)), 0));
    double worst = 0;
    for (const Point c : {mkpt(0, 0), mkpt(0.3, -0.2)})
        for (const double r : {0.2, 0.8, 2.5})
            for (std::size_t i = 0; i < paths.size(); ++i) {
                const Region S = regionOf({stamped(genCircle(c, r), 100)});
                Report r1, r2;
                const Region A = runSweep(S, paths[i], r1, true);
                CHECK_MSG(detail::sweepStats().shortcut, "SW5 the shortcut was taken");
                const Region B = runSweep(S, paths[i], r2, false);
                CHECK_MSG(!detail::sweepStats().shortcut, "SW5 the patches were used");
                const double x = xorArea(A, B);
                const double lim = 8 * std::max(r1.eps, r2.eps) * (offsetcheck::perimeter(A) + offsetcheck::perimeter(B));
                CHECK_MSG(x <= lim, "SW5 shortcut against the patches, path " + std::to_string(i));
                worst = std::max(worst, x / lim * 8);
                checkResult("SW5 disc shortcut path " + std::to_string(i), S, paths[i], A, r1, rng, 80);
                checkResult("SW5 disc patches path " + std::to_string(i), S, paths[i], B, r2, rng, 80);
            }
    GUARANTEE("SW5 P21 disc: shortcut xor patches (eps times the perimeters)", worst, 8.0);
}

// ---- SW6.

void sw6()
{
    Rng rng(606);
    const Region S = regionOf({insert(80, 6, 0.4, 225, 100)});
    const Region D = regionOf({stamped(genCircle(mkpt(0, 0), 0.5), 100)});
    const Path P = openOf({mkpt(0, 0), mkpt(10, -3), mkpt(12, 4)}, {0.0, 0.3}, 0);
    for (int which = 0; which < 2; ++which) {
        const Region& shape = which == 0 ? S : D;
        // The patches go through the driver of the arrangement, the shortcut through offsetOpen.
        detail::setTopologyCheckFailForTest(4);
        detail::setOffsetCheckFailForTest(4);
        Report rep;
        const Region F = sweep(shape, P, Options(), &rep);
        detail::setTopologyCheckFailForTest(-1);
        detail::setOffsetCheckFailForTest(-1);
        CHECK_MSG(rep.status == Status::Fallback && F.status() == Status::Fallback, "SW6 Fallback status");
        bool generated = !F.empty();
        for (const Contour& c : F.contours())
            for (const camclip::Vertex& v : c.path.v)
                generated = generated && v.tag.kind == SegKind::Generated;
        CHECK_MSG(generated, "SW6 the safe result is tagged Generated");
        Report r2;
        const Region R = sweep(shape, P, Options(), &r2);
        const Region out = subtract(R, F);
        CHECK_MSG(out.area() <= 0.0, "SW6 the safe result contains the sweep");
        GUARANTEE("SW6 P19 sweep: area of the sweep outside the safe result", std::max(0.0, out.area()), 0.0);
        // Points of the sweep (by the reference) are in the safe result.
        const sweepcheck::Ref ref(shape, P, 24, 400);
        long missed = 0;
        const Box b = R.bounds();
        for (int i = 0; i < 400; ++i) {
            const Point q = mkpt(rng.uniform(b.xmin, b.xmax), rng.uniform(b.ymin, b.ymax));
            if (ref.depth(q) > 0 && refWinding(F.paths(), q) == 0)
                ++missed;
        }
        CHECK_MSG(missed == 0, "SW6 points of the sweep outside the safe result");
    }
}

// ---- SW7.

void sw7()
{
    const Region S = regionOf({insert(80, 6, 0.4, 225, 100)});
    const double nan = std::nan("");
    Report rep;
    // Built by hand: stamped() refuses a path outside the domain.
    Path bad1, bad2;
    bad1.v.resize(2);
    bad1.v[1].p = mkpt(nan, 1);
    bad2.v.resize(2);
    bad2.v[1].p = mkpt(1, 1);
    bad2.v[0].bulge = nan;
    Region R = sweep(S, bad1, Options(), &rep);
    CHECK_MSG(R.empty() && rep.status == Status::InvalidInput, "SW7 NaN in the path");
    R = sweep(S, bad2, Options(), &rep);
    CHECK_MSG(R.empty() && rep.status == Status::InvalidInput, "SW7 NaN bulge");
    R = sweep(Region(), openOf({mkpt(0, 0), mkpt(1, 1)}, {}, 0), Options(), &rep);
    CHECK_MSG(R.empty() && rep.status == Status::Ok, "SW7 empty shape");
    R = sweep(S, Path(), Options(), &rep);
    CHECK_MSG(R.empty() && rep.status == Status::Ok, "SW7 empty path");
    Options bad;
    bad.eps = -1;
    R = sweep(S, openOf({mkpt(0, 0), mkpt(1, 1)}, {}, 0), bad, &rep);
    CHECK_MSG(R.empty() && rep.status == Status::InvalidInput, "SW7 negative eps");
    Path far;
    far.v.resize(2);
    far.v[1].p = mkpt(1e300, 1);
    R = sweep(S, far, Options(), &rep);
    CHECK_MSG(R.empty() && rep.status == Status::InvalidInput, "SW7 outside the domain");
    // A caller's eps is honoured and reported.
    Options o;
    o.eps = 1e-6;
    R = sweep(S, openOf({mkpt(0, 0), mkpt(10, 1)}, {}, 0), o, &rep);
    CHECK_MSG(rep.status == Status::Ok && rep.eps == 1e-6 && R.tolerance() == 1e-6, "SW7 caller's eps");
    // A path whose points are within eps / 2: the translated shape.
    R = sweep(S, openOf({mkpt(1, 1), mkpt(1 + 1e-14, 1)}, {}, 0), Options(), &rep);
    CHECK_MSG(rep.status == Status::Ok && std::fabs(R.area() - S.area()) <= 1e-12 * S.area(), "SW7 a path of one point");
}

// ---- SW8.

void sw8()
{
    Rng rng(808);
    int notDet = 0, notExact = 0, cases = 0;
    const std::vector<Region> shapes = {regionOf({insert(80, 6, 0.4, 225, 100)}), regionOf({insert(35, 5, 0.4, 210, 100)}),
                                        regionOf({stamped(genCircle(mkpt(0, 0), 0.4), 100)})};
    for (const Region& S : shapes)
        for (int k = 0; k < 4; ++k) {
            const Path P = stamped(genLatheProfile(rng, rng.range(3, 7)), 0);
            ++cases;
            Report a, b;
            const Region R1 = sweep(S, P, Options(), &a);
            const Region R2 = sweep(S, P, Options(), &b);
            if (!boolcheck::sameRegion(R1, R2))
                ++notDet;
            for (int e : {-3, 5}) {
                const Region Se = transformed(S, Transform::scale(std::ldexp(1.0, e)));
                const Region Re = sweep(Se, scalePow2(P, e), Options());
                const Region want = transformed(R1, Transform::scale(std::ldexp(1.0, e)));
                if (!boolcheck::sameLoops(Re, want))
                    ++notExact;
            }
        }
    CHECK_MSG(notDet == 0, "SW8 determinism");
    CHECK_MSG(notExact == 0, "SW8 exact under 2^k");
    GUARANTEE("G14 sweep: not deterministic", notDet, 0.0);
    GUARANTEE("G14 sweep: not exact under scaling by 2^k", notExact, 0.0);
    std::printf("SW8 G14: %d cases, %d not deterministic, %d not exact under 2^k\n", cases, notDet, notExact);
}

// ---- SW9.

void sw9()
{
    Rng rng(909);
    for (const char* file : {"bird1.dxf", "bird2.dxf"}) {
        const std::string path = std::string(sampleDir()) + "/" + file;
        if (!fileExists(path.c_str())) {
            SKIP(std::string("SW9: ") + path + " is missing");
            continue;
        }
        DxfDrawing dw;
        std::string error;
        if (!readDxf(path, dw, &error)) {
            CHECK_MSG(false, std::string("SW9: ") + file + " not read: " + error);
            continue;
        }
        std::size_t main = 0;
        for (std::size_t i = 0; i < dw.contours.size(); ++i)
            if (dw.contours[i].path.v.size() > dw.contours[main].path.v.size())
                main = i;
        const double mm = 1.0 / dw.toMm;
        // A stretch of 250 vertices of the main outline, as an open path.
        const Path& outline = dw.contours[main].path;
        Path stretch;
        const std::size_t n = std::min<std::size_t>(250, outline.v.size());
        for (std::size_t i = 0; i < n; ++i)
            stretch.v.push_back(outline.v[i]);
        stretch.v.back().bulge = 0.0;
        stretch = stamped(stretch, 0);
        const std::vector<std::pair<std::string, Path>> tools = {
            {"80 degree insert", insert(80, 6 * mm, 0.4 * mm, 225, 100)},
            {"square 1 mm", loopOf({mkpt(-0.5 * mm, -0.5 * mm), mkpt(0.5 * mm, -0.5 * mm), mkpt(0.5 * mm, 0.5 * mm), mkpt(-0.5 * mm, 0.5 * mm)},
                                  {}, 100)}};
        for (const auto& t : tools) {
            const Region S = regionOf({t.second});
            const auto t0 = std::chrono::steady_clock::now();
            Report rep;
            const Region R = sweep(S, stretch, Options(), &rep);
            const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            std::printf("SW9 %s: %s along %zu vertices of the outline: %zu loops, %zu segments, %.3f s\n", file, t.first.c_str(),
                        stretch.v.size(), R.size(), R.segmentCount(), s);
            checkResult(std::string("SW9 ") + file + " " + t.first, S, stretch, R, rep, rng, 100, 3, 4);
        }
        if (std::string(file) == "bird2.dxf") {
            // The drawing's smallest closed contours as a shape with its nesting (a pocket with
            // islands where it has them), swept along a short move.
            Paths loops;
            for (const DxfContour& c : dw.contours)
                if (c.path.closed && c.path.v.size() < 200)
                    loops.push_back(stamped(c.path, static_cast<std::int32_t>(100 + loops.size())));
            if (loops.size() > 6)
                loops.resize(6);
            if (!loops.empty()) {
                const Region S0 = regionOf(loops);
                const Box b = S0.bounds();
                const Region S = translated(S0, -(b.xmin + b.xmax) / 2, -(b.ymin + b.ymax) / 2);
                const Path P = openOf({mkpt(0, 0), mkpt(2 * mm, 1 * mm), mkpt(3 * mm, 3 * mm)}, {0.0, 0.2}, 0);
                Report rep;
                const Region R = sweep(S, P, Options(), &rep);
                std::printf("SW9 bird2: %zu small contours (%zu segments) along a move: %zu loops\n", loops.size(),
                            S.segmentCount(), R.size());
                checkResult("SW9 bird2 contours along a move", S, P, R, rep, rng, 150);
            }
        }
    }
}

// ---- SW10.

double bestMicros(int reps, const std::function<void()>& f)
{
    double best = 1e300;
    for (int round = 0; round < 5; ++round) {
        const auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < reps; ++i)
            f();
        const double us = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count() / reps;
        best = std::min(best, us);
    }
    return best;
}

void sw10()
{
    // The insert (8 segments) along one move of a finishing chain.
    const Region S = regionOf({insert(80, 6.35, 0.4, 225, 100)});
    const Path line = openOf({mkpt(30, 12), mkpt(12, 15)}, {}, 0);
    const Path arc = openOf({mkpt(20, 10), mkpt(10, 20)}, {-0.4142135623730951}, 0);
    // A stock of a few hundred segments: a bar turned by earlier passes (a staircase with arcs).
    Path stock;
    {
        std::vector<Point> pts;
        std::vector<double> bu;
        pts.push_back(mkpt(-5, 0));
        bu.push_back(0);
        pts.push_back(mkpt(60, 0));
        bu.push_back(0);
        double x = 60, y = 25;
        pts.push_back(mkpt(x, y));
        bu.push_back(0);
        for (int i = 0; i < 70 && x > 0; ++i) {
            const double nx = x - 0.8, ny = y + ((i % 2) ? 0.05 : -0.05);
            pts.push_back(mkpt(nx, ny));
            bu.push_back((i % 3) == 0 ? 0.05 : 0.0);
            x = nx;
            y = ny;
        }
        pts.push_back(mkpt(-5, y));
        bu.push_back(0);
        stock = loopOf(pts, bu, 1);
    }
    const Region stockR = regionOf({stock});
    const Region part = regionOf({loopOf({mkpt(0, 0), mkpt(50, 0), mkpt(50, 9), mkpt(20, 9), mkpt(0, 12)}, {}, 2)});
    // A named array, not a braced list of pairs (GCC 15 -Wdangling-reference).
    const std::pair<std::string, Path> moves[2] = {{"line", line}, {"90 degree arc", arc}};
    for (const auto& mv : moves) {
        Region swept;
        const double tSweep = bestMicros(40, [&] { swept = sweep(S, mv.second); });
        const detail::SweepStats st = detail::sweepStats();
        Region cut;
        const double tSub = bestMicros(20, [&] { cut = subtract(stockR, swept); });
        double ia = 0;
        const double tIa = bestMicros(20, [&] { ia = intersectionArea(swept, part); });
        std::printf("SW10 %s move: sweep %.1f us (target 30; %d shape segs, %d pieces, %d loop segments in, %zu out); "
                    "subtract from a stock of %zu segments %.1f us (target 150); intersectionArea %.1f us (target 100)\n",
                    mv.first.c_str(), tSweep, st.shapeSegments, st.pieces, st.loopSegments, swept.segmentCount(),
                    stockR.segmentCount(), tSub, tIa);
        CHECK(swept.status() == Status::Ok && cut.status() == Status::Ok && std::isfinite(ia));
    }
    // A back-plot frame: 8 cuts, each a sweep and a subtract from the running stock.
    const double tFrame = bestMicros(2, [&] {
        Region st = stockR;
        for (int c = 0; c < 8; ++c) {
            const Path mv = openOf({mkpt(55 - 6 * c, 24), mkpt(52 - 6 * c, 20)}, {}, 0);
            st = subtract(st, sweep(S, mv));
        }
    });
    std::printf("SW10 back-plot frame of 8 cuts: %.0f us (target 2000, budget 8000)\n", tFrame);
}

// ---- SW11.

void sw11()
{
    Rng rng(1111);
    // A turn whose join has a sagitta of `sag` eps: above 1/16 (a flatter join is not made, rawcurve.cpp
    // flatCorner) and below 1 it is a line; below 1/16 the two pieces meet and there is none.
    long cases = 0, lineJoins = 0, without = 0, flat = 0;
    for (const Point c : {mkpt(0, 0), mkpt(0.21, -0.13)})
        for (const double r : {0.7, 3.0})
            for (int dir = 0; dir < 16; ++dir)
                for (const double sag : {-0.8, -0.1, -0.04, -0.001, 0.001, 0.04, 0.1, 0.8}) {
                    const double a = 2.0 * 3.14159265358979323846 * dir / 16.0 + 0.01;
                    const Point p1 = mkpt(10 * std::cos(a), 10 * std::sin(a));
                    const Region S = regionOf({stamped(genCircle(c, r), 100)});
                    const auto path = [&](double turn) {
                        return openOf({mkpt(0, 0), p1, mkpt(p1.x + 10 * std::cos(a + turn), p1.y + 10 * std::sin(a + turn))}, {}, 0);
                    };
                    Report rep;
                    runSweep(S, path(1e-3), rep, true);       // for the eps of the sweep
                    const double turn = std::copysign(std::sqrt(8.0 * std::fabs(sag) * rep.eps / r), sag);
                    const Path P = path(turn);
                    const Region R = runSweep(S, P, rep, true);
                    CHECK_MSG(detail::sweepStats().shortcut, "SW11 the shortcut was taken");
                    long lines = 0;
                    for (const Contour& C : R.contours())
                        for (const camclip::Vertex& v : C.path.v)
                            if (v.tag.kind == SegKind::SweepShape && v.bulge == 0.0)
                                ++lines;
                    ++cases;
                    lineJoins += lines;
                    if (std::fabs(sag) < 0.0625)
                        flat += lines;
                    else if (lines == 0)
                        ++without;
                    checkResult("SW11 disc r " + std::to_string(r) + " direction " + std::to_string(dir) + " turn " + std::to_string(turn), S,
                                P, R, rep, rng, 40);
                }
    std::printf("SW11: %ld cases, %ld round joins written as lines\n", cases, lineJoins);
    CHECK_MSG(flat == 0, "SW11 joins at corners too flat for one: " + std::to_string(flat));
    CHECK_MSG(without == 0, "SW11 cases with no join written as a line (not exercised): " + std::to_string(without));
}

// ---- SW12.

using Directed = std::tuple<double, double, double, double, double>;   // from, to, bulge

// The tags of every directed segment in the order of the call, those of no length left out.
std::map<Directed, std::vector<std::int32_t>> directed(const Paths& loops)
{
    std::map<Directed, std::vector<std::int32_t>> m;
    for (const Path& L : loops)
        for (std::size_t i = 0; i < L.v.size(); ++i) {
            const camclip::Vertex &a = L.v[i], &b = L.v[(i + 1) % L.v.size()];
            if (a.p.x != b.p.x || a.p.y != b.p.y)
                m[Directed(a.p.x, a.p.y, b.p.x, b.p.y, a.bulge)].push_back(a.tag.seg);
        }
    return m;
}

long copies(const std::map<Directed, std::vector<std::int32_t>>& m, const Directed& d)
{
    const auto it = m.find(d);
    return it == m.end() ? 0 : static_cast<long>(it->second.size());
}

Directed reverseOf(const Directed& d)
{
    return Directed(std::get<2>(d), std::get<3>(d), std::get<0>(d), std::get<1>(d), -std::get<4>(d));
}

void sw12(long count)
{
    Rng rng(1212);
    long taken = 0, untouched = 0;
    const double bulge[] = {0.0, 0.0, 0.5, -0.5, 1.0, -1.0};
    for (long k = 0; k < 400 * count; ++k) {
        const int points = static_cast<int>(rng.range(2, 8));
        Paths loops;
        std::int32_t id = 0;
        const int n = static_cast<int>(rng.range(1, 10));
        for (int i = 0; i < n; ++i) {
            Path L;
            L.closed = true;
            const int m = static_cast<int>(rng.range(2, 6));
            for (int j = 0; j < m; ++j) {
                camclip::Vertex v;
                const int at = static_cast<int>(rng.range(0, points - 1));
                v.p = mkpt(at % 3, at / 3);
                v.bulge = bulge[rng.range(0, 5)];
                v.tag.seg = id++;
                L.v.push_back(v);
            }
            loops.push_back(L);
        }
        const auto before = directed(loops);
        long sides = 0;
        for (const auto& e : before)
            sides += static_cast<long>(e.second.size());
        const int out = detail::cancelSharedSides(loops);
        const auto after = directed(loops);
        long left = 0, wrong = 0;
        for (const auto& e : before)
            wrong += copies(after, e.first) != std::max(0L, copies(before, e.first) - copies(before, reverseOf(e.first)));
        for (const auto& e : after) {
            left += static_cast<long>(e.second.size());
            const auto was = before.find(e.first);
            std::vector<std::int32_t> tags = e.second;
            std::sort(tags.begin(), tags.end());
            wrong += was == before.end() || !std::equal(tags.begin(), tags.end(), was->second.begin());
        }
        CHECK_MSG(wrong == 0, "SW12 loops " + std::to_string(k) + ": " + std::to_string(wrong) + " segments wrong");
        CHECK_MSG(sides - left == out, "SW12 loops " + std::to_string(k) + ": the number taken out");
        taken += out;
        untouched += out == 0;
    }
    CHECK_MSG(taken > 0 && untouched > 0, "SW12 loops with and without shared sides");

    const std::vector<Paths> shapes = {
        {insert(80, 12.7 / 2, 0.4, 225, 100)},
        {loopOf({mkpt(0, 0), mkpt(3, 0), mkpt(3, 1), mkpt(1, 1), mkpt(1, 3), mkpt(0, 3)}, {}, 100)},
        {stamped(randomStarLoop(rng, 9, mkpt(0, 0), 0.8, 2.0, 0.5), 100)},
        {loopOf({mkpt(-2, -2), mkpt(2, -2), mkpt(2, 2), mkpt(-2, 2)}, {}, 100),
         loopOf({mkpt(-1, -1), mkpt(-1, 1), mkpt(1, 1), mkpt(1, -1)}, {}, 101)}};
    std::vector<Path> paths = {openOf({mkpt(0, 0), mkpt(6, 3)}, {}, 0), openOf({mkpt(20, 10), mkpt(10, 20)}, {0.4142135623730951}, 0),
                               openOf({mkpt(0, 0), mkpt(5, 2), mkpt(0, 0)}, {}, 0), stamped(genCircle(mkpt(1, 1), 3), 0),
                               openOf({mkpt(0, 0), mkpt(4, 0), mkpt(5, 1), mkpt(5, 4)}, {0.0, 0.4142135623730951, 0.0}, 0)};
    Box box;
    box.xmin = box.ymin = -6;
    box.xmax = box.ymax = 6;
    for (long k = 0; k < count; ++k)
        paths.push_back(stamped(randomOpenPath(rng, static_cast<int>(rng.range(2, 8)), box, 0.4, 0.8), 0));
    double worst = 0;
    long sidesOut = 0, sidesAll = 0;
    for (std::size_t s = 0; s < shapes.size(); ++s)
        for (std::size_t i = 0; i < paths.size(); ++i) {
            const std::string name = "SW12 shape " + std::to_string(s) + " path " + std::to_string(i);
            const Region S = regionOf(shapes[s]);
            Report r1, r2;
            const Region A = runSweep(S, paths[i], r1, false);   // the general construction
            const int out = detail::sweepStats().cancelled, in = detail::sweepStats().loopSegments;
            detail::setSweepCancelForTest(false);
            const Region B = runSweep(S, paths[i], r2, false);
            detail::setSweepCancelForTest(true);
            CHECK_MSG(out > 0 && detail::sweepStats().cancelled == 0, name + ": sides taken out and left in");
            // Segments without length go too and are not counted.
            CHECK_MSG(out + in <= detail::sweepStats().loopSegments, name + ": the count of the sides");
            sidesOut += out;
            sidesAll += out + in;
            const double x = xorArea(A, B);
            const double lim = 8 * std::max(r1.eps, r2.eps) * (offsetcheck::perimeter(A) + offsetcheck::perimeter(B));
            CHECK_MSG(x <= lim, name + ": with and without the shared sides");
            worst = std::max(worst, x / lim * 8);
            checkResult(name, S, paths[i], A, r1, rng, 60, 2);
            checkResult(name + ", sides left in", S, paths[i], B, r2, rng, 60, 2);
        }
    std::printf("SW12: %ld random segments taken out; of the sweeps %ld of %ld\n", taken, sidesOut, sidesAll);
    GUARANTEE("SW12 P21 sweep: shared sides taken out xor left in (eps times the perimeters)", worst, 8.0);
}

} // namespace

// ---- SW13. The convex shortcut: a shape of one convex loop along one line is built directly (the
// back of the shape at the start, its front at the end, two lines between), not from patches. Against
// the patches on convex polygons, rounded polygons, a half disc, the insert and its polygon, along random
// lines, lines parallel to a side, along a side exactly, very short and long lines; every result
// checked. A shape that is not convex and a path of two segments take the patches.

void sw13(long count)
{
    Rng rng(1313);
    std::vector<std::pair<std::string, Paths>> shapes = {
        {"rectangle", {loopOf({mkpt(-1, -0.5), mkpt(1, -0.5), mkpt(1, 0.5), mkpt(-1, 0.5)}, {}, 100)}},
        {"half disc", {loopOf({mkpt(-1, 0), mkpt(1, 0)}, {0.0, 1.0}, 100)}},
        {"insert", {insert(80.0, 6.35, 0.4, 45.0, 100)}},
        {"insert 35", {insert(35.0, 3.0, 0.2, 10.0, 100)}},
        {"60-gon", {stamped(genRegularPolygon(60, mkpt(0.2, -0.1), 1.5, 0.1), 100)}}};
    for (long k = 0; k < count / 2 + 2; ++k) {
        // points on a circle in increasing angle: a convex polygon, rounded or not
        const int n = rng.range(3, 9);
        std::vector<double> ang;
        for (int i = 0; i < n; ++i)
            ang.push_back(rng.uniform(0.0, 2 * kPi));
        std::sort(ang.begin(), ang.end());
        std::vector<Point> v;
        for (const double a : ang)
            v.push_back(mkpt(2 * std::cos(a) + 0.3, 2 * std::sin(a) - 0.2));
        bool ok = true;     // corners far enough apart for the rounding
        for (std::size_t i = 0; i < v.size(); ++i) {
            const Point& w = v[(i + 1) % v.size()];
            ok = ok && std::hypot(v[i].x - w.x, v[i].y - w.y) > 0.5;
        }
        if (!ok)
            continue;
        shapes.push_back({"polygon " + std::to_string(k), {loopOf(v, {}, 100)}});
        shapes.push_back({"rounded polygon " + std::to_string(k), {roundedPolygon(v, rng.uniform(0.02, 0.2), 100)}});
    }
    double worst = 0;
    long taken = 0, results = 0;
    for (const auto& sh : shapes) {
        const Region S = regionOf(sh.second);
        // the moves: random lines, the axes, along each side of the shape and against it
        std::vector<Path> paths = {openOf({mkpt(0, 0), mkpt(5, 0)}, {}, 0), openOf({mkpt(0, 0), mkpt(0, -3)}, {}, 0),
                                   openOf({mkpt(1, 1), mkpt(1 + 1e-6, 1 + 3e-7)}, {}, 0),
                                   openOf({mkpt(-40, 30), mkpt(60, -20)}, {}, 0)};
        for (int i = 0; i < 4; ++i) {
            const double a = rng.uniform(0.0, 2 * kPi), l = rng.uniform(0.1, 8.0);
            paths.push_back(openOf({mkpt(0.5, -0.5), mkpt(0.5 + l * std::cos(a), -0.5 + l * std::sin(a))}, {}, 0));
        }
        const Path& loop = S[0].path;
        const std::size_t step = std::max<std::size_t>(1, loop.v.size() / 6);   // at most about 6 sides
        for (std::size_t i = 0; i < loop.v.size(); i += step) {
            const Point a = loop.v[i].p, b = loop.v[(i + 1) % loop.v.size()].p;
            if (loop.v[i].bulge != 0.0)
                continue;
            paths.push_back(openOf({mkpt(0, 0), mkpt(2 * (b.x - a.x), 2 * (b.y - a.y))}, {}, 0));
            paths.push_back(openOf({mkpt(0, 0), mkpt(-(b.x - a.x), -(b.y - a.y))}, {}, 0));
        }
        for (std::size_t i = 0; i < paths.size(); ++i) {
            const std::string name = "SW13 " + sh.first + " path " + std::to_string(i);
            Report r1, r2;
            const Region A = runSweep(S, paths[i], r1, true);
            const bool took = detail::sweepStats().shortcut;
            CHECK_MSG(took, name + ": the shortcut was taken");
            taken += took;
            const Region B = runSweep(S, paths[i], r2, false);
            const double x = xorArea(A, B);
            const double lim = 8 * std::max(r1.eps, r2.eps) * (offsetcheck::perimeter(A) + offsetcheck::perimeter(B));
            CHECK_MSG(x <= lim, name + ": the shortcut against the patches");
            worst = std::max(worst, x / lim * 8);
            if (results++ % 10 == 0)
                checkResult(name, S, paths[i], A, r1, rng, 40);
        }
    }
    // Not convex, and two segments: the patches.
    {
        const Region L = regionOf({loopOf({mkpt(0, 0), mkpt(3, 0), mkpt(3, 1), mkpt(1, 1), mkpt(1, 3), mkpt(0, 3)}, {}, 100)});
        Report r;
        const Path line = openOf({mkpt(0, 0), mkpt(4, 1)}, {}, 0);
        const Region A = runSweep(L, line, r, true);
        CHECK_MSG(!detail::sweepStats().shortcut, "SW13 an L shape takes the patches");
        checkResult("SW13 L shape", L, line, A, r, rng, 60);
        const Region R = regionOf({loopOf({mkpt(-1, -0.5), mkpt(1, -0.5), mkpt(1, 0.5), mkpt(-1, 0.5)}, {}, 100)});
        const Path two = openOf({mkpt(0, 0), mkpt(4, 1), mkpt(5, 3)}, {}, 0);
        const Region B = runSweep(R, two, r, true);
        CHECK_MSG(!detail::sweepStats().shortcut, "SW13 a path of two lines takes the patches");
        checkResult("SW13 two lines", R, two, B, r, rng, 60);
    }
    std::printf("SW13: %ld results by the convex shortcut\n", taken);
    GUARANTEE("SW13 P21 convex line sweep: shortcut xor patches (eps times the perimeters)", worst, 8.0);
}

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 10, 2);
    auto timed = [](const char* name, const std::function<void()>& f) {
        const auto t0 = std::chrono::steady_clock::now();
        f();
        std::printf("%s: %.1f s\n", name, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    };
    timed("SW1", [] { sw1(); });
    timed("SW2", [] { sw2(); });
    timed("SW3", [&] { sw3(args.count); });
    timed("SW4", [&] { sw4(args.count); });
    timed("SW5", [&] { sw5(args.count); });
    timed("SW6", [] { sw6(); });
    timed("SW7", [] { sw7(); });
    timed("SW8", [] { sw8(); });
    timed("SW9", [] { sw9(); });
    timed("SW10", [] { sw10(); });
    timed("SW11", [] { sw11(); });
    timed("SW12", [&] { sw12(args.count); });
    timed("SW13", [&] { sw13(args.count); });
    std::printf("%ld results (%ld not clean); P21: %ld points, %ld classified (%ld inside, %ld outside), %ld wrong; "
                "boundary %ld points, worst %.3g eps; tags: %ld segments (%ld shape, %ld path, %ld envelope)\n",
                g_results, g_notClean, g_st.points, g_st.classified, g_st.inside, g_st.outside, g_st.wrong,
                g_st.boundaryPoints, g_st.worstBoundary, g_tags.segments, g_tags.shapeCopies, g_tags.pathCopies,
                g_tags.envelopes);
    GUARANTEE("P4 sweep results: structure faults", static_cast<double>(g4.faults()), 0.0);
    GUARANTEE("Policy sweep: results not Ok at attempt 0", static_cast<double>(g_notClean), 0.0);
    return finish();
}
