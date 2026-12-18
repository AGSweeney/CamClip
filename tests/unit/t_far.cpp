// CamClip v1. SPDX-License-Identifier: MIT
//
// The guarantees of the modules core, geom, measure, polyline, index and query on drawings
// moved far from the origin: 2^20 to 2^40 times their size, for sizes from
// 2^-240 to 2^200 across the input domain. There the
// spacing of the doubles at the coordinates is above M 2^-32, and eps is 32 ulp(X)
// (options.h). Every check is made against a reference in long double in the frame of the
// segment (differences of two doubles of the drawing are exact in long double), or against
// the same drawing moved back to the origin exactly.
//
//   F3.0  the rule: eps of every drawing is max(M 2^-32, 32 ulp(X)); a point rounded to the
//         doubles in the box, and a point formed with two roundings per coordinate (a
//         midpoint and an offset), lie within eps / 16 of where they belong
//   F3.1  normalizePath: eps used is the rule; every vertex lies on the input curves
//         within eps / 16 (input vertices exactly); no segment with a chord of eps / 2 or
//         less; the middle of every segment within the sagitta rule, eps + eps / 16
//   F3.2  regions: every vertex of an assembled region on its input loop within eps / 16
//         (a circle is split at its leftmost and rightmost points, computed), outer loops
//         counter-clockwise, a translated region keeps no tolerance under the floor there
//   F3.3  G11: area and length relative 1e-13, bounds within 8 ulp of the coordinates of
//         the bounds of the drawing at the origin moved
//   F3.4  G13: flatten at tolerances of eps, 16 eps and 1e-3 of the size: every vertex on
//         the arc and every chord middle within the tolerance, to 4 ulp of the coordinates
//   F3.5  the box tree: nearest and overlaps equal to brute force, bit for bit
//   F3.6  G10: locate, Locator.locate and windingNumber against the reference at tol of
//         eps and 4 eps; the distance of the decision within eps / 16
//   F3.7  distance(Path, Path) and nest equal to those of the drawing moved back, nearest
//         within eps / 16 of the reference
//   F3.8  an eps under the rule: with M 2^-32 (the rule before) the checks of F3.0 and F3.1
//         fail from about 2^20 sizes on; reported as INFO lines, the measured ratio
//   F3.9  the error terms of the proof of the far-frame bound: a) a rounding in the
//         frame errs by at most 2^-20 eps, also where the grid term starts to decide
//         (2^12 to 2^26 sizes), and frame plus placement stays within eps / 16; b) X is
//         taken over the box the results lie in: points of a box grown across a power of
//         two are within eps / 16 of eps of the grown box (and not of the input box, INFO)

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "camclip/measure.h"
#include "camclip/options.h"
#include "camclip/polyline.h"
#include "camclip/query.h"
#include "check.h"
#include "core/pathops.h"
#include "core/region_access.h"
#include "gen.h"
#include "geom/arcmath.h"
#include "index/boxtree.h"
#include "oracle.h"
#include "query/locator_impl.h"

using namespace camclip;
using namespace camclip::test;

namespace {

using Real = long double;

Point pt(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

double ulpOf(double x)
{
    const double a = std::fabs(x);
    return a == 0.0 ? 0.0 : std::ldexp(1.0, std::ilogb(a) - 52);
}

double largest(const Box& b)
{
    return std::max(std::max(std::fabs(b.xmin), std::fabs(b.xmax)), std::max(std::fabs(b.ymin), std::fabs(b.ymax)));
}

// ---- The reference: one segment in long double, in the frame of its first end.

struct RefSeg {
    Point a;                  // the anchor, a double of the drawing
    Real  dx = 0, dy = 0;     // b - a, exact
    Real  bulge = 0;
    Real  cx = 0, cy = 0, r = 0;        // centre (from a) and radius of an arc
    Real  ax = 0, ay = 0;               // the apex (from a): its side of the chord is the arc's
};

RefSeg refSeg(Point a, Point b, double bulge)
{
    RefSeg s;
    s.a = a;
    s.dx = static_cast<Real>(b.x) - a.x;
    s.dy = static_cast<Real>(b.y) - a.y;
    s.bulge = bulge;
    if (bulge != 0.0) {
        const Real B = bulge, c = std::sqrt(s.dx * s.dx + s.dy * s.dy);
        const Real k = (1 - B * B) / (4 * B);
        s.cx = 0.5L * s.dx - s.dy * k;
        s.cy = 0.5L * s.dy + s.dx * k;
        s.r = c * (1 + B * B) / (4 * std::fabs(B));
        s.ax = 0.5L * s.dx + 0.5L * B * s.dy;
        s.ay = 0.5L * s.dy - 0.5L * B * s.dx;
    }
    return s;
}

// The distance of q from the segment, q given relative to the anchor.
Real refDist(const RefSeg& s, Real wx, Real wy)
{
    const Real ea = std::sqrt(wx * wx + wy * wy);
    const Real ebx = wx - s.dx, eby = wy - s.dy;
    const Real eb = std::sqrt(ebx * ebx + eby * eby);
    if (s.bulge == 0) {
        const Real len2 = s.dx * s.dx + s.dy * s.dy;
        if (len2 == 0)
            return ea;
        Real t = (wx * s.dx + wy * s.dy) / len2;
        t = t < 0 ? 0 : (t > 1 ? 1 : t);
        const Real ex = wx - t * s.dx, ey = wy - t * s.dy;
        return std::sqrt(ex * ex + ey * ey);
    }
    const Real ux = wx - s.cx, uy = wy - s.cy;
    const Real u = std::sqrt(ux * ux + uy * uy);
    if (u > 0) {
        const Real px = s.cx + s.r * ux / u, py = s.cy + s.r * uy / u;
        const Real side = s.dx * py - s.dy * px, apexSide = s.dx * s.ay - s.dy * s.ax;
        if ((side > 0) == (apexSide > 0) && side != 0)
            return std::fabs(u - s.r);
    }
    return std::min(ea, eb);
}

Real refDistToSeg(const RefSeg& s, Point q)
{
    return refDist(s, static_cast<Real>(q.x) - s.a.x, static_cast<Real>(q.y) - s.a.y);
}

std::vector<RefSeg> refSegs(const Paths& paths)
{
    std::vector<RefSeg> out;
    for (const Path& p : paths) {
        const std::size_t n = detail::segCount(p);
        for (std::size_t i = 0; i < n; ++i) {
            const detail::Seg g = detail::segOf(p, i);
            out.push_back(refSeg(g.a, g.b, g.bulge));
        }
        if (n == 0 && !p.v.empty())
            out.push_back(refSeg(p.v[0].p, p.v[0].p, 0.0));
    }
    return out;
}

Real refDistance(const std::vector<RefSeg>& segs, Point q)
{
    Real best = HUGE_VAL;
    for (const RefSeg& s : segs)
        best = std::min(best, refDistToSeg(s, q));
    return best;
}

// The middle of a segment by arc length, in long double, as an offset from its anchor.
void refMiddle(const RefSeg& s, Real& mx, Real& my)
{
    if (s.bulge == 0) {
        mx = 0.5L * s.dx;
        my = 0.5L * s.dy;
        return;
    }
    mx = s.ax;
    my = s.ay;
}

// ---- Drawings.

struct Drawing {
    Paths loops;              // closed, for regions: loops[0] outer, the others its holes
    std::vector<int> parent;
    Paths open;               // open paths, with an arc over half a turn
};

Drawing makeDrawing(Rng& rng, double size)
{
    Drawing d;
    d.loops = randomLoopWithHoles(rng, rng.range(5, 24), pt(0, 0), 0.25 * size, 0.5 * size, 0.5, 3);
    d.parent.assign(d.loops.size(), 0);
    d.parent[0] = -1;
    // A circle given from a point that is not its leftmost one: the region splits it again
    // at its leftmost and rightmost points, two computed points. A second outer loop,
    // beside the first (which lies within 0.5 size of the origin).
    {
        const double ang = rng.uniform(0.2, 1.3), r = 0.05 * size;
        const Point c = pt(0.8 * size, 0.0);
        Path circle;
        Vertex v;
        v.p = pt(c.x + r * std::cos(ang), c.y + r * std::sin(ang));
        v.bulge = 1.0;
        circle.v.push_back(v);
        v.p = pt(c.x - r * std::cos(ang), c.y - r * std::sin(ang));
        circle.v.push_back(v);
        circle.closed = true;
        d.loops.push_back(circle);
        d.parent.push_back(-1);
    }
    Box ob;
    ob.xmin = ob.ymin = -0.5 * size;
    ob.xmax = ob.ymax = 0.5 * size;
    Path open = randomOpenPath(rng, rng.range(2, 10), ob, 0.6, 1.0);
    // One arc over half a turn: normalizePath splits it at its apex, a computed point.
    open.v[0].bulge = rng.uniform(1.2, 3.0) * (rng.coin() ? 1.0 : -1.0);
    d.open.push_back(open);
    return d;
}

Path movedPath(const Path& p, Point o)
{
    Path m = p;
    for (Vertex& v : m.v)
        v.p = pt(v.p.x + o.x, v.p.y + o.y);
    return m;
}

Paths movedPaths(const Paths& ps, Point o)
{
    Paths out;
    for (const Path& p : ps)
        out.push_back(movedPath(p, o));
    return out;
}

bool exactBack(const Paths& moved, const Paths& back, Point o)
{
    for (std::size_t i = 0; i < moved.size(); ++i)
        for (std::size_t j = 0; j < moved[i].v.size(); ++j)
            if (moved[i].v[j].p.x - o.x != back[i].v[j].p.x || moved[i].v[j].p.y - o.y != back[i].v[j].p.y)
                return false;
    return true;
}

struct Tally {
    long drawings = 0, points = 0;
    double oldRule01 = 0.0;       // F3.0 / F3.1 measured against M 2^-32
    double oldRule11 = 0.0;
};
Tally g_t;

// ---- F3.0

void ruleChecks(Rng& rng, const Box& box, double eps)
{
    // The rule itself.
    const double x = largest(box);
    const double grid = std::ldexp(1.0, std::ilogb(x) - 47);
    const double half = 0.5 * std::hypot(box.xmax - box.xmin, box.ymax - box.ymin);
    int e = 0;
    std::frexp(half, &e);
    double m = std::ldexp(1.0, e);                          // the power of two at or above half
    if (std::ldexp(m, -1) >= half)
        m = std::ldexp(m, -1);
    GUARANTEE("F3.0 eps is max(M 2^-32, 32 ulp(X)), mismatches",
              eps == std::max(std::ldexp(m, -32), grid) ? 0.0 : 1.0, 0.0);
    // One rounding of a point of the box, and two per coordinate (midpoint, then offset).
    double worst1 = 0.0, worst2 = 0.0;
    for (int i = 0; i < 200; ++i) {
        const Real px = box.xmin + (box.xmax - box.xmin) * static_cast<Real>(rng.uniform(0, 1));
        const Real py = box.ymin + (box.ymax - box.ymin) * static_cast<Real>(rng.uniform(0, 1));
        const double rx = static_cast<double>(px), ry = static_cast<double>(py);
        worst1 = std::max(worst1, static_cast<double>(std::hypot(rx - px, ry - py)));
        // Two vertices of the box, their midpoint and an offset of a tenth of the size.
        const Point a = pt(rx, ry);
        const Point b = pt(static_cast<double>(box.xmin + (box.xmax - box.xmin) * static_cast<Real>(rng.uniform(0, 1))),
                           static_cast<double>(box.ymin + (box.ymax - box.ymin) * static_cast<Real>(rng.uniform(0, 1))));
        const double ox = 0.1 * (box.xmax - box.xmin) * rng.uniform(-1, 1);
        const double oy = 0.1 * (box.ymax - box.ymin) * rng.uniform(-1, 1);
        const double cx = 0.5 * (a.x + b.x) + ox, cy = 0.5 * (a.y + b.y) + oy;
        const Real ex = 0.5L * (static_cast<Real>(a.x) + b.x) + ox, ey = 0.5L * (static_cast<Real>(a.y) + b.y) + oy;
        if (std::fabs(cx) <= x && std::fabs(cy) <= x)
            worst2 = std::max(worst2, static_cast<double>(std::hypot(cx - ex, cy - ey)));
    }
    GUARANTEE("F3.0 one rounding of a point [eps]", worst1 / eps, 1.0 / 16.0);
    GUARANTEE("F3.0 two roundings per coordinate [eps]", worst2 / eps, 1.0 / 16.0);
    g_t.oldRule01 = std::max(g_t.oldRule01, worst2 / std::ldexp(m, -32));
}

// ---- F3.1

void normalizeChecks(const Paths& input, double drawingEps)
{
    (void)drawingEps;
    for (const Path& in : input) {
        Path out;
        int chorded = 0;
        double used = 0.0;
        CHECK(detail::normalizePath(in, 0.0, out, &chorded, &used) == Status::Ok);
        const double eps = tolerance(bounds(in));
        CHECK(used == eps);
        const std::vector<RefSeg> ref = refSegs(Paths{in});
        double worstVertex = 0.0, worstMiddle = 0.0, shortest = HUGE_VAL;
        for (const Vertex& v : out.v)
            worstVertex = std::max(worstVertex, static_cast<double>(refDistance(ref, v.p)));
        const std::size_t n = detail::segCount(out);
        for (std::size_t i = 0; i < n; ++i) {
            const detail::Seg g = detail::segOf(out, i);
            shortest = std::min(shortest, detail::dist(g.a, g.b));
            const RefSeg s = refSeg(g.a, g.b, g.bulge);
            Real mx = 0, my = 0;
            refMiddle(s, mx, my);
            // The distance of the middle from the input, in the frame of each input segment.
            Real best = HUGE_VAL;
            for (const RefSeg& r : ref)
                best = std::min(best, refDist(r, static_cast<Real>(g.a.x) - r.a.x + mx, static_cast<Real>(g.a.y) - r.a.y + my));
            worstMiddle = std::max(worstMiddle, static_cast<double>(best));
        }
        GUARANTEE("F3.1 normalized vertices from the input [eps]", worstVertex / eps, 1.0 / 16.0);
        GUARANTEE("F3.1 normalized segment middles from the input [eps]", worstMiddle / eps, 1.0 + 1.0 / 16.0);
        if (n > 0)
            GUARANTEE_AT_LEAST("F3.1 shortest chord of a normalized segment [eps / 2]", shortest / (0.5 * eps),
                               std::nextafter(1.0, 2.0));
        // The same vertices measured against the eps of the rule before (M 2^-32).
        const Box b = bounds(in);
        const double oldEps = std::ldexp(1.0, std::ilogb(0.5 * std::hypot(b.xmax - b.xmin, b.ymax - b.ymin)) + 1 - 32);
        g_t.oldRule11 = std::max(g_t.oldRule11, worstVertex / oldEps);
    }
}

// ---- F3.2

void regionChecks(const Drawing& d, const Paths& loops, Point o)
{
    const double eps = tolerance(bounds(loops));
    const Region r = RegionAccess::assemble(loops, d.parent, eps);
    CHECK(r.size() == loops.size() && r.status() == Status::Ok);
    const std::vector<RefSeg> ref = refSegs(loops);
    double worst = 0.0;
    long wrongWay = 0;
    for (const Contour& c : r.contours()) {
        for (const Vertex& v : c.path.v)
            worst = std::max(worst, static_cast<double>(refDistance(ref, v.p)));
        if (isCounterClockwise(c.path) == c.isHole())
            ++wrongWay;
    }
    GUARANTEE("F3.2 region vertices from the input loops [eps]", worst / eps, 1.0 / 16.0);
    GUARANTEE("F3.2 contours the wrong way round", static_cast<double>(wrongWay), 0.0);
    // The region at the origin, moved out: its tolerance is raised to the floor there.
    const Paths back = movedPaths(loops, pt(-o.x, -o.y));
    const Region atOrigin = RegionAccess::assemble(back, d.parent, tolerance(bounds(back)));
    const Region out = translated(atOrigin, o.x, o.y);
    GUARANTEE_AT_LEAST("F3.2 translated region tolerance / floor there", out.tolerance() / minTolerance(out.bounds()),
                       1.0);
}

// ---- F3.3

void measureChecks(const Paths& moved, const Paths& back, Point o)
{
    for (std::size_t i = 0; i < moved.size(); ++i) {
        const Path& p = moved[i];
        if (p.closed) {
            const long double want = refArea(p);
            GUARANTEE("F3.3 G11 area, relative", static_cast<double>(std::fabs((area(p) - want) / want)), 1e-13);
        }
        const long double len = refLength(p);
        GUARANTEE("F3.3 G11 length, relative", static_cast<double>(std::fabs((length(p) - len) / len)), 1e-13);
        const Box bm = bounds(p), bb = bounds(back[i]);
        const double u = 8.0 * ulpOf(largest(bm));
        const double err = std::max(std::max(std::fabs(bm.xmin - (bb.xmin + o.x)), std::fabs(bm.xmax - (bb.xmax + o.x))),
                                    std::max(std::fabs(bm.ymin - (bb.ymin + o.y)), std::fabs(bm.ymax - (bb.ymax + o.y))));
        GUARANTEE("F3.3 G11 bounds vs the bounds at the origin moved [8 ulp]", err / u, 1.0);
    }
}

// ---- F3.4

void flattenChecks(const Paths& moved, double eps, double size)
{
    for (const Path& p : moved) {
        const std::vector<RefSeg> ref = refSegs(Paths{p});
        const Box b = bounds(p);
        const double grid = 4.0 * ulpOf(largest(b));
        for (double tol : {eps, 16.0 * eps, 1e-3 * size}) {
            const std::vector<Point> pts = flatten(p, tol, ChordSide::Inside);
            double worstVertex = 0.0, worstMiddle = 0.0;
            for (const Point& q : pts)
                worstVertex = std::max(worstVertex, static_cast<double>(refDistance(ref, q)));
            const std::size_t n = pts.size();
            const std::size_t chords = p.closed ? n : (n == 0 ? 0 : n - 1);
            for (std::size_t i = 0; i < chords; ++i) {
                const Point a = pts[i], c = pts[(i + 1) % n];
                Real best = HUGE_VAL;
                for (const RefSeg& r : ref)
                    best = std::min(best, refDist(r, 0.5L * (static_cast<Real>(a.x) + c.x) - r.a.x,
                                                  0.5L * (static_cast<Real>(a.y) + c.y) - r.a.y));
                worstMiddle = std::max(worstMiddle, static_cast<double>(best));
            }
            GUARANTEE("F3.4 G13 flatten vertices on the arc [4 ulp]", worstVertex / grid, 1.0);
            GUARANTEE("F3.4 G13 flatten chord middles [tol + 4 ulp]", worstMiddle / (tol + grid), 1.0);
        }
    }
}

// ---- F3.5

void treeChecks(Rng& rng, const Paths& moved, const Box& box)
{
    std::vector<detail::QuerySeg> segs;
    detail::collectSegments(moved, segs);
    std::vector<Box> boxes;
    for (const detail::QuerySeg& s : segs)
        boxes.push_back(detail::queryBox(s));
    detail::BoxTree tree;
    tree.build(boxes);
    long bad = 0, cases = 0;
    const double w = box.xmax - box.xmin, h = box.ymax - box.ymin;
    for (int i = 0; i < 60; ++i) {
        const Point p = pt(box.xmin + w * rng.uniform(-0.2, 1.2), box.ymin + h * rng.uniform(-0.2, 1.2));
        const detail::BoxTree::Hit hit = tree.nearest(p, -1.0, [&](std::int32_t item) {
            return detail::distanceTo(segs[static_cast<std::size_t>(item)], p);
        });
        int bestItem = -1;
        double best = HUGE_VAL;
        for (std::size_t k = 0; k < segs.size(); ++k) {
            const double d = detail::distanceTo(segs[k], p);
            if (d < best) {
                best = d;
                bestItem = static_cast<int>(k);
            }
        }
        ++cases;
        if (hit.item != bestItem || hit.distance != best)
            ++bad;
        Box q;
        q.xmin = p.x - 0.05 * w;
        q.xmax = p.x + 0.05 * w;
        q.ymin = p.y - 0.05 * h;
        q.ymax = p.y + 0.05 * h;
        std::vector<int> got;
        tree.overlaps(q, [&](std::int32_t item) { got.push_back(item); });
        std::sort(got.begin(), got.end());
        std::vector<int> want;
        for (std::size_t k = 0; k < boxes.size(); ++k)
            if (!(boxes[k].xmax < q.xmin || boxes[k].xmin > q.xmax || boxes[k].ymax < q.ymin || boxes[k].ymin > q.ymax))
                want.push_back(static_cast<int>(k));
        ++cases;
        if (got != want)
            ++bad;
    }
    (void)cases;
    GUARANTEE("F3.5 box tree vs brute force, mismatches", static_cast<double>(bad), 0.0);
}

// ---- F3.6 and F3.7

void queryChecks(Rng& rng, const Drawing& d, const Paths& moved, const Paths& back, Point o)
{
    const double eps = tolerance(bounds(moved));
    const Region r = RegionAccess::assemble(moved, d.parent, eps);
    const Locator loc(r);
    const std::vector<RefSeg> refBack = refSegs(back);
    const Box b = bounds(moved);
    long wrong = 0, decided = 0;
    double distErr = 0.0;
    for (int i = 0; i < 120; ++i) {
        // Near a vertex of the drawing, so that many points are within a few eps of it.
        const Path& lp = moved[static_cast<std::size_t>(rng.range(0, static_cast<int>(moved.size()) - 1))];
        const Point v = lp.v[static_cast<std::size_t>(rng.range(0, static_cast<int>(lp.v.size()) - 1))].p;
        const double spread = rng.coin() ? 8.0 * eps : 0.1 * (b.xmax - b.xmin);
        const Point p = pt(v.x + spread * rng.uniform(-1, 1), v.y + spread * rng.uniform(-1, 1));
        const Point pb = pt(p.x - o.x, p.y - o.y);          // exact (Sterbenz)
        const double ref = static_cast<double>(refDistance(refBack, pb));
        const double got = distance(r, p);
        distErr = std::max(distErr, std::fabs(got - ref) / eps);
        for (double tol : {eps, 4.0 * eps}) {
            const Location l = locate(r, p, tol);
            CHECK(loc.locate(p, tol) == l);
            if (std::fabs(ref - tol) <= eps / 16.0)
                continue;                                    // within the rounding of G10
            ++decided;
            Location want;
            if (ref <= tol)
                want = Location::OnBoundary;
            else
                want = refWinding(back, pb) == 1 ? Location::Inside : Location::Outside;
            if (l != want)
                ++wrong;
            if (ref > tol && windingNumber(moved, p) != refWinding(back, pb))
                ++wrong;
        }
    }
    g_t.points += decided;
    GUARANTEE("F3.6 G10 distance of the decision vs reference [eps]", distErr, 1.0 / 16.0);
    GUARANTEE("F3.6 G10 locate, Locator, windingNumber vs reference, mismatches", static_cast<double>(wrong), 0.0);

    // F3.7: the gap between two paths and nest, as at the origin; nearest against the reference.
    const double gap = distance(moved[0], d.open.empty() ? moved.back() : moved.back());
    const double gapBack = distance(back[0], back.back());
    GUARANTEE("F3.7 distance(Path, Path) moved vs at the origin, mismatches", gap == gapBack ? 0.0 : 1.0, 0.0);
    const Nesting nm = nest(moved, eps), nb = nest(back, eps);
    GUARANTEE("F3.7 nest moved vs at the origin, mismatches",
              nm.parent == nb.parent && nm.duplicateOf == nb.duplicateOf && nm.crossing == nb.crossing ? 0.0 : 1.0, 0.0);
    double nearErr = 0.0;
    for (int i = 0; i < 30; ++i) {
        const Point p = pt(b.xmin + (b.xmax - b.xmin) * rng.uniform(0, 1), b.ymin + (b.ymax - b.ymin) * rng.uniform(0, 1));
        const Nearest n = nearest(moved[0], p);
        const Point pb = pt(p.x - o.x, p.y - o.y);
        const double ref = static_cast<double>(refDistance(refSegs(Paths{back[0]}), pb));
        nearErr = std::max(nearErr, std::fabs(n.distance - ref) / eps);
        // The point returned is on the path, within the rounding of a computed point.
        nearErr = std::max(nearErr, static_cast<double>(refDistance(refSegs(Paths{moved[0]}), n.point)) / eps);
    }
    GUARANTEE("F3.7 nearest distance and point vs reference [eps]", nearErr, 1.0 / 16.0);
}

// ---- F3.9

// M for a box: half its diagonal rounded up to a power of two (the decision of
// ruleChecks; the boxes here are far from any power of two of their half diagonal).
double workM(const Box& box)
{
    const double half = 0.5 * std::hypot(box.xmax - box.xmin, box.ymax - box.ymin);
    int e = 0;
    std::frexp(half, &e);
    double m = std::ldexp(1.0, e);
    if (std::ldexp(m, -1) >= half)
        m = std::ldexp(m, -1);
    return m;
}

// F3.9a: the proof counts the rounding in the frame, delta, against eps. A frame value
// is a difference of the size of the work, at most 2M, so one rounding there errs by at most
// ulp(2M) / 2 = M 2^-52 <= 2^-20 eps (eps >= M 2^-32), at every distance from the origin,
// and also where the grid term only starts to decide (X about 2^16 M), which is where this
// is taken: drawings moved 2^12 to 2^26 sizes. A point is formed in the frame of the centre
// o, f = (d1 + d2) / 2 + g (two roundings of frame values), and placed with two roundings,
// (o + f) + h. The frame part is measured against 2 x 2^-20 eps, the whole against eps / 16.
void frameChecks(Rng& rng)
{
    double worstFrame = 0.0, worstAll = 0.0;
    long cases = 0;
    for (int trial = 0; trial < 300; ++trial) {
        const double size = std::ldexp(rng.uniform(1.0, 2.0), rng.range(-20, 20));
        const int m = rng.range(12, 26);
        // A direction away from the axes, so that both coordinates are far from 0.
        const double ang = 0.7853981633974483 * (2 * rng.range(0, 3) + 1) + rng.uniform(-0.6, 0.6);
        const Point o0 = pt(std::ldexp(size, m) * std::cos(ang), std::ldexp(size, m) * std::sin(ang));
        Box box;
        box.xmin = o0.x - size * rng.uniform(0.3, 0.7);
        box.xmax = o0.x + size * rng.uniform(0.3, 0.7);
        box.ymin = o0.y - size * rng.uniform(0.3, 0.7);
        box.ymax = o0.y + size * rng.uniform(0.3, 0.7);
        const double eps = tolerance(box);
        const double M = workM(box);
        const Point o = pt(0.5 * box.xmin + 0.5 * box.xmax, 0.5 * box.ymin + 0.5 * box.ymax);
        for (int i = 0; i < 50; ++i) {
            const Point a = pt(rng.uniform(box.xmin, box.xmax), rng.uniform(box.ymin, box.ymax));
            const Point b = pt(rng.uniform(box.xmin, box.xmax), rng.uniform(box.ymin, box.ymax));
            const double gx = 0.1 * M * rng.uniform(-1, 1), gy = 0.1 * M * rng.uniform(-1, 1);
            const double hx = 0.01 * M * rng.uniform(-1, 1), hy = 0.01 * M * rng.uniform(-1, 1);
            // In doubles. a - o is exact (Sterbenz: a and o are within a factor 2 of each other
            // far from the origin); the frame roundings are the sum and the offset.
            const double d1x = a.x - o.x, d1y = a.y - o.y, d2x = b.x - o.x, d2y = b.y - o.y;
            const double fx = 0.5 * (d1x + d2x) + gx, fy = 0.5 * (d1y + d2y) + gy;
            const double px = (o.x + fx) + hx, py = (o.y + fy) + hy;
            // Exactly, from o: frame values are exact in long double, and px - o.x is exact
            // (Sterbenz again).
            const Real ex = 0.5L * (static_cast<Real>(d1x) + d2x) + gx, ey = 0.5L * (static_cast<Real>(d1y) + d2y) + gy;
            worstFrame = std::max(worstFrame, static_cast<double>(std::hypot(fx - ex, fy - ey)) / eps);
            const Real qx = static_cast<Real>(px - o.x), qy = static_cast<Real>(py - o.y);
            if (std::fabs(px) <= largest(box) && std::fabs(py) <= largest(box))
                worstAll = std::max(worstAll, static_cast<double>(std::hypot(qx - (ex + hx), qy - (ey + hy))) / eps);
            ++cases;
        }
    }
    std::printf("F3.9a: %ld points formed in the frame and placed, at 2^12 to 2^26 sizes: frame part %.3g eps, "
                "in all %.4f eps\n",
                cases, worstFrame, worstAll);
    GUARANTEE("F3.9a two roundings in the frame [2^-20 eps each]", worstFrame / (2.0 * std::ldexp(1.0, -20)), 1.0);
    GUARANTEE("F3.9a frame and two placement roundings [eps]", worstAll, 1.0 / 16.0);
}

// The worst error of one coordinate formed as round(round((a + b) / 2) + g), a and b
// doubles under top, the result over it, searched over the last few places.
double worstCrossing(Rng& rng, double top, double g0, int samples)
{
    const double u = ulpOf(0.75 * top);                     // the spacing under top
    double worst = 0.0;
    for (int i = 0; i < samples; ++i) {
        const double a = top - u * rng.range(1, 4000);
        const double b = top - u * rng.range(1, 4000);
        const double g = g0 + std::ldexp(u, -3) * rng.range(0, 4000);
        const double c = 0.5 * (a + b) + g;
        const Real e = 0.5L * (static_cast<Real>(a) + b) + g;
        worst = std::max(worst, static_cast<double>(std::fabs(c - e)));
    }
    return worst;
}

// F3.9b: X is taken over the box the results lie in. An offset or a sweep returns points
// outside its input box (4.1 grows M by |delta| or the shape radius for the same reason), and
// a point there may lie in the next binade, where one rounding errs by twice as much. The
// input box has its upper corner just under 2^k, X >= 2^16 M; it is grown by delta beyond
// 2^k. A point of the grown box is formed with two roundings per coordinate, a midpoint of two
// input points and an offset across 2^k. Against eps of the grown box it is within eps / 16,
// as the proof shows; against eps of the input box it is not (INFO line), so the X of the input
// box would not do.
void grownChecks(Rng& rng)
{
    double worstGrown = 0.0, worstInput = 0.0;
    long cases = 0;
    for (int trial = 0; trial < 200; ++trial) {
        const int k = rng.range(-200, 200);
        const double top = std::ldexp(1.0, k);
        const double size = std::ldexp(top, -rng.range(18, 30));
        Box in;
        in.xmax = top - std::ldexp(top, -40);
        in.ymax = in.xmax;
        in.xmin = in.xmax - size;
        in.ymin = in.ymax - size;
        const double delta = std::ldexp(top, -36);
        Box grown = in;
        grown.xmin -= delta;
        grown.ymin -= delta;
        grown.xmax += delta;
        grown.ymax += delta;
        const double epsIn = tolerance(in), epsGrown = tolerance(grown);
        const double g0 = std::ldexp(top, -40) + std::ldexp(top, -44);    // lands over 2^k
        const double ex = worstCrossing(rng, top, g0, 2000), ey = worstCrossing(rng, top, g0, 2000);
        const double err = std::hypot(ex, ey);
        worstGrown = std::max(worstGrown, err / epsGrown);
        worstInput = std::max(worstInput, err / epsIn);
        ++cases;
    }
    std::printf("F3.9b: %ld boxes grown across a power of two: two roundings %.4f of eps of the grown box\n",
                cases, worstGrown);
    std::printf("INFO F3.9b the same points against eps of the input box: %.4f (allowance 1/16 = 0.0625)\n",
                worstInput);
    GUARANTEE("F3.9b two roundings in the grown box [eps of the grown box]", worstGrown, 1.0 / 16.0);
}

void run(Rng& rng, long count)
{
    // Sizes across the input domain (options.h): the far corner of a drawing of size 2^200
    // moved 2^40 sizes lies at 2^240, inside it; one of 2^-240 keeps a half diagonal of 2^-241
    // or more (its loops are at least a quarter of its size across).
    const double sizes[] = {0x1p-240, 1.0, 64.0, 4096.0, 0x1p+200};
    for (long c = 0; c < count; ++c) {
        for (double size : sizes) {
            const Drawing d = makeDrawing(rng, size);
            for (int m = 20; m <= 40; m += 4) {
                // A move by 2^m sizes in a random direction, rounded as any move is.
                const double ang = rng.uniform(0, 6.283185307179586);
                const Point o = pt(std::ldexp(size, m) * std::cos(ang), std::ldexp(size, m) * std::sin(ang));
                const Paths loops = movedPaths(d.loops, o);
                const Paths open = movedPaths(d.open, o);
                Paths all = loops;
                all.insert(all.end(), open.begin(), open.end());
                const Paths backLoops = movedPaths(loops, pt(-o.x, -o.y));
                const Paths backAll = movedPaths(all, pt(-o.x, -o.y));
                if (!exactBack(all, backAll, o)) {
                    CHECK_MSG(false, "the move back was not exact");
                    continue;
                }
                ++g_t.drawings;
                const Box box = bounds(all);
                const double eps = tolerance(box);
                ruleChecks(rng, box, eps);
                normalizeChecks(all, eps);
                regionChecks(d, loops, o);
                measureChecks(all, backAll, o);
                flattenChecks(all, eps, size);
                treeChecks(rng, all, box);
                queryChecks(rng, d, loops, backLoops, o);
            }
        }
    }
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 3, 6);
    Rng rng(args.seed);
    run(rng, args.count);
    frameChecks(rng);
    grownChecks(rng);
    std::printf("F3: %ld drawings moved 2^20 to 2^40 sizes, %ld points located against the reference\n", g_t.drawings,
                g_t.points);
    std::printf("INFO F3.8 with the eps of the rule before (M 2^-32): two roundings reach %.3g of it, normalized "
                "vertices %.3g of it (allowance 1/16)\n",
                g_t.oldRule01, g_t.oldRule11);
    CHECK(g_t.drawings > 0);
    return finish();
}
