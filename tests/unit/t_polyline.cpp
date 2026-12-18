// CamClip v1. SPDX-License-Identifier: MIT
//
// Module polyline: flatten. fitArcs, simplify and tidy (P24, P25, the tidy bound T1) are in
// polyline_stage11.h, run after these; argument 3 "stage11" runs that part alone, "long" runs it
// at the long size.
//
//   P23    count and sagitta against the formulas of geom/chords.h, in all three modes:
//            count     n = ceil(|sweep| / phi), phi = 4 asin(sqrt(tol / (2 r))); for chords
//                      tangent to the arc phi = 4 asin(sqrt(tol / (2 (r + tol)))), and never
//                      one more than needed
//            sagitta   2 r sin^2(phi' / 4) for a chord of angle phi' with its ends on the arc;
//                      corners at r / cos(phi' / 2) outside; vertices at
//                      2 r / (1 + cos(phi' / 2)) centred
//   G13    chords within chordTol of the arc, on the side asked. Vertices are doubles, so a
//          polygon can be off its ideal place by the last place of its coordinates; the
//          checks allow 4 units of it and nothing else.
//
// Every distance is measured in long double from the chord of the arc, which is exact for a
// flat arc of any radius.

#include <cmath>
#include <limits>
#include <vector>

#include "camclip/measure.h"
#include "camclip/polyline.h"
#include "camclip/types.h"
#include "check.h"
#include "real.h"
#include "core/region_access.h"
#include "geom/arcmath.h"
#include "geom/chords.h"
#include "gen.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;

namespace {

using camclip::test::Real;
const Real kPiL = camclip::test::realPi();
const double kPi = 3.14159265358979323846;
const double kInf = std::numeric_limits<double>::infinity();

Point pt(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

double ulp(double x)
{
    x = fabs(x);
    return std::nextafter(x, kInf) - x;
}

bool samePoint(Point a, Point b)
{
    return a.x == b.x && a.y == b.y;
}

// The arc from a to b with a bulge, as the test sees it: signed distance from its circle,
// positive away from the centre, at any point given in long double.
struct ArcRef {
    Real ax, ay, ux, uy, h, b, q, radius, sweep;
    Real sx, sy, dx, dy;                // the start and the chord vector

    ArcRef(Point a, Point e, double bulge)
    {
        sx = a.x;
        sy = a.y;
        dx = static_cast<Real>(e.x) - a.x;
        dy = static_cast<Real>(e.y) - a.y;
        const Real c = sqrt(dx * dx + dy * dy);
        ax = 0.5L * (static_cast<Real>(a.x) + e.x);     // the chord middle
        ay = 0.5L * (static_cast<Real>(a.y) + e.y);
        ux = dx / c;
        uy = dy / c;
        h = 0.5L * c;
        b = bulge;
        q = 1.0L + b * b;
        radius = h * q / (2.0L * fabs(b));
        sweep = 4.0L * atan(fabs(b));
    }
    // With X along the chord from its middle and Y to its left:
    //   g = (b (X^2 + Y^2 - h^2) / h - Y (1 - b^2)) / (1 + b^2)
    // is positive on the right of the arc's direction; the distance from the circle is
    // 2 g / (1 + sqrt(1 + 4 b g / (h (1 + b^2)))), and away from the centre is the right of
    // a counter-clockwise arc and the left of a clockwise one.
    Real outward(Real x, Real y) const
    {
        const Real px = x - ax, py = y - ay;
        const Real X = px * ux + py * uy;
        const Real Y = -px * uy + py * ux;
        const Real g = (b * ((X - h) * (X + h) + Y * Y) / h - Y * (1.0L - b) * (1.0L + b)) / q;
        Real root = 1.0L + 4.0L * b * g / (h * q);
        if (root < 0.0L)
            root = 0.0L;
        const Real sd = 2.0L * g / (1.0L + sqrt(root));
        return b > 0.0L ? sd : -sd;
    }
    Real outward(Point p) const { return outward(static_cast<Real>(p.x), static_cast<Real>(p.y)); }
    // The point at the fraction t of the arc length: the chord from the start to it has the
    // length c sin(2 t phi) / sin(2 phi) and the direction of the chord turned by
    // -(1 - t) 2 phi, phi = atan(bulge).
    void point(Real t, Real& x, Real& y) const
    {
        const Real phi2 = 2.0L * atan(b);
        const Real ratio = sin(t * phi2) / sin(phi2);
        const Real ang = -(1.0L - t) * phi2;
        const Real cs = cos(ang), sn = sin(ang);
        x = sx + ratio * (dx * cs - dy * sn);
        y = sy + ratio * (dx * sn + dy * cs);
    }
};

Real pointToSegment(Real px, Real py, Point a, Point b)
{
    const Real ex = static_cast<Real>(b.x) - a.x, ey = static_cast<Real>(b.y) - a.y;
    const Real len2 = ex * ex + ey * ey;
    Real t = len2 > 0 ? ((px - a.x) * ex + (py - a.y) * ey) / len2 : 0;
    t = fmin(1.0L, fmax(0.0L, t));
    return hypot(px - (a.x + t * ex), py - (a.y + t * ey));
}

// For a polygon with its corners at equal steps of the arc (inside and centred): the largest
// distance from a point of the arc to the chord of its step, and the distance from the
// middle of the first inner step to its chord (the sagitta, for the inside polygon).
void arcToChords(const ArcRef& arc, const std::vector<Point>& pts, Real& largest, Real& apex)
{
    const std::size_t n = pts.size() - 1;
    largest = apex = 0;
    for (std::size_t i = 0; i < n; ++i) {
        for (int j = 0; j <= 8; ++j) {
            Real x = 0, y = 0;
            arc.point((static_cast<Real>(i) + j / 8.0L) / static_cast<Real>(n), x, y);
            const Real d = pointToSegment(x, y, pts[i], pts[i + 1]);
            largest = fmax(largest, d);
            if (j == 4 && i == n / 2)
                apex = d;
        }
    }
}

struct ChordRange {
    Real lowest = 0, highest = 0;       // of the distance from the circle along all chords
    Real lowestInner = 0;               // along the chords that touch neither end of the arc
    bool anyInner = false;
};

// The distance from a circle is convex along a line: on a chord it is largest at an end and
// smallest at one inner point, found by a search.
ChordRange rangeOverChords(const ArcRef& arc, const std::vector<Point>& pts)
{
    ChordRange r;
    r.lowest = r.highest = arc.outward(pts[0]);
    for (std::size_t i = 0; i + 1 < pts.size(); ++i) {
        const Real x0 = pts[i].x, y0 = pts[i].y, x1 = pts[i + 1].x, y1 = pts[i + 1].y;
        auto f = [&](Real t) { return arc.outward(x0 + t * (x1 - x0), y0 + t * (y1 - y0)); };
        r.highest = fmax(r.highest, f(1.0L));
        Real lo = 0, hi = 1;
        for (int k = 0; k < 70; ++k) {
            const Real m1 = lo + (hi - lo) / 3, m2 = hi - (hi - lo) / 3;
            if (f(m1) < f(m2))
                hi = m2;
            else
                lo = m1;
        }
        const Real low = fmin(f(0.5L * (lo + hi)), fmin(f(0.0L), f(1.0L)));
        r.lowest = fmin(r.lowest, low);
        if (i > 0 && i + 2 < pts.size()) {
            r.lowestInner = r.anyInner ? fmin(r.lowestInner, low) : low;
            r.anyInner = true;
        }
    }
    return r;
}

Real insideDev(const ArcRef& a, Real n) { const Real s = sin(a.sweep / (4 * n)); return 2 * a.radius * s * s; }
Real outsideDev(const ArcRef& a, Real n)
{
    const Real x = a.sweep / (2 * n);
    if (x >= kPiL / 2)
        return std::numeric_limits<Real>::infinity();
    const Real s = sin(x / 2);
    return 2 * a.radius * s * s / cos(x);
}
Real centredDev(const ArcRef& a, Real n) { const Real t = tan(a.sweep / (4 * n)); return a.radius * t * t; }

// The count of the formula, and whether the quotient is so near a whole number that its
// rounding may go either way.
long countOf(Real sweep, Real phi, bool& edge)
{
    const Real quotient = sweep / phi;
    const Real up = ceil(quotient);
    edge = fabs(quotient - round(quotient)) < 1e-9L * quotient;
    return up < 1 ? 1 : static_cast<long>(up);
}

void oneArc(Point a, Point b, double bulge, double tol)
{
    Path path;
    path.v.resize(2);
    path.v[0].p = a;
    path.v[0].bulge = bulge;
    path.v[1].p = b;
    const ArcRef arc(a, b, bulge);
    const Real r = arc.radius;
    const double coord = fmax(fmax(fabs(a.x), fabs(a.y)), fmax(fabs(b.x), fabs(b.y))) +
                         2.0 * static_cast<double>(arc.h * fmax(1.0L, fabs(arc.b))) + tol;
    const double grid = 4.0 * ulp(coord);

    // ---- Inside.
    {
        const std::vector<Point> pts = flatten(path, tol, ChordSide::Inside);
        CHECK(pts.size() >= 2 && samePoint(pts.front(), a) && samePoint(pts.back(), b));
        const long n = static_cast<long>(pts.size()) - 1;
        bool edge = false;
        const Real x = tol / (2 * r);
        const long want = x >= 1 ? 1 : countOf(arc.sweep, 4 * asin(sqrt(x)), edge);
        CHECK_MSG(n == want || (edge && (n == want + 1 || n + 1 == want)), "P23 count, inside");
        if (n > 1)
            GUARANTEE_AT_LEAST("P23 inside: one chord fewer would break the tolerance [of tol]",
                               static_cast<double>(insideDev(arc, static_cast<Real>(n - 1)) / tol),
                               1.0 - 1e-9);
        const ChordRange range = rangeOverChords(arc, pts);
        Real fromArc = 0, apex = 0;
        arcToChords(arc, pts, fromArc, apex);
        // Both ways: no point of a chord farther from the arc, no point of the arc farther
        // from its chord. (For a chord of at most half a turn the two are the same number;
        // one chord over more than half a turn passes nearer to the far side of the circle
        // than its arc is from it.)
        GUARANTEE("G13 flatten inside: chord to arc", static_cast<double>(fmin(-range.lowest, fromArc)),
                  tol + grid);
        GUARANTEE("G13 flatten inside: arc to chord", static_cast<double>(fromArc), tol + grid);
        GUARANTEE("G13 flatten inside: nothing outside the arc [ulp of the coordinates]",
                  static_cast<double>(range.highest) / (0.25 * grid), 4.0);
        // The sagitta is that of the formula.
        GUARANTEE("P23 inside: sagitta is 2 r sin^2(phi' / 4)",
                  static_cast<double>(fabs(apex - insideDev(arc, static_cast<Real>(n)))), grid);
        GUARANTEE("P23 inside: no point of the arc beyond the sagitta",
                  static_cast<double>(fromArc - insideDev(arc, static_cast<Real>(n))), grid);
    }
    // ---- Outside.
    {
        const std::vector<Point> pts = flatten(path, tol, ChordSide::Outside);
        CHECK(pts.size() >= 3 && samePoint(pts.front(), a) && samePoint(pts.back(), b));
        const long n = static_cast<long>(pts.size()) - 2;         // corners
        bool edge = false;
        const long want = countOf(arc.sweep, 4 * asin(sqrt(tol / (2 * (r + tol)))), edge);
        CHECK_MSG(n == want || (edge && (n == want + 1 || n + 1 == want)), "P23 count, outside");
        if (n > 1)
            GUARANTEE_AT_LEAST("P23 outside: one corner fewer would break the tolerance [of tol]",
                               static_cast<double>(fmin(outsideDev(arc, static_cast<Real>(n - 1)) / tol, 2.0L)),
                               1.0 - 1e-9);
        const ChordRange range = rangeOverChords(arc, pts);
        GUARANTEE("G13 flatten outside: chord to arc", static_cast<double>(range.highest), tol + grid);
        GUARANTEE("G13 flatten outside: nothing inside the arc [ulp of the coordinates]",
                  static_cast<double>(-range.lowest) / (0.25 * grid), 4.0);
        // Every corner is at r / cos(phi' / 2), and every chord touches the arc.
        const Real lift = outsideDev(arc, static_cast<Real>(n));
        Real worst = 0;
        for (std::size_t i = 1; i + 1 < pts.size(); ++i)
            worst = fmax(worst, fabs(arc.outward(pts[i]) - lift));
        // 1 / cos(x) - 1 magnifies the rounding of the half angle x by tan(x), which matters
        // only when the tolerance is of the size of the radius; the lift then keeps its
        // relative accuracy, and that is allowed here on top of the grid.
        const Real tanx = tan(arc.sweep / (2 * static_cast<Real>(n)));
        const double liftRounding = static_cast<double>(lift * (1 + tanx)) * 4.5e-16;
        GUARANTEE("P23 outside: corners at r / cos(phi' / 2)", static_cast<double>(worst), grid + liftRounding);
        GUARANTEE("P23 outside: chords tangent to the arc", static_cast<double>(fabs(range.lowest)),
                  grid + liftRounding);
    }
    // ---- Centred.
    {
        const std::vector<Point> pts = flatten(path, tol, ChordSide::Centred);
        const std::vector<Point> inside = flatten(path, tol, ChordSide::Inside);
        CHECK(pts.size() == inside.size() && samePoint(pts.front(), a) && samePoint(pts.back(), b));
        const long n = static_cast<long>(pts.size()) - 1;
        const ChordRange range = rangeOverChords(arc, pts);
        Real fromArc = 0, apex = 0;
        arcToChords(arc, pts, fromArc, apex);
        GUARANTEE("G13 flatten centred: chord to arc, outwards", static_cast<double>(range.highest), tol + grid);
        GUARANTEE("G13 flatten centred: chord to arc, inwards",
                  static_cast<double>(fmin(-range.lowest, fromArc)), tol + grid);
        GUARANTEE("G13 flatten centred: arc to chord", static_cast<double>(fromArc), tol + grid);
        if (n > 1) {
            // Vertices at 2 r / (1 + cos(phi' / 2)): r tan^2(phi' / 4) outside the arc.
            const Real lift = centredDev(arc, static_cast<Real>(n));
            Real worst = 0;
            for (std::size_t i = 1; i + 1 < pts.size(); ++i)
                worst = fmax(worst, fabs(arc.outward(pts[i]) - lift));
            GUARANTEE("P23 centred: vertices at 2 r / (1 + cos(phi' / 2))", static_cast<double>(worst), grid);
            // A chord between two such vertices is as far inside as they are outside.
            if (range.anyInner)
                GUARANTEE("P23 centred: error split between the two sides",
                          static_cast<double>(fabs(-range.lowestInner - lift)), grid);
            // It is the smaller error: under the sagitta of the inside polygon.
            CHECK(lift <= insideDev(arc, static_cast<Real>(n)) * (1 + 1e-12L));
        }
    }
}

void arcs(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const Point o = i % 3 == 0 ? pt(0, 0) : pt(rng.uniform(-100, 100), rng.uniform(-100, 100));
        const double chord = std::exp(rng.uniform(-3.0, 3.0));
        const double ang = rng.uniform(0.0, 2.0 * kPi);
        const Point a = pt(o.x, o.y);
        const Point b = pt(o.x + chord * cos(ang), o.y + chord * sin(ang));
        double bulge = std::exp(rng.uniform(std::log(1e-7), 0.0));
        const int shape = rng.range(0, 9);
        if (shape == 0) bulge = 1.0;
        if (shape == 1) bulge = tan(kPi / 8);
        if (shape == 2) bulge = 1.0 + rng.uniform(0.0, 12.0);     // over half a turn
        if (rng.coin()) bulge = -bulge;
        const ArcRef arc(a, b, bulge);
        const double r = static_cast<double>(arc.radius);
        const double sagitta = 0.5 * fabs(bulge) * chord;
        // From a few hundred chords to a tolerance beyond the whole arc.
        double tol = sagitta * std::exp(rng.uniform(std::log(2e-5), std::log(4.0)));
        if (i % 7 == 0)
            tol = r * std::exp(rng.uniform(std::log(1e-5), std::log(8.0)));
        oneArc(a, b, bulge, tol);
    }
}

// Tolerances that put the quotient |sweep| / phi exactly on a whole number: the count must
// still be enough, to the last place.
void exactCounts()
{
    for (int n = 1; n <= 64; ++n) {
        for (int turn = 1; turn <= 4; ++turn) {
            const double r = 3.0;
            const double sweep = turn * kPi / 2;
            const double bulge = tan(sweep / 4.0);
            // tol such that n chords are exactly enough: 2 r sin^2(sweep / (4 n)).
            const double s = sin(sweep / (4.0 * n));
            const double tol = 2.0 * r * s * s;
            const Point a = pt(r, 0);
            const Point b = turn == 4 ? pt(r * cos(sweep - 1e-3), r * sin(sweep - 1e-3))
                                      : pt(r * cos(sweep), r * sin(sweep));
            const double bb = turn == 4 ? tan((sweep - 1e-3) / 4.0) : bulge;
            oneArc(a, b, bb, tol);
            oneArc(a, b, -1.0 / bb, tol);
        }
    }
    // The closed form of the count on a full circle of radius r: n = ceil(pi / phi) per half.
    for (double tol : {1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6}) {
        const double r = 10.0;
        const std::vector<Point> in = flatten(circle(pt(0, 0), r), tol, ChordSide::Inside);
        const Real phi = 4 * asin(sqrt(static_cast<Real>(tol) / (2 * r)));
        const long perHalf = static_cast<long>(ceil(kPiL / phi));
        CHECK(static_cast<long>(in.size()) == 2 * perHalf);
        // A quarter of the tolerance costs twice the chords (within one per half).
        const std::vector<Point> fine = flatten(circle(pt(0, 0), r), tol / 4, ChordSide::Inside);
        CHECK(std::labs(static_cast<long>(fine.size()) - 2 * static_cast<long>(in.size())) <= 2);
        // The exact circle lies between the inside and the outside polygon, and the
        // centred one is the nearest of the three.
        const std::vector<Point> out = flatten(circle(pt(0, 0), r), tol, ChordSide::Outside);
        const std::vector<Point> mid = flatten(circle(pt(0, 0), r), tol, ChordSide::Centred);
        const double exact = kPi * r * r;
        const double areaIn = area(polyline(in, true)), areaOut = area(polyline(out, true));
        const double areaMid = area(polyline(mid, true));
        CHECK(areaIn < exact && exact < areaOut);
        CHECK(fabs(areaMid - exact) < exact - areaIn && fabs(areaMid - exact) < areaOut - exact);
        GUARANTEE("G13 flatten: area lost by the inside polygon of a circle [perimeter * tol]",
                  (exact - areaIn) / (2.0 * kPi * r * tol), 1.0);
        GUARANTEE("G13 flatten: area gained by the outside polygon of a circle [perimeter * tol]",
                  (areaOut - exact) / (2.0 * kPi * r * tol), 1.0);
    }
}

// Whole paths: lines are copied, a closed path does not repeat its first point, a region is
// its loops in order.
void paths(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const bool closed = rng.coin();
        const Path path = closed ? randomStarLoop(rng, rng.range(3, 14), pt(1, 2), 2.0, 9.0, 0.6)
                                 : randomOpenPath(rng, rng.range(2, 12), Box{-9, -9, 9, 9}, 0.6, 3.0);
        const double tol = std::exp(rng.uniform(std::log(1e-4), std::log(1.0)));
        for (ChordSide side : {ChordSide::Inside, ChordSide::Outside, ChordSide::Centred}) {
            const std::vector<Point> pts = flatten(path, tol, side);
            // The vertices of the path appear in order, with the points of each arc between.
            std::size_t at = 0;
            bool ok = true;
            for (std::size_t k = 0; k < path.segmentCount() && ok; ++k) {
                ok = at < pts.size() && samePoint(pts[at], path.v[k].p);
                Path one;
                one.v.resize(2);
                one.v[0] = path.v[k];
                one.v[1].p = path.end(k);
                const std::vector<Point> seg = flatten(one, tol, side);
                for (std::size_t j = 0; ok && j + 1 < seg.size(); ++j)
                    ok = at + j < pts.size() && samePoint(pts[at + j], seg[j]);
                if (path.v[k].bulge == 0.0)
                    ok = ok && seg.size() == 2;
                at += seg.size() - 1;
            }
            if (closed)
                ok = ok && at == pts.size();                  // the first point is not repeated
            else
                ok = ok && at + 1 == pts.size() && samePoint(pts.back(), path.v.back().p);
            CHECK(ok);
            if (closed) {
                // The flattening is the loop to within the tolerance: area within perimeter * tol.
                const double diff = area(polyline(pts, true)) - area(path);
                GUARANTEE("G13 flatten: area of a flattened loop [perimeter * tol]",
                          fabs(diff) / (length(path) * tol), 1.0);
                // A region is its loops.
                const Region region = RegionAccess::assemble({path}, {-1}, 0.0);
                const std::vector<std::vector<Point>> rings = flatten(region, tol, side);
                CHECK(rings.size() == 1 && rings[0].size() == flatten(region[0].path, tol, side).size());
            }
        }
        // No tolerance: the arcs become their chords.
        const std::vector<Point> none = flatten(path, 0.0, ChordSide::Inside);
        CHECK(none.size() == path.v.size());
        CHECK(flatten(path, -1.0, ChordSide::Outside).size() == path.v.size());
    }
    CHECK(flatten(Path(), 0.1).empty());
    CHECK(flatten(Region(), 0.1).empty());
    Path single;
    single.moveTo(pt(1, 1));
    CHECK(flatten(single, 0.1).size() == 1);
}

// Tolerances up to infinity and radii up to DBL_MAX.
//   P23.x  a radius over DBL_MAX / 2 (a subnormal bulge) or a tolerance near DBL_MAX: one
//          chord where one is enough. 2 r and 2 (r + tol) overflowed, and the count jumped to
//          the cap of 2^30 points (16 GB).
//   G13    an infinite tolerance on the outside: the corners are outside the arc and the
//          polygon has a corner per chord angle under half a turn. Every deviation looked
//          small enough against infinity, so one tangent "corner" was placed for a half turn
//          (8e15 r away) or for more than a half turn (inside the circle).
void extremes()
{
    const double dblMax = std::numeric_limits<double>::max();
    // A radius of 9.26e307 over a chord of 1, sagitta 1.35e-309.
    for (double bulge : {2.7e-309, -2.7e-309, 3e-309, 1e-300}) {
        Path p;
        p.moveTo(pt(0, 0));
        p.bulgeTo(pt(1, 0), bulge);
        for (ChordSide side : {ChordSide::Inside, ChordSide::Centred, ChordSide::Outside}) {
            const std::vector<Point> pts = flatten(p, 1e-3, side);
            CHECK_MSG(pts.size() <= 3, "P23.1 one chord for a sagitta under the tolerance");
            bool finite = true;
            for (const Point& q : pts)
                finite = finite && isfinite(q.x) && isfinite(q.y) && fabs(q.y) < 1e-300;
            CHECK_MSG(finite, "P23.1 the corner of a flat arc is on its chord");
        }
    }
    // The chordTol of flatten is in the domain, [-2^250, 2^250] (options.h):
    // the public flatten is checked at its edge, 2^250, and refuses 1e300, DBL_MAX and infinity;
    // geom's count of the outside chords is checked at all of them.
    for (double tol : {0x1p+250, 1e300, dblMax, kInf}) {
        const bool inside = tol <= 0x1p+250;
        for (double bulge : {0.3, 0.9, 1.0, 1.5, 3.0, 10.0, 1e3, 1e8, -1.0, -3.0}) {
            const Point a = pt(0, 0), b = pt(1, 0);
            Path p;
            p.moveTo(a);
            p.bulgeTo(b, bulge);
            const ArcRef arc(a, b, bulge);
            // The fewest tangent corners: each chord angle under half a turn.
            const long fewest = static_cast<long>(floor(arc.sweep / kPiL)) + 1;
            const std::size_t count = detail::outsideChordCount(detail::arcRadius(a, b, bulge),
                                                                fabs(detail::sweepOfBulge(bulge)), tol);
            CHECK_MSG(static_cast<long>(count) == fewest, "P23.2 geom: outside at a huge tolerance, the fewest corners");
            const std::vector<Point> pts = flatten(p, tol, ChordSide::Outside);
            if (!inside) {
                CHECK_MSG(pts.empty(), "P23.2 flatten refuses a chordTol beyond 2^250");
                continue;
            }
            const long corners = static_cast<long>(pts.size()) - 2;
            CHECK_MSG(corners == fewest, "P23.2 outside at a huge tolerance: the fewest corners");
            bool finite = true;
            for (const Point& q : pts)
                finite = finite && isfinite(q.x) && isfinite(q.y);
            CHECK(finite);
            if (!finite || pts.size() < 3)
                continue;
            const ChordRange range = rangeOverChords(arc, pts);
            const double coord = 4.0 * static_cast<double>(arc.radius) + 1.0;
            GUARANTEE("G13 flatten outside at tolerances up to 2^250: nothing inside the arc [ulp of the coordinates]",
                      static_cast<double>(-range.lowest) / ulp(coord), 4.0);
        }
    }
}

} // namespace

#include "polyline_stage11.h"

int main(int argc, char** argv)
{
    // t_polyline [seed] [count] [stage11 | long]: "stage11" runs only the tests of fitArcs, simplify and tidy
    // (fitArcs, simplify, tidy) at the default size; "long" runs them at the long size.
    const Args args = parseArgs(argc > 3 ? 3 : argc, argv, 20261129, 6000);
    const std::string mode = argc > 3 ? argv[3] : "";
    Rng rng(args.seed);
    if (mode.empty()) {
        arcs(rng, args.count);
        exactCounts();
        extremes();
        paths(rng, args.count / 6);
    }
    stage11::run(args.seed, args.count, mode == "long");
    return finish();
}
