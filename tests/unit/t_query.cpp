// CamClip v1. SPDX-License-Identifier: MIT
//
// Module query: point location, winding numbers, nearest
// points and distances, the Locator, and the nesting of loops, against the oracles of
// tests/support/oracle.h (long double ray casting and brute-force distances, no code shared
// with the library).
//
//   Q3.1  windingNumber equals the ray-cast winding of the oracle on self-crossing,
//         multiply wound line-arc loops (arcs over half a turn included), for random points
//         and for the tie cases of the ray: p at the height and at the x of a vertex, p on
//         the chord of an arc, p at the x of an arc's extreme
//   Q3.2  locate(region, p, tol), tol >= eps (G10): OnBoundary iff the oracle distance is at
//         most tol, else the oracle's winding answer; exact outside the band
//         |distance - tol| <= eps / 16, counted. In 8 orientations and at scales 2^-20 .. 2^20
//   G10   the distance that decides OnBoundary is within eps / 16 of the oracle's
//   Q3.3  locate(contour, p, tol): the loop on its own, either orientation
//   Q3.4  nearest(path), nearest(region): the distance is the oracle's within eps / 16, the
//         point is on the segment named, at the parameter named, at that distance from p
//   Q3.5  Locator against the plain functions, bit for bit: nearest (every field, with and
//         without a cutoff), locate, anyCloser (= distance < limit), pathsWithin (= brute
//         force), distance(path) (= the smallest distance(path, loop)); the region form and
//         the path-set form
//   Q3.6  distance(Path, Path): the minimum over all segment pairs of the closed form, bit for
//         bit; within the bracket of a dense sampling against the oracle (1-Lipschitz along
//         the path); 0 for paths that cross or touch
//   P22   locate at sub-unit distances: points 0.3 either side of the edges
//         of the triangles of the probe, (0.3, 0.3) and (0.8, 0.8), 9,900 grid points in the
//         triangle (0, 0) (10, 0) (0, 10), points 0.05 either side of the corner arcs of the
//         grown blank rect(-70, 1, 0, 21) + 0.8; all exact, also after scaling by 2^-20 and
//         2^20 and in 8 orientations
//   Q3.7  scale over the whole input domain (options.h; G14 for
//         queries): integer loops scaled by 2^k, k from -260 to 260 and moved off the origin,
//         against the oracle (exact on them) wherever the loop and the point are inside the
//         domain, to its edges: windingNumber, locate(contour), Locator.locate; line-arc
//         loops, open paths and regions made at scale 1 and scaled by 2^k: every answer the
//         same and every distance and point the same times 2^k, bit for bit (windingNumber,
//         nearest, locate, the Locator, distance(Path, Path), nest); fixed cases from the
//         review at the edges of the domain. Q3.7r: just beyond the edges every query is
//         refused with the answer for no geometry
//   Q3.8  translation (4.1, G10 wherever the drawing sits): regions moved by 2^12 .. 2^40
//         against the oracle on the loops moved back exactly: G10 distance within eps / 16,
//         locate(region), Locator, locate(contour), windingNumber, nest unchanged
//   Q3.9  nest on loops that cross themselves (a small |area| holding a larger loop), loops
//         of no length or no area, nested squares at the edges of the domain (2^-249,
//         2^248) and at 2^40; refused (no nesting) beyond them
//   P26   nest against brute force on loops that nest, touch, coincide and cross, loops that
//         cross themselves and loops of no length or no area, at 2^-10 .. 2^10 and near the
//         edges of the domain, 2^-250 .. 2^245 (the definition of nest); a
//         set with a loop outside the domain gives no nesting
//   P26 cost  nest on 400 and 800 concentric circles: the time grows as n^2, not n^3
//   Q3.10 the review of the queries: distance(Path, Path) moved by up to
//         2^44 equal to that at the origin, bit for bit; a square and an arc whose chords
//         reach the edge of the domain (2^250; distance, nearest, winding); arcs whose radius
//         reaches it (winding, locate, Locator, finite boxes); the same beyond the doubles,
//         refused; nest with a tol under the floor
//   Q3.11 the second review: flat arcs above the radius cap at
//         their exact gap; distance(A, B) equal to distance(B, A) bit for bit; nest of many
//         identical loops; Q3.11d the cache of nest keeps only pairs of groups with a
//         duplicate, and only until their last pair is visited

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "camclip/measure.h"
#include "camclip/query.h"
#include "check.h"
#include "core/region_access.h"
#include "query/locator_impl.h"
#include "gen.h"
#include "geom/arcmath.h"
#include "geom/primdist.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;

namespace {

const double kPi = 3.14159265358979323846;

Point pt(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

Point unit(Point d)
{
    const double n = std::hypot(d.x, d.y);
    return pt(d.x / n, d.y / n);
}

const char* name(Location l)
{
    return l == Location::Inside ? "Inside" : (l == Location::Outside ? "Outside" : "OnBoundary");
}

double epsOf(const Paths& paths)
{
    return tolerance(bounds(paths));
}

// The input domain (options.h), decided here on its own terms: every
// vertex within 2^250, and the half diagonal of the box (the library's exact box, taken in
// long double) in [2^-250, 2^250] for a path with an extent.
bool expectInDomain(Point p)
{
    return std::fabs(p.x) <= 0x1p+250 && std::fabs(p.y) <= 0x1p+250;
}

bool expectInDomain(const Path& path)
{
    for (const Vertex& v : path.v)
        if (!expectInDomain(v.p))
            return false;
    if (path.v.size() < 2)
        return true;
    const Box b = detail::pathBounds(path);
    if (b.xmin == b.xmax && b.ymin == b.ymax)
        return true;
    const long double half = 0.5L * std::hypot(static_cast<long double>(b.xmax) - b.xmin,
                                               static_cast<long double>(b.ymax) - b.ymin);
    return half <= std::ldexp(1.0L, 250) && half >= std::ldexp(1.0L, -250);
}

bool expectInDomain(const Paths& paths)
{
    for (const Path& p : paths)
        if (!expectInDomain(p))
            return false;
    return true;
}

bool expectInDomain(const Region& region)
{
    for (const Contour& c : region.contours())
        for (const Vertex& v : c.path.v)
            if (!expectInDomain(v.p))
                return false;
    if (region.empty())
        return true;
    const Box b = region.bounds();
    const long double half = 0.5L * std::hypot(static_cast<long double>(b.xmax) - b.xmin,
                                               static_cast<long double>(b.ymax) - b.ymin);
    return half <= std::ldexp(1.0L, 250) && half >= std::ldexp(1.0L, -250);
}

bool emptyNesting(const Nesting& n)
{
    return n.parent.empty() && n.depth.empty() && n.duplicateOf.empty() && n.crossing.empty();
}

bool noNearest(const Nearest& n)
{
    return n.path == -1 && n.seg == -1 && n.distance == HUGE_VAL;
}

// A point beside segment seg of the path at the fraction t, at the signed distance s along
// the left normal of the direction there.
Point beside(const Path& path, std::size_t seg, double t, double s)
{
    const double h = 1e-7;
    const double t0 = std::max(0.0, t - h), t1 = std::min(1.0, t + h);
    const Point a = refPointOn(path, seg, t0), b = refPointOn(path, seg, t1);
    const Point q = refPointOn(path, seg, t);
    const Point u = unit(pt(b.x - a.x, b.y - a.y));
    return pt(q.x - s * u.y, q.y + s * u.x);
}

// ---------------------------------------------------------------- truth from the oracle

struct Verdict {
    Location want = Location::Outside;
    bool     inBand = false;     // |distance - tol| <= eps / 16: not compared
    long double distance = 0.0L;
};

Verdict truth(const Paths& loops, Point p, double tol, double eps, bool regionRule)
{
    Verdict v;
    v.distance = refDistance(loops, p);
    v.inBand = std::fabs(static_cast<double>(v.distance) - tol) <= eps / 16.0;
    if (v.distance <= static_cast<long double>(tol)) {
        v.want = Location::OnBoundary;
        return v;
    }
    const int w = refWinding(loops, p);
    v.want = (regionRule ? w == 1 : w != 0) ? Location::Inside : Location::Outside;
    return v;
}

struct Counts {
    long cases = 0, mismatches = 0, band = 0;
};

void compareLocate(const Region& region, Point p, double tol, double eps, Counts& c,
                   const char* what)
{
    const Paths loops = region.paths();
    const Verdict v = truth(loops, p, tol, eps, true);
    ++c.cases;
    const Location got = locate(region, p, tol);
    if (v.inBand) {
        // Within eps / 16 of tol either answer is allowed by G10, but not the wrong side.
        ++c.band;
        const Location side = refWinding(loops, p) == 1 ? Location::Inside : Location::Outside;
        CHECK_MSG(got == Location::OnBoundary || got == side, std::string(what) + ": wrong side in the band");
        return;
    }
    if (got != v.want) {
        ++c.mismatches;
        if (c.mismatches <= 5)
            std::printf("  %s: p (%.17g, %.17g), tol %.3g: %s, oracle %s (distance %.6Lg)\n", what,
                        p.x, p.y, tol, name(got), name(v.want), v.distance);
    }
    // G10: the distance that decides.
    const double d = distance(region, p);
    GUARANTEE("G10 distance vs oracle [eps]", std::fabs(static_cast<double>(d - v.distance)) / eps,
              1.0 / 16.0);
}

// A region from loops that are simple and disjoint: the outer loops listed with parent -1.
Region regionOf(const Paths& loops, const std::vector<int>& parent)
{
    return RegionAccess::assemble(loops, parent, epsOf(loops));
}

// Random regions: star loops with star holes, a second component, arcs.
Region randomRegion(Rng& rng, int n)
{
    Paths loops;
    std::vector<int> parent;
    const Paths a = randomLoopWithHoles(rng, n, pt(0, 0), 20.0, 45.0, 0.4, 3);
    for (std::size_t i = 0; i < a.size(); ++i) {
        loops.push_back(a[i]);
        parent.push_back(i == 0 ? -1 : 0);
    }
    if (rng.coin()) {
        const Paths b = randomLoopWithHoles(rng, std::max(3, n / 2), pt(120, 30), 10.0, 25.0, 0.5, 2);
        const int base = static_cast<int>(loops.size());
        for (std::size_t i = 0; i < b.size(); ++i) {
            loops.push_back(b[i]);
            parent.push_back(i == 0 ? -1 : base);
        }
    }
    return regionOf(loops, parent);
}

Region transformRegion(const Region& r, int orient, int scale)
{
    Paths loops = scalePow2(orient8(r.paths(), orient), scale);
    std::vector<int> parent;
    for (const Contour& c : r.contours())
        parent.push_back(c.parent);
    return regionOf(loops, parent);
}

// ---------------------------------------------------------------- Q3.1

void windingChecks(Rng& rng, long cases)
{
    long mismatches = 0, total = 0, ties = 0;
    for (long k = 0; k < cases; ++k) {
        Box box;
        box.xmin = -10;
        box.ymin = -10;
        box.xmax = 10;
        box.ymax = 10;
        Paths loops;
        const int count = rng.range(1, 3);
        for (int j = 0; j < count; ++j)
            loops.push_back(randomCrossingLoop(rng, rng.range(2, 25), box, 0.5, j == 0 ? 1.0 : 3.0));
        if (rng.coin(0.3))
            loops.push_back(loops[0]);                 // wound twice
        const int orient = rng.range(0, 7), scale = rng.range(-20, 20);
        loops = scalePow2(orient8(loops, orient), scale);
        const double size = std::ldexp(10.0, scale);
        const double margin = 1e-9 * size;

        std::vector<Point> pts;
        for (int j = 0; j < 30; ++j)
            pts.push_back(pt(rng.uniform(-1.3, 1.3) * size, rng.uniform(-1.3, 1.3) * size));
        // The ties of the ray: at the height and at the x of a vertex, at both.
        for (int j = 0; j < 30; ++j) {
            const Path& l = loops[static_cast<std::size_t>(rng.range(0, static_cast<int>(loops.size()) - 1))];
            const Point v = l.v[static_cast<std::size_t>(rng.range(0, static_cast<int>(l.v.size()) - 1))].p;
            const Point w = l.v[static_cast<std::size_t>(rng.range(0, static_cast<int>(l.v.size()) - 1))].p;
            const double r = rng.uniform(-1.3, 1.3) * size;
            pts.push_back(j % 3 == 0 ? pt(v.x, r) : (j % 3 == 1 ? pt(r, v.y) : pt(v.x, w.y)));
        }
        // On the chord of an arc (inside its lens or not), and at the x of an arc's extreme.
        for (const Path& l : loops) {
            for (std::size_t s = 0; s < l.v.size(); ++s) {
                if (l.v[s].bulge == 0.0)
                    continue;
                const Point a = l.v[s].p, b = l.v[(s + 1) % l.v.size()].p;
                const double f = rng.uniform(0.0, 1.0);
                pts.push_back(pt(a.x + f * (b.x - a.x), a.y + f * (b.y - a.y)));
                Point c;
                double r;
                arcCentre(a, b, l.v[s].bulge, c, r);
                pts.push_back(pt(c.x + r, rng.uniform(-1.3, 1.3) * size));
                pts.push_back(pt(c.x - r, rng.uniform(-1.3, 1.3) * size));
                pts.push_back(pt(c.x, c.y + rng.uniform(-1.0, 1.0) * r));
            }
        }
        for (const Point& p : pts) {
            if (!(refDistance(loops, p) > margin))
                continue;
            ++total;
            const int want = refWinding(loops, p);
            const int got = windingNumber(loops, p);
            if (want != got) {
                ++mismatches;
                if (mismatches <= 5)
                    std::printf("  Q3.1: p (%.17g, %.17g): %d, oracle %d\n", p.x, p.y, got, want);
            }
            if (want != 0)
                ++ties;
        }
    }
    std::printf("Q3.1: %ld points, %ld with a winding number other than 0\n", total, ties);
    GUARANTEE("Q3.1 windingNumber mismatches", static_cast<double>(mismatches), 0.0);
    // Open paths are not loops.
    Path open = genOpen({pt(-1, -1), pt(1, -1), pt(1, 1), pt(-1, 1)});
    CHECK(windingNumber(Paths(1, open), pt(0, 0)) == 0);
    CHECK(windingNumber(Paths(1, genCircle(pt(0, 0), 1.0)), pt(0, 0)) == 1);
    CHECK(windingNumber(Paths(1, reversedCopy(genCircle(pt(0, 0), 1.0))), pt(0, 0)) == -1);
}

// ---------------------------------------------------------------- Q3.2, Q3.3

void locateChecks(Rng& rng, long cases)
{
    Counts region, loop;
    for (long k = 0; k < cases; ++k) {
        const Region base = randomRegion(rng, rng.range(3, 60));
        const Region r = transformRegion(base, rng.range(0, 7), rng.range(-20, 20));
        const Paths loops = r.paths();
        const double eps = r.tolerance();
        const Box bb = r.bounds();
        const double size = std::max(bb.xmax - bb.xmin, bb.ymax - bb.ymin);
        const double tols[4] = {eps, 4.0 * eps, 1e-6 * size, 1e-3 * size};
        for (double tol : tols) {
            std::vector<Point> pts;
            for (int j = 0; j < 20; ++j)
                pts.push_back(pt(rng.uniform(bb.xmin - 0.1 * size, bb.xmax + 0.1 * size),
                                 rng.uniform(bb.ymin - 0.1 * size, bb.ymax + 0.1 * size)));
            for (int j = 0; j < 40; ++j) {
                const Path& l = loops[static_cast<std::size_t>(rng.range(0, static_cast<int>(loops.size()) - 1))];
                const std::size_t s = static_cast<std::size_t>(rng.range(0, static_cast<int>(refSegmentCount(l)) - 1));
                const double t = j % 8 == 0 ? 0.0 : rng.uniform(0.0, 1.0);
                // Beside the boundary at tol give or take a few eps, and well inside the band.
                const double off = (j % 2 == 0 ? 1.0 : -1.0) *
                                   (tol + static_cast<double>(rng.range(-8, 8)) * 0.25 * eps);
                pts.push_back(beside(l, s, t, j % 5 == 0 ? 0.0 : off));
            }
            for (const Point& p : pts)
                compareLocate(r, p, tol, eps, region, "Q3.2");
            // Q3.3: each contour on its own.
            for (const Contour& c : r.contours()) {
                for (int j = 0; j < 4; ++j) {
                    const Point p = pts[static_cast<std::size_t>(rng.range(0, static_cast<int>(pts.size()) - 1))];
                    const Verdict v = truth(Paths(1, c.path), p, tol, eps, false);
                    ++loop.cases;
                    if (v.inBand) {
                        ++loop.band;
                        continue;
                    }
                    if (locate(c, p, tol) != v.want)
                        ++loop.mismatches;
                }
            }
        }
    }
    std::printf("Q3.2: %ld points, %ld in the band of G10 (not compared); Q3.3: %ld, %ld in the band\n",
                region.cases, region.band, loop.cases, loop.band);
    GUARANTEE("Q3.2 locate(region) mismatches", static_cast<double>(region.mismatches), 0.0);
    GUARANTEE("Q3.3 locate(contour) mismatches", static_cast<double>(loop.mismatches), 0.0);
    CHECK(locate(Region(), pt(0, 0), 1.0) == Location::Outside);
}

// ---------------------------------------------------------------- Q3.4

void nearestChecks(Rng& rng, long cases)
{
    for (long k = 0; k < cases; ++k) {
        const Region r = transformRegion(randomRegion(rng, rng.range(3, 40)), rng.range(0, 7), rng.range(-20, 20));
        const Paths loops = r.paths();
        const double eps = r.tolerance();
        const Box bb = r.bounds();
        const double size = std::max(bb.xmax - bb.xmin, bb.ymax - bb.ymin);
        Path open = randomOpenPath(rng, rng.range(1, 12), bb, 0.5, 2.0);
        for (int j = 0; j < 40; ++j) {
            Point p = pt(rng.uniform(bb.xmin - 0.2 * size, bb.xmax + 0.2 * size),
                         rng.uniform(bb.ymin - 0.2 * size, bb.ymax + 0.2 * size));
            if (j % 4 == 0) {
                const Path& l = loops[static_cast<std::size_t>(rng.range(0, static_cast<int>(loops.size()) - 1))];
                p = beside(l, static_cast<std::size_t>(rng.range(0, static_cast<int>(refSegmentCount(l)) - 1)),
                           rng.uniform(0.0, 1.0), rng.uniform(-1e-3, 1e-3) * size);
            }
            // The region.
            const Nearest n = nearest(r, p);
            const long double want = refDistance(loops, p);
            GUARANTEE("Q3.4 nearest(region) distance [eps]", std::fabs(static_cast<double>(n.distance - want)) / eps,
                      1.0 / 16.0);
            CHECK(n.distance == distance(r, p));
            CHECK(n.path >= 0 && n.path < static_cast<int>(r.size()));
            if (n.path >= 0) {
                const Path& l = r[static_cast<std::size_t>(n.path)].path;
                CHECK(n.seg >= 0 && n.seg < static_cast<int>(refSegmentCount(l)));
                // The point: at the distance from p, on the segment, at the parameter.
                const double back = std::hypot(n.point.x - p.x, n.point.y - p.y);
                GUARANTEE("Q3.4 |point - p| - distance [eps]", std::fabs(back - n.distance) / eps, 1.0 / 16.0);
                Path one;
                one.closed = false;
                Vertex va, vb;
                va.p = l.v[static_cast<std::size_t>(n.seg)].p;
                va.bulge = l.v[static_cast<std::size_t>(n.seg)].bulge;
                vb.p = l.v[(static_cast<std::size_t>(n.seg) + 1) % l.v.size()].p;
                one.v = {va, vb};
                GUARANTEE("Q3.4 point off its segment [eps]", static_cast<double>(refDistance(one, n.point)) / eps,
                          1.0 / 16.0);
                const Point at = refPointOn(l, static_cast<std::size_t>(n.seg), n.t);
                GUARANTEE("Q3.4 point at its parameter [eps]", std::hypot(at.x - n.point.x, at.y - n.point.y) / eps,
                          1.0 / 16.0);
            }
            // An open path.
            const Nearest m = nearest(open, p);
            GUARANTEE("Q3.4 nearest(path) distance [eps]",
                      std::fabs(static_cast<double>(m.distance - refDistance(open, p))) / eps, 1.0 / 16.0);
            CHECK(m.path == 0 && m.distance == distance(open, p));
        }
    }
    // Nothing to be near.
    CHECK(nearest(Path(), pt(0, 0)).path == -1 && std::isinf(nearest(Path(), pt(0, 0)).distance));
    CHECK(nearest(Region(), pt(0, 0)).path == -1);
    Path dot;
    Vertex v;
    v.p = pt(3, 4);
    dot.v.push_back(v);
    CHECK(distance(dot, pt(0, 0)) == 5.0);
}

// ---------------------------------------------------------------- Q3.5, Q3.6

bool sameNearest(const Nearest& a, const Nearest& b)
{
    return a.path == b.path && a.seg == b.seg && a.t == b.t && a.distance == b.distance &&
           a.point.x == b.point.x && a.point.y == b.point.y;
}

// The segments of a path; a path of one vertex is its point, a segment of no length.
std::vector<detail::Seg> segmentsOf(const Path& p)
{
    std::vector<detail::Seg> out;
    const std::size_t n = detail::segCount(p);
    for (std::size_t i = 0; i < n; ++i)
        out.push_back(detail::segOf(p, i));
    if (n == 0 && p.v.size() == 1) {
        detail::Seg s;
        s.a = s.b = p.v[0].p;
        out.push_back(s);
    }
    return out;
}

// The minimum over all pairs of segments, in the order distance(a, b) evaluates them.
double bruteGap(const Path& a, const Path& b)
{
    double best = HUGE_VAL;
    for (const detail::Seg& s : segmentsOf(a))
        for (const detail::Seg& t : segmentsOf(b))
            best = std::min(best, detail::distSegSeg(s, t));
    return best;
}

// Dense samples of a against the oracle distance to b. The distance to b is 1-Lipschitz along
// a, so the true gap lies in [sampled - spacing / 2, sampled].
void sampledGap(const Path& a, const Path& b, double& sampled, double& spacing)
{
    sampled = HUGE_VAL;
    spacing = 0.0;
    const std::size_t na = refSegmentCount(a);
    if (na == 0 && a.v.size() == 1)
        sampled = static_cast<double>(refDistance(b, a.v[0].p));
    const int k = 64;
    for (std::size_t i = 0; i < na; ++i) {
        Point prev = refPointOn(a, i, 0.0);
        for (int j = 0; j <= k; ++j) {
            const Point q = refPointOn(a, i, static_cast<double>(j) / k);
            spacing = std::max(spacing, std::hypot(q.x - prev.x, q.y - prev.y));
            prev = q;
            sampled = std::min(sampled, static_cast<double>(refDistance(b, q)));
        }
    }
}

void locatorChecks(Rng& rng, long cases)
{
    long nearestBad = 0, locateBad = 0, anyBad = 0, withinBad = 0, distBad = 0, total = 0;
    for (long k = 0; k < cases; ++k) {
        const Region r = transformRegion(randomRegion(rng, rng.range(3, 80)), rng.range(0, 7), rng.range(-20, 20));
        const Paths loops = r.paths();
        const Locator loc(r);
        const double eps = r.tolerance();
        const Box bb = r.bounds();
        const double size = std::max(bb.xmax - bb.xmin, bb.ymax - bb.ymin);
        Paths set = loops;
        set.push_back(randomOpenPath(rng, rng.range(1, 10), bb, 0.4));
        const Locator ploc(set);
        for (int j = 0; j < 60; ++j) {
            Point p = pt(rng.uniform(bb.xmin - 0.2 * size, bb.xmax + 0.2 * size),
                         rng.uniform(bb.ymin - 0.2 * size, bb.ymax + 0.2 * size));
            if (j % 3 == 0) {
                const Path& l = loops[static_cast<std::size_t>(rng.range(0, static_cast<int>(loops.size()) - 1))];
                p = j % 6 == 0 ? l.v[0].p
                               : beside(l, static_cast<std::size_t>(rng.range(0, static_cast<int>(refSegmentCount(l)) - 1)),
                                        rng.uniform(0.0, 1.0), static_cast<double>(rng.range(-4, 4)) * eps);
            }
            ++total;
            const Nearest plain = nearest(r, p);
            if (!sameNearest(plain, loc.nearest(p)))
                ++nearestBad;
            const double cut = j % 2 == 0 ? plain.distance : 0.5 * plain.distance;
            const Nearest cutHit = loc.nearest(p, cut);
            if (cut >= plain.distance ? !sameNearest(cutHit, plain) : cutHit.path != -1)
                ++nearestBad;
            const double tol = j % 4 == 0 ? eps : 1e-4 * size;
            if (loc.locate(p, tol) != locate(r, p, tol))
                ++locateBad;
            const double limits[3] = {plain.distance, std::nextafter(plain.distance, HUGE_VAL), 2.0 * plain.distance};
            for (double lim : limits)
                if (loc.anyCloser(p, lim) != (plain.distance < lim))
                    ++anyBad;
            // Paths form.
            Nearest pn;
            pn.distance = HUGE_VAL;
            pn.path = -1;
            for (std::size_t i = 0; i < set.size(); ++i) {
                Nearest c = nearest(set[i], p);
                c.path = static_cast<int>(i);
                if (c.distance < pn.distance)
                    pn = c;
            }
            if (!sameNearest(pn, ploc.nearest(p)))
                ++nearestBad;
            const double radius = plain.distance * rng.uniform(0.5, 3.0);
            std::vector<int> want;
            for (std::size_t i = 0; i < set.size(); ++i)
                if (distance(set[i], p) <= radius)
                    want.push_back(static_cast<int>(i));
            if (ploc.pathsWithin(p, radius) != want)
                ++withinBad;
            // The path-set form: distance to every path, any winding number but 0 is inside,
            // open paths are not loops.
            const Verdict pv = truth(set, p, tol, eps, false);
            if (!pv.inBand && ploc.locate(p, tol) != pv.want)
                ++locateBad;
        }
        // Q3.6 through the Locator: the smallest distance(path, loop).
        for (int j = 0; j < 4; ++j) {
            const Path q = randomOpenPath(rng, rng.range(1, 15), bb, 0.5, 2.0);
            double want = HUGE_VAL;
            for (const Path& l : loops)
                want = std::min(want, distance(q, l));
            if (loc.distance(q) != want)
                ++distBad;
        }
    }
    std::printf("Q3.5: %ld points\n", total);
    GUARANTEE("Q3.5 Locator nearest mismatches", static_cast<double>(nearestBad), 0.0);
    GUARANTEE("Q3.5 Locator locate mismatches", static_cast<double>(locateBad), 0.0);
    GUARANTEE("Q3.5 Locator anyCloser mismatches", static_cast<double>(anyBad), 0.0);
    GUARANTEE("Q3.5 Locator pathsWithin mismatches", static_cast<double>(withinBad), 0.0);
    GUARANTEE("Q3.5 Locator distance(path) mismatches", static_cast<double>(distBad), 0.0);

    // Moves.
    Locator a(Paths(1, genCircle(pt(0, 0), 1.0)));
    Locator b(std::move(a));
    CHECK(b.locate(pt(0, 0), 1e-9) == Location::Inside);
    Locator c(Paths(1, genRect(5, 5, 6, 6)));
    c = std::move(b);
    CHECK(c.nearest(pt(3, 0)).distance == 2.0);
}

void pathDistanceChecks(Rng& rng, long cases)
{
    long bad = 0, outside = 0, total = 0;
    for (long k = 0; k < cases; ++k) {
        const int scale = rng.range(-20, 20), orient = rng.range(0, 7);
        Box box;
        box.xmin = box.ymin = -10;
        box.xmax = box.ymax = 10;
        Path a = randomOpenPath(rng, rng.range(1, 20), box, 0.5, 2.0);
        Box other = box;
        const double shift = rng.uniform(0.0, 30.0);
        other.xmin += shift;
        other.xmax += shift;
        Path b = rng.coin(0.3) ? randomCrossingLoop(rng, rng.range(2, 20), other, 0.5)
                               : randomOpenPath(rng, rng.range(1, 20), other, 0.5, 2.0);
        a = scalePow2(orient8(a, orient), scale);
        b = scalePow2(orient8(b, orient), scale);
        const double eps = epsOf(Paths{a, b});
        const double d = distance(a, b);
        ++total;
        if (d != bruteGap(a, b))
            ++bad;
        double sampled = 0.0, spacing = 0.0;
        sampledGap(a, b, sampled, spacing);
        // d <= sampled (up to the rounding of both) and d >= sampled - spacing / 2.
        const double over = (d - sampled) / eps;
        const double under = (sampled - 0.5 * spacing - d) / eps;
        GUARANTEE("Q3.6 gap above the samples [eps]", over, 1.0 / 16.0);
        GUARANTEE("Q3.6 gap below the Lipschitz bracket [eps]", under, 1.0 / 16.0);
        if (over > 1.0 / 16.0 || under > 1.0 / 16.0)
            ++outside;
    }
    GUARANTEE("Q3.6 distance(Path, Path) vs all pairs mismatches", static_cast<double>(bad), 0.0);
    std::printf("Q3.6: %ld pairs, %ld outside the sampled bracket\n", total, outside);
    // Meeting paths.
    const Path h = genOpen({pt(-1, 0), pt(1, 0)});
    const Path v = genOpen({pt(0, -1), pt(0, 1)});
    CHECK(distance(h, v) == 0.0);
    const Paths kiss = genKissingCircles(pt(0, 0), 2.0, 3.0);
    CHECK(distance(kiss[0], kiss[1]) == 0.0);
    const Paths sq = genTouchingSquares(1.0, 0.4);
    CHECK(distance(sq[0], sq[1]) == 0.0);
    CHECK(distance(genCircle(pt(0, 0), 1.0), genCircle(pt(5, 0), 1.0)) == 3.0);
    CHECK(distance(genCircle(pt(0, 0), 1.0), genCircle(pt(0, 0), 3.0)) == 2.0);
    CHECK(std::isinf(distance(Path(), h)));
}

// ---------------------------------------------------------------- Q3.7

long g_refused = 0, g_refusedBad = 0;

// Across the whole domain and just beyond both of its edges: a case is checked against the
// oracle (or scale 1) where it lies inside the domain, and for the refusal where it does not.
const int kScales[] = {-260, -251, -250, -249, -248, -240, -200, -120, -40, 40, 120, 200, 215, 218, 220,
                       230, 240, 244, 245, 246, 249, 250, 251, 260};

bool scalesExactly(double v, int k)
{
    return std::ldexp(std::ldexp(v, k), -k) == v;
}

bool scalesExactly(const Paths& paths, int k)
{
    for (const Path& p : paths)
        for (const Vertex& v : p.v)
            if (!scalesExactly(v.p.x, k) || !scalesExactly(v.p.y, k))
                return false;
    return true;
}

Point scaledPoint(Point p, int k)
{
    return pt(std::ldexp(p.x, k), std::ldexp(p.y, k));
}

bool sameScaled(const Nearest& at1, const Nearest& atK, int k)
{
    return atK.path == at1.path && atK.seg == at1.seg && atK.t == at1.t &&
           atK.distance == std::ldexp(at1.distance, k) && atK.point.x == std::ldexp(at1.point.x, k) &&
           atK.point.y == std::ldexp(at1.point.y, k);
}

bool sameNesting(const Nesting& a, const Nesting& b)
{
    return a.parent == b.parent && a.depth == b.depth && a.duplicateOf == b.duplicateOf &&
           a.crossing == b.crossing;
}

// (a) Integer polygons scaled by 2^k, on which the long double oracle is exact.
void scaleOracleChecks(Rng& rng, long cases, long& total, long& bad)
{
    for (long c = 0; c < cases; ++c) {
        const int k = kScales[static_cast<std::size_t>(c) % (sizeof(kScales) / sizeof(kScales[0]))];
        const int n = rng.range(3, 10);
        const int R = 1 << rng.range(1, 20);
        const int off = rng.coin(0.3) ? rng.range(0, 1 << 30) : 0;
        std::vector<Point> ints;
        for (int i = 0; i < n; ++i)
            ints.push_back(pt(static_cast<double>(rng.range(-R, R) + off),
                              static_cast<double>(rng.range(-R, R) + off / 3)));
        Path loop;
        for (const Point& q : ints) {
            Vertex v;
            v.p = scaledPoint(q, k);
            loop.v.push_back(v);
        }
        loop.closed = true;
        const Paths loops(1, loop);
        Contour contour;
        contour.path = loop;
        const Locator locator(loops);
        const double eps = epsOf(loops);
        const bool loopIn = expectInDomain(loops);
        for (int t = 0; t < 30; ++t) {
            Point q;
            if (t % 3 == 0) {
                q = ints[static_cast<std::size_t>(rng.range(0, n - 1))];
                q = pt(q.x + rng.range(-1, 1), q.y + rng.range(-1, 1));
            } else {
                q = pt(static_cast<double>(rng.range(-R, R) + off), static_cast<double>(rng.range(-R, R) + off / 3));
            }
            const Point p = scaledPoint(q, k);
            if (!loopIn || !expectInDomain(p)) {
                // Refused: the answers for no geometry.
                ++g_refused;
                if (windingNumber(loops, p) != 0 || locate(contour, p, 1.0) != Location::Outside ||
                    locator.locate(p, 1.0) != Location::Outside)
                    ++g_refusedBad;
                continue;
            }
            const Verdict v = truth(loops, p, eps, eps, false);
            ++total;
            bool ok = true;
            if (v.distance > 0.0L && windingNumber(loops, p) != refWinding(loops, p))
                ok = false;
            if (!v.inBand && (locate(contour, p, eps) != v.want || locator.locate(p, eps) != v.want))
                ok = false;
            if (!ok) {
                ++bad;
                if (bad <= 5)
                    std::printf("  Q3.7 scale 2^%d: p (%.17g, %.17g): winding %d, oracle %d, locate %s, oracle %s\n", k,
                                p.x, p.y, windingNumber(loops, p), refWinding(loops, p),
                                name(locate(contour, p, eps)), name(v.want));
            }
        }
    }
}

// (b) Line-arc loops, open paths and regions made at scale 1, and the same scaled by 2^k:
// every answer the same, every distance and point the same times 2^k, bit for bit.
void scaleBitChecks(Rng& rng, long cases, long& total, long& bad)
{
    for (long c = 0; c < cases; ++c) {
        Box box;
        box.xmin = box.ymin = -10;
        box.xmax = box.ymax = 10;
        Paths loops;
        const int count = rng.range(1, 3);
        for (int j = 0; j < count; ++j)
            loops.push_back(randomCrossingLoop(rng, rng.range(2, 15), box, 0.5, j == 0 ? 1.0 : 3.0));
        Box far = box;
        far.xmin += 25;
        far.xmax += 25;
        const Path open = randomOpenPath(rng, rng.range(1, 10), far, 0.5, 2.0);
        const Region region = transformRegion(randomRegion(rng, rng.range(3, 30)), rng.range(0, 7), 0);
        const Paths rloops = region.paths();
        std::vector<Point> pts;
        for (int j = 0; j < 12; ++j)
            pts.push_back(pt(rng.uniform(-13.0, 13.0), rng.uniform(-13.0, 13.0)));
        for (int j = 0; j < 8; ++j)
            pts.push_back(beside(loops[0], static_cast<std::size_t>(rng.range(0, static_cast<int>(refSegmentCount(loops[0])) - 1)),
                                 rng.uniform(0.0, 1.0), rng.uniform(-0.01, 0.01)));
        const double eps = epsOf(loops), reps = region.tolerance();
        const Locator locator(loops);

        for (int k : kScales) {
            if (!scalesExactly(loops, k) || !scalesExactly(Paths(1, open), k) || !scalesExactly(rloops, k))
                continue;
            const Paths lk = scalePow2(loops, k);
            const Path ok = scalePow2(open, k);
            // The region at 2^k is the contours of the region at scale 1, scaled, as they are.
            // A contour on its own may be under the floor of the domain: its box is measured by
            // the library's own function, not by the public bounds(), which would refuse it.
            std::vector<Contour> scaledContours = region.contours();
            for (Contour& ct : scaledContours) {
                ct.path = scalePow2(ct.path, k);
                ct.area = std::ldexp(ct.area, 2 * k);
                ct.bounds = detail::pathBounds(ct.path);
            }
            const Region rk = RegionAccess::adopt(scaledContours, std::ldexp(reps, k));
            const bool loopsIn = expectInDomain(lk), openIn = expectInDomain(ok), regionIn = expectInDomain(rk);
            if (!loopsIn || !openIn || !regionIn) {
                // Refused where outside: the answers for no geometry.
                const Point pk = scaledPoint(pts[0], k);
                bool good = true;
                if (!loopsIn) {
                    good = good && emptyNesting(nest(lk)) && noNearest(Locator(lk).nearest(pk)) &&
                           Locator(lk).distance(ok) == HUGE_VAL;
                    for (const Path& l : lk)
                        if (!expectInDomain(l))
                            good = good && noNearest(nearest(l, pk)) && distance(l, pk) == HUGE_VAL &&
                                   windingNumber(Paths(1, l), pk) == 0;
                }
                if (!openIn)
                    good = good && distance(ok, lk[0]) == HUGE_VAL && distance(lk[0], ok) == HUGE_VAL;
                if (!regionIn)
                    good = good && noNearest(nearest(rk, pk)) && locate(rk, pk, 1.0) == Location::Outside &&
                           Locator(rk).locate(pk, 1.0) == Location::Outside;
                ++g_refused;
                if (!good)
                    ++g_refusedBad;
                continue;
            }
            const Locator lockK(lk);
            const Locator rlocK(rk);
            const Locator rloc(region);
            ++total;
            bool same = true;
            int what = 0;              // the line of the comparison that failed
            for (const Point& p : pts) {
                if (!scalesExactly(p.x, k) || !scalesExactly(p.y, k))
                    continue;
                const Point pk = scaledPoint(p, k);
                if (!expectInDomain(pk))
                    continue;
                const bool off = refDistance(loops, p) > 1e-9L;
                if (off && windingNumber(lk, pk) != windingNumber(loops, p))
                    { same = false; what = __LINE__; }
                for (std::size_t i = 0; i < loops.size(); ++i) {
                    if (!sameScaled(nearest(loops[i], p), nearest(lk[i], pk), k))
                        { same = false; what = __LINE__; }
                    Contour a, b;
                    a.path = loops[i];
                    b.path = lk[i];
                    if (locate(b, pk, std::ldexp(eps, k)) != locate(a, p, eps))
                        { same = false; what = __LINE__; }
                }
                if (!sameScaled(locator.nearest(p), lockK.nearest(pk), k))
                    { same = false; what = __LINE__; }
                if (lockK.locate(pk, std::ldexp(4.0 * eps, k)) != locator.locate(p, 4.0 * eps))
                    { same = false; what = __LINE__; }
                if (locate(rk, pk, std::ldexp(reps, k)) != locate(region, p, reps))
                    { same = false; what = __LINE__; }
                if (rlocK.locate(pk, std::ldexp(reps, k)) != rloc.locate(p, reps))
                    { same = false; what = __LINE__; }
                if (!sameScaled(nearest(region, p), nearest(rk, pk), k))
                    { same = false; what = __LINE__; }
            }
            if (distance(ok, lk[0]) != std::ldexp(distance(open, loops[0]), k))
                { same = false; what = __LINE__; }
            if (lockK.distance(ok) != std::ldexp(locator.distance(open), k))
                { same = false; what = __LINE__; }
            // A tol is a caller's eps: inside [2^-250, 2^250] or refused; 0 is automatic.
            const double tolK = std::ldexp(eps, k);
            if (tolK >= 0x1p-250 ? !sameNesting(nest(lk, tolK), nest(loops, eps)) : !emptyNesting(nest(lk, tolK)))
                { same = false; what = __LINE__; }
            if (!sameNesting(nest(lk, 0.0), nest(loops, 0.0)))
                { same = false; what = __LINE__; }
            if (!same) {
                ++bad;
                if (bad <= 5)
                    std::printf("  Q3.7 case %ld: an answer at scale 2^%d differs from scale 1 (line %d)\n", c,
                                k, what);
            }
        }
    }
}

void scaleChecks(Rng& rng, long cases)
{
    long oracleTotal = 0, oracleBad = 0, bitTotal = 0, bitBad = 0;
    scaleOracleChecks(rng, 13 * cases, oracleTotal, oracleBad);
    scaleBitChecks(rng, cases, bitTotal, bitBad);

    // Fixed cases. The unit square at the edges of the domain (2^-249: half diagonal 0.71
    // 2^-249; 2^248, the circle of radius 2^248 reaching 2^249): inside, outside above,
    // outside left. Beyond the edges (2^-251, 2^251 for the square) every answer is that for
    // no geometry.
    long fixedBad = 0;
    for (int k : {-251, -600, 251, 600}) {
        const double s = std::ldexp(1.0, k);
        const Path sq = genRect(0, 0, s, s);
        const Paths ps(1, sq);
        Contour c;
        c.path = sq;
        const Point in = pt(0.5 * s, 0.5 * s);
        if (windingNumber(ps, in) != 0 || locate(c, in, 0.0) != Location::Outside ||
            Locator(ps).locate(in, 0.0) != Location::Outside || !emptyNesting(nest(ps)) ||
            !noNearest(nearest(sq, in)))
            ++fixedBad;
    }
    for (int k : {-249, -200, 200, 248}) {
        const double s = std::ldexp(1.0, k);
        const Path sq = genRect(0, 0, s, s);
        const Paths ps(1, sq);
        Contour c;
        c.path = sq;
        const Locator L(ps);
        const double eps = epsOf(ps);
        const Point in = pt(0.5 * s, 0.5 * s), above = pt(0.5 * s, 3.0 * s), left = pt(-s, 0.5 * s);
        if (windingNumber(ps, in) != 1 || windingNumber(ps, above) != 0 || windingNumber(ps, left) != 0)
            ++fixedBad;
        if (locate(c, in, eps) != Location::Inside || L.locate(in, eps) != Location::Inside ||
            L.locate(above, eps) != Location::Outside)
            ++fixedBad;
        const Paths ring(1, genCircle(pt(0, 0), s));
        if (windingNumber(ring, pt(0, 2.0 * s)) != 0 || windingNumber(ring, pt(0, 0)) != 1 ||
            windingNumber(ring, pt(0.9 * s, 0)) != 1)
            ++fixedBad;
    }
    // Two disjoint arcs, one below y = 0 and one above it: 0.9625... at scale 1, the same
    // times 2^-540 at 2^-540 (it was 0: a crossing found from an underflowing h^2).
    {
        const double ax = 0x1.0f3a152502226p+0, ay = -0x1.23e0c726fe348p-2, bx = -0x1.061d71464db78p+0,
                     by = -0x1.69882fdbc80fp-4;
        const double cx = 0x1.ffcee2f24923ep+0, cy = 0x1.4967a82a922acp-1, dx = -0x1.9a569f3a81e94p-2,
                     dy = 0x1.9d51762d6c0bp-1;
        double atOne = 0.0;
        for (int k : {0, -250, -249, 248, 249, -520, -540, -600, -1000, 600, 1000}) {
            detail::Seg A, B;
            A.a = scaledPoint(pt(ax, ay), k);
            A.b = scaledPoint(pt(bx, by), k);
            A.bulge = -0x1p-6;
            B.a = scaledPoint(pt(cx, cy), k);
            B.b = scaledPoint(pt(dx, dy), k);
            B.bulge = 0x1p-5;
            Path pa, pb;
            pa.moveTo(A.a).bulgeTo(A.b, A.bulge);
            pb.moveTo(B.a).bulgeTo(B.b, B.bulge);
            const double d = detail::distSegSeg(A, B);
            if (k == 0)
                atOne = d;
            // The public form inside the domain (to its edges 2^-250 and 2^248), refused
            // beyond; the segment distance of geom at every scale, as before.
            const bool in = expectInDomain(pa) && expectInDomain(pb);
            if (!(d == std::ldexp(atOne, k)) || distance(pa, pb) != (in ? d : HUGE_VAL) || !(d > 0.0)) {
                ++fixedBad;
                std::printf("  Q3.7 arcs at 2^%d: %.17g, expected %.17g\n", k, d, std::ldexp(atOne, k));
            }
        }
        CHECK_NEAR(atOne, 0.96250419998087833, 1e-15);
    }
    // A point far outside a small circle, at the edge of the domain: sd must not overflow.
    // Beyond the edge the point is refused.
    {
        const Path small = genCircle(pt(0, 0), 1.0);
        const double d = distance(small, pt(0x1p+250, 0.0));
        CHECK(d == 0x1p+250 - 1.0);
        CHECK(windingNumber(Paths(1, small), pt(0.5, -0x1p+250)) == 0);
        CHECK(windingNumber(Paths(1, small), pt(0.5, 0.0)) == 1);
        CHECK(distance(small, pt(0x1p+600, 0.0)) == HUGE_VAL);
        CHECK(windingNumber(Paths(1, small), pt(0x1p-600, 0x1p+251)) == 0);
    }
    // area at the edges of the domain, exact; beyond them refused (0).
    CHECK(area(genRect(0, 0, 0x1p+250, 0x1p+250)) == 0x1p+500);
    CHECK(area(reversedCopy(genRect(0, 0, 0x1p+250, 0x1p+250))) == -0x1p+500);
    CHECK(area(genRect(0, 0, 0x1p-249, 0x1p-249)) == 0x1p-498);
    CHECK(area(genRect(0, 0, 0x1p+600, 0x1p+600)) == 0.0 && area(genRect(0, 0, 0x1p-600, 0x1p-600)) == 0.0);

    std::printf("Q3.7: %ld points on integer loops over the domain (2^-260 .. 2^260) against the oracle; %ld "
                "scaled cases; %ld refused beyond the edges\n",
                oracleTotal, bitTotal, g_refused);
    GUARANTEE("Q3.7 winding/locate over the domain vs oracle mismatches", static_cast<double>(oracleBad), 0.0);
    GUARANTEE("Q3.7r outside the domain and not refused", static_cast<double>(g_refusedBad), 0.0);
    CHECK(g_refused > 0 && oracleTotal > 0 && bitTotal > 0);
    GUARANTEE("Q3.7 scale 2^k vs scale 1 bit for bit mismatches", static_cast<double>(bitBad), 0.0);
    GUARANTEE("Q3.7 fixed scale cases failing", static_cast<double>(fixedBad), 0.0);
}

// ---------------------------------------------------------------- Q3.8

// Translation (G10, G14): regions moved by 2^j (j = 12 .. 40) against the oracle
// on the same loops moved back. (x + o) - o is exact here (Sterbenz: |x| <= o / 2), so the
// oracle sees exactly the loops the library sees, at the origin, where long double resolves
// far below eps. G10 holds wherever the drawing sits.
void translationChecks(Rng& rng, long cases)
{
    Counts region, loop;
    long windBad = 0, windTotal = 0, nestBad = 0;
    const int shifts[] = {12, 17, 20, 25, 30, 40};
    for (long c = 0; c < cases; ++c) {
        const Region base = transformRegion(randomRegion(rng, rng.range(3, 40)), rng.range(0, 7), 0);
        const int j = shifts[static_cast<std::size_t>(c) % 6];
        const double ox = std::ldexp(rng.coin() ? 1.0 : -1.0, j);
        const double oy = std::ldexp(rng.coin() ? 1.0 : -1.0, j - rng.range(0, 3));
        std::vector<int> parent;
        for (const Contour& ct : base.contours())
            parent.push_back(ct.parent);
        Paths moved, back;
        for (const Path& l : base.paths()) {
            moved.push_back(shifted(l, ox, oy));
            back.push_back(shifted(moved.back(), -ox, -oy));
            bool exact = true;
            for (std::size_t i = 0; i < l.v.size(); ++i)
                exact = exact && static_cast<long double>(moved.back().v[i].p.x) - ox == back.back().v[i].p.x &&
                        static_cast<long double>(moved.back().v[i].p.y) - oy == back.back().v[i].p.y;
            CHECK_MSG(exact, "Q3.8: the translation back is not exact");
        }
        const Region rT = regionOf(moved, parent);
        const Locator locT(rT);
        const double eps = rT.tolerance();
        const Box bb = bounds(back);
        const double size = std::max(bb.xmax - bb.xmin, bb.ymax - bb.ymin);
        const double tols[3] = {eps, 4.0 * eps, 1e-6 * size};
        for (double tol : tols) {
            std::vector<Point> pts;
            for (int i = 0; i < 10; ++i)
                pts.push_back(pt(rng.uniform(bb.xmin - 0.1 * size, bb.xmax + 0.1 * size),
                                 rng.uniform(bb.ymin - 0.1 * size, bb.ymax + 0.1 * size)));
            for (int i = 0; i < 30; ++i) {
                const Path& l = back[static_cast<std::size_t>(rng.range(0, static_cast<int>(back.size()) - 1))];
                const std::size_t s = static_cast<std::size_t>(rng.range(0, static_cast<int>(refSegmentCount(l)) - 1));
                const double t = i % 8 == 0 ? 0.0 : rng.uniform(0.0, 1.0);
                const double off = (i % 2 == 0 ? 1.0 : -1.0) *
                                   (tol + static_cast<double>(rng.range(-8, 8)) * 0.25 * eps);
                pts.push_back(beside(l, s, t, i % 5 == 0 ? 0.0 : off));
            }
            for (const Point& q : pts) {
                const Point pT = pt(q.x + ox, q.y + oy);
                const Point p0 = pt(pT.x - ox, pT.y - oy);           // exact
                const Verdict v = truth(back, p0, tol, eps, true);
                ++region.cases;
                const double d = distance(rT, pT);
                GUARANTEE("Q3.8 G10 translated distance vs oracle [eps]",
                          std::fabs(static_cast<double>(d - v.distance)) / eps, 1.0 / 16.0);
                if (v.distance > static_cast<long double>(eps)) {
                    ++windTotal;
                    if (windingNumber(moved, pT) != refWinding(back, p0))
                        ++windBad;
                }
                if (v.inBand) {
                    ++region.band;
                    continue;
                }
                const Location got = locate(rT, pT, tol);
                if (got != v.want || locT.locate(pT, tol) != v.want) {
                    ++region.mismatches;
                    if (region.mismatches <= 5)
                        std::printf("  Q3.8 offset 2^%d: p (%.17g, %.17g), tol %.3g: %s, oracle %s (distance %.6Lg)\n",
                                    j, pT.x, pT.y, tol, name(got), name(v.want), v.distance);
                }
                for (std::size_t i = 0; i < moved.size(); ++i) {
                    const Verdict w = truth(Paths(1, back[i]), p0, tol, eps, false);
                    if (w.inBand)
                        continue;
                    Contour ct;
                    ct.path = moved[i];
                    ++loop.cases;
                    if (locate(ct, pT, tol) != w.want)
                        ++loop.mismatches;
                }
            }
        }
        if (!sameNesting(nest(moved, eps), nest(back, eps)))
            ++nestBad;
    }
    // Arcs over half a turn far from the origin, points 1.5 to 4 eps from the arc next to its
    // middle (a middle rounded to the coordinates put them on the wrong side), bulges up to 200.
    long apexBad = 0, apexTotal = 0;
    for (int j : {0, 20, 30, 40}) {
        const double o = std::ldexp(1.0, j);
        for (int c = 0; c < 6 * cases; ++c) {
            const double b = (rng.coin(0.8) ? rng.uniform(1.05, 20.0) : rng.uniform(20.0, 200.0)) * (rng.coin() ? 1 : -1);
            Path near0;
            Vertex v1, v2;
            v1.p = pt(rng.uniform(-1, 1), rng.uniform(-1, 1));
            v1.bulge = b;
            v2.p = pt(rng.uniform(-1, 1), rng.uniform(-1, 1));
            near0.v = {v1, v2};
            near0.closed = true;
            const Path movedArc = shifted(near0, o, o);
            const Paths backArc(1, shifted(movedArc, -o, -o));
            const double eps = epsOf(Paths(1, movedArc));
            Point centre;
            double r;
            arcCentre(backArc[0].v[0].p, backArc[0].v[1].p, b, centre, r);
            const Point mid = detail::arcApex(backArc[0].v[0].p, backArc[0].v[1].p, b);
            for (int k = 0; k < 20; ++k) {
                const double ang = std::atan2(mid.y - centre.y, mid.x - centre.x) + rng.uniform(-1e-3, 1e-3);
                const double rr = r + (rng.coin() ? 1.0 : -1.0) * eps * rng.uniform(1.5, 4.0);
                const Point q = pt(centre.x + rr * std::cos(ang) + o, centre.y + rr * std::sin(ang) + o);
                const Point q0 = pt(q.x - o, q.y - o);
                if (!(refDistance(backArc, q0) > 1.2L * eps))
                    continue;
                ++apexTotal;
                if (windingNumber(Paths(1, movedArc), q) != refWinding(backArc, q0))
                    ++apexBad;
            }
        }
    }
    std::printf("Q3.8: %ld points next to the middle of arcs over half a turn at 2^0 .. 2^40\n", apexTotal);
    GUARANTEE("Q3.8 translated arcs over half a turn, winding mismatches", static_cast<double>(apexBad), 0.0);

    // The triangle at 2^40 of the review: p is 4.88e-6 from the first edge, well outside
    // tol = 1e-6, and inside (it was OnBoundary: the distance came out as 4.77e-9).
    {
        const double o = 0x1p+40;
        const Path tri = genPolygon({pt(o, 0), pt(o + 0.0009765625, 1), pt(o - 1, 0.5)});
        Contour ct;
        ct.path = tri;
        const Point p = pt(o, 0.005);
        const long double dx = 0.0009765625L, dy = 1.0L, wy = 0.005L;
        const long double tt = (wy * dy) / (dx * dx + dy * dy);
        const long double ex = -tt * dx, ey = wy - tt * dy;
        const long double want = std::sqrt(ex * ex + ey * ey);
        const double eps = epsOf(Paths(1, tri));
        GUARANTEE("Q3.8 G10 translated distance vs oracle [eps]",
                  std::fabs(static_cast<double>(distance(tri, p) - want)) / eps, 1.0 / 16.0);
        CHECK(locate(ct, p, 1e-6) == Location::Inside);
        CHECK(Locator(Paths(1, tri)).locate(p, 1e-6) == Location::Inside);
    }
    std::printf("Q3.8: %ld translated points, %ld in the band; %ld contour cases; %ld winding numbers\n",
                region.cases, region.band, loop.cases, windTotal);
    GUARANTEE("Q3.8 translated locate(region), Locator mismatches", static_cast<double>(region.mismatches), 0.0);
    GUARANTEE("Q3.8 translated locate(contour) mismatches", static_cast<double>(loop.mismatches), 0.0);
    GUARANTEE("Q3.8 translated windingNumber mismatches", static_cast<double>(windBad), 0.0);
    GUARANTEE("Q3.8 translated nest differs from untranslated", static_cast<double>(nestBad), 0.0);
}

// ---------------------------------------------------------------- Q3.9

// nest on loops that cross themselves, on loops of no length or no area, at the ends of the
// scale and far from the origin: fixed expectations.
void nestCaseChecks()
{
    long bad = 0;
    auto expect = [&](const char* what, const Paths& loops, const std::vector<int>& parent,
                      const std::vector<int>& dup, const std::vector<bool>& crossing) {
        const Nesting n = nest(loops);
        std::vector<int> depth(parent.size(), 0);
        for (std::size_t i = 0; i < parent.size(); ++i) {
            const int at = dup[i] >= 0 ? dup[i] : static_cast<int>(i);
            for (int p = parent[static_cast<std::size_t>(at)]; p >= 0; p = parent[static_cast<std::size_t>(p)])
                ++depth[i];
        }
        if (n.parent != parent || n.duplicateOf != dup || n.crossing != crossing || n.depth != depth) {
            ++bad;
            std::printf("  Q3.9 %s:\n", what);
            for (std::size_t i = 0; i < loops.size(); ++i)
                std::printf("    loop %zu: parent %d/%d depth %d/%d duplicateOf %d/%d crossing %d/%d\n", i,
                            n.parent[i], parent[i], n.depth[i], depth[i], n.duplicateOf[i], dup[i],
                            static_cast<int>(n.crossing[i]), static_cast<int>(crossing[i]));
        }
    };
    const Path bowTie = genPolygon({pt(0, 0), pt(4, 2), pt(4, -2), pt(-4, 2), pt(-4, -2)});
    expect("a circle in a lobe of a bow-tie of area 0", {bowTie, genCircle(pt(2.5, 0), 0.5)}, {-1, 0}, {-1, -1},
           {false, false});
    expect("circles in both lobes, the bow-tie last", {genCircle(pt(-2.5, 0), 0.5), genCircle(pt(2.5, 0), 0.5), bowTie},
           {2, 2, -1}, {-1, -1, -1}, {false, false, false});
    // A loop crossing itself at the origin with lobes of area -32 and +40.5: |area| 8.5, below
    // that of the circle it holds (18.1, in the lobe of -32, whose inradius is 2.47).
    const Path lobes = genPolygon({pt(0, 0), pt(8, 4), pt(8, -4), pt(-9, 4.5), pt(-9, -4.5)});
    const Path held = genCircle(pt(5.5, 0), 2.4);
    CHECK(std::fabs(area(lobes)) < std::fabs(area(held)));
    CHECK(windingNumber(Paths(1, lobes), pt(5.5, 0)) == -1);
    expect("a circle in a lobe of a loop of smaller |area|", {lobes, held}, {-1, 0}, {-1, -1}, {false, false});
    const Path sq = genRect(0, 0, 4, 4);
    Path dot;
    dot.moveTo(pt(1, 1)).close();
    Path dot2 = dot;
    Path onEdge = genPolygon({pt(1, 0), pt(3, 0)});
    expect("a one-vertex loop inside a square", {sq, dot}, {-1, 0}, {-1, -1}, {false, false});
    expect("two one-vertex loops at one point inside a square", {sq, dot, dot2}, {-1, 0, 0}, {-1, -1, 1},
           {false, false, false});
    expect("a loop of no area along an edge of a square", {sq, onEdge}, {-1, -1}, {-1, -1}, {false, false});
    for (int k : {-600, 600, -251, 249}) {
        // Beyond the edges of the domain: the inner square under 2^-250 across, or the outer
        // one beyond 2^250. No nesting.
        const double s = std::ldexp(1.0, k);
        if (!emptyNesting(nest({genRect(0, 0, 4 * s, 4 * s), genRect(s, s, 2 * s, 2 * s)}))) {
            ++bad;
            std::printf("  Q3.9 nested squares at 2^%d not refused\n", k);
        }
    }
    for (int k : {-249, -248, 247, 248}) {
        const double s = std::ldexp(1.0, k);
        expect("nested squares at the edges of the domain",
               {genRect(0, 0, 4 * s, 4 * s), genRect(s, s, 2 * s, 2 * s)}, {-1, 0}, {-1, -1}, {false, false});
        expect("nested squares, the inner one first",
               {genRect(s, s, 2 * s, 2 * s), genRect(0, 0, 4 * s, 4 * s)}, {1, -1}, {-1, -1}, {false, false});
    }
    const double o = 0x1p+40;
    expect("nested squares at 2^40", {genRect(o, o, o + 4, o + 4), genRect(o + 1, o + 1, o + 2, o + 2)}, {-1, 0},
           {-1, -1}, {false, false});
    expect("a square, the same square traced twice, a triangle inside",
           {sq, genPolygon({pt(0, 0), pt(4, 0), pt(4, 4), pt(0, 4), pt(0, 0), pt(4, 0), pt(4, 4), pt(0, 4)}),
            genPolygon({pt(1, 1), pt(2, 1), pt(1, 2)})},
           {-1, -1, 1}, {1, -1, -1}, {false, false, false});
    GUARANTEE("Q3.9 nest fixed cases failing", static_cast<double>(bad), 0.0);
}

// ---------------------------------------------------------------- P26 cost

// nest on n concentric circles: every pair is related once each way, and each relation costs
// the segments of the two loops, so the time grows as n^2 (it grew as n^3 when every witness
// scanned the segments of all loops). Measured: the ratio of the times for 2n and n circles,
// the best of four, the two sizes timed in turn so that a change of the load of the machine
// falls on both alike; n^2 gives 4, n^3 gives 8.
void nestCost()
{
    double ms[2] = {HUGE_VAL, HUGE_VAL};
    const int sizes[2] = {400, 800};
    Paths rings[2];
    for (int s = 0; s < 2; ++s)
        rings[s] = genConcentricCircles(sizes[s], pt(0, 0), 1.0, 1.0);
    for (int rep = 0; rep < 4; ++rep) {
        for (int s = 0; s < 2; ++s) {
            const auto t0 = std::chrono::steady_clock::now();
            const Nesting n = nest(rings[s]);
            const auto t1 = std::chrono::steady_clock::now();
            ms[s] = std::min(ms[s], std::chrono::duration<double, std::milli>(t1 - t0).count());
            bool right = true;
            // genConcentricCircles makes the radii grow: loop i is inside loop i + 1.
            for (std::size_t i = 0; i + 1 < rings[s].size(); ++i)
                right = right && n.parent[i] == static_cast<int>(i) + 1;
            right = right && n.parent.back() == -1;
            CHECK_MSG(right, "P26 cost: concentric circles nested wrongly");
        }
    }
    std::printf("P26 cost: nest of %d concentric circles %.1f ms, of %d %.1f ms\n", sizes[0], ms[0], sizes[1], ms[1]);
    GUARANTEE("P26 cost nest time ratio for 2n vs n loops", ms[1] / std::max(ms[0], 1e-3), 6.0);
}

// ---------------------------------------------------------------- P22

void p22Case(const Region& base, const std::vector<Point>& pts, const std::vector<int>& expect,
             Counts& c, const char* what)
{
    // expect: 1 inside, 0 outside, -1 no fixed expectation (the oracle decides).
    for (int orient = 0; orient < 8; ++orient) {
        for (int scale : {-20, 0, 20}) {
            const Region r = transformRegion(base, orient, scale);
            const double eps = r.tolerance();
            for (std::size_t i = 0; i < pts.size(); ++i) {
                const Point q = orient8(pts[i], orient);
                const Point p = pt(std::ldexp(q.x, scale), std::ldexp(q.y, scale));
                const Verdict v = truth(r.paths(), p, eps, eps, true);
                ++c.cases;
                if (v.inBand) {
                    ++c.band;
                    continue;
                }
                const Location got = locate(r, p, eps);
                bool ok = got == v.want;
                if (expect[i] >= 0)
                    ok = ok && got == (expect[i] == 1 ? Location::Inside : Location::Outside);
                if (!ok) {
                    ++c.mismatches;
                    if (c.mismatches <= 5)
                        std::printf("  P22 %s: p (%.17g, %.17g): %s, oracle %s\n", what, p.x, p.y, name(got),
                                    name(v.want));
                }
            }
        }
    }
}

void p22()
{
    Counts c;
    // The two triangles of the probe.
    {
        const Path t = genPolygon({pt(0, 0), pt(0.9, 0), pt(0, 0.9)});
        std::vector<Point> pts = {pt(0.3, 0.3), pt(0.8, 0.8)};
        std::vector<int> expect = {1, 0};
        for (std::size_t s = 0; s < 3; ++s)
            for (double f : {0.25, 0.5, 0.75})
                for (double side : {0.3, -0.3}) {
                    pts.push_back(beside(t, s, f, side));
                    expect.push_back(-1);
                }
        p22Case(regionOf(Paths(1, t), {-1}), pts, expect, c, "triangle 0.9");
    }
    {
        const Path t = genPolygon({pt(0, 0), pt(10, 0), pt(0, 10)});
        std::vector<Point> pts;
        std::vector<int> expect;
        for (int i = 1; i <= 99; ++i)
            for (int j = 1; j <= 100; ++j) {
                pts.push_back(pt(0.1 * i, 0.1 * j));
                expect.push_back(-1);
            }
        for (std::size_t s = 0; s < 3; ++s)
            for (double f : {0.1, 0.5, 0.9})
                for (double side : {0.3, -0.3}) {
                    pts.push_back(beside(t, s, f, side));
                    expect.push_back(side > 0 ? 1 : 0);
                }
        p22Case(regionOf(Paths(1, t), {-1}), pts, expect, c, "triangle 10");
    }
    // rect(-70, 1, 0, 21) grown by 0.8: corner arcs of radius 0.8; points 0.05 either side.
    {
        const Path g = genRoundedRect(pt(-35, 11), 35.8, 10.8, 0.8);
        std::vector<Point> pts;
        std::vector<int> expect;
        const Point corners[4] = {pt(0, 21), pt(-70, 21), pt(-70, 1), pt(0, 1)};
        for (const Point& k : corners)
            for (int i = 0; i <= 199; ++i) {
                // The quarter of the corner that faces away from the rectangle.
                const double base = std::atan2(k.y - 11.0, k.x + 35.0);
                const double a = base - 0.25 * kPi + 0.5 * kPi * i / 199.0;
                const Point dir = pt(std::cos(a), std::sin(a));
                for (double off : {0.05, -0.05}) {
                    const double rr = 0.8 + off;
                    // The corner's own quarter: only directions within it are beside the arc.
                    const double ax = std::cos(a), ay = std::sin(a);
                    const bool onArc = ax * (k.x + 35.0) > 0.0 && ay * (k.y - 11.0) > 0.0;
                    if (!onArc)
                        continue;
                    pts.push_back(pt(k.x + rr * dir.x, k.y + rr * dir.y));
                    expect.push_back(off > 0 ? 0 : 1);
                }
            }
        std::printf("P22: %zu points beside the corner arcs of the grown blank\n", pts.size());
        p22Case(regionOf(Paths(1, g), {-1}), pts, expect, c, "grown blank");
    }
    std::printf("P22: %ld cases, %ld in the band of G10\n", c.cases, c.band);
    GUARANTEE("P22 locate at sub-unit distances mismatches", static_cast<double>(c.mismatches), 0.0);
}

// ---------------------------------------------------------------- Q3.10

Path twoVertex(Point a, double bulge, Point b)
{
    Path p;
    Vertex v;
    v.p = a;
    v.bulge = bulge;
    p.v.push_back(v);
    v.p = b;
    v.bulge = 0.0;
    p.v.push_back(v);
    return p;
}

Path movedBy(const Path& path, Point o)
{
    Path m = path;
    for (Vertex& v : m.v)
        v.p = pt(v.p.x + o.x, v.p.y + o.y);
    return m;
}

// A random open path of 2 to 4 vertices with coordinates on the grid 2^-16 within [-8, 8]:
// moved by an offset up to 2^36 every coordinate stays a double, so the move is exact.
Path dyadicPath(Rng& rng)
{
    Path p;
    const int n = rng.range(2, 4);
    for (int i = 0; i < n; ++i) {
        Vertex v;
        v.p = pt(std::ldexp(rng.range(-(1 << 19), 1 << 19), -16), std::ldexp(rng.range(-(1 << 19), 1 << 19), -16));
        const int kind = rng.range(0, 3);
        v.bulge = kind == 0 ? 0.0 : (kind == 1 ? rng.uniform(-1.0, 1.0) : rng.uniform(-3.0, 3.0));
        p.v.push_back(v);
    }
    p.v.back().bulge = 0.0;
    return p;
}

// The review of the queries: distance(Path, Path) in the frame of the work, sizes
// beyond the doubles in point distances, nearest and winding numbers,
// and the floor of the tolerance of nest.
void reviewChecks(Rng& rng, long cases)
{
    // Q3.10a: the gap is the same wherever the pair sits, bit for bit, when the move is exact.
    long moved = 0, movedBad = 0;
    double fixedWorst = 0.0;
    {
        const Path A = twoVertex(pt(-1, 0), 0.5, pt(1, 0));
        const Path lineB = twoVertex(pt(-3, -1.3125), 0.0, pt(3, -1.125));
        const Path arcB = twoVertex(pt(-1, -1.1875), -0.375, pt(1.125, -1.25));
        const Path arcC = twoVertex(pt(-1, -1.1875), 0.375, pt(1.125, -1.25));
        for (const Path* B : {&lineB, &arcB, &arcC}) {
            const double atZero = distance(A, *B);
            for (int k : {20, 30, 40, 44}) {
                const Point o = pt(std::ldexp(1.0, k), -std::ldexp(1.0, k - 3));
                const Path a = movedBy(A, o), b = movedBy(*B, o);
                const double eps = tolerance(bounds(Paths{a, b}));
                const double got = distance(a, b);
                fixedWorst = std::max(fixedWorst, std::fabs(got - atZero) / eps);
                ++moved;
                if (got != atZero || Locator(Paths(1, b)).distance(a) != atZero) {
                    ++movedBad;
                    std::printf("  Q3.10a fixed pair at 2^%d: %.17g, at the origin %.17g\n", k, got, atZero);
                }
            }
        }
    }
    for (long c = 0; c < cases; ++c) {
        const Path A = dyadicPath(rng), B = dyadicPath(rng);
        const double atZero = distance(A, B);
        const int k = rng.range(12, 36);
        const Point o = pt((rng.coin() ? 1.0 : -1.0) * std::ldexp(rng.uniform(1.0, 2.0), k),
                           (rng.coin() ? 1.0 : -1.0) * std::ldexp(rng.uniform(1.0, 2.0), k));
        const Point og = pt(std::ldexp(std::floor(std::ldexp(o.x, -k + 16)), k - 16),
                            std::ldexp(std::floor(std::ldexp(o.y, -k + 16)), k - 16));
        const Path a = movedBy(A, og), b = movedBy(B, og);
        ++moved;
        if (distance(a, b) != atZero || distance(b, a) != distance(B, A)) {
            ++movedBad;
            if (movedBad <= 5)
                std::printf("  Q3.10a case %ld at 2^%d: %.17g, at the origin %.17g\n", c, k, distance(a, b), atZero);
        }
    }
    std::printf("Q3.10a: %ld moved pairs\n", moved);
    GUARANTEE("Q3.10a review pairs at 2^20 .. 2^44 vs the origin [eps]", fixedWorst, 0.0);
    GUARANTEE("Q3.10a distance(Path, Path) moved vs at the origin, bit for bit mismatches",
              static_cast<double>(movedBad), 0.0);

    // Q3.10b: a square from -1.5 2^248 to 1.5 2^248: every chord reaches 1.5 2^249, the half
    // diagonal 1.06 2^249, at the edge of the domain. (The same square at 1.5e308, whose chords
    // are beyond the doubles, is outside the domain and refused: below.)
    {
        const double H = 1.5 * 0x1p+248;
        const Path sq = genPolygon({pt(-H, -H), pt(H, -H), pt(H, H), pt(-H, H)});
        const Nearest n = nearest(sq, pt(0, 0));
        const Nearest viaLocator = Locator(Paths(1, sq)).nearest(pt(0, 0));
        long bad = 0;
        bad += distance(sq, pt(0, 0)) == H ? 0 : 1;
        bad += n.seg == 0 && n.path == 0 && n.distance == H && n.point.x == 0.0 && n.point.y == -H ? 0 : 1;
        bad += viaLocator.seg == n.seg && viaLocator.distance == n.distance ? 0 : 1;
        bad += distance(sq, pt(H, 0)) == 0.0 ? 0 : 1;
        bad += distance(sq, pt(0.5 * H, 0.25 * H)) == 0.5 * H ? 0 : 1;
        bad += windingNumber(Paths(1, sq), pt(0, 0)) == 1 ? 0 : 1;
        const Path inner = genPolygon({pt(-1, -1), pt(1, -1), pt(1, 1), pt(-1, 1)});
        bad += distance(sq, inner) == H - 1.0 ? 0 : 1;
        // An arc whose chord is beyond the doubles: a half circle of radius 1.5e308 below it.
        Path half = twoVertex(pt(-H, 0), 1.0, pt(H, 0));
        half.closed = true;
        bad += windingNumber(Paths(1, half), pt(0, -0.5 * H)) == 1 ? 0 : 1;
        bad += windingNumber(Paths(1, half), pt(0, 0.5 * H)) == 0 ? 0 : 1;
        bad += std::fabs(distance(half, pt(0, -0.5 * H)) - 0.5 * H) <= 1e-15 * H ? 0 : 1;
        if (bad != 0)
            std::printf("  Q3.10b: distance %.6g, nearest seg %d distance %.6g\n", distance(sq, pt(0, 0)), n.seg,
                        n.distance);
        GUARANTEE("Q3.10b chords at the edge of the domain, cases failing", static_cast<double>(bad), 0.0);
    }
    {
        const double H = 1.5e308;
        const Path sq = genPolygon({pt(-H, -H), pt(H, -H), pt(H, H), pt(-H, H)});
        long bad = 0;
        bad += noNearest(nearest(sq, pt(0, 0))) && noNearest(Locator(Paths(1, sq)).nearest(pt(0, 0))) ? 0 : 1;
        bad += distance(sq, pt(0, 0)) == HUGE_VAL && windingNumber(Paths(1, sq), pt(0, 0)) == 0 ? 0 : 1;
        GUARANTEE("Q3.10b chords beyond the doubles not refused", static_cast<double>(bad), 0.0);
    }

    // Q3.10c: an arc whose radius is beyond the doubles (chord 1e12, bulge 1e297 and more):
    // the point 1e3 below the middle of the chord is inside the near full circle below it, and
    // nearest to the closing chord (segment 1). The arc itself, near the line of its chord
    // outside the chord, is nearest to that point at its ends, and 1e3 from (-1e3, -1e3).
    {
        long bad = 0, refusedBad = 0;
        // The arc reaches about 1e12 B / 2 below its chord: inside the domain up to B of about
        // 2^210 (2^249 for 4e62), refused above (the cases that were beyond the doubles).
        for (double B : {1e290, 1e296, 1e297, 1e300, 1e308, 1e64}) {
            const Path arcOnly = twoVertex(pt(0, 0), B, pt(1e12, 0));
            Path closed = arcOnly;
            closed.closed = true;
            if (!expectInDomain(closed) && !expectInDomain(arcOnly)) {
                const Point in = pt(5e11, -1e3);
                if (windingNumber(Paths(1, closed), in) != 0 || distance(closed, in) != HUGE_VAL ||
                    !noNearest(Locator(Paths(1, closed)).nearest(in)) || distance(arcOnly, in) != HUGE_VAL)
                    ++refusedBad;
                continue;
            }
            CHECK(false);                                // every bulge of this list is outside
        }
        GUARANTEE("Q3.10c radius beyond the doubles not refused", static_cast<double>(refusedBad), 0.0);
        for (double B : {1e40, 1e50, 1e58, 4e62}) {
            const Path arcOnly = twoVertex(pt(0, 0), B, pt(1e12, 0));
            Path loop = arcOnly;
            loop.closed = true;
            const Point in = pt(5e11, -1e3), out = pt(5e11, 1e3);
            const Locator loc(Paths(1, loop));
            Contour c;
            c.path = loop;
            std::vector<detail::QuerySeg> segs;
            detail::collectSegments(loop, 0, segs);
            bool finiteBoxes = true;
            for (const detail::QuerySeg& s : segs) {
                const Box b = detail::queryBox(s);
                finiteBoxes = finiteBoxes && std::isfinite(b.xmin) && std::isfinite(b.xmax) &&
                              std::isfinite(b.ymin) && std::isfinite(b.ymax);
            }
            const bool ok = windingNumber(Paths(1, loop), in) == 1 && windingNumber(Paths(1, loop), out) == 0 &&
                            locate(c, in, 1.0) == Location::Inside && locate(c, out, 1.0) == Location::Outside &&
                            loc.locate(in, 1.0) == Location::Inside && loc.locate(out, 1.0) == Location::Outside &&
                            distance(loop, in) == 1e3 && nearest(loop, in).seg == 1 &&
                            loc.nearest(in).seg == 1 && loc.nearest(in).distance == 1e3 &&
                            std::fabs(distance(arcOnly, in) - std::hypot(5e11, 1e3)) <= 1e-3 &&
                            std::fabs(distance(arcOnly, pt(-1e3, -1e3)) - 1e3) <= 1e-6 &&
                            finiteBoxes;
            // Next to the ends, where the arc runs along the line of its chord: below it is
            // inside the circle, above it outside; 1e3 from the arc.
            bool ends = true;
            for (double x : {-1e3, 1e12 + 1e3}) {
                const Point below = pt(x, -1e3), above = pt(x, 1e3);
                ends = ends && windingNumber(Paths(1, loop), below) == 1 && windingNumber(Paths(1, loop), above) == 0 &&
                       loc.locate(below, 1.0) == Location::Inside && loc.locate(above, 1.0) == Location::Outside &&
                       std::fabs(distance(arcOnly, below) - 1e3) <= 1e-6 &&
                       std::fabs(distance(arcOnly, above) - 1e3) <= 1e-6;
            }
            if (!ok || !ends) {
                ++bad;
                std::printf("  Q3.10c bulge %g: winding in %d out %d, distance %.17g, boxes finite %d\n", B,
                            windingNumber(Paths(1, loop), in), windingNumber(Paths(1, loop), out),
                            distance(loop, in), static_cast<int>(finiteBoxes));
            }
        }
        GUARANTEE("Q3.10c radius at the edge of the domain, cases failing", static_cast<double>(bad), 0.0);
    }

    // Q3.10d: nest raises a tolerance under the floor to it. A circle and the same
    // circle split into arcs are duplicates at every tol from 0 to the floor and below it.
    {
        long bad = 0;
        const Path c = circle(pt(0, 0), 1.0);
        for (double maxSweep : {0.3, 0.1, 0.01}) {
            const Path s = splitArcs(c, maxSweep);
            const Nesting atFloor = nest({c, s}, minTolerance(bounds(c)));
            // A tol under 2^-250 (or negative, or not finite) is outside the domain and refused.
            // From 2^-250 up to the floor it is raised to the floor.
            for (double tol : {1e-300, 4.9e-324, -1e-12, HUGE_VAL, std::nan("")}) {
                if (!emptyNesting(nest({c, s}, tol))) {
                    ++bad;
                    std::printf("  Q3.10d tol %g outside the domain not refused\n", tol);
                }
            }
            for (double tol : {0.0, 1e-12, 1e-15, 1e-17, 0x1p-250}) {
                const Nesting n = nest({c, s}, tol);
                const bool ok = n.duplicateOf[1] == 0 && !n.crossing[0] && !n.crossing[1] &&
                                (tol == 0.0 || sameNesting(n, atFloor));
                if (!ok) {
                    ++bad;
                    std::printf("  Q3.10d split %.2f tol %g: duplicateOf %d crossing %d %d\n", maxSweep, tol,
                                n.duplicateOf[1], static_cast<int>(n.crossing[0]), static_cast<int>(n.crossing[1]));
                }
            }
        }
        GUARANTEE("Q3.10d nest under the floor of the tolerance, cases failing", static_cast<double>(bad), 0.0);
    }
}

} // namespace

// ---------------------------------------------------------------- Q3.11

// The review of the queries, second round.
//
// (a) Two flat arcs of radius 2^(k - 1) over a chord of 2 (bulge 2^-k, sagitta exactly 2^-k),
//     the second the point reflection of the first through a point on their axis: they bulge
//     towards each other and their exact gap is the distance g of their middles, an
//     interior pair on the line of the centres. g < 0 makes them cross: gap 0. In 8
//     orientations, scaled by 2^q and moved by up to 2^20 (all exact). Through the centres a
//     radius of 2^40 at a gap of 2^-20 came out as crossing (0), and every gap was off by
//     up to the last place of the radius.
// (b) distance(A, B) and distance(B, A), and both Locator forms, bit for bit.
// (c) nest on many identical loops: the relation of two loops of one geometry is found once.
void flatArcChecks(Rng& rng, long cases)
{
    long total = 0, crossingTotal = 0, crossingBad = 0;
    double worst = 0.0;
    for (long c = 0; c < cases; ++c) {
        const int k = rng.range(4, 120);
        const double bulge = std::ldexp(rng.coin() ? 1.0 : -1.0, -k);
        const Path a = twoVertex(pt(-1, 0), bulge, pt(1, 0));
        const Point apex = detail::arcApex(pt(-1, 0), pt(1, 0), bulge);       // (0, -+2^-k), exact
        const double side = apex.y > 0.0 ? 1.0 : -1.0;
        const bool cross = rng.coin(0.2);
        // g a multiple of 2^-(k + 8), so that 2 apex.y + g is a double.
        const double g = cross ? -std::ldexp(static_cast<double>(rng.range(1, 255)), -(k + 8))
                               : std::ldexp(static_cast<double>(rng.range(1, 1 << 20)), -rng.range(k + 8, k + 28));
        const double cy = apex.y + side * 0.5 * g;          // the centre of the reflection
        Path b = twoVertex(pt(1, 2 * cy), bulge, pt(-1, 2 * cy));
        const int orient = rng.range(0, 7), q = rng.range(-30, 30);
        // A move by whole multiples of 2^q up to 2^m, with m small enough that the ends of
        // the second arc (bits down to 2^-(k + 28)) keep every bit.
        const int m = std::max(0, std::min(20, 50 - (k + 28)));
        const Point off = pt(std::ldexp(static_cast<double>(rng.range(-(1 << m), 1 << m)), q),
                             std::ldexp(static_cast<double>(rng.range(-(1 << m), 1 << m)), q));
        const Path sa = scalePow2(orient8(a, orient), q), sb = scalePow2(orient8(b, orient), q);
        const Path pa = movedBy(sa, off);
        const Path pb = movedBy(sb, off);
        bool exact = true;
        for (std::size_t i = 0; i < 2; ++i)
            exact = exact && pa.v[i].p.x - off.x == sa.v[i].p.x && pa.v[i].p.y - off.y == sa.v[i].p.y &&
                    pb.v[i].p.x - off.x == sb.v[i].p.x && pb.v[i].p.y - off.y == sb.v[i].p.y;
        if (!exact)
            continue;                                       // the move was not exact
        const double want = cross ? 0.0 : std::ldexp(g, q);
        const double d = distance(pa, pb);
        const double eps = epsOf(Paths{pa, pb});
        ++total;
        if (cross) {
            ++crossingTotal;
            if (d != 0.0)
                ++crossingBad;
        } else {
            worst = std::max(worst, std::fabs(d - want) / eps);
            GUARANTEE("Q3.11a flat arc gap vs exact, relative", std::fabs(d - want) / want, 1e-12);
        }
        const Locator la(Paths{pa});
        GUARANTEE("Q3.11a Locator::distance vs distance, mismatches", la.distance(pb) == d ? 0.0 : 1.0, 0.0);
    }
    std::printf("Q3.11a: %ld flat arc pairs (%ld crossing), worst %.3g eps from the exact gap\n", total, crossingTotal,
                worst);
    GUARANTEE("Q3.11a flat arc gap vs exact [eps]", worst, 1.0 / 16.0);
    GUARANTEE("Q3.11a crossing flat arcs with a gap other than 0", static_cast<double>(crossingBad), 0.0);
    {
        // The reported pair: radius 2^40, gap 2^-20 at size 2.
        const Path a = twoVertex(pt(-1, 0), std::ldexp(1.0, -41), pt(1, 0));
        const Point apex = detail::arcApex(pt(-1, 0), pt(1, 0), std::ldexp(1.0, -41));
        const double side = apex.y > 0.0 ? 1.0 : -1.0;
        const double cy = apex.y + side * std::ldexp(1.0, -21);
        const Path b = twoVertex(pt(1, 2 * cy), std::ldexp(1.0, -41), pt(-1, 2 * cy));
        CHECK(distance(a, b) == std::ldexp(1.0, -20) && distance(b, a) == std::ldexp(1.0, -20));
    }

    // (b) Symmetry, on random pairs of open paths with arcs.
    long asym = 0, locAsym = 0, pairs = 0;
    for (long c = 0; c < cases; ++c) {
        Box box;
        box.xmin = box.ymin = -10;
        box.xmax = box.ymax = 10;
        const Path a = randomOpenPath(rng, rng.range(1, 12), box, 0.5, 2.0);
        Box other = box;
        const double shift = rng.uniform(0.0, 25.0);
        other.xmin += shift;
        other.xmax += shift;
        const Path b = rng.coin(0.3) ? randomCrossingLoop(rng, rng.range(2, 12), other, 0.5)
                                     : randomOpenPath(rng, rng.range(1, 12), other, 0.5, 2.0);
        const Point off = pt(rng.uniform(-1e6, 1e6), rng.uniform(-1e6, 1e6));
        const Path ma = movedBy(a, off), mb = movedBy(b, off);
        ++pairs;
        const double ab = distance(ma, mb), ba = distance(mb, ma);
        if (ab != ba)
            ++asym;
        if (Locator(Paths{ma}).distance(mb) != ab || Locator(Paths{mb}).distance(ma) != ab)
            ++locAsym;
        // Segment by segment as well.
        for (std::size_t i = 0; i < refSegmentCount(ma); ++i)
            for (std::size_t j = 0; j < refSegmentCount(mb); ++j) {
                const detail::Seg s = detail::segOf(ma, i), t = detail::segOf(mb, j);
                if (detail::distSegSeg(s, t) != detail::distSegSeg(t, s))
                    ++asym;
            }
    }
    std::printf("Q3.11b: %ld pairs\n", pairs);
    GUARANTEE("Q3.11b distance(A, B) != distance(B, A), bit for bit", static_cast<double>(asym), 0.0);
    GUARANTEE("Q3.11b Locator::distance either way != distance", static_cast<double>(locAsym), 0.0);

    // (c) nest of n identical circles in a square, with one circle split into four arcs (a
    // duplicate by the relation, not bit for bit) and one smaller circle inside them.
    double ms[2] = {HUGE_VAL, HUGE_VAL};
    const int counts[2] = {100, 1000};
    for (int rep = 0; rep < 7; ++rep) {
        for (int s = 0; s < 2; ++s) {
            Paths loops;
            loops.push_back(genRect(-10, -10, 10, 10));
            for (int i = 0; i < counts[s]; ++i)
                loops.push_back(genCircle(pt(0, 0), 3.0));
            loops.push_back(splitArcs(genCircle(pt(0, 0), 3.0), 1.6));
            loops.push_back(genCircle(pt(0, 0), 1.0));
            const auto t0 = std::chrono::steady_clock::now();
            const Nesting n = nest(loops);
            const auto t1 = std::chrono::steady_clock::now();
            ms[s] = std::min(ms[s], std::chrono::duration<double, std::milli>(t1 - t0).count());
            // One loop of radius 3 is the first in the order (by |area|, then index: the split
            // circle's area may round above the others'); every other one is its duplicate.
            const std::size_t last = loops.size() - 1;
            int first = -1, firsts = 0;
            for (std::size_t i = 1; i < last; ++i)
                if (n.duplicateOf[i] < 0) {
                    first = static_cast<int>(i);
                    ++firsts;
                }
            bool right = firsts == 1 && n.parent[0] == -1 && n.duplicateOf[0] == -1;
            const double a1 = std::fabs(area(loops[1])), aSplit = std::fabs(area(loops[last - 1]));
            right = right && first == (aSplit > a1 ? static_cast<int>(last) - 1 : 1);
            for (std::size_t i = 1; i < last; ++i)
                right = right && (static_cast<int>(i) == first || n.duplicateOf[i] == first) && n.parent[i] == 0 &&
                        n.depth[i] == 1 && !n.crossing[i];
            right = right && n.parent[last] == first && n.depth[last] == 2 && n.duplicateOf[last] == -1;
            CHECK_MSG(right, "Q3.11c identical circles nested wrongly");
        }
    }
    std::printf("Q3.11c: nest of %d identical circles %.1f ms, of %d %.1f ms\n", counts[0], ms[0], counts[1], ms[1]);
    // Every relation is found once per pair of geometries, so the time grows with the number of
    // geometries, not once per pair: relating every pair gave a ratio of 100. What is left of n^2
    // is the visit of the pairs (a lookup each), about 20 here; 40 keeps a margin for load.
    GUARANTEE("Q3.11c nest time ratio for 10n vs n identical loops", ms[1] / std::max(ms[0], 1e-3), 40.0);
    // The cache of Q3.11c holds the pairs of the group of 1,000 with the square, the split
    // circle and the small one: at most 3 at once.
    {
        Paths loops;
        loops.push_back(genRect(-10, -10, 10, 10));
        for (int i = 0; i < 1000; ++i)
            loops.push_back(genCircle(pt(0, 0), 3.0));
        loops.push_back(splitArcs(genCircle(pt(0, 0), 3.0), 1.6));
        loops.push_back(genCircle(pt(0, 0), 1.0));
        (void)nest(loops);
        std::printf("Q3.11d: the cache of nest of Q3.11c held at most %zu pairs of groups\n", detail::nestCachePeak());
        GUARANTEE("Q3.11d cache of Q3.11c [pairs of groups]", static_cast<double>(detail::nestCachePeak()), 3.0);
    }

    // (d) The cache of nest. n distinct concentric circles: every pair is related, no
    // loop has a duplicate, and nothing is kept (a cache of every pair would hold n (n - 1) / 2,
    // and was slower than none). n/2 circles, each given twice: each pair of groups is kept
    // only while its four pairs of loops are visited, at most n/2 - 1 at once (it held all
    // (n/2)(n/2 - 1)/2 to the end). The nesting is a chain in both, duplicates beside their
    // first.
    for (int n : {400, 1000}) {
        Paths loops;
        for (int i = 0; i < n; ++i)
            loops.push_back(genCircle(pt(0, 0), 1.0 + 0.01 * i));
        const Nesting a = nest(loops);
        const std::size_t peakDistinct = detail::nestCachePeak();
        bool right = true;
        for (int i = 0; i < n; ++i) {
            const std::size_t u = static_cast<std::size_t>(i);
            right = right && a.duplicateOf[u] == -1 && !a.crossing[u] &&
                    a.parent[u] == (i == n - 1 ? -1 : i + 1) && a.depth[u] == n - 1 - i;
        }
        CHECK_MSG(right, "Q3.11d concentric circles nested wrongly");
        Paths twice;
        for (int i = 0; i < n / 2; ++i) {
            twice.push_back(genCircle(pt(0, 0), 1.0 + 0.01 * i));
            twice.push_back(genCircle(pt(0, 0), 1.0 + 0.01 * i));
        }
        const Nesting b = nest(twice);
        const std::size_t peakTwice = detail::nestCachePeak();
        right = true;
        const int m = n / 2;
        for (int i = 0; i < m; ++i) {
            const std::size_t first = static_cast<std::size_t>(2 * i), second = first + 1;
            const int parent = i == m - 1 ? -1 : 2 * (i + 1);
            right = right && b.duplicateOf[first] == -1 && b.duplicateOf[second] == 2 * i &&
                    b.parent[first] == parent && b.parent[second] == parent &&
                    b.depth[first] == m - 1 - i && b.depth[second] == m - 1 - i;
        }
        CHECK_MSG(right, "Q3.11d duplicated concentric circles nested wrongly");
        std::printf("Q3.11d: %d concentric circles: the cache held at most %zu pairs of groups (every pair: %d); %d circles "
                    "given twice: %zu (every pair: %d)\n",
                    n, peakDistinct, n * (n - 1) / 2, m, peakTwice, m * (m - 1) / 2);
        GUARANTEE("Q3.11d cache, distinct loops [pairs of groups]", static_cast<double>(peakDistinct), 0.0);
        GUARANTEE("Q3.11d cache, loops given twice [pairs of groups / (n/2 - 1)]",
                  static_cast<double>(peakTwice) / static_cast<double>(m - 1), 1.0);
    }
}

void p26(Rng& rng, long cases);

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 22, 1);
    Rng rng(args.seed);
    const long n = std::max(1L, args.count);
    windingChecks(rng, 400 * n);
    locateChecks(rng, 60 * n);
    nearestChecks(rng, 60 * n);
    locatorChecks(rng, 60 * n);
    pathDistanceChecks(rng, 400 * n);
    scaleChecks(rng, 40 * n);
    translationChecks(rng, 36 * n);
    nestCaseChecks();
    p22();
    p26(rng, 250 * n);
    nestCost();
    reviewChecks(rng, 400 * n);
    flatArcChecks(rng, 400 * n);
    return finish();
}

// ---------------------------------------------------------------- P26

namespace {

// The nesting by brute force: for each ordered pair, points of loop i farther than tol from
// loop j (oracle distance) and their oracle winding numbers about j. Each segment of i is
// sampled at 32 points and every interval between two samples is refined until it is proven
// to stay farther than tol from j, or proven to stay within tol of it: the distance to j is
// 1-Lipschitz along i, so on an interval of arc length L between samples at distances d1, d2
// it lies between (d1 + d2 - L) / 2 and (d1 + d2 + L) / 2. An interval that stays farther than
// tol cannot cross j and is on the side of its samples; one that stays within tol has no
// witness. Refinement stops at a length of 2^-12 of the size of the two loops, so the oracle
// sees every excursion of i to either side of j that is longer than that (the generators below
// make none shorter), and costs a bounded number of samples on coinciding loops.
struct Relation {
    bool in = false, out = false;
};

struct Sample {
    double      t;
    Point       q;
    long double d;
};

void classify(const Path& j, const Sample& s, double tol, Relation& r)
{
    if (!(s.d > static_cast<long double>(tol)))
        return;
    if (refWinding(j, s.q) != 0)
        r.in = true;
    else
        r.out = true;
}

void refine(const Path& i, std::size_t seg, double length, const Path& j, const Sample& a,
            const Sample& b, double tol, double resolution, Relation& r, int depth)
{
    const long double L = static_cast<long double>(length) * (b.t - a.t);
    if ((a.d + b.d - L) / 2 > static_cast<long double>(tol))
        return;                                   // stays clear of j: the samples decide
    if ((a.d + b.d + L) / 2 <= static_cast<long double>(tol))
        return;                                   // stays within tol of j: no witness
    if (L < static_cast<long double>(resolution) || depth > 60)
        return;
    Sample m;
    m.t = 0.5 * (a.t + b.t);
    m.q = refPointOn(i, seg, m.t);
    m.d = refDistance(j, m.q);
    classify(j, m, tol, r);
    refine(i, seg, length, j, a, m, tol, resolution, r, depth + 1);
    refine(i, seg, length, j, m, b, tol, resolution, r, depth + 1);
}

Relation relate(const Path& i, const Path& j, double tol)
{
    Relation r;
    const Box bb = bounds(Paths{i, j});
    const double resolution = std::ldexp(std::max(bb.xmax - bb.xmin, bb.ymax - bb.ymin), -12);
    const std::size_t n = refSegmentCount(i);
    for (std::size_t s = 0; s < n; ++s) {
        Path one;
        Vertex va, vb;
        va.p = i.v[s].p;
        va.bulge = i.v[s].bulge;
        vb.p = i.v[(s + 1) % i.v.size()].p;
        one.v = {va, vb};
        const double length = static_cast<double>(refLength(one));
        const int k = 32;
        Sample prev;
        for (int m = 0; m <= k; ++m) {
            Sample cur;
            cur.t = static_cast<double>(m) / k;
            cur.q = refPointOn(i, s, cur.t);
            cur.d = refDistance(j, cur.q);
            classify(j, cur, tol, r);
            if (m > 0)
                refine(i, s, length, j, prev, cur, tol, resolution, r, 0);
            prev = cur;
        }
    }
    return r;
}

// The nesting from the relations of the oracle: every ordered pair is
// related, both ways. orderBy are the loops at scale 1 (the loops are orderBy scaled by a
// power of two), whose |area| by area() (stage 1, verified against the oracle) gives the order
// of the library, so that equal loops tie exactly and are taken by index.
Nesting bruteNest(const Paths& loops, double tol, const Paths& orderBy)
{
    const std::size_t n = loops.size();
    std::vector<double> a(n);
    std::vector<int> order(n);
    for (std::size_t i = 0; i < n; ++i) {
        a[i] = std::fabs(area(orderBy[i]));
        order[i] = static_cast<int>(i);
    }
    std::stable_sort(order.begin(), order.end(), [&](int x, int y) { return a[static_cast<std::size_t>(x)] > a[static_cast<std::size_t>(y)]; });
    Nesting out;
    out.parent.assign(n, -1);
    out.depth.assign(n, 0);
    out.duplicateOf.assign(n, -1);
    out.crossing.assign(n, false);
    std::vector<std::vector<int>> inside(n);
    for (std::size_t oi = 0; oi < n; ++oi) {
        const std::size_t i = static_cast<std::size_t>(order[oi]);
        for (std::size_t oj = oi + 1; oj < n; ++oj) {
            const std::size_t j = static_cast<std::size_t>(order[oj]);
            const Relation ij = relate(loops[i], loops[j], tol);
            const Relation ji = relate(loops[j], loops[i], tol);
            if ((ij.in && ij.out) || (ji.in && ji.out))
                out.crossing[i] = out.crossing[j] = true;
            if (!ij.in && !ij.out && !ji.in && !ji.out) {
                if (out.duplicateOf[j] < 0)
                    out.duplicateOf[j] = static_cast<int>(i);
                continue;
            }
            if (ji.in && !ji.out)
                inside[j].push_back(static_cast<int>(i));
            else if (ij.in && !ij.out)
                inside[i].push_back(static_cast<int>(j));
        }
    }
    // The parent: the container (not a duplicate) taken last before the loop, loops taken by
    // the number of their containers, then by the order.
    std::vector<int> count(n, 0);
    for (std::size_t i = 0; i < n; ++i)
        for (int j : inside[i])
            if (out.duplicateOf[static_cast<std::size_t>(j)] < 0)
                ++count[i];
    std::vector<int> taken(n);
    for (std::size_t i = 0; i < n; ++i) {
        int before = 0;
        for (std::size_t j = 0; j < n; ++j) {
            const bool earlier = count[j] < count[i] ||
                                 (count[j] == count[i] &&
                                  std::find(order.begin(), order.end(), static_cast<int>(j)) <
                                      std::find(order.begin(), order.end(), static_cast<int>(i)));
            before += earlier ? 1 : 0;
        }
        taken[i] = before;
    }
    std::vector<int> byTaken(n);
    for (std::size_t i = 0; i < n; ++i)
        byTaken[static_cast<std::size_t>(taken[i])] = static_cast<int>(i);
    for (int i : byTaken) {
        const std::size_t ui = static_cast<std::size_t>(i);
        if (out.duplicateOf[ui] >= 0)
            continue;
        int parent = -1;
        for (int j : inside[ui]) {
            const std::size_t uj = static_cast<std::size_t>(j);
            if (out.duplicateOf[uj] >= 0 || taken[uj] > taken[ui])
                continue;
            if (parent < 0 || taken[uj] > taken[static_cast<std::size_t>(parent)])
                parent = j;
        }
        out.parent[ui] = parent;
        out.depth[ui] = parent < 0 ? 0 : out.depth[static_cast<std::size_t>(parent)] + 1;
    }
    for (int i : order) {
        const std::size_t ui = static_cast<std::size_t>(i);
        if (out.duplicateOf[ui] < 0)
            continue;
        const std::size_t d = static_cast<std::size_t>(out.duplicateOf[ui]);
        out.parent[ui] = out.parent[d];
        out.depth[ui] = out.depth[d];
    }
    return out;
}

Paths nestCase(Rng& rng, int kind)
{
    Paths loops;
    switch (kind) {
    case 0: {   // nested and disjoint circles and star loops, any orientation
        const int m = rng.range(2, 7);
        for (int i = 0; i < m; ++i) {
            const Point c = pt(rng.uniform(-20, 20), rng.uniform(-20, 20));
            Path l = rng.coin() ? genCircle(c, rng.uniform(1.0, 15.0))
                                : randomStarLoop(rng, rng.range(3, 12), c, rng.uniform(1, 4), rng.uniform(4, 12), 0.4);
            loops.push_back(rng.coin() ? l : reversedCopy(l));
        }
        break;
    }
    case 1: {   // touching: kissing circles, a hole touching its rim, squares sharing edges
        const Paths k = genKissingCircles(pt(0, 0), rng.uniform(1, 5), rng.uniform(1, 5));
        loops.insert(loops.end(), k.begin(), k.end());
        const Paths h = genPlateWithTouchingHole(20.0, rng.uniform(2, 15));
        loops.insert(loops.end(), h.begin(), h.end());
        const Paths s = genTouchingSquares(3.0, rng.uniform(0.0, 3.0));
        for (const Path& q : s)
            loops.push_back(shifted(q, 30.0, 0.0));
        loops.push_back(genCircle(pt(20.0 - 1.0, 0.0), 1.0));      // inside the plate, touching it
        break;
    }
    case 2: {   // coinciding: the same loop, reversed, started elsewhere
        Path l = randomStarLoop(rng, rng.range(3, 15), pt(0, 0), 3.0, 9.0, 0.5);
        loops.push_back(l);
        loops.push_back(reversedCopy(l));
        loops.push_back(rotatedStart(l, static_cast<std::size_t>(rng.range(0, static_cast<int>(l.v.size()) - 1))));
        loops.push_back(genCircle(pt(0, 0), 1.0));
        loops.push_back(genCircle(pt(0, 0), 20.0));
        break;
    }
    case 4: {   // loops that cross themselves, loops of no length or no area
        const double a = rng.uniform(3.0, 5.0), h = rng.uniform(1.5, 2.5), b = a * rng.uniform(0.9, 1.3);
        const Path bow = genPolygon({pt(0, 0), pt(a, h), pt(a, -h), pt(-b, h * b / a), pt(-b, -h * b / a)});
        loops.push_back(rng.coin() ? bow : reversedCopy(bow));
        loops.push_back(genCircle(pt(0.62 * a, 0), 0.25 * h));             // in the right lobe
        if (rng.coin())
            loops.push_back(genCircle(pt(-0.62 * b, 0), 0.25 * h * b / a)); // in the left lobe
        Path dot;
        dot.moveTo(pt(0.7 * a, rng.uniform(-0.1, 0.1) * h)).close();
        loops.push_back(dot);                                             // a point in a lobe
        if (rng.coin())
            loops.push_back(dot);                                         // and its duplicate
        Path onEdge = genPolygon({pt(a, -0.5 * h), pt(a, 0.5 * h)});      // along an edge, no area
        loops.push_back(onEdge);
        Path far;
        far.moveTo(pt(3.0 * a, 0)).close();                               // a point outside all
        loops.push_back(far);
        loops.push_back(genRect(-2.0 * b, -2.0 * h, 2.0 * a, 2.0 * h));   // around everything
        break;
    }
    default: {  // crossing: overlapping circles and loops, with a loop inside one of them
        loops.push_back(genCircle(pt(0, 0), 5.0));
        loops.push_back(genCircle(pt(rng.uniform(3.0, 8.0), rng.uniform(-2, 2)), rng.uniform(2.0, 5.0)));
        loops.push_back(genCircle(pt(-2.5, 0), 1.0));
        loops.push_back(genRect(-30, -30, 30, 30));
        loops.push_back(genRect(-1.0, -40, 1.0, 40));            // crosses the big square
        break;
    }
    }
    return loops;
}

} // namespace

void p26(Rng& rng, long cases)
{
    long bad = 0, crossings = 0, duplicates = 0, nested = 0;
    long refusedCases = 0, refusedBad = 0, edgeCases = 0;
    const int extreme[8] = {-250, -248, -246, -240, 240, 243, 244, 245};
    for (long k = 0; k < cases; ++k) {
        const int kind = static_cast<int>(k % 5);
        const int orient = rng.range(0, 7);
        const int scale = k % 7 == 6 ? extreme[(k / 7) % 8] : rng.range(-10, 10);
        const Paths atOne = orient8(nestCase(rng, kind), orient);
        const Paths loops = scalePow2(atOne, scale);
        // nest takes every loop as closed; a set with a loop outside the domain is refused.
        Paths closedLoops = loops;
        for (Path& p : closedLoops)
            p.closed = true;
        if (!expectInDomain(closedLoops)) {
            ++refusedCases;
            if (!emptyNesting(nest(loops, 0.0)))
                ++refusedBad;
            continue;
        }
        if (k % 7 == 6)
            ++edgeCases;
        const double tol = epsOf(loops);
        const Nesting got = nest(loops, 0.0);
        const Nesting want = bruteNest(loops, tol, atOne);
        const bool same = got.parent == want.parent && got.depth == want.depth &&
                          got.duplicateOf == want.duplicateOf && got.crossing == want.crossing;
        if (!same) {
            ++bad;
            if (bad <= 3) {
                std::printf("  P26 case %ld (kind %d):\n", k, kind);
                for (std::size_t i = 0; i < loops.size(); ++i)
                    std::printf("    loop %zu: parent %d/%d depth %d/%d duplicateOf %d/%d crossing %d/%d\n", i,
                                got.parent.size() > i ? got.parent[i] : -9, want.parent[i],
                                got.depth.size() > i ? got.depth[i] : -9, want.depth[i],
                                got.duplicateOf.size() > i ? got.duplicateOf[i] : -9, want.duplicateOf[i],
                                got.crossing.size() > i ? static_cast<int>(got.crossing[i]) : -9,
                                static_cast<int>(want.crossing[i]));
            }
        }
        for (std::size_t i = 0; i < loops.size(); ++i) {
            crossings += want.crossing[i] ? 1 : 0;
            duplicates += want.duplicateOf[i] >= 0 ? 1 : 0;
            nested += want.parent[i] >= 0 ? 1 : 0;
        }
    }
    std::printf("P26: %ld cases (%ld near the edges of the domain, %ld refused beyond them); loops crossing %ld, "
                "duplicates %ld, with a parent %ld\n",
                cases, edgeCases, refusedCases, crossings, duplicates, nested);
    CHECK(crossings > 0 && duplicates > 0 && nested > 0 && edgeCases > 0);
    GUARANTEE("P26 nest vs brute force mismatches", static_cast<double>(bad), 0.0);
    GUARANTEE("P26 sets outside the domain not refused", static_cast<double>(refusedBad), 0.0);
    CHECK(nest(Paths()).parent.empty());
}
