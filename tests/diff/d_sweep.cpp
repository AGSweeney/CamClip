// CamClip v1. SPDX-License-Identifier: MIT
//
// Differential test of sweep against Clipper2 2.0.1.
// The reference is Clipper2's MinkowskiSum of the flattened shape (the
// pattern) along the flattened path, united with the pattern placed at every vertex of the
// flattened path: MinkowskiSum alone is the union of the quadrilaterals of pattern edges and path
// edges, which leaves out the inside of the pattern (no translated shape for a one-point path, and
// holes where the path segments are short).
//
// The shape and the path are flattened with chords whose ends lie on the arcs, at chord tolerance
// e, so each is within e of its flattening (Hausdorff), and the two sums are within 2 e of each
// other. Clipper2 rounds its input and output to its grid g, and sweep is within 4 eps of the exact
// sum (G3). A point farther than tol = 2 e + 4 eps + 4 g from both boundaries is therefore inside
// both results or outside both: a point inside one only would have a point of the other within
// 2 e + g of it, or a boundary of the exact sum within 2 e + 4 eps.
//
//   DSW1 membership: random points in the grown box, points beside every edge of both results at
//        1.5 tol and 4 tol: every point farther than tol from both boundaries is in both or in
//        neither.
//   DSW2 area: |area(sweep) - area(reference)| <= 2 tol (perimeter of both) + slack of the grid.
//   DSW3 status Ok and attempt 0 on every case.
//
// e is 1e-3 of the size of each case (the larger extent of the shape and of the path).
//
// Families (shapes without holes: a pattern is one ring): F0 convex shapes (rounded polygons,
// lathe inserts) along random open paths with arcs; F1 concave shapes (star loops with arcs)
// along random paths that cross themselves; F2 lathe inserts and grooving tools along lathe
// profiles; F3 closed paths (the path is a loop). Sizes 1 to 200.
//
// Arguments: seed, cases per family.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "../unit/offset_oracle.h"
#include "camclip/boolean.h"
#include "camclip/measure.h"
#include "camclip/polyline.h"
#include "camclip/sweep.h"
#include "check.h"
#include "clipper_oracle.h"
#include "gen.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;
using offsetcheck::mkpt;

namespace {

const double kPi = 3.14159265358979323846;
long g_cases = 0, g_points = 0, g_classified = 0;

Ring flattenPath(const Path& p, double e)
{
    Ring r;
    const std::size_t n = p.v.size();
    const std::size_t segs = refSegmentCount(p);
    for (std::size_t i = 0; i < segs; ++i) {
        const camclip::Vertex& v = p.v[i];
        if (v.bulge == 0.0) {
            r.push_back(v.p);
            continue;
        }
        Path seg;
        seg.closed = false;
        seg.v.push_back(v);
        camclip::Vertex w = p.v[(i + 1) % n];
        w.bulge = 0.0;
        seg.v.push_back(w);
        const std::vector<Point> pts = flatten(seg, e, ChordSide::Inside);
        for (std::size_t k = 0; k + 1 < pts.size(); ++k)
            r.push_back(pts[k]);
    }
    if (!p.closed && !p.v.empty())
        r.push_back(p.v.back().p);
    return r;
}

long double ringDistance(const Rings& rs, Point q)
{
    long double best = INFINITY;
    for (const Ring& r : rs) {
        const std::size_t n = r.size();
        for (std::size_t i = 0; i < n; ++i) {
            const Point a = r[i], b = r[(i + 1) % n];
            const long double dx = static_cast<long double>(b.x) - a.x, dy = static_cast<long double>(b.y) - a.y;
            const long double l2 = dx * dx + dy * dy;
            long double t = l2 > 0 ? ((q.x - static_cast<long double>(a.x)) * dx + (q.y - static_cast<long double>(a.y)) * dy) / l2 : 0;
            t = std::min<long double>(1, std::max<long double>(0, t));
            best = std::min(best, std::hypot(q.x - (a.x + t * dx), q.y - (a.y + t * dy)));
        }
    }
    return best;
}

bool insideRings(const Rings& rs, Point q)
{
    int w = 0;
    for (const Ring& r : rs) {
        const std::size_t n = r.size();
        for (std::size_t i = 0; i < n; ++i) {
            const Point a = r[i], b = r[(i + 1) % n];
            if ((a.y <= q.y) != (b.y <= q.y)) {
                const long double t = (static_cast<long double>(q.y) - a.y) / (static_cast<long double>(b.y) - a.y);
                const long double x = a.x + t * (static_cast<long double>(b.x) - a.x);
                if (x > q.x)
                    w += b.y > a.y ? 1 : -1;
            }
        }
    }
    return w != 0;
}

double ringsLength(const Rings& rs)
{
    double s = 0.0;
    for (const Ring& r : rs)
        for (std::size_t i = 0; i < r.size(); ++i) {
            const Point a = r[i], b = r[(i + 1) % r.size()];
            s += std::hypot(b.x - a.x, b.y - a.y);
        }
    return s;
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

Path insertShape(Rng& rng, double scale)
{
    const double a = rng.uniform(35.0, 90.0) * kPi / 180.0, side = rng.uniform(3.0, 8.0) * scale;
    const double rn = std::min(rng.uniform(0.1, 1.6) * scale, 0.2 * side);
    std::vector<Point> v = {mkpt(0, 0), mkpt(side * std::cos(a / 2), -side * std::sin(a / 2)), mkpt(2 * side * std::cos(a / 2), 0),
                            mkpt(side * std::cos(a / 2), side * std::sin(a / 2))};
    const double cx = rn / std::sin(a / 2);
    const double rot = rng.uniform(0.0, 2 * kPi), c = std::cos(rot), s = std::sin(rot);
    for (Point& p : v) {
        const double x = p.x - cx, y = p.y;
        p = mkpt(x * c - y * s, x * s + y * c);
    }
    return roundedPolygon(v, rn, 100);
}

Box boxOf(double s)
{
    Box b;
    b.xmin = b.ymin = -s;
    b.xmax = b.ymax = s;
    return b;
}

void runCase(const Region& S, const Path& P, const std::string& name, double eRel, double gr, int precision, Rng& rng)
{
    ++g_cases;
    // The chord tolerance relative to the size of the work: a few hundred vertices per ring, so
    // that Clipper2's sum of every pattern edge with every path edge stays small.
    const Box pb = bounds(P), sb = S.bounds();
    const double e = eRel * std::max({pb.xmax - pb.xmin, pb.ymax - pb.ymin, sb.xmax - sb.xmin, sb.ymax - sb.ymin});
    Report rep;
    const Region R = sweep(S, P, Options(), &rep);
    const bool clean = rep.status == Status::Ok && rep.attempt == 0;
    CHECK_MSG(clean, name + ": status or attempt");
    GUARANTEE("DSW3 sweep not Ok at attempt 0", clean ? 0.0 : 1.0, 0.0);
    // The reference.
    const Ring pattern = flattenPath(S[0].path, e);
    const Ring path = flattenPath(P, e);
    Rings all = c2MinkowskiSum(pattern, path, P.closed, precision);
    for (const Point& q : path) {
        Ring t;
        for (const Point& p : pattern)
            t.push_back(mkpt(p.x + q.x, p.y + q.y));
        all.push_back(t);
    }
    const Rings C = c2Union(all, C2Fill::NonZero, precision);
    const double tol = 2 * e + 4 * rep.eps + 4 * gr;
    const Paths res = R.paths();
    // DSW2.
    const double PR = offsetcheck::perimeter(R), PC = ringsLength(C);
    const double slack = 2 * tol * (PR + PC) + 2 * gr * (PR + PC);
    const double aR = R.area(), aC = c2Area(C);
    CHECK_MSG(std::fabs(aR - aC) <= slack, name + ": area " + std::to_string(aR) + " against " + std::to_string(aC));
    GUARANTEE("DSW2 area difference in units of the slack", slack > 0 ? std::fabs(aR - aC) / slack : 0.0, 1.0);
    // DSW1.
    const Box b = R.bounds();
    const double mx = 0.1 * (b.xmax - b.xmin), my = 0.1 * (b.ymax - b.ymin);
    std::vector<Point> qs;
    for (int k = 0; k < 300; ++k)
        qs.push_back(mkpt(rng.uniform(b.xmin - mx, b.xmax + mx), rng.uniform(b.ymin - my, b.ymax + my)));
    for (const Path& p : res)
        for (std::size_t i = 0; i < refSegmentCount(p); ++i) {
            const Point m = refPointOn(p, i, 0.5), m1 = refPointOn(p, i, 0.49), m2 = refPointOn(p, i, 0.51);
            const double tx = m2.x - m1.x, ty = m2.y - m1.y, tl = std::hypot(tx, ty);
            if (!(tl > 0))
                continue;
            for (double h : {1.5 * tol, 4 * tol}) {
                qs.push_back(mkpt(m.x - h * ty / tl, m.y + h * tx / tl));
                qs.push_back(mkpt(m.x + h * ty / tl, m.y - h * tx / tl));
            }
        }
    for (const Ring& r : C)
        for (std::size_t i = 0; i < r.size(); i += 3) {
            const Point a = r[i], c = r[(i + 1) % r.size()];
            const double tx = c.x - a.x, ty = c.y - a.y, tl = std::hypot(tx, ty);
            if (!(tl > 0))
                continue;
            const Point m = mkpt(0.5 * (a.x + c.x), 0.5 * (a.y + c.y));
            for (double h : {1.5 * tol, 4 * tol}) {
                qs.push_back(mkpt(m.x - h * ty / tl, m.y + h * tx / tl));
                qs.push_back(mkpt(m.x + h * ty / tl, m.y - h * tx / tl));
            }
        }
    long wrong = 0;
    for (const Point& q : qs) {
        ++g_points;
        if (!(refDistance(res, q) > tol) || !(ringDistance(C, q) > tol))
            continue;
        ++g_classified;
        const bool inR = refWinding(res, q) != 0, inC = insideRings(C, q);
        if (inR != inC) {
            ++wrong;
            if (wrong <= 2)
                std::printf("  %s: point (%.17g, %.17g) sweep %d Clipper2 %d\n", name.c_str(), q.x, q.y, inR ? 1 : 0, inC ? 1 : 0);
        }
    }
    CHECK_MSG(wrong == 0, name + ": " + std::to_string(wrong) + " points disagree");
    GUARANTEE("DSW1 points that disagree", static_cast<double>(wrong), 0.0);
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 10, 16);
    Rng rng(args.seed);
    const int precision = 8;
    const double gr = c2Grid(precision);
    const double e = 1e-3;   // relative to the size of each case
    for (long k = 0; k < args.count; ++k) {
        const double s = rng.uniform(1.0, 200.0), r = s * rng.uniform(0.01, 0.3);
        Path shape;
        if (k % 2 == 0) {
            const int n = rng.range(3, 8);
            std::vector<Point> v;
            for (int i = 0; i < n; ++i) {
                const double a = 2 * kPi * (i + rng.uniform(0.0, 0.6)) / n;
                v.push_back(mkpt(r * std::cos(a), r * std::sin(a)));
            }
            double side = 1e300;
            for (int i = 0; i < n; ++i)
                side = std::min(side, std::hypot(v[static_cast<std::size_t>((i + 1) % n)].x - v[static_cast<std::size_t>(i)].x,
                                              v[static_cast<std::size_t>((i + 1) % n)].y - v[static_cast<std::size_t>(i)].y));
            shape = roundedPolygon(v, rng.uniform(0.01, 0.2) * side, 100);
        } else {
            shape = insertShape(rng, r / 8);
        }
        const Region S = makeRegion(Paths{shape});
        const Path P = stamped(randomOpenPath(rng, rng.range(1, 20), boxOf(s), rng.uniform(0.0, 0.6), 0.8), 0);
        runCase(S, P, "F0 case " + std::to_string(k), e, gr, precision, rng);
    }
    for (long k = 0; k < args.count; ++k) {
        const double s = rng.uniform(1.0, 200.0), r = s * rng.uniform(0.01, 0.3);
        const Region S = makeRegion(Paths{stamped(randomStarLoop(rng, rng.range(4, 14), mkpt(0, 0), 0.3 * r, r, rng.uniform(0.0, 0.6)), 100)});
        const Path P = stamped(randomOpenPath(rng, rng.range(2, 16), boxOf(s), rng.uniform(0.0, 0.6), 0.8), 0);
        runCase(S, P, "F1 case " + std::to_string(k), e, gr, precision, rng);
    }
    for (long k = 0; k < args.count; ++k) {
        Path shape;
        if (k % 3 == 2) {
            const double w = rng.uniform(1.0, 4.0);
            shape = roundedPolygon({mkpt(-w / 2, 0), mkpt(w / 2, 0), mkpt(w / 2, 10), mkpt(-w / 2, 10)}, rng.uniform(0.05, 0.4) * w, 100);
        } else {
            shape = insertShape(rng, 1.0);
        }
        const Region S = makeRegion(Paths{shape});
        const Path P = stamped(genLatheProfile(rng, rng.range(3, 10)), 0);
        runCase(S, P, "F2 case " + std::to_string(k), e, gr, precision, rng);
    }
    for (long k = 0; k < args.count; ++k) {
        const double s = rng.uniform(1.0, 200.0), r = s * rng.uniform(0.01, 0.2);
        const Region S = makeRegion(Paths{k % 2 ? insertShape(rng, r / 8)
                                                : stamped(randomStarLoop(rng, rng.range(4, 10), mkpt(0, 0), 0.4 * r, r, 0.3), 100)});
        const Path P = k % 2 ? stamped(randomStarLoop(rng, rng.range(3, 12), mkpt(0, 0), 0.4 * s, s, 0.4), 0)
                             : stamped(randomCrossingLoop(rng, rng.range(2, 8), boxOf(s), 0.4, 0.8), 0);
        runCase(S, P, "F3 case " + std::to_string(k), e, gr, precision, rng);
    }
    std::printf("%ld sweeps, %ld points, %ld classified\n", g_cases, g_points, g_classified);
    return finish();
}
