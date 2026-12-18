// CamClip v1. SPDX-License-Identifier: MIT
//
// Differential test of the booleans against Clipper2 2.0.1 (the table of
// brackets). Operands are regions with lines and arcs (from makeRegion);
// Clipper2 sees each flattened twice at chord tolerance e: the inner polygon A- (chords inside
// the region: an arc that turns counter-clockwise, with the region on its left, has its chords
// inside its circle) and the outer polygon A+ (the reverse). Every operation is monotone in its
// operands' sets (xor composed from differences, which are), so
//
//   union          C2(A- u B-)                    <= A u B <=   C2(A+ u B+)
//   intersection   C2(A- n B-)                    <= A n B <=   C2(A+ n B+)
//   difference     C2(A- minus B+)                <= A - B <=   C2(A+ minus B-)
//   xor            C2((A- - B+) u (B- - A+))      <= A x B <=   C2((A+ - B-) u (B+ - A-))
//
// Families: F0 random line-arc loops with holes, 3 to 200 segments, overlapping; F1 a shared or
// partly shared edge (B is a stretch of A's outer loop, bit for bit, closed outside or inside A);
// F2 a vertex touch (a vertex of B moved onto a vertex of A); F3 identical operands; F4 one
// inside a hole of the other.
//
//   DB1 membership: at random points and at points 4 (e + g) beside the middle of every result
//       segment, farther than 4 eps + 2 g from every operand loop: inside the inner bound implies
//       inside the result, which implies inside the outer bound.
//   DB2 area: area(inner) - slack <= area(result) <= area(outer) + slack, slack = L (2 g + 4 eps),
//       L the perimeter of both operands (G3: the result boundary within 4 eps of the input).
//   DB3 status Ok and attempt 0 on every case.
//   DB4 ring and hole counts equal to Clipper2's where no feature is within 4 (e + g) of
//       degenerate: Clipper2's inner and outer results agree on both, and no two
//       loops of the result are within 4 (e + g) of one another (a touch at a vertex is
//       degenerate: CamClip's canonical form cuts loops there, Clipper2 may keep one ring), and no
//       two rings of Clipper2's results are (the converse: Clipper2 may keep two rings along each
//       other where the true result is one loop). A fixed regression case
//       (the verifier's seed 201, family 1, case 19) runs first, on its own generator.
//
// Arguments: seed, cases per family.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "camclip/boolean.h"
#include "camclip/measure.h"
#include "camclip/polyline.h"
#include "check.h"
#include "clipper_oracle.h"
#include "gen.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;

namespace {

Ring flattenLoop(const Path& p, double e, bool inner)
{
    Ring r;
    const std::size_t n = p.v.size();
    for (std::size_t i = 0; i < n; ++i) {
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
        const ChordSide cs = ((v.bulge > 0.0) == inner) ? ChordSide::Inside : ChordSide::Outside;
        const std::vector<Point> pts = flatten(seg, e, cs);
        for (std::size_t k = 0; k + 1 < pts.size(); ++k)
            r.push_back(pts[k]);
    }
    return r;
}

Rings flattenRegion(const Region& R, double e, bool inner)
{
    Rings out;
    for (const Contour& c : R.contours())
        out.push_back(flattenLoop(c.path, e, inner));
    return out;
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

// The least distance between two different loops, from below: sampled at the vertices and 16
// points per segment, less half the sample spacing (as in d_region.cpp).
double leastSeparation(const Paths& ps)
{
    double best = INFINITY;
    for (std::size_t i = 0; i < ps.size(); ++i) {
        const Path& P = ps[i];
        for (std::size_t s = 0; s < P.v.size(); ++s) {
            Path one;
            one.closed = false;
            one.v.push_back(P.v[s]);
            camclip::Vertex w = P.v[(s + 1) % P.v.size()];
            w.bulge = 0.0;
            one.v.push_back(w);
            const double h = static_cast<double>(refLength(one)) / 16.0;
            for (int k = 0; k <= 16; ++k) {
                const Point q = refPointOn(P, s, k / 16.0);
                for (std::size_t j = 0; j < ps.size(); ++j)
                    if (j != i)
                        best = std::min(best, static_cast<double>(refDistance(ps[j], q)) - h / 2);
            }
        }
    }
    return best;
}

// The distance between two straight segments, in long double: 0 where they cross or touch,
// else the least of the four end point to segment distances.
long double segPointDistance(Point p, Point a, Point b)
{
    const long double dx = static_cast<long double>(b.x) - a.x, dy = static_cast<long double>(b.y) - a.y;
    const long double px = static_cast<long double>(p.x) - a.x, py = static_cast<long double>(p.y) - a.y;
    const long double ll = dx * dx + dy * dy;
    long double t = ll > 0 ? (px * dx + py * dy) / ll : 0.0L;
    t = std::min(1.0L, std::max(0.0L, t));
    return std::hypot(px - t * dx, py - t * dy);
}

long double segSegDistance(Point a, Point b, Point c, Point d)
{
    auto orient = [](Point p, Point q, Point r) {
        return (static_cast<long double>(q.x) - p.x) * (static_cast<long double>(r.y) - p.y) -
               (static_cast<long double>(q.y) - p.y) * (static_cast<long double>(r.x) - p.x);
    };
    const long double o1 = orient(a, b, c), o2 = orient(a, b, d), o3 = orient(c, d, a), o4 = orient(c, d, b);
    if (((o1 < 0 && o2 > 0) || (o1 > 0 && o2 < 0)) && ((o3 < 0 && o4 > 0) || (o3 > 0 && o4 < 0)))
        return 0.0L;
    return std::min(std::min(segPointDistance(c, a, b), segPointDistance(d, a, b)),
                    std::min(segPointDistance(a, c, d), segPointDistance(b, c, d)));
}

// The least distance between two different rings of Clipper2's result, if it is under `limit`
// (else `limit`): every pair of edges of different rings whose boxes grown by `limit` meet,
// by a sweep along x.
double ringSeparation(const std::vector<C2Node>& t, double limit)
{
    struct Edge {
        double x0, x1, y0, y1;
        std::size_t ring;
        Point a, b;
    };
    std::vector<Edge> es;
    for (std::size_t r = 0; r < t.size(); ++r) {
        const Ring& q = t[r].ring;
        for (std::size_t i = 0; i < q.size(); ++i) {
            const Point a = q[i], b = q[(i + 1) % q.size()];
            es.push_back(Edge{std::min(a.x, b.x) - limit, std::max(a.x, b.x) + limit, std::min(a.y, b.y) - limit,
                              std::max(a.y, b.y) + limit, r, a, b});
        }
    }
    std::sort(es.begin(), es.end(), [](const Edge& u, const Edge& v) { return u.x0 < v.x0; });
    long double best = limit;
    for (std::size_t i = 0; i < es.size(); ++i)
        for (std::size_t j = i + 1; j < es.size() && es[j].x0 <= es[i].x1; ++j) {
            if (es[j].ring == es[i].ring || es[j].y0 > es[i].y1 || es[i].y0 > es[j].y1)
                continue;
            best = std::min(best, segSegDistance(es[i].a, es[i].b, es[j].a, es[j].b));
        }
    return static_cast<double>(best);
}

double ringPerimeter(const Ring& r)
{
    double s = 0.0;
    for (std::size_t i = 0; i < r.size(); ++i)
        s += std::hypot(r[(i + 1) % r.size()].x - r[i].x, r[(i + 1) % r.size()].y - r[i].y);
    return s;
}

struct Counts {
    long rings = 0, holes = 0;
};

Counts countsOf(const std::vector<C2Node>& t)
{
    Counts c;
    for (const C2Node& n : t) {
        ++c.rings;
        c.holes += n.depth % 2;
    }
    return c;
}

const char* kOpNames[4] = {"union", "intersection", "difference", "xor"};
const BoolOp kOps[4] = {BoolOp::Union, BoolOp::Intersection, BoolOp::Difference, BoolOp::Xor};

struct Totals {
    long cases = 0, ops = 0, points = 0, edgePoints = 0, countCases = 0, countSkipped = 0, countC2Near = 0, arcs = 0;
    double worstArea = 0.0;
} g;

Path starAt(Rng& rng, Point c, double r0, double r1, int nMin, int nMax)
{
    return randomStarLoop(rng, nMin + rng.range(0, nMax - nMin), c, r0, r1, 0.4);
}

void operands(Rng& rng, int family, Paths& a, Paths& b)
{
    a.clear();
    b.clear();
    switch (family) {
    case 0:
        a = randomLoopWithHoles(rng, 3 + rng.range(0, 197), Point{5, 5}, 2.0, 5.0, 0.4, 4);
        b = randomLoopWithHoles(rng, 3 + rng.range(0, 197), Point{5 + rng.uniform(-3, 3), 5 + rng.uniform(-3, 3)}, 1.5, 4.0, 0.4, 3);
        break;
    case 1: {
        a.push_back(starAt(rng, Point{5, 5}, 2.0, 5.0, 8, 40));
        const Path& L = a[0];
        const std::size_t n = L.v.size();
        const std::size_t i = static_cast<std::size_t>(rng.range(0, static_cast<int>(n) - 1));
        const std::size_t m = static_cast<std::size_t>(rng.range(1, 4));
        Path p;
        p.closed = true;
        for (std::size_t j = 0; j <= m; ++j) {
            camclip::Vertex v = L.v[(i + j) % n];
            if (j == m)
                v.bulge = 0.0;
            p.v.push_back(v);
        }
        const double side = rng.coin() ? 1.0 : -0.5;
        const Point s = L.v[i].p, e = L.v[(i + m) % n].p;
        const Point mid{0.5 * (s.x + e.x), 0.5 * (s.y + e.y)};
        camclip::Vertex v;
        v.p = Point{mid.x + side * (mid.x - 5.0) * 0.6, mid.y + side * (mid.y - 5.0) * 0.6};
        p.v.push_back(v);
        b.push_back(p);
        break;
    }
    case 2: {
        a.push_back(starAt(rng, Point{5, 5}, 2.0, 4.0, 5, 30));
        const Point v = a[0].v[static_cast<std::size_t>(rng.range(0, static_cast<int>(a[0].v.size()) - 1))].p;
        Path q = starAt(rng, Point{v.x + (v.x - 5.0) * 0.6, v.y + (v.y - 5.0) * 0.6}, 1.0, 2.5, 5, 20);
        std::size_t best = 0;
        double bd = INFINITY;
        for (std::size_t j = 0; j < q.v.size(); ++j) {
            const double d = std::hypot(q.v[j].p.x - v.x, q.v[j].p.y - v.y);
            if (d < bd) {
                bd = d;
                best = j;
            }
        }
        q.v[best].p = v;
        q.v[best].bulge = 0.0;
        q.v[(best + q.v.size() - 1) % q.v.size()].bulge = 0.0;
        b.push_back(q);
        break;
    }
    case 3:
        a = randomLoopWithHoles(rng, 3 + rng.range(0, 100), Point{5, 5}, 2.0, 5.0, 0.4, 3);
        b = a;
        break;
    default: {
        a = randomLoopWithHoles(rng, 6 + rng.range(0, 60), Point{5, 5}, 2.0, 5.0, 0.4, 3);
        if (a.size() > 1) {
            const Box hb = bounds(a[1]);
            const Point c{0.5 * (hb.xmin + hb.xmax), 0.5 * (hb.ymin + hb.ymax)};
            const double r = 0.25 * std::min(hb.xmax - hb.xmin, hb.ymax - hb.ymin);
            b.push_back(randomStarLoop(rng, 3 + rng.range(0, 8), c, 0.3 * r, r, 0.3));
        } else {
            b.push_back(starAt(rng, Point{5, 5}, 0.5, 1.0, 3, 10));
        }
        break;
    }
    }
}

// One case: the four operations on A and B against the brackets of Clipper2 (DB1 to DB4).
void runCase(const Region& A, const Region& B, const std::string& name, double e, double gr, int precision, Rng& rng)
{
    for (const Region* X : {&A, &B})
        for (const Contour& c : X->contours())
            for (const auto& v : c.path.v)
                if (v.bulge != 0.0)
                    ++g.arcs;
    ++g.cases;
    const Rings ai = flattenRegion(A, e, true), ao = flattenRegion(A, e, false);
    const Rings bi = flattenRegion(B, e, true), bo = flattenRegion(B, e, false);
    const Paths la = A.paths(), lb = B.paths();
    const double L = [&] {
        long double s = 0;
        for (const Path& p : la)
            s += refLength(p);
        for (const Path& p : lb)
            s += refLength(p);
        return static_cast<double>(s);
    }();
    for (int o = 0; o < 4; ++o) {
        Report rep;
        const Region R = boolean(kOps[o], A, B, Options(), &rep);
        ++g.ops;
        const std::string what = name + " " + kOpNames[o];
        const bool clean = rep.status == Status::Ok && rep.attempt == 0;
        CHECK_MSG(clean, what + ": status or attempt");
        GUARANTEE("DB3 operations not Ok at attempt 0", clean ? 0.0 : 1.0, 0.0);
        const double eps = rep.eps;
        Rings inner, outer;
        std::vector<C2Node> ti, to;
        switch (o) {
        case 0:
            ti = c2Tree(C2Op::Union, ai, bi, C2Fill::NonZero, precision);
            to = c2Tree(C2Op::Union, ao, bo, C2Fill::NonZero, precision);
            break;
        case 1:
            ti = c2Tree(C2Op::Intersection, ai, bi, C2Fill::NonZero, precision);
            to = c2Tree(C2Op::Intersection, ao, bo, C2Fill::NonZero, precision);
            break;
        case 2:
            ti = c2Tree(C2Op::Difference, ai, bo, C2Fill::NonZero, precision);
            to = c2Tree(C2Op::Difference, ao, bi, C2Fill::NonZero, precision);
            break;
        default: {
            const Rings i1 = c2Boolean(C2Op::Difference, ai, bo, C2Fill::NonZero, precision);
            const Rings i2 = c2Boolean(C2Op::Difference, bi, ao, C2Fill::NonZero, precision);
            const Rings o1 = c2Boolean(C2Op::Difference, ao, bi, C2Fill::NonZero, precision);
            const Rings o2 = c2Boolean(C2Op::Difference, bo, ai, C2Fill::NonZero, precision);
            ti = c2Tree(C2Op::Union, i1, i2, C2Fill::NonZero, precision);
            to = c2Tree(C2Op::Union, o1, o2, C2Fill::NonZero, precision);
            break;
        }
        }
        for (const C2Node& n : ti)
            inner.push_back(n.ring);
        for (const C2Node& n : to)
            outer.push_back(n.ring);
        // DB2.
        {
            const double slack = L * (2.0 * gr + 4.0 * eps), Ar = R.area();
            const double lo = c2Area(inner) - slack, hi = c2Area(outer) + slack;
            const double excess = std::max(lo - Ar, Ar - hi) / slack;
            g.worstArea = std::max(g.worstArea, excess);
            CHECK_MSG(Ar >= lo && Ar <= hi, what + ": area outside the bracket");
            GUARANTEE("DB2 area beyond [area(inner) - slack, area(outer) + slack] (by slack)", std::max(0.0, excess), 0.0);
        }
        // DB1.
        const Paths ours = R.paths();
        auto member = [&](Point q, bool edge) {
            const long double d = std::min(la.empty() ? INFINITY : refDistance(la, q), lb.empty() ? INFINITY : refDistance(lb, q));
            if (!(d > 4.0 * eps + 2.0 * gr))
                return;
            ++(edge ? g.edgePoints : g.points);
            const bool in = !ours.empty() && refWinding(ours, q) != 0;
            const bool bi2 = insideRings(inner, q), bo2 = insideRings(outer, q);
            const bool bad = (bi2 && !in) || (in && !bo2);
            if (bad) {
                char buf[200];
                std::snprintf(buf, sizeof buf, ": at (%.17g, %.17g) inner %d, result %d, outer %d", q.x, q.y, bi2 ? 1 : 0, in ? 1 : 0,
                              bo2 ? 1 : 0);
                CHECK_MSG(false, what + buf);
            }
            GUARANTEE("DB1 points outside the bracket inner => result => outer", bad ? 1.0 : 0.0, 0.0);
        };
        for (int s = 0; s < 200; ++s)
            member(Point{rng.uniform(-0.5, 10.5), rng.uniform(-0.5, 10.5)}, false);
        for (const Contour& C : R.contours())
            for (std::size_t i = 0; i < C.path.v.size(); ++i) {
                const Point m = refPointOn(C.path, i, 0.5);
                const Point p0 = refPointOn(C.path, i, 0.49), p1 = refPointOn(C.path, i, 0.51);
                const double tx = p1.x - p0.x, ty = p1.y - p0.y, tl = std::hypot(tx, ty);
                if (!(tl > 0))
                    continue;
                const double dd = 4.0 * (e + gr);
                member(Point{m.x - ty / tl * dd, m.y + tx / tl * dd}, true);
                member(Point{m.x + ty / tl * dd, m.y - tx / tl * dd}, true);
            }
        // DB4.
        const Counts ci = countsOf(ti), co = countsOf(to);
        // Compared where no feature is within 4 (e + g) of degenerate: the inner and
        // outer results agree, and no two loops of the result come that near (a vertex
        // touch is such a feature: CamClip cuts the loops there, Clipper2 may keep one
        // ring through the touch), and no ring of Clipper2's is thinner than 4 (e + g): a
        // ring with area below 2 (e + g) times its perimeter. Such rings are what Clipper2
        // leaves along a shared edge, where the two flattenings of the same arc differ by
        // rounding to its grid (measured: area 4e-16 to 2e-15, area / perimeter 3e-10 to
        // 1e-9, against 2 (e + g) = 2e-4); the bracket treats them as degenerate.
        //
        // Two rings of Clipper2's result within 4 (e + g) of one another are such a feature too
        // the converse of CamClip's loops coming that near. Where B runs
        // along A's edge and its computed vertex lies within 1e-16 of A's line, the true result
        // is one loop (CamClip's), and Clipper2, rounding the two flattenings to its grid, keeps
        // two rings along each other with a gap under its grid, in both brackets alike.
        bool thin = false;
        for (const std::vector<C2Node>* t : {&ti, &to})
            for (const C2Node& n : *t)
                thin = thin || std::fabs(c2Area(n.ring)) < 2.0 * (e + gr) * ringPerimeter(n.ring);
        const double near = 4.0 * (e + gr);
        const bool c2Near = ringSeparation(ti, near) < near || ringSeparation(to, near) < near;
        if (c2Near)
            ++g.countC2Near;
        if (ci.rings == co.rings && ci.holes == co.holes && !thin && !c2Near && !(leastSeparation(ours) <= near)) {
            ++g.countCases;
            long holes = 0;
            for (const Contour& c : R.contours())
                holes += c.depth % 2;
            const bool same = static_cast<long>(R.size()) == ci.rings && holes == ci.holes;
            CHECK_MSG(same, what + ": " + std::to_string(R.size()) + " rings and " + std::to_string(holes) + " holes, Clipper2 " +
                                std::to_string(ci.rings) + " and " + std::to_string(ci.holes));
            GUARANTEE("DB4 ring or hole count differing from Clipper2's where its brackets agree", same ? 0.0 : 1.0, 0.0);
        } else {
            ++g.countSkipped;
        }
    }
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 7, 30);
    const int precision = 8;
    const double gr = c2Grid(precision);
    const double e = 1e-4;
    // Regression (the verifier's seed 201, family 1, case 19): B runs along two edges of A and
    // crosses itself on A's edge at a computed vertex within 1e-16 of A's line. The xor is one
    // loop; Clipper2 returns it as two rings (a triangle and the rest) along each other with a gap
    // under its grid, in both brackets. Its own generator, so the seeded families are unchanged.
    {
        const Path a = genPolygon({Point{0.93321448821510256, 7.1037276764217463}, Point{1.3433570768039798, 5.7674453926847438},
                                   Point{2.1033862810466881, 4.473990201228653}, Point{1.7350341206530797, 3.8663480624994668},
                                   Point{2.8651109760541531, 3.3715879699205384}, Point{2.2818438138610264, 1.822709588001258},
                                   Point{4.0156862333881582, 2.2474846956165933}, Point{4.4553571438656254, 1.0331979427802103},
                                   Point{5.0620581599312686, 2.7360690821412783}, Point{5.7668041147328148, 2.7252867769742073},
                                   Point{7.2674255794658675, 2.3405662711347466}, Point{7.8329094036362941, 3.1469420153516809},
                                   Point{8.270949328920409, 3.3477481980733508}, Point{7.4833272270455602, 4.5577736534850644},
                                   Point{7.2153947784686352, 5.1167524200974519}, Point{7.3363276243348867, 6.1738573694805208},
                                   Point{8.7882485788332456, 7.8014181869053401}, Point{7.8937938955282192, 8.4238640384038561},
                                   Point{6.2132283946063058, 7.904274819852672}, Point{5.4589538838506266, 7.2680857834081927},
                                   Point{4.0891792749562121, 9.7457164087956016}, Point{3.0911241980298199, 9.0412149859967599},
                                   Point{1.9717032382819695, 8.9399608682486491}, Point{1.3092120969414478, 7.5797284980797777}});
        Path aa = a;
        const double bulges[24] = {0, -0.20028478584220849, 0.059869194294898662, -0.18884775851383082, 0, 0, 0, 0, 0,
                                   -0.16663796103055817, 0, 0, -0.15435240401969016, 0, -0.29897588795325369, 0,
                                   -0.26600753251726539, 0, 0, -0.13638393377013167, 0, 0, 0, -0.35693623040373446};
        for (std::size_t i = 0; i < aa.v.size(); ++i)
            aa.v[i].bulge = bulges[i];
        const Path b = genPolygon({Point{4.0156862333881582, 2.2474846956165933}, Point{4.4553571438656254, 1.0331979427802103},
                                   Point{5.0620581599312686, 2.7360690821412783}, Point{4.2621955146555424, 0.98684302220629694}});
        const Region A = makeRegion(Paths{aa}), B = makeRegion(Paths{b});
        CHECK(A.size() == 1 && B.size() == 2);
        const long before = g.countCases;
        Rng own(201);
        runCase(A, B, "regression seed 201 family 1 case 19", e, gr, precision, own);
        std::printf("regression seed 201 family 1 case 19: counts compared on %ld of 4 operations\n", g.countCases - before);
    }
    Rng rng(args.seed);
    for (int family = 0; family < 5; ++family)
        for (long k = 0; k < args.count; ++k) {
            Paths a, b;
            operands(rng, family, a, b);
            const Region A = makeRegion(a), B = makeRegion(b);
            runCase(A, B, "family " + std::to_string(family) + " case " + std::to_string(k), e, gr, precision, rng);
        }
    std::printf("Clipper2 %s; %ld cases (%ld input arcs), %ld operations, %ld random points and %ld points beside result edges; "
                "worst area excess %.3g of the slack; counts compared on %ld operations (%ld left out as degenerate; %ld operations "
                "with two Clipper2 rings within 4 (e + g))\n",
                c2Version(), g.cases, g.arcs, g.ops, g.points, g.edgePoints, g.worstArea, g.countCases, g.countSkipped, g.countC2Near);
    CHECK(g.countCases > 0 && g.arcs > 0);
    return finish();
}
