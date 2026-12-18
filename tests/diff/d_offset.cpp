// CamClip v1. SPDX-License-Identifier: MIT
//
// Differential test of the round offset against Clipper2 2.0.1 InflatePaths (design
// 11.2, the table of brackets). A region with lines and arcs (from
// makeRegion) is flattened twice at chord tolerance e: the inner polygon A- (chords inside the
// region) and the outer polygon A+ (as in d_boolean). Offsetting is monotone in the set, and
// Clipper2's round joins fall short of the circle by at most its arc tolerance a, so
//
//   grow by t     C2 inflate(A-, t - 2g)                 <= offset <=  C2 inflate(A+, t + 6 eps + a + 2g)
//   shrink by t   C2 inflate(A-, -(t + 6 eps + a + 2g))  <= offset <=  C2 inflate(A+, -(t - 2g))
//
// (the 6 eps is the upper bound of G5: the result lies within [|t|, |t| + 6 eps] of the source).
//
//   DO1 membership: at random points in the grown box and at points 4 (e + g) beside the middle
//       of every result segment: inside the inner bound implies inside the result, which
//       implies inside the outer bound.
//   DO2 area: area(inner) - slack <= area(result) <= area(outer) + slack, slack = L 2 g, L the
//       perimeter of the source and of the result.
//   DO3 status Ok and attempt 0 on every case.
//   DO4 ring and hole counts equal to Clipper2's where no feature is within 4 (e + g) of
//       degenerate (the rule of d_boolean's DB4, ring_counts.h): the inner and outer
//       bounds agree on both counts, no ring of theirs is thinner than 4 (e + g) and no two come
//       that near, and no two loops of the result do.
//
// Families: F0 random star loops with arcs and up to 3 holes, 3 to 200 segments; F1 circles,
// rounded rectangles and a plate with a hole; |t| log-uniform from 1e-3 to twice the size, both
// signs.
//
// Row d_offset, "miter and square on polygons": F2
// random star polygons (lines only, up to 2 holes) grown and shrunk with JoinType::Miter (limit 2
// to 6) and JoinType::Square, |t| log-uniform from 1e-3 to half the size, against Clipper2's
// InflatePaths with the same join:
//
//   DOJ1 membership and DOJ2 area in the brackets C2(A, t - 2g) and C2(A, t + 6 eps m + 2g)
//        (shrink: C2(A, -(|t| + 6 eps m + 2g)) and C2(A, -(|t| - 2g))), m the miter limit (1 for
//        square): the corner tips move by the distance times at most m;
//   DOJ3 status Ok and attempt 0;
//   DOJ4 vertices: where the rings of the two brackets agree in number (no feature near
//        degenerate, the rule of DO4), the result's loops equal Clipper2's at the distance used,
//        |t| + 4 eps, vertex by vertex after collinear vertices are dropped and the start and
//        direction matched, within (4 g + 8 m eps) c, c = 1 / sin(least turn / 2) of the polygon
//        (every vertex of either result is where two lines meet at half the turn or more).
//
// Arguments: seed, cases per family (the gate d_offset_long runs 2,000 per family, configuration
// Long).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "../unit/offset_g6.h"
#include "../unit/offset_oracle.h"
#include "camclip/boolean.h"
#include "camclip/measure.h"
#include "camclip/offset.h"
#include "camclip/polyline.h"
#include "check.h"
#include "clipper_oracle.h"
#include "gen.h"
#include "oracle.h"
#include "ring_counts.h"

using namespace camclip;
using namespace camclip::test;
using offsetcheck::mkpt;

namespace {

long g_cases = 0, g_points = 0, g_countCases = 0, g_countSkipped = 0;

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

void runCase(const Region& R, double t, const std::string& name, double e, double gr, int precision, Rng& rng)
{
    ++g_cases;
    OffsetOptions o;
    o.check = OffsetCheck::Exact;
    Report rep;
    const Region O = offset(R, t, o, &rep);
    const bool clean = rep.status == Status::Ok && rep.attempt == 0;
    CHECK_MSG(clean, name + ": status or attempt");
    GUARANTEE("DO3 offsets not Ok at attempt 0", clean ? 0.0 : 1.0, 0.0);
    const double eps = rep.eps;
    // G6 as sets.
    offsetcheck::g6Check(name, R, offsetcheck::SourceDistance(R.paths()), O, t, eps, true);
    const double a = std::max(1e-4, std::fabs(t) * 1e-4);
    const Rings ri = flattenRegion(R, e, true), ro = flattenRegion(R, e, false);
    Rings inner, outer;
    if (t > 0) {
        inner = c2Inflate(ri, t - 2 * gr, C2Join::Round, C2End::Polygon, 2.0, precision, a);
        outer = c2Inflate(ro, t + 6 * eps + a + 2 * gr, C2Join::Round, C2End::Polygon, 2.0, precision, a);
    } else {
        const double s = -t;
        inner = c2Inflate(ri, -(s + 6 * eps + a + 2 * gr), C2Join::Round, C2End::Polygon, 2.0, precision, a);
        outer = c2Inflate(ro, -(s - 2 * gr), C2Join::Round, C2End::Polygon, 2.0, precision, a);
    }
    const Paths res = O.paths();
    // DO2.
    double L = offsetcheck::perimeter(R) + offsetcheck::perimeter(O);
    const double slack = L * 2 * gr;
    const double area = O.area(), ai = c2Area(inner), ao = c2Area(outer);
    const bool areaOk = area >= ai - slack && area <= ao + slack;
    CHECK_MSG(areaOk, name + ": area outside the bracket");
    const double scale = std::max(1.0, std::fabs(ao));
    GUARANTEE("DO2 area below the inner bound, relative", (ai - slack - area) / scale, 0.0);
    GUARANTEE("DO2 area above the outer bound, relative", (area - ao - slack) / scale, 0.0);
    // DO1.
    const Box b = R.bounds();
    const double grow = std::max(0.0, t) + 1.0;
    std::vector<Point> qs;
    for (int k = 0; k < 200; ++k)
        qs.push_back(mkpt(rng.uniform(b.xmin - grow, b.xmax + grow), rng.uniform(b.ymin - grow, b.ymax + grow)));
    const double h = 4 * (e + gr);
    for (const Path& p : res)
        for (std::size_t i = 0; i < refSegmentCount(p); ++i) {
            const Point m = refPointOn(p, i, 0.5), m1 = refPointOn(p, i, 0.49), m2 = refPointOn(p, i, 0.51);
            const double tx = m2.x - m1.x, ty = m2.y - m1.y, tl = std::hypot(tx, ty);
            if (!(tl > 0))
                continue;
            qs.push_back(mkpt(m.x - h * ty / tl, m.y + h * tx / tl));
            qs.push_back(mkpt(m.x + h * ty / tl, m.y - h * tx / tl));
        }
    long wrong = 0;
    for (const Point q : qs) {
        const bool inR = refWinding(res, q) != 0;
        if (insideRings(inner, q) && !inR)
            ++wrong;
        if (inR && !insideRings(outer, q))
            ++wrong;
        ++g_points;
    }
    CHECK_MSG(wrong == 0, name + ": membership outside the bracket");
    GUARANTEE("DO1 points outside the bracket", static_cast<double>(wrong), 0.0);
    // DO4.
    const std::vector<C2Node> ti = c2Tree(C2Op::Union, inner, {}, C2Fill::NonZero, precision);
    const std::vector<C2Node> to = c2Tree(C2Op::Union, outer, {}, C2Fill::NonZero, precision);
    rings::Counts c2;
    if (rings::comparable(ti, to, res, e, gr, c2)) {
        ++g_countCases;
        long holes = 0;
        for (const Contour& c : O.contours())
            holes += c.depth % 2;
        const bool same = static_cast<long>(O.size()) == c2.rings && holes == c2.holes;
        CHECK_MSG(same, name + ": " + std::to_string(O.size()) + " rings and " + std::to_string(holes) + " holes, Clipper2 " +
                            std::to_string(c2.rings) + " and " + std::to_string(c2.holes));
        GUARANTEE("DO4 ring or hole count differing from Clipper2's where its brackets agree", same ? 0.0 : 1.0, 0.0);
    } else {
        ++g_countSkipped;
    }
}

// ---- F2: miter and square joins on polygons.

long g_joinCases = 0, g_joinCompared = 0;

// The vertices of a polygon loop with collinear vertices dropped (a vertex within tol of the
// segment of its two neighbours).
Ring withoutCollinear(Ring r, double tol)
{
    bool changed = true;
    while (changed && r.size() > 3) {
        changed = false;
        for (std::size_t i = 0; i < r.size() && r.size() > 3; ++i) {
            const Point a = r[(i + r.size() - 1) % r.size()], v = r[i], b = r[(i + 1) % r.size()];
            const double dx = b.x - a.x, dy = b.y - a.y, l = std::hypot(dx, dy);
            if (!(l > 0.0))
                continue;
            const double h = std::fabs((v.x - a.x) * dy - (v.y - a.y) * dx) / l;
            const double t = ((v.x - a.x) * dx + (v.y - a.y) * dy) / (l * l);
            if (h <= tol && t > 0.0 && t < 1.0) {
                r.erase(r.begin() + static_cast<long>(i));
                changed = true;
                --i;
            }
        }
    }
    return r;
}

// Whether two rings are the same polygon within tol: same count, and from the vertex of b
// nearest to a[0] the vertices agree in order (both rings run the same way).
double ringDistance(const Ring& a, const Ring& b)
{
    if (a.size() != b.size() || a.empty())
        return INFINITY;
    std::size_t j0 = 0;
    double best = INFINITY;
    for (std::size_t j = 0; j < b.size(); ++j) {
        const double d = std::hypot(b[j].x - a[0].x, b[j].y - a[0].y);
        if (d < best) {
            best = d;
            j0 = j;
        }
    }
    double worst = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        const Point q = b[(j0 + i) % b.size()];
        worst = std::max(worst, std::hypot(q.x - a[i].x, q.y - a[i].y));
    }
    return worst;
}

bool turnsWithin(const Paths& P, double loDeg, double hiDeg)
{
    const double pi = 3.14159265358979323846;
    for (const Path& p : P) {
        const std::size_t n = p.v.size();
        for (std::size_t i = 0; i < n; ++i) {
            const Point a = p.v[(i + n - 1) % n].p, v = p.v[i].p, b = p.v[(i + 1) % n].p;
            const double t = std::fabs(std::atan2((v.x - a.x) * (b.y - v.y) - (v.y - a.y) * (b.x - v.x),
                                                  (v.x - a.x) * (b.x - v.x) + (v.y - a.y) * (b.y - v.y))) *
                             180.0 / pi;
            if (t < loDeg || t > hiDeg)
                return false;
        }
    }
    return true;
}

double minTurn(const Region& R)
{
    double best = 3.14159265358979323846;
    for (const Contour& c : R.contours()) {
        const Path& p = c.path;
        const std::size_t n = p.v.size();
        for (std::size_t i = 0; i < n; ++i) {
            const Point a = p.v[(i + n - 1) % n].p, v = p.v[i].p, b = p.v[(i + 1) % n].p;
            best = std::min(best, std::fabs(std::atan2((v.x - a.x) * (b.y - v.y) - (v.y - a.y) * (b.x - v.x),
                                                       (v.x - a.x) * (b.x - v.x) + (v.y - a.y) * (b.y - v.y))));
        }
    }
    return best;
}

void runJoinCase(const Region& R, double t, JoinType join, double ml, const std::string& name, double gr, int precision,
                 Rng& rng)
{
    ++g_joinCases;
    OffsetOptions o;
    o.check = OffsetCheck::Exact;
    o.join = join;
    o.miterLimit = ml;
    Report rep;
    const Region O = offset(R, t, o, &rep);
    const bool clean = rep.status == Status::Ok && rep.attempt == 0;
    CHECK_MSG(clean, name + ": status or attempt");
    GUARANTEE("DOJ3 miter and square offsets not Ok at attempt 0", clean ? 0.0 : 1.0, 0.0);
    const double eps = rep.eps;
    const double m = join == JoinType::Miter ? ml : 1.0;
    const C2Join cj = join == JoinType::Miter ? C2Join::Miter : C2Join::Square;
    Rings A;
    for (const Contour& c : R.contours()) {
        Ring r;
        for (const camclip::Vertex& v : c.path.v)
            r.push_back(v.p);
        A.push_back(r);
    }
    const double at = std::fabs(t);
    Rings inner, outer;
    if (t > 0) {
        inner = c2Inflate(A, at - 2 * gr, cj, C2End::Polygon, ml, precision, 1e-4);
        outer = c2Inflate(A, at + 6 * eps * m + 2 * gr, cj, C2End::Polygon, ml, precision, 1e-4);
    } else {
        inner = c2Inflate(A, -(at + 6 * eps * m + 2 * gr), cj, C2End::Polygon, ml, precision, 1e-4);
        outer = c2Inflate(A, -(at - 2 * gr), cj, C2End::Polygon, ml, precision, 1e-4);
    }
    const Paths res = O.paths();
    // DOJ2.
    const double L = offsetcheck::perimeter(R) + offsetcheck::perimeter(O);
    const double slack = L * 2 * gr;
    const double area = O.area(), ai = c2Area(inner), ao = c2Area(outer);
    CHECK_MSG(area >= ai - slack && area <= ao + slack, name + ": area outside the bracket");
    const double scale = std::max(1.0, std::fabs(ao));
    GUARANTEE("DOJ2 area below the inner bound, relative", (ai - slack - area) / scale, 0.0);
    GUARANTEE("DOJ2 area above the outer bound, relative", (area - ao - slack) / scale, 0.0);
    // DOJ1.
    const Box b = R.bounds();
    const double grow = std::max(0.0, t) * m + 1.0;
    std::vector<Point> qs;
    for (int k = 0; k < 200; ++k)
        qs.push_back(mkpt(rng.uniform(b.xmin - grow, b.xmax + grow), rng.uniform(b.ymin - grow, b.ymax + grow)));
    const double h = 4 * gr + 8 * m * eps;
    for (const Path& p : res)
        for (std::size_t i = 0; i < refSegmentCount(p); ++i) {
            const Point mm = refPointOn(p, i, 0.5), m1 = refPointOn(p, i, 0.49), m2 = refPointOn(p, i, 0.51);
            const double tx = m2.x - m1.x, ty = m2.y - m1.y, tl = std::hypot(tx, ty);
            if (!(tl > 0))
                continue;
            qs.push_back(mkpt(mm.x - h * ty / tl, mm.y + h * tx / tl));
            qs.push_back(mkpt(mm.x + h * ty / tl, mm.y - h * tx / tl));
        }
    long wrong = 0;
    for (const Point q : qs) {
        const bool inR = refWinding(res, q) != 0;
        if (insideRings(inner, q) && !inR)
            ++wrong;
        if (inR && !insideRings(outer, q))
            ++wrong;
        ++g_points;
    }
    CHECK_MSG(wrong == 0, name + ": membership outside the bracket");
    GUARANTEE("DOJ1 points outside the bracket", static_cast<double>(wrong), 0.0);
    // DOJ4.
    const std::vector<C2Node> ti = c2Tree(C2Op::Union, inner, {}, C2Fill::NonZero, precision);
    const std::vector<C2Node> to = c2Tree(C2Op::Union, outer, {}, C2Fill::NonZero, precision);
    rings::Counts c2;
    if (!rings::comparable(ti, to, res, 0.0, gr, c2))
        return;
    // Every vertex of either result is where two lines meet (offset edges, a miter or a square
    // cut): the two offset edges at a concave vertex meet at the turn, Clipper2's
    // square cut meets the edge at half the turn (its DoSquare), and a miter tip moves with its
    // edges by 1 / cos(turn / 2) <= m. Clipper2 rounds its input to the grid g and our edges are
    // within 4 eps of the exact ones, so the vertices move by those times c = 1 / sin(least turn / 2).
    const double cond = 1.0 / std::sin(0.5 * minTurn(R));
    const double tol = (4 * gr + 8 * m * eps) * cond;
    // Collinear vertices are dropped within the unconditioned 4 g + 8 m eps only: a square cut
    // of a small turn lies within d tan(turn / 4)^2 / 2 of the circle and must not be taken
    // for a straight run.
    const double flat = 4 * gr + 8 * m * eps;
    const double d = at + 4 * eps;
    const Rings same = c2Inflate(A, t > 0 ? d : -d, cj, C2End::Polygon, ml, precision, 1e-4);
    // An arc of the result (a piece of a round join left where the square cut or the miter
    // tip is tangent to it) counts by its ends; the arc itself is checked by DOJ1 and
    // by G4 and G5 in t_offset.
    ++g_joinCompared;
    std::vector<Ring> ours, theirs;
    for (const Path& p : res) {
        Ring r;
        for (const camclip::Vertex& v : p.v)
            r.push_back(v.p);
        ours.push_back(withoutCollinear(r, flat));
    }
    for (const Ring& r : same)
        theirs.push_back(withoutCollinear(r, flat));
    double worst = ours.size() == theirs.size() ? 0.0 : INFINITY;
    std::vector<std::uint8_t> used(theirs.size(), 0);
    for (const Ring& r : ours) {
        double best = INFINITY;
        std::size_t at2 = theirs.size();
        for (std::size_t j = 0; j < theirs.size(); ++j) {
            if (used[j])
                continue;
            const double dd = ringDistance(r, theirs[j]);
            if (dd < best) {
                best = dd;
                at2 = j;
            }
        }
        if (at2 < theirs.size())
            used[at2] = 1;
        worst = std::max(worst, best);
    }
    if (worst > tol && std::getenv("DOFF_DEBUG")) {
        std::printf("  t %.9g m %g cond %g\n", t, m, cond);
        for (const Ring& r : ours) {
            std::printf("  ours ring %zu:", r.size());
            for (const Point q : r)
                std::printf(" (%.9g,%.9g)", q.x, q.y);
            std::printf("\n");
        }
        for (const Ring& r : theirs) {
            std::printf("  c2 ring %zu:", r.size());
            for (const Point q : r)
                std::printf(" (%.9g,%.9g)", q.x, q.y);
            std::printf("\n");
        }
        for (const Path& p : res)
            for (const camclip::Vertex& v : p.v)
                if (v.bulge != 0.0)
                    std::printf("  arc at (%.9g,%.9g) bulge %g\n", v.p.x, v.p.y, v.bulge);
    }
    CHECK_MSG(worst <= tol, name + ": vertices differ from Clipper2's by " + std::to_string(worst) + " (tolerance " +
                                std::to_string(tol) + ")");
    GUARANTEE("DOJ4 vertex distance from Clipper2's at the distance used / (4 g + 8 m eps) c", worst / tol, 1.0);
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 8, 100);
    Rng rng(args.seed);
    const int precision = 8;
    const double gr = c2Grid(precision);
    const double e = 1e-4;
    for (long k = 0; k < args.count; ++k) {
        const double size = rng.uniform(1.0, 20.0);
        const Paths P = randomLoopWithHoles(rng, rng.range(3, 200), mkpt(rng.uniform(-20, 20), rng.uniform(-20, 20)),
                                            0.5 * size, size, rng.uniform(0.0, 0.6), rng.range(0, 3));
        const Region R = makeRegion(P);
        if (R.empty())
            continue;
        double t = std::exp(rng.uniform(std::log(1e-3), std::log(2.0 * size)));
        if (rng.uniform() < 0.5)
            t = -t;
        runCase(R, t, "F0 case " + std::to_string(k), e, gr, precision, rng);
    }
    for (long k = 0; k < args.count; ++k) {
        Paths P;
        const int f = static_cast<int>(k % 3);
        if (f == 0)
            P = {genCircle(mkpt(rng.uniform(-5, 5), rng.uniform(-5, 5)), rng.uniform(0.5, 10))};
        else if (f == 1)
            P = {genRoundedRect(mkpt(rng.uniform(-5, 5), rng.uniform(-5, 5)), rng.uniform(2, 8), rng.uniform(2, 8), rng.uniform(0.1, 1.5))};
        else
            P = genPlateWithSquareHole(rng.uniform(5, 10), rng.uniform(0.5, 3));
        const Region R = makeRegion(P);
        double t = std::exp(rng.uniform(std::log(1e-3), std::log(10.0)));
        if (rng.uniform() < 0.5)
            t = -t;
        runCase(R, t, "F1 case " + std::to_string(k), e, gr, precision, rng);
    }
    for (long k = 0; k < args.count; ++k) {
        const double size = rng.uniform(1.0, 20.0);
        // Every turn from 3 to 175 degrees: below 2.5 degrees Clipper2 miters whatever the join,
        // and above 177.4 degrees it treats the vertex as a spike (its rules #424 and #593).
        Paths P;
        for (int attempt = 0; attempt < 50; ++attempt) {
            P = randomLoopWithHoles(rng, rng.range(3, 60), mkpt(rng.uniform(-20, 20), rng.uniform(-20, 20)), 0.5 * size,
                                    size, 0.0, rng.range(0, 2));
            if (turnsWithin(P, 3.0, 175.0))
                break;
            P.clear();
        }
        if (P.empty())
            continue;
        const Region R = makeRegion(P);
        if (R.empty())
            continue;
        double t = std::exp(rng.uniform(std::log(1e-3), std::log(0.5 * size)));
        if (rng.uniform() < 0.5)
            t = -t;
        const bool miter = k % 2 == 0;
        runJoinCase(R, t, miter ? JoinType::Miter : JoinType::Square, miter ? rng.uniform(2.0, 6.0) : 2.0,
                    std::string("F2 ") + (miter ? "miter" : "square") + " case " + std::to_string(k), gr, precision, rng);
    }
    std::printf("F2 miter and square: %ld offsets, vertices compared with Clipper2's on %ld\n", g_joinCases, g_joinCompared);
    CHECK_MSG(g_joinCompared * 2 >= g_joinCases, "DOJ4 compared on at least half of the miter and square cases");
    std::printf("%ld offsets, %ld membership points; DO4 counts compared on %ld, not comparable (a feature near degenerate) "
                "on %ld\n",
                g_cases, g_points, g_countCases, g_countSkipped);
    // The rule of DO4 must leave most cases comparable, or the check says little.
    CHECK_MSG(g_countCases * 2 >= g_cases, "DO4 compared on at least half of the cases");
    return finish();
}
