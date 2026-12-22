// CamClip v1. SPDX-License-Identifier: MIT
//
// Step 4 of noding: the struts. A strut is
// a line segment of role Strut, direction 0, in no channel, between input points (exact doubles)
// or from an input point across a nearby segment. It is noded like every other segment: it gets
// a curve class and pieces (pieces.cpp), and its crossings are points of P* (noding.cpp).
//
// The input points p are the distinct points of the normalised input (Workspace::xpoint); the
// segments S are the input segments. With delta_M = 3/2 (lengths in eps):
//
//   S-a  for every two input points p != p' with |p - p'| <= delta_M: the strut [p, p'], once per
//        unordered pair.
//   S-b  for every segment S with no end within delta_M of p, 0 < dist(p, S) <= delta_M and the
//        point f of S nearest to p inside S (X11): if f is within 1 of an end of S, the strut
//        [p, P_e] to the nearer end (ties: the first end a); otherwise the crossing strut [p, E].
//
// The crossing strut. f' is the correctly rounded foot (X2, within eta = 1/45 of f), n the unit
// normal of S at f pointing away from p, in doubles, and E = f' + n / 8 in doubles. For a circle n
// is the direction from p to f' where |f' - p| >= 1/4 (then its angle is off by at most
// (1/45) / (1/4) < 0.09 rad), else the radial direction from the circle's centre computed in
// doubles (p is then within 1/4 + 1/45 of the circle, whose radius is above 1/2 since two of its
// points, f and an end, are more than 1 apart; so |p - c| > 0.2, and the centre's error, about
// 2^-50 r, is far below that). So |E - (f + n_f / 8)| is below
// 1/45 + 1/64 + 1/8 * 0.09 < 0.05, where n_f is the exact normal: E is beyond the curve by more
// than 1/8 - 0.05 > 0, within 1/4 of f, and the strut, whose ends are on the normal through p
// within 0.05 of it, crosses the curve within 0.05 of f. The checks below decide each of these
// exactly; a failure would be a kernel error (counted, and the strut dropped).
//
// Why exactly once: E and p are strictly on opposite sides of the curve of S. A segment meets a
// line at most once, so it crosses it exactly once; it meets a circle at most twice, and with one
// end inside and one outside an odd number of times, so once. The crossing X lies on S: it is
// within 1/16 of f (checked), and every point of the curve within 1/16 of f lies on S, because f
// is more than 1 from both ends and the distance from f grows along the curve from f to each end
// (an arc of at most half a turn; a line).
//
// The order of the struts is fixed: the S-a pairs in the order of their points, then the S-b end
// struts in the order of (point, segment) after removing a pair already made, then the crossing
// struts in the order of (point, segment).

#include <algorithm>
#include <cmath>
#include <vector>

#include "arr/noding.h"
#include "geom/arcmath.h"

#include "core/threadstate.h"

namespace camclip {
namespace detail {

namespace {

const XLen kReach{3, -1};      // delta_M = 3/2
const XLen kOne{1, 0};
const XLen kQuarter{1, -2};
const XLen kSixteenth{1, -4};

// True only where dist(p, S) > d for certain, in doubles: then S-b makes no strut of (p, S), as
// the exact tests below would find (an end of S within delta_M of p is within d of p; otherwise
// dist(p, S) > d fails the X11 test or the foot is not interior). A segment of at most half a turn
// lies between its chord and the parallel at its sagitta s = |bulge| |b - a| / 2, on the side of
// the bulge (a line: s = 0). With h the signed distance of p from the chord's line, left of a -> b
// positive, and the arc to the right for bulge > 0, p is farther than d from S where h > d (or
// h > s + d) on one side or h < -(s + d) (or h < -d) on the other. Compared without the division,
// as c = h |b - a| against (s + d) |b - a| = |bulge| L2 / 2 + d L: each rounded value is within
// a few units in the last place of its exact value, and both sides carry a relative margin of
// 2^-30 and an absolute one of 2^-1000, far above those errors (underflow included).
bool farFromSegment(Point p, const XSeg& S, double d)
{
    const double dx = S.b.x - S.a.x, dy = S.b.y - S.a.y;
    const double qx = p.x - S.a.x, qy = p.y - S.a.y;
    const double c = dx * qy - dy * qx;
    const double cErr = 0x1p-30 * (std::fabs(dx * qy) + std::fabs(dy * qx)) + 0x1p-1000;
    const double L2 = dx * dx + dy * dy;
    const double L = std::sqrt(L2);
    const double ab = std::fabs(S.bulge);
    const double near = (1.0 + 0x1p-30) * d * L + 0x1p-1000;               // d |b - a|, rounded up
    const double far = (1.0 + 0x1p-30) * (0.5 * ab * L2 + d * L) + 0x1p-1000;   // (s + d) |b - a|
    if (!std::isfinite(c) || !std::isfinite(far))
        return false;
    // The side of the bulge: right (h < 0) for bulge > 0, left for bulge < 0.
    const double hiLim = S.bulge < 0.0 ? far : near;    // h above this: far
    const double loLim = S.bulge > 0.0 ? far : near;    // h below minus this: far
    return c - cErr > hiLim || c + cErr < -loLim;
}

Box pointBox(Point p)
{
    Box b;
    b.xmin = b.xmax = p.x;
    b.ymin = b.ymax = p.y;
    return b;
}

// The double E of a crossing strut from p across S (curve C, p on side `side` of it, foot f),
// and the exact checks of the strut rules. False if a check fails.
bool crossingStrut(XKernel K, const XSeg& S, const XCurve& C, Point p, int side, const XPoint& f, double eps, Point& E)
{
    const Point fr = xRoundPoint(f, eps);
    if (!finite(fr))
        return false;
    Point n;
    if (S.bulge == 0.0) {
        const Point d = sub(S.b, S.a);
        const double L = norm(d);
        // Right of a -> b is (dy, -dx); p left of the line (side > 0) looks to the right.
        const Point r = pt(d.y / L, -d.x / L);
        n = side > 0 ? r : pt(-r.x, -r.y);
    } else {
        const Point w = sub(fr, p);
        const double lw = norm(w);
        if (lw >= 0.25 * eps) {
            n = pt(w.x / lw, w.y / lw);
        } else {
            const Point d = sub(S.b, S.a);
            const double k = (1.0 - S.bulge * S.bulge) / (4.0 * S.bulge);
            const Point c = pt(0.5 * S.a.x + 0.5 * S.b.x - k * d.y, 0.5 * S.a.y + 0.5 * S.b.y + k * d.x);
            const Point u0 = sub(p, c);
            const double lu = norm(u0);
            const Point u = pt(u0.x / lu, u0.y / lu);
            // side < 0: p inside the circle, so away from p is outwards.
            n = side < 0 ? u : pt(-u.x, -u.y);
        }
    }
    const double h = 0.125 * eps;
    E = pt(fr.x + h * n.x, fr.y + h * n.y);
    if (!finite(E))
        return false;
    const XPoint xe = XPoint::at(E);
    if (xConditionSign(C, xe) != -side)
        return false;                                   // not strictly across the curve
    if (xDistanceCompare(K, xe, f, kQuarter, eps) > 0)
        return false;                                   // |E - f| > 1/4
    XPiece strut;
    strut.curve = XCurve::segment(p, E, 0.0);
    strut.half = 0;
    strut.s = XPoint::at(p);
    strut.e = xe;
    XPoint X[2];
    const int m = xCurvesMeet(strut.curve, C, X);
    int on = 0, which = -1;
    for (int k = 0; k < m; ++k) {
        if (xOnPiece(strut, X[k])) {
            ++on;
            which = k;
        }
    }
    if (on != 1)
        return false;
    return xDistanceCompare(K, X[which], f, kSixteenth, eps) <= 0;
}

} // namespace

void buildStruts(Workspace& ws)
{
    const double eps = ws.stats.eps;
    ws.xstrut.clear();
    const std::size_t np = ws.xpoint.size();
    const std::size_t nin = static_cast<std::size_t>(ws.xinputSegs);
    if (!(eps > 0.0) || np == 0)
        return;
    // The queries take boxes grown by delta_M and a margin far above the rounding of a
    // coordinate (eps / 64): every point or segment within delta_M is found.
    const double reach = 1.5 * eps + 0.125 * eps;
    const XKernel K = xKernelOfThread();      // this thread's kernel, found once
    // Kept with their capacity per thread (a warm run allocates nothing).
    struct Scratch {
        std::vector<XStrut> pairsA, ends, cross;
        std::vector<std::pair<std::int32_t, std::int32_t>> seen, cand;
        BoxTree points;
    };
    Scratch& scratch = perThread<Scratch>();
    std::vector<XStrut>& pairsA = scratch.pairsA;
    std::vector<XStrut>& ends = scratch.ends;
    std::vector<XStrut>& cross = scratch.cross;
    pairsA.clear();
    ends.clear();
    cross.clear();
    // The candidates are the pairs each query of a grown box would find, made by one walk of two
    // trees (BoxTree::join) and taken in the order of the queries: by point,
    // then by the number of what was found.
    std::vector<std::pair<std::int32_t, std::int32_t>>& cand = scratch.cand;

    // S-a.
    ws.xbox.resize(np);
    for (std::size_t i = 0; i < np; ++i)
        ws.xbox[i] = pointBox(ws.xpoint[i].p);
    BoxTree& points = scratch.points;
    points.build(ws.xbox);
    cand.clear();
    // Every pair once: boxes grown by half the reach each, which finds every pair within
    // delta_M (the margin of reach, eps / 8, is far above the rounding of the boxes).
    points.selfJoin(0.5 * reach, [&cand](std::int32_t i, std::int32_t j) { cand.emplace_back(i, j); });
    sortPairs(ws, cand, np);
    for (const auto& c : cand) {
        const std::size_t i = static_cast<std::size_t>(c.first);
        const std::int32_t j = c.second;
        const Point pj = ws.xpoint[static_cast<std::size_t>(j)].p;
        if (xDistanceCompare(K, XPoint::at(ws.xpoint[i].p), XPoint::at(pj), kReach, eps) > 0)
            continue;
        XStrut t;
        t.rule = StrutPoints;
        t.from = static_cast<std::int32_t>(i);
        t.to = j;
        t.p = ws.xpoint[i].p;
        t.q = pj;
        pairsA.push_back(t);
    }

    // S-b.
    if (nin > 0) {
        ws.xbox.resize(nin);
        for (std::size_t s = 0; s < nin; ++s)
            ws.xbox[s] = ws.xseg[s].box;
        ws.xtree.build(ws.xbox);            // buildClasses keeps it when its boxes are these
        cand.clear();
        points.join(ws.xtree, reach, [&cand](std::int32_t i, std::int32_t s) { cand.emplace_back(i, s); });
        sortPairs(ws, cand, np);
        for (const auto& c : cand) {
            const std::size_t i = static_cast<std::size_t>(c.first);
            const std::int32_t si = c.second;
            const Point p = ws.xpoint[i].p;
            const XPoint P = XPoint::at(p);
            {
                const XSeg& S = ws.xseg[static_cast<std::size_t>(si)];
                ++ws.stats.strutCandidates;
                // Decided without the kernel where certain: p an end of S (distance 0, S-a covers
                // it), or p farther than delta_M from S (no strut).
                if (same(p, S.a) || same(p, S.b) || farFromSegment(p, S, 1.5 * eps))
                    continue;
                if (xDistanceCompare(K, P, XPoint::at(S.a), kReach, eps) <= 0 ||
                    xDistanceCompare(K, P, XPoint::at(S.b), kReach, eps) <= 0)
                    continue;                                   // S-a covers it
                const XCurve C = XCurve::segment(S.a, S.b, S.bulge);
                if (!xFootInterior(C, p))
                    continue;
                if (xSegmentDistanceCompare(C, P, kReach, eps) > 0)
                    continue;
                const int side = xConditionSign(C, P);
                if (side == 0)
                    continue;                                   // p on S: a common point already
                const XPoint f = XPoint::foot(C, p, 1);
                const bool nearA = xDistanceCompare(K, f, XPoint::at(S.a), kOne, eps) <= 0;
                const bool nearB = xDistanceCompare(K, f, XPoint::at(S.b), kOne, eps) <= 0;
                XStrut t;
                t.from = static_cast<std::int32_t>(i);
                t.target = si;
                t.p = p;
                if (nearA || nearB) {
                    bool toA = nearA;
                    if (nearA && nearB)
                        toA = xConditionSign(XCurve::bisector(S.a, 0, S.b, 0, eps), f) <= 0;
                    t.rule = StrutEnd;
                    t.to = toA ? S.pa : S.pb;
                    t.q = toA ? S.a : S.b;
                    ends.push_back(t);
                    continue;
                }
                Point E;
                if (!crossingStrut(K, S, C, p, side, f, eps, E)) {
                    // A strut the proof says exists and the code cannot make: a kernel error,
                    // which fails the run, never a silent drop.
                    ++ws.stats.strutFailures;
                    ++ws.stats.kernelErrors;
                    continue;
                }
                t.rule = StrutCross;
                t.q = E;
                cross.push_back(t);
            }
        }
    }

    // One strut per unordered pair of input points.
    auto key = [](const XStrut& t) {
        return std::make_pair(std::min(t.from, t.to), std::max(t.from, t.to));
    };
    std::vector<std::pair<std::int32_t, std::int32_t>>& made = ws.xscratchPairs;
    made.clear();
    for (const XStrut& t : pairsA)
        made.push_back(key(t));                         // sorted and distinct by construction
    std::vector<std::pair<std::int32_t, std::int32_t>>& seen = scratch.seen;
    seen.clear();
    for (const XStrut& t : pairsA)
        ws.xstrut.push_back(t);
    for (const XStrut& t : ends) {
        const auto k = key(t);
        if (std::binary_search(made.begin(), made.end(), k))
            continue;
        const auto it = std::lower_bound(seen.begin(), seen.end(), k);
        if (it != seen.end() && *it == k)
            continue;
        seen.insert(it, k);
        ws.xstrut.push_back(t);
    }
    for (const XStrut& t : cross)
        ws.xstrut.push_back(t);

    // Their segments.
    const double margin = 0.125 * eps;
    for (std::size_t k = 0; k < ws.xstrut.size(); ++k) {
        XStrut& t = ws.xstrut[k];
        if (t.rule == StrutPoints)
            ++ws.stats.strutPoints;
        else if (t.rule == StrutEnd)
            ++ws.stats.strutEnds;
        else
            ++ws.stats.strutCrossings;
        XSeg s;
        s.a = t.p;
        s.b = t.q;
        s.bulge = 0.0;
        s.path = -1;
        s.seg = static_cast<std::int32_t>(k);
        s.pa = t.from;
        s.pb = t.to;
        s.va = ws.xpoint[static_cast<std::size_t>(t.from)].vertex;
        s.vb = t.to >= 0 ? ws.xpoint[static_cast<std::size_t>(t.to)].vertex : -1;
        s.channel = 0;
        s.role = Strut;
        s.box = xSegmentBox(s.a, s.b, 0.0, margin);
        t.seg = static_cast<std::int32_t>(ws.xseg.size());
        ws.xseg.push_back(s);
    }
}

void weldStrutEnds(Workspace& ws)
{
    for (const XStrut& t : ws.xstrut) {
        if (t.rule != StrutCross)
            continue;
        ws.xseg[static_cast<std::size_t>(t.seg)].vb = weldExact(ws, t.q, VertexStrut, -1, nullptr);
    }
}

} // namespace detail
} // namespace camclip
