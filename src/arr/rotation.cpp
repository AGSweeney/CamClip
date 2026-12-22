// CamClip v1. SPDX-License-Identifier: MIT
//
// The rotation system (Theorem 3).
// Near a vertex v the only primitives of the live edges are their spokes at v (K1), which
// are segments on pairwise different rays from v (K5). So the counter-clockwise order of the edges
// around v in the plane embedding of the drawings is the angular order of their joints about v,
// decided exactly by X8 (xAngleCompare). The order is stored from the direction (1, 0) on; as a
// cyclic order it is the rotation at v. A vertex of degree 1 or 2 needs no comparison.

#include <algorithm>
#include <cmath>
#include <limits>

#include "arr/noding.h"
#include "arr/topology.h"

namespace camclip {
namespace detail {

namespace {

// The sign of the x (axis 0) or y (axis 1) coordinate of A minus that of B, exactly (X7 on a
// piece along the axis: its order is the order of that coordinate).
int axisSign(const XPoint& A, const XPoint& B, int axis)
{
    XPiece h;
    h.curve = XCurve::segment(Point{0.0, 0.0}, axis == 0 ? Point{1.0, 0.0} : Point{0.0, 1.0}, 0.0);
    h.half = 0;
    h.s = XPoint::at(Point{0.0, 0.0});
    h.e = XPoint::at(axis == 0 ? Point{1.0, 0.0} : Point{0.0, 1.0});
    return xComparePosition(h, A, B);
}

} // namespace

int xCoordSign(const XPoint& A, const XPoint& B, int axis) { return axisSign(A, B, axis); }

XPoint fanDirectionPoint(const Workspace& ws, std::int32_t id)
{
    // The spoke of an edge end at v runs from v to its joint, a point of the edge's piece other
    // than v (v is interior to its cell, the joint on the cell's boundary). On a line piece whose
    // end is v itself, with the edge leaving v along the piece (end 0 at s) or arriving at it
    // (end 1 at e; an edge runs along its piece from v0 to v1), the joint lies on the open
    // segment towards the piece's other end: the spoke and the segment to that end are on one
    // ray from v. That end is a double, and every angular comparison of the ray gives the same
    // answer.
    const std::int32_t e = id / 2, end = id % 2;
    const Edge& E = ws.arr.edge[static_cast<std::size_t>(e)];
    const XPiece& P = ws.xpiece[static_cast<std::size_t>(E.piece)].x;
    if (P.curve.kind == XCurve::Kind::Segment && P.curve.bulge == 0.0 && P.s.kind == XPoint::Kind::Double &&
        P.e.kind == XPoint::Kind::Double) {
        const Point vp = ws.arr.vertex[static_cast<std::size_t>(end == 0 ? E.v0 : E.v1)].p;
        if (end == 0 && vp.x == P.s.p.x && vp.y == P.s.p.y)
            return XPoint::at(P.e.p);
        if (end == 1 && vp.x == P.e.p.x && vp.y == P.e.p.y)
            return XPoint::at(P.s.p);
    }
    return edgeJoint(ws, e, end);
}

int primRayCross(const XPrim& p, bool reversed, Point y, int* side)
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    return primRayCrossHint(p, reversed, y, nan, nan, side);
}

namespace {

// The sign of x(A) - x(B), given the doubles nearest to them (hA, hB; NaN: none). Rounding to
// nearest is monotone, so hA < hB implies x(A) < x(B) and hA > hB implies x(A) > x(B); only equal
// roundings are decided exactly (X7). X2 flushes a magnitude below eps 2^-600 to +0.0, which is
// not monotone against a double in that range: a hint of 0 is never used.
int xSignHint(const XPoint& A, double hA, const XPoint& B, double hB)
{
    if (hA == 0.0 || hB == 0.0)
        return axisSign(A, B, 0);
    if (hA < hB)
        return -1;
    if (hA > hB)
        return 1;
    return axisSign(A, B, 0);
}

double exactX(const XPoint& P)
{
    return P.kind == XPoint::Kind::Double ? P.p.x : std::numeric_limits<double>::quiet_NaN();
}

} // namespace

int primRayCrossHint(const XPrim& p, bool reversed, Point y, double h0, double h1, int* side)
{
    // The two ends of the primitive in the order it is stored: (v, b) for a spoke, (s, e) for a
    // part. A spoke is run from v to b unless reversed; a part from s to e.
    XPoint P0, P1;
    if (p.kind == XPrim::Kind::Spoke) {
        P0 = XPoint::at(p.v);
        P1 = p.b;
    } else {
        P0 = p.piece.s;
        P1 = p.piece.e;
    }
    if (std::isnan(h0))
        h0 = exactX(P0);
    if (std::isnan(h1))
        h1 = exactX(P1);
    *side = 0;
    const XPoint Y = XPoint::at(y);
    // A quick rejection: y.x certainly outside the closed range of the two ends.
    if (!std::isnan(h0) && !std::isnan(h1) && h0 != 0.0 && h1 != 0.0 && y.x != 0.0 &&
        ((y.x < h0 && y.x < h1) || (y.x > h0 && y.x > h1))) {
        xKernelShortcut(XFamily::X9);      // a decision of X9, counted; an injected error is counted too
        return 0;
    }
    const int dx = xSignHint(P1, h1, P0, h0);
    if (dx == 0)
        return 0;                          // vertical: never met by a vertical ray
    const XPoint& L = dx > 0 ? P0 : P1;
    const XPoint& R = dx > 0 ? P1 : P0;
    const double hL = dx > 0 ? h0 : h1, hR = dx > 0 ? h1 : h0;
    if (xSignHint(Y, y.x, L, hL) < 0 || xSignHint(Y, y.x, R, hR) >= 0)
        return 0;                          // y.x outside the half-open range [L.x, R.x)
    const int below = xBelow(p, y);
    *side = below == 0 ? 2 : below;
    return reversed ? -dx : dx;            // +1: run left to right along the edge
}

std::int32_t downWedgeEntry(const Workspace& ws, std::int32_t v)
{
    const Arrangement& arr = ws.arr;
    const std::int32_t f0 = arr.fanStart[static_cast<std::size_t>(v)];
    const std::int32_t f1 = arr.fanStart[static_cast<std::size_t>(v) + 1];
    if (f1 <= f0)
        return -1;
    const Point vp = arr.vertex[static_cast<std::size_t>(v)].p;
    // The entries whose direction comes at or before (0, -1) counter-clockwise from (1, 0) are a
    // prefix of the fan (it is sorted by the same order, X8). The wedge that holds the direction
    // just counter-clockwise of straight down begins at the last of them (cyclically).
    std::int32_t lo = f0, hi = f1;           // the first entry after (0, -1) is in [lo, hi]
    while (lo < hi) {
        const std::int32_t mid = lo + (hi - lo) / 2;
        const std::int32_t id = arr.fan[static_cast<std::size_t>(mid)];
        if (xAngleCompareDirection(vp, fanDirectionPoint(ws, id), Point{0.0, -1.0}) <= 0)
            lo = mid + 1;
        else
            hi = mid;
    }
    return lo == f0 ? f1 - 1 : lo - 1;
}

void computeRotation(Workspace& ws)
{
    Arrangement& arr = ws.arr;
    const std::size_t nv = arr.vertex.size();
    arr.fanStart.assign(nv + 1, 0);
    arr.fan.clear();
    for (const Edge& E : arr.edge) {
        if (E.flags & EdgeRemoved)
            continue;
        ++arr.fanStart[static_cast<std::size_t>(E.v0) + 1];
        ++arr.fanStart[static_cast<std::size_t>(E.v1) + 1];
    }
    for (std::size_t v = 0; v < nv; ++v)
        arr.fanStart[v + 1] += arr.fanStart[v];
    arr.fan.resize(static_cast<std::size_t>(arr.fanStart[nv]));
    std::vector<std::int32_t>& fill = ws.fanScratch;
    fill.assign(arr.fanStart.begin(), arr.fanStart.end() - 1);
    for (std::size_t e = 0; e < arr.edge.size(); ++e) {
        const Edge& E = arr.edge[e];
        if (E.flags & EdgeRemoved)
            continue;
        const std::int32_t id = static_cast<std::int32_t>(e);
        arr.fan[static_cast<std::size_t>(fill[static_cast<std::size_t>(E.v0)]++)] = 2 * id;
        arr.fan[static_cast<std::size_t>(fill[static_cast<std::size_t>(E.v1)]++)] = 2 * id + 1;
    }
    // The rays of a fan in long double, found once per end (xRayOf): most comparisons are decided
    // by them, each counted as the decision of X8 it is; the rest by xAngleCompare.
    const XKernel K = xKernelOfThread();
    std::vector<XRay>& ray = ws.fanRay;
    ray.resize(2 * arr.edge.size());
    auto compare = [&ws, &ray, K](Point vp, std::int32_t p, std::int32_t q) {
        const int c = xAngleOrderOfRays(ray[static_cast<std::size_t>(p)], ray[static_cast<std::size_t>(q)]);
        if (c != kRayOrderUnknown)
            return xKernelShortcut(K, XFamily::X8) ? c : 0;
        return xAngleCompare(vp, fanDirectionPoint(ws, p), fanDirectionPoint(ws, q));
    };
    for (std::size_t v = 0; v < nv; ++v) {
        const auto first = arr.fan.begin() + arr.fanStart[v], last = arr.fan.begin() + arr.fanStart[v + 1];
        if (last - first < 2)
            continue;
        const Point vp = arr.vertex[v].p;
        if (last - first > 2)
            for (auto it = first; it != last; ++it)
                xRayOf(K, vp, fanDirectionPoint(ws, *it), ray[static_cast<std::size_t>(*it)]);
        if (last - first == 2) {
            // Two ends: one comparison gives the order and the tie check of K5.
            ++ws.stats.fanComparisons;
            const int c = xAngleCompare(vp, fanDirectionPoint(ws, *first), fanDirectionPoint(ws, *(first + 1)));
            if (c > 0 || (c == 0 && *(first + 1) < *first))
                std::iter_swap(first, first + 1);
            if (c == 0)
                ++ws.stats.fanTies;
            continue;
        }
        xSort(first, last, [&ws, &compare, vp](std::int32_t p, std::int32_t q) {
            ++ws.stats.fanComparisons;
            const int c = compare(vp, p, q);
            return c != 0 ? c < 0 : p < q;
        });
        // K5: no two ends on one ray (counted; Theorem 1 says never).
        for (auto it = first; it + 1 < last; ++it)
            if (compare(vp, *it, *(it + 1)) == 0)
                ++ws.stats.fanTies;
    }
}

} // namespace detail
} // namespace camclip
