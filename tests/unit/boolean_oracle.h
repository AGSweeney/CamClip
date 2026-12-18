// CamClip v1. SPDX-License-Identifier: MIT
//
// Checks shared by the tests of the booleans (t_boolean, p_boolean, t_clip_ref,
// d_boolean). Everything here answers from the input by the oracles of tests/support (ray-cast
// winding numbers and brute-force distances in long double) and the exact I1 oracle; nothing
// calls the arrangement.
//
//   op        the operation on two memberships.
//   P4        the structure of a result (I1 to I6, G12):
//             loops closed, I1 exactly (region_i1_oracle.h), |bulge| <= 1, no chord at or under
//             eps / 2, orientation by depth, the tree against the ancestors, the start vertex,
//             pre-order and sibling order, no sliver without a loop inside it.
//   G3        membership of points (random, and 8 eps beside the middle of every input and output
//             segment) against the operation on the ray-cast windings of the inputs; the measured
//             worst case is the largest distance from the input of a point classified against the
//             operation (bound 4 eps: beyond it, a point must be classified right). And every
//             point of the result boundary (the ends, the middle and 8 more points of every output
//             segment) within 4 eps of an input curve; the measured worst case is the largest
//             distance.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include "camclip/boolean.h"
#include "camclip/measure.h"
#include "check.h"
#include "gen.h"
#include "oracle.h"
#include "region_i1_oracle.h"

namespace boolcheck {

using namespace camclip;
using namespace camclip::test;

inline bool op(BoolOp o, bool a, bool b)
{
    switch (o) {
    case BoolOp::Union: return a || b;
    case BoolOp::Intersection: return a && b;
    case BoolOp::Difference: return a && !b;
    case BoolOp::Xor: return a != b;
    }
    return false;
}

inline const char* opName(BoolOp o)
{
    switch (o) {
    case BoolOp::Union: return "union";
    case BoolOp::Intersection: return "intersection";
    case BoolOp::Difference: return "difference";
    case BoolOp::Xor: return "xor";
    }
    return "?";
}

inline bool lexLessP(Point a, Point b) { return a.x < b.x || (a.x == b.x && a.y < b.y); }

// ---- P4.

struct P4Counts {
    long closed = 0, simple = 0, repeated = 0, bulge = 0, shortSeg = 0, orient = 0, tree = 0, start = 0, order = 0,
         g12 = 0;
    long pairs = 0, slivers = 0, regions = 0;
    long faults() const { return closed + simple + repeated + bulge + shortSeg + orient + tree + start + order + g12; }
};

inline void checkStructure(const Region& R, double eps, P4Counts& c)
{
    using L = long double;
    ++c.regions;
    const std::size_t n = R.size();
    for (std::size_t i = 0; i < n; ++i) {
        const Contour& C = R[i];
        const Path& P = C.path;
        if (!P.closed || P.v.size() < 2) {
            ++c.closed;
            continue;
        }
        for (std::size_t j = 0; j < P.v.size(); ++j) {
            const auto& v = P.v[j];
            if (!(std::fabs(v.bulge) <= 1.0))
                ++c.bulge;
            const Point q = P.v[(j + 1) % P.v.size()].p;
            const L dx = static_cast<L>(q.x) - v.p.x, dy = static_cast<L>(q.y) - v.p.y;
            if (!(dx * dx + dy * dy > static_cast<L>(eps) * eps / 4))
                ++c.shortSeg;
            if (j > 0 && !lexLessP(P.v[0].p, v.p))
                ++c.start;
        }
        const long double A = refArea(P), Lg = refLength(P);
        if ((C.depth % 2 == 0) != (A > 0))
            ++c.orient;
        if (!(std::fabs(A) > static_cast<long double>(eps) * Lg)) {
            ++c.slivers;
            if (R.children(static_cast<int>(i)).empty())
                ++c.g12;
        }
        if (C.parent >= 0) {
            if (C.parent >= static_cast<int>(i) || R[static_cast<std::size_t>(C.parent)].depth + 1 != C.depth)
                ++c.tree;
        } else if (C.depth != 0)
            ++c.tree;
        for (std::size_t k = 0; k < n; ++k) {
            if (k == i)
                continue;
            const Path& D = R[k].path;
            // Only loops whose boxes nest can nest.
            const Box& bc = C.bounds;
            const Box& bd = R[k].bounds;
            const bool canNest = bd.xmin <= bc.xmin && bd.ymin <= bc.ymin && bc.xmax <= bd.xmax && bc.ymax <= bd.ymax;
            bool ancestor = false;
            for (int a = C.parent; a >= 0; a = R[static_cast<std::size_t>(a)].parent)
                if (static_cast<std::size_t>(a) == k)
                    ancestor = true;
            if (!canNest) {
                if (ancestor)
                    ++c.tree;
                continue;
            }
            int w = 0;
            bool found = false;
            for (const auto& v : P.v)
                if (refDistance(D, v.p) > 0) {
                    w = refWinding(D, v.p);
                    found = true;
                    break;
                }
            if (!found)
                continue;
            if ((w != 0) != ancestor)
                ++c.tree;
        }
    }
    for (std::size_t i = 1; i < n; ++i) {
        const int p = R[i].parent;
        bool ok = false;
        for (int a = static_cast<int>(i) - 1; a >= -1; a = a >= 0 ? R[static_cast<std::size_t>(a)].parent : -2) {
            if (a == p) {
                ok = true;
                break;
            }
            if (a < 0)
                break;
        }
        if (!ok)
            ++c.order;
        for (std::size_t k = i; k-- > 0;)
            if (R[k].parent == p) {
                if (lexLessP(R[i].path.v[0].p, R[k].path.v[0].p))
                    ++c.order;
                break;
            }
    }
    i1oracle::Result s;
    i1oracle::check(R, s);
    c.simple += s.bad;
    c.repeated += s.repeated;
    c.pairs += s.pairs;
}

// ---- G3.

struct G3Stats {
    long points = 0;              // points classified (on no loop)
    long beyond = 0;              // of them farther than 4 eps from every input curve
    long wrong = 0;               // of those: classified against the operation (G3: 0)
    long near = 0;                // points within 4 eps classified against it (allowed)
    double worstWrong = 0.0;      // largest input distance of a point classified against it, in eps
    long boundaryPoints = 0;
    double worstBoundary = 0.0;   // largest distance of a result boundary point from the input, in eps
};

inline long double distanceToAll(const Paths& a, const Paths& b, Point q)
{
    long double d = a.empty() ? INFINITY : refDistance(a, q);
    if (!b.empty())
        d = std::min(d, refDistance(b, q));
    return d;
}

// The membership test of one point q: the operation on the windings of a and b (closed loops of
// the operands; loose paths with a fill rule: rule0 and rule1 decide) against the result loops.
template <class Inside>
inline void classify(const Paths& a, const Paths& b, const Paths& res, double eps, Point q, Inside inside,
                     G3Stats& s, std::string* fault)
{
    const long double dIn = distanceToAll(a, b, q);
    if (!(dIn > 0))
        return;
    if (!res.empty() && !(refDistance(res, q) > 0))
        return;
    ++s.points;
    const bool want = inside(q);
    const bool got = !res.empty() && refWinding(res, q) != 0;
    const double d = static_cast<double>(dIn / eps);
    if (d > 4.0)
        ++s.beyond;
    if (got != want) {
        s.worstWrong = std::max(s.worstWrong, d);
        if (d > 4.0) {
            ++s.wrong;
            if (fault && fault->empty()) {
                char buf[200];
                std::snprintf(buf, sizeof buf, "point (%.17g, %.17g) %.3g eps from the input: result %d, operation %d", q.x, q.y,
                              d, got ? 1 : 0, want ? 1 : 0);
                *fault = buf;
            }
        } else {
            ++s.near;
        }
    }
}

inline Point sidePoint(const Path& P, std::size_t seg, double off, int side)
{
    const Point m = refPointOn(P, seg, 0.5);
    const Point a = refPointOn(P, seg, 0.49), b = refPointOn(P, seg, 0.51);
    const double tx = b.x - a.x, ty = b.y - a.y, tl = std::hypot(tx, ty);
    if (!(tl > 0))
        return m;
    return Point{m.x - side * ty / tl * off, m.y + side * tx / tl * off};
}

// G3 on one result: random points in the box of everything, points 8 eps beside the middle of
// every input and output segment, and the result boundary sampled against the input.
template <class Inside>
inline void g3(const Paths& a, const Paths& b, const Region& R, double eps, Rng& rng, int randomPoints, Inside inside,
               G3Stats& s, std::string* fault)
{
    const Paths res = R.paths();
    Box box = bounds(a);
    const Box bb = bounds(b);
    if (box.empty())
        box = bb;
    else if (!bb.empty()) {
        box.xmin = std::min(box.xmin, bb.xmin);
        box.ymin = std::min(box.ymin, bb.ymin);
        box.xmax = std::max(box.xmax, bb.xmax);
        box.ymax = std::max(box.ymax, bb.ymax);
    }
    if (box.empty())
        return;
    const double mx = 0.05 * (box.xmax - box.xmin), my = 0.05 * (box.ymax - box.ymin);
    for (int i = 0; i < randomPoints; ++i) {
        const Point q{rng.uniform(box.xmin - mx, box.xmax + mx), rng.uniform(box.ymin - my, box.ymax + my)};
        classify(a, b, res, eps, q, inside, s, fault);
    }
    for (const Paths* ps : {&a, &b, &res})
        for (const Path& P : *ps)
            for (std::size_t i = 0; i < refSegmentCount(P); ++i)
                for (int side : {-1, 1})
                    classify(a, b, res, eps, sidePoint(P, i, 8.0 * eps, side), inside, s, fault);
    for (const Path& P : res)
        for (std::size_t i = 0; i < P.v.size(); ++i)
            for (int k = 0; k <= 10; ++k) {
                const Point q = refPointOn(P, i, k / 10.0);
                const double d = static_cast<double>(distanceToAll(a, b, q) / eps);
                ++s.boundaryPoints;
                s.worstBoundary = std::max(s.worstBoundary, d);
            }
}

// The windings of two regions' loops under an operation.
struct RegionOp {
    const Paths* a;
    const Paths* b;
    BoolOp o;
    bool operator()(Point q) const
    {
        const bool ia = !a->empty() && refWinding(*a, q) != 0;
        const bool ib = !b->empty() && refWinding(*b, q) != 0;
        return op(o, ia, ib);
    }
};

inline double perimeter(const Region& R)
{
    long double L = 0;
    for (const Contour& C : R.contours())
        L += refLength(C.path);
    return static_cast<double>(L);
}

inline bool sameBitsD(double x, double y) { return std::memcmp(&x, &y, sizeof x) == 0; }

inline bool sameRegion(const Region& a, const Region& b)
{
    if (a.size() != b.size() || a.status() != b.status() || !sameBitsD(a.tolerance(), b.tolerance()))
        return false;
    for (std::size_t i = 0; i < a.size(); ++i) {
        const Path& pa = a[i].path;
        const Path& pb = b[i].path;
        if (pa.v.size() != pb.v.size() || a[i].parent != b[i].parent || a[i].depth != b[i].depth)
            return false;
        for (std::size_t j = 0; j < pa.v.size(); ++j)
            if (!sameBitsD(pa.v[j].p.x, pb.v[j].p.x) || !sameBitsD(pa.v[j].p.y, pb.v[j].p.y) ||
                !sameBitsD(pa.v[j].bulge, pb.v[j].bulge))
                return false;
    }
    return true;
}

// The same loops, bit for bit, ignoring status and tolerance.
inline bool sameLoops(const Region& a, const Region& b)
{
    if (a.size() != b.size())
        return false;
    for (std::size_t i = 0; i < a.size(); ++i) {
        const Path& pa = a[i].path;
        const Path& pb = b[i].path;
        if (pa.v.size() != pb.v.size() || a[i].parent != b[i].parent || a[i].depth != b[i].depth)
            return false;
        for (std::size_t j = 0; j < pa.v.size(); ++j)
            if (!sameBitsD(pa.v[j].p.x, pb.v[j].p.x) || !sameBitsD(pa.v[j].p.y, pb.v[j].p.y) ||
                !sameBitsD(pa.v[j].bulge, pb.v[j].bulge))
                return false;
    }
    return true;
}

} // namespace boolcheck
