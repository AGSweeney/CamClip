// CamClip v1. SPDX-License-Identifier: MIT
//
// Checks shared by the tests of the offsets (t_offset, p_offset, d_offset,
// r_offset_accuracy). The distances are those of tests/support/oracle.cpp (long double, from the
// definitions, no library code); the reference offset is built with the booleans.
//
//   SourceDistance   the distance from a point to the boundary of a set of loops, brute force
//                    over the segments whose boxes come near the point (a bucket grid of the
//                    test's own, so that drawings of 20,000 segments can be sampled): the exact
//                    minimum of refDistance over every segment within the search radius, or
//                    the search radius itself when none is that near.
//   P9               every result segment sampled at its ends, its middle and 8 more points
//                    (t = k / 10); each distance to the source boundary, minus |delta|, against
//                    [lo, hi] in units of eps.
//   offsetReference  the strip and sector union at distance d, by makeRegion and a
//                    boolean (the oracle of the offsets, chained to the booleans).
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#include "camclip/boolean.h"
#include "camclip/measure.h"
#include "camclip/offset.h"
#include "oracle.h"

namespace offsetcheck {

// The working type of this oracle: long double where it is hardware, else double (real.h).
using camclip::test::HwLd;

// The oracle's arc and distance (oracle.h) in HwLd.
inline bool refArc(const camclip::Path& path, std::size_t seg, HwLd& cx, HwLd& cy, HwLd& radius, HwLd& startAngle,
                   HwLd& sweep)
{
    long double c[5];
    if (!camclip::test::refArc(path, seg, c[0], c[1], c[2], c[3], c[4]))
        return false;
    cx = static_cast<HwLd>(c[0]);
    cy = static_cast<HwLd>(c[1]);
    radius = static_cast<HwLd>(c[2]);
    startAngle = static_cast<HwLd>(c[3]);
    sweep = static_cast<HwLd>(c[4]);
    return true;
}
inline HwLd refDistanceHw(const camclip::Path& path, camclip::Point p)
{
    return static_cast<HwLd>(camclip::test::refDistance(path, p));
}

using namespace camclip;
using namespace camclip::test;

inline Point mkpt(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

// The box of one segment (ends, and the axis extremes of an arc that lie on it), from the
// oracle's centre form.
inline Box segBox(const Path& P, std::size_t i)
{
    const Point a = P.v[i].p, b = P.v[(i + 1) % P.v.size()].p;
    Box bx;
    bx.xmin = std::min(a.x, b.x);
    bx.xmax = std::max(a.x, b.x);
    bx.ymin = std::min(a.y, b.y);
    bx.ymax = std::max(a.y, b.y);
    HwLd cx, cy, r, a0, sw;
    if (refArc(P, i, cx, cy, r, a0, sw)) {
        const HwLd pi = static_cast<HwLd>(3.141592653589793238462643383279502884L);
        for (int k = -8; k <= 8; ++k) {
            const HwLd ang = k * pi / 2;
            HwLd rel = sw > 0 ? ang - a0 : a0 - ang;
            rel = std::fmod(rel, 2 * pi);
            if (rel < 0)
                rel += 2 * pi;
            if (rel <= std::fabs(sw)) {
                const double x = static_cast<double>(cx + r * std::cos(ang));
                const double y = static_cast<double>(cy + r * std::sin(ang));
                bx.xmin = std::min(bx.xmin, x);
                bx.xmax = std::max(bx.xmax, x);
                bx.ymin = std::min(bx.ymin, y);
                bx.ymax = std::max(bx.ymax, y);
            }
        }
    }
    return bx;
}

class SourceDistance {
public:
    explicit SourceDistance(const Paths& loops, double cell = 0.0)
    {
        for (const Path& P : loops) {
            const std::size_t n = refSegmentCount(P);
            for (std::size_t i = 0; i < n; ++i) {
                Path s;
                s.closed = false;
                s.v.push_back(P.v[i]);
                camclip::Vertex e;
                e.p = P.v[(i + 1) % P.v.size()].p;
                s.v.push_back(e);
                m_seg.push_back(s);
                m_arc.push_back(arcOf(s));
                m_box.push_back(segBox(P, i));
            }
        }
        Box all;
        for (const Box& b : m_box) {
            if (all.empty())
                all = b;
            all.xmin = std::min(all.xmin, b.xmin);
            all.ymin = std::min(all.ymin, b.ymin);
            all.xmax = std::max(all.xmax, b.xmax);
            all.ymax = std::max(all.ymax, b.ymax);
        }
        m_all = all;
        const double w = std::max(all.xmax - all.xmin, all.ymax - all.ymin);
        const std::size_t n = m_seg.size();
        m_cell = cell > 0.0 ? cell : (n > 64 ? w / std::sqrt(static_cast<double>(n)) * 2.0 : 0.0);
        if (m_cell > 0.0 && w > 0.0) {
            m_nx = static_cast<long>(std::min(4096.0, std::floor((all.xmax - all.xmin) / m_cell) + 1));
            m_ny = static_cast<long>(std::min(4096.0, std::floor((all.ymax - all.ymin) / m_cell) + 1));
            m_cellX = (all.xmax - all.xmin) / static_cast<double>(m_nx) * (1 + 1e-12) + 1e-300;
            m_cellY = (all.ymax - all.ymin) / static_cast<double>(m_ny) * (1 + 1e-12) + 1e-300;
            m_cells.assign(static_cast<std::size_t>(m_nx * m_ny), {});
            for (std::size_t s = 0; s < n; ++s) {
                const Box& b = m_box[s];
                for (long y = cy(b.ymin); y <= cy(b.ymax); ++y)
                    for (long x = cx(b.xmin); x <= cx(b.xmax); ++x)
                        m_cells[static_cast<std::size_t>(y * m_nx + x)].push_back(static_cast<std::int32_t>(s));
            }
            m_stamp.assign(n, 0);
        }
    }

    // The distance from p to the nearest segment if it is at most radius; else a value above
    // radius (the nearest such distance found, or +inf).
    HwLd operator()(Point p, double radius) const
    {
        HwLd best = std::numeric_limits<HwLd>::infinity();
        if (m_cells.empty()) {
            for (const Path& s : m_seg)
                best = std::min(best, refDistanceHw(s, p));
            return best;
        }
        ++m_round;
        const long x0 = cx(p.x - radius), x1 = cx(p.x + radius);
        const long y0 = cy(p.y - radius), y1 = cy(p.y + radius);
        if (p.x + radius < m_all.xmin || p.x - radius > m_all.xmax || p.y + radius < m_all.ymin ||
            p.y - radius > m_all.ymax)
            return best;
        for (long y = y0; y <= y1; ++y)
            for (long x = x0; x <= x1; ++x)
                for (std::int32_t s : m_cells[static_cast<std::size_t>(y * m_nx + x)]) {
                    if (m_stamp[static_cast<std::size_t>(s)] == m_round)
                        continue;
                    m_stamp[static_cast<std::size_t>(s)] = m_round;
                    const Box& b = m_box[static_cast<std::size_t>(s)];
                    if (p.x + radius < b.xmin || p.x - radius > b.xmax || p.y + radius < b.ymin ||
                        p.y - radius > b.ymax)
                        continue;
                    best = std::min(best, refDistanceHw(m_seg[static_cast<std::size_t>(s)], p));
                }
        return best;
    }

    // The exact distance (every segment, by rings of the grid).
    HwLd exact(Point p) const
    {
        if (m_cells.empty())
            return (*this)(p, 0.0);
        double r = std::max(m_cellX, m_cellY);
        const double far = 4.0 * std::max(m_all.xmax - m_all.xmin, m_all.ymax - m_all.ymin) +
                           std::fabs(p.x - m_all.xmin) + std::fabs(p.y - m_all.ymin) + r;
        for (;;) {
            const HwLd d = (*this)(p, r);
            if (d <= r)
                return d;
            if (r > far)
                break;
            r *= 2.0;
        }
        HwLd best = std::numeric_limits<HwLd>::infinity();
        for (const Path& s : m_seg)
            best = std::min(best, refDistanceHw(s, p));
        return best;
    }

    std::size_t size() const { return m_seg.size(); }

    // The nearest point (foot) on every segment whose distance from p is at most limit, with
    // that distance; from the definitions (the projection on a line, the radial point of an arc
    // whose sweep holds the direction of p, else the nearer end).
    struct Foot {
        Point       f;
        HwLd dist;
    };
    void feet(Point p, double limit, std::vector<Foot>& out) const
    {
        out.clear();
        auto visit = [&](std::size_t s) {
            const Box& b = m_box[s];
            if (p.x + limit < b.xmin || p.x - limit > b.xmax || p.y + limit < b.ymin || p.y - limit > b.ymax)
                return;
            const Foot f = footOn(m_seg[s], m_arc[s], p);
            if (f.dist <= static_cast<HwLd>(limit))
                out.push_back(f);
        };
        if (m_cells.empty()) {
            for (std::size_t s = 0; s < m_seg.size(); ++s)
                visit(s);
            return;
        }
        ++m_round;
        if (p.x + limit < m_all.xmin || p.x - limit > m_all.xmax || p.y + limit < m_all.ymin ||
            p.y - limit > m_all.ymax)
            return;
        for (long y = cy(p.y - limit); y <= cy(p.y + limit); ++y)
            for (long x = cx(p.x - limit); x <= cx(p.x + limit); ++x)
                for (std::int32_t s : m_cells[static_cast<std::size_t>(y * m_nx + x)]) {
                    if (m_stamp[static_cast<std::size_t>(s)] == m_round)
                        continue;
                    m_stamp[static_cast<std::size_t>(s)] = m_round;
                    visit(static_cast<std::size_t>(s));
                }
    }

    // The circle and angles of a one-segment path (refArc), formed once per source segment: in
    // the reference type they cost more than the rest of a foot.
    struct ArcOf {
        bool        arc = false;
        HwLd cx = 0, cy = 0, r = 0, a0 = 0, sw = 0;
    };
    static ArcOf arcOf(const Path& s)
    {
        ArcOf c;
        c.arc = refArc(s, 0, c.cx, c.cy, c.r, c.a0, c.sw);
        return c;
    }
    static Foot footOn(const Path& s, Point p) { return footOn(s, arcOf(s), p); }
    static Foot footOn(const Path& s, const ArcOf& arc, Point p)
    {
        using L = HwLd;
        const Point a = s.v[0].p, b = s.v[1].p;
        const L cxa = arc.cx, cya = arc.cy, r = arc.r, a0 = arc.a0, sw = arc.sw;
        auto toEnd = [&]() {
            const L da = std::hypot(static_cast<L>(p.x) - a.x, static_cast<L>(p.y) - a.y);
            const L db = std::hypot(static_cast<L>(p.x) - b.x, static_cast<L>(p.y) - b.y);
            return da <= db ? Foot{a, da} : Foot{b, db};
        };
        if (arc.arc) {
            const L vx = static_cast<L>(p.x) - cxa, vy = static_cast<L>(p.y) - cya;
            const L len = std::hypot(vx, vy);
            if (!(len > 0))
                return toEnd();
            const L pi = static_cast<L>(3.141592653589793238462643383279502884L);
            L rel = std::atan2(vy, vx) - a0;
            if (sw < 0)
                rel = -rel;
            rel = std::fmod(rel, 2 * pi);
            if (rel < 0)
                rel += 2 * pi;
            if (rel > std::fabs(sw))
                return toEnd();
            Foot f;
            f.f = mkpt(static_cast<double>(cxa + r * vx / len), static_cast<double>(cya + r * vy / len));
            f.dist = std::fabs(len - r);
            return f;
        }
        const L ux = static_cast<L>(b.x) - a.x, uy = static_cast<L>(b.y) - a.y;
        const L uu = ux * ux + uy * uy;
        if (!(uu > 0))
            return toEnd();
        L t = ((static_cast<L>(p.x) - a.x) * ux + (static_cast<L>(p.y) - a.y) * uy) / uu;
        t = std::max<L>(0, std::min<L>(1, t));
        const L fx = a.x + t * ux, fy = a.y + t * uy;
        Foot f;
        f.f = mkpt(static_cast<double>(fx), static_cast<double>(fy));
        f.dist = std::hypot(static_cast<L>(p.x) - fx, static_cast<L>(p.y) - fy);
        return f;
    }

private:
    long cx(double x) const
    {
        const double f = std::floor((x - m_all.xmin) / m_cellX);
        return static_cast<long>(std::max(0.0, std::min(f, static_cast<double>(m_nx - 1))));
    }
    long cy(double y) const
    {
        const double f = std::floor((y - m_all.ymin) / m_cellY);
        return static_cast<long>(std::max(0.0, std::min(f, static_cast<double>(m_ny - 1))));
    }

    std::vector<Path> m_seg;
    std::vector<ArcOf> m_arc;   // arcOf(m_seg[i])
    std::vector<Box>  m_box;
    Box               m_all;
    double            m_cell = 0.0, m_cellX = 1.0, m_cellY = 1.0;
    long              m_nx = 0, m_ny = 0;
    std::vector<std::vector<std::int32_t>> m_cells;
    mutable std::vector<long> m_stamp;
    mutable long      m_round = 0;
};

// P9 on one result: lo <= (distance - |delta|) / eps <= hi at the ends, the middle and 8 more
// points of every result segment. Returns the number of points outside; worstLo and worstHi
// receive the smallest and largest (distance - |delta|) / eps seen.
struct P9Stats {
    long points = 0;
    long below = 0, above = 0;
    double worstLo = INFINITY, worstHi = -INFINITY;
};

inline void p9(const Region& result, const SourceDistance& src, double delta, double eps, double lo,
               double hi, P9Stats& s)
{
    const HwLd ad = std::fabs(static_cast<HwLd>(delta));
    const double radius = static_cast<double>(ad) + (hi + 64.0) * eps;
    for (const Contour& c : result.contours()) {
        const std::size_t n = refSegmentCount(c.path);
        for (std::size_t i = 0; i < n; ++i)
            for (int k = 0; k <= 10; ++k) {
                if (k == 10)
                    continue;   // the end is the next segment's start
                const Point p = refPointOn(c.path, i, k / 10.0);
                const HwLd dist = src(p, radius);
                const double m = static_cast<double>((dist - ad) / eps);
                ++s.points;
                s.worstLo = std::min(s.worstLo, m);
                s.worstHi = std::max(s.worstHi, m);
                if (m < lo)
                    ++s.below;
                if (m > hi)
                    ++s.above;
            }
    }
}

// ---- offsetReference: grow(R, d) = R + U, shrink(R, d) = R - U'.

inline Path loopOf(const std::vector<Point>& pts, const std::vector<double>& bulges)
{
    Path p;
    p.closed = true;
    for (std::size_t i = 0; i < pts.size(); ++i) {
        camclip::Vertex v;
        v.p = pts[i];
        v.bulge = bulges[i];
        p.v.push_back(v);
    }
    if (refArea(p) < 0) {
        Path r;
        r.closed = true;
        const std::size_t n = p.v.size();
        for (std::size_t i = 0; i < n; ++i) {
            camclip::Vertex v = p.v[n - 1 - i];
            v.bulge = -p.v[(2 * n - 2 - i) % n].bulge;
            r.v.push_back(v);
        }
        p = r;
    }
    return p;
}

// The primitives of U (side +1, right of each loop: a grow) or U' (side -1: a shrink).
inline Paths offsetPrimitives(const Region& R, double d, int side)
{
    using L = HwLd;
    Paths out;
    for (const Contour& C : R.contours()) {
        const Path& P = C.path;
        const std::size_t n = refSegmentCount(P);
        auto tangentAt = [&](std::size_t i, bool end, L& tx, L& ty) {
            const Point a = P.v[i].p, b = P.v[(i + 1) % n].p;
            L cx, cy, r, a0, sw;
            if (!refArc(P, i, cx, cy, r, a0, sw)) {
                const L dx = static_cast<L>(b.x) - a.x, dy = static_cast<L>(b.y) - a.y, l = std::sqrt(dx * dx + dy * dy);
                tx = dx / l;
                ty = dy / l;
                return;
            }
            const L ang = end ? a0 + sw : a0;
            const L s = sw > 0 ? 1 : -1;
            tx = -std::sin(ang) * s;
            ty = std::cos(ang) * s;
        };
        for (std::size_t i = 0; i < n; ++i) {
            const Point a = P.v[i].p, b = P.v[(i + 1) % n].p;
            L cx, cy, r, a0, sw;
            if (!refArc(P, i, cx, cy, r, a0, sw)) {
                L tx, ty;
                tangentAt(i, false, tx, ty);
                const L nx = side > 0 ? ty : -ty, ny = side > 0 ? -tx : tx;
                const Point a2 = mkpt(static_cast<double>(a.x + d * nx), static_cast<double>(a.y + d * ny));
                const Point b2 = mkpt(static_cast<double>(b.x + d * nx), static_cast<double>(b.y + d * ny));
                out.push_back(loopOf({a, b, b2, a2}, {0, 0, 0, 0}));
            } else {
                // Away from the centre: the annular sector r .. r + d; towards it: r - d .. r, or
                // the pie when d >= r.
                const bool away = (sw > 0) == (side > 0);
                const double bu = P.v[i].bulge;
                if (away) {
                    const L r2 = r + d;
                    const Point a2 = mkpt(static_cast<double>(cx + r2 * std::cos(a0)), static_cast<double>(cy + r2 * std::sin(a0)));
                    const Point b2 = mkpt(static_cast<double>(cx + r2 * std::cos(a0 + sw)), static_cast<double>(cy + r2 * std::sin(a0 + sw)));
                    out.push_back(loopOf({a, b, b2, a2}, {bu, 0, -bu, 0}));
                } else if (d < r) {
                    const L r2 = r - d;
                    const Point a2 = mkpt(static_cast<double>(cx + r2 * std::cos(a0)), static_cast<double>(cy + r2 * std::sin(a0)));
                    const Point b2 = mkpt(static_cast<double>(cx + r2 * std::cos(a0 + sw)), static_cast<double>(cy + r2 * std::sin(a0 + sw)));
                    out.push_back(loopOf({a, b, b2, a2}, {bu, 0, -bu, 0}));
                } else {
                    const Point c = mkpt(static_cast<double>(cx), static_cast<double>(cy));
                    out.push_back(loopOf({a, b, c}, {bu, 0, 0}));
                }
            }
        }
        // Sectors at vertices convex towards the side.
        for (std::size_t i = 0; i < n; ++i) {
            const std::size_t prev = (i + n - 1) % n;
            L t1x, t1y, t2x, t2y;
            tangentAt(prev, true, t1x, t1y);
            tangentAt(i, false, t2x, t2y);
            L turn = std::atan2(t1x * t2y - t1y * t2x, t1x * t2x + t1y * t2y);
            // A cusp (the tangents opposite to within 1e-9): the sign of the computed turn is
            // rounding. Near the vertex the incoming curve lies at k1 s^2 / 2 and the outgoing at
            // -k2 s^2 / 2 across the common tangent (k the signed curvature, left positive, s the
            // distance back along it), so the region is the spike between them (a turn of +pi)
            // when k1 + k2 < 0 and its complement (-pi) when k1 + k2 > 0.
            const L pi = static_cast<L>(3.14159265358979323846264338327950288L);
            if (std::fabs(turn) > pi - 1e-9L) {
                L k[2] = {0, 0};
                for (int q = 0; q < 2; ++q) {
                    L cx, cy, r, a0, sw;
                    if (refArc(P, q == 0 ? prev : i, cx, cy, r, a0, sw))
                        k[q] = (sw > 0 ? 1 : -1) / r;
                }
                if (k[0] + k[1] != 0)
                    turn = (k[0] + k[1] < 0 ? 1 : -1) * std::fabs(turn);
            }
            if (!(side * turn > 0))
                continue;
            const Point v = P.v[i].p;
            const L n1x = side > 0 ? t1y : -t1y, n1y = side > 0 ? -t1x : t1x;
            const L n2x = side > 0 ? t2y : -t2y, n2y = side > 0 ? -t2x : t2x;
            const Point E = mkpt(static_cast<double>(v.x + d * n1x), static_cast<double>(v.y + d * n1y));
            const Point S = mkpt(static_cast<double>(v.x + d * n2x), static_cast<double>(v.y + d * n2y));
            if (E.x == S.x && E.y == S.y)
                continue;
            out.push_back(loopOf({v, E, S}, {0, static_cast<double>(std::tan(turn / 4)), 0}));
        }
    }
    return out;
}

inline Region offsetReference(const Region& R, double d, int side, Report* rep = nullptr)
{
    const Paths prims = offsetPrimitives(R, d, side);
    Options o;
    o.eps = R.tolerance() > 0 ? 0.0 : 0.0;
    Report r1, r2;
    const Region U = makeRegion(prims, FillRule::NonZero, o, &r1);
    Region out = side > 0 ? unite(R, U, o, &r2) : subtract(R, U, o, &r2);
    if (rep) {
        *rep = r2;
        if (r1.status != Status::Ok)
            rep->status = r1.status;
    }
    return out;
}

// ---- G6 as sets.
//
// With q(p) the distance of p from the boundary of R on the side of the offset (outside R for a
// grow, inside it for a shrink; negative on the other side), the exact grow(R, r) is {q <= r} and
// the exact shrink(R, r) is {q > r}. G6 asks, with lo = 0 and hi = 6 under safeSide and lo = -3,
// hi = 3 without (in eps, about |delta|):
//   grow:   {q < |delta| + lo eps} inside the result, and the result inside {q <= |delta| + hi eps}
//           up to holes under the sliver size;
//   shrink: the result inside {q >= |delta| + lo eps}, and {q > |delta| + hi eps} inside the
//           result up to loops under the sliver size.
// The sliver size: a hole of the exact grow(R, |delta| + hi eps), or a loop of the exact
// shrink(R, |delta| + hi eps), in which no disc of radius 2 eps fits, that is, on which q stays
// below |delta| + (hi + 2) eps. Such a hole may be filled in a grown result, such a loop missing
// from a shrunk one; every other point keeps the bounds.
// So for every sample point p, m = (q(p) - |delta|) / eps must satisfy: grow, p in the result:
// m <= hi; grow, p not in it: m >= lo; shrink, p in it: m >= lo; shrink, p not in it: m <= hi;
// except that a point with hi < m < hi + 2 on the wrong side is exempt where its hole or loop of
// that set is a sliver: q climbed from p (steepest ascent, climbQ) stays under |delta| +
// (hi + 2) eps. The climb only raises q, so it stays in the hole or loop of p; where it reaches
// hi + 2 a disc of radius 2 eps fits there, and p is a violation.
// The samples: beside every source segment (at a quarter, the middle and three quarters, both
// sides, at |delta| +- 8 and 16 eps and at 1/2, 3/2, 2 and 4 |delta|), beside every source vertex
// along both of its normals and their bisector (the same distances), beside every result segment
// (+- 8 and 32 eps and |delta| / 4), points on a grid over the grown box, and the centres: from
// every sample beside the source that another part of the source holds nearer than its nominal
// distance (a pinch, a small hole, a small island), q climbed to |delta| + (hi + 3) eps or to its
// peak, the centre of the hole, island or gap (at most 256 climbs a result, strided). A lost loop
// leaves no boundary to measure: a loop or hole wider than the sliver size has its centre at
// m >= hi + 2 on the wrong side, or a sample at |delta| + 8 or 16 eps inside it. q comes from the
// oracle's distance and winding (long double, from the definitions), the membership from the
// winding of the result loops.
struct G6Stats {
    long points = 0;
    long violations = 0;
    double worstIn = 0.0;    // grow: largest m of a point in the result (bound hi); shrink: smallest (bound lo)
    double worstOut = 0.0;   // grow: smallest m of a point not in it (bound lo); shrink: largest (bound hi)
    bool anyIn = false, anyOut = false;
    Point worstPoint{};      // the point of the worst violation
    double worstExcess = 0.0;
    long centres = 0;        // climbs from pinched samples (hole, island and gap centres)
    long slivers = 0;        // wrong-side points exempt as in a sliver hole or loop
    double worstSliver = 0.0;   // their largest peak m (bound hi + 2)
    bool anySliver = false;
};

// The shortest vector of the convex hull of unit vectors (the steepest ascent of a minimum of
// distance functions): zero where the hull holds the origin (no direction raises every one).
inline void shortestInHull(const std::vector<std::pair<HwLd, HwLd>>& u, HwLd& gx,
                           HwLd& gy)
{
    using L = HwLd;
    gx = 0;
    gy = 0;
    if (u.empty())
        return;
    std::vector<L> ang;
    for (const auto& v : u)
        ang.push_back(std::atan2(v.second, v.first));
    std::sort(ang.begin(), ang.end());
    const L pi = static_cast<L>(3.141592653589793238462643383279502884L);
    L gap = ang.front() + 2 * pi - ang.back();
    for (std::size_t i = 1; i < ang.size(); ++i)
        gap = std::max(gap, ang[i] - ang[i - 1]);
    if (u.size() > 1 && gap <= pi)
        return;   // the origin is in the hull: a peak
    L best = std::numeric_limits<L>::infinity();
    auto take = [&](L x, L y) {
        const L n = x * x + y * y;
        if (n < best) {
            best = n;
            gx = x;
            gy = y;
        }
    };
    for (std::size_t i = 0; i < u.size(); ++i) {
        take(u[i].first, u[i].second);
        for (std::size_t j = i + 1; j < u.size(); ++j) {
            const L dx = u[j].first - u[i].first, dy = u[j].second - u[i].second;
            const L dd = dx * dx + dy * dy;
            if (!(dd > 0))
                continue;
            L t = -(u[i].first * dx + u[i].second * dy) / dd;
            t = std::max<L>(0, std::min<L>(1, t));
            take(u[i].first + t * dx, u[i].second + t * dy);
        }
    }
}

// Raises q from p (on the side of the offset, q = D > 0) by steepest ascent of the distance from
// the source: the direction is the shortest vector of the hull of the unit vectors from the feet
// within D + h to p; a step of h is kept where D grows (h then doubles), else halved, and h is
// halved where those feet surround p (the hull holds the origin: a peak within about h). A step is
// at most D / 2, so p never crosses the source boundary. Stops at D >= stopD, or when the step
// falls under eps / 256 (at a peak, to that), or after maxIter steps. p and D are updated.
inline void climbQ(const SourceDistance& sd, Point& p, HwLd& D, double eps, HwLd stopD,
                   int maxIter = 400)
{
    using L = HwLd;
    std::vector<SourceDistance::Foot> F;
    std::vector<std::pair<L, L>> u;
    double h = 2.0 * eps;
    for (int it = 0; it < maxIter && D < stopD && h >= eps / 256.0; ++it) {
        h = std::min(h, static_cast<double>(D) / 2.0);
        sd.feet(p, static_cast<double>(D) + h, F);
        u.clear();
        for (const SourceDistance::Foot& f : F) {
            const L vx = static_cast<L>(p.x) - f.f.x, vy = static_cast<L>(p.y) - f.f.y;
            const L len = std::hypot(vx, vy);
            if (len > 0)
                u.emplace_back(vx / len, vy / len);
        }
        L gx, gy;
        shortestInHull(u, gx, gy);
        const L gl = std::hypot(gx, gy);
        if (!(gl > 1e-12L)) {
            // The feet within D + h surround p: a peak within about h, or feet taken from too far.
            if (u.empty())
                break;
            h *= 0.5;
            continue;
        }
        const Point np = mkpt(static_cast<double>(p.x + h * gx / gl), static_cast<double>(p.y + h * gy / gl));
        const L nd = sd.exact(np);
        if (nd > D) {
            p = np;
            D = nd;
            h *= 2.0;
        } else {
            h *= 0.5;
        }
    }
}

inline void g6Sets(const Region& R, const SourceDistance& sd, const Region& out, double delta, double eps, bool safe,
                   G6Stats& s, std::size_t maxPoints = 4000)
{
    using L = HwLd;
    const double ad = std::fabs(delta);
    const bool grow = delta > 0;
    const double lo = safe ? 0.0 : -3.0, hi = safe ? 6.0 : 3.0;
    const Paths src = R.paths(), res = out.paths();
    std::vector<Point> pts;
    std::vector<double> nominal;   // the distance from the source a sample was placed at; 0: none
    // The normal at parameter t of segment i of P (left of its direction), by a central difference.
    auto beside = [&](const Path& P, std::size_t i, double t, const std::vector<double>& hs, bool fromSource) {
        const double t0 = std::max(0.0, t - 1e-4), t1 = std::min(1.0, t + 1e-4);
        const Point m = refPointOn(P, i, t), a = refPointOn(P, i, t0), b = refPointOn(P, i, t1);
        const double tx = b.x - a.x, ty = b.y - a.y, tl = std::hypot(tx, ty);
        if (!(tl > 0.0))
            return;
        for (const double h : hs) {
            pts.push_back(mkpt(m.x - h * ty / tl, m.y + h * tx / tl));
            pts.push_back(mkpt(m.x + h * ty / tl, m.y - h * tx / tl));
            nominal.push_back(fromSource ? h : 0.0);
            nominal.push_back(fromSource ? h : 0.0);
        }
    };
    const std::vector<double> hsSrc = {ad - 8 * eps, ad + 8 * eps, ad + 16 * eps, 0.5 * ad, 1.5 * ad, 2 * ad, 4 * ad};
    std::size_t segs = 0;
    for (const Path& P : src)
        segs += refSegmentCount(P);
    for (const Path& P : res)
        segs += refSegmentCount(P);
    // Every segment while the budget allows, else a stride (each sampled segment gives about 60
    // points).
    const std::size_t stride = std::max<std::size_t>(1, segs * 60 / std::max<std::size_t>(maxPoints, 1));
    std::size_t idx = 0;
    for (const Path& P : src) {
        const std::size_t n = refSegmentCount(P);
        for (std::size_t i = 0; i < n; ++i, ++idx) {
            if (idx % stride != 0)
                continue;
            for (const double t : {0.25, 0.5, 0.75})
                beside(P, i, t, hsSrc, true);
            // At the vertex that starts segment i: the two normals and their bisector.
            const std::size_t prev = (i + n - 1) % n;
            const Point v = P.v[i].p;
            const Point pa = refPointOn(P, prev, 1.0 - 1e-4), pb = refPointOn(P, i, 1e-4);
            const double ax = v.x - pa.x, ay = v.y - pa.y, bx = pb.x - v.x, by = pb.y - v.y;
            const double la = std::hypot(ax, ay), lb = std::hypot(bx, by);
            if (!(la > 0.0) || !(lb > 0.0))
                continue;
            const double n1x = -ay / la, n1y = ax / la, n2x = -by / lb, n2y = bx / lb;
            double bxs = n1x + n2x, bys = n1y + n2y;
            const double bl = std::hypot(bxs, bys);
            for (const double h : {ad + 8 * eps, ad + 16 * eps, 1.5 * ad}) {
                for (const double sg : {1.0, -1.0}) {
                    pts.push_back(mkpt(v.x + sg * h * n1x, v.y + sg * h * n1y));
                    pts.push_back(mkpt(v.x + sg * h * n2x, v.y + sg * h * n2y));
                    nominal.push_back(h);
                    nominal.push_back(h);
                    if (bl > 1e-9) {
                        pts.push_back(mkpt(v.x + sg * h * bxs / bl, v.y + sg * h * bys / bl));
                        nominal.push_back(h);
                    }
                }
            }
        }
    }
    const std::vector<double> hsRes = {8 * eps, 32 * eps, 0.25 * ad};
    for (const Path& P : res) {
        const std::size_t n = refSegmentCount(P);
        for (std::size_t i = 0; i < n; ++i, ++idx)
            if (idx % stride == 0)
                beside(P, i, 0.5, hsRes, false);
    }
    {
        const Box b = R.bounds();
        const double g = (grow ? ad : 0.0) + 0.05 * std::max(b.xmax - b.xmin, b.ymax - b.ymin);
        const int k = 12;
        for (int i = 0; i <= k; ++i)
            for (int j = 0; j <= k; ++j) {
                pts.push_back(mkpt(b.xmin - g + (b.xmax - b.xmin + 2 * g) * (i + 0.37) / (k + 1),
                                   b.ymin - g + (b.ymax - b.ymin + 2 * g) * (j + 0.61) / (k + 1)));
                nominal.push_back(0.0);
            }
    }
    // q of p on the side of the offset (negative on the other side), or NaN on the source boundary.
    auto qOf = [&](Point p, L& D) {
        D = sd.exact(p);
        if (D < static_cast<L>(eps) / 16)
            return std::numeric_limits<L>::quiet_NaN();   // on the source boundary: either side
        const bool inR = refWinding(src, p) != 0;
        return grow ? (inR ? -D : D) : (inR ? D : -D);
    };
    // The centres: climbs from the pinched samples beside the source.
    {
        std::vector<std::size_t> seeds;
        const std::size_t n0 = pts.size();
        for (std::size_t i = 0; i < n0; ++i) {
            if (!(nominal[i] > 0.0) || !std::isfinite(pts[i].x) || !std::isfinite(pts[i].y))
                continue;
            L D;
            const L q = qOf(pts[i], D);
            if (!(q > 0) || D >= static_cast<L>(nominal[i]) - static_cast<L>(eps) / 4)
                continue;   // not on the offset side, or nothing nearer than where it was put
            if ((q - static_cast<L>(ad)) / static_cast<L>(eps) >= static_cast<L>(hi + 3.0))
                continue;   // measured where it is
            seeds.push_back(i);
        }
        const std::size_t cstride = std::max<std::size_t>(1, (seeds.size() + 255) / 256);
        for (std::size_t k = 0; k < seeds.size(); k += cstride) {
            Point c = pts[seeds[k]];
            L D = sd.exact(c);
            climbQ(sd, c, D, eps, static_cast<L>(ad) + static_cast<L>(hi + 3.0) * static_cast<L>(eps));
            pts.push_back(c);
            nominal.push_back(0.0);
            ++s.centres;
        }
    }
    for (const Point& p : pts) {
        if (!std::isfinite(p.x) || !std::isfinite(p.y))
            continue;
        L D;
        const L q = qOf(p, D);
        if (std::isnan(q))
            continue;
        const double m = static_cast<double>((q - static_cast<L>(ad)) / static_cast<L>(eps));
        const bool inO = refWinding(res, p) != 0;
        ++s.points;
        // On the wrong side of the upper bound by less than 2 eps: exempt where its hole (grow) or
        // loop (shrink) of the set at |delta| + hi eps is a sliver.
        const bool upperWrong = grow ? inO : !inO;
        if (upperWrong && m > hi && m < hi + 2.0) {
            Point c = p;
            L Dc = D;
            climbQ(sd, c, Dc, eps, static_cast<L>(ad) + static_cast<L>(hi + 2.0) * static_cast<L>(eps));
            const double mc = static_cast<double>((Dc - static_cast<L>(ad)) / static_cast<L>(eps));
            if (mc < hi + 2.0) {
                ++s.slivers;
                s.worstSliver = s.anySliver ? std::max(s.worstSliver, mc) : mc;
                s.anySliver = true;
                continue;
            }
        }
        double excess = 0.0;
        if (inO) {
            if (grow) {
                s.worstIn = s.anyIn ? std::max(s.worstIn, m) : m;
                excess = m - hi;
            } else {
                s.worstIn = s.anyIn ? std::min(s.worstIn, m) : m;
                excess = lo - m;
            }
            s.anyIn = true;
        } else {
            if (grow) {
                s.worstOut = s.anyOut ? std::min(s.worstOut, m) : m;
                excess = lo - m;
            } else {
                s.worstOut = s.anyOut ? std::max(s.worstOut, m) : m;
                excess = m - hi;
            }
            s.anyOut = true;
        }
        if (excess > 0.0) {
            ++s.violations;
            if (excess > s.worstExcess) {
                s.worstExcess = excess;
                s.worstPoint = p;
            }
        }
    }
}

inline double perimeter(const Region& R)
{
    double p = 0.0;
    for (const Contour& c : R.contours())
        p += static_cast<double>(refLength(c.path));
    return p;
}

// Whether segment j of src is an arc above the radius cap eps 2^44, from its
// chord and bulge in long double (radius c (1 + b^2) / (4 |b|)). A radius within
// 2^-30 of the cap counts as above it: the library decides that rounding in double, and the rule
// for such arcs holds for an arc kept whole too (its joins at its ends and its offset are at
// distance d from it).
inline bool aboveRadiusCapRef(const Path& src, std::size_t j, double eps)
{
    const camclip::Vertex& a = src.v[j];
    if (a.bulge == 0.0 || src.v.size() < 2)
        return false;
    const Point b = src.v[(j + 1) % src.v.size()].p;
    const HwLd c = std::hypot(static_cast<HwLd>(b.x) - a.p.x, static_cast<HwLd>(b.y) - a.p.y);
    const HwLd bu = std::fabs(static_cast<HwLd>(a.bulge));
    const HwLd r = c * (HwLd(1) + bu * bu) / (HwLd(4) * bu);
    return r > std::ldexp(static_cast<HwLd>(eps), 44) * (1.0L - std::ldexp(1.0L, -30));
}

// The xor area of two regions, by the boolean.
inline double xorArea(const Region& a, const Region& b, Report* rep = nullptr)
{
    return exclusiveOr(a, b, Options(), rep).area();
}

} // namespace offsetcheck
