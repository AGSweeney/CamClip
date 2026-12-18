// CamClip v1. SPDX-License-Identifier: MIT
//
// The reference for sweep (G3, P21). It
// shares no code with the library: segments in the reference type (Real) from the oracle's centre form
// (oracle.h), distances between two segments from their critical points, windings by ray casting.
//
// The definition. x is in sweep(S, P) iff the shape covers x at some position p of the path, that
// is iff the curve x - P meets S. So
//
//   inside, by a margin m:  sd(x - p, S) < -m for some sampled position p of the path (the
//                           translate S + p holds the disc of radius m about x, and so does the
//                           sweep): a fine sampling of the path;
//   outside, by a margin m: x - p0 is outside S and the distance from the curve x - P to the
//                           boundary of S, between every pair of segments, exceeds m (the
//                           curve then stays outside S, and that distance is the distance from x
//                           to the sweep, exactly);
//   otherwise the point is not classified (it is near the boundary of the sweep, or inside only
//   by translates that the sampling misses).
//
// The boundary of a result (G3): a boundary point y outside the sweep is at the exact distance
// above from it; one inside is at least max over samples of -sd(y - p, S) from its complement.
// Both must be at most 4 eps.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "camclip/region.h"
#include "check.h"
#include "gen.h"
#include "oracle.h"

namespace sweepcheck {

using namespace camclip;
using namespace camclip::test;
// The reference type (real.h): the x87 long double, else a double-double. Near a tangency the
// crossings move by about sqrt(2 r u R) for a unit roundoff u: in a double (p = 53) that is beyond
// the 4 eps margin of P21.
using L = camclip::test::Real;
using std::max;
using std::min;

const L kPiL = camclip::test::realPi();

struct RSeg {
    L ax = 0, ay = 0, bx = 0, by = 0;
    bool arc = false;
    L cx = 0, cy = 0, r = 0, a0 = 0, sw = 0;   // arcs: centre, radius, start angle, signed sweep
};

inline RSeg rseg(const Path& P, std::size_t i)
{
    RSeg s;
    const std::size_t n = P.v.size();
    const Point a = P.v[i].p, b = P.v[(i + 1) % n].p;
    s.ax = a.x;
    s.ay = a.y;
    s.bx = b.x;
    s.by = b.y;
    s.arc = refArcR(P, i, s.cx, s.cy, s.r, s.a0, s.sw);
    return s;
}

inline std::vector<RSeg> rsegs(const Paths& ps)
{
    std::vector<RSeg> out;
    for (const Path& p : ps)
        for (std::size_t i = 0; i < refSegmentCount(p); ++i)
            out.push_back(rseg(p, i));
    return out;
}

// x - s: the point reflection of s through the origin, moved by x (a rotation by pi: arcs keep
// their direction of turning).
inline RSeg reflectedAt(const RSeg& s, L x, L y)
{
    RSeg t = s;
    t.ax = x - s.ax;
    t.ay = y - s.ay;
    t.bx = x - s.bx;
    t.by = y - s.by;
    if (s.arc) {
        t.cx = x - s.cx;
        t.cy = y - s.cy;
        t.a0 = s.a0 + kPiL;
    }
    return t;
}

inline bool angleOn(const RSeg& s, L ang)
{
    L rel = s.sw >= 0 ? ang - s.a0 : s.a0 - ang;
    rel = fmod(rel, 2 * kPiL);
    if (rel < 0)
        rel += 2 * kPiL;
    return rel <= fabs(s.sw);
}

inline L pointSeg(const RSeg& s, L x, L y)
{
    if (!s.arc) {
        const L dx = s.bx - s.ax, dy = s.by - s.ay;
        const L len2 = dx * dx + dy * dy;
        L t = len2 > 0 ? ((x - s.ax) * dx + (y - s.ay) * dy) / len2 : 0;
        t = std::min<L>(1, std::max<L>(0, t));
        return hypot(x - (s.ax + t * dx), y - (s.ay + t * dy));
    }
    const L d = hypot(x - s.cx, y - s.cy);
    if (d > 0 && angleOn(s, atan2(y - s.cy, x - s.cx)))
        return fabs(d - s.r);
    return std::min(hypot(x - s.ax, y - s.ay), hypot(x - s.bx, y - s.by));
}

inline L crossL(L ax, L ay, L bx, L by) { return ax * by - ay * bx; }

// Whether two lines segments meet (touching included).
inline bool linesMeet(const RSeg& p, const RSeg& q)
{
    const L d1 = crossL(p.bx - p.ax, p.by - p.ay, q.ax - p.ax, q.ay - p.ay);
    const L d2 = crossL(p.bx - p.ax, p.by - p.ay, q.bx - p.ax, q.by - p.ay);
    const L d3 = crossL(q.bx - q.ax, q.by - q.ay, p.ax - q.ax, p.ay - q.ay);
    const L d4 = crossL(q.bx - q.ax, q.by - q.ay, p.bx - q.ax, p.by - q.ay);
    if (((d1 > 0 && d2 < 0) || (d1 < 0 && d2 > 0)) && ((d3 > 0 && d4 < 0) || (d3 < 0 && d4 > 0)))
        return true;
    return false;   // touching is found by the endpoint distances (0)
}

inline bool onLine(const RSeg& l, L x, L y)
{
    const L dx = l.bx - l.ax, dy = l.by - l.ay, len2 = dx * dx + dy * dy;
    if (!(len2 > 0))
        return false;
    const L t = ((x - l.ax) * dx + (y - l.ay) * dy) / len2;
    return t >= 0 && t <= 1;
}

// The distance between two segments: their end points against the other, the interior critical
// points (the line's normal through the arc's centre; the line of the two centres), and 0 where
// they cross.
inline L segSeg(const RSeg& p, const RSeg& q)
{
    L d = std::min(std::min(pointSeg(q, p.ax, p.ay), pointSeg(q, p.bx, p.by)),
                   std::min(pointSeg(p, q.ax, q.ay), pointSeg(p, q.bx, q.by)));
    if (!(d > 0))
        return 0;
    if (!p.arc && !q.arc)
        return linesMeet(p, q) ? 0 : d;
    if (!p.arc || !q.arc) {
        const RSeg& l = p.arc ? q : p;
        const RSeg& a = p.arc ? p : q;
        const L dx = l.bx - l.ax, dy = l.by - l.ay, len = hypot(dx, dy);
        if (!(len > 0))
            return d;
        const L nx = -dy / len, ny = dx / len;
        const L h = (a.cx - l.ax) * nx + (a.cy - l.ay) * ny;   // signed distance of the centre
        // Crossings of the line and the circle.
        if (fabs(h) <= a.r) {
            const L w = sqrt(std::max<L>(0, a.r * a.r - h * h));
            const L fx = a.cx - h * nx, fy = a.cy - h * ny;
            for (int sgn : {-1, 1}) {
                const L x = fx + sgn * w * dx / len, y = fy + sgn * w * dy / len;
                if (onLine(l, x, y) && angleOn(a, atan2(y - a.cy, x - a.cx)))
                    return 0;
            }
        }
        // The arc points whose radius is along the normal of the line.
        for (int sgn : {-1, 1}) {
            const L x = a.cx + sgn * a.r * nx, y = a.cy + sgn * a.r * ny;
            if (angleOn(a, atan2(sgn * ny, sgn * nx)) && onLine(l, x, y))
                d = std::min(d, pointSeg(l, x, y));
        }
        return d;
    }
    const L ux = q.cx - p.cx, uy = q.cy - p.cy, D = hypot(ux, uy);
    if (!(D > 0)) {
        // Concentric: the radii differ by |rp - rq| where the angle ranges overlap.
        for (const RSeg* s : {&p, &q}) {
            const RSeg& o = s == &p ? q : p;
            for (L ang : {s->a0, s->a0 + s->sw})
                if (angleOn(o, ang))
                    d = std::min(d, fabs(p.r - q.r));
        }
        return d;
    }
    // Crossings of the two circles.
    const L aa = (p.r * p.r - q.r * q.r + D * D) / (2 * D);
    const L hh = p.r * p.r - aa * aa;
    if (hh >= 0) {
        const L h = sqrt(hh);
        const L mx = p.cx + aa * ux / D, my = p.cy + aa * uy / D;
        for (int sgn : {-1, 1}) {
            const L x = mx - sgn * h * uy / D, y = my + sgn * h * ux / D;
            if (angleOn(p, atan2(y - p.cy, x - p.cx)) && angleOn(q, atan2(y - q.cy, x - q.cx)))
                return 0;
        }
    }
    // Points on the line of the centres.
    for (int sp : {-1, 1})
        for (int sq : {-1, 1}) {
            const L x1 = p.cx + sp * p.r * ux / D, y1 = p.cy + sp * p.r * uy / D;
            const L x2 = q.cx + sq * q.r * ux / D, y2 = q.cy + sq * q.r * uy / D;
            if (angleOn(p, atan2(sp * uy, sp * ux)) && angleOn(q, atan2(sq * uy, sq * ux)))
                d = std::min(d, hypot(x1 - x2, y1 - y2));
        }
    return d;
}

// The sweep of a shape along a path, as the reference sees it.
struct Ref {
    Paths              shape;      // the shape's loops
    std::vector<RSeg>  shapeSegs;
    std::vector<Tag>   shapeTags;
    Path               path;
    std::vector<RSeg>  pathSegs;
    std::vector<Tag>   pathTags;
    Point              p0;
    std::vector<Point> samples;    // positions on the path
    double             spacing = 0;  // largest distance between consecutive samples (arc length)
    L                  radius = 0;   // every point of the shape is within it of the origin
    std::vector<Point> byX;          // the samples by x

    Ref(const Region& S, const Path& P, int samplesPerSegment, int samplesTotal)
    {
        shape = S.paths();
        shapeSegs = rsegs(shape);
        for (const RSeg& t : shapeSegs) {
            radius = std::max(radius, std::max(hypot(t.ax, t.ay), hypot(t.bx, t.by)));
            if (t.arc)
                radius = std::max(radius, hypot(t.cx, t.cy) + t.r);
        }
        radius = radius * (1 + static_cast<L>(1e-15L)) + static_cast<L>(1e-300L);
        for (const Path& p : shape)
            for (std::size_t i = 0; i < refSegmentCount(p); ++i)
                shapeTags.push_back(p.v[i].tag);
        path = P;
        p0 = P.v.empty() ? Point() : P.v[0].p;
        const std::size_t n = refSegmentCount(P);
        for (std::size_t i = 0; i < n; ++i) {
            pathSegs.push_back(rseg(P, i));
            pathTags.push_back(P.v[i].tag);
        }
        samples.push_back(p0);
        const L total = refLengthR(P);
        for (std::size_t i = 0; i < n; ++i) {
            Path one;
            one.closed = false;
            one.v.push_back(P.v[i]);
            camclip::Vertex w = P.v[(i + 1) % P.v.size()];
            w.bulge = 0.0;
            one.v.push_back(w);
            const L len = refLengthR(one);
            int k = samplesPerSegment;
            if (total > 0)
                k = std::max(k, static_cast<int>(samplesTotal * len / total));
            for (int j = 1; j <= k; ++j)
                samples.push_back(refPointOn(P, i, static_cast<double>(j) / k));
            spacing = std::max(spacing, static_cast<double>(len / k));
        }
        byX = samples;
        std::sort(byX.begin(), byX.end(), [](const Point& a, const Point& b) { return a.x < b.x; });
    }

    // Signed distance from y to S (negative inside), exact up to the reference type.
    L sdShape(L x, L y) const
    {
        L d = std::numeric_limits<L>::infinity();
        for (const RSeg& s : shapeSegs)
            d = std::min(d, pointSeg(s, x, y));
        if (!(d > 0))
            return 0;
        Point q;
        q.x = static_cast<double>(x);
        q.y = static_cast<double>(y);
        // Rounding the query point to a double moves it by under 1 ulp: far less than d in
        // every use here (points are classified only beyond a margin of eps).
        return refWinding(shape, q) != 0 ? -d : d;
    }
    // The largest depth of x inside a sampled translate (0 if in none).
    L depth(Point x) const
    {
        L best = 0;
        // Only the samples within the shape's radius in x can reach x.
        const auto first = std::lower_bound(byX.begin(), byX.end(), static_cast<double>(static_cast<L>(x.x) - radius - static_cast<L>(1e-300L)),
                                            [](const Point& a, double v) { return a.x < v; });
        for (auto it = first; it != byX.end() && static_cast<L>(it->x) <= static_cast<L>(x.x) + radius; ++it) {
            const Point& p = *it;
            if (hypot(static_cast<L>(x.x) - p.x, static_cast<L>(x.y) - p.y) > radius)
                continue;     // the translate does not reach x
            const L s = sdShape(static_cast<L>(x.x) - p.x, static_cast<L>(x.y) - p.y);
            if (-s > best)
                best = -s;
        }
        return best;
    }
    // The exact distance from x to the sweep if x is outside it; -1 if x - p0 is in S or the
    // curve x - P meets the boundary of S (x is then in the sweep or on its boundary).
    L outside(Point x) const
    {
        const L s0 = sdShape(static_cast<L>(x.x) - p0.x, static_cast<L>(x.y) - p0.y);
        if (!(s0 > 0))
            return -1;
        L d = s0;
        for (const RSeg& g : pathSegs) {
            // Every point of x - g is at least dist(x, g) from the origin: no nearer to the
            // shape than dist(x, g) - radius.
            if (pointSeg(g, x.x, x.y) - radius > d)
                continue;
            const RSeg q = reflectedAt(g, x.x, x.y);
            for (const RSeg& s : shapeSegs) {
                d = std::min(d, segSeg(q, s));
                if (!(d > 0))
                    return -1;
            }
        }
        return d;
    }
};

struct Stats {
    long points = 0, classified = 0, inside = 0, outside = 0, wrong = 0;
    long boundaryPoints = 0;
    double worstBoundary = 0;     // in eps
    double worstWrongMargin = 0;  // in eps: the margin of a misclassified point
};

// P21 membership: random points in the grown box of the result and points beside the middle of
// every result segment, at 8 eps and at a few spacings. Every point classified with margin 4 eps
// must agree with the result (G3). Returns the number of disagreements.
inline long membership(const Ref& ref, const Region& R, double eps, Rng& rng, int randomPoints, Stats& st,
                       std::string* fault, int stride = 1)
{
    const Paths res = R.paths();
    Box b = R.bounds();
    if (b.empty()) {
        b.xmin = b.xmax = ref.p0.x;
        b.ymin = b.ymax = ref.p0.y;
    }
    const double mx = 0.1 * (b.xmax - b.xmin) + eps, my = 0.1 * (b.ymax - b.ymin) + eps;
    std::vector<Point> qs;
    for (int i = 0; i < randomPoints; ++i)
        qs.push_back(Point{rng.uniform(b.xmin - mx, b.xmax + mx), rng.uniform(b.ymin - my, b.ymax + my)});
    for (const Path& P : res)
        for (std::size_t i = 0; i < refSegmentCount(P); i += static_cast<std::size_t>(stride)) {
            const Point m = refPointOn(P, i, 0.5), m1 = refPointOn(P, i, 0.49), m2 = refPointOn(P, i, 0.51);
            const double tx = m2.x - m1.x, ty = m2.y - m1.y, tl = hypot(tx, ty);
            if (!(tl > 0))
                continue;
            for (double off : {8.0 * eps, 64.0 * eps})
                for (int side : {-1, 1})
                    qs.push_back(Point{m.x - side * ty / tl * off, m.y + side * tx / tl * off});
        }
    long wrong = 0;
    const L margin = 4.0L * eps;
    for (const Point& q : qs) {
        ++st.points;
        if (!res.empty() && !(refDistance(res, q) > 0))
            continue;
        const bool got = !res.empty() && refWinding(res, q) != 0;
        const L dep = ref.depth(q);
        int want = -1;
        L by = 0;
        if (dep > margin) {
            want = 1;
            by = dep;
        } else {
            const L out = ref.outside(q);
            if (out > margin) {
                want = 0;
                by = out;
            }
        }
        if (want < 0)
            continue;
        ++st.classified;
        (want ? st.inside : st.outside) += 1;
        if (got != (want == 1)) {
            ++wrong;
            st.worstWrongMargin = std::max(st.worstWrongMargin, static_cast<double>(by / eps));
            if (fault && fault->empty()) {
                char buf[240];
                std::snprintf(buf, sizeof buf, "point (%.17g, %.17g): result %d, sweep %d by %.3g eps", q.x, q.y, got ? 1 : 0,
                              want, static_cast<double>(by / eps));
                *fault = buf;
            }
        }
    }
    st.wrong += wrong;
    return wrong;
}

// G3 on the boundary: every result segment at its ends and 9 inner points; the largest distance
// from the exact boundary of the sweep (outside: exact; inside: the sampled lower bound), in eps.
inline double boundary(const Ref& ref, const Region& R, double eps, Stats& st, int stride = 1)
{
    double worst = 0;
    for (const Contour& C : R.contours()) {
        const Path& P = C.path;
        for (std::size_t i = 0; i < P.v.size(); i += static_cast<std::size_t>(stride))
            for (int k = 0; k <= 10; ++k) {
                const Point y = refPointOn(P, i, k / 10.0);
                const L out = ref.outside(y);
                const L d = out >= 0 ? out : ref.depth(y);
                ++st.boundaryPoints;
                worst = std::max(worst, static_cast<double>(d / eps));
            }
    }
    st.worstBoundary = std::max(st.worstBoundary, worst);
    return worst;
}

// The tags of a result: every segment is a SweepShape, SweepPath or
// SweepEnvelope copy, and lies on the set it names: a SweepShape segment tagged like shape
// segment s on s + P, a SweepPath or SweepEnvelope segment tagged like path segment g on
// boundary(S) + g (the largest distance of 5 points of it from that set, in eps). A line of kind
// SweepShape or SweepPath is parallel to a segment it names. A tag names the segments whose
// (path, seg, user) it carries.
struct TagStats {
    long segments = 0, wrongKind = 0, unnamed = 0, notParallel = 0;
    double worst = 0;     // eps
    long shapeCopies = 0, pathCopies = 0, envelopes = 0;
};

inline bool sameSource(const Tag& a, const Tag& b) { return a.path == b.path && a.seg == b.seg && a.user == b.user; }

inline void tags(const Ref& ref, const Region& R, double eps, TagStats& ts, int stride = 1)
{
    for (const Contour& C : R.contours()) {
        const Path& P = C.path;
        for (std::size_t i = 0; i < P.v.size(); i += static_cast<std::size_t>(stride)) {
            ++ts.segments;
            const Tag& t = P.v[i].tag;
            const RSeg out = rseg(P, i);
            const L len = hypot(out.bx - out.ax, out.by - out.ay);
            const bool shapeKind = t.kind == SegKind::SweepShape;
            if (!shapeKind && t.kind != SegKind::SweepPath && t.kind != SegKind::SweepEnvelope) {
                ++ts.wrongKind;
                continue;
            }
            (shapeKind ? ts.shapeCopies : t.kind == SegKind::SweepPath ? ts.pathCopies : ts.envelopes) += 1;
            const std::vector<RSeg>& named = shapeKind ? ref.shapeSegs : ref.pathSegs;
            const std::vector<Tag>& namedTags = shapeKind ? ref.shapeTags : ref.pathTags;
            std::vector<std::size_t> cand;
            for (std::size_t j = 0; j < named.size(); ++j)
                if (sameSource(namedTags[j], t))
                    cand.push_back(j);
            if (cand.empty()) {
                ++ts.unnamed;
                continue;
            }
            bool anyLine = false;
            for (std::size_t j : cand)
                anyLine = anyLine || !named[j].arc;
            // (A short piece of an arc copy comes out as a line where its sagitta is under eps.)
            if (t.kind != SegKind::SweepEnvelope && !out.arc && anyLine && len > 64 * eps) {
                bool parallel = false;
                for (std::size_t j : cand) {
                    const RSeg& s = named[j];
                    if (s.arc)
                        continue;
                    const L c = crossL(out.bx - out.ax, out.by - out.ay, s.bx - s.ax, s.by - s.ay) /
                                hypot(s.bx - s.ax, s.by - s.ay);
                    if (fabs(c) <= 8 * eps)
                        parallel = true;
                }
                if (!parallel) {
                    ++ts.notParallel;
                    if (std::getenv("SWEEP_DEBUG")) {
                        std::printf("  not parallel: kind %d tag (%d,%d) out (%.17g,%.17g)-(%.17g,%.17g) len %.3g eps %.3g\n",
                                    static_cast<int>(t.kind), t.path, t.seg, static_cast<double>(out.ax), static_cast<double>(out.ay),
                                    static_cast<double>(out.bx), static_cast<double>(out.by), static_cast<double>(len), eps);
                        for (std::size_t j : cand)
                            std::printf("    named (%.17g,%.17g)-(%.17g,%.17g) arc %d\n", static_cast<double>(named[j].ax),
                                        static_cast<double>(named[j].ay), static_cast<double>(named[j].bx),
                                        static_cast<double>(named[j].by), named[j].arc ? 1 : 0);
                    }
                }
            }
            for (int k = 0; k <= 4; ++k) {
                const Point y = refPointOn(P, i, k / 4.0);
                L d = std::numeric_limits<L>::infinity();
                for (std::size_t j : cand) {
                    const RSeg q = reflectedAt(named[j], y.x, y.y);
                    if (shapeKind) {
                        if (ref.pathSegs.empty())
                            d = std::min(d, pointSeg(q, ref.p0.x, ref.p0.y));
                        for (const RSeg& g : ref.pathSegs)
                            d = std::min(d, segSeg(q, g));
                    } else {
                        for (const RSeg& s : ref.shapeSegs)
                            d = std::min(d, segSeg(q, s));
                    }
                }
                if (d > 4 * eps && std::getenv("SWEEP_DEBUG")) {
                    std::printf("  off its set: kind %d tag (%d,%d,%d) segment %zu of %zu (%.17g,%.17g) bulge %.17g at %d/4: %.6g eps\n",
                                static_cast<int>(t.kind), t.path, t.seg, static_cast<int>(t.user), i, P.v.size(), P.v[i].p.x, P.v[i].p.y,
                                P.v[i].bulge, k, static_cast<double>(d / eps));
                    for (std::size_t j : cand)
                        std::printf("    named (%.17g,%.17g)-(%.17g,%.17g) arc %d\n", static_cast<double>(named[j].ax),
                                    static_cast<double>(named[j].ay), static_cast<double>(named[j].bx), static_cast<double>(named[j].by),
                                    named[j].arc ? 1 : 0);
                }
                ts.worst = std::max(ts.worst, static_cast<double>(d / eps));
            }
        }
    }
}

} // namespace sweepcheck
