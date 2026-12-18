// CamClip v1. SPDX-License-Identifier: MIT
//
// fitArcs: a polyline to lines and arcs within a
// tolerance, both ways (Hausdorff).
//
// Greedy, longest span first, from the sharpest corner of a closed loop (from the first point of
// an open one). From a start s the end e of the span is found by doubling and bisection on the
// test accept(s, e): O(n log n) tests of total size O(n log n).
//
// A span [s, e] is a LINE if every vertex between is within tol of the chord SEGMENT
// (withinSegment, its rounding on the safe side). That is enough both ways: the distance to a
// segment is convex, so every point of the polyline is within tol of the chord; and the polyline
// runs from a to b inside the tol-neighbourhood of the segment, so it crosses the normal of the
// chord at every interior point q of it at a point whose distance to the segment, and so to q, is
// at most tol.
//
// A span is an ARC through its first, middle and last vertex if the arc is at most half a turn,
// its radius at most 2^20 chords, the vertices progress monotonically about the centre c inside
// the wedge of the arc, and, with r the radius, d the largest | |v - c| - r | over the vertices
// and L the longest edge,
//
//     d + s(r - d, L) + margin <= tol,   s(rho, L) = (L^2 / 4) / (rho + sqrt(rho^2 - L^2 / 4)),
//
// s the sagitta of a chord L of a circle of radius rho. Proof: an edge whose ends are at radius at
// least rho has no point nearer the centre than sqrt(rho^2 - L^2 / 4) (its foot of the normal from
// c is at most L / 2 from one end), and none farther than its farther end (|p - c| is convex), so
// every polyline point is within d + s(r - d, L) of the circle; it lies in the wedge of the arc
// (the angles about c are monotone), so that is its distance to the arc. Every ray of the wedge is
// crossed by the polyline (from a at angle 0 to b at the sweep, monotone), at a point within the
// same bound of the ray's point on the arc. The usual len^2 / (8 r) is the small-angle value
// of s(r, L) and is below it; s(r - d, L) is the bound.
//
// The arc is the one stored: its centre and radius are those of the bulge as it is rounded, so
// the test measures the arc the caller gets. margin = 2^-46 (r + chord) covers the rounding of
// the centre, the radius and the distances (each a few units of 2^-53 of r).

#include "camclip/polyline.h"

#include <cmath>
#include <cstddef>
#include <vector>

#include "core/pathops.h"
#include "geom/arcmath.h"
#include "polyline/polyline_impl.h"

namespace camclip {

namespace {

using detail::cross;
using detail::dot;
using detail::norm;
using detail::same;
using detail::sub;

// The bulge of the arc from a to b through m: tan(sweep / 4) with sweep = 2 (pi - angle amb),
// positive when the arc runs counter-clockwise (m to the right of a -> b). 0 if the three are
// collinear or m is an end.
double bulgeThrough(Point a, Point m, Point b)
{
    const Point u = sub(a, m), w = sub(b, m);
    const double c = cross(u, w);
    if (c == 0.0)
        return 0.0;
    return -(norm(u) * norm(w) + dot(u, w)) / c;
}

class Fitter {
public:
    Fitter(const std::vector<Point>& q, double tol) : m_q(q), m_tol(tol) {}

    // 0: no fit, 1: a line, 2: an arc (bulge in *bulge).
    int accept(std::size_t s, std::size_t e, double* bulge) const
    {
        if (e == s + 1)
            return 1;
        const Point a = m_q[s], b = m_q[e];
        if (same(a, b))
            return 0;
        bool line = true;
        for (std::size_t k = s + 1; k < e && line; ++k)
            line = detail::withinSegment(a, b, m_q[k], m_tol);
        if (line)
            return 1;
        const double bu = arcFit(s, e);
        if (bu == 0.0)
            return 0;
        *bulge = bu;
        return 2;
    }

private:
    double arcFit(std::size_t s, std::size_t e) const
    {
        const Point a = m_q[s], b = m_q[e], m = m_q[s + (e - s) / 2];
        const double bulge = bulgeThrough(a, m, b);
        if (!(std::fabs(bulge) <= 1.0) || bulge == 0.0)
            return 0.0;
        Point c;
        double r = 0.0;
        detail::arcCentre(a, b, bulge, c, r);
        const double chord = norm(sub(b, a));
        if (!(r <= 0x1p+20 * chord) || !std::isfinite(c.x) || !std::isfinite(c.y))
            return 0.0;
        const double sigma = bulge > 0.0 ? 1.0 : -1.0;
        const Point ca = sub(a, c), cb = sub(b, c);
        double d = 0.0, L = 0.0;
        Point prev = ca;
        for (std::size_t k = s + 1; k <= e; ++k) {
            const Point cv = sub(m_q[k], c);
            if (k < e) {
                if (sigma * cross(ca, cv) < 0.0 || sigma * cross(cv, cb) < 0.0)
                    return 0.0;
                d = std::fmax(d, std::fabs(norm(cv) - r));
            }
            if (sigma * cross(prev, cv) < 0.0)
                return 0.0;
            L = std::fmax(L, norm(sub(m_q[k], m_q[k - 1])));
            prev = cv;
        }
        const double rho = r - d;
        const double h = 0.5 * L;
        if (!(h < rho))
            return 0.0;
        const double sag = (h * h) / (rho + std::sqrt((rho - h) * (rho + h)));
        const double margin = 0x1p-46 * (r + chord);
        if (!(d + sag + margin <= m_tol))
            return 0.0;
        return bulge;
    }

    const std::vector<Point>& m_q;
    double m_tol;
};

// The turn at vertex i of a closed loop, in [0, pi].
double turnAt(const std::vector<Point>& p, std::size_t i)
{
    const std::size_t n = p.size();
    const Point in = sub(p[i], p[(i + n - 1) % n]);
    const Point out = sub(p[(i + 1) % n], p[i]);
    return std::fabs(std::atan2(cross(in, out), dot(in, out)));
}

} // namespace

// Points outside the domain (options.h) or a tol outside [0, 2^250] give the empty
// path. Repeated points are dropped (and a closing point equal to the first).
Path fitArcs(const std::vector<Point>& points, bool closed, double tol)
{
    if (!detail::distanceInDomain(tol) || !inDomain(polyline(points, closed)))
        return Path();
    std::vector<Point> p;
    p.reserve(points.size() + 1);
    for (const Point& x : points)
        if (p.empty() || !same(p.back(), x))
            p.push_back(x);
    if (closed)
        while (p.size() > 1 && same(p.back(), p.front()))
            p.pop_back();
    if (p.size() < 2 || (closed && p.size() < 3))
        return polyline(p, closed);

    // The sequence of the walk: a closed loop from its sharpest corner back to it.
    std::vector<Point> q;
    if (closed) {
        std::size_t first = 0;
        double sharpest = -1.0;
        for (std::size_t i = 0; i < p.size(); ++i) {
            const double t = turnAt(p, i);
            if (t > sharpest) {
                sharpest = t;
                first = i;
            }
        }
        q.reserve(p.size() + 1);
        for (std::size_t i = 0; i <= p.size(); ++i)
            q.push_back(p[(first + i) % p.size()]);
    } else {
        q = p;
    }
    const std::size_t last = q.size() - 1;
    const Fitter fit(q, tol);

    Path out;
    out.closed = closed;
    std::size_t s = 0;
    while (s < last) {
        // A closed loop is not one span (its chord would be a point): at least two.
        const std::size_t maxLen = (closed && s == 0) ? last - 1 : last - s;
        double bulge = 0.0, b = 0.0;
        std::size_t good = 1;
        int goodKind = 1;
        std::size_t bad = 0;                       // 0: none found
        for (std::size_t len = 2; ; len *= 2) {
            const std::size_t tryLen = len < maxLen ? len : maxLen;
            if (tryLen <= good)
                break;
            const int kind = fit.accept(s, s + tryLen, &b);
            if (kind != 0) {
                good = tryLen;
                goodKind = kind;
                bulge = b;
                if (tryLen == maxLen)
                    break;
            } else {
                bad = tryLen;
                break;
            }
        }
        if (bad != 0) {
            std::size_t lo = good, hi = bad;
            while (hi - lo > 1) {
                const std::size_t mid = lo + (hi - lo) / 2;
                const int kind = fit.accept(s, s + mid, &b);
                if (kind != 0) {
                    lo = mid;
                    goodKind = kind;
                    bulge = b;
                } else {
                    hi = mid;
                }
            }
            good = lo;                             // goodKind and bulge are those of lo
        }
        Vertex v;
        v.p = q[s];
        v.bulge = goodKind == 2 ? bulge : 0.0;
        out.v.push_back(v);
        s += good;
    }
    if (!closed) {
        Vertex v;
        v.p = q[last];
        out.v.push_back(v);
    }
    return out;
}

} // namespace camclip
