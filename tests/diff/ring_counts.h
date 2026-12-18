// CamClip v1. SPDX-License-Identifier: MIT
//
// Ring and hole counts against Clipper2 where no feature is within 4 (e + g) of degenerate
// (the brackets), for d_offset (DO4). The rule is that of d_boolean's DB4:
// the counts are compared when Clipper2's inner and outer results agree on both, no ring of
// either is thinner than 4 (e + g) (area below 2 (e + g) times its perimeter), no two rings of
// either come within 4 (e + g) of one another, and no two loops of CamClip's result do.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "camclip/types.h"
#include "clipper_oracle.h"
#include "oracle.h"

namespace camclip {
namespace test {
namespace rings {

// The least distance between two different loops, from below: sampled at the vertices and 16
// points per segment, less half the sample spacing.
inline double leastSeparation(const Paths& ps)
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

inline long double segPointDistance(Point p, Point a, Point b)
{
    const long double dx = static_cast<long double>(b.x) - a.x, dy = static_cast<long double>(b.y) - a.y;
    const long double px = static_cast<long double>(p.x) - a.x, py = static_cast<long double>(p.y) - a.y;
    const long double ll = dx * dx + dy * dy;
    long double t = ll > 0 ? (px * dx + py * dy) / ll : 0.0L;
    t = std::min(1.0L, std::max(0.0L, t));
    return std::hypot(px - t * dx, py - t * dy);
}

// The distance between two straight segments, in long double: 0 where they cross.
inline long double segSegDistance(Point a, Point b, Point c, Point d)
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

// The least distance between two different rings of a Clipper2 result if it is under `limit`
// (else `limit`), by a sweep along x over the edges' boxes grown by `limit`.
inline double ringSeparation(const std::vector<C2Node>& t, double limit)
{
    struct Edge {
        double      x0, x1, y0, y1;
        std::size_t ring;
        Point       a, b;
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

inline double ringPerimeter(const Ring& r)
{
    double s = 0.0;
    for (std::size_t i = 0; i < r.size(); ++i)
        s += std::hypot(r[(i + 1) % r.size()].x - r[i].x, r[(i + 1) % r.size()].y - r[i].y);
    return s;
}

struct Counts {
    long rings = 0, holes = 0;
};

inline Counts countsOf(const std::vector<C2Node>& t)
{
    Counts c;
    for (const C2Node& n : t) {
        ++c.rings;
        c.holes += n.depth % 2;
    }
    return c;
}

// Whether the counts may be compared (the rule above), and Clipper2's counts if so.
inline bool comparable(const std::vector<C2Node>& ti, const std::vector<C2Node>& to, const Paths& ours, double e, double gr,
                       Counts& c2)
{
    const Counts ci = countsOf(ti), co = countsOf(to);
    if (ci.rings != co.rings || ci.holes != co.holes)
        return false;
    for (const std::vector<C2Node>* t : {&ti, &to})
        for (const C2Node& n : *t)
            if (std::fabs(c2Area(n.ring)) < 2.0 * (e + gr) * ringPerimeter(n.ring))
                return false;
    const double near = 4.0 * (e + gr);
    if (ringSeparation(ti, near) < near || ringSeparation(to, near) < near)
        return false;
    if (leastSeparation(ours) <= near)
        return false;
    c2 = ci;
    return true;
}

} // namespace rings
} // namespace test
} // namespace camclip
