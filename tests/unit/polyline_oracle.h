// CamClip v1. SPDX-License-Identifier: MIT
//
// The reference of the polyline operations (fitArcs, simplify, tidy; G13, P24 and P25),
// written for the tests and independent of the library: distances in long double from the
// centre form of every segment, an exact orientation (products split without error, summed in
// an expansion), and the local Hausdorff distance of a result whose vertices are input vertices.
//
// localHausdorff(in, out): each segment of out runs between two vertices of in (matched by
// their coordinates, bit for bit, in order; a closed out may start at any vertex of in). For
// each such segment S and the piece Q of in between its ends, both directions are measured on
// certified bounds (certifiedMax: every input segment of Q against S, and S against the nearest
// segment of Q, split from `samples` parts until the bound is within 2^-40 of the lengths, or
// 2^-24 of itself, of the true maximum; sample points alone can miss the largest distance between
// them). A bound on every local pair is a bound
// on the Hausdorff distance of the whole paths (the pieces cover both paths).
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "camclip/types.h"

namespace camclip {
namespace test {
namespace polyref {

using Real = long double;
const Real kPiL = 3.14159265358979323846264338327950288L;

struct SegL {
    Real ax = 0, ay = 0, bx = 0, by = 0;
    bool arc = false;
    Real cx = 0, cy = 0, r = 0, sweep = 0;   // sweep signed, counter-clockwise positive
};

inline SegL makeSeg(Point a, Point b, double bulge)
{
    SegL s;
    s.ax = a.x;
    s.ay = a.y;
    s.bx = b.x;
    s.by = b.y;
    if (bulge == 0.0 || (a.x == b.x && a.y == b.y))
        return s;
    s.arc = true;
    const Real B = bulge;
    const Real dx = s.bx - s.ax, dy = s.by - s.ay;
    const Real c = std::sqrt(dx * dx + dy * dy);
    const Real k = (1 - B * B) / (4 * B);
    s.cx = (s.ax + s.bx) / 2 - dy * k;
    s.cy = (s.ay + s.by) / 2 + dx * k;
    s.r = c * (1 + B * B) / (4 * std::fabs(B));
    s.sweep = 4 * std::atan(B);
    return s;
}

inline Real distLine(const SegL& s, Real px, Real py)
{
    const Real dx = s.bx - s.ax, dy = s.by - s.ay;
    const Real dd = dx * dx + dy * dy;
    Real t = dd > 0 ? ((px - s.ax) * dx + (py - s.ay) * dy) / dd : 0;
    t = t < 0 ? 0 : (t > 1 ? 1 : t);
    return std::hypot(px - (s.ax + t * dx), py - (s.ay + t * dy));
}

inline Real dist(const SegL& s, Real px, Real py)
{
    if (!s.arc)
        return distLine(s, px, py);
    const Real ux = s.ax - s.cx, uy = s.ay - s.cy, vx = px - s.cx, vy = py - s.cy;
    Real phi = std::atan2(ux * vy - uy * vx, ux * vx + uy * vy);
    if (s.sweep < 0)
        phi = -phi;
    if (phi < 0)
        phi += 2 * kPiL;
    if (phi <= std::fabs(s.sweep))
        return std::fabs(std::hypot(vx, vy) - s.r);
    return std::fmin(std::hypot(px - s.ax, py - s.ay), std::hypot(px - s.bx, py - s.by));
}

inline void pointAt(const SegL& s, Real t, Real& x, Real& y)
{
    if (t <= 0) {
        x = s.ax;
        y = s.ay;
        return;
    }
    if (t >= 1) {
        x = s.bx;
        y = s.by;
        return;
    }
    if (!s.arc) {
        x = s.ax + t * (s.bx - s.ax);
        y = s.ay + t * (s.by - s.ay);
        return;
    }
    const Real ang = t * s.sweep, c = std::cos(ang), sn = std::sin(ang);
    const Real ux = s.ax - s.cx, uy = s.ay - s.cy;
    x = s.cx + ux * c - uy * sn;
    y = s.cy + ux * sn + uy * c;
}

inline Real sagitta(const SegL& s)
{
    if (!s.arc)
        return 0;
    const Real q = std::sin(s.sweep / 4);
    return 2 * s.r * q * q;                  // r (1 - cos(sweep / 2)) without its cancellation
}

// ---- Certified maxima of a distance along a segment.
//
// The largest distance from the points of a segment (or of its part [t0, t1]) to a target set is
// bounded from above on the hull of the part: its two ends, and for an arc part of at most a
// quarter turn the meeting point of its end tangents (the part lies in that triangle).
//
//   target a line segment: the distance to it is convex, so on the hull it is largest at a
//     vertex of the hull;
//   target an arc of at most half a turn, the hull inside its wedge (a convex cone; every hull
//     vertex in it): there the distance to the arc is | |x - c| - r |, and on the hull |x - c| is
//     largest at a vertex (convex) and smallest at the distance of c from the hull;
//     If the part is itself an arc (c', r'), at most |c' - c| + |r' - r| as well.
//   otherwise: the distance is 1-Lipschitz, so it is at most its value at one hull vertex plus
//     the largest distance of the hull from that vertex.
//
// certifiedMax splits the segment into parts (an arc into parts of at most a quarter turn, then
// halves) and keeps the largest value measured at a point (a lower bound of the maximum) and the
// largest upper bound of a part that is not split further; a part is split while its bound
// exceeds the largest measured value by more than prec and by more than 2^-24 of it. The result
// is the largest bound of the parts: the maximum is certainly not above it, and is within that
// margin of it.

inline Real segLen(const SegL& s)
{
    if (!s.arc)
        return std::hypot(s.bx - s.ax, s.by - s.ay);
    return s.r * std::fabs(s.sweep);
}

struct HullL {
    Real x[3] = {0, 0, 0}, y[3] = {0, 0, 0};
    int n = 0;
};

inline HullL hullOf(const SegL& s, Real t0, Real t1)
{
    HullL h;
    pointAt(s, t0, h.x[0], h.y[0]);
    pointAt(s, t1, h.x[1], h.y[1]);
    h.n = 2;
    if (s.arc) {
        Real xm, ym;
        pointAt(s, (t0 + t1) / 2, xm, ym);
        const Real k = 1 / std::cos((t1 - t0) * s.sweep / 2);
        h.x[2] = s.cx + (xm - s.cx) * k;
        h.y[2] = s.cy + (ym - s.cy) * k;
        h.n = 3;
    }
    return h;
}

// Whether (px, py) lies in the closed wedge of the arc s (the cone from its centre over it).
inline bool inWedge(const SegL& s, Real px, Real py)
{
    const Real ux = s.ax - s.cx, uy = s.ay - s.cy, vx = px - s.cx, vy = py - s.cy;
    Real phi = std::atan2(ux * vy - uy * vx, ux * vx + uy * vy);
    if (s.sweep < 0)
        phi = -phi;
    if (phi < 0)
        phi += 2 * kPiL;
    return phi <= std::fabs(s.sweep);
}

// The distance of (px, py) from the hull (a segment or a triangle).
inline Real distToHull(const HullL& h, Real px, Real py)
{
    auto segDist = [&](int i, int j) {
        SegL e;
        e.ax = h.x[i];
        e.ay = h.y[i];
        e.bx = h.x[j];
        e.by = h.y[j];
        return distLine(e, px, py);
    };
    if (h.n == 2)
        return segDist(0, 1);
    Real sgn[3];
    for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3;
        sgn[i] = (h.x[j] - h.x[i]) * (py - h.y[i]) - (h.y[j] - h.y[i]) * (px - h.x[i]);
    }
    if ((sgn[0] >= 0 && sgn[1] >= 0 && sgn[2] >= 0) || (sgn[0] <= 0 && sgn[1] <= 0 && sgn[2] <= 0))
        return 0;
    return std::fmin(segDist(0, 1), std::fmin(segDist(1, 2), segDist(2, 0)));
}

// An upper bound of the distance to the target t of every point of the hull h, which holds a
// part of the segment s.
inline Real hullBound(const HullL& h, const SegL& t, const SegL& s)
{
    Real worst = 0;
    if (!t.arc) {
        for (int i = 0; i < h.n; ++i)
            worst = std::fmax(worst, distLine(t, h.x[i], h.y[i]));
        return worst;
    }
    bool wedge = std::fabs(t.sweep) <= kPiL;
    for (int i = 0; i < h.n && wedge; ++i)
        wedge = inWedge(t, h.x[i], h.y[i]);
    if (wedge) {
        Real gmax = 0;
        for (int i = 0; i < h.n; ++i)
            gmax = std::fmax(gmax, std::hypot(h.x[i] - t.cx, h.y[i] - t.cy));
        const Real gmin = distToHull(h, t.cx, t.cy);
        const Real b = std::fmax(Real(0), std::fmax(gmax - t.r, t.r - gmin));
        if (!s.arc)
            return b;
        // An arc part (centre c', radius r') in the wedge: |p - c| is within |c' - c| of r' for
        // every point p of it, so its distance | |p - c| - r | from the arc is at most
        // |c' - c| + |r' - r| (an arc against itself measures 0 without splitting).
        return std::fmin(b, std::hypot(s.cx - t.cx, s.cy - t.cy) + std::fabs(s.r - t.r));
    }
    Real reach = 0;
    for (int i = 1; i < h.n; ++i)
        reach = std::fmax(reach, std::hypot(h.x[i] - h.x[0], h.y[i] - h.y[0]));
    return dist(t, h.x[0], h.y[0]) + reach;
}

// The certified maximum over s of the distance to the set of targets (the nearest of them).
inline Real certifiedMax(const SegL& s, const SegL* targetsIn, std::size_t countIn, int grid, Real prec)
{
    // Arc targets of more than a quarter turn are split into parts of at most a quarter turn (the
    // same point set): the wedge bound of hullBound needs a target of at most half a turn, and
    // without it an arc part against a big arc would fall back to the Lipschitz bound, which
    // shrinks only linearly with the part.
    std::vector<SegL> split;
    split.reserve(countIn);
    for (std::size_t i = 0; i < countIn; ++i) {
        const SegL& t = targetsIn[i];
        const int parts = t.arc ? static_cast<int>(std::ceil(std::fabs(t.sweep) / (kPiL / 2))) : 1;
        if (parts <= 1) {
            split.push_back(t);
            continue;
        }
        for (int k = 0; k < parts; ++k) {
            SegL u = t;
            pointAt(t, static_cast<Real>(k) / parts, u.ax, u.ay);
            pointAt(t, static_cast<Real>(k + 1) / parts, u.bx, u.by);
            u.sweep = t.sweep / parts;
            split.push_back(u);
        }
    }
    const SegL* targets = split.data();
    const std::size_t count = split.size();
    // The boxes of the targets: a target whose box is at least as far from the query (a point,
    // or the hull's box) as the smallest value so far cannot lower it. The scan starts at the
    // target that was nearest last time, so the smallest value is found early.
    std::vector<Real> tb(4 * count);
    for (std::size_t i = 0; i < count; ++i) {
        const SegL& t = targets[i];
        Real x0 = std::fmin(t.ax, t.bx), x1 = std::fmax(t.ax, t.bx);
        Real y0 = std::fmin(t.ay, t.by), y1 = std::fmax(t.ay, t.by);
        if (t.arc) {
            x0 = std::fmin(x0, t.cx - t.r);
            x1 = std::fmax(x1, t.cx + t.r);
            y0 = std::fmin(y0, t.cy - t.r);
            y1 = std::fmax(y1, t.cy + t.r);
        }
        tb[4 * i] = x0;
        tb[4 * i + 1] = y0;
        tb[4 * i + 2] = x1;
        tb[4 * i + 3] = y1;
    }
    // A uniform grid over the boxes, about one target to a cell: a query visits the cells near
    // its box, then those within the smallest value found of it.
    Real gx0 = 0, gy0 = 0, gx1 = 0, gy1 = 0, side = 0;
    for (std::size_t i = 0; i < count; ++i) {
        gx0 = i == 0 ? tb[0] : std::fmin(gx0, tb[4 * i]);
        gy0 = i == 0 ? tb[1] : std::fmin(gy0, tb[4 * i + 1]);
        gx1 = i == 0 ? tb[2] : std::fmax(gx1, tb[4 * i + 2]);
        gy1 = i == 0 ? tb[3] : std::fmax(gy1, tb[4 * i + 3]);
        side += std::fmax(tb[4 * i + 2] - tb[4 * i], tb[4 * i + 3] - tb[4 * i + 1]);
    }
    side = count > 0 ? side / static_cast<Real>(count) : 1;
    long nx = 1, ny = 1;
    if (side > 0) {
        nx = std::min(256L, 1 + static_cast<long>((gx1 - gx0) / side));
        ny = std::min(256L, 1 + static_cast<long>((gy1 - gy0) / side));
    }
    const Real cw = (gx1 - gx0) / static_cast<Real>(nx), ch = (gy1 - gy0) / static_cast<Real>(ny);
    auto cellX = [&](Real x) {
        const long c = cw > 0 ? static_cast<long>(std::floor((x - gx0) / cw)) : 0;
        return c < 0 ? 0L : (c >= nx ? nx - 1 : c);
    };
    auto cellY = [&](Real y) {
        const long c = ch > 0 ? static_cast<long>(std::floor((y - gy0) / ch)) : 0;
        return c < 0 ? 0L : (c >= ny ? ny - 1 : c);
    };
    std::vector<std::vector<std::size_t>> cells(static_cast<std::size_t>(nx * ny));
    for (std::size_t i = 0; i < count; ++i)
        for (long cx = cellX(tb[4 * i]); cx <= cellX(tb[4 * i + 2]); ++cx)
            for (long cy = cellY(tb[4 * i + 1]); cy <= cellY(tb[4 * i + 3]); ++cy)
                cells[static_cast<std::size_t>(cx * ny + cy)].push_back(i);
    std::vector<unsigned> seen(count, 0);
    unsigned stamp = 0;
    // The smallest of value(i) over the targets, skipping those whose box is at least as far
    // from the query box [x0, x1] x [y0, y1] as the smallest value so far.
    auto smallest = [&](Real x0, Real y0, Real x1, Real y1, auto value) {
        ++stamp;
        Real best = -1;
        auto visit = [&](Real r) {
            for (long cx = cellX(x0 - r); cx <= cellX(x1 + r); ++cx)
                for (long cy = cellY(y0 - r); cy <= cellY(y1 + r); ++cy)
                    for (const std::size_t i : cells[static_cast<std::size_t>(cx * ny + cy)]) {
                        if (seen[i] == stamp)
                            continue;
                        if (best >= 0) {
                            const Real dx = std::fmax(Real(0), std::fmax(tb[4 * i] - x1, x0 - tb[4 * i + 2]));
                            const Real dy = std::fmax(Real(0), std::fmax(tb[4 * i + 1] - y1, y0 - tb[4 * i + 3]));
                            if (dx * dx + dy * dy >= best * best)
                                continue;        // every point of the query is that far from it
                        }
                        seen[i] = stamp;
                        const Real v = value(i);
                        if (best < 0 || v < best)
                            best = v;
                    }
        };
        // The cells of the query box (or, if they hold nothing, every cell), then every cell
        // within the smallest value found: a target outside them is farther than it.
        visit(0);
        if (best < 0)
            visit(std::fmax(gx1 - gx0, gy1 - gy0) + std::fmax(x1 - x0, y1 - y0) + 1);
        else
            visit(best);
        return best < 0 ? Real(0) : best;
    };
    auto lower = [&](Real t) {
        Real x, y;
        pointAt(s, t, x, y);
        return smallest(x, y, x, y, [&](std::size_t i) { return dist(targets[i], x, y); });
    };
    auto upper = [&](Real t0, Real t1) {
        const HullL h = hullOf(s, t0, t1);
        Real hx0 = h.x[0], hx1 = h.x[0], hy0 = h.y[0], hy1 = h.y[0];
        for (int k = 1; k < h.n; ++k) {
            hx0 = std::fmin(hx0, h.x[k]);
            hx1 = std::fmax(hx1, h.x[k]);
            hy0 = std::fmin(hy0, h.y[k]);
            hy1 = std::fmax(hy1, h.y[k]);
        }
        return smallest(hx0, hy0, hx1, hy1, [&](std::size_t i) { return hullBound(h, targets[i], s); });
    };
    int n0 = grid < 1 ? 1 : grid;
    if (s.arc) {
        const int quarters = static_cast<int>(std::ceil(std::fabs(s.sweep) / (kPiL / 2)));
        n0 = n0 < quarters ? quarters : n0;
    }
    struct Part {
        Real t0, t1;
    };
    std::vector<Part> stack;
    Real measured = 0;
    for (int i = 0; i <= n0; ++i)
        measured = std::fmax(measured, lower(static_cast<Real>(i) / n0));
    for (int i = 0; i < n0; ++i)
        stack.push_back(Part{static_cast<Real>(i) / n0, static_cast<Real>(i + 1) / n0});
    Real bound = measured;
    long budget = 400000;
    while (!stack.empty()) {
        const Part p = stack.back();
        stack.pop_back();
        const Real u = upper(p.t0, p.t1);
        // Within prec, or within 2^-24 of the value measured (the bound is then that close).
        const Real slack = std::fmax(prec, std::ldexp(measured, -24));
        if (u <= measured + slack || budget <= 0 || !(p.t1 - p.t0 > Real(1e-15))) {
            bound = std::fmax(bound, u);
            continue;
        }
        --budget;
        const Real tm = (p.t0 + p.t1) / 2;
        measured = std::fmax(measured, lower(tm));
        stack.push_back(Part{p.t0, tm});
        stack.push_back(Part{tm, p.t1});
    }
    return std::fmax(bound, measured);
}

// ---- Exact orientation of (a, b, c): the sign of (b - a) x (c - a).

inline void twoProduct(double a, double b, double& p, double& e)
{
    p = a * b;
    const double ca = 134217729.0 * a, cb = 134217729.0 * b;
    const double ah = ca - (ca - a), al = a - ah;
    const double bh = cb - (cb - b), bl = b - bh;
    e = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
}

inline void growExpansion(std::vector<double>& e, double x)
{
    std::size_t out = 0;
    for (double v : e) {
        const double s = x + v;
        const double bv = s - x;
        const double err = (x - (s - bv)) + (v - bv);
        if (err != 0.0)
            e[out++] = err;
        x = s;
    }
    e.resize(out);
    e.push_back(x);
}

inline int orientSign(Point a, Point b, Point c)
{
    // bx cy - bx ay - ax cy - by cx + ax by + ay cx
    const double xs[6] = {b.x, -b.x, -a.x, -b.y, a.x, a.y};
    const double ys[6] = {c.y, a.y, c.y, c.x, b.y, c.x};
    std::vector<double> e;
    for (int i = 0; i < 6; ++i) {
        double p = 0.0, err = 0.0;
        twoProduct(xs[i], ys[i], p, err);
        growExpansion(e, err);
        growExpansion(e, p);
    }
    for (std::size_t i = e.size(); i-- > 0;)
        if (e[i] != 0.0)
            return e[i] > 0.0 ? 1 : -1;
    return 0;
}

// ---- Local Hausdorff of a result whose vertices are input vertices.

struct Local {
    bool mapped = true;      // every output vertex found in order among the input vertices
    Real toOut = 0;          // largest distance of an input point from its output segment
    Real toIn = 0;           // largest distance of an output point from its input piece
    // With a side: the largest distance of an input vertex of a replaced piece strictly on the
    // wrong side of its chord, and their count (exact orientation).
    Real wrongSide = 0;
    long wrongCount = 0;
    std::size_t segments = 0;
};

inline Point vtx(const Path& p, std::size_t i) { return p.v[i % p.v.size()].p; }

inline bool samePt(Point a, Point b) { return a.x == b.x && a.y == b.y; }

inline SegL segOfPath(const Path& p, std::size_t i)
{
    const std::size_t n = p.v.size();
    return makeSeg(p.v[i % n].p, p.v[(i + 1) % n].p, p.v[i % n].bulge);
}

// side: 0 none, +1 the result must not pass to the left of the input (KeepOff::Left), -1 not
// to the right.
inline Local localHausdorff(const Path& in, const Path& out, int samples, int side = 0)
{
    Local L;
    const std::size_t n = in.v.size(), m = out.v.size();
    if (m == 0 || n == 0) {
        L.mapped = m == n;
        return L;
    }
    std::size_t j = 0;
    if (in.closed) {
        while (j < n && !samePt(in.v[j].p, out.v[0].p))
            ++j;
    }
    if (j >= n || !samePt(in.v[j].p, out.v[0].p)) {
        L.mapped = false;
        return L;
    }
    const std::size_t j0 = j;
    const std::size_t outSegs = out.closed ? m : m - 1;
    const std::size_t limit = in.closed ? j0 + n : n - 1;
    std::vector<SegL> piece;
    for (std::size_t i = 0; i < outSegs; ++i) {
        const Point target = out.v[(i + 1) % m].p;
        std::size_t j1 = j + 1;
        if (out.closed && i + 1 == m) {
            j1 = j0 + n;
        } else {
            while (j1 <= limit && !samePt(vtx(in, j1), target))
                ++j1;
        }
        if (j1 > limit) {
            L.mapped = false;
            return L;
        }
        const SegL S = makeSeg(out.v[i].p, target, out.v[i].bulge);
        piece.clear();
        Real scale = segLen(S);
        for (std::size_t k = j; k < j1; ++k) {
            piece.push_back(segOfPath(in, k));
            scale += segLen(piece.back());
        }
        // Certified both ways (certifiedMax): the bound of each local pair, within 2^-40 of the
        // lengths involved, or 2^-24 of itself, of the true maximum.
        const Real prec = std::ldexp(scale, -40);
        for (const SegL& q : piece)
            L.toOut = std::fmax(L.toOut, certifiedMax(q, &S, 1, 1, prec));
        L.toIn = std::fmax(L.toIn, certifiedMax(S, piece.data(), piece.size(), samples, prec));
        if (side != 0 && j1 > j + 1 && out.v[i].bulge == 0.0) {
            for (std::size_t k = j + 1; k < j1; ++k) {
                const Point v = vtx(in, k);
                const int o = orientSign(out.v[i].p, target, v);
                // Left forbidden: an input vertex to the right of the chord (the chord passes
                // to its left).
                if ((side > 0 && o < 0) || (side < 0 && o > 0)) {
                    ++L.wrongCount;
                    const Real d = distLine(S, v.x, v.y);
                    if (d > L.wrongSide)
                        L.wrongSide = d;
                }
            }
        }
        ++L.segments;
        j = j1;
    }
    return L;
}

} // namespace polyref
} // namespace test
} // namespace camclip
