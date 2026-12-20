// CamClip v1. SPDX-License-Identifier: MIT
//
// The pieces of one patch (the table of cases). See
// patches.h for the parameters and the kinds of the sides.
//
// Why each piece is a simple loop. On a part of the parameter rectangle where the Jacobian
// J = cross(s', g') does not vanish in the interior, F is one-to-one:
//
//   line, line    F is affine with the constant determinant cross(es, eg); parallel segments
//                 (J = 0) give a set without area, which is left out: it lies on the boundary of
//                 the translates of the shape that the sweep already holds.
//   line s, arc g J(p, q) = rg dot(es, u(q)), zero where the tangent of g is parallel to es. If
//                 F(p1, q1) = F(p2, q2) with q1 != q2 in one part, g(q1) - g(q2) = (p2 - p1) es is
//                 parallel to es; but a chord of a circle is parallel to the tangent at the middle
//                 angle (q1 + q2) / 2, which lies inside the part, where the tangent is not
//                 parallel to es. So q1 = q2, and then p1 = p2.
//   arc s, line g the same with the roles exchanged: J(p, q) = -rs dot(eg, u(p)).
//   arc, arc      F(p, q) = cs + cg + rs u(p) + rg u(q), J = rs rg sin(q - p): zero on the
//                 diagonals q - p = k pi (normals parallel). For a point z let w = z - cs - cg;
//                 the solutions are the points X = rs u(p) with |w - X| = rg, at most two, mirror
//                 images in the line through 0 and w, and the mirror changes the sign of
//                 cross(X, w - X) = rs rg sin(q - p). Inside one strip k pi < q - p < (k + 1) pi
//                 the sign is fixed, so there is one solution at most, and since each arc spans
//                 at most half a turn, u(p) and u(q) fix p and q. (w = 0 needs rs = rg and
//                 q = p + pi: a diagonal, the side of a part, not its interior.)
//
// F is then a local homeomorphism inside each part and one-to-one on it, so the image of the
// part's boundary is a closed curve without crossings that bounds the image of the part; it runs
// counter-clockwise iff J > 0 and the part's boundary is taken counter-clockwise in the (p, q)
// plane. The parts are closed and cover the rectangle, so their images cover the patch.
//
// Every point is formed as (a point of s) + (a point of g), each of which is a stored end where
// the parameter is at an end, so the corners of neighbouring patches, and the translated shape
// at the start of the path, are the same doubles.

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <numeric>

#include "core/pathops.h"
#include "sweep/patches.h"

#include "core/threadstate.h"

namespace camclip {
namespace detail {

namespace {

const double kPi = 3.14159265358979323846;

struct SweepTestState {
    bool shortcut = true;
    bool cancel = true;
    SweepStats stats;
};

SweepTestState& testState()
{
    return perThread<SweepTestState>();
}

// A loop under construction: vertex i starts segment i.
struct Loop {
    Path p;
    void put(Point a, double bulge, const Tag& tag)
    {
        camclip::Vertex v;
        v.p = a;
        v.bulge = bulge;
        v.tag = tag;
        p.v.push_back(v);
    }
};

// Closes the loop and appends it, reversed if its parameter polygon maps with J < 0.
void emit(Loop& L, int sign, Paths& out)
{
    L.p.closed = true;
    if (sign < 0)
        out.push_back(reversedPath(L.p));
    else
        out.push_back(L.p);
}

double bulgeOfAngle(double delta) { return std::tan(delta / 4.0); }

// The angles theta = base + m pi strictly inside (lo, hi), ascending.
void cutsInside(double base, double lo, double hi, std::vector<double>& cuts)
{
    cuts.clear();
    const double m0 = std::floor((lo - base) / kPi);
    for (double m = m0; m <= m0 + 3.0; m += 1.0) {
        const double t = base + m * kPi;
        if (t > lo && t < hi)
            cuts.push_back(t);
    }
}

// line s, line g: one parallelogram, (0,0) (1,0) (1,1) (0,1) in (p, q).
int lineLine(const SweepSeg& s, const SweepSeg& g, const Tag& sTag, const Tag& gTag, Paths& out)
{
    const double J = cross(sub(s.b, s.a), sub(g.b, g.a));
    if (J == 0.0) {
        ++testState().stats.parallel;
        return 0;
    }
    if (J > 0.0)
        return 0;                       // back-facing: covered by the rest (patches.h)
    Loop L;
    L.put(add(s.a, g.a), 0.0, sTag);
    L.put(add(s.b, g.a), 0.0, gTag);
    L.put(add(s.b, g.b), 0.0, sTag);
    L.put(add(s.a, g.b), 0.0, gTag);
    emit(L, -1, out);
    return 1;
}

// line s, arc g: g cut where its tangent is parallel to s; per part (p, q) in [0,1] x [t0, t1]:
// (0,t0) (1,t0) (1,t1) (0,t1). The copies of g are at s.b (right side) and s.a (left side).
int lineArc(const SweepSeg& s, const SweepSeg& g, const Tag& sTag, const Tag& gTag, const PatchSplits& sp, Paths& out)
{
    const Point e = sub(s.b, s.a);
    std::vector<double> cuts;
    cutsInside(std::atan2(e.y, e.x) + kPi / 2.0, g.lo, g.hi, cuts);
    cuts.insert(cuts.begin(), g.lo);
    cuts.push_back(g.hi);
    const double sigma = g.bulge > 0.0 ? 1.0 : -1.0;   // the angle runs with g, or against it
    int n = 0;
    for (std::size_t i = 0; i + 1 < cuts.size(); ++i) {
        const double t0 = cuts[i], t1 = cuts[i + 1];
        const double tm = 0.5 * (t0 + t1);
        const double J = e.x * std::cos(tm) + e.y * std::sin(tm);
        if (!(J * sigma < 0.0))
            continue;                   // back-facing or degenerate
        const Point g0 = arcPointAt(g, t0), g1 = arcPointAt(g, t1);
        Loop L;
        L.put(add(s.a, g0), 0.0, sTag);
        putArc(L.p, g, s.b, t0, t1, gTag, sp.gAtSEnd);
        L.put(add(s.b, g1), 0.0, sTag);
        putArc(L.p, g, s.a, t1, t0, gTag, sp.gAtSStart);
        emit(L, J > 0.0 ? 1 : -1, out);
        ++n;
    }
    return n;
}

// arc s, line g: s cut where its tangent is parallel to g; per part (p, q) in [t0, t1] x [0, 1]:
// (t0,0) (t1,0) (t1,1) (t0,1). The copies of s are at g.a (bottom) and g.b (top).
int arcLine(const SweepSeg& s, const SweepSeg& g, const Tag& sTag, const Tag& gTag, const PatchSplits& sp, Paths& out)
{
    const Point e = sub(g.b, g.a);
    std::vector<double> cuts;
    cutsInside(std::atan2(e.y, e.x) + kPi / 2.0, s.lo, s.hi, cuts);
    cuts.insert(cuts.begin(), s.lo);
    cuts.push_back(s.hi);
    const double sigma = s.bulge > 0.0 ? 1.0 : -1.0;
    int n = 0;
    for (std::size_t i = 0; i + 1 < cuts.size(); ++i) {
        const double t0 = cuts[i], t1 = cuts[i + 1];
        const double tm = 0.5 * (t0 + t1);
        const double J = -(e.x * std::cos(tm) + e.y * std::sin(tm));
        if (!(J * sigma < 0.0))
            continue;
        const Point s0 = arcPointAt(s, t0), s1 = arcPointAt(s, t1);
        Loop L;
        putArc(L.p, s, g.a, t0, t1, sTag, sp.sAtGStart);
        L.put(add(s1, g.a), 0.0, gTag);
        putArc(L.p, s, g.b, t1, t0, sTag, sp.sAtGEnd);
        L.put(add(s0, g.b), 0.0, gTag);
        emit(L, J > 0.0 ? 1 : -1, out);
        ++n;
    }
    return n;
}

// A vertex of a part of the (p, q) rectangle of two arcs.
struct PV {
    double p, q;
};

// Sutherland-Hodgman against one diagonal: keep q - p >= level (above) or <= level. The sides of
// the polygon are horizontal, vertical, or diagonals of another level (parallel to this one), so
// a crossing lies on a horizontal or a vertical side and keeps that side's fixed coordinate
// exactly.
void clipDiagonal(std::vector<PV>& poly, double level, bool above)
{
    std::vector<PV> out;
    const std::size_t n = poly.size();
    auto inside = [&](const PV& v) {
        const double d = v.q - v.p;
        return above ? d >= level : d <= level;
    };
    auto crossing = [&](const PV& a, const PV& b) {
        PV r;
        if (a.q == b.q) {
            r.q = a.q;
            r.p = std::min(std::max(a.q - level, std::min(a.p, b.p)), std::max(a.p, b.p));
        } else {
            r.p = a.p;
            r.q = std::min(std::max(a.p + level, std::min(a.q, b.q)), std::max(a.q, b.q));
        }
        return r;
    };
    for (std::size_t i = 0; i < n; ++i) {
        const PV& a = poly[i];
        const PV& b = poly[(i + 1) % n];
        const bool ia = inside(a), ib = inside(b);
        if (ia && ib) {
            out.push_back(b);
        } else if (ia) {
            out.push_back(crossing(a, b));
        } else if (ib) {
            out.push_back(crossing(a, b));
            out.push_back(b);
        }
    }
    poly.swap(out);
}

// arc s, arc g: the rectangle [s.lo, s.hi] x [g.lo, g.hi] cut along the diagonals q - p = k pi
// strictly inside it; each part is counter-clockwise in (p, q), and J has the sign of
// sin(q - p): + in a strip (k pi, (k + 1) pi) with k even, - with k odd.
int arcArc(const SweepSeg& s, const SweepSeg& g, const Tag& sTag, const Tag& gTag, const Tag& envTag,
           const PatchSplits& sp, Paths& out)
{
    const double dmin = g.lo - s.hi, dmax = g.hi - s.lo;
    const double kLo = std::floor(dmin / kPi) + 1.0;   // least level strictly above dmin
    const double kHi = std::ceil(dmax / kPi) - 1.0;    // largest level strictly below dmax
    const double sigma = (s.bulge > 0.0) == (g.bulge > 0.0) ? 1.0 : -1.0;
    int n = 0;
    for (double k = kLo - 1.0; k <= kHi; k += 1.0) {
        const double Jsign = static_cast<long long>(k) % 2 == 0 ? 1.0 : -1.0;
        if (!(Jsign * sigma < 0.0))
            continue;                   // back-facing

        // The strip (k pi, (k + 1) pi), clipped where its levels lie inside the rectangle.
        std::vector<PV> poly = {{s.lo, g.lo}, {s.hi, g.lo}, {s.hi, g.hi}, {s.lo, g.hi}};
        if (k >= kLo)
            clipDiagonal(poly, k * kPi, true);
        if (k + 1.0 <= kHi)
            clipDiagonal(poly, (k + 1.0) * kPi, false);
        // Repeated vertices (a level through a corner) go.
        std::vector<PV> v;
        for (const PV& x : poly)
            if (v.empty() || x.p != v.back().p || x.q != v.back().q)
                v.push_back(x);
        while (v.size() > 1 && v.front().p == v.back().p && v.front().q == v.back().q)
            v.pop_back();
        if (v.size() < 3)
            continue;
        // The copies at the ends: g.lo and g.hi are the path points plo and phi of g, s.lo and
        // s.hi the shape points plo and phi of s.
        const bool gCcw = g.bulge > 0.0, sCcw = s.bulge > 0.0;
        const std::vector<double>* sAtLo = gCcw ? sp.sAtGStart : sp.sAtGEnd;
        const std::vector<double>* sAtHi = gCcw ? sp.sAtGEnd : sp.sAtGStart;
        const std::vector<double>* gAtLo = sCcw ? sp.gAtSStart : sp.gAtSEnd;
        const std::vector<double>* gAtHi = sCcw ? sp.gAtSEnd : sp.gAtSStart;
        Loop L;
        const std::size_t m = v.size();
        for (std::size_t i = 0; i < m; ++i) {
            const PV& a = v[i];
            const PV& b = v[(i + 1) % m];
            if (a.q == b.q && (a.q == g.lo || a.q == g.hi)) {
                // A copy of s at a path point.
                putArc(L.p, s, arcPointAt(g, a.q), a.p, b.p, sTag, a.q == g.lo ? sAtLo : sAtHi);
            } else if (a.p == b.p && (a.p == s.lo || a.p == s.hi)) {
                // A copy of g at a shape point.
                putArc(L.p, g, arcPointAt(s, a.p), a.q, b.q, gTag, a.p == s.lo ? gAtLo : gAtHi);
            } else {
                // An envelope arc.
                L.put(add(arcPointAt(s, a.p), arcPointAt(g, a.q)), bulgeOfAngle(b.p - a.p), envTag);
            }
        }
        emit(L, Jsign > 0.0 ? 1 : -1, out);
        ++n;
    }
    return n;
}

} // namespace

SweepSeg makeSweepSeg(Point a, Point b, double bulge, const Tag& tag)
{
    SweepSeg s;
    s.a = a;
    s.b = b;
    s.bulge = bulge;
    s.tag = tag;
    s.arc = bulge != 0.0;
    if (!s.arc)
        return s;
    arcCentre(a, b, bulge, s.c, s.r);
    s.plo = bulge > 0.0 ? a : b;
    s.phi = bulge > 0.0 ? b : a;
    s.ccwBulge = std::fabs(bulge);
    s.lo = std::atan2(s.plo.y - s.c.y, s.plo.x - s.c.x);
    s.hi = s.lo + std::fabs(sweepOfBulge(bulge));
    return s;
}

Point arcPointAt(const SweepSeg& s, double theta)
{
    if (!(theta > s.lo))
        return s.plo;
    if (!(theta < s.hi))
        return s.phi;
    return pointOnSeg(s.plo, s.phi, s.ccwBulge, (theta - s.lo) / (s.hi - s.lo));
}

SweepStats& sweepStats() { return testState().stats; }

int addPatch(const SweepSeg& s, const SweepSeg& g, const Tag& sTag, const Tag& gTag, const Tag& envTag,
             const PatchSplits& sp, Paths& out)
{
    if (!s.arc && !g.arc)
        return lineLine(s, g, sTag, gTag, out);
    if (!s.arc)
        return lineArc(s, g, sTag, gTag, sp, out);
    if (!g.arc)
        return arcLine(s, g, sTag, gTag, sp, out);
    return arcArc(s, g, sTag, gTag, envTag, sp, out);
}

void cutsOnShape(const SweepSeg& s, const SweepSeg& g, bool atStart, std::vector<double>& out)
{
    if (!s.arc)
        return;
    std::vector<double> c;
    if (!g.arc) {
        // The cuts of arcLine: the tangent of s parallel to g, on both copies.
        const Point e = sub(g.b, g.a);
        cutsInside(std::atan2(e.y, e.x) + kPi / 2.0, s.lo, s.hi, c);
    } else {
        // The diagonals q - p = k pi through the side q = (the angle of g at that end): the
        // values p = q + m pi that clipDiagonal forms as q - level, level = -m pi.
        const bool lo = atStart == (g.bulge > 0.0);
        cutsInside(lo ? g.lo : g.hi, s.lo, s.hi, c);
    }
    out.insert(out.end(), c.begin(), c.end());
}

void cutsOnPath(const SweepSeg& s, const SweepSeg& g, bool atStart, std::vector<double>& out)
{
    if (!g.arc)
        return;
    std::vector<double> c;
    if (!s.arc) {
        const Point e = sub(s.b, s.a);
        cutsInside(std::atan2(e.y, e.x) + kPi / 2.0, g.lo, g.hi, c);
    } else {
        // The diagonals through the side p = (the angle of s at that end): q = p + level.
        const bool lo = atStart == (s.bulge > 0.0);
        cutsInside(lo ? s.lo : s.hi, g.lo, g.hi, c);
    }
    out.insert(out.end(), c.begin(), c.end());
}

void putArc(Path& path, const SweepSeg& s, Point v, double t0, double t1, const Tag& tag,
            const std::vector<double>* splits)
{
    auto put = [&](double a, double b) {
        camclip::Vertex w;
        w.p = add(arcPointAt(s, a), v);
        w.bulge = bulgeOfAngle(b - a);
        w.tag = tag;
        path.v.push_back(w);
    };
    double at = t0;
    if (splits) {
        if (t0 < t1) {
            for (const double x : *splits)
                if (x > t0 && x < t1) {
                    put(at, x);
                    at = x;
                }
        } else {
            for (std::size_t k = splits->size(); k-- > 0;) {
                const double x = (*splits)[k];
                if (x < t0 && x > t1) {
                    put(at, x);
                    at = x;
                }
            }
        }
    }
    put(at, t1);
}

int cancelSharedSides(Paths& loops)
{
    // Every segment from its smaller point to its larger one, dir telling which way it ran.
    struct Side {
        Point  p, q;
        double bulge;
        Tag    tag;
        int    dir;
    };
    auto less = [](Point a, Point b) { return a.x < b.x || (a.x == b.x && a.y < b.y); };
    std::vector<Side> side;
    for (const Path& L : loops) {
        const std::size_t n = L.v.size();
        for (std::size_t i = 0; i < n; ++i) {
            const camclip::Vertex& a = L.v[i];
            const Point b = L.v[(i + 1) % n].p;
            if (same(a.p, b))
                continue;                      // no length: |bulge| <= 1, so not a circle
            if (less(a.p, b))
                side.push_back(Side{a.p, b, a.bulge, a.tag, 1});
            else
                side.push_back(Side{b, a.p, -a.bulge, a.tag, -1});
        }
    }
    std::vector<std::size_t> order(side.size());
    std::iota(order.begin(), order.end(), std::size_t(0));
    auto before = [&](std::size_t i, std::size_t j) {
        const Side &a = side[i], &b = side[j];
        if (!same(a.p, b.p))
            return less(a.p, b.p);
        if (!same(a.q, b.q))
            return less(a.q, b.q);
        return a.bulge != b.bulge ? a.bulge < b.bulge : i < j;
    };
    std::sort(order.begin(), order.end(), before);
    std::vector<char> keep(side.size(), 0);
    std::size_t kept = 0;
    for (std::size_t i = 0; i < order.size();) {
        const Side& a = side[order[i]];
        std::size_t j = i;
        int sum = 0;
        for (; j < order.size(); ++j) {
            const Side& b = side[order[j]];
            if (!same(a.p, b.p) || !same(a.q, b.q) || a.bulge != b.bulge)
                break;
            sum += b.dir;
        }
        int left = std::abs(sum);
        for (std::size_t k = i; k < j && left > 0; ++k)
            if ((side[order[k]].dir > 0) == (sum > 0)) {
                keep[order[k]] = 1;
                ++kept;
                --left;
            }
        i = j;
    }
    if (kept == side.size())
        return 0;

    // The closed walks, each from the first segment left, in the order of the call.
    std::vector<std::size_t> out;              // the kept segments by the point they start at
    auto from = [&](std::size_t i) { return side[i].dir > 0 ? side[i].p : side[i].q; };
    auto to = [&](std::size_t i) { return side[i].dir > 0 ? side[i].q : side[i].p; };
    for (std::size_t i = 0; i < side.size(); ++i)
        if (keep[i])
            out.push_back(i);
    const std::vector<std::size_t> inCall = out;
    std::sort(out.begin(), out.end(), [&](std::size_t i, std::size_t j) {
        const Point a = from(i), b = from(j);
        return same(a, b) ? i < j : less(a, b);
    });
    Paths joined;
    for (const std::size_t first : inCall) {
        if (!keep[first])
            continue;                          // in a walk already
        Path walk;
        walk.closed = true;
        const Point start = from(first);
        for (std::size_t at = first;;) {
            keep[at] = 0;
            camclip::Vertex v;
            v.p = from(at);
            v.bulge = side[at].dir > 0 ? side[at].bulge : -side[at].bulge;
            v.tag = side[at].tag;
            walk.v.push_back(v);
            const Point end = to(at);
            if (same(end, start))
                break;
            auto next = std::lower_bound(out.begin(), out.end(), end, [&](std::size_t i, Point p) { return less(from(i), p); });
            while (next != out.end() && !keep[*next] && same(from(*next), end))
                ++next;
            if (next == out.end() || !same(from(*next), end))
                return 0;                      // never (see patches.h): loops is as it was
            at = *next;
        }
        joined.push_back(std::move(walk));
    }
    loops.swap(joined);
    return static_cast<int>(side.size() - kept);
}

void setSweepCancelForTest(bool on) { testState().cancel = on; }
bool sweepCancelEnabled() { return testState().cancel; }
void setSweepShortcutForTest(bool on) { testState().shortcut = on; }
bool sweepShortcutEnabled() { return testState().shortcut; }

} // namespace detail
} // namespace camclip
