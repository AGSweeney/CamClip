// CamClip v1. SPDX-License-Identifier: MIT

#include "oracle.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace camclip {
namespace test {

namespace {

// Real (real.h): long double on x87, a double-double where long double is a double.
// The functions of <cmath> are called unqualified: std's for long double, real.h's for DD.
const Real kPi = realPi();

std::size_t segments(const Path& path)
{
    if (path.v.empty())
        return 0;
    return path.closed ? path.v.size() : path.v.size() - 1;
}

struct Seg {
    Real ax, ay, bx, by;
    Real bulge;
    // Arcs only.
    Real cx, cy, r, a0, sweep;
};

// The centre and radius of an arc (no trigonometry), then its angles (one atan2 and one atan: in
// DD the costly part of a segment). The winding needs neither but in its rare fallback, the
// distance the angles only where the circle is nearer than the best so far; each forms them
// there, by these same expressions.
void arcCentre(Seg& s)
{
    if (s.bulge != 0.0L) {
        const Real dx = s.bx - s.ax, dy = s.by - s.ay;
        const Real f = (1.0L - s.bulge * s.bulge) / (4.0L * s.bulge);
        s.cx = 0.5L * (s.ax + s.bx) - dy * f;
        s.cy = 0.5L * (s.ay + s.by) + dx * f;
        s.r = sqrt(dx * dx + dy * dy) * (1.0L + s.bulge * s.bulge)
              / (4.0L * fabs(s.bulge));
    }
}

void arcAngles(Seg& s)
{
    if (s.bulge != 0.0L) {
        s.a0 = atan2(s.ay - s.cy, s.ax - s.cx);
        s.sweep = 4.0L * atan(s.bulge);
    }
}

void arcData(Seg& s)
{
    arcCentre(s);
    arcAngles(s);
}

// The ends and the bulge of segment i; the arc data are 0 until arcData.
Seg chordOf(const Path& path, std::size_t i)
{
    const Vertex& a = path.v[i];
    const Vertex& b = path.v[(i + 1) % path.v.size()];
    Seg s;
    s.ax = a.p.x;
    s.ay = a.p.y;
    s.bx = b.p.x;
    s.by = b.p.y;
    s.bulge = a.bulge;
    s.cx = s.cy = s.r = s.a0 = s.sweep = 0.0L;
    return s;
}

Seg segmentOf(const Path& path, std::size_t i)
{
    Seg s = chordOf(path, i);
    arcData(s);
    return s;
}

// Twice the signed area between an arc and its chord, from the square of the chord length and
// the bulge b (positive for a counter-clockwise arc).
//
// The area is r^2 (sweep - sin sweep) / 2 with sweep = 4 atan b and r = chord (1 + b^2) / (4 b).
// Evaluated in that form, sweep - sin sweep cancels for a flat arc: its relative error is
// about one unit in the last place divided by sweep^2, which for an arc of radius 1e4 and
// sagitta 1e-3 is already more than the relative 1e-13 the measures are checked against.
// With sin(4 t) = 4 b (1 - b^2) / (1 + b^2)^2 for b = tan t the same area is
//
//   chord^2 / 8 * g(b),   g(b) = ((1 + b^2)^2 atan b - b (1 - b^2)) / b^2
//
// and expanding atan gives, for |b| < 1,
//
//   g(b) = 8 * sum over n >= 1 of (-1)^n b^(2n - 1) / ((2n + 1) (2n - 1) (2n - 3))
//        = 8 (b / 3 + b^3 / 15 - b^5 / 105 + b^7 / 315 - ...)
//
// The series has no cancellation worth the name (its terms fall like b^2 and alternate from
// the second on) and is used for |b| <= 1/4, where 40 terms are far below the last place of
// a long double. Above that the closed form loses under three bits.
const Real kSeriesStop = std::min(static_cast<Real>(1e-24L), std::numeric_limits<Real>::epsilon() / 65536);

Real twiceSegmentArea(Real chordSquared, Real b)
{
    Real g = 0.0L;
    if (fabs(b) <= 0.25L) {
        const Real b2 = b * b;
        Real power = b;                         // b^(2n - 1)
        Real sign = -1.0L;
        for (int n = 1; n <= 40; ++n) {
            const Real k = static_cast<Real>(2 * n);
            const Real term = sign * power / ((k + 1.0L) * (k - 1.0L) * (k - 3.0L));
            g += term;
            // 1e-24 relative on x87 (2^-16 eps = 2^-79 is above it), 2^-16 eps for a longer Real
            // (DD, IEEE quad: 1e-24 would be its error).
            if (fabs(term) <= kSeriesStop * fabs(g))
                break;
            power *= b2;
            sign = -sign;
        }
        g *= 8.0L;
    } else {
        const Real b2 = b * b;
        g = ((1.0L + b2) * (1.0L + b2) * atan(b) - b * (1.0L - b2)) / b2;
    }
    return 0.25L * chordSquared * g;
}

// One y-monotone stretch from (x0, y0) to (x1, y1) seen from p: +1 if it crosses the ray
// from p towards +x upwards, -1 downwards, else 0. xAt gives its x at the height of p.
template <class XAt> int crossing(Real y0, Real y1, Real px, Real py, XAt xAt)
{
    if ((y0 <= py) == (y1 <= py))
        return 0;
    if (!(xAt() > px))
        return 0;
    return y1 > y0 ? 1 : -1;
}

int windingOfChord(const Seg& s, Real px, Real py)
{
    return crossing(s.ay, s.by, px, py, [&] { return s.ax + (py - s.ay) * (s.bx - s.ax) / (s.by - s.ay); });
}

int windingOfArcByCentre(const Seg& s, Real px, Real py);

// An arc of at most half a turn: its chord, and the circular segment between the chord and the
// arc. The arc followed by its chord backwards bounds that segment, counter-clockwise for a
// positive bulge; so the arc adds what its chord adds, and sign(bulge) where p lies strictly inside
// the segment. Inside: strictly on the arc's side of the chord (the right of a -> b for a
// positive bulge) and strictly inside the circle, which on that side is where p sees the chord
// under an angle above pi - phi, phi = 2 atan |bulge| (the inscribed angle): with u = a - p and
// v = b - p, u.v < 0 and |u x v| (1 - bulge^2) < 2 |bulge| (-u.v). No centre is formed, so a flat
// arc (its centre far beyond the coordinates, where cx +- sqrt(r^2 - dy^2) cancels) is judged as
// well as a line. At an end of the arc (on the curve) the centre decides, as before.
Seg withArcData(Seg s)
{
    arcData(s);
    return s;
}

int windingOfArc(const Seg& s, Real px, Real py)
{
    const Real b = s.bulge, ab = fabs(b);
    if (!(ab <= 1.0L))
        return windingOfArcByCentre(withArcData(s), px, py);
    const Real ux = s.ax - px, uy = s.ay - py, vx = s.bx - px, vy = s.by - py;
    const Real cr = ux * vy - uy * vx, dt = ux * vx + uy * vy;
    if (dt == 0.0L && cr == 0.0L)
        return windingOfArcByCentre(withArcData(s), px, py);
    // The chord's crossing from the same cr: where the chord straddles p's height, it passes to
    // the right of p exactly when (x - px) (by - ay) = cr is of the sign of by - ay. Where p lies
    // so near the chord that cr is rounded to the wrong sign, the crossing and the arc's side
    // below change together and the sum does not: near the chord's inside p is inside the circle
    // on both sides, and the test of the circle uses |cr|.
    int w = 0;
    if ((s.ay <= py) != (s.by <= py)) {
        const bool up = s.by > s.ay;
        if (up ? cr > 0.0L : cr < 0.0L)
            w = up ? 1 : -1;
    }
    // On the chord's line (cr = 0, as computed): the sides are those of p moved by (d, d^2), d ->
    // 0+, one move for every segment of every loop, which changes no other decision (no crossing is
    // counted at x = px, as for p + d). There cr = d (ay - by), or d^2 (bx - ax) on a level chord.
    const Real side = cr != 0.0L ? cr : (s.ay != s.by ? s.ay - s.by : s.bx - s.ax);
    const bool arcSide = b > 0.0L ? side < 0.0L : side > 0.0L;
    if (arcSide && dt < 0.0L && fabs(cr) * (1.0L - b * b) < 2.0L * ab * (-dt))
        w += b > 0.0L ? 1 : -1;
    return w;
}

int windingOfSegment(const Seg& s, Real px, Real py)
{
    if (s.bulge == 0.0L)
        return windingOfChord(s, px, py);
    return windingOfArc(s, px, py);
}

int windingOfArcByCentre(const Seg& s, Real px, Real py)
{
    // Cut the arc at its highest and lowest points; each part is y-monotone and lies on the
    // left or on the right half of its circle.
    const Real dir = s.sweep > 0.0L ? 1.0L : -1.0L;
    const Real span = fabs(s.sweep);
    // Angles are measured from the start in the direction of travel: u in [0, span].
    // The extremes are where a0 + dir * u = pi / 2 + k pi.
    Real first = dir * (0.5L * kPi - s.a0);
    first = fmod(first, kPi);
    if (first <= 0.0L)
        first += kPi;
    int sum = 0;
    Real u0 = 0.0L;
    Real y0 = s.ay;
    for (;;) {
        Real u1 = first;
        bool last = false;
        if (!(u1 < span)) {
            u1 = span;
            last = true;
        }
        Real y1 = s.by;
        if (!last) {
            const Real ang = s.a0 + dir * u1;
            y1 = s.cy + (sin(ang) > 0.0L ? s.r : -s.r);
        }
        const Real mid = s.a0 + dir * 0.5L * (u0 + u1);
        const bool rightHalf = cos(mid) >= 0.0L;
        sum += crossing(y0, y1, px, py, [&] {
            const Real dy = py - s.cy;
            Real q = s.r * s.r - dy * dy;
            if (q < 0.0L)
                q = 0.0L;
            return rightHalf ? s.cx + sqrt(q) : s.cx - sqrt(q);
        });
        if (last)
            break;
        u0 = u1;
        y0 = y1;
        first += kPi;
    }
    return sum;
}

// s with its centre (arcCentre); its angles are formed here where they decide.
Real distanceToSegment(Seg s, Real px, Real py)
{
    const Real da = hypot(px - s.ax, py - s.ay);
    const Real db = hypot(px - s.bx, py - s.by);
    Real best = da < db ? da : db;
    if (s.bulge == 0.0L) {
        const Real dx = s.bx - s.ax, dy = s.by - s.ay;
        const Real len2 = dx * dx + dy * dy;
        if (len2 > 0.0L) {
            const Real t = ((px - s.ax) * dx + (py - s.ay) * dy) / len2;
            if (t > 0.0L && t < 1.0L) {
                const Real d = fabs((px - s.ax) * dy - (py - s.ay) * dx) / sqrt(len2);
                if (d < best)
                    best = d;
            }
        }
        return best;
    }
    const Real ox = px - s.cx, oy = py - s.cy;
    const Real dc = hypot(ox, oy);
    if (dc == 0.0L)
        return s.r < best ? s.r : best;
    if (!(fabs(dc - s.r) < best))
        return best;                             // the arc cannot be nearer: its angles do not decide
    arcAngles(s);
    Real u = (atan2(oy, ox) - s.a0) * (s.sweep > 0.0L ? 1.0L : -1.0L);
    u = fmod(u, 2.0L * kPi);
    if (u < 0.0L)
        u += 2.0L * kPi;
    if (u <= fabs(s.sweep)) {
        const Real d = fabs(dc - s.r);
        if (d < best)
            best = d;
    }
    return best;
}

} // namespace

bool refArcR(const Path& path, std::size_t seg, Real& cx, Real& cy, Real& radius, Real& startAngle, Real& sweep)
{
    const Seg s = segmentOf(path, seg);
    if (s.bulge == 0.0L)
        return false;
    cx = s.cx;
    cy = s.cy;
    radius = s.r;
    startAngle = s.a0;
    sweep = s.sweep;
    return true;
}

Point refPointOn(const Path& path, std::size_t seg, double t)
{
    const Seg s = segmentOf(path, seg);
    const Real u = t;
    Point p;
    if (t <= 0.0) {
        p = path.v[seg].p;
    } else if (t >= 1.0) {
        p = path.v[(seg + 1) % path.v.size()].p;
    } else if (s.bulge == 0.0L) {
        p.x = static_cast<double>(s.ax + u * (s.bx - s.ax));
        p.y = static_cast<double>(s.ay + u * (s.by - s.ay));
    } else {
        const Real ang = s.a0 + u * s.sweep;
        p.x = static_cast<double>(s.cx + s.r * cos(ang));
        p.y = static_cast<double>(s.cy + s.r * sin(ang));
    }
    return p;
}

std::size_t refSegmentCount(const Path& path)
{
    return segments(path);
}

Real refAreaR(const Path& closedPath)
{
    // Coordinates are taken relative to the first vertex and the polygon part is summed apart
    // from the arc part, so that a small loop far from the origin keeps its digits: the terms
    // of the sum are then of the size of the area and not of the square of the coordinates.
    Real polygon = 0.0L, arcs = 0.0L;
    const std::size_t n = closedPath.v.size();
    if (n == 0)
        return 0.0L;
    const Real ox = closedPath.v[0].p.x, oy = closedPath.v[0].p.y;
    for (std::size_t i = 0; i < n; ++i) {
        const Seg s = segmentOf(closedPath, i);
        polygon += (s.ax - ox) * (s.by - oy) - (s.bx - ox) * (s.ay - oy);
        if (s.bulge != 0.0L) {
            const Real dx = s.bx - s.ax, dy = s.by - s.ay;
            arcs += twiceSegmentArea(dx * dx + dy * dy, s.bulge);
        }
    }
    return 0.5L * (polygon + arcs);
}

Real refAreaR(const Paths& closedPaths)
{
    Real sum = 0.0L;
    for (const Path& p : closedPaths)
        sum += refAreaR(p);
    return sum;
}

Real refLengthR(const Path& path)
{
    Real sum = 0.0L;
    const std::size_t n = segments(path);
    for (std::size_t i = 0; i < n; ++i) {
        const Seg s = segmentOf(path, i);
        if (s.bulge == 0.0L)
            sum += hypot(s.bx - s.ax, s.by - s.ay);
        else
            sum += s.r * fabs(s.sweep);
    }
    return sum;
}

int refWinding(const Path& path, Point p)
{
    if (!path.closed)
        return 0;
    int sum = 0;
    const std::size_t n = path.v.size();
    for (std::size_t i = 0; i < n; ++i)
        sum += windingOfSegment(chordOf(path, i), p.x, p.y);   // arc data only where needed
    return sum;
}

int refWinding(const Paths& paths, Point p)
{
    int sum = 0;
    for (const Path& path : paths)
        sum += refWinding(path, p);
    return sum;
}

Real refDistanceR(const Path& path, Point p)
{
    Real best = std::numeric_limits<Real>::infinity();
    const std::size_t n = segments(path);
    for (std::size_t i = 0; i < n; ++i) {
        Seg s = chordOf(path, i);
        arcCentre(s);
        const Real d = distanceToSegment(s, p.x, p.y);
        if (d < best)
            best = d;
    }
    if (n == 0 && path.v.size() == 1)
        best = hypot(static_cast<Real>(p.x) - path.v[0].p.x, static_cast<Real>(p.y) - path.v[0].p.y);
    return best;
}

Real refDistanceR(const Paths& paths, Point p)
{
    Real best = std::numeric_limits<Real>::infinity();
    for (const Path& path : paths) {
        const Real d = refDistanceR(path, p);
        if (d < best)
            best = d;
    }
    return best;
}

// The long double forms (every test outside the precision-sensitive ones): Real rounded to long
// double, the same values on x87.
bool refArc(const Path& path, std::size_t seg, long double& cx, long double& cy, long double& radius, long double& startAngle,
            long double& sweep)
{
    Real c[5];
    if (!refArcR(path, seg, c[0], c[1], c[2], c[3], c[4]))
        return false;
    cx = static_cast<long double>(c[0]);
    cy = static_cast<long double>(c[1]);
    radius = static_cast<long double>(c[2]);
    startAngle = static_cast<long double>(c[3]);
    sweep = static_cast<long double>(c[4]);
    return true;
}
long double refArea(const Path& closedPath) { return static_cast<long double>(refAreaR(closedPath)); }
long double refArea(const Paths& closedPaths) { return static_cast<long double>(refAreaR(closedPaths)); }
long double refLength(const Path& path) { return static_cast<long double>(refLengthR(path)); }
long double refDistance(const Paths& paths, Point p) { return static_cast<long double>(refDistanceR(paths, p)); }
long double refDistance(const Path& path, Point p) { return static_cast<long double>(refDistanceR(path, p)); }

} // namespace test
} // namespace camclip
