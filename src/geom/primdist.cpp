// CamClip v1. SPDX-License-Identifier: MIT

#include "geom/primdist.h"

#include <algorithm>

#include "geom/curve.h"

namespace camclip {
namespace detail {

namespace {

Closest endPoint(Point q, double t, Point p)
{
    Closest c;
    c.p = q;
    c.dist = dist(q, p);
    c.t = t;
    return c;
}

// The distance is formed in the frame of a, as |w - t d| with w = p - a and d = b - a: both
// are of the size of the segment and of its distance from p, so the result is exact to the
// last places of those, wherever the segment lies. The nearest point a + t d is rounded to the
// last place of the coordinates, as every point is; its distance from p is not taken from it.
Closest closestOnLine(Point a, Point b, Point p)
{
    const Point d = sub(b, a);
    if (d.x == 0.0 && d.y == 0.0)
        return endPoint(a, 0.0, p);
    Point w = sub(p, a), ds = d;
    int e = 0;
    double len2 = norm2(d);
    if (!(len2 >= 0x1p-968 && len2 <= 0x1p+968)) {
        // t = w.d / d.d does not change when both are scaled by a power of two.
        e = std::ilogb(std::fmax(std::fabs(d.x), std::fabs(d.y)));
        ds = pt(std::scalbn(d.x, -e), std::scalbn(d.y, -e));
        w = pt(std::scalbn(w.x, -e), std::scalbn(w.y, -e));
        len2 = norm2(ds);
    }
    const double t = dot(w, ds) / len2;
    if (!(t > 0.0))
        return endPoint(a, 0.0, p);              // also a NaN from a w beyond the doubles
    if (t >= 1.0)
        return endPoint(b, 1.0, p);
    Closest c;
    c.p = pt(a.x + t * d.x, a.y + t * d.y);
    const double d0 = norm(pt(w.x - t * ds.x, w.y - t * ds.y));
    c.dist = e == 0 ? d0 : std::scalbn(d0, e);
    c.t = t;
    return c;
}

// An arc of at most half a turn with a chord. The radial projection of p onto the circle is
// the nearest point if it is on the arc, that is, if its arc length from a is between 0 and
// the length of the arc; otherwise the nearer end is. The arc length is taken of the
// projection, not of p: next to the centre the direction of the projection is uncertain, and
// the point returned must be the one that was tested. The projection is tested in the frame
// of a (sd, its gradient and paramOf look only at p - a), so that the test is exact to the
// last places of the size of the arc, wherever it lies; the point returned is the same
// projection in the coordinates.
Closest closestOnMinorArc(Point a, Point b, double bulge, Point p)
{
    Curve cv = makeCurve(a, b, bulge);
    cv.a = pt(0.0, 0.0);
    const Point w = sub(p, a);
    const double len = segLength(a, b, bulge);
    Point g;
    if (sdGradient(cv, w, g)) {
        const double d = sd(cv, w);
        const Point foot = pt(p.x - d * g.x, p.y - d * g.y);
        const double s = paramOf(cv, pt(w.x - d * g.x, w.y - d * g.y));
        if (s >= 0.0 && s <= len) {
            Closest c;
            c.p = foot;
            c.dist = std::fabs(d);
            c.t = s / len;
            return c;
        }
    } else {
        return endPoint(a, 0.0, p);              // the centre: every point is as near
    }
    const Closest ca = endPoint(a, 0.0, p);
    const Closest cb = endPoint(b, 1.0, p);
    return cb.dist < ca.dist ? cb : ca;
}

inline double absMaxOf(Point d)
{
    return std::fmax(std::fabs(d.x), std::fabs(d.y));
}

bool onMinorArc(const Curve& cv, double len, Point q)
{
    const double s = paramOf(cv, q);
    return s >= 0.0 && s <= len;
}

double lineLine(const Seg& A, const Seg& B, double best)
{
    const Point d = sub(A.b, A.a);
    const Point e = sub(B.b, B.a);
    const double o1 = cross(d, sub(B.a, A.a));
    const double o2 = cross(d, sub(B.b, A.a));
    const double o3 = cross(e, sub(A.a, B.a));
    const double o4 = cross(e, sub(A.b, B.a));
    if (((o1 < 0.0 && o2 > 0.0) || (o1 > 0.0 && o2 < 0.0)) &&
        ((o3 < 0.0 && o4 > 0.0) || (o3 > 0.0 && o4 < 0.0)))
        return 0.0;
    return best;
}

// Along the line p0 + s u the function f of the curve (curve.h) is the quadratic
// (k / 2) s^2 + (k d0.u - u.n) s + f(p0): its roots are the crossings and its stationary
// point is the foot of the normal from the centre.
double lineArc(const Seg& line, const Seg& arc, double best)
{
    const Point d = sub(line.b, line.a);
    const double lineLen = norm(d);
    const Point u = pt(d.x / lineLen, d.y / lineLen);
    const Curve cv = makeCurve(arc.a, arc.b, arc.bulge);
    const double arcLen = segLength(arc.a, arc.b, arc.bulge);
    const Point n = perp(cv.t);
    // The quadratic is taken along the line from p0, the foot of the arc's anchor on it, not from
    // line.a: from line.a, an arc much smaller than its distance from line.a
    // gives coefficients of the size k |line.a - a|^2 whose discriminant cancels to nothing (a
    // join arc of radius 7.6e-8 at the end of a line of length 10.5 came out as crossing it).
    // From p0 every coefficient is of the size of the arc's own distance from the line.
    const double s0 = dot(sub(cv.a, line.a), u);
    const Point p0 = pt(line.a.x + s0 * u.x, line.a.y + s0 * u.y);
    const Point d0 = sub(p0, cv.a);
    const double qa = 0.5 * cv.k;
    const double qb = cv.k * dot(d0, u) - dot(u, n);
    const double qc = 0.5 * kNorm2(cv.k, d0) - dot(d0, n);
    const double disc = qb * qb - 4.0 * qa * qc;
    if (disc >= 0.0) {
        const double root = std::sqrt(disc);
        const double q = -0.5 * (qb + (qb < 0.0 ? -root : root));
        double s[2];
        int count = 0;
        s[count++] = s0 + q / qa;
        if (q != 0.0)
            s[count++] = s0 + qc / q;
        for (int i = 0; i < count; ++i) {
            if (s[i] < 0.0 || s[i] > lineLen)
                continue;
            const Point x = pt(line.a.x + s[i] * u.x, line.a.y + s[i] * u.y);
            if (onMinorArc(cv, arcLen, x))
                return 0.0;
        }
    }
    const double foot = s0 - qb / (2.0 * qa);
    if (foot > 0.0 && foot < lineLen) {
        const Point x = pt(line.a.x + foot * u.x, line.a.y + foot * u.y);
        Point g;
        if (sdGradient(cv, x, g) && onMinorArc(cv, arcLen, x)) {
            const double cand = std::fabs(sd(cv, x));
            if (cand < best)
                best = cand;
        }
    }
    return best;
}

// Two arcs when the larger radius is far above the size of the pair (more than 2^12 times its
// largest frame coordinate). Through the centres every quantity is of the size of the radius
// and the gap would be rounded to the last place of the radius, far above that of the pair:
// two disjoint flat arcs of a radius of 1e20 at a gap of 1e-3 came out as crossing. Here
// nothing of the size of the radius is formed. B is the arc of the larger radius; along the
// other arc, by arc length s, the signed distance from B's circle h(s) = sd_B(P_A(s)) and its
// slope g(s) = grad sd_B . T_A(s) are taken in the curvature form (curve.h), exact to the last
// places of the pair. The points of A's circle where g = 0 are the two on the line of the
// centres, half a turn apart, so on an arc of at most half a turn g has at most one zero
// inside, and h is monotone on either side of it. B's centre is more than 2^11 sizes of the
// pair from every point of A, so sd_B and its gradient are smooth there.
//
//   a sign change of h on a monotone piece is the one crossing of B's circle there, found by
//     bisection; the arcs meet if it lies on arc B;
//   the zero of g, found by bisection, is the one interior point of A whose normal is that of
//     B's circle: with its foot on arc B, |h| there is the interior candidate of the gap.
//
// The candidates are distances between points of the two arcs, and every pair of interior
// points normal to both is one of them; the ends are taken by the caller. h is stationary at
// the zero of g, so the position error of the bisection enters only to second order.
double arcArcFlat(const Curve& ca, double la, const Curve& cb, double lb, double best)
{
    auto h = [&](double s) { return sd(cb, pointAtParam(ca, s)); };
    auto slope = [&](double s) {
        Point t;
        const Point p = pointAtParam(ca, s, &t);
        Point g;
        if (!sdGradient(cb, p, g))
            return 0.0;
        return dot(g, t);
    };
    // The zero of a function with f(lo) and f(hi) of opposite signs (or one of them 0).
    auto bisect = [](auto&& f, double lo, double hi, double flo) {
        for (int it = 0; it < 200; ++it) {
            const double mid = 0.5 * lo + 0.5 * hi;
            if (!(mid > lo && mid < hi))
                break;
            const double fm = f(mid);
            if (fm == 0.0)
                return mid;
            if ((fm < 0.0) == (flo < 0.0)) {
                lo = mid;
                flo = fm;
            } else {
                hi = mid;
            }
        }
        return 0.5 * lo + 0.5 * hi;
    };
    double cut[3];
    int pieces = 0;
    cut[pieces++] = 0.0;
    const double g0 = slope(0.0), g1 = slope(la);
    bool critical = false;
    double sc = 0.0;
    if ((g0 < 0.0 && g1 > 0.0) || (g0 > 0.0 && g1 < 0.0)) {
        sc = bisect(slope, 0.0, la, g0);
        critical = sc > 0.0 && sc < la;
        if (critical)
            cut[pieces++] = sc;
    }
    cut[pieces++] = la;
    for (int k = 0; k + 1 < pieces; ++k) {
        const double s0 = cut[k], s1 = cut[k + 1];
        const double h0 = h(s0), h1 = h(s1);
        double sz;
        if (h0 == 0.0)
            sz = s0;
        else if (h1 == 0.0)
            sz = s1;
        else if ((h0 < 0.0) != (h1 < 0.0))
            sz = bisect(h, s0, s1, h0);
        else
            continue;
        if (onMinorArc(cb, lb, pointAtParam(ca, sz)))
            return 0.0;
    }
    if (critical) {
        const Point x = pointAtParam(ca, sc);
        if (onMinorArc(cb, lb, x)) {
            const double cand = std::fabs(sd(cb, x));
            if (cand < best)
                best = cand;
        }
    }
    return best;
}

double arcArc(const Seg& A, const Seg& B, double best)
{
    const Curve ca = makeCurve(A.a, A.b, A.bulge);
    const Curve cb = makeCurve(B.a, B.b, B.bulge);
    const double la = segLength(A.a, A.b, A.bulge);
    const double lb = segLength(B.a, B.b, B.bulge);
    {
        const double size = std::fmax(std::fmax(absMaxOf(A.a), absMaxOf(A.b)),
                                      std::fmax(absMaxOf(B.a), absMaxOf(B.b)));
        const double big = std::fmax(ca.r, cb.r);
        if (!(big <= 0x1p+12 * size))
            return ca.r > cb.r ? arcArcFlat(cb, lb, ca, la, best) : arcArcFlat(ca, la, cb, lb, best);
    }
    const Point cc = sub(cb.c, ca.c);
    const double D = norm(cc);
    if (D == 0.0)
        return best;                             // concentric: decided by the ends
    const Point u = pt(cc.x / D, cc.y / D);
    const double r1 = ca.r, r2 = cb.r;
    if (D <= r1 + r2 && D >= std::fabs(r1 - r2)) {
        // The crossings are placed from the centre of the smaller circle. From the larger
        // one, h^2 = (R - along)(R + along) would subtract two numbers of the size of the
        // larger radius R and move the point off the small circle by R ulp(R) / h, which for
        // a flat arc against a small one is far more than the small arc's own rounding. From
        // the small centre the error of along is ulp(R) and the point stays on the small
        // circle. The choice does not depend on the order of A and B.
        const bool fromA = r1 < r2 || (r1 == r2 && lexLess(ca.c, cb.c));
        const Point o = fromA ? ca.c : cb.c;
        const double rs = fromA ? r1 : r2, rl = fromA ? r2 : r1;
        const Point w = fromA ? u : pt(-u.x, -u.y);            // towards the other centre
        const Point v = perp(w);
        const double along = 0.5 * (D + (rs - rl) * ((rs + rl) / D));
        double h2 = (rs - along) * (rs + along);
        if (h2 < 0.0)
            h2 = 0.0;
        const double h = std::sqrt(h2);
        for (int i = 0; i < 2; ++i) {
            const double sign = i == 0 ? 1.0 : -1.0;
            const Point x = pt(o.x + along * w.x + sign * h * v.x,
                               o.y + along * w.y + sign * h * v.y);
            if (onMinorArc(ca, la, x) && onMinorArc(cb, lb, x))
                return 0.0;
        }
    }
    for (int i = 0; i < 2; ++i) {
        const double s1 = i == 0 ? 1.0 : -1.0;
        const Point p = pt(ca.c.x + s1 * r1 * u.x, ca.c.y + s1 * r1 * u.y);
        if (!onMinorArc(ca, la, p))
            continue;
        for (int j = 0; j < 2; ++j) {
            const double s2 = j == 0 ? 1.0 : -1.0;
            const Point q = pt(cb.c.x + s2 * r2 * u.x, cb.c.y + s2 * r2 * u.y);
            if (!onMinorArc(cb, lb, q))
                continue;
            const double cand = std::fabs(D + s2 * r2 - s1 * r1);
            if (cand < best)
                best = cand;
        }
    }
    return best;
}

bool isPoint(const Seg& s)
{
    return same(s.a, s.b);
}

// ---- Scale.
//
// The closed forms above multiply lengths of the size of the work: chords, distances, radii
// (a curvature by a squared length, two lengths in a crossing). They are exact to the last
// places when those products are normal doubles, which holds when the size of the work is
// within [2^-200, 2^200]. Outside it the problem is scaled by a power of two into [1, 2)
// first and the lengths back afterwards. Both steps are exact, except that coordinates more
// than 2^1000 below the size of the work lose their last places, which is below the rounding
// of the result. Within the range nothing is changed, bit for bit.

double absMax(Point d)
{
    return std::fmax(std::fabs(d.x), std::fabs(d.y));
}

// The size of a segment from its anchor: its chord, and its radius for an arc over half a
// turn (about chord * |bulge| / 4), capped where the bulge is a full turn to rounding.
double segSize(Point a, Point b, double bulge)
{
    const double c = absMax(sub(b, a));
    const double ab = std::fabs(bulge);
    return ab > 1.0 ? c * (ab < 0x1p+100 ? ab : 0x1p+100) : c;
}

// The exponent e to scale by 2^-e, or 0 for a size that needs nothing. A size outside
// [2^-200, 2^200] is moved just inside it ([2^199, 2^200) from above, [2^-200, 2^-199) from
// below), not to 1: the closed forms hold anywhere in the range, and the least move keeps the
// small parts of the work. Moved to 1, a part 2^-1250 of the size (a point 2^-958 off a line of
// 2^222, a loop 1e-30 by 1e-300 scaled up) fell below the doubles, its distance became 0 and
// locate with tol 0 said OnBoundary at that scale and Inside at scale 1.
// Inside the domain (sizes up to about 2^252) the move is by at most 2^-52, so a part loses
// digits only where it is below 2^-970; the frame is the same at every scale whose size is
// above 2^200, and every scale in the range is worked as it stands.
int scaleExponent(double size)
{
    if ((size >= 0x1p-200 && size <= 0x1p+200) || !(size > 0.0) || !(size < HUGE_VAL))
        return 0;
    const int e = std::ilogb(size);
    return size > 1.0 ? e - 199 : e + 200;
}

Point scaled(Point q, int e)
{
    return pt(std::scalbn(q.x, e), std::scalbn(q.y, e));
}

// ---- Sizes beyond the doubles.
//
// Every coordinate is finite, but a chord or a distance between two coordinates can exceed
// DBL_MAX (a square from -1.5e308 to 1.5e308), and so can the radius of an arc of any finite
// bulge (about chord * |bulge| / 4): its middle, two radii from the chord, is then not a
// double, and neither is the size. The exponent of the size is then formed from halved
// differences, which cannot overflow, and from the exponents of chord and bulge; the work is
// scaled by it as above. An arc counts as huge from chord * |bulge| = 2^1000 on, which leaves
// its middle and every length formed from it 2^20 below the largest double.

constexpr int kNoExponent = -100000;     // the exponent of 0

// The exponent of absMax(b - a), or kNoExponent for a == b.
// The whole difference is used where it is finite: halving first rounds a one-unit
// subnormal difference (2^-1074) to 0, and a == b was then reported for a != b.
int diffExponent(Point a, Point b)
{
    const double d = std::fmax(std::fabs(b.x - a.x), std::fabs(b.y - a.y));
    if (std::isfinite(d))
        return d > 0.0 ? std::ilogb(d) : kNoExponent;
    const double h = absMax(pt(0.5 * b.x - 0.5 * a.x, 0.5 * b.y - 0.5 * a.y));
    return std::ilogb(h) + 1;
}

// The exponent of the size of a segment: its chord, times |bulge| over half a turn.
int segExponent(Point a, Point b, double bulge)
{
    const int c = diffExponent(a, b);
    const double ab = std::fabs(bulge);
    return c != kNoExponent && ab > 1.0 ? c + std::ilogb(ab) : c;
}

bool hugeArc(Point a, Point b, double bulge)
{
    const double ab = std::fabs(bulge);
    return ab > 1.0 && !(absMax(sub(b, a)) * ab <= 0x1p+1000);
}

// The exponent to scale by: scaleExponent(size) where the size is a finite double and no arc
// is huge, otherwise the exponent of the size from the parts (e1, e2, ...).
int workExponent(double size, bool huge, int e1, int e2, int e3 = kNoExponent, int e4 = kNoExponent)
{
    if (std::isnan(size))
        return 0;
    if (size < HUGE_VAL && !huge)
        return scaleExponent(size);
    const int e = std::max(std::max(e1, e2), std::max(e3, e4));
    return e == kNoExponent ? 0 : e;
}

Closest closestOnSegInRange(Point a, Point b, double bulge, Point p);
double  distSegSegInRange(const Seg& A, const Seg& B);

} // namespace

Closest closestOnSeg(Point a, Point b, double bulge, Point p)
{
    const double size = std::fmax(segSize(a, b, bulge), absMax(sub(p, a)));
    // The exponents of the parts are needed only where the size is not a double or an arc is
    // huge (workExponent); they are not formed otherwise, which leaves the result as it was.
    const bool huge = hugeArc(a, b, bulge);
    const int e = !std::isnan(size) && size < HUGE_VAL && !huge
                      ? scaleExponent(size)
                      : workExponent(size, huge, segExponent(a, b, bulge), diffExponent(a, p));
    if (e == 0)
        return closestOnSegInRange(a, b, bulge, p);
    const Point sa = scaled(a, -e), sb = scaled(b, -e);
    Closest c = closestOnSegInRange(sa, sb, bulge, scaled(p, -e));
    c.p = same(c.p, sa) ? a : (same(c.p, sb) ? b : scaled(c.p, e));
    c.dist = std::scalbn(c.dist, e);
    return c;
}

// A line where nothing is scaled (closestOnSeg with exponent 0, then closestOnLine with its
// squared length in the plain range) is worked here without the nearest point and parameter
// that closestOnSeg also forms: the same operations on the same values, so the same distance
// bit for bit. It is the distance a box tree query asks for most.
double distPointSeg(Point a, Point b, double bulge, Point p)
{
    if (bulge == 0.0) {
        const Point d = sub(b, a);
        const Point w = sub(p, a);
        const double size = std::fmax(absMax(d), absMax(w));
        if (size >= 0x1p-200 && size <= 0x1p+200) {
            if (d.x == 0.0 && d.y == 0.0)
                return dist(a, p);
            const double len2 = norm2(d);
            if (len2 >= 0x1p-968 && len2 <= 0x1p+968) {
                const double t = dot(w, d) / len2;
                if (!(t > 0.0))
                    return dist(a, p);
                if (t >= 1.0)
                    return dist(b, p);
                return norm(pt(w.x - t * d.x, w.y - t * d.y));
            }
        }
    }
    return closestOnSeg(a, b, bulge, p).dist;
}

// The pair is also moved into the frame of the lexically smaller of the two first ends (the
// same for A, B and for B, A). The closed forms place centres, crossings and feet of normals as
// points; in the coordinates those are rounded to the last place of the coordinates, which far
// from the origin is far above the size of the work, and the gap would depend on where the
// drawing sits (4.1). In the frame every difference is rounded to the last place of the size
// of the work, and a translation by a point of the drawing is exact wherever the coordinates
// share their exponents. Scaling comes first, so that no difference overflows.
namespace {

// A total order on segments, so that distSegSeg(A, B) and distSegSeg(B, A) do the same work.
bool segLess(const Seg& p, const Seg& q)
{
    if (p.a.x != q.a.x) return p.a.x < q.a.x;
    if (p.a.y != q.a.y) return p.a.y < q.a.y;
    if (p.b.x != q.b.x) return p.b.x < q.b.x;
    if (p.b.y != q.b.y) return p.b.y < q.b.y;
    return p.bulge < q.bulge;
}

} // namespace

namespace {

// A segment moved into the frame of o, as one or two parts of at most half a turn.
//
// An arc over half a turn becomes its two equal halves, each anchored at its end of the arc
// (the second from b back to the apex: anchored at the apex, two radii from the chord, it
// would see differences rounded to the last place of the radius). The apex is placed from the
// STORED ends, not from the moved ones: moved ends are rounded on their
// own, by up to u (half a unit in the last place of the frame), and for a near-full arc
// (chord c far below the radius r) that turns the chord by about u / c and moves an apex 2 r
// from the chord by about 2 r u / c, many eps for a large bulge. Here the chord d = b - a is
// taken of the stored ends (exact for close doubles, else rounded to the last place of c, a
// relative error of 2^-53), the offset of the apex from a, h = (d + bulge perp(-d)) / 2, of
// size 2 r at most, follows to a few units in the last place of r, and the apex in the frame
// is (a - o) + h: two roundings in the frame and the error of h. The ends a - o and b - o are
// rounded once each. Each half spans more than a quarter turn between ends at least r sqrt 2
// apart, with |bulge| <= 1, and moving an end of such an arc by v moves every point of it by
// at most v, so the halves lie within 2 u + 2^-50 r of the arc. With u <= ulp(2 M) / 2 =
// M 2^-52 and r <= M, that is under 2^-19 eps. Where the differences are exact (a drawing on
// a grid, moved by a multiple of it) the parts, and so the gap, are the same wherever the
// drawing sits, bit for bit.
int partsInFrame(const Seg& s, Point o, Seg out[2])
{
    const Point a = sub(s.a, o), b = sub(s.b, o);
    if (!(std::fabs(s.bulge) > 1.0) || same(s.a, s.b)) {
        out[0].a = a;
        out[0].b = b;
        out[0].bulge = s.bulge;
        return 1;
    }
    const Point d = sub(s.b, s.a);
    const Point h = pt(0.5 * d.x + 0.5 * s.bulge * d.y, 0.5 * d.y - 0.5 * s.bulge * d.x);
    const Point apex = add(a, h);
    out[0].a = a;
    out[0].b = apex;
    out[0].bulge = halfBulge(s.bulge);
    out[1].a = b;
    out[1].b = apex;
    out[1].bulge = -out[0].bulge;
    return 2;
}

} // namespace

// The pair is taken in a fixed order first: the exponent of the scale, the frame and the
// order of every closed form below depend on which segment comes first, and the gap of A and
// B differed from that of B and A in the last places. Both are moved into the frame of the
// lexically smaller of their first ends, an arc over half a turn as its two halves split
// from its stored ends (partsInFrame), and every pair of parts is measured there.
double distSegSeg(const Seg& A0, const Seg& B0)
{
    const bool swap = segLess(B0, A0);
    const Seg& A = swap ? B0 : A0;
    const Seg& B = swap ? A0 : B0;
    double size = std::fmax(segSize(A.a, A.b, A.bulge), segSize(B.a, B.b, B.bulge));
    size = std::fmax(size, std::fmax(absMax(sub(B.a, A.a)), absMax(sub(B.b, A.a))));
    const bool huge = hugeArc(A.a, A.b, A.bulge) || hugeArc(B.a, B.b, B.bulge);
    const int e = !std::isnan(size) && size < HUGE_VAL && !huge
                      ? scaleExponent(size)
                      : workExponent(size, huge, segExponent(A.a, A.b, A.bulge), segExponent(B.a, B.b, B.bulge),
                                     diffExponent(A.a, B.a), diffExponent(A.a, B.b));
    Seg sA = A, sB = B;
    if (e != 0) {
        sA.a = scaled(A.a, -e);
        sA.b = scaled(A.b, -e);
        sB.a = scaled(B.a, -e);
        sB.b = scaled(B.b, -e);
    }
    const Point o = lexLess(sB.a, sA.a) ? sB.a : sA.a;
    Seg partA[2], partB[2];
    const int na = partsInFrame(sA, o, partA);
    const int nb = partsInFrame(sB, o, partB);
    double d = HUGE_VAL;
    for (int i = 0; i < na && d > 0.0; ++i) {
        for (int j = 0; j < nb && d > 0.0; ++j) {
            const double dij = distSegSegInRange(partA[i], partB[j]);
            if (dij < d)
                d = dij;
        }
    }
    return e == 0 ? d : std::scalbn(d, e);
}

namespace {

Closest closestOnSegInRange(Point a, Point b, double bulge, Point p)
{
    if (bulge == 0.0 || same(a, b))
        return closestOnLine(a, b, p);
    if (std::fabs(bulge) <= 1.0)
        return closestOnMinorArc(a, b, bulge, p);
    // Over half a turn: two equal halves, split in the frame of a. An apex in the coordinates
    // would be rounded to their last place, and the halves through it would be other arcs by
    // that much, however small the arc; b - a and p - a are rounded to the last place of the
    // size of the arc and of the distance. Each half is anchored at its end of the arc, the
    // second one taken from b back to the apex: the apex is two radii from the chord, and a
    // half anchored there would see p - apex rounded to the last place of the radius, which for
    // a near full circle of a large radius is far above the distance of a point near b.
    const Point o = pt(0.0, 0.0);
    const Point d = sub(b, a), w = sub(p, a);
    const Point apex = arcApex(o, d, bulge);
    const double half = halfBulge(bulge);
    Closest first = closestOnMinorArc(o, apex, half, w);
    Closest second = closestOnMinorArc(d, apex, -half, w);
    first.t = 0.5 * first.t;
    second.t = 1.0 - 0.5 * second.t;
    Closest c = second.dist < first.dist ? second : first;
    c.p = same(c.p, o) ? a : (same(c.p, d) ? b : add(a, c.p));
    return c;
}

// Two segments of at most half a turn each (distSegSeg splits the others before the frame).
double distSegSegInRange(const Seg& A, const Seg& B)
{
    if (isPoint(A))
        return distPointSeg(B.a, B.b, B.bulge, A.a);
    if (isPoint(B))
        return distPointSeg(A.a, A.b, A.bulge, B.a);

    double best = distPointSeg(B.a, B.b, B.bulge, A.a);
    double d = distPointSeg(B.a, B.b, B.bulge, A.b);
    if (d < best) best = d;
    d = distPointSeg(A.a, A.b, A.bulge, B.a);
    if (d < best) best = d;
    d = distPointSeg(A.a, A.b, A.bulge, B.b);
    if (d < best) best = d;
    if (best == 0.0)
        return 0.0;

    const bool arcA = A.bulge != 0.0, arcB = B.bulge != 0.0;
    if (!arcA && !arcB)
        return lineLine(A, B, best);
    if (arcA && arcB)
        return arcArc(A, B, best);
    return arcA ? lineArc(B, A, best) : lineArc(A, B, best);
}

} // namespace

} // namespace detail
} // namespace camclip
