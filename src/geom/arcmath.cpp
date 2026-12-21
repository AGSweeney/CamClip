// CamClip v1. SPDX-License-Identifier: MIT

#include "geom/arcmath.h"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <vector>

namespace camclip {
namespace detail {

double sweepOfBulge(double bulge)
{
    return 4.0 * std::atan(bulge);
}

double normScaled(Point a)
{
    const double ax = std::fabs(a.x), ay = std::fabs(a.y);
    if (std::isnan(ax) || std::isnan(ay))
        return ax + ay;
    const double m = ax > ay ? ax : ay;
    if (m == 0.0 || std::isinf(m))
        return m;
    const int e = std::ilogb(m);                 // ax, ay / 2^e are below 2: no overflow
    const double sx = std::scalbn(ax, -e), sy = std::scalbn(ay, -e);
    return std::scalbn(std::sqrt(sx * sx + sy * sy), e);
}

double kNorm2Scaled(double k, Point d)
{
    const double ax = std::fabs(d.x), ay = std::fabs(d.y);
    const double m = ax > ay ? ax : ay;
    if (!(m > 0.0) || !std::isfinite(m))
        return (k * d.x) * d.x + (k * d.y) * d.y;     // 0, or not finite: as it stands
    const int e = std::ilogb(m);
    const double sx = std::scalbn(d.x, -e), sy = std::scalbn(d.y, -e);
    return std::scalbn(k * (sx * sx + sy * sy), 2 * e);
}

// tan(x / 2) = tan x / (1 + sqrt(1 + tan^2 x)) for |x| < pi / 2. Above |bulge| = 1 numerator
// and denominator are divided by |bulge|: tan(x / 2) = sign / (1 / |b| + sqrt(1 + 1 / b^2)),
// which neither overflows nor cancels for any bulge (b^2 overflows from 1.3e154).
double halfBulge(double bulge)
{
    const double ab = std::fabs(bulge);
    if (!(ab > 1.0))
        return bulge / (1.0 + std::sqrt(1.0 + bulge * bulge));
    const double inv = 1.0 / ab;
    const double half = 1.0 / (inv + std::sqrt(1.0 + inv * inv));
    return bulge > 0.0 ? half : -half;
}

// tan(t atan b). When t atan |b| is over pi / 4 (an arc over a half turn, t over one half),
// tan near pi / 2 would magnify the rounding of its argument by 1 / (pi / 2 - t atan |b|).
// There the complement pi / 2 - t atan |b| = (1 - t) pi / 2 + t atan(1 / |b|) is formed as a
// sum of two positive terms (1 - t is exact for t >= 1/2) and the bulge is its cotangent.
double partBulge(double bulge, double t)
{
    const double ab = std::fabs(bulge);
    const double quarter = t * std::atan(ab);
    if (!(quarter > 0.7853981633974483) || !(t >= 0.5) || !(t <= 1.0))
        return std::tan(t * std::atan(bulge));
    const double rest = (1.0 - t) * 1.5707963267948966 + t * std::atan(1.0 / ab);
    const double part = 1.0 / std::tan(rest);
    return bulge > 0.0 ? part : -part;
}

// Above |bulge| = 2^100 (a sweep within 2^-98 of a full turn) bulge^2 is near the end of
// the range of doubles, and the fourth power in the area overflows. There an arc is taken as
// its two halves from arcApex(), whose bulges are at most 1; nothing else changes.
namespace {
inline bool hugeBulge(double bulge) { return std::fabs(bulge) > 0x1p100; }
} // namespace

void arcCentre(Point a, Point b, double bulge, Point& centre, double& radius)
{
    if (hugeBulge(bulge)) {
        arcCentre(a, arcApex(a, b, bulge), halfBulge(bulge), centre, radius);
        return;
    }
    const Point d = sub(b, a);
    // (1 - bulge^2) / (4 bulge), written so that it is exactly 0 for a half turn.
    const double k = (1.0 - bulge) * (1.0 + bulge) / (4.0 * bulge);
    centre.x = 0.5 * (a.x + b.x) - d.y * k;
    centre.y = 0.5 * (a.y + b.y) + d.x * k;
    radius = norm(d) * (1.0 + bulge * bulge) / (4.0 * std::fabs(bulge));
}

double arcRadius(Point a, Point b, double bulge)
{
    if (hugeBulge(bulge))
        return arcRadius(a, arcApex(a, b, bulge), halfBulge(bulge));
    return dist(a, b) * (1.0 + bulge * bulge) / (4.0 * std::fabs(bulge));
}

double arcSagitta(Point a, Point b, double bulge)
{
    return 0.5 * std::fabs(bulge) * dist(a, b);
}

// The apex is the chord middle moved by the sagitta to the right of a counter-clockwise arc.
// Where that overflows (a sum of two coordinates or the difference of the ends beyond the
// doubles while the apex may not be), it is formed again on the ends scaled by 2^-2, where
// the middle and the difference are below DBL_MAX / 2: an offset that still overflows is
// above 4 DBL_MAX against a middle of at most DBL_MAX, so the apex is beyond the doubles and
// comes back as +-inf on that side, never NaN. Where nothing overflows
// the first form stands, bit for bit.
Point arcApex(Point a, Point b, double bulge)
{
    const Point d = sub(b, a);
    const Point apex = pt(0.5 * (a.x + b.x) + 0.5 * bulge * d.y, 0.5 * (a.y + b.y) - 0.5 * bulge * d.x);
    if (std::isfinite(apex.x) && std::isfinite(apex.y))
        return apex;
    if (!std::isfinite(a.x) || !std::isfinite(a.y) || !std::isfinite(b.x) || !std::isfinite(b.y) ||
        !std::isfinite(bulge))
        return apex;
    const Point sa = pt(std::scalbn(a.x, -2), std::scalbn(a.y, -2));
    const Point sb = pt(std::scalbn(b.x, -2), std::scalbn(b.y, -2));
    const Point sd = sub(sb, sa);
    const double x = 0.5 * (sa.x + sb.x) + 0.5 * bulge * sd.y;
    const double y = 0.5 * (sa.y + sb.y) - 0.5 * bulge * sd.x;
    return pt(std::scalbn(x, 2), std::scalbn(y, 2));
}

// In the frame of the chord (u along it, n to its left, h half of it) let the given centre
// lie x h along the chord from its middle and y h to its left. Its distances from the ends
// are ra^2 = h^2 ((1 + x)^2 + y^2) and rb^2 = h^2 ((1 - x)^2 + y^2). The circle of radius
// r = (ra + rb) / 2 through both ends has its centre q from the chord, q^2 = r^2 - h^2. With
//
//     P = (ra rb / h^2)^2 = (1 - x^2)^2 + y^2 (2 + 2 x^2 + y^2),     T = 1 - x^2 - y^2,
//
// (q / h)^2 = (sqrt(P) - T) / 2, and since P - T^2 = 4 y^2 this is 2 y^2 / (sqrt(P) + T)
// where T >= 0. Both forms are sums of positive terms. This is the rule of 3.1 without its
// cancellation: formed as r^2 - h^2 from a rounded r, q would be uncertain by
// sqrt(h ulp(r)) for an arc next to half a turn, 1e-8 of the radius.
//
// Two edges of the form. A centre on the line of the chord (y = 0, or y^2 below the smallest
// double) has q = 0 when |x| <= 1, a half turn: there sqrt(P) + T is 0 as well (at an end
// point, x = +-1, both are 0, the "I0 J0" case), so q^2 is set to 0 rather than formed as
// 0 / 0. A centre far from the chord (|x| or |y| above 2^60) would overflow the fourth powers
// in P; there r is far above h, r^2 - h^2 has nothing to cancel, and q is taken from the two
// distances directly, in units of the radius so that nothing overflows.
double bulgeOfCentre(Point a, Point b, Point centre, bool clockwise, double* mismatch)
{
    const double ra = dist(a, centre), rb = dist(b, centre);
    if (mismatch)
        *mismatch = std::fabs(ra - rb);
    const Point chord = sub(b, a);
    const double c = norm(chord);
    const double h = 0.5 * c;
    const Point u = pt(chord.x / c, chord.y / c);
    const Point va = sub(centre, a);
    const double y = cross(u, va) / h;           // > 0: the centre is on the left
    const double x = (dot(u, va) - h) / h;
    // The arc under half a turn runs counter-clockwise with its centre on the left and
    // clockwise with its centre on the right. |bulge| = tan(sweep / 4) is h / (r + q) for it
    // and (r + q) / h for the arc over half a turn.
    const bool minor = clockwise ? (y <= 0.0) : (y >= 0.0);
    double mag;
    if (std::fabs(x) <= 0x1p60 && std::fabs(y) <= 0x1p60) {
        const double x2 = x * x, y2 = y * y;
        const double k = (1.0 - x) * (1.0 + x);
        const double rootP = std::sqrt(k * k + y2 * (2.0 + 2.0 * x2 + y2));
        const double T = k - y2;
        double q2;
        if (T >= 0.0)
            q2 = rootP + T > 0.0 ? 2.0 * y2 / (rootP + T) : 0.0;
        else
            q2 = 0.5 * (rootP - T);
        const double q = std::sqrt(q2);          // in units of h, as is r
        const double r = std::sqrt(1.0 + q2);
        mag = minor ? 1.0 / (r + q) : r + q;
    } else {
        // r = (ra + rb) / 2 >= 2^59 h. With s = h / r, q / r = sqrt((1 - s)(1 + s)) and
        // (r + q) / h = (1 + q / r) / s.
        const double r = 0.5 * ra + 0.5 * rb;
        const double s = h / r;
        const double qr = std::sqrt((1.0 - s) * (1.0 + s));
        mag = minor ? s / (1.0 + qr) : (1.0 + qr) / s;
    }
    return clockwise ? -mag : mag;
}

double segLength(Point a, Point b, double bulge)
{
    const double c = dist(a, b);
    if (bulge == 0.0)
        return c;
    // r * sweep = c (1 + bulge^2) / (4 bulge) * 4 atan(bulge).
    double length;
    if (hugeBulge(bulge)) {
        const Point apex = arcApex(a, b, bulge);
        const double half = halfBulge(bulge);
        length = segLength(a, apex, half) + segLength(apex, b, half);
    } else {
        length = c * (1.0 + bulge * bulge) * (std::atan(bulge) / bulge);
    }
    if (std::isfinite(length) || !std::isfinite(c))
        return length;
    // An overflow on the way (c (1 + bulge^2) beyond the doubles while the length is not, or a
    // half beyond them, NaN from inf - inf): the factor (1 + b^2) atan(b) / b is formed first,
    // as (|b| + 1 / |b|) atan |b| above |b| = 1, at most |b| pi / 2 + 1, finite for every
    // finite bulge. The one product with c then overflows only where the length itself is
    // within a few units of DBL_MAX or beyond it. Where nothing
    // overflowed the form above stands, bit for bit.
    const double ab = std::fabs(bulge);
    const double factor = ab <= 1.0 ? (1.0 + ab * ab) * (std::atan(ab) / ab)
                                    : (ab + 1.0 / ab) * std::atan(ab);
    return c * factor;
}

// g(b) = ((1 + b^2)^2 atan b - b (1 - b^2)) / b^2. The two terms cancel as b goes to 0
// (their difference is 8 b^3 / 3), so below 0.3 the power series is summed instead:
// g(b) = 8 * sum over n >= 1 of (-1)^n b^(2n - 1) / ((2n + 1)(2n - 1)(2n - 3))
//      = 8 (b / 3 + b^3 / 15 - b^5 / 105 + b^7 / 315 - ...).
double arcAreaFactor(double bulge)
{
    const double b2 = bulge * bulge;
    if (b2 <= 0.09) {
        double power = bulge;                    // b^(2n - 1), with the sign (-1)^(n - 1)
        double sum = bulge / 3.0;
        for (int n = 2; n < 40; ++n) {
            power *= -b2;
            const double m = 2.0 * n;
            const double term = power / ((m + 1.0) * (m - 1.0) * (m - 3.0));
            sum -= term;
            if (std::fabs(term) <= 1e-19 * std::fabs(sum))
                break;
        }
        return 8.0 * sum;
    }
    if (hugeBulge(bulge)) {
        // Divided through by b^2: ((1 / b + b)^2 atan b - (1 / b - b)); infinite only where
        // the value itself is beyond the doubles.
        const double inv = 1.0 / bulge;
        const double t = inv + bulge;
        return t * t * std::atan(bulge) - (inv - bulge);
    }
    const double q = 1.0 + b2;
    return (q * q * std::atan(bulge) - bulge * (1.0 - bulge) * (1.0 + bulge)) / b2;
}

// For a huge bulge: the two half arcs and the triangle between the chord and the apex.
double arcAreaTerm(Point a, Point b, double bulge)
{
    if (bulge == 0.0)
        return 0.0;
    if (hugeBulge(bulge)) {
        const Point apex = arcApex(a, b, bulge);
        const double half = halfBulge(bulge);
        return 0.5 * cross(sub(apex, a), sub(b, a)) + arcAreaTerm(a, apex, half) +
               arcAreaTerm(apex, b, half);
    }
    return 0.125 * norm2(sub(b, a)) * arcAreaFactor(bulge);
}

// With phi = atan(bulge) = sweep / 4 and u the chord: the chord from a to the point at the
// fraction t has the length c sin(2 t phi) / sin(2 phi) and the direction of u turned by
// -(1 - t) 2 phi; the tangent there is u turned by (2 t - 1) 2 phi. sin(2 phi) is
// 2 bulge / (1 + bulge^2) exactly, and every quantity is of the size of the chord.
Point pointOnSeg(Point a, Point b, double bulge, double t, Point* tangent)
{
    const Point d = sub(b, a);
    const double c = norm(d);
    if (c == 0.0) {
        if (tangent)
            *tangent = pt(0.0, 0.0);
        return t >= 1.0 ? b : a;
    }
    if (bulge == 0.0) {
        if (tangent)
            *tangent = pt(d.x / c, d.y / c);
        if (t <= 0.0)
            return a;
        if (t >= 1.0)
            return b;
        return pt(a.x + t * d.x, a.y + t * d.y);
    }
    const double phi2 = 2.0 * std::atan(bulge);
    if (tangent) {
        const double ang = (2.0 * t - 1.0) * phi2;
        *tangent = rot(pt(d.x / c, d.y / c), std::cos(ang), std::sin(ang));
    }
    if (t <= 0.0)
        return a;
    if (t >= 1.0)
        return b;
    const double sinHalf = hugeBulge(bulge) ? 2.0 / (1.0 / bulge + bulge)
                                            : 2.0 * bulge / (1.0 + bulge * bulge);
    const double ratio = std::sin(t * phi2) / sinHalf;
    const double ang = -(1.0 - t) * phi2;
    const Point dir = rot(d, std::cos(ang), std::sin(ang));
    return pt(a.x + ratio * dir.x, a.y + ratio * dir.y);
}

Point tangentOnSeg(Point a, Point b, double bulge, double t)
{
    Point tangent;
    pointOnSeg(a, b, bulge, t, &tangent);
    return tangent;
}

void extendBox(Box& box, Point p)
{
    if (box.empty()) {
        box.xmin = box.xmax = p.x;
        box.ymin = box.ymax = p.y;
        return;
    }
    if (p.x < box.xmin) box.xmin = p.x;
    if (p.x > box.xmax) box.xmax = p.x;
    if (p.y < box.ymin) box.ymin = p.y;
    if (p.y > box.ymax) box.ymax = p.y;
}

void extendBox(Box& box, const Box& other)
{
    if (other.empty())
        return;
    extendBox(box, pt(other.xmin, other.ymin));
    extendBox(box, pt(other.xmax, other.ymax));
}

namespace {

// The extreme of an arc in the direction e, one of the four axis directions. The chord cuts
// the circle into the arc and the rest, one on each side of it, so a point of the circle is
// on the arc iff it is on the side the arc bulges to; that holds for any sweep. With c the
// chord, n its unit left normal, s the sign of the bulge and g = s c (n . e), which is plus
// or minus a component of the chord vector, the point centre + r e is on the arc iff
// (c + g)(1 + bulge^2) <= 2 bulge^2 c, and its distance from the chord middle along e is
//
//     ((c + g) + bulge^2 (c - g)) / (4 |bulge|),
//
// a sum of positive terms of the size of the arc, whatever the radius. other is the chord
// component across g: c - |g| is other^2 / (c + |g|), without cancellation.
//
// The membership test is always made this way. The position is taken from this form for a
// flat arc (|bulge| < 1/2), where the distance is at most the sagitta and its rounding is
// far below the last place of the coordinates. From a quarter turn or so upwards the radius
// is no larger than the chord, centre + r has nothing to cancel, and it is the shorter
// computation; farCoordinate is centre.e + r for it.
bool arcExtreme(double g, double other, double c, double absBulge, double& reach)
{
    const double small = other * (other / (c + std::fabs(g)));    // other^2 could overflow
    const double plus = g < 0.0 ? small : c + g;          // c + g
    const double minus = g < 0.0 ? c - g : small;         // c - g
    const double b2 = absBulge * absBulge;
    if (plus * (1.0 + b2) > 2.0 * b2 * c)
        return false;
    reach = (plus + b2 * minus) / (4.0 * absBulge);
    return true;
}

void extendByArcInRange(Box& box, Point a, Point b, double bulge);

double absMax(Point p)
{
    return std::fmax(std::fabs(p.x), std::fabs(p.y));
}

constexpr double kLargest = 1.7976931348623157e308;        // DBL_MAX

double clampFinite(double x)
{
    return x > kLargest ? kLargest : (x < -kLargest ? -kLargest : x);
}

// The box of an arc whose size may be beyond the doubles. Every product and sum below is safe
// while the coordinates, the chord and chord * |bulge| (twice the radius for an arc over half
// a turn, the size of its halves) are within 2^1000; such an arc is worked as it stands, in
// the plain form. Otherwise the ends are scaled by 2^-s, s the exponent of the larger of
// the coordinates and the halved chord, so that both are below 2 (exact: a power of two), the
// extremes are found there and scaled back, and a side beyond the doubles is cut to the
// finite plane [-DBL_MAX, DBL_MAX]: an arc of finite ends and a finite bulge can reach
// beyond DBL_MAX (its radius is about chord * |bulge| / 4), and a side of +-inf would leave
// the box, and every tolerance taken from it, without a finite value.
// The ends themselves enter unscaled, so they are in the box bit for bit.
void extendByArc(Box& box, Point a, Point b, double bulge)
{
    extendBox(box, a);
    extendBox(box, b);
    if (bulge == 0.0 || same(a, b))
        return;
    const double half = absMax(pt(0.5 * b.x - 0.5 * a.x, 0.5 * b.y - 0.5 * a.y));
    const double coord = std::fmax(absMax(a), absMax(b));
    const double ab = std::fabs(bulge);
    // The largest product the extremes form: the chord times bulge^2 (radius, centre and the
    // membership test of arcExtreme) up to |bulge| = 2^100; beyond, the arc is taken as its
    // two halves (hugeBulge), whose chords are about chord * |bulge| / 2.
    const double grow = ab <= 1.0 ? 1.0 : (ab <= 0x1p100 ? ab * ab : ab);
    if (coord <= 0x1p+1000 && half * grow <= 0x1p+998) {
        extendByArcInRange(box, a, b, bulge);
        return;
    }
    // Coordinates and chord below 2, and half the chord times grow below 2^998, so that the
    // radius, the apex, the halves and every sum of their extremes stay below 2^1003.
    int s = std::ilogb(std::fmax(coord, half)) + 1;
    if (ab > 1.0) {
        const int growExponent = ab <= 0x1p100 ? 2 * (std::ilogb(ab) + 1) : std::ilogb(ab) + 1;
        const int bySize = std::ilogb(half) + 1 + growExponent - 998;
        if (bySize > s)
            s = bySize;
    }
    const Point sa = pt(std::scalbn(a.x, -s), std::scalbn(a.y, -s));
    const Point sb = pt(std::scalbn(b.x, -s), std::scalbn(b.y, -s));
    Box inner;
    extendByArcInRange(inner, sa, sb, bulge);
    if (inner.empty())
        return;
    // A NaN side (an overflow inside the scaled work, possible only for a bulge whose arc is
    // beyond the doubles even there) is beyond the doubles on that side.
    double x0 = std::isnan(inner.xmin) ? -HUGE_VAL : std::scalbn(inner.xmin, s);
    double x1 = std::isnan(inner.xmax) ? HUGE_VAL : std::scalbn(inner.xmax, s);
    double y0 = std::isnan(inner.ymin) ? -HUGE_VAL : std::scalbn(inner.ymin, s);
    double y1 = std::isnan(inner.ymax) ? HUGE_VAL : std::scalbn(inner.ymax, s);
    // A side is within 8 units in the last place of the largest coordinate of the box it was
    // found in (G11), here the box at scale 2^-s. Where that box reaches beyond the
    // doubles and is cut, the largest coordinate is gone from the box, and a finite side can
    // be off by many units of its own last place (a side 1e308 of an arc of radius 3e309: 860
    // units, short of points of the arc). There every finite side is moved out by 16 units of
    // the uncut box, so that the cut box holds every point of the arc that is a double.
    // A box that is not cut is the plain box of the arc.
    const bool cut = !(x0 >= -kLargest && x1 <= kLargest && y0 >= -kLargest && y1 <= kLargest);
    if (cut) {
        const double largest = std::fmax(std::fmax(std::fabs(inner.xmin), std::fabs(inner.xmax)),
                                         std::fmax(std::fabs(inner.ymin), std::fabs(inner.ymax)));
        // A NaN side (an overflow in the scaled work) leaves no bound on the others.
        const bool overflowed = std::isnan(inner.xmin) || std::isnan(inner.xmax) ||
                                std::isnan(inner.ymin) || std::isnan(inner.ymax);
        const double margin = !overflowed && std::isfinite(largest) && largest > 0.0
                                  ? std::scalbn(1.0, std::ilogb(largest) - 48 + s)
                                  : HUGE_VAL;
        x0 -= margin;
        x1 += margin;
        y0 -= margin;
        y1 += margin;
    }
    extendBox(box, pt(clampFinite(x0), clampFinite(y0)));
    extendBox(box, pt(clampFinite(x1), clampFinite(y1)));
}

void extendByArcInRange(Box& box, Point a, Point b, double bulge)
{
    extendBox(box, a);
    extendBox(box, b);
    const Point d = sub(b, a);
    const double c = norm(d);
    if (c == 0.0 || bulge == 0.0)
        return;
    if (hugeBulge(bulge)) {
        const Point apex = arcApex(a, b, bulge);
        const double half = halfBulge(bulge);
        extendByArc(box, a, apex, half);
        extendByArc(box, apex, b, half);
        return;
    }
    const double s = bulge > 0.0 ? 1.0 : -1.0;
    const double absBulge = std::fabs(bulge);
    const double mx = 0.5 * (a.x + b.x), my = 0.5 * (a.y + b.y);
    const bool fromCentre = absBulge >= 0.5;
    Point centre = pt(0.0, 0.0);
    double radius = 0.0;
    if (fromCentre)
        arcCentre(a, b, bulge, centre, radius);
    // c n = (-d.y, d.x).
    double reach = 0.0;
    if (arcExtreme(-s * d.y, d.x, c, absBulge, reach))       // e = (+1, 0)
        extendBox(box, pt(fromCentre ? centre.x + radius : mx + reach, a.y));
    if (arcExtreme(s * d.y, d.x, c, absBulge, reach))        // e = (-1, 0)
        extendBox(box, pt(fromCentre ? centre.x - radius : mx - reach, a.y));
    if (arcExtreme(s * d.x, d.y, c, absBulge, reach))        // e = (0, +1)
        extendBox(box, pt(a.x, fromCentre ? centre.y + radius : my + reach));
    if (arcExtreme(-s * d.x, d.y, c, absBulge, reach))       // e = (0, -1)
        extendBox(box, pt(a.x, fromCentre ? centre.y - radius : my - reach));
}

// ---- Sums without rounding.

struct TwoWord {
    double hi = 0.0, lo = 0.0;
};

inline void addTo(TwoWord& acc, double x)
{
    const double s = acc.hi + x;
    const double bb = s - acc.hi;
    acc.lo += (acc.hi - (s - bb)) + (x - bb);
    acc.hi = s;
}

// ---- The exact area.
//
// Every term of the area is held as an integer times a power of two: the product of two
// coordinates as the 106-bit product of their 53-bit integer significands, the term of an arc
// as the 53-bit significand of its rounded value. The terms are added into one integer as wide
// as their exponents require, with no rounding; only value() and scaled() round, once. Nothing
// is formed as a double product first, so nothing overflows and nothing underflows: the sum is
// exact for every finite coordinate, subnormal ones included, whatever the size, the shape
// (a loop 1e-30 by 1e-300) or the place of the loop. Its sign is the sign of the exact sum.

// The 128-bit product of two integers below 2^64, as hi 2^64 + lo.
void mulWide(std::uint64_t a, std::uint64_t b, std::uint64_t& hi, std::uint64_t& lo)
{
    const std::uint64_t mask = 0xffffffffu;
    const std::uint64_t a0 = a & mask, a1 = a >> 32, b0 = b & mask, b1 = b >> 32;
    const std::uint64_t p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
    const std::uint64_t mid = (p00 >> 32) + (p01 & mask) + (p10 & mask);    // below 3 2^32
    lo = (mid << 32) | (p00 & mask);
    hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
}

// A finite d other than 0 as (-1)^neg m 2^q, m an integer in [2^52, 2^53): exact, subnormal d
// included (frexp normalizes them).
void significandOf(double d, std::uint64_t& m, int& q, bool& neg)
{
    int e = 0;
    const double f = std::frexp(std::fabs(d), &e);   // [0.5, 1)
    m = static_cast<std::uint64_t>(std::ldexp(f, 53));
    q = e - 53;
    neg = d < 0.0;
}

int bitLength(std::uint64_t x)
{
    int n = 0;
    for (int step = 32; step > 0; step /= 2)
        if (x >> step) {
            x >>= step;
            n += step;
        }
    return x ? n + 1 : n;
}

// A list kept inline up to N items and on the heap beyond: no allocation for the short paths
// of most calls. Items are not initialised until written.
template <class T, std::size_t N>
class SmallList {
public:
    SmallList() = default;
    SmallList(const SmallList&) = delete;
    SmallList& operator=(const SmallList&) = delete;
    void reserve(std::size_t n)
    {
        if (n > N)
            heap_.reserve(n);
    }
    void push(const T& x)
    {
        if (n_ < N) {
            in_[n_++] = x;
            return;
        }
        if (n_ == N)
            heap_.assign(in_, in_ + N);
        heap_.push_back(x);
        ++n_;
    }
    // n items of zero; what was there is dropped.
    void zeroed(std::size_t n)
    {
        n_ = n;
        if (n <= N)
            std::fill(in_, in_ + n, T{});
        else
            heap_.assign(n, T{});
    }
    std::size_t size() const { return n_; }
    bool empty() const { return n_ == 0; }
    T* data() { return n_ <= N ? in_ : heap_.data(); }
    const T* data() const { return n_ <= N ? in_ : heap_.data(); }
    const T* begin() const { return data(); }
    const T* end() const { return data() + n_; }

private:
    T              in_[N];
    std::vector<T> heap_;
    std::size_t    n_ = 0;
};

class ExactArea {
public:
    ExactArea() = default;
    ExactArea(const ExactArea&) = delete;
    ExactArea& operator=(const ExactArea&) = delete;
    // Room for n terms.
    void reserve(std::size_t n) { terms_.reserve(n); }
    // x y 2^shift, x and y finite.
    void addProduct(double x, double y, int shift)
    {
        if (x == 0.0 || y == 0.0)
            return;
        std::uint64_t mx = 0, my = 0;
        int qx = 0, qy = 0;
        bool nx = false, ny = false;
        significandOf(x, mx, qx, nx);
        significandOf(y, my, qy, ny);
        Term t;
        mulWide(mx, my, t.hi, t.lo);
        t.exp = static_cast<long>(qx) + qy + shift;
        t.neg = nx != ny;
        terms_.push(t);
    }
    // m 2^e, m finite.
    void addScaled(double m, int e)
    {
        if (m == 0.0)
            return;
        Term t;
        int q = 0;
        t.hi = 0;
        significandOf(m, t.lo, q, t.neg);
        t.exp = static_cast<long>(q) + e;
        terms_.push(t);
    }
    // Forms the exact sum of the terms; its sign: +1, -1, 0.
    int settle();
    // The sum rounded to the nearest double, ties to even (subnormal and +-inf included).
    double value() const;
    // The sum as m 2^e, |m| in [0.5, 1) rounded to 53 bits, ties to even; 0 and e = 0 for 0.
    double scaled(int& e) const;

private:
    struct Term {        // every field written by addProduct and addScaled
        std::uint64_t hi, lo;
        long          exp;
        bool          neg;
    };
    static void addWord(std::uint64_t* acc, std::size_t size, std::size_t at, std::uint64_t w)
    {
        for (; w != 0 && at < size; ++at) {
            const std::uint64_t s = acc[at] + w;
            w = s < w ? 1u : 0u;
            acc[at] = s;
        }
    }
    bool bit(long i) const
    {
        if (i < 0 || i >= static_cast<long>(64 * magWords_))
            return false;
        return ((mag()[static_cast<std::size_t>(i / 64)] >> (i % 64)) & 1u) != 0;
    }
    bool anyBelow(long i) const      // a bit set under bit i
    {
        if (i <= 0)
            return false;
        const std::size_t whole = static_cast<std::size_t>(i / 64);
        const std::uint64_t* m = mag();
        for (std::size_t k = 0; k < whole && k < magWords_; ++k)
            if (m[k] != 0)
                return true;
        const int part = static_cast<int>(i % 64);
        return part != 0 && whole < magWords_ && (m[whole] & ((std::uint64_t(1) << part) - 1)) != 0;
    }
    // The magnitude divided by 2^lsb, rounded to an integer, ties to even (lsb >= top_ - 52,
    // so the result is at most 2^53).
    std::uint64_t roundedAt(long lsb) const
    {
        std::uint64_t k = 0;
        for (long i = top_; i >= lsb; --i)
            k = (k << 1) | (bit(i) ? 1u : 0u);
        if (bit(lsb - 1) && (anyBelow(lsb - 1) || (k & 1u) != 0))
            ++k;
        return k;
    }

    // The magnitude of the sum, in units of 2^base_: the last third of words_.
    const std::uint64_t* mag() const { return words_.data() + 2 * magWords_; }

    SmallList<Term, 32>          terms_;
    SmallList<std::uint64_t, 48> words_;      // the positive and negative sums, then mag()
    std::size_t                  magWords_ = 0;
    long                       base_ = 0;
    long                       top_ = -1;   // its highest set bit; -1 for 0
    bool                       neg_ = false;
};

int ExactArea::settle()
{
    magWords_ = 0;
    top_ = -1;
    neg_ = false;
    if (terms_.empty())
        return 0;
    long lowest = terms_.begin()->exp, highest = lowest;
    for (const Term& t : terms_) {
        const int len = t.hi != 0 ? 64 + bitLength(t.hi) : bitLength(t.lo);
        lowest = std::min(lowest, t.exp);
        highest = std::max(highest, t.exp + len);
    }
    base_ = lowest;
    // Every term lies below bit highest - lowest; their sum, of fewer than 2^64 terms, below
    // 64 more. Two words to spare.
    const std::size_t words = static_cast<std::size_t>((highest - lowest) / 64) + 3;
    words_.zeroed(3 * words);
    std::uint64_t* const pos = words_.data();
    std::uint64_t* const neg = pos + words;
    std::uint64_t* const mag = neg + words;
    for (const Term& t : terms_) {
        std::uint64_t* const acc = t.neg ? neg : pos;
        const long s = t.exp - base_;
        const std::size_t at = static_cast<std::size_t>(s / 64);
        const int sh = static_cast<int>(s % 64);
        addWord(acc, words, at, t.lo << sh);
        addWord(acc, words, at + 1, sh != 0 ? (t.hi << sh) | (t.lo >> (64 - sh)) : t.hi);
        addWord(acc, words, at + 2, sh != 0 ? t.hi >> (64 - sh) : 0u);
    }
    int cmp = 0;
    for (std::size_t k = words; k-- > 0;)
        if (pos[k] != neg[k]) {
            cmp = pos[k] > neg[k] ? 1 : -1;
            break;
        }
    if (cmp == 0)
        return 0;
    const std::uint64_t* const big = cmp > 0 ? pos : neg;
    const std::uint64_t* const small = cmp > 0 ? neg : pos;
    std::uint64_t borrow = 0;
    for (std::size_t k = 0; k < words; ++k) {
        const std::uint64_t d = big[k] - small[k];
        const std::uint64_t r = d - borrow;
        borrow = (big[k] < small[k] || d < borrow) ? 1u : 0u;
        mag[k] = r;
    }
    for (std::size_t k = words; k-- > 0;)
        if (mag[k] != 0) {
            top_ = static_cast<long>(64 * k) + bitLength(mag[k]) - 1;
            break;
        }
    magWords_ = words;
    neg_ = cmp < 0;
    return cmp;
}

double ExactArea::value() const
{
    if (top_ < 0)
        return 0.0;
    const double sign = neg_ ? -1.0 : 1.0;
    if (top_ + base_ >= 1024)
        return sign * HUGE_VAL;
    // The last place of the result: 53 bits from the top, or that of the subnormals, 2^-1074.
    const long lsb = std::max(top_ - 52, -1074 - base_);
    const std::uint64_t k = roundedAt(lsb);
    if (k == 0)                       // below half of 2^-1074: no area, +0 as for an exact 0
        return 0.0;
    return sign * std::ldexp(static_cast<double>(k), static_cast<int>(lsb + base_));
}

double ExactArea::scaled(int& e) const
{
    e = 0;
    if (top_ < 0)
        return 0.0;
    std::uint64_t k = roundedAt(top_ - 52);
    long top = top_;
    if (k >> 53) {                    // rounded up to the next power of two
        k >>= 1;
        ++top;
    }
    e = static_cast<int>(top + 1 + base_);
    const double m = std::ldexp(static_cast<double>(k), -53);
    return neg_ ? -m : m;
}

// A coordinate difference b - a as m 2^e, |m| in [1, 2), 0 for none. b - a is the rounded
// difference, exact where it is subnormal; one beyond the doubles is twice the difference of
// the halves (coordinates near DBL_MAX, where halving is exact).
void differenceOf(double a, double b, double& m, int& e)
{
    double d = b - a;
    int extra = 0;
    if (!std::isfinite(d)) {
        d = 0.5 * b - 0.5 * a;
        extra = 1;
    }
    m = 0.0;
    e = 0;
    if (d == 0.0)
        return;
    e = std::ilogb(d);
    m = std::scalbn(d, -e);
    e += extra;
}

// g(b) of arcAreaFactor as f 2^e, |f| of size about 1 for every finite bulge: below 0.3 it is
// b (8/3 + ...), with b as its significand and exponent (a subnormal bulge keeps its digits);
// above 2^100 it is b^2 ((1 + 1/b^2)^2 atan b + 1/b - 1/b^3), whose two terms in 1/b^2 and
// 1/b^3 are below 2^-200 of the rest and are left out, with b^2 as its significand squared
// and twice its exponent (no overflow). Between, arcAreaFactor itself.
void areaFactorParts(double bulge, double& f, int& e)
{
    const double b2 = bulge * bulge;
    if (b2 <= 0.09) {
        // The series of arcAreaFactor divided by b: 1/3 + b^2/15 - b^4/105 + ...
        double power = 1.0;
        double sum = 1.0 / 3.0;
        for (int n = 2; n < 40; ++n) {
            power *= -b2;
            const double m = 2.0 * n;
            const double term = power / ((m + 1.0) * (m - 1.0) * (m - 3.0));
            sum -= term;
            if (std::fabs(term) <= 1e-19 * std::fabs(sum))
                break;
        }
        e = std::ilogb(bulge);
        f = 8.0 * sum * std::scalbn(bulge, -e);
        return;
    }
    if (hugeBulge(bulge)) {
        const int eb = std::ilogb(bulge);
        const double mb = std::scalbn(bulge, -eb);
        f = mb * mb * (std::atan(bulge) + 1.0 / bulge);
        e = 2 * eb;
        return;
    }
    f = arcAreaFactor(bulge);
    e = 0;
}

// The area between the arc from a to b and its chord, c^2 g(b) / 8 (arcAreaTerm), as m 2^e
// with |m| of size about 1: the chord as its two differences scaled by the exponent of the
// larger, so that c^2 is formed in [1, 8) and neither overflows nor underflows. m is the same
// at every scale of the loop by a power of two (the differences scale exactly), and e moves
// with the scale. NaN for a bulge that is not finite.
void arcAreaParts(Point a, Point b, double bulge, double& m, int& e)
{
    m = 0.0;
    e = 0;
    if (bulge == 0.0)
        return;
    if (!std::isfinite(bulge)) {
        m = std::numeric_limits<double>::quiet_NaN();
        return;
    }
    double mx = 0.0, my = 0.0;
    int ex = 0, ey = 0;
    differenceOf(a.x, b.x, mx, ex);
    differenceOf(a.y, b.y, my, ey);
    if (mx == 0.0 && my == 0.0)
        return;
    const int ec = mx == 0.0 ? ey : (my == 0.0 ? ex : std::max(ex, ey));
    const double sx = std::scalbn(mx, ex - ec), sy = std::scalbn(my, ey - ec);
    const double c2 = sx * sx + sy * sy;
    double f = 0.0;
    int ef = 0;
    areaFactorParts(bulge, f, ef);
    m = 0.125 * c2 * f;
    e = 2 * ec + ef;
}

} // namespace

void extendBoxBySeg(Box& box, Point a, Point b, double bulge)
{
    extendByArc(box, a, b, bulge);
}

Box segBounds(Point a, Point b, double bulge)
{
    Box box;
    extendBoxBySeg(box, a, b, bulge);
    return box;
}

namespace {

// The terms of the area of the path taken as closed: half the cross product of every pair of
// consecutive vertices (a.x b.y - a.y b.x, exactly) and the term of every arc (arcAreaParts).
// False for a coordinate or a bulge that is not finite.
bool areaTerms(const Path& path, ExactArea& acc)
{
    const std::size_t n = path.v.size();
    if (n < 2)
        return true;
    acc.reserve(3 * n);
    for (const camclip::Vertex& v : path.v)
        if (!std::isfinite(v.p.x) || !std::isfinite(v.p.y))
            return false;
    for (std::size_t i = 0; i < n; ++i) {
        const camclip::Vertex& va = path.v[i];
        const Point a = va.p;
        const Point b = path.v[i + 1 < n ? i + 1 : 0].p;
        acc.addProduct(a.x, b.y, -1);
        acc.addProduct(-a.y, b.x, -1);
        if (va.bulge != 0.0 && (path.closed || i + 1 < n)) {
            double m = 0.0;
            int e = 0;
            arcAreaParts(a, b, va.bulge, m, e);
            if (!std::isfinite(m))
                return false;
            acc.addScaled(m, e);
        }
    }
    return true;
}

} // namespace

// The polygon part is exact and each arc term is rounded on its own (a relative error of a few
// units of 2^-53 at every scale: it is formed from numbers of size about 1, arcAreaParts), so
// the sign below is that of the exact area for a loop of segments, and that of the exact sum
// of the polygon part and the rounded arc terms otherwise.
double pathAreaScaled(const Path& path, int& exponent)
{
    exponent = 0;
    ExactArea acc;
    if (!areaTerms(path, acc))
        return std::numeric_limits<double>::quiet_NaN();
    if (acc.settle() == 0)
        return 0.0;
    return acc.scaled(exponent);
}

// The exact sum rounded once to the nearest double: correctly rounded in the normal range,
// within half a unit of 2^-1074 below it, +-inf beyond the doubles.
double pathArea(const Path& path)
{
    ExactArea acc;
    if (!areaTerms(path, acc))
        return std::numeric_limits<double>::quiet_NaN();
    if (acc.settle() == 0)
        return 0.0;
    return acc.value();
}

double loopsArea(const Path* const* loops, std::size_t count)
{
    ExactArea acc;
    for (std::size_t i = 0; i < count; ++i)
        if (!areaTerms(*loops[i], acc))
            return std::numeric_limits<double>::quiet_NaN();
    if (acc.settle() == 0)
        return 0.0;
    return acc.value();
}

int pathOrientation(const Path& path)
{
    ExactArea acc;
    if (!areaTerms(path, acc))
        return 0;
    return acc.settle();
}

double pathAreaSigned(const Path& path, int& orientation)
{
    orientation = 0;
    ExactArea acc;
    if (!areaTerms(path, acc))
        return std::numeric_limits<double>::quiet_NaN();
    orientation = acc.settle();
    return orientation == 0 ? 0.0 : acc.value();
}

double pathLength(const Path& path)
{
    const std::size_t count = segCount(path);
    TwoWord acc;
    for (std::size_t i = 0; i < count; ++i) {
        const Seg s = segOf(path, i);
        addTo(acc, segLength(s.a, s.b, s.bulge));
    }
    // A sum beyond the doubles is +inf in hi; the error word of an infinite sum is inf - inf,
    // NaN, and says nothing.
    if (std::isinf(acc.hi))
        return acc.hi;
    return acc.hi + acc.lo;
}

Box pathBounds(const Path& path)
{
    Box box;
    const std::size_t count = segCount(path);
    for (std::size_t i = 0; i < count; ++i) {
        const Seg s = segOf(path, i);
        extendBoxBySeg(box, s.a, s.b, s.bulge);
    }
    if (count == 0 && !path.v.empty())
        extendBox(box, path.v[0].p);
    return box;
}

} // namespace detail
} // namespace camclip
