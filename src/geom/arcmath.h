// CamClip v1. SPDX-License-Identifier: MIT
//
// Arithmetic of one path segment in bulge form and the
// measures of a whole path. Nothing here uses a tolerance. Wherever a formula in terms of
// the centre would subtract two numbers of the size of the radius, the chord form is used
// instead, so a flat arc of any radius is measured as exactly as a line.
#pragma once

#include <cmath>
#include <cstddef>

#include "camclip/types.h"

namespace camclip {
namespace detail {

inline Point pt(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}
inline Point  add(Point a, Point b) { return pt(a.x + b.x, a.y + b.y); }
inline Point  sub(Point a, Point b) { return pt(a.x - b.x, a.y - b.y); }
inline Point  mul(Point a, double s) { return pt(a.x * s, a.y * s); }
inline double dot(Point a, Point b) { return a.x * b.x + a.y * b.y; }
inline double cross(Point a, Point b) { return a.x * b.y - a.y * b.x; }
inline Point  perp(Point a) { return pt(-a.y, a.x); }             // a turned left by a quarter
// |a|^2 as it stands: it overflows or underflows for components beyond about 2^+-511. Where
// that matters a caller scales first (kNorm2 below, or a power of two, which is exact).
inline double norm2(Point a) { return a.x * a.x + a.y * a.y; }
// |a| for every finite a. Within 2^+-484 the sum of squares is normal and the plain form is
// used; outside it the vector is scaled by a power of two.
double normScaled(Point a);
inline double norm(Point a)
{
    const double s = a.x * a.x + a.y * a.y;
    if (s >= 0x1p-968 && s <= 0x1p+968)
        return std::sqrt(s);
    return normScaled(a);
}
inline double dist(Point a, Point b) { return norm(sub(a, b)); }
// k |d|^2 without the overflow or underflow of |d|^2 when k |d| is of moderate size (k a
// curvature, d a vector of the size of the radius or below). Outside the plain range d is
// scaled by a power of two, so that the result is the plain form scaled, bit for bit: scaling
// d by 2^j and k by 2^-j scales k |d|^2 by 2^j exactly (G14).
double kNorm2Scaled(double k, Point d);
inline double kNorm2(double k, Point d)
{
    const double s = d.x * d.x + d.y * d.y;
    if (s >= 0x1p-968 && s <= 0x1p+968)
        return k * s;
    return kNorm2Scaled(k, d);
}
inline bool   same(Point a, Point b) { return a.x == b.x && a.y == b.y; }
inline bool   lexLess(Point a, Point b) { return a.x < b.x || (a.x == b.x && a.y < b.y); }
inline bool   finite(Point a) { return std::isfinite(a.x) && std::isfinite(a.y); }
// (c, s) is the cosine and sine of the angle.
inline Point  rot(Point a, double c, double s) { return pt(a.x * c - a.y * s, a.x * s + a.y * c); }

// One segment: from a to b, bulge = tan(sweep / 4), 0 for a line.
struct Seg {
    Point  a, b;
    double bulge = 0.0;
};

inline std::size_t segCount(const Path& path)
{
    const std::size_t n = path.v.size();
    return path.closed ? n : (n == 0 ? 0 : n - 1);
}
inline Seg segOf(const Path& path, std::size_t seg)
{
    const std::size_t n = path.v.size();
    Seg s;
    s.a = path.v[seg].p;
    s.b = path.v[seg + 1 < n ? seg + 1 : (path.closed ? 0 : seg)].p;
    s.bulge = path.v[seg].bulge;
    return s;
}

// ---- One arc.

double sweepOfBulge(double bulge);                     // 4 atan(bulge), signed
double halfBulge(double bulge);                        // bulge of half the arc: tan(sweep / 8)
double partBulge(double bulge, double t);              // bulge of the fraction t of the arc
// Centre m + perp(b - a) (1 - bulge^2) / (4 bulge) and radius c (1 + bulge^2) / (4 |bulge|),
// c the chord (3.1). bulge is not 0.
void   arcCentre(Point a, Point b, double bulge, Point& centre, double& radius);
double arcRadius(Point a, Point b, double bulge);
double arcSagitta(Point a, Point b, double bulge);     // |bulge| c / 2: height over the chord
Point  arcApex(Point a, Point b, double bulge);        // the middle point of the arc
// The rule of 3.1 for an arc given by its ends, a centre and a direction: the ends are kept,
// the radius is the mean of the two centre distances, the side of the chord is that of the
// given centre. a and b differ. mismatch receives | |a - centre| - |b - centre| |.
double bulgeOfCentre(Point a, Point b, Point centre, bool clockwise, double* mismatch = nullptr);

double segLength(Point a, Point b, double bulge);
// Area between the arc and its chord, positive for a counter-clockwise arc:
// c^2 / 8 * arcAreaFactor(bulge) = r^2 (sweep - sin sweep) / 2, without its cancellation.
double arcAreaFactor(double bulge);
double arcAreaTerm(Point a, Point b, double bulge);

// The point at the fraction t (0 .. 1) of the arc length, and the unit tangent there. t = 0
// and t = 1 give a and b bit for bit. For a segment of no length the tangent is (0, 0).
Point  pointOnSeg(Point a, Point b, double bulge, double t, Point* tangent = nullptr);
Point  tangentOnSeg(Point a, Point b, double bulge, double t);

// The box of a segment: its ends and the axis extremes of its circle that lie on the arc.
void   extendBox(Box& box, Point p);
void   extendBox(Box& box, const Box& other);
void   extendBoxBySeg(Box& box, Point a, Point b, double bulge);
Box    segBounds(Point a, Point b, double bulge);

// ---- A whole path.

// Signed area, the path taken as closed. Every product of two coordinates is held as the exact
// product of their integer significands and every arc term (arcAreaTerm's value, formed at the
// size of its own chord) as its rounded significand, each with its exponent; they are added
// into one integer as wide as needed, without rounding, and that sum is rounded once at the
// end. Nothing overflows or underflows on the way, for any finite
// coordinates: the polygon part is exact whatever the size, shape or place of the loop, and the
// result is the exact sum correctly rounded (subnormal results to the nearest multiple of
// 2^-1074, +-inf beyond the doubles). NaN for a coordinate or bulge that is not finite.
double pathArea(const Path& path);
// The same sum as m 2^exponent, |m| in [0.5, 1) rounded to 53 bits (0 and exponent 0 for no
// area): neither overflows nor underflows, and is the same m at every scale of the loop by a
// power of two (exponent moves by twice the power).
double pathAreaScaled(const Path& path, int& exponent);
// The signed areas of several loops added: one exact sum of the terms of all of them, rounded
// once as pathArea rounds one loop (a loop and a hole that nearly cancel lose nothing to the
// rounding of each). NaN for a coordinate or bulge that is not finite.
double loopsArea(const Path* const* loops, std::size_t count);
// The sign of the area (+1 counter-clockwise, -1 clockwise, 0 none) at every scale: the sign of
// the exact sum above, so for a loop of segments the sign of its exact area.
int    pathOrientation(const Path& path);
// Both from one sum: the area, and its sign in `orientation` (0 for a path that is not finite).
double pathAreaSigned(const Path& path, int& orientation);
double pathLength(const Path& path);
Box    pathBounds(const Path& path);
// The exact box of the path (exactbox.cpp; I5): each side the
// exact extreme of the path rounded outward to a double, the arcs' extremes decided exactly, so
// that a loop inside another has its box inside the other's. Arcs with |bulge| above 2^100 (not
// the form of a region's loop) are boxed as pathBounds boxes them.
Box    pathBoundsExact(const Path& path);

} // namespace detail
} // namespace camclip
