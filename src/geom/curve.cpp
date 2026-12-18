// CamClip v1. SPDX-License-Identifier: MIT

#include "geom/curve.h"

namespace camclip {
namespace detail {

// With u the unit chord, b the bulge and h half the chord: the tangent at a is u turned by
// minus half the sweep, and cos and sin of half the sweep are (1 - b^2) / (1 + b^2) and
// 2 b / (1 + b^2). The curvature is 2 b / (h (1 + b^2)).
Curve makeCurve(Point a, Point b, double bulge)
{
    Curve cv;
    const Point d = sub(b, a);
    const double c = norm(d);
    const Point u = pt(d.x / c, d.y / c);
    cv.a = a;
    cv.base = -1;
    cv.off = 0.0;
    cv.srcPath = -1;
    cv.srcSeg = -1;
    if (bulge == 0.0) {
        cv.t = u;
        cv.k = 0.0;
        cv.c = pt(0.0, 0.0);
        cv.r = 0.0;
        return cv;
    }
    double cosHalf, sinHalf;
    if (std::fabs(bulge) <= 0x1p100) {
        const double q = 1.0 + bulge * bulge;
        cosHalf = (1.0 - bulge) * (1.0 + bulge) / q;
        sinHalf = 2.0 * bulge / q;
        cv.k = 4.0 * bulge / (c * q);
    } else {
        // Near a full turn: everything divided through by the bulge, as bulge^2 would
        // overflow. (1 / b - b) / (1 / b + b) is -1 to the last place here.
        const double t = 1.0 / bulge + bulge;
        cosHalf = (1.0 / bulge - bulge) / t;
        sinHalf = 2.0 / t;
        cv.k = 4.0 / (c * t);
    }
    // Normalised once more: the product of two unit vectors is one only to three units in
    // the last place, and every distance from the curve is scaled by this length.
    const Point turned = pt(u.x * cosHalf + u.y * sinHalf, u.y * cosHalf - u.x * sinHalf);
    const double len = norm(turned);
    cv.t = pt(turned.x / len, turned.y / len);
    arcCentre(a, b, bulge, cv.c, cv.r);
    return cv;
}

Curve makeLine(Point a, Point unitTangent)
{
    Curve cv;
    cv.a = a;
    cv.t = unitTangent;
    cv.k = 0.0;
    cv.c = pt(0.0, 0.0);
    cv.r = 0.0;
    cv.base = -1;
    cv.off = 0.0;
    cv.srcPath = -1;
    cv.srcSeg = -1;
    return cv;
}

namespace {

// The gradient of f: k d - n, which is k (p - centre) for a circle. Its length is
// |p - centre| / r, and 1 for a line.
inline Point gradientOfF(const Curve& curve, Point d)
{
    return pt(curve.k * d.x + curve.t.y, curve.k * d.y - curve.t.x);
}

} // namespace

// g = 1 + 2 k f is (|p - centre| / r)^2, formed as a difference from 1: its absolute error
// is a unit in the last place of 1 wherever p is. Deep inside a circle, where g is small,
// the square root of g would turn that into a relative error of sd of up to 1e-8, so there
// |p - centre| / r is taken as the length of k d - n, whose absolute error is of the same
// size as that of g but is not magnified: sd = (|k d - n| - 1) / k.
double sd(const Curve& curve, Point p)
{
    const Point d = sub(p, curve.a);
    const double dn = cross(curve.t, d);         // d . n, n = perp(t)
    if (curve.k == 0.0)
        return -dn;                              // a line: 0 * |d|^2 could be 0 * inf
    const double f = 0.5 * kNorm2(curve.k, d) - dn;
    const double g = 1.0 + 2.0 * curve.k * f;
    // Far outside a small circle (|p - centre| / r above about 2^450) g overflows, or f
    // does; there |k d - n| is far above 1 and (|k d - n| - 1) / k has nothing to cancel.
    if (g < 0.25 || !(g <= 0x1p+900))
        return (norm(gradientOfF(curve, d)) - 1.0) / curve.k;
    return 2.0 * f / (1.0 + std::sqrt(g));
}

double sd(const Curve* curves, std::int32_t id, Point p)
{
    const Curve& cv = curves[id];
    if (cv.base >= 0)
        return sd(curves, cv.base, p) - cv.off;
    return sd(cv, p);
}

bool sdGradient(const Curve& curve, Point p, Point& gradient)
{
    const Point v = gradientOfF(curve, sub(p, curve.a));
    const double len = norm(v);
    if (!(len > 0.0)) {
        gradient = pt(0.0, 0.0);
        return false;
    }
    gradient = pt(v.x / len, v.y / len);
    return true;
}

Point projectOn(const Curve& curve, Point p)
{
    Point g;
    if (!sdGradient(curve, p, g))
        return curve.a;
    const double s = sd(curve, p);
    return pt(p.x - s * g.x, p.y - s * g.y);
}

double paramOf(const Curve& curve, Point p)
{
    const Point d = sub(p, curve.a);
    const double dt = dot(d, curve.t);
    if (curve.k == 0.0)
        return dt;
    // The angle at the centre from the anchor to p has the sine k d.t and the cosine
    // 1 - k d.n, both times |p - centre| / r. For a flat arc the angle is small and k d.t
    // carries all its digits; they would be lost if 1 were added to it first.
    const double dn = cross(curve.t, d);
    return std::atan2(curve.k * dt, 1.0 - curve.k * dn) / curve.k;
}

// a + (sin(k s) / k) t + ((1 - cos(k s)) / k) n. For a small angle x = k s both factors are
// summed from their series, which have no division by k and no cancellation.
Point pointAtParam(const Curve& curve, double s, Point* tangent)
{
    const double x = curve.k * s;
    double along, across;
    if (std::fabs(x) < 0.02) {
        const double x2 = x * x;
        along = s * (1.0 - x2 / 6.0 * (1.0 - x2 / 20.0 * (1.0 - x2 / 42.0)));
        across = s * 0.5 * x * (1.0 - x2 / 12.0 * (1.0 - x2 / 30.0 * (1.0 - x2 / 56.0)));
    } else {
        const double sh = std::sin(0.5 * x);
        along = std::sin(x) / curve.k;
        across = 2.0 * sh * sh / curve.k;
    }
    if (tangent)
        *tangent = rot(curve.t, std::cos(x), std::sin(x));
    const Point n = perp(curve.t);
    return pt(curve.a.x + along * curve.t.x + across * n.x,
              curve.a.y + along * curve.t.y + across * n.y);
}

bool offsetCurve(const Curve& base, std::int32_t baseId, double D, Curve& out)
{
    const double g = 1.0 + base.k * D;
    if (!(g > 0.0))
        return false;
    const Point n = perp(base.t);
    out.a = pt(base.a.x - D * n.x, base.a.y - D * n.y);    // the right side is -n
    out.t = base.t;
    out.k = base.k / g;
    out.c = base.c;
    out.r = base.r * g;
    out.base = baseId;
    out.off = D;
    out.srcPath = base.srcPath;
    out.srcSeg = base.srcSeg;
    return true;
}

} // namespace detail
} // namespace camclip
