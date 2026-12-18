// CamClip 1.1. SPDX-License-Identifier: MIT
//
// 3D frames and primitives (camclip/geometry3.h, docs/geometry3d.md sections 2.1, 2.2, 4, V1 to V4).

#include "camclip/geometry3.h"

#include <cmath>
#include <initializer_list>
#include <limits>

#include "core/fpenv.h"
#include "geometry3/access3.h"
#include "geometry3/exact3.h"

namespace camclip {

namespace {

using detail3::exactScaled;
using detail3::exactSign;
using detail3::term;
using detail3::Term3;

// The angular tolerance of frames and caller matrices (section 4.2 at the automatic tolerance).
constexpr double kAngleTolerance = 0x1p-32;

bool finite(double v) { return std::isfinite(v); }
bool finite(Vector3 v) { return finite(v.x) && finite(v.y) && finite(v.z); }
bool finite(Point3 p) { return finite(p.x) && finite(p.y) && finite(p.z); }
bool isZero(Vector3 v) { return v.x == 0.0 && v.y == 0.0 && v.z == 0.0; }
bool inside(double v) { return std::fabs(v) <= kDomainLimit; }     // false for NaN
bool inside(Point3 p) { return inside(p.x) && inside(p.y) && inside(p.z); }
bool inside(Vector3 v) { return inside(v.x) && inside(v.y) && inside(v.z); }

template <class T>
Result3<T> refused(Reason3 why)
{
    Result3<T> r;
    r.status = Status3::InvalidInput;
    r.reason = why;
    return r;
}

// A point of the domain: NonFinite or OutsideDomain, or None.
Reason3 pointReason(Point3 p)
{
    if (!finite(p))
        return Reason3::NonFinite;
    if (!inside(p))
        return Reason3::OutsideDomain;
    return Reason3::None;
}

// A direction: finite and not zero.
Reason3 directionReason(Vector3 v)
{
    if (!finite(v))
        return Reason3::NonFinite;
    if (isZero(v))
        return Reason3::ZeroVector;
    return Reason3::None;
}

// The exponent of the largest component (v finite, not zero): v 2^-e has its largest component
// in [1, 2). Exact for every component that stays a normal double or is scaled up.
int scaleExponent(Vector3 v)
{
    const double m = std::fmax(std::fabs(v.x), std::fmax(std::fabs(v.y), std::fabs(v.z)));
    return std::ilogb(m);
}

Vector3 scaled(Vector3 v, int e)
{
    return {std::ldexp(v.x, e), std::ldexp(v.y, e), std::ldexp(v.z, e)};
}

// sqrt of the sum of squares of a vector whose largest component is in [1, 2).
double scaledLength(Vector3 s)
{
    return std::sqrt((s.x * s.x + s.y * s.y) + s.z * s.z);
}

// The unit vector of a finite non-zero v.
Vector3 unitOf(Vector3 v)
{
    const Vector3 s = scaled(v, -scaleExponent(v));
    const double n = scaledLength(s);
    return {s.x / n, s.y / n, s.z / n};
}

// ---- Tolerances.

// The approximate extents of the box (relative error u each, no overflow inside the domain;
// for a box whose extents overflow, half of them and extra = 1).
Vector3 extents(const Box3& b, int& extra)
{
    Vector3 e{b.xmax - b.xmin, b.ymax - b.ymin, b.zmax - b.zmin};
    extra = 0;
    if (!finite(e)) {
        e = {0.5 * b.xmax - 0.5 * b.xmin, 0.5 * b.ymax - 0.5 * b.ymin, 0.5 * b.zmax - 0.5 * b.zmin};
        extra = 1;
    }
    return e;
}

// The sign of (half the diagonal of b) - 2^j, exactly: of the sum of the squared extents minus
// 2^(2 j + 2), the extents taken from the caller's doubles. -1075 <= j <= 1025.
int compareHalfDiagonal(const Box3& b, int j)
{
    Term3 t[10];
    int n = 0;
    const double lo[3] = {b.xmin, b.ymin, b.zmin}, hi[3] = {b.xmax, b.ymax, b.zmax};
    for (int i = 0; i < 3; ++i) {
        t[n++] = term(1, hi[i], hi[i]);
        t[n++] = term(-1, hi[i], lo[i], 1);
        t[n++] = term(1, lo[i], lo[i]);
    }
    if (j >= 0)
        t[n++] = term(-1, std::ldexp(1.0, j - 1), std::ldexp(1.0, j - 1), 4);
    else
        t[n++] = term(-1, std::ldexp(1.0, j + 30), std::ldexp(1.0, j + 30), -58);
    return exactSign(t, n);
}

// k with 2^(k-1) < half diagonal <= 2^k; false for a box without extent or not finite.
bool workExponent(const Box3& b, int& k)
{
    if (b.empty())
        return false;
    for (double v : {b.xmin, b.ymin, b.zmin, b.xmax, b.ymax, b.zmax}) {
        if (!finite(v))
            return false;
    }
    int extra = 0;
    const Vector3 e = extents(b, extra);
    if (isZero(e))
        return false;
    const int se = scaleExponent(e);
    const double len = scaledLength(scaled(e, -se));          // the diagonal / 2^(se + extra)
    int x = 0;
    const double f = std::frexp(len, &x);                     // len = f 2^x, f in [0.5, 1)
    const int half = x + se + extra - 1;                      // half diagonal ~ f 2^half
    if (f > 0.5 + 0x1p-40 && f < 1.0 - 0x1p-40) {
        k = half;
        return true;
    }
    // Next to a power of two: decide exactly among half - 1, half, half + 1.
    for (int j = half - 1; j <= half + 1; ++j) {
        if (compareHalfDiagonal(b, j) <= 0) {
            k = j;
            return true;
        }
    }
    k = half + 2;                                              // not reached
    return true;
}

int gridExponent(const Box3& b)
{
    double x = 0.0;
    for (double v : {b.xmin, b.ymin, b.zmin, b.xmax, b.ymax, b.zmax})
        x = std::fmax(x, std::fabs(v));
    return std::ilogb(x) - 47;
}

int largest(int a, int b, int c)
{
    const int ab = a > b ? a : b;
    return ab > c ? ab : c;
}

// The rule of section 4.1 for a box with an extent (k from workExponent): epsL, or with floor
// true epsLmin.
double ruleValue(const Box3& b, int k, bool floor)
{
    return floor ? std::ldexp(1.0, largest(k - 36, gridExponent(b), -1022))
                 : std::ldexp(1.0, largest(k - 32, gridExponent(b), -1018));
}

// epsL of any finite box (0 without an extent), for the tolerance a primitive reports.
double ruleTolerance(const Box3& b)
{
    int k = 0;
    return workExponent(b, k) ? ruleValue(b, k, false) : 0.0;
}

// A box of the domain: every coordinate finite with |x| <= 2^250 (an empty box too) and, for a
// box with an extent, a half diagonal in [2^-250, 2^250]. extent and k (M = 2^k) describe it.
Reason3 boxReason(const Box3& box, bool& extent, int& k)
{
    extent = false;
    k = 0;
    for (double v : {box.xmin, box.ymin, box.zmin, box.xmax, box.ymax, box.zmax}) {
        if (!finite(v))
            return Reason3::NonFinite;
        if (!inside(v))
            return Reason3::OutsideDomain;
    }
    if (!workExponent(box, k))                           // empty, or a box of one point
        return Reason3::None;
    if (compareHalfDiagonal(box, kDomainExponent) > 0 || compareHalfDiagonal(box, -kDomainExponent) < 0)
        return Reason3::OutsideDomain;
    extent = true;
    return Reason3::None;
}

Box3 boxOf(std::initializer_list<Point3> pts)
{
    Box3 b;
    bool first = true;
    for (const Point3& p : pts) {
        if (first) {
            b = {p.x, p.y, p.z, p.x, p.y, p.z};
            first = false;
            continue;
        }
        b.xmin = std::fmin(b.xmin, p.x);
        b.ymin = std::fmin(b.ymin, p.y);
        b.zmin = std::fmin(b.zmin, p.z);
        b.xmax = std::fmax(b.xmax, p.x);
        b.ymax = std::fmax(b.ymax, p.y);
        b.zmax = std::fmax(b.zmax, p.z);
    }
    return b;
}

// The tolerances of a primitive operation: the length tolerance of the box of its points, the
// angular tolerance of frames and matrices.
Tolerance3 primitiveTolerance(std::initializer_list<Point3> pts)
{
    Tolerance3 t;
    t.length = ruleTolerance(boxOf(pts));
    t.angle = kAngleTolerance;
    return t;
}

template <class T>
Result3<T> accepted(T value, const Tolerance3& tol)
{
    Result3<T> r;
    r.status = Status3::Ok;
    r.tolerance = tol;
    r.value = value;
    return r;
}

// ---- Matrices (row-major).

// R p, each row (r0 p.x + r1 p.y) + r2 p.z.
Vector3 rotate(const double* r, Vector3 p)
{
    return {(r[0] * p.x + r[1] * p.y) + r[2] * p.z,
            (r[3] * p.x + r[4] * p.y) + r[5] * p.z,
            (r[6] * p.x + r[7] * p.y) + r[8] * p.z};
}

Vector3 column(const double* r, int j) { return {r[j], r[3 + j], r[6 + j]}; }

void setColumn(double* r, int j, Vector3 c)
{
    r[j] = c.x;
    r[3 + j] = c.y;
    r[6 + j] = c.z;
}

// Two Gram-Schmidt passes on the columns of a nearly orthonormal matrix of positive determinant:
// x the first column normalised, y the second with its x part removed twice, normalised, z = x x y
// normalised.
void orthonormalise(double* r)
{
    const Vector3 x = unitOf(column(r, 0));
    Vector3 y = column(r, 1);
    y = y - dot(y, x) * x;
    y = y - dot(y, x) * x;
    y = unitOf(y);
    const Vector3 z = unitOf(cross(x, y));
    setColumn(r, 0, x);
    setColumn(r, 1, y);
    setColumn(r, 2, z);
}

// max |R^T R - I| in doubles, for any finite matrix. Entries beyond 2^500 are scaled by 2^-e first
// (e the exponent of the largest) and each dot product scaled back by 2^2e exactly, so a column
// product never overflows on the way: a deviation beyond the doubles is +infinity, never NaN.
double orthonormalityDeviation(const double* r)
{
    double m = 0.0;
    for (int i = 0; i < 9; ++i)
        m = std::fmax(m, std::fabs(r[i]));
    const int e = m > 0x1p500 ? std::ilogb(m) : 0;
    double s[9];
    for (int i = 0; i < 9; ++i)
        s[i] = std::ldexp(r[i], -e);
    double dev = 0.0;
    for (int i = 0; i < 3; ++i) {
        for (int j = i; j < 3; ++j) {
            const double d = std::ldexp(dot(column(s, i), column(s, j)), 2 * e) - (i == j ? 1.0 : 0.0);
            dev = std::fmax(dev, std::fabs(d));
        }
    }
    return dev;
}

// The sign of the determinant of the caller's matrix [a b c] (columns), exactly.
int determinantSign(Vector3 a, Vector3 b, Vector3 c)
{
    const Term3 t[6] = {term(1, a.x, b.y, c.z),  term(-1, a.x, b.z, c.y), term(1, a.y, b.z, c.x),
                        term(-1, a.y, b.x, c.z), term(1, a.z, b.x, c.y),  term(-1, a.z, b.y, c.x)};
    return exactSign(t, 6);
}

// Whether a x b = 0 exactly.
bool crossIsZero(Vector3 a, Vector3 b)
{
    const Term3 cx[2] = {term(1, a.y, b.z), term(-1, a.z, b.y)};
    const Term3 cy[2] = {term(1, a.z, b.x), term(-1, a.x, b.z)};
    const Term3 cz[2] = {term(1, a.x, b.y), term(-1, a.y, b.x)};
    return exactSign(cx, 2) == 0 && exactSign(cy, 2) == 0 && exactSign(cz, 2) == 0;
}

// The sign of a . b, exactly.
int dotSign(Vector3 a, Vector3 b)
{
    const Term3 t[3] = {term(1, a.x, b.x), term(1, a.y, b.y), term(1, a.z, b.z)};
    return exactSign(t, 3);
}

// The sign of n . (q - p), exactly.
int planeSign(Vector3 n, Point3 p, Point3 q)
{
    const Term3 t[6] = {term(1, n.x, q.x),  term(1, n.y, q.y),  term(1, n.z, q.z),
                        term(-1, n.x, p.x), term(-1, n.y, p.y), term(-1, n.z, p.z)};
    return exactSign(t, 6);
}

// The component of h perpendicular to n, h (n . n) - n (n . h), formed exactly from the caller's
// doubles and rounded: each component to a double at a common scale (error u relative to the
// component, or 2^-1074 relative to the largest). Not zero when n x h is not zero.
Vector3 perpendicularPart(Vector3 n, Vector3 h)
{
    const double nv[3] = {n.x, n.y, n.z}, hv[3] = {h.x, h.y, h.z};
    double m[3];
    long e[3];
    long emax = 0;
    bool any = false;
    for (int i = 0; i < 3; ++i) {
        Term3 t[6];
        for (int k = 0; k < 3; ++k) {
            t[k] = term(1, hv[i], nv[k], nv[k]);
            t[3 + k] = term(-1, nv[i], nv[k], hv[k]);
        }
        exactScaled(t, 6, m[i], e[i]);
        if (m[i] != 0.0 && (!any || e[i] > emax)) {
            emax = e[i];
            any = true;
        }
    }
    double c[3];
    for (int i = 0; i < 3; ++i) {
        const long d = e[i] - emax;
        c[i] = m[i] == 0.0 ? 0.0 : std::ldexp(m[i], d < -2000 ? -2000 : static_cast<int>(d));
    }
    return {c[0], c[1], c[2]};
}

Frame3 buildFrame(Point3 origin, Vector3 normal, Vector3 hint)
{
    const Vector3 z = unitOf(normal);
    Vector3 x = unitOf(perpendicularPart(normal, hint));
    x = unitOf(x - dot(x, z) * z);
    const Vector3 y = unitOf(cross(z, x));
    return Frame3Access::make(origin, x, y, z);
}

} // namespace

// ---- Vectors.

double norm(Vector3 v) noexcept
{
    const detail::ExtendedPrecision precision;
    if (!finite(v))
        return std::fabs(v.x) + std::fabs(v.y) + std::fabs(v.z);   // infinite or NaN
    if (isZero(v))
        return 0.0;
    const int e = scaleExponent(v);
    return std::ldexp(scaledLength(scaled(v, -e)), e);
}

double distance(Point3 a, Point3 b) noexcept
{
    return norm(a - b);
}

Result3<Vector3> unitVector(Vector3 v)
{
    const detail::ExtendedPrecision precision;
    const Reason3 why = directionReason(v);
    if (why != Reason3::None)
        return refused<Vector3>(why);
    Tolerance3 tol;
    tol.angle = kAngleTolerance;
    return accepted(unitOf(v), tol);
}

// ---- Tolerances and boxes.

Result3<double> tolerance3(const Box3& box)
{
    const detail::ExtendedPrecision precision;
    bool extent = false;
    int k = 0;
    const Reason3 why = boxReason(box, extent, k);
    if (why != Reason3::None)
        return refused<double>(why);
    Tolerance3 t;
    t.length = extent ? ruleValue(box, k, false) : 0.0;
    return accepted(t.length, t);
}

Result3<double> minTolerance3(const Box3& box)
{
    const detail::ExtendedPrecision precision;
    bool extent = false;
    int k = 0;
    const Reason3 why = boxReason(box, extent, k);
    if (why != Reason3::None)
        return refused<double>(why);
    Tolerance3 t;
    t.length = extent ? ruleValue(box, k, true) : 0.0;
    return accepted(t.length, t);
}

Result3<Tolerance3> tolerances3(const Box3& box, const Options3& opt)
{
    const detail::ExtendedPrecision precision;
    if (!(opt.eps == 0.0 || (opt.eps >= kDomainFloor && opt.eps <= kDomainLimit)))
        return refused<Tolerance3>(std::isfinite(opt.eps) ? Reason3::OutsideDomain : Reason3::NonFinite);
    bool extent = false;
    int k = 0;
    const Reason3 why = boxReason(box, extent, k);
    if (why != Reason3::None)
        return refused<Tolerance3>(why);
    Tolerance3 t;
    if (!extent) {                                       // empty or one point: no extent
        t.length = opt.eps;
        return accepted(t, t);
    }
    t.length = opt.eps == 0.0 ? ruleValue(box, k, false) : std::fmax(opt.eps, ruleValue(box, k, true));
    const double m = std::ldexp(1.0, k);
    const double e = opt.eps == 0.0 ? std::ldexp(1.0, k - 32) : std::fmax(opt.eps, std::ldexp(1.0, k - 36));
    t.angle = std::fmin(e / m, 0x1p-16);
    return accepted(t, t);
}

Result3<Box3> bounds3(const std::vector<Point3>& points)
{
    const detail::ExtendedPrecision precision;
    Box3 b;
    bool first = true;
    for (const Point3& p : points) {
        const Reason3 why = pointReason(p);
        if (why != Reason3::None)
            return refused<Box3>(why);
        if (first) {
            b = {p.x, p.y, p.z, p.x, p.y, p.z};
            first = false;
            continue;
        }
        b.xmin = std::fmin(b.xmin, p.x);
        b.ymin = std::fmin(b.ymin, p.y);
        b.zmin = std::fmin(b.zmin, p.z);
        b.xmax = std::fmax(b.xmax, p.x);
        b.ymax = std::fmax(b.ymax, p.y);
        b.zmax = std::fmax(b.zmax, p.z);
    }
    Tolerance3 t;
    t.length = ruleTolerance(b);
    return accepted(b, t);
}

Result3<Box3> bounds3(const Line3& line)
{
    return bounds3(std::vector<Point3>{line.a, line.b});
}

// ---- Exact predicates.

Result3<bool> parallel(Vector3 a, Vector3 b)
{
    const detail::ExtendedPrecision precision;
    Reason3 why = directionReason(a);
    if (why == Reason3::None)
        why = directionReason(b);
    if (why != Reason3::None)
        return refused<bool>(why);
    return accepted(crossIsZero(a, b), Tolerance3());
}

Result3<int> handedness(Vector3 x, Vector3 y, Vector3 z)
{
    const detail::ExtendedPrecision precision;
    if (!finite(x) || !finite(y) || !finite(z))
        return refused<int>(Reason3::NonFinite);
    return accepted(determinantSign(x, y, z), Tolerance3());
}

namespace {

Reason3 planeReason(const Plane3& plane)
{
    const Reason3 why = pointReason(plane.point);
    return why != Reason3::None ? why : directionReason(plane.normal);
}

} // namespace

Result3<int> sideOf(const Plane3& plane, Point3 q)
{
    const detail::ExtendedPrecision precision;
    Reason3 why = planeReason(plane);
    if (why == Reason3::None)
        why = pointReason(q);
    if (why != Reason3::None)
        return refused<int>(why);
    Tolerance3 t;
    t.length = ruleTolerance(boxOf({plane.point, q}));
    return accepted(planeSign(plane.normal, plane.point, q), t);
}

Result3<PlaneRelation3> relation(const Plane3& a, const Plane3& b)
{
    const detail::ExtendedPrecision precision;
    Reason3 why = planeReason(a);
    if (why == Reason3::None)
        why = planeReason(b);
    if (why != Reason3::None)
        return refused<PlaneRelation3>(why);
    Tolerance3 t;
    t.length = ruleTolerance(boxOf({a.point, b.point}));
    if (!crossIsZero(a.normal, b.normal))
        return accepted(PlaneRelation3::Crossing, t);
    const bool same = dotSign(a.normal, b.normal) > 0;
    const bool on = planeSign(b.normal, b.point, a.point) == 0;
    if (on)
        return accepted(same ? PlaneRelation3::Coincident : PlaneRelation3::CoincidentOpposite, t);
    return accepted(same ? PlaneRelation3::Parallel : PlaneRelation3::AntiParallel, t);
}

Result3<LineRelation3> relation(const Line3& line, const Plane3& plane)
{
    const detail::ExtendedPrecision precision;
    Reason3 why = planeReason(plane);
    if (why == Reason3::None)
        why = pointReason(line.a);
    if (why == Reason3::None)
        why = pointReason(line.b);
    if (why != Reason3::None)
        return refused<LineRelation3>(why);
    Tolerance3 t;
    t.length = ruleTolerance(boxOf({plane.point, line.a, line.b}));
    const Vector3 n = plane.normal;
    const int sa = planeSign(n, plane.point, line.a);
    const int sb = planeSign(n, plane.point, line.b);
    if (sa == 0 && sb == 0)
        return accepted(LineRelation3::InPlane, t);
    if (planeSign(n, line.a, line.b) == 0)                 // n . (b - a) = 0
        return accepted(LineRelation3::Parallel, t);
    if (sa * sb <= 0)
        return accepted(LineRelation3::Crossing, t);
    return accepted(LineRelation3::Missing, t);
}

Result3<double> signedDistance(const Plane3& plane, Point3 q)
{
    const detail::ExtendedPrecision precision;
    Reason3 why = planeReason(plane);
    if (why == Reason3::None)
        why = pointReason(q);
    if (why != Reason3::None)
        return refused<double>(why);
    const Vector3 n = unitOf(plane.normal);
    Tolerance3 t;
    t.length = ruleTolerance(boxOf({plane.point, q}));
    t.angle = kAngleTolerance;
    return accepted(dot(n, q - plane.point), t);
}

// ---- Rigid transforms.

RigidTransform3::RigidTransform3() noexcept : m_r{1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0}, m_t{} {}

bool operator==(const RigidTransform3& a, const RigidTransform3& b) noexcept
{
    for (int i = 0; i < 9; ++i) {
        if (!(a.m_r[i] == b.m_r[i]))
            return false;
    }
    return a.m_t == b.m_t;
}

Result3<RigidTransform3> translation3(Vector3 t)
{
    const detail::ExtendedPrecision precision;
    if (!finite(t))
        return refused<RigidTransform3>(Reason3::NonFinite);
    if (!inside(t))
        return refused<RigidTransform3>(Reason3::OutsideDomain);
    const double id[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
    return accepted(RigidTransform3Access::make(id, t), primitiveTolerance({Point3{t.x, t.y, t.z}}));
}

Result3<RigidTransform3> rotation3(Vector3 axis, double angle, Point3 about)
{
    const detail::ExtendedPrecision precision;
    Reason3 why = directionReason(axis);
    if (why == Reason3::None && !finite(angle))
        why = Reason3::NonFinite;
    if (why == Reason3::None)
        why = pointReason(about);
    if (why != Reason3::None)
        return refused<RigidTransform3>(why);
    const Vector3 a = unitOf(axis);
    const double c = std::cos(angle), s = std::sin(angle), h = std::sin(0.5 * angle);
    const double v = 2.0 * h * h;                       // 1 - cos, without cancellation
    double r[9] = {c + v * a.x * a.x,       v * a.x * a.y - s * a.z, v * a.x * a.z + s * a.y,
                   v * a.y * a.x + s * a.z, c + v * a.y * a.y,       v * a.y * a.z - s * a.x,
                   v * a.z * a.x - s * a.y, v * a.z * a.y + s * a.x, c + v * a.z * a.z};
    orthonormalise(r);
    const Vector3 ra = rotate(r, Vector3{about.x, about.y, about.z});
    const Vector3 t{about.x - ra.x, about.y - ra.y, about.z - ra.z};
    if (!inside(t))
        return refused<RigidTransform3>(Reason3::OutsideDomain);
    return accepted(RigidTransform3Access::make(r, t), primitiveTolerance({about, Point3{t.x, t.y, t.z}}));
}

Result3<RigidTransform3> rigidTransform3(const double rowMajor[9], Vector3 t, double* deviation)
{
    const detail::ExtendedPrecision precision;
    double r[9];
    bool fin = finite(t);
    for (int i = 0; i < 9; ++i) {
        r[i] = rowMajor[i];
        fin = fin && finite(r[i]);
    }
    const double dev = fin ? orthonormalityDeviation(r) : std::numeric_limits<double>::quiet_NaN();
    if (deviation)
        *deviation = dev;
    if (!fin)
        return refused<RigidTransform3>(Reason3::NonFinite);
    if (!inside(t))
        return refused<RigidTransform3>(Reason3::OutsideDomain);
    const int det = determinantSign(column(r, 0), column(r, 1), column(r, 2));
    if (det == 0)
        return refused<RigidTransform3>(Reason3::CollinearAxes);
    if (det < 0)
        return refused<RigidTransform3>(Reason3::LeftHanded);
    if (!(dev <= kAngleTolerance))
        return refused<RigidTransform3>(Reason3::NotOrthonormal);
    orthonormalise(r);
    return accepted(RigidTransform3Access::make(r, t), primitiveTolerance({Point3{t.x, t.y, t.z}}));
}

Result3<RigidTransform3> compose(const RigidTransform3& a, const RigidTransform3& b)
{
    const detail::ExtendedPrecision precision;
    const double* ra = RigidTransform3Access::r(a);
    const double* rb = RigidTransform3Access::r(b);
    double r[9];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j)
            r[3 * i + j] = (ra[3 * i] * rb[j] + ra[3 * i + 1] * rb[3 + j]) + ra[3 * i + 2] * rb[6 + j];
    }
    orthonormalise(r);
    const Vector3 t = rotate(ra, b.translation()) + a.translation();
    if (!inside(t))
        return refused<RigidTransform3>(Reason3::OutsideDomain);
    const Vector3 ta = a.translation(), tb = b.translation();
    return accepted(RigidTransform3Access::make(r, t),
                    primitiveTolerance({Point3{ta.x, ta.y, ta.z}, Point3{tb.x, tb.y, tb.z}, Point3{t.x, t.y, t.z}}));
}

Result3<RigidTransform3> inverse(const RigidTransform3& x)
{
    const detail::ExtendedPrecision precision;
    const double* r = RigidTransform3Access::r(x);
    const double rt[9] = {r[0], r[3], r[6], r[1], r[4], r[7], r[2], r[5], r[8]};
    const Vector3 t = -rotate(rt, x.translation());
    if (!inside(t))
        return refused<RigidTransform3>(Reason3::OutsideDomain);
    const Vector3 tx = x.translation();
    return accepted(RigidTransform3Access::make(rt, t),
                    primitiveTolerance({Point3{tx.x, tx.y, tx.z}, Point3{t.x, t.y, t.z}}));
}

Result3<Point3> apply(const RigidTransform3& x, Point3 p)
{
    const detail::ExtendedPrecision precision;
    const Reason3 why = pointReason(p);
    if (why != Reason3::None)
        return refused<Point3>(why);
    const Vector3 v = rotate(RigidTransform3Access::r(x), Vector3{p.x, p.y, p.z});
    const Vector3 t = x.translation();
    const Point3 q{v.x + t.x, v.y + t.y, v.z + t.z};
    if (!inside(q))
        return refused<Point3>(Reason3::OutsideDomain);
    return accepted(q, primitiveTolerance({p, q, Point3{t.x, t.y, t.z}}));
}

Result3<Vector3> apply(const RigidTransform3& x, Vector3 v)
{
    const detail::ExtendedPrecision precision;
    if (!finite(v))
        return refused<Vector3>(Reason3::NonFinite);
    if (!inside(v))
        return refused<Vector3>(Reason3::OutsideDomain);
    const Vector3 w = rotate(RigidTransform3Access::r(x), v);
    if (!inside(w))
        return refused<Vector3>(Reason3::OutsideDomain);
    return accepted(w, primitiveTolerance({Point3{v.x, v.y, v.z}, Point3{w.x, w.y, w.z}}));
}

// ---- Frames.

Frame3::Frame3() noexcept : m_o{}, m_x{1.0, 0.0, 0.0}, m_y{0.0, 1.0, 0.0}, m_z{0.0, 0.0, 1.0} {}

bool operator==(const Frame3& a, const Frame3& b) noexcept
{
    return a.m_o == b.m_o && a.m_x == b.m_x && a.m_y == b.m_y && a.m_z == b.m_z;
}

RigidTransform3 Frame3::toWorld() const noexcept
{
    const double r[9] = {m_x.x, m_y.x, m_z.x, m_x.y, m_y.y, m_z.y, m_x.z, m_y.z, m_z.z};
    return RigidTransform3Access::make(r, Vector3{m_o.x, m_o.y, m_o.z});
}

Result3<RigidTransform3> Frame3::toLocal() const
{
    const detail::ExtendedPrecision precision;
    const double r[9] = {m_x.x, m_x.y, m_x.z, m_y.x, m_y.y, m_y.z, m_z.x, m_z.y, m_z.z};
    const Vector3 t = -rotate(r, Vector3{m_o.x, m_o.y, m_o.z});
    if (!inside(t))
        return refused<RigidTransform3>(Reason3::OutsideDomain);
    return accepted(RigidTransform3Access::make(r, t), primitiveTolerance({m_o, Point3{t.x, t.y, t.z}}));
}

Result3<Frame3> makeFrame(Point3 origin, Vector3 normal, Vector3 xHint)
{
    const detail::ExtendedPrecision precision;
    Reason3 why = pointReason(origin);
    if (why == Reason3::None)
        why = directionReason(normal);
    if (why == Reason3::None)
        why = directionReason(xHint);
    if (why != Reason3::None)
        return refused<Frame3>(why);
    if (crossIsZero(normal, xHint))
        return refused<Frame3>(Reason3::CollinearAxes);
    return accepted(buildFrame(origin, normal, xHint), primitiveTolerance({origin}));
}

Result3<Frame3> makeFrame(Point3 origin, Vector3 x, Vector3 y, Vector3 z)
{
    const detail::ExtendedPrecision precision;
    Reason3 why = pointReason(origin);
    for (Vector3 v : {x, y, z}) {
        if (why == Reason3::None)
            why = directionReason(v);
    }
    if (why != Reason3::None)
        return refused<Frame3>(why);
    const int det = determinantSign(x, y, z);
    if (det == 0)
        return refused<Frame3>(Reason3::CollinearAxes);
    if (det < 0)
        return refused<Frame3>(Reason3::LeftHanded);
    const Vector3 ux = unitOf(x), uy = unitOf(y), uz = unitOf(z);
    if (!(std::fabs(dot(ux, uy)) <= kAngleTolerance && std::fabs(dot(uy, uz)) <= kAngleTolerance &&
          std::fabs(dot(uz, ux)) <= kAngleTolerance))
        return refused<Frame3>(Reason3::NotOrthonormal);
    return accepted(buildFrame(origin, z, x), primitiveTolerance({origin}));
}

Result3<Point3> lift(const Frame3& f, Point3 local)
{
    const detail::ExtendedPrecision precision;
    const Reason3 why = pointReason(local);
    if (why != Reason3::None)
        return refused<Point3>(why);
    const Vector3 x = f.xAxis(), y = f.yAxis(), z = f.zAxis();
    const Vector3 v{(local.x * x.x + local.y * y.x) + local.z * z.x,
                    (local.x * x.y + local.y * y.y) + local.z * z.y,
                    (local.x * x.z + local.y * y.z) + local.z * z.z};
    const Point3 w = f.origin() + v;
    if (!inside(w))
        return refused<Point3>(Reason3::OutsideDomain);
    return accepted(w, primitiveTolerance({local, w, f.origin()}));
}

Result3<Vector3> lift(const Frame3& f, Vector3 local)
{
    const detail::ExtendedPrecision precision;
    if (!finite(local))
        return refused<Vector3>(Reason3::NonFinite);
    if (!inside(local))
        return refused<Vector3>(Reason3::OutsideDomain);
    const Vector3 x = f.xAxis(), y = f.yAxis(), z = f.zAxis();
    const Vector3 v{(local.x * x.x + local.y * y.x) + local.z * z.x,
                    (local.x * x.y + local.y * y.y) + local.z * z.y,
                    (local.x * x.z + local.y * y.z) + local.z * z.z};
    if (!inside(v))
        return refused<Vector3>(Reason3::OutsideDomain);
    return accepted(v, primitiveTolerance({Point3{local.x, local.y, local.z}, Point3{v.x, v.y, v.z}}));
}

Result3<Point3> project(const Frame3& f, Point3 world)
{
    const detail::ExtendedPrecision precision;
    const Reason3 why = pointReason(world);
    if (why != Reason3::None)
        return refused<Point3>(why);
    const Vector3 d = world - f.origin();
    const Point3 q{dot(f.xAxis(), d), dot(f.yAxis(), d), dot(f.zAxis(), d)};
    if (!inside(q))
        return refused<Point3>(Reason3::OutsideDomain);
    return accepted(q, primitiveTolerance({world, q, f.origin()}));
}

Result3<Vector3> project(const Frame3& f, Vector3 world)
{
    const detail::ExtendedPrecision precision;
    if (!finite(world))
        return refused<Vector3>(Reason3::NonFinite);
    if (!inside(world))
        return refused<Vector3>(Reason3::OutsideDomain);
    const Vector3 q{dot(f.xAxis(), world), dot(f.yAxis(), world), dot(f.zAxis(), world)};
    if (!inside(q))
        return refused<Vector3>(Reason3::OutsideDomain);
    return accepted(q, primitiveTolerance({Point3{world.x, world.y, world.z}, Point3{q.x, q.y, q.z}}));
}

} // namespace camclip
