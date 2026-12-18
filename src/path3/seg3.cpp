// CamClip 1.1. SPDX-License-Identifier: MIT
//
// One Segment3: builders, derived values, evaluation, tangent, length, boxes, reversal, split,
// trim and join (camclip/path3.h; docs/geometry3d.md section 2.3, V6 to V9).

#include "path3/seg3.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "core/fpenv.h"
#include "geometry3/exact3.h"

namespace camclip {

using detail3::term;
using detail3::Term3;

// ---- Segment3.

Segment3::Segment3() noexcept = default;

Point3 Segment3::centre() const noexcept
{
    if (m_kind == SegmentKind3::Line)
        return m_s;
    const detail3::UVW s = detail3::toUVW(m_s, m_axis);
    return detail3::fromUVW(detail3::UVW{m_cu, m_cv, s.w}, m_axis);
}

Point3 Segment3::anchor() const noexcept
{
    if (m_kind == SegmentKind3::Line)
        return m_s;
    const detail3::UVW s = detail3::toUVW(m_s, m_axis);
    return detail3::fromUVW(detail3::UVW{m_au, m_av, s.w}, m_axis);
}

namespace {

bool sameBits(double a, double b)
{
    // Equal doubles with equal signs (0 and -0 differ), as stored.
    return a == b && std::signbit(a) == std::signbit(b);
}
bool sameBits(Point3 a, Point3 b) { return sameBits(a.x, b.x) && sameBits(a.y, b.y) && sameBits(a.z, b.z); }

bool sameTag(const Tag& a, const Tag& b)
{
    return a.path == b.path && a.seg == b.seg && a.user == b.user && a.kind == b.kind && a.flags == b.flags &&
           a.reserved == b.reserved;
}

} // namespace

bool operator==(const Segment3& a, const Segment3& b) noexcept
{
    return a.m_kind == b.m_kind && sameBits(a.m_s, b.m_s) && sameBits(a.m_e, b.m_e) && sameBits(a.m_cu, b.m_cu) &&
           sameBits(a.m_cv, b.m_cv) && sameBits(a.m_au, b.m_au) && sameBits(a.m_av, b.m_av) &&
           a.m_turns == b.m_turns && a.m_axis == b.m_axis && a.m_dir == b.m_dir && a.m_hasBulge == b.m_hasBulge &&
           sameBits(a.m_bulge, b.m_bulge) && sameTag(a.m_tag, b.m_tag);
}

namespace detail3 {

namespace {

bool finite(Point3 p) { return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z); }
bool inside(double v) { return std::fabs(v) <= kDomainLimit; }
bool inside(Point3 p) { return inside(p.x) && inside(p.y) && inside(p.z); }

double ulpOf(double x)
{
    x = std::fabs(x);
    if (!(x >= 0x1p-1022))
        return 0x1p-1074;
    return std::ldexp(1.0, std::ilogb(x) - 52);
}

double maxAbs(Point3 p) { return std::fmax(std::fabs(p.x), std::fmax(std::fabs(p.y), std::fabs(p.z))); }
double maxAbs(const UVW& p) { return std::fmax(std::fabs(p.u), std::fmax(std::fabs(p.v), std::fabs(p.w))); }

// a b = p + e exactly (Dekker; no fused multiply-add).
void twoProduct(double a, double b, double& p, double& e)
{
    p = a * b;
    const double sa = 134217729.0 * a, sb = 134217729.0 * b;
    const double ah = sa - (sa - a), al = a - ah;
    const double bh = sb - (sb - b), bl = b - bh;
    e = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
}

} // namespace

double planeNorm(double x, double y) { return norm(Vector3{x, y, 0.0}); }

double squaresDifference(double cu, double cv, double pu, double pv, double qu, double qv)
{
    const Term3 t[8] = {term(1, pu, pu),     term(-1, pu, cu, 1), term(1, pv, pv),     term(-1, pv, cv, 1),
                        term(-1, qu, qu),    term(1, qu, cu, 1),  term(-1, qv, qv),    term(1, qv, cv, 1)};
    return roundedSum(t, 8);
}

namespace {

void crossTerms(double cu, double cv, double pu, double pv, double qu, double qv, Term3* t)
{
    // (p - c) x (q - c) = pu qv - pu cv - cu qv - pv qu + pv cu + cv qu (cu cv cancels).
    t[0] = term(1, pu, qv);
    t[1] = term(-1, pu, cv);
    t[2] = term(-1, cu, qv);
    t[3] = term(-1, pv, qu);
    t[4] = term(1, pv, cu);
    t[5] = term(1, cv, qu);
}

void dotTerms(double cu, double cv, double pu, double pv, double qu, double qv, Term3* t)
{
    t[0] = term(1, pu, qu);
    t[1] = term(-1, pu, cu);
    t[2] = term(-1, cu, qu);
    t[3] = term(1, cu, cu);
    t[4] = term(1, pv, qv);
    t[5] = term(-1, pv, cv);
    t[6] = term(-1, cv, qv);
    t[7] = term(1, cv, cv);
}

} // namespace

int crossSign(double cu, double cv, double pu, double pv, double qu, double qv)
{
    Term3 t[6];
    crossTerms(cu, cv, pu, pv, qu, qv, t);
    return exactSign(t, 6);
}

int dotSign(double cu, double cv, double pu, double pv, double qu, double qv)
{
    Term3 t[8];
    dotTerms(cu, cv, pu, pv, qu, qv, t);
    return exactSign(t, 8);
}

double crossRounded(double cu, double cv, double pu, double pv, double qu, double qv)
{
    Term3 t[6];
    crossTerms(cu, cv, pu, pv, qu, qv, t);
    return roundedSum(t, 6);
}

double dotRounded(double cu, double cv, double pu, double pv, double qu, double qv)
{
    Term3 t[8];
    dotTerms(cu, cv, pu, pv, qu, qv, t);
    return roundedSum(t, 8);
}

int angleClass(int dir, double cu, double cv, double pu, double pv, double qu, double qv)
{
    const int cs = crossSign(cu, cv, pu, pv, qu, qv);
    if (cs == 0)
        return dotSign(cu, cv, pu, pv, qu, qv) > 0 ? 0 : 2;
    return dir * cs > 0 ? 1 : 3;
}

double turnAngle(int dir, double cu, double cv, double pu, double pv, double qu, double qv, int& cls)
{
    cls = angleClass(dir, cu, cv, pu, pv, qu, qv);
    if (cls == 0)
        return 0.0;
    if (cls == 2)
        return kPi;
    const double cr = dir * crossRounded(cu, cv, pu, pv, qu, qv);
    const double dt = dotRounded(cu, cv, pu, pv, qu, qv);
    double a = std::atan2(cr, dt);
    if (cls == 3)
        a += kTwoPi;
    if (!(a > 0.0))
        a = std::numeric_limits<double>::denorm_min();
    return a;
}

bool angleGreater(int dir, double cu, double cv, double pu, double pv, double q1u, double q1v, double q2u,
                  double q2v)
{
    const int c1 = angleClass(dir, cu, cv, pu, pv, q1u, q1v);
    const int c2 = angleClass(dir, cu, cv, pu, pv, q2u, q2v);
    if (c1 != c2)
        return c1 > c2;
    if (c1 == 0 || c1 == 2)
        return false;
    return dir * crossSign(cu, cv, q1u, q1v, q2u, q2v) < 0;
}

bool makeGeom(const Segment3& s, Geom& g, Reason3& why)
{
    why = Reason3::None;
    const Point3 ps = s.start(), pe = s.end();
    if (!finite(ps) || !finite(pe)) {
        why = Reason3::NonFinite;
        return false;
    }
    if (!inside(ps) || !inside(pe)) {
        why = Reason3::OutsideDomain;
        return false;
    }
    g = Geom();
    if (s.kind() == SegmentKind3::Line) {
        g.line = true;
        g.axis = Axis3::Z;
        g.S = toUVW(ps, Axis3::Z);
        g.E = toUVW(pe, Axis3::Z);
        if (ps == pe) {
            why = Reason3::ZeroLength;
            return false;
        }
        g.d = {g.E.u - g.S.u, g.E.v - g.S.v, g.E.w - g.S.w};
        g.len = norm(Vector3{g.d.u, g.d.v, g.d.w});
        return true;
    }
    g.line = false;
    g.axis = s.axis();
    g.dir = s.direction();
    g.k = s.turns();
    g.cu = Segment3Access::cu(s);
    g.cv = Segment3Access::cv(s);
    g.au = Segment3Access::au(s);
    g.av = Segment3Access::av(s);
    for (double v : {g.cu, g.cv, g.au, g.av}) {
        if (!std::isfinite(v)) {
            why = Reason3::NonFinite;
            return false;
        }
        if (!inside(v)) {
            why = Reason3::OutsideDomain;
            return false;
        }
    }
    if (g.k < 0 || g.k >= kMaxTurns3) {
        why = Reason3::TooManyTurns;
        return false;
    }
    if (g.dir != 1 && g.dir != -1) {
        why = Reason3::ZeroRadius;
        return false;
    }
    g.S = toUVW(ps, g.axis);
    g.E = toUVW(pe, g.axis);
    if ((g.au == g.cu && g.av == g.cv) || (g.S.u == g.cu && g.S.v == g.cv) || (g.E.u == g.cu && g.E.v == g.cv)) {
        why = Reason3::ZeroRadius;
        return false;
    }
    g.dSu = g.S.u - g.cu;
    g.dSv = g.S.v - g.cv;
    g.rS = planeNorm(g.dSu, g.dSv);
    g.dEu = g.E.u - g.cu;
    g.dEv = g.E.v - g.cv;
    g.rE = planeNorm(g.dEu, g.dEv);
    g.Xu = g.dSu / g.rS;
    g.Xv = g.dSv / g.rS;
    g.Yu = -g.dir * g.Xv;
    g.Yv = g.dir * g.Xu;
    g.R = planeNorm(g.au - g.cu, g.av - g.cv);
    g.muS = squaresDifference(g.cu, g.cv, g.au, g.av, g.S.u, g.S.v) / (g.R + g.rS);
    g.muE = squaresDifference(g.cu, g.cv, g.au, g.av, g.E.u, g.E.v) / (g.R + g.rE);
    g.beta = turnAngle(g.dir, g.cu, g.cv, g.S.u, g.S.v, g.E.u, g.E.v, g.qE);
    g.Theta = g.beta + kTwoPi * g.k;
    g.h = g.E.w - g.S.w;
    if (g.qE == 0 && g.k == 0) {
        // A sweep of 0 is a line (canonical form): not a valid arc.
        why = Reason3::ZeroLength;
        return false;
    }
    return true;
}

double reducedAngle(const Geom& g, double t)
{
    if (g.k == 0)
        return g.beta * t;
    double p = 0.0, e = 0.0;
    twoProduct(static_cast<double>(g.k), t, p, e);
    const double fl = std::floor(p);
    double fr = (p - fl) + e;
    if (fr < 0.0)
        fr += 1.0;
    else if (fr >= 1.0)
        fr -= 1.0;
    return kTwoPi * fr + g.beta * t;
}

UVW evalLocal(const Geom& g, double t)
{
    if (g.line) {
        if (t <= 0.5)
            return {g.S.u + t * g.d.u, g.S.v + t * g.d.v, g.S.w + t * g.d.w};
        const double r = 1.0 - t;
        return {g.E.u - r * g.d.u, g.E.v - r * g.d.v, g.E.w - r * g.d.w};
    }
    if (t == 0.0 && g.muS == 0.0)
        return g.S;
    if (t == 1.0 && g.muE == 0.0)
        return g.E;
    const double psi = reducedAngle(g, t);
    const double s = std::sin(psi);
    const double half = std::sin(0.5 * psi);
    const double c2 = 2.0 * (half * half);
    const double m = g.muS - g.R * c2;
    const double rs = g.R * s;
    UVW p;
    p.u = g.S.u + (m * g.Xu + rs * g.Yu);
    p.v = g.S.v + (m * g.Xv + rs * g.Yv);
    p.w = t <= 0.5 ? g.S.w + t * g.h : g.E.w - (1.0 - t) * g.h;
    return p;
}

double evalBoundLocal(const Geom& g, const UVW& p)
{
    if (g.line)
        return 4.0 * kU * g.len + ulpOf(std::fmax(maxAbs(p), std::fmax(maxAbs(g.S), maxAbs(g.E)))) + 0x1p-1060;
    return 256.0 * kU * (std::fabs(g.muS) + g.R * std::fmin(g.Theta, 2.0) + std::fabs(g.h)) +
           ulpOf(std::fmax(maxAbs(p), std::fmax(maxAbs(g.S), maxAbs(g.E)))) + 0x1p-1060;
}

UVW tangentLocal(const Geom& g, double t)
{
    if (g.line)
        return g.d;
    const double psi = reducedAngle(g, t);
    const double s = std::sin(psi), c = std::cos(psi);
    const double rt = g.R * g.Theta;
    return {rt * (c * g.Yu - s * g.Xu), rt * (c * g.Yv - s * g.Xv), g.h};
}

Point3 liftPoint(const Frame3& f, Point3 q)
{
    const Vector3 x = f.xAxis(), y = f.yAxis(), z = f.zAxis();
    const Vector3 v{(q.x * x.x + q.y * y.x) + q.z * z.x, (q.x * x.y + q.y * y.y) + q.z * z.y,
                    (q.x * x.z + q.y * y.z) + q.z * z.z};
    return f.origin() + v;
}

Vector3 liftVector(const Frame3& f, Vector3 q)
{
    const Vector3 x = f.xAxis(), y = f.yAxis(), z = f.zAxis();
    return {(q.x * x.x + q.y * y.x) + q.z * z.x, (q.x * x.y + q.y * y.y) + q.z * z.y,
            (q.x * x.z + q.y * y.z) + q.z * z.z};
}

double liftBound(const Frame3& f, Point3 local, Point3 world)
{
    if (f == Frame3())
        return 0.0;
    const double D = norm(Vector3{local.x, local.y, local.z});
    const double X = std::fmax(maxAbs(local), std::fmax(maxAbs(world), maxAbs(f.origin())));
    return 6.0 * kU * D + ulpOf(X) + 0x1p-1072;
}

Point3 evalWorld(const Geom& g, const Frame3& f, double t, double& bound)
{
    const UVW q = evalLocal(g, t);
    const Point3 local = fromUVW(q, g.axis);
    const Point3 world = f == Frame3() ? local : liftPoint(f, local);
    bound = (1.0 + 0x1p-40) * evalBoundLocal(g, q) + liftBound(f, local, world);
    return world;
}

Box3 unite(const Box3& a, const Box3& b)
{
    if (a.empty())
        return b;
    if (b.empty())
        return a;
    return {std::fmin(a.xmin, b.xmin), std::fmin(a.ymin, b.ymin), std::fmin(a.zmin, b.zmin),
            std::fmax(a.xmax, b.xmax), std::fmax(a.ymax, b.ymax), std::fmax(a.zmax, b.zmax)};
}

namespace {

double coord(Point3 p, int i) { return i == 0 ? p.x : (i == 1 ? p.y : p.z); }
double coord(Vector3 p, int i) { return i == 0 ? p.x : (i == 1 ? p.y : p.z); }

struct Extent {
    double lo = HUGE_VAL, hi = -HUGE_VAL;
    void add(double v, double b)
    {
        lo = std::fmin(lo, v - b);
        hi = std::fmax(hi, v + b);
    }
};

} // namespace

bool segmentBox(const Geom& g, const Frame3& f, Box3& box)
{
    Extent ext[3];
    double b0 = 0.0, b1 = 0.0;
    const Point3 p0 = evalWorld(g, f, 0.0, b0);
    const Point3 p1 = evalWorld(g, f, 1.0, b1);
    double endAllowance[3] = {0.0, 0.0, 0.0};
    if (!g.line) {
        const Vector3 X = liftVector(f, vecFromUVW(UVW{g.Xu, g.Xv, 0.0}, g.axis));
        const Vector3 Y = liftVector(f, vecFromUVW(UVW{g.Yu, g.Yv, 0.0}, g.axis));
        const Vector3 N = liftVector(f, vecFromUVW(UVW{0.0, 0.0, 1.0}, g.axis));
        const double slope = g.h / g.Theta;
        for (int i = 0; i < 3; ++i) {
            const double a = g.R * coord(X, i), b = g.R * coord(Y, i), e = slope * coord(N, i);
            const double rho = std::hypot(a, b);
            if (!(rho > 0.0))
                continue;
            // Errors of a and b (absolute, against R) and of e; the stationary angles
            // -phi +- acos(q) + 2 pi j, q = -e / rho, enclosed within dpsi.
            const double da = 32.0 * kU * g.R;
            const double q = -e / rho;
            const double dq = (32.0 * kU * std::fabs(e) + 2.0 * da * std::fabs(q)) / rho + 4.0 * kU * std::fabs(q);
            if (!(std::fabs(q) <= 1.0 + dq))
                continue;   // no stationary point: monotone, the ends decide
            const double qc = std::fmax(-1.0, std::fmin(1.0, q));
            const double phi = std::atan2(a, b);
            const double ac = std::acos(qc);
            const double dpsi = 2.0 * da / rho + 2.3 * std::sqrt(dq) + 8.0 * kU * kPi + 20.0 * kU * (g.Theta + kTwoPi);
            const double allowance = std::fmin(0.5 * rho * dpsi * dpsi, 2.5 * rho * dpsi);
            endAllowance[i] = allowance;
            for (double fam : {ac, -ac}) {
                double base = std::fmod(fam - phi, kTwoPi);
                if (base < 0.0)
                    base += kTwoPi;
                if (base > g.Theta)
                    continue;
                const double jmax = std::floor((g.Theta - base) / kTwoPi);
                for (double j : {0.0, jmax}) {
                    const double psi = std::fmin(g.Theta, base + kTwoPi * j);
                    const double t = std::fmin(1.0, std::fmax(0.0, psi / g.Theta));
                    double bt = 0.0;
                    const Point3 p = evalWorld(g, f, t, bt);
                    ext[i].add(coord(p, i), bt + allowance);
                }
            }
        }
    }
    for (int i = 0; i < 3; ++i) {
        ext[i].add(coord(p0, i), b0 + endAllowance[i]);
        ext[i].add(coord(p1, i), b1 + endAllowance[i]);
        if (!std::isfinite(ext[i].lo) || !std::isfinite(ext[i].hi))
            return false;
    }
    // Outward: one step past each rounded face.
    const double inf = HUGE_VAL;
    const bool exact = g.line && f == Frame3();
    auto down = [&](double v) { return exact ? v : std::nextafter(v, -inf); };
    auto up = [&](double v) { return exact ? v : std::nextafter(v, inf); };
    if (exact) {
        // A line in its own coordinates: the box of its stored ends, exact.
        for (int i = 0; i < 3; ++i) {
            ext[i].lo = std::fmin(coord(p0, i), coord(p1, i));
            ext[i].hi = std::fmax(coord(p0, i), coord(p1, i));
        }
    }
    box = {down(ext[0].lo), down(ext[1].lo), down(ext[2].lo), up(ext[0].hi), up(ext[1].hi), up(ext[2].hi)};
    return true;
}

double segmentLength(const Geom& g)
{
    if (g.line)
        return g.len;
    return norm(Vector3{g.R * g.Theta, g.h, 0.0});
}

bool segmentTolerance(const Geom& g, const Frame3& f, const Options3& opt, Result3Info& info, Box3* boxOut)
{
    Box3 box;
    if (!segmentBox(g, Frame3(), box)) {
        info.status = Status3::InvalidInput;
        info.reason = Reason3::OutsideDomain;
        return false;
    }
    if (!(f == Frame3())) {
        Box3 wb;
        if (!segmentBox(g, f, wb)) {
            info.status = Status3::InvalidInput;
            info.reason = Reason3::OutsideDomain;
            return false;
        }
        box = unite(box, wb);
    }
    const Result3<Tolerance3> tol = tolerances3(box, opt);
    if (!tol.hasValue()) {
        info.status = tol.status;
        info.reason = tol.reason;
        return false;
    }
    info.tolerance = *tol.value;
    const double L = segmentLength(g);
    if (L > 0.0 && tol.value->length > 0.0) {
        const double r = tol.value->length / L;
        info.tolerance.parameter = r >= 0x1p-1022 ? std::ldexp(1.0, std::ilogb(r)) : 0x1p-1074;
    }
    if (boxOut)
        *boxOut = box;
    return true;
}

bool canonical(Point3 s, Point3 e, double cu, double cv, double au, double av, int dir, std::int32_t k, Axis3 axis,
               const Tag& tag, Segment3& out, Reason3& why)
{
    const UVW S = toUVW(s, axis), E = toUVW(e, axis);
    if (k == 0 && angleClass(dir, cu, cv, S.u, S.v, E.u, E.v) == 0) {
        if (s == e) {
            why = Reason3::ZeroLength;
            return false;
        }
        out = Segment3Access::line(s, e, tag);
        return true;
    }
    const SegmentKind3 kind = S.w == E.w ? SegmentKind3::Arc : SegmentKind3::Helix;
    out = Segment3Access::circular(s, e, cu, cv, au, av, dir, k, axis, tag, kind);
    return true;
}

} // namespace detail3

// ---- Public functions.

using detail3::Geom;
using detail3::UVW;
using detail3::refused3;

namespace {

template <class T>
Result3<T> invalid(Reason3 why)
{
    return refused3<T>(Status3::InvalidInput, why);
}

template <class T>
Result3<T> failedWith(const Result3Info& info)
{
    Result3<T> r;
    static_cast<Result3Info&>(r) = info;
    return r;
}

template <class T>
Result3<T> okWith(T value, const Result3Info& info)
{
    Result3<T> r;
    static_cast<Result3Info&>(r) = info;
    r.status = Status3::Ok;
    r.reason = Reason3::None;
    r.value = std::move(value);
    return r;
}

Reason3 pointReason(Point3 p)
{
    if (!(std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z)))
        return Reason3::NonFinite;
    if (!(std::fabs(p.x) <= kDomainLimit && std::fabs(p.y) <= kDomainLimit && std::fabs(p.z) <= kDomainLimit))
        return Reason3::OutsideDomain;
    return Reason3::None;
}

bool goodParameter(double t) { return t >= 0.0 && t <= 1.0; }   // false for NaN

// The piece of g between two of its points: p0 at t0, p1 at t1 (t0 < t1); its turn count from
// the computed sweep Theta (t1 - t0) and the exact turn between the points.
bool piece(const Geom& g, const Segment3& s, Point3 p0, Point3 p1, double t0, double t1, Segment3& out,
           Reason3& why)
{
    if (g.line) {
        if (p0 == p1) {
            why = Reason3::ZeroLength;
            return false;
        }
        out = Segment3Access::line(p0, p1, s.tag());
        return true;
    }
    const UVW a = detail3::toUVW(p0, g.axis), b = detail3::toUVW(p1, g.axis);
    int cls = 0;
    const double turn = detail3::turnAngle(g.dir, g.cu, g.cv, a.u, a.v, b.u, b.v, cls);
    const double span = g.Theta * (t1 - t0);
    double k = std::floor((span - turn) / detail3::kTwoPi + 0.5);
    k = std::fmax(0.0, std::fmin(static_cast<double>(g.k), k));
    // A parameter so close to an end that its rounded point lies at or beyond that end in
    // turning angle: the piece would turn the wrong way round, or not at all (a sweep of 0 is a
    // line, not a piece of the curve); it is shorter than the evaluation bound.
    if (!(std::fabs(turn + detail3::kTwoPi * k - span) < detail3::kPi) || (cls == 0 && k == 0.0)) {
        why = Reason3::BadParameter;
        return false;
    }
    return detail3::canonical(p0, p1, g.cu, g.cv, g.au, g.av, g.dir, static_cast<std::int32_t>(k), g.axis, s.tag(),
                              out, why);
}

} // namespace

Result3<Segment3> line3(Point3 start, Point3 end, Tag tag)
{
    const detail::ExtendedPrecision precision;
    Reason3 why = pointReason(start);
    if (why == Reason3::None)
        why = pointReason(end);
    if (why != Reason3::None)
        return invalid<Segment3>(why);
    if (start == end)
        return invalid<Segment3>(Reason3::ZeroLength);
    const Segment3 s = Segment3Access::line(start, end, tag);
    Geom g;
    detail3::makeGeom(s, g, why);
    Result3Info info;
    if (!detail3::segmentTolerance(g, Frame3(), Options3(), info))
        return failedWith<Segment3>(info);
    return okWith(s, info);
}

Result3<Segment3> arc3(Point3 start, Point3 end, Point3 centre, bool clockwise, std::int32_t turns, Axis3 axis,
                       Tag tag, double* mismatch)
{
    const detail::ExtendedPrecision precision;
    if (mismatch)
        *mismatch = std::numeric_limits<double>::quiet_NaN();
    Reason3 why = pointReason(start);
    if (why == Reason3::None)
        why = pointReason(end);
    const UVW S = detail3::toUVW(start, axis), E = detail3::toUVW(end, axis), C = detail3::toUVW(centre, axis);
    if (why == Reason3::None)   // the centre's axial coordinate is ignored
        why = pointReason(detail3::fromUVW(UVW{C.u, C.v, 0.0}, axis));
    if (why != Reason3::None)
        return invalid<Segment3>(why);
    if (mismatch) {
        const double rs = detail3::planeNorm(S.u - C.u, S.v - C.v);
        const double re = detail3::planeNorm(E.u - C.u, E.v - C.v);
        const double num = detail3::squaresDifference(C.u, C.v, E.u, E.v, S.u, S.v);
        *mismatch = rs + re > 0.0 ? std::fabs(num) / (rs + re) : 0.0;
    }
    if (turns < 0 || turns >= kMaxTurns3)
        return invalid<Segment3>(Reason3::TooManyTurns);
    if ((S.u == C.u && S.v == C.v) || (E.u == C.u && E.v == C.v))
        return invalid<Segment3>(Reason3::ZeroRadius);
    Segment3 s;
    if (!detail3::canonical(start, end, C.u, C.v, S.u, S.v, clockwise ? -1 : 1, turns, axis, tag, s, why))
        return invalid<Segment3>(why);
    Geom g;
    if (!detail3::makeGeom(s, g, why))
        return invalid<Segment3>(why);
    Result3Info info;
    if (!detail3::segmentTolerance(g, Frame3(), Options3(), info))
        return failedWith<Segment3>(info);
    return okWith(s, info);
}

Result3<HelixForm3> helixForm(const Segment3& s)
{
    const detail::ExtendedPrecision precision;
    Geom g;
    Reason3 why;
    if (!detail3::makeGeom(s, g, why))
        return invalid<HelixForm3>(why);
    if (g.line)
        return invalid<HelixForm3>(Reason3::ZeroRadius);
    Result3Info info;
    if (!detail3::segmentTolerance(g, Frame3(), Options3(), info))
        return failedWith<HelixForm3>(info);
    HelixForm3 h;
    h.origin = detail3::fromUVW(UVW{g.cu, g.cv, g.S.w}, g.axis);
    h.x = detail3::vecFromUVW(UVW{g.Xu, g.Xv, 0.0}, g.axis);
    h.y = detail3::vecFromUVW(UVW{-g.Xv, g.Xu, 0.0}, g.axis);
    h.n = detail3::vecFromUVW(UVW{0.0, 0.0, 1.0}, g.axis);
    h.radius = g.R;
    h.sweep = g.dir * g.Theta;
    h.rise = g.h;
    return okWith(h, info);
}

Result3<Point3> pointAt(const Segment3& s, double t, const Frame3& frame)
{
    const detail::ExtendedPrecision precision;
    Geom g;
    Reason3 why;
    if (!detail3::makeGeom(s, g, why))
        return invalid<Point3>(why);
    if (!goodParameter(t))
        return invalid<Point3>(Reason3::BadParameter);
    Result3Info info;
    if (!detail3::segmentTolerance(g, frame, Options3(), info))
        return failedWith<Point3>(info);
    double b = 0.0;
    return okWith(detail3::evalWorld(g, frame, t, b), info);
}

Result3<Vector3> tangentAt(const Segment3& s, double t, const Frame3& frame)
{
    const detail::ExtendedPrecision precision;
    Geom g;
    Reason3 why;
    if (!detail3::makeGeom(s, g, why))
        return invalid<Vector3>(why);
    if (!goodParameter(t))
        return invalid<Vector3>(Reason3::BadParameter);
    Result3Info info;
    if (!detail3::segmentTolerance(g, frame, Options3(), info))
        return failedWith<Vector3>(info);
    const Vector3 local = detail3::vecFromUVW(detail3::tangentLocal(g, t), g.axis);
    const Vector3 world = frame == Frame3() ? local : detail3::liftVector(frame, local);
    const Result3<Vector3> u = unitVector(world);
    if (!u.hasValue())
        return refused3<Vector3>(Status3::NumericFailure, u.reason);
    return okWith(*u.value, info);
}

Result3<double> length(const Segment3& s)
{
    const detail::ExtendedPrecision precision;
    Geom g;
    Reason3 why;
    if (!detail3::makeGeom(s, g, why))
        return invalid<double>(why);
    Result3Info info;
    if (!detail3::segmentTolerance(g, Frame3(), Options3(), info))
        return failedWith<double>(info);
    return okWith(detail3::segmentLength(g), info);
}

Result3<double> parameterAt(const Segment3& s, double d)
{
    const detail::ExtendedPrecision precision;
    Geom g;
    Reason3 why;
    if (!detail3::makeGeom(s, g, why))
        return invalid<double>(why);
    Result3Info info;
    if (!detail3::segmentTolerance(g, Frame3(), Options3(), info))
        return failedWith<double>(info);
    const double L = detail3::segmentLength(g);
    if (!(d >= 0.0 && d <= L))
        return invalid<double>(Reason3::BadParameter);
    return okWith(std::fmin(1.0, d / L), info);
}

Result3<Box3> bounds3(const Segment3& s, const Frame3& frame)
{
    const detail::ExtendedPrecision precision;
    Geom g;
    Reason3 why;
    if (!detail3::makeGeom(s, g, why))
        return invalid<Box3>(why);
    Result3Info info;
    if (!detail3::segmentTolerance(g, frame, Options3(), info))
        return failedWith<Box3>(info);
    Box3 box;
    detail3::segmentBox(g, frame, box);
    return okWith(box, info);
}

Segment3 reversed(const Segment3& s) noexcept
{
    Segment3 r;
    if (s.kind() == SegmentKind3::Line)
        r = Segment3Access::line(s.end(), s.start(), s.tag());
    else
        r = Segment3Access::circular(s.end(), s.start(), Segment3Access::cu(s), Segment3Access::cv(s),
                                     Segment3Access::au(s), Segment3Access::av(s), -s.direction(), s.turns(),
                                     s.axis(), s.tag(), s.kind());
    Segment3Access::setBulge(r, s.hasPlanarBulge(), -s.planarBulge());
    return r;
}

namespace {

// The two pieces of s at t with the split point p (local coordinates).
Result3<std::pair<Segment3, Segment3>> splitWith(const Segment3& s, const Geom& g, double t, Point3 p,
                                                 const Result3Info& info)
{
    using Pair = std::pair<Segment3, Segment3>;
    Segment3 a, b;
    Reason3 why;
    if (g.line) {
        if (!piece(g, s, s.start(), p, 0.0, t, a, why) || !piece(g, s, p, s.end(), t, 1.0, b, why))
            return invalid<Pair>(why);
        return okWith(Pair(a, b), info);
    }
    const UVW P = detail3::toUVW(p, g.axis);
    if (P.u == g.cu && P.v == g.cv)
        return refused3<Pair>(Status3::NumericFailure, Reason3::ZeroRadius);
    // The first piece's turns from its computed sweep; the second's so that the two sweeps add
    // up to the whole exactly: beta1 + beta2 is beta, or beta + 2 pi when the split point lies
    // beyond the end's direction (carry).
    int cls1 = 0, cls2 = 0;
    const double beta1 = detail3::turnAngle(g.dir, g.cu, g.cv, g.S.u, g.S.v, P.u, P.v, cls1);
    const double beta2 = detail3::turnAngle(g.dir, g.cu, g.cv, P.u, P.v, g.E.u, g.E.v, cls2);
    double k1 = std::floor((g.Theta * t - beta1) / detail3::kTwoPi + 0.5);
    k1 = std::fmax(0.0, std::fmin(static_cast<double>(g.k), k1));
    const int carry = detail3::angleGreater(g.dir, g.cu, g.cv, g.S.u, g.S.v, P.u, P.v, g.E.u, g.E.v) ? 1 : 0;
    const int k2 = g.k - static_cast<int>(k1) - carry;
    const double sweep2 = beta2 + detail3::kTwoPi * k2;
    // The split point at or beyond an end in turning angle (t within rounding of that end): a
    // piece would turn the wrong way round, or not at all (a sweep of 0 is a line, which would
    // not keep the centre and could not be joined back).
    if (k2 < 0 || !(std::fabs(sweep2 - g.Theta * (1.0 - t)) < detail3::kPi) || (cls1 == 0 && k1 == 0.0) ||
        (cls2 == 0 && k2 == 0))
        return invalid<Pair>(Reason3::BadParameter);
    if (!detail3::canonical(s.start(), p, g.cu, g.cv, g.au, g.av, g.dir, static_cast<std::int32_t>(k1), g.axis,
                            s.tag(), a, why) ||
        !detail3::canonical(p, s.end(), g.cu, g.cv, g.au, g.av, g.dir, k2, g.axis, s.tag(), b, why))
        return invalid<Pair>(why);
    return okWith(Pair(a, b), info);
}

} // namespace

Result3<std::pair<Segment3, Segment3>> split(const Segment3& s, double t)
{
    const detail::ExtendedPrecision precision;
    using Pair = std::pair<Segment3, Segment3>;
    Geom g;
    Reason3 why;
    if (!detail3::makeGeom(s, g, why))
        return invalid<Pair>(why);
    if (!(t > 0.0 && t < 1.0))
        return invalid<Pair>(Reason3::BadParameter);
    Result3Info info;
    if (!detail3::segmentTolerance(g, Frame3(), Options3(), info))
        return failedWith<Pair>(info);
    const Point3 p = detail3::fromUVW(detail3::evalLocal(g, t), g.axis);
    return splitWith(s, g, t, p, info);
}

Result3<std::pair<Segment3, Segment3>> splitAtLevel(const Segment3& s, double level, Axis3 axis)
{
    const detail::ExtendedPrecision precision;
    using Pair = std::pair<Segment3, Segment3>;
    Geom g;
    Reason3 why;
    if (!detail3::makeGeom(s, g, why))
        return invalid<Pair>(why);
    if (!std::isfinite(level))
        return invalid<Pair>(Reason3::NonFinite);
    if (!g.line && axis != g.axis)
        return invalid<Pair>(Reason3::BadParameter);
    Result3Info info;
    if (!detail3::segmentTolerance(g, Frame3(), Options3(), info))
        return failedWith<Pair>(info);
    const UVW S = detail3::toUVW(s.start(), axis), E = detail3::toUVW(s.end(), axis);
    if (!((S.w < level && level < E.w) || (E.w < level && level < S.w)))
        return invalid<Pair>(Reason3::BadParameter);
    const double t = std::fmin(1.0, std::fmax(0.0, (level - S.w) / (E.w - S.w)));
    UVW q;
    if (g.line) {
        const UVW d{E.u - S.u, E.v - S.v, E.w - S.w};
        q = t <= 0.5 ? UVW{S.u + t * d.u, S.v + t * d.v, level}
                     : UVW{E.u - (1.0 - t) * d.u, E.v - (1.0 - t) * d.v, level};
    } else {
        q = detail3::evalLocal(g, t);
    }
    q.w = level;
    return splitWith(s, g, t, detail3::fromUVW(q, axis), info);
}

Result3<Segment3> trim(const Segment3& s, double t0, double t1)
{
    const detail::ExtendedPrecision precision;
    Geom g;
    Reason3 why;
    if (!detail3::makeGeom(s, g, why))
        return invalid<Segment3>(why);
    if (!(goodParameter(t0) && goodParameter(t1) && t0 < t1))
        return invalid<Segment3>(Reason3::BadParameter);
    Result3Info info;
    if (!detail3::segmentTolerance(g, Frame3(), Options3(), info))
        return failedWith<Segment3>(info);
    const Point3 p0 = t0 == 0.0 ? s.start() : detail3::fromUVW(detail3::evalLocal(g, t0), g.axis);
    const Point3 p1 = t1 == 1.0 ? s.end() : detail3::fromUVW(detail3::evalLocal(g, t1), g.axis);
    if (!g.line) {
        const UVW a = detail3::toUVW(p0, g.axis), b = detail3::toUVW(p1, g.axis);
        if ((a.u == g.cu && a.v == g.cv) || (b.u == g.cu && b.v == g.cv))
            return refused3<Segment3>(Status3::NumericFailure, Reason3::ZeroRadius);
    }
    Segment3 out;
    if (!piece(g, s, p0, p1, t0, t1, out, why))
        return invalid<Segment3>(why);
    return okWith(out, info);
}

Result3<Segment3> join(const Segment3& a, const Segment3& b, const Options3& opt)
{
    const detail::ExtendedPrecision precision;
    Geom ga, gb;
    Reason3 why;
    if (!detail3::makeGeom(a, ga, why) || !detail3::makeGeom(b, gb, why))
        return invalid<Segment3>(why);
    if (!(a.end() == b.start()) || !sameTag(a.tag(), b.tag()) || ga.line != gb.line)
        return invalid<Segment3>(Reason3::NotJoinable);
    Result3Info ia, ib;
    Box3 ba, bb;
    if (!detail3::segmentTolerance(ga, Frame3(), opt, ia, &ba))
        return failedWith<Segment3>(ia);
    if (!detail3::segmentTolerance(gb, Frame3(), opt, ib, &bb))
        return failedWith<Segment3>(ib);
    const Result3<Tolerance3> tol = tolerances3(detail3::unite(ba, bb), opt);
    if (!tol.hasValue())
        return refused3<Segment3>(tol.status, tol.reason);
    Result3Info info;
    info.tolerance = *tol.value;
    const double eps = tol.value->length;
    Segment3 out;
    if (ga.line) {
        // The joint within eps + 8 E of the line segment from a's start to b's end (E the joined
        // line's evaluation bound: a split point lies within 2 E of the line).
        const Point3 s = a.start(), p = a.end(), e = b.end();
        const Vector3 w = e - s, q = p - s;
        const double L = norm(w);
        if (!(L > 0.0))
            return invalid<Segment3>(Reason3::NotJoinable);
        const double along = dot(q, w) / L;
        const double off = norm(cross(q, w)) / L;
        out = Segment3Access::line(s, e, a.tag());
        Geom gj;
        if (!detail3::makeGeom(out, gj, why))
            return invalid<Segment3>(Reason3::NotJoinable);
        const double slack = eps + 8.0 * detail3::evalBoundLocal(gj, ga.E);
        if (!(off <= slack) || !(along >= -slack) || !(along <= L + slack))
            return invalid<Segment3>(Reason3::NotJoinable);
        return okWith(out, info);
    }
    if (a.axis() != b.axis() || a.direction() != b.direction() || !(ga.cu == gb.cu && ga.cv == gb.cv) ||
        !(ga.au == gb.au && ga.av == gb.av))
        return invalid<Segment3>(Reason3::NotJoinable);
    const UVW S = ga.S, P = ga.E, E = gb.E;
    const int carry = detail3::angleGreater(ga.dir, ga.cu, ga.cv, S.u, S.v, P.u, P.v, E.u, E.v) ? 1 : 0;
    const long k = static_cast<long>(ga.k) + gb.k + carry;
    if (k >= kMaxTurns3)
        return invalid<Segment3>(Reason3::TooManyTurns);
    if (!detail3::canonical(a.start(), b.end(), ga.cu, ga.cv, ga.au, ga.av, ga.dir, static_cast<std::int32_t>(k),
                            ga.axis, a.tag(), out, why))
        return invalid<Segment3>(why);
    if (!(S.w == P.w && P.w == E.w)) {
        // One pitch: the joint's distance from the joined helix across the pitch, its axial
        // misfit at its own turning angle times R Theta / L, within eps + 8 E (E the joined
        // helix's evaluation bound at the joint, V6). A split point lies within 2 E of the
        // curve, its angle within pi E / R of the curve point's (2 pi E / R when 2 E >= R),
        // which moves the expected axial coordinate by |h| / Theta times that: across the
        // pitch at most sqrt(4 + 4 pi^2) E < 8 E; eps holds the rounding of the misfit.
        Geom gj;
        if (!detail3::makeGeom(out, gj, why) || gj.line)
            return invalid<Segment3>(Reason3::NotJoinable);
        const double frac = ga.Theta / (ga.Theta + gb.Theta);
        const double expected = S.w + frac * (E.w - S.w);
        const double rt = gj.R * gj.Theta;
        const double across = std::fabs(P.w - expected) * (rt / detail3::planeNorm(rt, gj.h));
        if (!(across <= eps + 8.0 * detail3::evalBoundLocal(gj, P)))
            return invalid<Segment3>(Reason3::NotJoinable);
    }
    return okWith(out, info);
}

} // namespace camclip
