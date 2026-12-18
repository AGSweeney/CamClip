// CamClip v1. SPDX-License-Identifier: MIT
//
// The number type of the tests' references. The references were written in
// long double and their error bounds stated for its 64-bit significand (x87). Where long double
// has fewer digits (Apple arm64 and MSVC, where it is a double) a reference in it is no more
// accurate than the library it checks, so there Real is a double-double (DD below: an unevaluated
// sum hi + lo of two doubles, 106 bits, Dekker 1971, Bailey's QD), whose every function here is
// within about 2^-100 of its value relative to the size of its arguments, far below the 2^-63 of
// the bounds the tests state. On x86 Real is long double.
// CAMCLIP_TEST_REAL_DD=1 forces DD on x86 (to run the tests' DD references there).
//
// Calls in the tests take the functions unqualified (with `using std::sqrt;` and so on in
// scope), so that they find the std overloads for long double and these by ADL for DD.
#pragma once

#include <cmath>
#include <algorithm>
#include <cstdint>
#include <limits>
#include <type_traits>

namespace camclip {
namespace test {
namespace ddn {

class DD {
public:
    double hi = 0.0, lo = 0.0;

    constexpr DD() = default;
    constexpr DD(double h, double l, int) : hi(h), lo(l) {}   // an already normalised pair
    template <class T, std::enable_if_t<std::is_integral<T>::value, int> = 0>
    DD(T x)    // NOLINT: implicit, as for the built-in types (|x| < 2^62 in the tests)
    {
        hi = static_cast<double>(x);
        lo = static_cast<double>(x - static_cast<T>(hi));
    }
    constexpr DD(double x) : hi(x), lo(0.0) {}   // NOLINT
    constexpr DD(float x) : hi(x), lo(0.0) {}    // NOLINT
    DD(long double x)                            // NOLINT
    {
        hi = static_cast<double>(x);
        lo = std::isfinite(hi) ? static_cast<double>(x - static_cast<long double>(hi)) : 0.0;
    }

    explicit operator double() const { return hi + lo; }
    explicit operator float() const { return static_cast<float>(hi + lo); }
    explicit operator long double() const { return static_cast<long double>(hi) + static_cast<long double>(lo); }
    template <class T, std::enable_if_t<std::is_integral<T>::value, int> = 0>
    explicit operator T() const
    {
        // Toward zero, as for the built-in types.
        double h = std::trunc(hi), l = 0.0;
        if (h == hi)
            l = (hi > 0.0 && lo < 0.0) ? -std::ceil(-lo) : (hi < 0.0 && lo > 0.0) ? std::ceil(lo) : std::trunc(lo);
        return static_cast<T>(h) + static_cast<T>(l);
    }

    DD& operator+=(const DD& b);
    DD& operator-=(const DD& b);
    DD& operator*=(const DD& b);
    DD& operator/=(const DD& b);
};

namespace dd {

// a + b = s + e exactly (Knuth).
inline void twoSum(double a, double b, double& s, double& e)
{
    s = a + b;
    const double bb = s - a;
    e = (a - (s - bb)) + (b - bb);
}
// |a| >= |b| or a = 0: a + b = s + e exactly (Dekker).
inline void quickTwoSum(double a, double b, double& s, double& e)
{
    s = a + b;
    e = b - (s - a);
}
// Veltkamp's split: a = h + l, each of at most 26 bits (|a| < 2^996).
inline void split(double a, double& h, double& l)
{
    const double t = 134217729.0 * a;   // 2^27 + 1
    h = t - (t - a);
    l = a - h;
}
// a b = p + e exactly (Dekker; no fused multiply-add needed).
inline void twoProd(double a, double b, double& p, double& e)
{
    p = a * b;
    double ah, al, bh, bl;
    split(a, ah, al);
    split(b, bh, bl);
    e = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
}
inline DD make(double s, double e)
{
    double h, l;
    quickTwoSum(s, e, h, l);
    return DD(h, l, 0);
}
inline bool special(double x) { return !std::isfinite(x); }

} // namespace dd

inline DD operator+(const DD& a, const DD& b)
{
    double s, e, t, f;
    dd::twoSum(a.hi, b.hi, s, e);
    if (dd::special(s))
        return DD(s);
    dd::twoSum(a.lo, b.lo, t, f);
    e += t;
    dd::quickTwoSum(s, e, s, e);
    e += f;
    return dd::make(s, e);
}
inline DD operator-(const DD& a) { return DD(-a.hi, -a.lo, 0); }
inline DD operator-(const DD& a, const DD& b) { return a + (-b); }
inline DD operator*(const DD& a, const DD& b)
{
    double p, e;
    dd::twoProd(a.hi, b.hi, p, e);
    if (dd::special(p) || p == 0.0)
        return DD(p);
    e += a.hi * b.lo + a.lo * b.hi;
    return dd::make(p, e);
}
inline DD operator/(const DD& a, const DD& b)
{
    const double q1 = a.hi / b.hi;
    if (dd::special(q1) || q1 == 0.0 || dd::special(b.hi))
        return DD(q1);
    DD r = a - DD(q1) * b;
    const double q2 = r.hi / b.hi;
    r = r - DD(q2) * b;
    const double q3 = r.hi / b.hi;
    return dd::make(q1, q2) + DD(q3);
}
inline DD& DD::operator+=(const DD& b) { return *this = *this + b; }
inline DD& DD::operator-=(const DD& b) { return *this = *this - b; }
inline DD& DD::operator*=(const DD& b) { return *this = *this * b; }
inline DD& DD::operator/=(const DD& b) { return *this = *this / b; }

inline bool operator==(const DD& a, const DD& b) { return a.hi == b.hi && a.lo == b.lo; }
inline bool operator!=(const DD& a, const DD& b) { return !(a == b); }
inline bool operator<(const DD& a, const DD& b) { return a.hi < b.hi || (a.hi == b.hi && a.lo < b.lo); }
inline bool operator>(const DD& a, const DD& b) { return b < a; }
inline bool operator<=(const DD& a, const DD& b) { return a.hi < b.hi || (a.hi == b.hi && a.lo <= b.lo); }
inline bool operator>=(const DD& a, const DD& b) { return b <= a; }

// ---- Functions (found by ADL).

inline bool isfinite(const DD& a) { return std::isfinite(a.hi); }
inline bool isnan(const DD& a) { return std::isnan(a.hi); }
inline bool isinf(const DD& a) { return std::isinf(a.hi); }
inline bool signbit(const DD& a) { return std::signbit(a.hi); }
inline DD fabs(const DD& a) { return a.hi < 0.0 || (a.hi == 0.0 && std::signbit(a.hi)) ? -a : a; }
inline DD abs(const DD& a) { return fabs(a); }
inline DD ldexp(const DD& a, int k) { return DD(std::ldexp(a.hi, k), std::ldexp(a.lo, k), 0); }
inline DD scalbn(const DD& a, int k) { return ldexp(a, k); }
inline int ilogb(const DD& a)
{
    // The exponent of the sum: one less than that of hi where hi is a power of two and lo pulls
    // the value under it.
    int e = std::ilogb(a.hi);
    if (std::isfinite(a.hi) && a.hi != 0.0 && std::fabs(a.hi) == std::ldexp(1.0, e) && (a.hi > 0.0) != (a.lo > 0.0) &&
        a.lo != 0.0)
        --e;
    return e;
}
inline DD frexp(const DD& a, int* e)
{
    if (a.hi == 0.0 || !std::isfinite(a.hi)) {
        *e = 0;
        return a;
    }
    *e = ilogb(a) + 1;
    return ldexp(a, -*e);
}
inline DD floor(const DD& a)
{
    const double h = std::floor(a.hi);
    if (h != a.hi)
        return DD(h);
    return dd::make(h, std::floor(a.lo));
}
inline DD ceil(const DD& a) { return -floor(-a); }
inline DD trunc(const DD& a) { return a.hi < 0.0 ? ceil(a) : floor(a); }
inline DD round(const DD& a) { return a.hi < 0.0 ? -floor(-a + DD(0.5)) : floor(a + DD(0.5)); }
inline DD sqrt(const DD& a)
{
    if (a.hi <= 0.0 || !std::isfinite(a.hi))
        return DD(std::sqrt(a.hi));
    // One Newton step from the double root: q + (a - q^2) / (2 q).
    const double q = std::sqrt(a.hi);
    double p, e;
    dd::twoProd(q, q, p, e);
    const DD r = a - dd::make(p, e);
    return dd::make(q, r.hi / (2.0 * q));
}
inline DD hypot(const DD& x, const DD& y)
{
    const DD ax = fabs(x), ay = fabs(y);
    const DD m = ax < ay ? ay : ax;
    if (m.hi == 0.0 || !std::isfinite(m.hi))
        return m;
    const int k = std::ilogb(m.hi);
    const DD sx = ldexp(ax, -k), sy = ldexp(ay, -k);
    return ldexp(sqrt(sx * sx + sy * sy), k);
}
inline DD fmin(const DD& a, const DD& b) { return b < a ? b : a; }
inline DD fmax(const DD& a, const DD& b) { return a < b ? b : a; }

namespace dd {

// pi / 2 in three doubles (their sum is within 2^-160 of it).
const double kPio2[3] = {0x1.921fb54442d18p+0, 0x1.1a62633145c07p-54, -0x1.f1976b7ed8fbcp-110};

inline DD pi() { return DD(0x1.921fb54442d18p+1, 0x1.1a62633145c07p-53, 0); }

// x - k pi / 2 for an integer k below 2^30 in magnitude: each k p_i exact (twoProd), the
// differences in DD.
inline DD reduce(const DD& x, double k)
{
    DD r = x;
    for (double p : kPio2) {
        double h, l;
        twoProd(k, p, h, l);
        r = r - DD(h, l, 0);
    }
    return r;
}

// 1 / n! for n = 0 .. 29 (each a DD quotient of the one before: within 2^-100 of it).
inline const DD* inverseFactorials()
{
    static const struct Table {
        DD f[30];
        Table()
        {
            f[0] = DD(1.0);
            for (int n = 1; n < 30; ++n)
                f[n] = f[n - 1] / DD(static_cast<double>(n));
        }
    } t;
    return t.f;
}

// sin r and cos r for |r| <= pi / 4 + a little, by their series to the term of r^27 and r^28
// (|r|^29 / 29! < 2^-120 there), summed by Horner's rule.
inline void sinCosSeries(const DD& r, DD& s, DD& c)
{
    const DD* f = inverseFactorials();
    const DD r2 = r * r;
    DD ps = f[27], pc = f[28];
    for (int n = 25; n >= 1; n -= 2) {
        ps = f[n] - r2 * ps;     // 1/n! - r^2 (...)
        pc = f[n + 1] - r2 * pc;
    }
    s = r * ps;
    c = DD(1.0) - r2 * pc;
}

inline void sinCos(const DD& x, DD& s, DD& c)
{
    if (!std::isfinite(x.hi)) {
        s = c = DD(std::numeric_limits<double>::quiet_NaN());
        return;
    }
    const double k = std::nearbyint(x.hi / kPio2[0]);
    const DD r = reduce(x, k);
    DD sr, cr;
    sinCosSeries(r, sr, cr);
    const long q = static_cast<long>(std::fmod(k, 4.0) + 4.0) % 4;
    switch (q) {
    case 0: s = sr; c = cr; break;
    case 1: s = cr; c = -sr; break;
    case 2: s = -sr; c = -cr; break;
    default: s = -cr; c = sr; break;
    }
}

} // namespace dd

inline DD sin(const DD& x)
{
    DD s, c;
    dd::sinCos(x, s, c);
    return s;
}
inline DD cos(const DD& x)
{
    DD s, c;
    dd::sinCos(x, s, c);
    return c;
}
inline DD tan(const DD& x)
{
    DD s, c;
    dd::sinCos(x, s, c);
    return s / c;
}
// The angle of (x, y): the double atan2 (within a few units of its last place), then one Newton
// step on the unit vector (the error squares: from 2^-50 to under 2^-100).
inline DD atan2(const DD& y, const DD& x)
{
    if (x.hi == 0.0 && y.hi == 0.0)
        return DD(std::atan2(y.hi, x.hi));
    if (!std::isfinite(x.hi) || !std::isfinite(y.hi))
        return DD(std::atan2(y.hi, x.hi));
    {
        // Scale both by one power of two (exact; the angle is that of the scaled pair) so that the
        // larger is near 1: the products of the Newton step below split their factors (2^27 + 1
        // times a part), which overflows above 2^996.
        const int k = std::ilogb(std::fmax(std::fabs(x.hi), std::fabs(y.hi)));
        if (k > 500 || k < -500)
            return atan2(ldexp(y, -k), ldexp(x, -k));
    }
    const DD r = hypot(x, y);
    const DD xx = x / r, yy = y / r;
    DD z(std::atan2(y.hi, x.hi));
    DD s, c;
    dd::sinCos(z, s, c);
    if (std::fabs(xx.hi) > std::fabs(yy.hi))
        z = z + (yy - s) / c;
    else
        z = z - (xx - c) / s;
    return z;
}
inline DD atan(const DD& x) { return atan2(x, DD(1.0)); }
inline DD asin(const DD& x) { return atan2(x, sqrt((DD(1.0) - x) * (DD(1.0) + x))); }
inline DD acos(const DD& x) { return atan2(sqrt((DD(1.0) - x) * (DD(1.0) + x)), x); }
// x - n y with n = trunc(x / y): for the angles of the tests (n small) the product is exact
// enough (n y in DD) and the result has the sign of x.
inline DD fmod(const DD& x, const DD& y)
{
    if (!std::isfinite(x.hi) || y.hi == 0.0 || !std::isfinite(y.hi))
        return DD(std::numeric_limits<double>::quiet_NaN());
    const DD n = trunc(x / y);
    DD r = x - n * y;
    // The quotient may be one off at a multiple: bring r into the range of the sign of x.
    const DD ay = fabs(y);
    if (x.hi >= 0.0) {
        if (r < DD(0.0))
            r += ay;
        else if (r >= ay)
            r -= ay;
    } else {
        if (r > DD(0.0))
            r -= ay;
        else if (-r >= ay)
            r += ay;
    }
    return r;
}

// XD: a DD mantissa m with 1/2 <= |m| < 1 (or 0, inf, NaN) and an exponent e of its own,
// value m 2^e: the 106 bits of DD with the exponent range the references of the extreme tests
// need (squares of 2^1000, radii and areas beyond DBL_MAX), which the x87 and quad long doubles
// have and a double does not. The mantissa operations never leave [2^-2, 1], so DD's split never
// overflows.
class XD {
public:
    DD m;
    long e = 0;

    XD() = default;
    XD(const DD& v) { set(v, 0); }   // NOLINT: implicit
    template <class T, std::enable_if_t<std::is_arithmetic<T>::value, int> = 0>
    XD(T x) { set(DD(x), 0); }       // NOLINT: implicit, as for the built-in types
    static XD of(const DD& v, long e)
    {
        XD r;
        r.set(v, e);
        return r;
    }
    void set(const DD& v, long ex)
    {
        m = v;
        e = 0;
        if (v.hi == 0.0 || !std::isfinite(v.hi))
            return;
        const int k = std::ilogb(v.hi) + 1;
        m = ldexp(v, -k);
        e = ex + k;
        if (std::fabs(m.hi) == 0.5 && (m.lo != 0.0 && std::signbit(m.lo) != std::signbit(m.hi))) {
            m = ldexp(m, 1);
            e -= 1;
        }
    }
    // The value as a DD (0 or +-inf beyond its range).
    DD dd() const
    {
        if (m.hi == 0.0 || !std::isfinite(m.hi))
            return m;
        if (e > 1100)
            return DD(m.hi > 0.0 ? HUGE_VAL : -HUGE_VAL);
        if (e < -1200)
            return DD(m.hi > 0.0 ? 0.0 : -0.0);
        if (e < -960)   // the low part would be subnormal: the high part alone, rounded once
            return DD(std::ldexp(m.hi + m.lo, static_cast<int>(e)));
        return ldexp(m, static_cast<int>(e));
    }
    explicit operator double() const
    {
        if (m.hi == 0.0 || !std::isfinite(m.hi))
            return m.hi;
        if (e > 1100)
            return m.hi > 0.0 ? HUGE_VAL : -HUGE_VAL;
        if (e < -1200)
            return m.hi > 0.0 ? 0.0 : -0.0;
        return std::ldexp(m.hi + m.lo, static_cast<int>(e));
    }
    // Through double where long double is one; else the whole mantissa at its exponent (IEEE quad:
    // XD is its reference type too).
    explicit operator long double() const
    {
        if constexpr (std::numeric_limits<long double>::max_exponent <= std::numeric_limits<double>::max_exponent) {
            return static_cast<long double>(static_cast<double>(*this));
        } else {
            if (m.hi == 0.0 || !std::isfinite(m.hi))
                return static_cast<long double>(m.hi);
            if (e > 17000)
                return m.hi > 0.0 ? HUGE_VALL : -HUGE_VALL;
            if (e < -17000)
                return m.hi > 0.0 ? 0.0L : -0.0L;
            return std::ldexp(static_cast<long double>(m), static_cast<int>(e));
        }
    }
    explicit operator float() const { return static_cast<float>(static_cast<double>(*this)); }
    template <class T, std::enable_if_t<std::is_integral<T>::value, int> = 0>
    explicit operator T() const { return static_cast<T>(dd()); }

    XD& operator+=(const XD& b);
    XD& operator-=(const XD& b);
    XD& operator*=(const XD& b);
    XD& operator/=(const XD& b);
};

inline bool xdSpecial(const XD& a) { return !std::isfinite(a.m.hi); }
inline XD operator-(const XD& a) { return XD::of(-a.m, a.e); }
inline XD operator*(const XD& a, const XD& b)
{
    if (xdSpecial(a) || xdSpecial(b))
        return XD(a.m.hi * b.m.hi);
    return XD::of(a.m * b.m, a.e + b.e);
}
inline XD operator/(const XD& a, const XD& b)
{
    if (xdSpecial(a) || xdSpecial(b) || b.m.hi == 0.0)
        return XD(a.m.hi / b.m.hi);
    return XD::of(a.m / b.m, a.e - b.e);
}
inline XD operator+(const XD& a, const XD& b)
{
    if (xdSpecial(a) || xdSpecial(b))
        return XD(a.m.hi + b.m.hi);
    if (a.m.hi == 0.0)
        return b;
    if (b.m.hi == 0.0)
        return a;
    if (a.e < b.e)
        return b + a;
    const long d = a.e - b.e;
    if (d > 220)
        return a;
    return XD::of(a.m + ldexp(b.m, static_cast<int>(-d)), a.e);
}
inline XD operator-(const XD& a, const XD& b) { return a + (-b); }
inline XD& XD::operator+=(const XD& b) { return *this = *this + b; }
inline XD& XD::operator-=(const XD& b) { return *this = *this - b; }
inline XD& XD::operator*=(const XD& b) { return *this = *this * b; }
inline XD& XD::operator/=(const XD& b) { return *this = *this / b; }

// The sign of a - b (NaN: 2).
inline int xdCompare(const XD& a, const XD& b)
{
    if (std::isnan(a.m.hi) || std::isnan(b.m.hi))
        return 2;
    const XD d = a - b;
    return d.m.hi > 0.0 ? 1 : (d.m.hi < 0.0 ? -1 : 0);
}
inline bool operator==(const XD& a, const XD& b) { return xdCompare(a, b) == 0; }
inline bool operator!=(const XD& a, const XD& b) { return xdCompare(a, b) != 0; }
inline bool operator<(const XD& a, const XD& b) { return xdCompare(a, b) == -1; }
inline bool operator>(const XD& a, const XD& b) { return xdCompare(a, b) == 1; }
inline bool operator<=(const XD& a, const XD& b) { const int c = xdCompare(a, b); return c == -1 || c == 0; }
inline bool operator>=(const XD& a, const XD& b) { const int c = xdCompare(a, b); return c == 1 || c == 0; }

inline bool isfinite(const XD& a) { return std::isfinite(a.m.hi); }
inline bool isnan(const XD& a) { return std::isnan(a.m.hi); }
inline bool isinf(const XD& a) { return std::isinf(a.m.hi); }
inline bool signbit(const XD& a) { return std::signbit(a.m.hi); }
inline XD fabs(const XD& a) { return XD::of(fabs(a.m), a.e); }
inline XD abs(const XD& a) { return fabs(a); }
inline XD ldexp(const XD& a, int k) { return xdSpecial(a) || a.m.hi == 0.0 ? a : XD::of(a.m, a.e + k); }
inline XD scalbn(const XD& a, int k) { return ldexp(a, k); }
inline int ilogb(const XD& a)
{
    if (a.m.hi == 0.0 || xdSpecial(a))
        return std::ilogb(a.m.hi);
    return ilogb(a.m) + static_cast<int>(a.e);
}
inline XD frexp(const XD& a, int* ex)
{
    if (a.m.hi == 0.0 || xdSpecial(a)) {
        *ex = 0;
        return a;
    }
    *ex = static_cast<int>(a.e);
    return XD(a.m);
}
inline XD fmin(const XD& a, const XD& b) { return b < a ? b : a; }
inline XD fmax(const XD& a, const XD& b) { return a < b ? b : a; }
inline XD sqrt(const XD& a)
{
    if (a.m.hi <= 0.0 || xdSpecial(a))
        return XD(std::sqrt(a.m.hi));
    DD mm = a.m;
    long ex = a.e;
    if (ex % 2 != 0) {
        mm = ldexp(mm, 1);
        ex -= 1;
    }
    return XD::of(sqrt(mm), ex / 2);
}
inline XD hypot(const XD& x, const XD& y) { return sqrt(x * x + y * y); }
// The functions of angles: their arguments are in the range of a DD.
inline XD sin(const XD& a) { return XD(sin(a.dd())); }
inline XD cos(const XD& a) { return XD(cos(a.dd())); }
inline XD tan(const XD& a) { return XD(tan(a.dd())); }
inline XD floor(const XD& a) { return XD(floor(a.dd())); }
inline XD ceil(const XD& a) { return XD(ceil(a.dd())); }
inline XD trunc(const XD& a) { return XD(trunc(a.dd())); }
inline XD atan(const XD& a)
{
    // Beyond 1: +-pi/2 - atan(1/a), 1/a of any exponent.
    if (xdSpecial(a) || a.e <= 0)
        return XD(atan(a.dd()));
    const XD half = XD(ldexp(dd::pi(), -1));
    const XD r = half - XD(atan((XD(1) / fabs(a)).dd()));
    return a.m.hi < 0.0 ? -r : r;
}
inline XD atan2(const XD& y, const XD& x)
{
    // Both scaled by one power of two (the angle is that of the scaled pair).
    const long k = std::max(y.m.hi == 0.0 ? x.e : y.e, x.m.hi == 0.0 ? y.e : x.e);
    return XD(atan2(ldexp(y, static_cast<int>(-k)).dd(), ldexp(x, static_cast<int>(-k)).dd()));
}
inline XD asin(const XD& a) { return XD(asin(a.dd())); }
inline XD acos(const XD& a) { return XD(acos(a.dd())); }

} // namespace ddn

using ddn::DD;

// Every function of <cmath> the references use, for unqualified calls in camclip::test: the std
// overloads (an exact match for long double), and ddn's by ADL for DD.
using std::abs;
using std::acos;
using std::asin;
using std::atan;
using std::atan2;
using std::ceil;
using std::cos;
using std::fabs;
using std::floor;
using std::fmax;
using std::fmin;
using std::fmod;
using std::frexp;
using std::hypot;
using std::ilogb;
using std::isfinite;
using std::isinf;
using std::isnan;
using std::ldexp;
using std::round;
using std::scalbn;
using std::signbit;
using std::sin;
using std::sqrt;
using std::tan;
using std::trunc;

#if defined(CAMCLIP_TEST_REAL_DD) && CAMCLIP_TEST_REAL_DD
inline constexpr bool kRealIsDD = true;
#else
inline constexpr bool kRealIsDD = std::numeric_limits<long double>::digits != 64;
#endif

// The reference type: long double where it is the x87's (the 64-bit significand the tests' bounds
// were stated for), else DD: where long double is a double, and where it is IEEE quad done in
// software (Linux arm64), whose 113 digits would be slower by far than DD's 106 and give
// references other than those of macOS ARM64.
using Real = std::conditional_t<kRealIsDD, DD, long double>;

using ddn::XD;

// The reference type of the tests at the ends of the range of doubles (squares of 2^1000, radii
// and areas beyond DBL_MAX): long double where it has the x87's (or a wider) significand and
// exponent range, else XD (also for IEEE quad, as Real).
using RealX = std::conditional_t<kRealIsDD, XD, long double>;

// The working type of the tests' plain long double arithmetic (the offset oracle's feet and
// hulls): long double where it is a hardware format (the x87's, or the double itself), else
// double: where long double is IEEE quad done in software, every operation is a library call, and
// the tests then compute as on macOS ARM64. CAMCLIP_TEST_HW_LD_DOUBLE=1 forces
// double (to compile the quad platforms' form on x86).
#if defined(CAMCLIP_TEST_HW_LD_DOUBLE) && CAMCLIP_TEST_HW_LD_DOUBLE
using HwLd = double;
#else
using HwLd = std::conditional_t<std::numeric_limits<long double>::digits == 64 ||
                                    std::numeric_limits<long double>::digits == 53,
                                long double, double>;
#endif

// pi in Real (a long double literal is a double where long double is one).
inline Real realPi()
{
    if constexpr (kRealIsDD)
        return static_cast<Real>(ddn::dd::pi());
    else
        return static_cast<Real>(3.141592653589793238462643383279502884L);
}

} // namespace test
} // namespace camclip

namespace std {
// numeric_limits of DD (a specialisation of a std template for a program type is allowed).
template <> class numeric_limits<camclip::test::DD> {
public:
    static constexpr bool is_specialized = true;
    static constexpr bool has_infinity = true;
    static constexpr bool has_quiet_NaN = true;
    static constexpr int digits = 106;
    static constexpr int radix = 2;
    static camclip::test::DD infinity() { return camclip::test::DD(numeric_limits<double>::infinity()); }
    static camclip::test::DD quiet_NaN() { return camclip::test::DD(numeric_limits<double>::quiet_NaN()); }
    static camclip::test::DD max() { return camclip::test::DD(numeric_limits<double>::max()); }
    static camclip::test::DD lowest() { return camclip::test::DD(numeric_limits<double>::lowest()); }
    static camclip::test::DD min() { return camclip::test::DD(0x1p-969); }   // where lo is still normal
    static camclip::test::DD epsilon() { return camclip::test::DD(0x1p-104); }
};
// numeric_limits of XD: DD's significand; max and min are those of its long exponent's use here
// (beyond any value of the tests), as for an x87 long double.
template <> class numeric_limits<camclip::test::XD> {
public:
    static constexpr bool is_specialized = true;
    static constexpr bool has_infinity = true;
    static constexpr bool has_quiet_NaN = true;
    static constexpr int digits = 106;
    static constexpr int radix = 2;
    static camclip::test::XD infinity() { return camclip::test::XD(numeric_limits<double>::infinity()); }
    static camclip::test::XD quiet_NaN() { return camclip::test::XD(numeric_limits<double>::quiet_NaN()); }
    static camclip::test::XD max() { return camclip::test::XD::of(camclip::test::DD(0.5), 16384); }
    static camclip::test::XD lowest() { return -max(); }
    static camclip::test::XD min() { return camclip::test::XD::of(camclip::test::DD(0.5), -16381); }
    static camclip::test::XD epsilon() { return camclip::test::XD(0x1p-104); }
};
} // namespace std
