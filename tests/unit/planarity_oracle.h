// CamClip v1. SPDX-License-Identifier: MIT
//
// The exact oracle of the noding gates: namespace xo below. It shares no code with the kernel
// (arr/exact.cpp). The planarity of the exact drawings is in drawing_oracle.h, on xo.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

#include "camclip/types.h"
#include "real.h"

// =============================================================================================
// The exact oracle of gate G1. It shares no code with src/arr/exact.cpp (whose numbers
// are dyadic and whose formulas have no division): here every number is a rational in lowest
// terms when it grows, and every algebraic number an element of Q(sqrt r1, ..., sqrt rk), k <= 6,
// with radicands that are rationals. Signs are exact: an approximation with an error bound
// decides where it can, else the recursion
//
//     sign(P + Q sqrt r) = sign P                     if sign P = sign Q or Q = 0,
//                          sign P sign(P^2 - Q^2 r)   otherwise,
//
// on the last radical, with P and Q in the field of the others.

#include <stdexcept>

namespace xo {

using u32 = std::uint32_t;
using u64 = std::uint64_t;

struct Big {
    int s = 0;                     // -1, 0, 1
    std::vector<u32> m;            // little endian magnitude, no leading zero word
};

inline void trim(std::vector<u32>& m)
{
    while (!m.empty() && m.back() == 0)
        m.pop_back();
}

inline int cmpMag(const std::vector<u32>& a, const std::vector<u32>& b)
{
    if (a.size() != b.size())
        return a.size() < b.size() ? -1 : 1;
    for (std::size_t i = a.size(); i-- > 0;)
        if (a[i] != b[i])
            return a[i] < b[i] ? -1 : 1;
    return 0;
}

inline std::vector<u32> addMag(const std::vector<u32>& a, const std::vector<u32>& b)
{
    const std::vector<u32>& L = a.size() >= b.size() ? a : b;
    const std::vector<u32>& S = a.size() >= b.size() ? b : a;
    std::vector<u32> r(L.size() + 1);
    u64 c = 0;
    for (std::size_t i = 0; i < L.size(); ++i) {
        c += static_cast<u64>(L[i]) + (i < S.size() ? S[i] : 0u);
        r[i] = static_cast<u32>(c);
        c >>= 32;
    }
    r[L.size()] = static_cast<u32>(c);
    trim(r);
    return r;
}

inline std::vector<u32> subMag(const std::vector<u32>& a, const std::vector<u32>& b)   // |a| >= |b|
{
    std::vector<u32> r(a.size());
    std::int64_t borrow = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        std::int64_t d = static_cast<std::int64_t>(a[i]) - (i < b.size() ? static_cast<std::int64_t>(b[i]) : 0) - borrow;
        borrow = 0;
        if (d < 0) {
            d += static_cast<std::int64_t>(1) << 32;
            borrow = 1;
        }
        r[i] = static_cast<u32>(d);
    }
    trim(r);
    return r;
}

inline Big operator-(const Big& a)
{
    Big r = a;
    r.s = -r.s;
    return r;
}

inline Big operator+(const Big& a, const Big& b)
{
    if (a.s == 0)
        return b;
    if (b.s == 0)
        return a;
    Big r;
    if (a.s == b.s) {
        r.m = addMag(a.m, b.m);
        r.s = a.s;
        return r;
    }
    const int c = cmpMag(a.m, b.m);
    if (c == 0)
        return r;
    if (c > 0) {
        r.m = subMag(a.m, b.m);
        r.s = a.s;
    } else {
        r.m = subMag(b.m, a.m);
        r.s = b.s;
    }
    return r;
}

inline Big operator-(const Big& a, const Big& b) { return a + (-b); }

inline Big operator*(const Big& a, const Big& b)
{
    Big r;
    if (a.s == 0 || b.s == 0)
        return r;
    r.m.assign(a.m.size() + b.m.size() + 1, 0u);
    for (std::size_t i = 0; i < a.m.size(); ++i) {
        u64 c = 0;
        const u64 ai = a.m[i];
        for (std::size_t j = 0; j < b.m.size(); ++j) {
            c += ai * b.m[j] + r.m[i + j];
            r.m[i + j] = static_cast<u32>(c);
            c >>= 32;
        }
        std::size_t k = i + b.m.size();
        while (c) {
            c += r.m[k];
            r.m[k] = static_cast<u32>(c);
            c >>= 32;
            ++k;
        }
    }
    trim(r.m);
    r.s = a.s * b.s;
    return r;
}

inline Big shl(const Big& a, int k)     // a 2^k, k >= 0
{
    if (a.s == 0 || k == 0)
        return a;
    Big r;
    r.s = a.s;
    const std::size_t w = static_cast<std::size_t>(k / 32);
    const int b = k % 32;
    r.m.assign(a.m.size() + w + 1, 0u);
    for (std::size_t i = 0; i < a.m.size(); ++i) {
        const u64 v = static_cast<u64>(a.m[i]) << b;
        r.m[i + w] |= static_cast<u32>(v);
        r.m[i + w + 1] |= static_cast<u32>(v >> 32);
    }
    trim(r.m);
    return r;
}

inline Big bigOf(std::int64_t v)
{
    Big r;
    if (v == 0)
        return r;
    r.s = v < 0 ? -1 : 1;
    u64 a = v < 0 ? static_cast<u64>(-(v + 1)) + 1u : static_cast<u64>(v);
    while (a) {
        r.m.push_back(static_cast<u32>(a));
        a >>= 32;
    }
    return r;
}

// The top three words as a long double, with its binary exponent apart (no overflow).
inline long double approxMant(const Big& a, long& ex)
{
    ex = 0;
    if (a.s == 0)
        return 0.0L;
    const std::size_t n = a.m.size();
    long double v = 0.0L;
    const std::size_t lo = n >= 3 ? n - 3 : 0;
    for (std::size_t i = n; i-- > lo;)
        v = v * 4294967296.0L + static_cast<long double>(a.m[i]);
    ex = 32 * static_cast<long>(lo);
    return a.s < 0 ? -v : v;
}

// Long division of magnitudes (Knuth, algorithm D): q = a / b, r = a % b, b not zero.
inline void divmodMag(const std::vector<u32>& a, const std::vector<u32>& b, std::vector<u32>& q, std::vector<u32>& r)
{
    if (cmpMag(a, b) < 0) {
        q.clear();
        r = a;
        return;
    }
    const std::size_t n = b.size(), m = a.size() - b.size();
    if (n == 1) {
        q.assign(a.size(), 0u);
        u64 rem = 0;
        for (std::size_t i = a.size(); i-- > 0;) {
            const u64 cur = (rem << 32) | a[i];
            q[i] = static_cast<u32>(cur / b[0]);
            rem = cur % b[0];
        }
        trim(q);
        r.clear();
        if (rem)
            r.push_back(static_cast<u32>(rem));
        return;
    }
    int s = 0;
    while (!((b[n - 1] << s) & 0x80000000u))
        ++s;
    std::vector<u32> bn(n), an(a.size() + 1);
    for (std::size_t i = n - 1; i > 0; --i)
        bn[i] = (b[i] << s) | (s ? static_cast<u32>(static_cast<u64>(b[i - 1]) >> (32 - s)) : 0u);
    bn[0] = b[0] << s;
    an[a.size()] = s ? static_cast<u32>(static_cast<u64>(a[a.size() - 1]) >> (32 - s)) : 0u;
    for (std::size_t i = a.size() - 1; i > 0; --i)
        an[i] = (a[i] << s) | (s ? static_cast<u32>(static_cast<u64>(a[i - 1]) >> (32 - s)) : 0u);
    an[0] = a[0] << s;
    q.assign(m + 1, 0u);
    const u64 B = static_cast<u64>(1) << 32;
    for (std::size_t jj = m + 1; jj-- > 0;) {
        const std::size_t j = jj;
        const u64 numr = (static_cast<u64>(an[j + n]) << 32) | an[j + n - 1];
        u64 qhat = numr / bn[n - 1], rhat = numr % bn[n - 1];
        while (qhat >= B || qhat * bn[n - 2] > ((rhat << 32) | an[j + n - 2])) {
            --qhat;
            rhat += bn[n - 1];
            if (rhat >= B)
                break;
        }
        std::int64_t borrow = 0;
        u64 carry = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const u64 p = qhat * bn[i] + carry;
            carry = p >> 32;
            const std::int64_t t = static_cast<std::int64_t>(an[i + j]) - static_cast<std::int64_t>(static_cast<u32>(p)) - borrow;
            an[i + j] = static_cast<u32>(t);
            borrow = t < 0 ? 1 : 0;
        }
        const std::int64_t t = static_cast<std::int64_t>(an[j + n]) - static_cast<std::int64_t>(carry) - borrow;
        an[j + n] = static_cast<u32>(t);
        if (t < 0) {
            --qhat;
            u64 c = 0;
            for (std::size_t i = 0; i < n; ++i) {
                c += static_cast<u64>(an[i + j]) + bn[i];
                an[i + j] = static_cast<u32>(c);
                c >>= 32;
            }
            an[j + n] += static_cast<u32>(c);
        }
        q[j] = static_cast<u32>(qhat);
    }
    trim(q);
    r.assign(n, 0u);
    for (std::size_t i = 0; i < n; ++i)
        r[i] = (an[i] >> s) | (s ? static_cast<u32>(static_cast<u64>(an[i + 1]) << (32 - s)) : 0u);
    trim(r);
}

inline std::vector<u32> gcdMag(std::vector<u32> a, std::vector<u32> b)
{
    std::vector<u32> q, r;
    while (!b.empty()) {
        divmodMag(a, b, q, r);
        a.swap(b);
        b.swap(r);
    }
    return a;
}

struct Rat {
    Big n, d;                      // d > 0
};

inline void reduce(Rat& x)
{
    if (x.n.s == 0) {
        x.d.s = 1;
        x.d.m.assign(1, 1u);
        return;
    }
    if (x.d.m.size() == 1 && x.d.m[0] == 1u)
        return;
    const std::vector<u32> g = gcdMag(x.n.m, x.d.m);
    if (g.size() == 1 && g[0] == 1u)
        return;
    std::vector<u32> q, r;
    divmodMag(x.n.m, g, q, r);
    x.n.m = q;
    divmodMag(x.d.m, g, q, r);
    x.d.m = q;
}

inline Rat ratOf(std::int64_t v)
{
    Rat r;
    r.n = bigOf(v);
    r.d = bigOf(1);
    return r;
}

inline Rat zeroRat() { return ratOf(static_cast<std::int64_t>(0)); }

inline Rat ratOf(double x)          // exact
{
    Rat r;
    r.d = bigOf(1);
    if (x == 0.0)
        return r;
    int e = 0;
    const double f = std::frexp(x, &e);
    std::int64_t mant = static_cast<std::int64_t>(std::ldexp(f, 53));
    e -= 53;
    // An odd numerator over a power of two is in lowest terms.
    while ((mant & 1) == 0) {
        mant /= 2;
        ++e;
    }
    r.n = bigOf(mant);
    if (e >= 0)
        r.n = shl(r.n, e);
    else
        r.d = shl(r.d, -e);
    return r;
}

inline Rat operator+(const Rat& a, const Rat& b)
{
    if (a.n.s == 0)
        return b;
    if (b.n.s == 0)
        return a;
    Rat r;
    if (cmpMag(a.d.m, b.d.m) == 0) {
        r.n = a.n + b.n;
        r.d = a.d;
    } else {
        r.n = a.n * b.d + b.n * a.d;
        r.d = a.d * b.d;
    }
    if (r.n.s == 0)
        r.d = bigOf(1);
    return r;
}

inline Rat operator-(const Rat& a)
{
    Rat r = a;
    r.n.s = -r.n.s;
    return r;
}

inline Rat operator-(const Rat& a, const Rat& b) { return a + (-b); }

inline Rat operator*(const Rat& a, const Rat& b)
{
    Rat r;
    if (a.n.s == 0 || b.n.s == 0) {
        r.d = bigOf(1);
        return r;
    }
    r.n = a.n * b.n;
    r.d = a.d * b.d;
    return r;
}

inline Rat inv(const Rat& a)
{
    if (a.n.s == 0)
        throw std::runtime_error("division by zero");
    Rat r;
    r.n = a.d;
    r.d = a.n;
    r.n.s = a.n.s;
    r.d.s = 1;
    return r;
}

inline Rat operator/(const Rat& a, const Rat& b) { return a * inv(b); }
inline int sgn(const Rat& a) { return a.n.s; }
inline bool eq(const Rat& a, const Rat& b)
{
    if (a.n.s == b.n.s && a.n.m == b.n.m && a.d.m == b.d.m)
        return true;                                    // the same representation
    return sgn(a - b) == 0;
}

inline long double approx(const Rat& a)
{
    if (a.n.s == 0)
        return 0.0L;
    long en = 0, ed = 0;
    const long double n = approxMant(a.n, en), d = approxMant(a.d, ed);
    return std::ldexp(n / d, static_cast<int>(std::max(-20000L, std::min(20000L, en - ed))));
}

// a in the reference type of the tests: approx(a) where Real is long
// double (x87); in DD the top four words of numerator and denominator (each step of the sum
// v 2^32 + word rounds at 2^-106 of v), one division: within 2^-100 of a. 0 or +-inf beyond
// the range of a double.
inline camclip::test::Real approxReal(const Rat& a)
{
    using camclip::test::Real;
    using std::ldexp;
    if constexpr (!camclip::test::kRealIsDD) {
        return approx(a);
    } else {
        if (a.n.s == 0)
            return Real(0.0);
        auto mant = [](const Big& b, long& ex) {
            const std::size_t n = b.m.size();
            const std::size_t lo = n >= 4 ? n - 4 : 0;
            Real v(0.0);
            for (std::size_t i = n; i-- > lo;)
                v = v * Real(4294967296.0) + Real(static_cast<double>(b.m[i]));
            ex = 32 * static_cast<long>(lo);
            return b.s < 0 ? -v : v;
        };
        long en = 0, ed = 0;
        const Real n = mant(a.n, en), d = mant(a.d, ed);
        return ldexp(n / d, static_cast<int>(std::max(-4000L, std::min(4000L, en - ed))));
    }
}

inline void reduceIfBig(Rat& x, std::size_t words = 40)
{
    if (x.n.m.size() + x.d.m.size() > words)
        reduce(x);
}

// ---- Q(sqrt r1, ..., sqrt rk).

struct Counters {
    long long filtered = 0, exact = 0;
};

inline Counters& counters()
{
    static Counters c;
    return c;
}

struct QS {
    std::vector<Rat> rad;          // radicands, >= 0
    std::vector<Rat> c;            // 2^k coefficients: c[mask] multiplies prod over the bits of mask
    std::vector<long double> sr;   // sqrt(rad[i]), rounded
};

inline QS qs(const Rat& r)
{
    QS q;
    q.c.push_back(r);
    return q;
}

inline QS qs(double d) { return qs(ratOf(d)); }

inline QS qsRoot(const Rat& r)      // sqrt(r), r >= 0
{
    if (sgn(r) < 0)
        throw std::runtime_error("negative radicand");
    if (sgn(r) == 0)
        return qs(zeroRat());
    QS q;
    q.rad.push_back(r);
    q.c.resize(2);
    q.c[0] = zeroRat();
    q.c[1] = ratOf(static_cast<std::int64_t>(1));
    q.sr.push_back(std::sqrt(approx(r)));
    return q;
}

inline QS lift(const QS& a, const std::vector<Rat>& rad, const std::vector<long double>& sr)
{
    std::vector<int> idx(a.rad.size());
    bool ident = a.rad.size() == rad.size();
    for (std::size_t i = 0; i < a.rad.size(); ++i) {
        idx[i] = -1;
        for (std::size_t j = 0; j < rad.size(); ++j)
            if (eq(a.rad[i], rad[j])) {
                idx[i] = static_cast<int>(j);
                break;
            }
        if (idx[i] < 0)
            throw std::runtime_error("lift");
        if (idx[i] != static_cast<int>(i))
            ident = false;
    }
    if (ident)
        return a;
    QS r;
    r.rad = rad;
    r.sr = sr;
    r.c.assign(static_cast<std::size_t>(1) << rad.size(), zeroRat());
    for (std::size_t m = 0; m < a.c.size(); ++m) {
        if (sgn(a.c[m]) == 0)
            continue;
        std::size_t mm = 0;
        for (std::size_t i = 0; i < a.rad.size(); ++i)
            if (m >> i & 1)
                mm |= static_cast<std::size_t>(1) << idx[i];
        r.c[mm] = r.c[mm] + a.c[m];
    }
    return r;
}

inline QS compact(const QS& a)
{
    if (a.rad.empty())
        return a;
    std::size_t used = 0;
    for (std::size_t m = 0; m < a.c.size(); ++m)
        if (sgn(a.c[m]) != 0)
            used |= m;
    if (used == (static_cast<std::size_t>(1) << a.rad.size()) - 1)
        return a;
    std::vector<int> idx(a.rad.size(), -1);
    QS r;
    for (std::size_t i = 0; i < a.rad.size(); ++i)
        if (used >> i & 1) {
            idx[i] = static_cast<int>(r.rad.size());
            r.rad.push_back(a.rad[i]);
            r.sr.push_back(a.sr[i]);
        }
    r.c.assign(static_cast<std::size_t>(1) << r.rad.size(), zeroRat());
    for (std::size_t m = 0; m < a.c.size(); ++m) {
        if (sgn(a.c[m]) == 0)
            continue;
        std::size_t mm = 0;
        for (std::size_t i = 0; i < a.rad.size(); ++i)
            if (m >> i & 1)
                mm |= static_cast<std::size_t>(1) << idx[i];
        r.c[mm] = a.c[m];
    }
    return r;
}

inline void unify(const QS& a, const QS& b, std::vector<Rat>& rad, std::vector<long double>& sr)
{
    rad = a.rad;
    sr = a.sr;
    for (std::size_t i = 0; i < b.rad.size(); ++i) {
        bool found = false;
        for (std::size_t j = 0; j < rad.size() && !found; ++j)
            found = eq(b.rad[i], rad[j]);
        if (!found) {
            rad.push_back(b.rad[i]);
            sr.push_back(b.sr[i]);
        }
    }
    if (rad.size() > 6)
        throw std::runtime_error("too many radicals");
}

inline QS operator+(const QS& a, const QS& b)
{
    if (a.rad.empty() && b.rad.empty())
        return qs(a.c[0] + b.c[0]);
    std::vector<Rat> rad;
    std::vector<long double> sr;
    unify(a, b, rad, sr);
    QS A = lift(a, rad, sr);
    const QS B = lift(b, rad, sr);
    for (std::size_t m = 0; m < A.c.size(); ++m)
        A.c[m] = A.c[m] + B.c[m];
    return compact(A);
}

inline QS operator-(const QS& a)
{
    QS r = a;
    for (Rat& x : r.c)
        x = -x;
    return r;
}

inline QS operator-(const QS& a, const QS& b) { return a + (-b); }

inline QS operator*(const QS& a, const QS& b)
{
    if (a.rad.empty() && b.rad.empty())
        return qs(a.c[0] * b.c[0]);
    std::vector<Rat> rad;
    std::vector<long double> sr;
    unify(a, b, rad, sr);
    const QS A = lift(a, rad, sr), B = lift(b, rad, sr);
    QS r;
    r.rad = rad;
    r.sr = sr;
    r.c.assign(A.c.size(), zeroRat());
    for (std::size_t i = 0; i < A.c.size(); ++i) {
        if (sgn(A.c[i]) == 0)
            continue;
        for (std::size_t j = 0; j < B.c.size(); ++j) {
            if (sgn(B.c[j]) == 0)
                continue;
            Rat t = A.c[i] * B.c[j];
            const std::size_t common = i & j;
            for (std::size_t k = 0; k < rad.size(); ++k)
                if (common >> k & 1)
                    t = t * rad[k];
            r.c[i ^ j] = r.c[i ^ j] + t;
        }
    }
    return compact(r);
}

inline QS operator*(const QS& a, const Rat& b)
{
    QS r = a;
    for (Rat& x : r.c)
        x = x * b;
    return r;
}

// ---- The filter of the signs.
//
// With u = 2^-p the unit roundoff of long double (p = 64 on x87, 53 where it is a double; for
// IEEE quad, p = 113, read u as 2^-64, the truncation to 96 bits): a rational is approximated
// within 8u (the top 96 bits of numerator and denominator, rounded, then
// one division), a root within 5u, a term of k roots within (8 + 6k) u and the sum of n terms
// within (8 + 6k + n) u of the sum of the magnitudes; the bound kApproxBound holds that for every
// QS of the oracle (k <= 6, n <= 64). The values are taken
// scaled, m 2^E with a long exponent apart, so that nothing overflows or underflows at any size
// of the doubles (where long double is a double its exponent range is that of the inputs and
// their products would leave it). Scaling by powers of two commutes with rounding, so on x87,
// where nothing under- or overflowed, the scaled values are the former ones times 2^-E bit for
// bit and every decision is the same. A term whose scaled value falls below the subnormals when
// aligned to the largest is under 2^-1000 of it: its loss is far inside the bound.

// The relative bound of the filter: 2^13 (2u) = 2^(14-p), 2^-50 on x87 and 2^-39 for a 53-bit
// long double; at most 2^-50 for a longer one (IEEE quad, p = 113: there the top 96 bits of a
// numerator or denominator, 2^-64 of it, dominate the error, and 2^-50 is 2^14 times that).
inline const long double kApproxBound =
    std::ldexp(1.0L, std::max(14 - std::numeric_limits<long double>::digits, -50));

// m 2^e with m = 0 or 1/2 <= |m| < 1.
struct Scaled {
    long double m = 0.0L;
    long e = 0;
};

inline Scaled scaledOf(long double v, long e)
{
    Scaled r;
    if (v == 0.0L)
        return r;
    int k = 0;
    r.m = std::frexp(v, &k);
    r.e = e + k;
    return r;
}

// approx(a) as m 2^e: its quotient of mantissas and the exponent apart.
inline Scaled approxScaled(const Rat& a)
{
    if (a.n.s == 0)
        return Scaled();
    long en = 0, ed = 0;
    const long double n = approxMant(a.n, en), d = approxMant(a.d, ed);
    return scaledOf(n / d, en - ed);
}

// sqrt(approx(r)) as m 2^e: the root of the quotient (doubled for an odd exponent, exactly), with
// half the exponent; the same rounding as the root of approx(r) itself.
inline Scaled rootScaled(const Rat& r)
{
    if (r.n.s == 0)
        return Scaled();
    long en = 0, ed = 0;
    long double q = approxMant(r.n, en) / approxMant(r.d, ed);
    long ex = en - ed;
    if (ex % 2 != 0) {
        q *= 2.0L;
        ex -= 1;
    }
    return scaledOf(std::sqrt(q), ex / 2);
}

// |value - v 2^E| <= e 2^E; false if a value is not finite (a sign the filter does not know).
inline bool approxQSScaled(const QS& a, long double& v, long double& e, long& E)
{
    Scaled root[8];
    for (std::size_t k = 0; k < a.rad.size() && k < 8; ++k)
        root[k] = rootScaled(a.rad[k]);
    Scaled term[64];
    std::size_t nt = 0;
    bool any = false;
    E = 0;
    for (std::size_t m = 0; m < a.c.size() && m < 64; ++m) {
        if (sgn(a.c[m]) == 0)
            continue;
        Scaled t = approxScaled(a.c[m]);
        for (std::size_t k = 0; k < a.rad.size(); ++k)
            if (m >> k & 1)
                t = scaledOf(t.m * root[k].m, t.e + root[k].e);
        term[nt++] = t;
        if (t.m != 0.0L && (!any || t.e > E)) {
            E = t.e;
            any = true;
        }
    }
    v = 0.0L;
    long double mag = 0.0L;
    for (std::size_t i = 0; i < nt; ++i) {
        const long d = term[i].e - E;
        const long double t = d < -20000 ? 0.0L : std::ldexp(term[i].m, static_cast<int>(d));
        v += t;
        mag += std::fabs(t);
    }
    e = mag * kApproxBound;
    return std::isfinite(v) && std::isfinite(e);
}

// |value - v| <= e, in plain long doubles (for the boxes of drawing_oracle.h): the scaled values
// moved back, infinite e where that leaves the normal range or the sum is under 2^-16000 (x87).
inline void approxQS(const QS& a, long double& v, long double& e)
{
    constexpr int p = std::numeric_limits<long double>::digits;
    const long double kFloor = std::ldexp(std::numeric_limits<long double>::denorm_min(), 445);   // 2^-16000 on x87
    const long double kSafe = std::ldexp(std::numeric_limits<long double>::min(), p + 8);          // under kFloor on x87
    long double vs = 0.0L, es = 0.0L;
    long E = 0;
    const bool ok = approxQSScaled(a, vs, es, E) && E < 20000 && E > -20000;
    v = ok ? std::ldexp(vs, static_cast<int>(E)) : 0.0L;
    e = ok ? std::ldexp(es, static_cast<int>(E)) : 0.0L;
    // e = mag kApproxBound, so e < kFloor kApproxBound is mag < 2^-16000; kSafe catches (a 53-bit
    // long double only) a bound that leaves the normal numbers.
    if (!ok || !std::isfinite(v) || !std::isfinite(e) || e < kFloor * kApproxBound || (es != 0.0L && e < kSafe)) {
        v = 0.0L;
        e = HUGE_VALL;
    }
}

inline long double approx(const QS& a)
{
    long double v, e;
    approxQS(a, v, e);
    return v;
}

inline void reduceAll(QS& a)
{
    for (Rat& x : a.c)
        reduce(x);
    for (Rat& x : a.rad)
        reduce(x);
}

inline int signExact(const QS& a)
{
    int h = -1;
    for (std::size_t m = 0; m < a.c.size(); ++m)
        if (sgn(a.c[m]) != 0)
            for (std::size_t k = 0; k < a.rad.size(); ++k)
                if (m >> k & 1)
                    h = std::max(h, static_cast<int>(k));
    if (h < 0)
        return a.c.empty() ? 0 : sgn(a.c[0]);
    // a = P + Q sqrt(r_h), P and Q free of r_h.
    QS P = a, Q = a;
    for (std::size_t m = 0; m < a.c.size(); ++m)
        Q.c[m] = zeroRat();
    const std::size_t bit = static_cast<std::size_t>(1) << h;
    for (std::size_t m = 0; m < a.c.size(); ++m)
        if (m & bit) {
            Q.c[m & ~bit] = a.c[m];
            P.c[m] = zeroRat();
        }
    if (sgn(a.rad[static_cast<std::size_t>(h)]) == 0)
        return signExact(P);
    const int sP = signExact(P), sQ = signExact(Q);
    if (sQ == 0)
        return sP;
    if (sP == 0)
        return sQ;
    if (sP == sQ)
        return sP;
    QS T = P * P - Q * Q * a.rad[static_cast<std::size_t>(h)];
    if (T.rad.empty())
        return sP * (T.c.empty() ? 0 : sgn(T.c[0]));   // rational: no need to reduce it
    reduceAll(T);
    return sP * signExact(T);
}

inline int sign(const QS& a)
{
    long double v = 0.0L, e = 0.0L;
    long E = 0;
    if (!approxQSScaled(a, v, e, E)) {
        v = 0.0L;
        e = HUGE_VALL;
    }
    if (v > e) {
        ++counters().filtered;
        return 1;
    }
    if (v < -e) {
        ++counters().filtered;
        return -1;
    }
    ++counters().exact;
    return signExact(a);
}

inline int cmp(const QS& a, const QS& b) { return sign(a - b); }

} // namespace xo
