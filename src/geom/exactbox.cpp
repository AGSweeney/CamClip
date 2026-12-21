// CamClip v1. SPDX-License-Identifier: MIT
//
// The exact box of a loop (I5, region.h Contour::bounds): every
// side is the exact extreme of the loop rounded outward to a double (the least box with double
// sides that holds every point of the loop). Directed rounding is monotone, so a loop inside
// another (closed) has its box inside the other's, which the rounded extremes of pathBounds do
// not ensure: an arc whose circle's extreme lies a few units of the last place beyond its end,
// or a rounded centre and radius, can put a hole's box one unit outside its outer loop's box.
//
// For an arc from a to b with bulge B (finite, |B| <= 2^100, a != b), chord d = b - a, c = |d|,
// D = c^2, the centre is m + k (-d.y, d.x) with k = (1 - B^2) / (4 B) and the radius
// r = c (1 + B^2) / (4 |B|). Its circle's extreme centre + r e in the axis direction e lies on
// the closed arc iff it is on the bulge's side of the chord: cross(d, X - a) = k D + r cross(d, e),
// times sgn(B), at most 0, that is (multiplied by 4 |B| / c > 0)
//
//     (1 - B^2) c + sgn(B) (1 + B^2) cross(d, e) <= 0.
//
// And for a double t and the extreme coordinate x = centre.x + s r (s = +1 or -1, e along x),
// t - x times 4 |B| is U - s V c with U = 4 |B| t - 2 |B| (a.x + b.x) + sgn(B) d.y (1 - B^2) and
// V = 1 + B^2 (along y: U = 4 |B| t - 2 |B| (a.y + b.y) - sgn(B) d.x (1 - B^2)). Both are signs of
// P + Q sqrt(D) with P, Q, D polynomials in the doubles, decided here exactly with integers times
// powers of two (no rounding, no overflow or underflow at any exponent).
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

#include "geom/arcmath.h"

namespace camclip {
namespace detail {
namespace {

// Little-endian 32-bit words: up to kInline of them in place (the values of an arc's
// decisions), more on the heap (where exponents far apart are aligned).
class Mag {
public:
    static constexpr std::size_t kInline = 24;
    std::size_t          size() const { return m_n; }
    bool                 empty() const { return m_n == 0; }
    std::uint32_t*       data() { return m_n > kInline ? m_heap.data() : m_inline; }
    const std::uint32_t* data() const { return m_n > kInline ? m_heap.data() : m_inline; }
    std::uint32_t&       operator[](std::size_t i) { return data()[i]; }
    std::uint32_t        operator[](std::size_t i) const { return data()[i]; }
    std::uint32_t        back() const { return data()[m_n - 1]; }
    void                 assign(std::size_t n, std::uint32_t v)
    {
        if (n > kInline)
            m_heap.assign(n, v);
        else
            std::fill(m_inline, m_inline + n, v);
        m_n = n;
    }
    // To n words, the new ones v (n at least the size).
    void grow(std::size_t n, std::uint32_t v)
    {
        if (n <= m_n)
            return;
        if (n > kInline) {
            if (m_n <= kInline)
                m_heap.assign(m_inline, m_inline + m_n);
            m_heap.resize(n, v);
        } else {
            std::fill(m_inline + m_n, m_inline + n, v);
        }
        m_n = n;
    }
    // The first n words (n at most the size).
    void shrink(std::size_t n)
    {
        if (n <= kInline && m_n > kInline)
            std::copy(m_heap.begin(), m_heap.begin() + static_cast<std::ptrdiff_t>(n), m_inline);
        else if (n > kInline)
            m_heap.resize(n);
        m_n = n;
    }
    // Without the k lowest words (k at most the size).
    void dropLow(std::size_t k)
    {
        std::uint32_t* w = data();
        std::copy(w + k, w + m_n, w);
        shrink(m_n - k);
    }

private:
    std::uint32_t              m_inline[kInline] = {};
    std::vector<std::uint32_t> m_heap;
    std::size_t                m_n = 0;
};

// sign * mag * 2^exp, mag without high zero words; 0 has sign 0.
struct Dy {
    int  sign = 0;
    Mag  mag;
    long exp = 0;
};

void trim(Dy& x)
{
    std::size_t n = x.mag.size();
    while (n > 0 && x.mag[n - 1] == 0)
        --n;
    x.mag.shrink(n);
    std::size_t low = 0;
    while (low < x.mag.size() && x.mag[low] == 0)
        ++low;
    if (low > 0) {
        x.mag.dropLow(low);
        x.exp += 32 * static_cast<long>(low);
    }
    if (x.mag.empty()) {
        x.sign = 0;
        x.exp = 0;
    }
}

Dy fromDouble(double v)
{
    Dy x;
    if (v == 0.0)
        return x;
    int e = 0;
    const double f = std::frexp(std::fabs(v), &e);   // [0.5, 1), exact for subnormals too
    const std::uint64_t m = static_cast<std::uint64_t>(std::ldexp(f, 53));
    x.sign = v < 0.0 ? -1 : 1;
    x.mag.assign(2, 0);
    x.mag[0] = static_cast<std::uint32_t>(m & 0xffffffffu);
    x.mag[1] = static_cast<std::uint32_t>(m >> 32);
    x.exp = e - 53;
    trim(x);
    return x;
}

Dy mul(const Dy& a, const Dy& b)
{
    Dy x;
    if (a.sign == 0 || b.sign == 0)
        return x;
    x.mag.assign(a.mag.size() + b.mag.size(), 0);
    for (std::size_t i = 0; i < a.mag.size(); ++i) {
        std::uint64_t carry = 0;
        for (std::size_t j = 0; j < b.mag.size(); ++j) {
            const std::uint64_t t = static_cast<std::uint64_t>(a.mag[i]) * b.mag[j] + x.mag[i + j] + carry;
            x.mag[i + j] = static_cast<std::uint32_t>(t & 0xffffffffu);
            carry = t >> 32;
        }
        std::size_t k = i + b.mag.size();
        while (carry != 0) {
            const std::uint64_t t = static_cast<std::uint64_t>(x.mag[k]) + carry;
            x.mag[k] = static_cast<std::uint32_t>(t & 0xffffffffu);
            carry = t >> 32;
            ++k;
        }
    }
    x.sign = a.sign * b.sign;
    x.exp = a.exp + b.exp;
    trim(x);
    return x;
}

// The magnitude of x shifted left by s >= 0 bits.
Mag shifted(const Mag& m, long s)
{
    const std::size_t words = static_cast<std::size_t>(s / 32);
    const int bits = static_cast<int>(s % 32);
    Mag r;
    r.assign(m.size() + words + 1, 0);
    for (std::size_t i = 0; i < m.size(); ++i) {
        const std::uint64_t t = static_cast<std::uint64_t>(m[i]) << bits;
        r[i + words] |= static_cast<std::uint32_t>(t & 0xffffffffu);
        r[i + words + 1] |= static_cast<std::uint32_t>(t >> 32);
    }
    return r;
}

int compareMag(const Mag& a, const Mag& b)
{
    std::size_t na = a.size(), nb = b.size();
    while (na > 0 && a[na - 1] == 0)
        --na;
    while (nb > 0 && b[nb - 1] == 0)
        --nb;
    if (na != nb)
        return na < nb ? -1 : 1;
    for (std::size_t i = na; i-- > 0;)
        if (a[i] != b[i])
            return a[i] < b[i] ? -1 : 1;
    return 0;
}

Dy add(const Dy& a, const Dy& b)
{
    if (a.sign == 0)
        return b;
    if (b.sign == 0)
        return a;
    const long e = std::min(a.exp, b.exp);
    Mag ma = shifted(a.mag, a.exp - e), mb = shifted(b.mag, b.exp - e);
    const std::size_t n = std::max(ma.size(), mb.size()) + 1;
    ma.grow(n, 0);
    mb.grow(n, 0);
    Dy x;
    x.exp = e;
    x.mag.assign(n, 0);
    if (a.sign == b.sign) {
        std::uint64_t carry = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const std::uint64_t t = static_cast<std::uint64_t>(ma[i]) + mb[i] + carry;
            x.mag[i] = static_cast<std::uint32_t>(t & 0xffffffffu);
            carry = t >> 32;
        }
        x.sign = a.sign;
    } else {
        const int c = compareMag(ma, mb);
        if (c == 0)
            return Dy();
        const Mag& big = c > 0 ? ma : mb;
        const Mag& small = c > 0 ? mb : ma;
        std::int64_t borrow = 0;
        for (std::size_t i = 0; i < n; ++i) {
            std::int64_t t = static_cast<std::int64_t>(big[i]) - small[i] - borrow;
            borrow = t < 0 ? 1 : 0;
            if (t < 0)
                t += static_cast<std::int64_t>(1) << 32;
            x.mag[i] = static_cast<std::uint32_t>(t);
        }
        x.sign = c > 0 ? a.sign : b.sign;
    }
    trim(x);
    return x;
}

Dy neg(Dy x)
{
    x.sign = -x.sign;
    return x;
}

Dy sub(const Dy& a, const Dy& b) { return add(a, neg(b)); }

// The sign of P + Q sqrt(D), D >= 0.
int signWithRoot(const Dy& P, const Dy& Q, const Dy& D)
{
    if (Q.sign == 0 || D.sign == 0)
        return P.sign;
    if (P.sign == 0 || P.sign == Q.sign)
        return Q.sign;
    // Opposite signs: the sign of P unless Q^2 D is the larger.
    const Dy diff = sub(mul(P, P), mul(mul(Q, Q), D));
    return P.sign * diff.sign;
}

// The data of an arc that the decisions share.
struct ArcData {
    double a[2], b[2];       // ends, by axis
    Dy     d[2];             // b - a, by axis
    Dy     D;                // |d|^2
    Dy     absB, oneMinus, onePlus;
    int    sB = 1;
};

ArcData arcData(Point a, Point b, double bulge)
{
    ArcData A;
    A.a[0] = a.x;
    A.a[1] = a.y;
    A.b[0] = b.x;
    A.b[1] = b.y;
    for (int k = 0; k < 2; ++k)
        A.d[k] = sub(fromDouble(A.b[k]), fromDouble(A.a[k]));
    A.D = add(mul(A.d[0], A.d[0]), mul(A.d[1], A.d[1]));
    A.sB = bulge > 0.0 ? 1 : -1;
    A.absB = fromDouble(std::fabs(bulge));
    const Dy B2 = mul(A.absB, A.absB), one = fromDouble(1.0);
    A.oneMinus = sub(one, B2);
    A.onePlus = add(one, B2);
    return A;
}

// Whether the extreme of the arc's circle along axis (0: x, 1: y) in the direction s lies on the
// closed arc: (1 - B^2) c + sgn(B) (1 + B^2) cross(d, e) <= 0, cross(d, (s, 0)) = -s d.y and
// cross(d, (0, s)) = s d.x.
bool extremeOnArc(const ArcData& A, int axis, int s)
{
    Dy w = axis == 0 ? A.d[1] : A.d[0];
    if ((axis == 0 ? -s : s) < 0)
        w = neg(w);
    Dy P = mul(A.onePlus, w);
    if (A.sB < 0)
        P = neg(P);
    return signWithRoot(P, A.oneMinus, A.D) <= 0;
}

// The sign of t minus the extreme coordinate (centre + s r along axis), exactly.
int signFromExtreme(const ArcData& A, int axis, int s, double t)
{
    const Dy four = fromDouble(4.0), two = fromDouble(2.0);
    Dy U = sub(mul(mul(four, A.absB), fromDouble(t)), mul(mul(two, A.absB), add(fromDouble(A.a[axis]), fromDouble(A.b[axis]))));
    Dy cross = mul(axis == 0 ? A.d[1] : A.d[0], A.oneMinus);   // d.y (1 - B^2) or d.x (1 - B^2)
    if ((axis == 0 ? A.sB : -A.sB) < 0)
        cross = neg(cross);
    U = add(U, cross);
    const Dy Q = s > 0 ? neg(A.onePlus) : A.onePlus;
    return signWithRoot(U, Q, A.D);
}

// The doubles in their order as integers (and back): finite doubles only.
std::int64_t keyOf(double x)
{
    std::int64_t bits = 0;
    std::memcpy(&bits, &x, sizeof bits);
    return bits < 0 ? -(bits & INT64_MAX) : bits;
}

double ofKey(std::int64_t k)
{
    const std::int64_t bits = k < 0 ? ((-k) | INT64_MIN) : k;
    double x = 0.0;
    std::memcpy(&x, &bits, sizeof x);
    return x;
}

// The extreme coordinate rounded outward (s = -1: the largest double at or below it; s = +1: the
// least at or above it), from the double estimate x0. The estimate can be off by many units
// where centre and radius nearly cancel, so the doubles are searched as integers: steps from x0
// doubling until the answer is bracketed, then halving (at most about 2 x 64 exact signs).
double outwardExtreme(const ArcData& A, int axis, int s, double x0)
{
    // The estimate is the rounded centre plus or minus the rounded radius, which is not finite
    // where the radius is beyond the doubles (|bulge| near 2^-1074: r = c (1 + B^2) / (4 |B|)), or
    // NaN where an infinite centre and radius cancel. The extreme itself is finite: it lies on
    // the arc, within its sagitta |B| c / 2 of the chord. So the search then starts from the end
    // on the side s, which the extreme is at or beyond.
    if (!std::isfinite(x0))
        x0 = s > 0 ? std::max(A.a[axis], A.b[axis]) : std::min(A.a[axis], A.b[axis]);
    const std::int64_t lo0 = keyOf(-DBL_MAX), hi0 = keyOf(DBL_MAX);
    // good(k): the double of key k is on the box's side of the extreme (at or below it for s < 0,
    // at or above it for s > 0). good is monotone in k: true below a key for s < 0, above for s > 0.
    auto good = [&](std::int64_t k) {
        const int g = signFromExtreme(A, axis, s, ofKey(k));
        return s < 0 ? g <= 0 : g >= 0;
    };
    const std::int64_t k0 = keyOf(x0);
    // Find good key g and bad key b adjacent: for s < 0 the largest good key, for s > 0 the least.
    const int toward = s < 0 ? 1 : -1;     // the direction from good keys to bad ones
    std::int64_t good0 = 0, bad0 = 0;
    if (good(k0)) {
        good0 = k0;
        std::int64_t step = 1;
        for (;;) {
            const std::int64_t k = toward > 0 ? (good0 >= hi0 - step ? hi0 : good0 + step) : (good0 <= lo0 + step ? lo0 : good0 - step);
            if (!good(k)) {
                bad0 = k;
                break;
            }
            good0 = k;
            if (k == hi0 || k == lo0)
                return ofKey(k);
            if (step < (static_cast<std::int64_t>(1) << 61))
                step *= 2;
        }
    } else {
        bad0 = k0;
        std::int64_t step = 1;
        for (;;) {
            const std::int64_t k = toward > 0 ? (bad0 <= lo0 + step ? lo0 : bad0 - step) : (bad0 >= hi0 - step ? hi0 : bad0 + step);
            if (good(k)) {
                good0 = k;
                break;
            }
            bad0 = k;
            if (k == hi0 || k == lo0)
                return ofKey(k);
            if (step < (static_cast<std::int64_t>(1) << 61))
                step *= 2;
        }
    }
    // good0 and bad0 now differ by at most one step (2^61 at most): no overflow.
    while ((toward > 0 ? bad0 - good0 : good0 - bad0) > 1) {
        const std::int64_t mid = good0 / 2 + bad0 / 2 + (good0 % 2 + bad0 % 2) / 2;
        if (good(mid))
            good0 = mid;
        else
            bad0 = mid;
    }
    return ofKey(good0);
}

// ---- The filter: the same two quantities in double-double arithmetic (about 104 bits), with a
// bound on their error, decide wherever they are farther than that bound from the answer's
// boundary; the exact integers above decide the rest (an extreme at or next to an end, an
// extreme next to a double). Used only where no high word can overflow or underflow:
// coordinates at most 2^450, chord components 0 or at least 2^-450 in size, |bulge| in
// [2^-100, 2^100]; every product and quotient of high words below then stays 0 or inside
// [2^-950, 2^950], where Dekker's product is exact (it needs 2^-969). A low word can be
// subnormal (the low word of b.x - a.x for a.x = 1, b.x = 2^-1000) and a product with one can
// underflow: each such operation errs by at most 2^-1075 absolutely, at most 16 are chained, and
// 2^-1070 is far below 2^-90 of the smallest size (2^-950) the bound below holds. Otherwise each
// operation errs by at most a few units of 2^-104 of the sizes it combines, so 2^-90 times the
// sum of the sizes of the terms bounds the error with a wide margin.

struct DD {
    double hi = 0.0, lo = 0.0;
};

DD twoSumDD(double a, double b)
{
    const double s = a + b, bb = s - a;
    return DD{s, (a - (s - bb)) + (b - bb)};
}

DD quick(double a, double b)
{
    const double s = a + b;
    return DD{s, b - (s - a)};
}

void split(double a, double& hi, double& lo)
{
    const double t = 134217729.0 * a;   // 2^27 + 1
    hi = t - (t - a);
    lo = a - hi;
}

DD twoProdDD(double a, double b)
{
    const double p = a * b;
    double ah = 0.0, al = 0.0, bh = 0.0, bl = 0.0;
    split(a, ah, al);
    split(b, bh, bl);
    return DD{p, ((ah * bh - p) + ah * bl + al * bh) + al * bl};
}

DD addDD(DD x, DD y)
{
    DD s = twoSumDD(x.hi, y.hi);
    return quick(s.hi, s.lo + (x.lo + y.lo));
}

DD negDD(DD x) { return DD{-x.hi, -x.lo}; }

DD mulDD(DD x, DD y)
{
    DD p = twoProdDD(x.hi, y.hi);
    return quick(p.hi, p.lo + (x.hi * y.lo + x.lo * y.hi));
}

DD divDD(DD x, double d)
{
    const double q1 = x.hi / d;
    const DD r = addDD(x, negDD(twoProdDD(q1, d)));
    return quick(q1, r.hi / d);
}

DD sqrtDD(DD x)
{
    if (!(x.hi > 0.0))
        return DD{};
    const double s = std::sqrt(x.hi);
    const DD r = addDD(x, negDD(twoProdDD(s, s)));
    return quick(s, r.hi / (2.0 * s));
}

double sizeDD(DD x) { return std::fabs(x.hi); }

bool filterable(Point a, Point b, double bulge)
{
    const double big = 0x1p450, small = 0x1p-450;
    for (const double v : {a.x, a.y, b.x, b.y})
        if (!(std::fabs(v) <= big))
            return false;
    for (const double v : {b.x - a.x, b.y - a.y})   // only for the sizes: rounded
        if (v != 0.0 && !(std::fabs(v) >= 2.0 * small))
            return false;
    const double ab = std::fabs(bulge);
    return ab >= 0x1p-100 && ab <= 0x1p100;
}

struct ArcDD {
    DD     d[2], c, onePlus, oneMinus, mid2[2];   // chord, |chord|, 1 + B^2, 1 - B^2, a + b
    double absB = 0.0;
    int    sB = 1;
};

ArcDD arcDD(Point a, Point b, double bulge)
{
    ArcDD A;
    A.d[0] = twoSumDD(b.x, -a.x);
    A.d[1] = twoSumDD(b.y, -a.y);
    A.mid2[0] = twoSumDD(a.x, b.x);
    A.mid2[1] = twoSumDD(a.y, b.y);
    A.c = sqrtDD(addDD(mulDD(A.d[0], A.d[0]), mulDD(A.d[1], A.d[1])));
    A.absB = std::fabs(bulge);
    A.sB = bulge > 0.0 ? 1 : -1;
    const DD b2 = twoProdDD(A.absB, A.absB);
    A.onePlus = addDD(DD{1.0, 0.0}, b2);
    A.oneMinus = addDD(DD{1.0, 0.0}, negDD(b2));
    return A;
}

// The membership of extremeOnArc: +1 on the arc, -1 not, 0 the filter cannot tell.
int extremeOnArcDD(const ArcDD& A, int axis, int s)
{
    DD w = axis == 0 ? A.d[1] : A.d[0];
    if ((axis == 0 ? -s : s) < 0)
        w = negDD(w);
    DD P = mulDD(A.onePlus, w);
    if (A.sB < 0)
        P = negDD(P);
    const DD Qc = mulDD(A.oneMinus, A.c);
    const DD m = addDD(P, Qc);
    const double err = 0x1p-90 * (sizeDD(P) + (1.0 + A.absB * A.absB) * sizeDD(A.c));
    if (m.hi < -err)
        return 1;
    if (m.hi > err)
        return -1;
    return 0;
}

// The extreme coordinate (centre + s r along axis) and a bound on its error.
DD extremeDD(const ArcDD& A, int axis, int s, double& err)
{
    // centre.x = (a.x + b.x) / 2 - d.y (1 - B^2) / (4 B), centre.y = (a.y + b.y) / 2 + d.x (1 - B^2) / (4 B).
    const double fourB = 4.0 * A.absB * A.sB;
    DD k = divDD(mulDD(axis == 0 ? A.d[1] : A.d[0], A.oneMinus), fourB);
    if (axis == 0)
        k = negDD(k);
    const DD mid = DD{0.5 * A.mid2[axis].hi, 0.5 * A.mid2[axis].lo};
    const DD r = divDD(mulDD(A.c, A.onePlus), 4.0 * A.absB);
    const DD x = addDD(addDD(mid, k), s > 0 ? r : negDD(r));
    err = 0x1p-90 * (sizeDD(mid) + sizeDD(k) + sizeDD(r) + (1.0 + A.absB * A.absB) * (sizeDD(A.d[0]) + sizeDD(A.d[1])) / (4.0 * A.absB));
    return x;
}

// The outward rounding of extremeDD where it is certain: true and *out set, else false.
bool outwardDD(DD x, double err, int s, double& out)
{
    double t = x.hi;
    if (s < 0 && x.lo < 0.0)
        t = std::nextafter(t, -HUGE_VAL);
    if (s > 0 && x.lo > 0.0)
        t = std::nextafter(t, HUGE_VAL);
    if (!std::isfinite(t))
        return false;
    const double n = std::nextafter(t, s < 0 ? HUGE_VAL : -HUGE_VAL);
    // x - t and x - n: x.hi - t and x.hi - n are exact (neighbours, or x.hi itself; Sterbenz).
    const double xt = (x.hi - t) + x.lo, xn = (x.hi - n) + x.lo;
    // The rounding of these two sums is far below err (err is above 2^-90 of x).
    if (s < 0 && xt > err && -xn > err) {      // t below x, its successor above
        out = t;
        return true;
    }
    if (s > 0 && -xt > err && xn > err) {      // t above x, its predecessor below
        out = t;
        return true;
    }
    return false;
}

// Whether x is within err of the double t = x.hi and clear of t's neighbours: its outward rounding
// is then t or the next double outward, and one exact sign (t against the extreme) tells which.
bool besideDouble(DD x, double err)
{
    const double up = std::nextafter(x.hi, HUGE_VAL), dn = std::nextafter(x.hi, -HUGE_VAL);
    const double off = std::fabs(x.lo) + err;
    return std::isfinite(up) && std::isfinite(dn) && off < 0.25 * (up - x.hi) && off < 0.25 * (x.hi - dn);
}

void extendExact(Box& box, Point a, Point b, double bulge)
{
    extendBox(box, a);
    extendBox(box, b);
    if (bulge == 0.0 || same(a, b))
        return;
    if (!std::isfinite(bulge) || std::fabs(bulge) > 0x1p100) {
        extendBoxBySeg(box, a, b, bulge);   // not the form of a region's loop: as pathBounds
        return;
    }
    const bool filter = filterable(a, b, bulge);
    ArcDD F;
    if (filter)
        F = arcDD(a, b, bulge);
    bool haveExact = false;
    ArcData A;
    auto exact = [&]() -> const ArcData& {
        if (!haveExact) {
            A = arcData(a, b, bulge);
            haveExact = true;
        }
        return A;
    };
    Point c;
    double r = 0.0;
    arcCentre(a, b, bulge, c, r);
    for (int axis = 0; axis < 2; ++axis)
        for (int s = -1; s <= 1; s += 2) {
            const int on = filter ? extremeOnArcDD(F, axis, s) : 0;
            if (on < 0 || (on == 0 && !extremeOnArc(exact(), axis, s)))
                continue;
            double x = 0.0;
            bool done = false;
            if (filter) {
                double err = 0.0;
                const DD e = extremeDD(F, axis, s, err);
                done = outwardDD(e, err, s, x);
                if (!done && besideDouble(e, err)) {
                    const int g = signFromExtreme(exact(), axis, s, e.hi);
                    x = (s > 0 ? g >= 0 : g <= 0) ? e.hi : std::nextafter(e.hi, s > 0 ? HUGE_VAL : -HUGE_VAL);
                    done = true;
                }
            }
            if (!done)
                x = outwardExtreme(exact(), axis, s, (axis == 0 ? c.x : c.y) + s * r);
            if (axis == 0)
                extendBox(box, Point{x, a.y});
            else
                extendBox(box, Point{a.x, x});
        }
}

} // namespace

Box pathBoundsExact(const Path& path)
{
    Box box;
    const std::size_t n = path.v.size();
    if (n == 0)
        return box;
    const std::size_t count = path.closed ? n : n - 1;
    for (std::size_t i = 0; i < count; ++i)
        extendExact(box, path.v[i].p, path.v[(i + 1) % n].p, path.v[i].bulge);
    if (count == 0)
        extendBox(box, path.v[0].p);
    return box;
}

} // namespace detail
} // namespace camclip
