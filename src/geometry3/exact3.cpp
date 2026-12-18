// CamClip 1.1. SPDX-License-Identifier: MIT
//
// Exact sums of products of doubles (exact3.h).

#include "geometry3/exact3.h"

#include <cmath>
#include <cstdint>

namespace camclip {
namespace detail3 {

namespace {

// A double is m 2^e, m an integer below 2^53 and -1126 <= e <= 971. A term of three factors and a
// shift of at most 64 has e between -3442 and 2977 and m below 2^159. The positive and the
// negative terms are added as natural numbers with bit 0 at the smallest exponent present: at
// most 6419 + 159 bits and the carries of 32 terms, under 6600 bits.
constexpr int kWords = 106;

struct Wide {
    std::uint64_t w[kWords];
    Wide()
    {
        for (int i = 0; i < kWords; ++i)
            w[i] = 0;
    }
    // Adds the three-word number v shifted left by s bits.
    void add(const std::uint64_t v[3], int s)
    {
        const int q = s / 64, r = s % 64;
        std::uint64_t part[4];
        if (r == 0) {
            part[0] = v[0];
            part[1] = v[1];
            part[2] = v[2];
            part[3] = 0;
        } else {
            part[0] = v[0] << r;
            part[1] = (v[1] << r) | (v[0] >> (64 - r));
            part[2] = (v[2] << r) | (v[1] >> (64 - r));
            part[3] = v[2] >> (64 - r);
        }
        std::uint64_t carry = 0;
        for (int i = q; i < kWords; ++i) {
            const std::uint64_t a = i - q < 4 ? part[i - q] : 0;
            if (a == 0 && carry == 0 && i - q >= 4)
                break;
            const std::uint64_t s1 = w[i] + a;
            const std::uint64_t c1 = s1 < a ? 1u : 0u;
            const std::uint64_t s2 = s1 + carry;
            const std::uint64_t c2 = s2 < carry ? 1u : 0u;
            w[i] = s2;
            carry = c1 + c2;
        }
    }
};

int compareWide(const Wide& a, const Wide& b)
{
    for (int i = kWords; i-- > 0;) {
        if (a.w[i] != b.w[i])
            return a.w[i] > b.w[i] ? 1 : -1;
    }
    return 0;
}

// a - b for a >= b, into a.
void subtractWide(Wide& a, const Wide& b)
{
    std::uint64_t borrow = 0;
    for (int i = 0; i < kWords; ++i) {
        const std::uint64_t x = a.w[i], y = b.w[i];
        const std::uint64_t d1 = x - y;
        const std::uint64_t b1 = x < y ? 1u : 0u;
        const std::uint64_t d2 = d1 - borrow;
        const std::uint64_t b2 = d1 < borrow ? 1u : 0u;
        a.w[i] = d2;
        borrow = b1 + b2;
    }
}

// a * b = hi:lo.
void mul128(std::uint64_t a, std::uint64_t b, std::uint64_t& hi, std::uint64_t& lo)
{
    const std::uint64_t mask = 0xffffffffu;
    const std::uint64_t a0 = a & mask, a1 = a >> 32, b0 = b & mask, b1 = b >> 32;
    const std::uint64_t p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
    const std::uint64_t mid = (p00 >> 32) + (p01 & mask) + (p10 & mask);
    lo = (mid << 32) | (p00 & mask);
    hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
}

// v = sign m 2^e exactly, m < 2^53; false for 0.
bool decompose(double v, int& sign, std::uint64_t& m, int& e)
{
    if (v == 0.0)
        return false;
    int x = 0;
    const double f = std::frexp(std::fabs(v), &x);
    m = static_cast<std::uint64_t>(std::ldexp(f, 53));
    e = x - 53;
    sign = v < 0.0 ? -1 : 1;
    return true;
}

struct Exact {
    Wide pos, neg;
    long emin = 0;
    bool any = false;
};

// The terms as two natural numbers. False when every term is 0.
bool accumulate(const Term3* terms, int count, Exact& out)
{
    int sign[kMaxTerms3];
    std::uint64_t mant[kMaxTerms3][3];
    long ex[kMaxTerms3];
    bool live[kMaxTerms3];
    for (int k = 0; k < count; ++k) {
        const Term3& t = terms[k];
        live[k] = true;
        int sg = t.sign;
        long e = t.shift;
        std::uint64_t v[3] = {1, 0, 0};
        for (int j = 0; j < t.n && live[k]; ++j) {
            int s = 1, ej = 0;
            std::uint64_t m = 0;
            if (!decompose(t.f[j], s, m, ej)) {
                live[k] = false;
                break;
            }
            sg *= s;
            e += ej;
            // v *= m (v below 2^106 before the last factor, so three words hold it).
            std::uint64_t h0, l0, h1, l1, h2, l2;
            mul128(v[0], m, h0, l0);
            mul128(v[1], m, h1, l1);
            mul128(v[2], m, h2, l2);
            (void)h2;
            const std::uint64_t w1 = h0 + l1;
            const std::uint64_t c1 = w1 < h0 ? 1u : 0u;
            v[0] = l0;
            v[1] = w1;
            v[2] = h1 + l2 + c1;
        }
        if (!live[k])
            continue;
        sign[k] = sg;
        mant[k][0] = v[0];
        mant[k][1] = v[1];
        mant[k][2] = v[2];
        ex[k] = e;
        if (!out.any || e < out.emin)
            out.emin = e;
        out.any = true;
    }
    if (!out.any)
        return false;
    for (int k = 0; k < count; ++k) {
        if (!live[k])
            continue;
        (sign[k] > 0 ? out.pos : out.neg).add(mant[k], static_cast<int>(ex[k] - out.emin));
    }
    return true;
}

// The floating-point stage: the sign if its error bound proves it, else 2.
int filterSign(const Term3* terms, int count)
{
    double sum = 0.0, mag = 0.0;
    int factors = 1;
    for (int k = 0; k < count; ++k) {
        const Term3& t = terms[k];
        double p = 1.0;
        bool zero = false;
        for (int j = 0; j < t.n; ++j) {
            if (t.f[j] == 0.0)
                zero = true;
        }
        if (zero)
            continue;
        for (int j = 0; j < t.n; ++j) {
            p *= t.f[j];
            const double a = std::fabs(p);
            if (!(a >= 0x1p-960 && a <= 0x1p+960))
                return 2;                               // a rounding could underflow or overflow
        }
        if (t.n > factors)
            factors = t.n;
        p = std::ldexp(p, t.shift);
        if (!(std::fabs(p) >= 0x1p-960 && std::fabs(p) <= 0x1p+960))
            return 2;                                    // the shift could have rounded
        if (t.sign < 0)
            p = -p;
        sum += p;
        mag += std::fabs(p);
    }
    // Each product errs by at most (factors - 1) u relatively, the sum by (count - 1) u of the
    // sum of magnitudes; mag itself is within (factors + count) u of the true sum of magnitudes.
    const double bound = mag * static_cast<double>(factors + count) * 0x1.01p-53;
    if (sum > bound)
        return 1;
    if (sum < -bound)
        return -1;
    if (mag == 0.0)
        return 0;                                        // every term has a zero factor
    return 2;
}

} // namespace

int exactSign(const Term3* terms, int count, bool filter)
{
    if (filter) {
        const int s = filterSign(terms, count);
        if (s != 2)
            return s;
    }
    Exact e;
    if (!accumulate(terms, count, e))
        return 0;
    return compareWide(e.pos, e.neg);
}

namespace {

// The magnitude of the exact sum held in e as its 64 highest bits top64 (the highest set, a
// sticky bit in bit 0 for any set bit below them) times 2^(x - 63), with its sign; false when
// the sum is 0.
bool topBits(Exact& e, std::uint64_t& top64, long& x, int& sign)
{
    const int c = compareWide(e.pos, e.neg);
    if (c == 0)
        return false;
    Wide* big = c > 0 ? &e.pos : &e.neg;
    const Wide* small = c > 0 ? &e.neg : &e.pos;
    subtractWide(*big, *small);
    int top = kWords - 1;
    while (top > 0 && big->w[top] == 0)
        --top;
    int bit = 63;
    while (((big->w[top] >> bit) & 1u) == 0)
        --bit;
    const long b = 64L * top + bit;                       // the highest bit set
    // The 64 bits from b down (zeros below bit 0).
    top64 = 0;
    for (int i = 0; i < 64; ++i) {
        const long pos = b - i;
        std::uint64_t v = 0;
        if (pos >= 0)
            v = (big->w[pos / 64] >> (pos % 64)) & 1u;
        top64 = (top64 << 1) | v;
    }
    // A set bit below the 64 taken makes the conversion round as the exact value would: bit 0
    // is 11 places below the last kept bit, so it only breaks a tie.
    bool sticky = false;
    for (long pos = b - 64; pos >= 0 && !sticky; --pos) {
        if (big->w[pos / 64] == 0 && pos % 64 == 63) {
            pos -= 63;
            continue;
        }
        sticky = ((big->w[pos / 64] >> (pos % 64)) & 1u) != 0;
    }
    if (sticky)
        top64 |= 1u;
    x = b + e.emin;
    sign = c;
    return true;
}

// The exact sum held in e, rounded to nearest at 53 bits (as exactScaled).
void roundExact(Exact& e, double& mant, long& exp)
{
    mant = 0.0;
    exp = 0;
    std::uint64_t top64 = 0;
    long x = 0;
    int c = 0;
    if (!topBits(e, top64, x, c))
        return;
    double m = std::ldexp(static_cast<double>(top64), -63);   // in [1, 2]
    if (m == 2.0) {
        m = 1.0;
        ++x;
    }
    mant = c > 0 ? m : -m;
    exp = x;
}

// The product of a term as sign v 2^e (v below 2^159 in three words); false when it is 0.
bool termValue(const Term3& t, int& sign, std::uint64_t v[3], long& e)
{
    sign = t.sign;
    e = t.shift;
    v[0] = 1;
    v[1] = 0;
    v[2] = 0;
    for (int j = 0; j < t.n; ++j) {
        int s = 1, ej = 0;
        std::uint64_t m = 0;
        if (!decompose(t.f[j], s, m, ej))
            return false;
        sign *= s;
        e += ej;
        std::uint64_t h0, l0, h1, l1, h2, l2;
        mul128(v[0], m, h0, l0);
        mul128(v[1], m, h1, l1);
        mul128(v[2], m, h2, l2);
        (void)h2;
        const std::uint64_t w1 = h0 + l1;
        const std::uint64_t c1 = w1 < h0 ? 1u : 0u;
        v[0] = l0;
        v[1] = w1;
        v[2] = h1 + l2 + c1;
    }
    return true;
}

} // namespace

void exactScaled(const Term3* terms, int count, double& mant, long& exp)
{
    mant = 0.0;
    exp = 0;
    Exact e;
    if (!accumulate(terms, count, e))
        return;
    roundExact(e, mant, exp);
}

double roundedSumAny(const Term3* terms, std::size_t count)
{
    // Bit 0 at the smallest exponent present: at most 6419 + 159 bits and the carries of 2^40
    // terms, inside the 6784 of Wide.
    Exact e;
    for (std::size_t k = 0; k < count; ++k) {
        int sg = 1;
        long ex = 0;
        std::uint64_t v[3];
        if (!termValue(terms[k], sg, v, ex))
            continue;
        if (!e.any || ex < e.emin)
            e.emin = ex;
        e.any = true;
    }
    if (!e.any)
        return 0.0;
    for (std::size_t k = 0; k < count; ++k) {
        int sg = 1;
        long ex = 0;
        std::uint64_t v[3];
        if (!termValue(terms[k], sg, v, ex))
            continue;
        (sg > 0 ? e.pos : e.neg).add(v, static_cast<int>(ex - e.emin));
    }
    std::uint64_t top64 = 0;
    long x = 0;
    int c = 0;
    if (!topBits(e, top64, x, c))
        return 0.0;
    const double sign = c > 0 ? 1.0 : -1.0;
    if (x >= -1022) {
        // A normal result (or an overflow): the conversion rounds at 53 bits, once.
        double m = std::ldexp(static_cast<double>(top64), -63);   // in [1, 2]
        if (m == 2.0) {
            m = 1.0;
            ++x;
        }
        if (x > 1100)
            return sign * HUGE_VAL;
        return sign * std::ldexp(m, static_cast<int>(x));
    }
    // Below 2^-1022 the doubles are the multiples of 2^-1074: the bits from 2^x down to 2^-1074
    // are kept (keep of them, 0 to 52) and the rest rounded to nearest, ties to even, once. The
    // sticky bit 0 lies below the rounding bit, so it only breaks a tie.
    const long keep = x + 1075;
    if (keep < 0)
        return sign * 0.0;                                   // below 2^-1075: rounds to 0
    const int drop = 64 - static_cast<int>(keep);           // 12 to 64
    std::uint64_t q = drop == 64 ? 0u : top64 >> drop;
    const std::uint64_t rest = drop == 64 ? top64 : top64 & ((std::uint64_t{1} << drop) - 1u);
    const std::uint64_t half = std::uint64_t{1} << (drop - 1);
    if (rest > half || (rest == half && (q & 1u) != 0))
        ++q;
    // q 2^-1074 with q <= 2^52: exact.
    return sign * std::ldexp(static_cast<double>(q), -1074);
}

double roundedSum(const Term3* terms, int count)
{
    double m = 0.0;
    long e = 0;
    exactScaled(terms, count, m, e);
    if (m == 0.0)
        return 0.0;
    if (e > 1100)
        return m * HUGE_VAL;
    if (e < -1200)
        return m * 0.0;
    return std::ldexp(m, static_cast<int>(e));
}

} // namespace detail3
} // namespace camclip
