// CamClip v1. SPDX-License-Identifier: MIT
//
// Exact signs of small polynomials in doubles (exactsign.h).

#include "core/exactsign.h"

#include <cfloat>
#include <cmath>
#include <cstdint>

namespace camclip {
namespace detail {

namespace {

// ---- Sums of products of any finite doubles, in integers.
//
// A double is M 2^E with M an integer, |M| < 2^53, and -1126 <= E <= 971 (subnormals
// included). A product of two, scaled by 2^shift (|shift| <= 8), is M1 M2 2^(E1 + E2 + shift),
// |M1 M2| < 2^106, with E1 + E2 + shift between -2260 and 1950. The positive and the negative
// terms are added up as natural numbers with bit 0 at the smallest exponent present, at most
// 4210 + 106 bits and the carries of eight terms, and compared. Nothing is rounded.

constexpr int kWideWords = 70;           // 4480 bits
constexpr int kMaxTerms = 8;

struct WideSum {
    std::uint64_t w[kWideWords];
    WideSum()
    {
        for (int i = 0; i < kWideWords; ++i)
            w[i] = 0;
    }
    // Adds hi:lo shifted left by s bits.
    void add(std::uint64_t hi, std::uint64_t lo, int s)
    {
        const int q = s / 64, r = s % 64;
        std::uint64_t part[3];
        if (r == 0) {
            part[0] = lo;
            part[1] = hi;
            part[2] = 0;
        } else {
            part[0] = lo << r;
            part[1] = (lo >> (64 - r)) | (hi << r);
            part[2] = hi >> (64 - r);
        }
        std::uint64_t carry = 0;
        for (int i = q; i < kWideWords; ++i) {
            const std::uint64_t add = i - q < 3 ? part[i - q] : 0;
            if (add == 0 && carry == 0 && i - q >= 3)
                break;
            const std::uint64_t s1 = w[i] + add;
            const std::uint64_t c1 = s1 < add ? 1u : 0u;
            const std::uint64_t s2 = s1 + carry;
            const std::uint64_t c2 = s2 < carry ? 1u : 0u;
            w[i] = s2;
            carry = c1 + c2;
        }
    }
};

// a * b = hi:lo for a, b below 2^64.
void mul128(std::uint64_t a, std::uint64_t b, std::uint64_t& hi, std::uint64_t& lo)
{
    const std::uint64_t mask = 0xffffffffu;
    const std::uint64_t a0 = a & mask, a1 = a >> 32, b0 = b & mask, b1 = b >> 32;
    const std::uint64_t p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
    const std::uint64_t mid = (p00 >> 32) + (p01 & mask) + (p10 & mask);
    lo = (mid << 32) | (p00 & mask);
    hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
}

// v = sign * m * 2^e exactly, m < 2^53; false for 0.
bool decompose(double v, int& sign, std::uint64_t& m, int& e)
{
    if (v == 0.0)
        return false;
    int x = 0;
    const double f = std::frexp(std::fabs(v), &x);          // [0.5, 1), exact
    m = static_cast<std::uint64_t>(std::ldexp(f, 53));       // an integer below 2^53, exact
    e = x - 53;
    sign = v < 0.0 ? -1 : 1;
    return true;
}

// ---- Expansions (Shewchuk): exact while no product, and no part of one, underflows or overflows.

// s + e = a + b exactly (Knuth's TwoSum; exact for any finite doubles under gradual underflow).
void twoSumExact(double a, double b, double& s, double& e)
{
    s = a + b;
    const double bv = s - a;
    e = (a - (s - bv)) + (b - bv);
}

// p + e = a b exactly (Dekker's product, no fused multiply-add: -ffp-contract=off) for a and b 0
// or of magnitude within [2^-480, 2^480]: every product and every partial product of the split is
// then a multiple of 2^-1064 below 2^962, and the split itself stays below 2^508.
void twoProductExact(double a, double b, double& p, double& e)
{
    p = a * b;
    const double ca = 134217729.0 * a, cb = 134217729.0 * b;
    const double ah = ca - (ca - a), al = a - ah, bh = cb - (cb - b), bl = b - bh;
    e = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
}

bool expansionSafe(double v)
{
    const double m = std::fabs(v);
    return m == 0.0 || (m >= 0x1p-480 && m <= 0x1p+480);
}

} // namespace

int productSumSign(const double* x, const double* y, const int* s, const int* shift, int count)
{
    int sign[kMaxTerms];
    std::uint64_t hi[kMaxTerms], lo[kMaxTerms];
    int ex[kMaxTerms];
    bool live[kMaxTerms];
    int emin = 0;
    bool any = false;
    for (int k = 0; k < count; ++k) {
        int sx = 0, sy = 0, ex1 = 0, ey1 = 0;
        std::uint64_t mx = 0, my = 0;
        live[k] = decompose(x[k], sx, mx, ex1) && decompose(y[k], sy, my, ey1);
        if (!live[k])
            continue;
        sign[k] = s[k] * sx * sy;
        mul128(mx, my, hi[k], lo[k]);
        ex[k] = ex1 + ey1 + shift[k];
        if (!any || ex[k] < emin)
            emin = ex[k];
        any = true;
    }
    if (!any)
        return 0;
    WideSum pos, neg;
    for (int k = 0; k < count; ++k) {
        if (!live[k])
            continue;
        (sign[k] > 0 ? pos : neg).add(hi[k], lo[k], ex[k] - emin);
    }
    for (int i = kWideWords; i-- > 0;) {
        if (pos.w[i] != neg.w[i])
            return pos.w[i] > neg.w[i] ? 1 : -1;
    }
    return 0;
}

// Whether |a - b| <= eps / 2, exactly. The squares in doubles decide where they are far from
// each other: with (eps / 2)^2 within [2^-900, 2^1000] their relative error is under 2^-49 and
// the absolute error of a square that underflows (2^-1075 each) is under 2^-170 of it, far below
// the margin 2^-40 (and a sum of squares that overflows is far above it). Otherwise the sign of
// (ax - bx)^2 + (ay - by)^2 - (eps / 2)^2 is exact: as an expansion of the exact terms
// (Shewchuk's Grow-Expansion, components in increasing magnitude, not overlapping; its sign is
// that of its largest component) where every part of the differences and eps / 2 is 0 or within
// [2^-480, 2^480], so that no product or part of one underflows; else in integers, from the
// seven products ax ax - 2 ax bx + bx bx + ay ay - 2 ay by + by by - eps eps / 4.
bool chordAtMostHalfEps(Point a, Point b, double eps)
{
    const double h = 0.5 * eps;
    const double dx = a.x - b.x, dy = a.y - b.y;
    const double d2 = dx * dx + dy * dy, h2 = h * h;
    if (h2 >= 0x1p-900 && h2 <= 0x1p1000) {
        if (d2 > h2 * (1.0 + 0x1p-40))
            return false;
        if (d2 < h2 * (1.0 - 0x1p-40))
            return true;
    }
    double dh[2], dl[2];
    twoSumExact(a.x, -b.x, dh[0], dl[0]);
    twoSumExact(a.y, -b.y, dh[1], dl[1]);
    if (!(expansionSafe(dh[0]) && expansionSafe(dl[0]) && expansionSafe(dh[1]) && expansionSafe(dl[1]) &&
          expansionSafe(h) && 2.0 * h == eps)) {
        const double xs[7] = {a.x, a.x, b.x, a.y, a.y, b.y, eps};
        const double ys[7] = {a.x, b.x, b.x, a.y, b.y, b.y, eps};
        const int ss[7] = {1, -1, 1, 1, -1, 1, -1};
        const int sh[7] = {0, 1, 0, 0, 1, 0, -2};
        return productSumSign(xs, ys, ss, sh, 7) <= 0;
    }
    double terms[14];
    int nt = 0;
    for (int c = 0; c < 2; ++c) {
        double p, e;
        twoProductExact(dh[c], dh[c], p, e);
        terms[nt++] = p;
        terms[nt++] = e;
        twoProductExact(2.0 * dh[c], dl[c], p, e);
        terms[nt++] = p;
        terms[nt++] = e;
        twoProductExact(dl[c], dl[c], p, e);
        terms[nt++] = p;
        terms[nt++] = e;
    }
    {
        double p, e;
        twoProductExact(h, h, p, e);
        terms[nt++] = -p;
        terms[nt++] = -e;
    }
    double E[16];
    int ne = 0;
    for (int k = 0; k < nt; ++k) {
        double q = terms[k];
        for (int i = 0; i < ne; ++i) {
            double sum, err;
            twoSumExact(q, E[i], sum, err);
            E[i] = err;
            q = sum;
        }
        E[ne++] = q;
    }
    for (int i = ne - 1; i >= 0; --i)
        if (E[i] != 0.0)
            return E[i] < 0.0;
    return true;                                  // exactly eps / 2
}

} // namespace detail
} // namespace camclip
