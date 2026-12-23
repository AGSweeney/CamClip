// CamClip v1. SPDX-License-Identifier: MIT
//
// The automatic tolerance and the version string.

#include "camclip/options.h"
#include "camclip/version.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <vector>

namespace camclip {

namespace {

// ---- Natural numbers of any size, for the one exact decision below. Little endian.

using Limbs = std::vector<std::uint32_t>;

void trim(Limbs& a)
{
    while (!a.empty() && a.back() == 0)
        a.pop_back();
}

// m * 2^shift.
Limbs shiftedLeft(std::uint64_t m, unsigned shift)
{
    Limbs r(shift / 32 + 3, 0);
    const unsigned word = shift / 32, bit = shift % 32;
    const std::uint32_t lo = static_cast<std::uint32_t>(m & 0xFFFFFFFFu);
    const std::uint32_t hi = static_cast<std::uint32_t>(m >> 32);
    const std::uint64_t a = static_cast<std::uint64_t>(lo) << bit;
    const std::uint64_t b = static_cast<std::uint64_t>(hi) << bit;
    r[word] = static_cast<std::uint32_t>(a & 0xFFFFFFFFu);
    const std::uint64_t mid = (a >> 32) + (b & 0xFFFFFFFFu);      // no carry: the parts are disjoint
    r[word + 1] = static_cast<std::uint32_t>(mid & 0xFFFFFFFFu);
    r[word + 2] = static_cast<std::uint32_t>((b >> 32) + (mid >> 32));
    trim(r);
    return r;
}

int compare(const Limbs& a, const Limbs& b)
{
    if (a.size() != b.size())
        return a.size() < b.size() ? -1 : 1;
    for (std::size_t i = a.size(); i-- > 0;)
        if (a[i] != b[i])
            return a[i] < b[i] ? -1 : 1;
    return 0;
}

Limbs sum(const Limbs& a, const Limbs& b)
{
    const Limbs& big = a.size() >= b.size() ? a : b;
    const Limbs& small = a.size() >= b.size() ? b : a;
    Limbs r(big.size() + 1, 0);
    std::uint64_t carry = 0;
    for (std::size_t i = 0; i < big.size(); ++i) {
        const std::uint64_t s = carry + big[i] + (i < small.size() ? small[i] : 0u);
        r[i] = static_cast<std::uint32_t>(s & 0xFFFFFFFFu);
        carry = s >> 32;
    }
    r[big.size()] = static_cast<std::uint32_t>(carry);
    trim(r);
    return r;
}

// a - b for a >= b.
Limbs difference(const Limbs& a, const Limbs& b)
{
    Limbs r(a.size(), 0);
    std::uint64_t borrow = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        const std::uint64_t take = borrow + (i < b.size() ? b[i] : 0u);
        const std::uint64_t have = a[i];
        if (have >= take) {
            r[i] = static_cast<std::uint32_t>(have - take);
            borrow = 0;
        } else {
            r[i] = static_cast<std::uint32_t>(have + 0x100000000ull - take);
            borrow = 1;
        }
    }
    trim(r);
    return r;
}

Limbs square(const Limbs& a)
{
    Limbs r(2 * a.size() + 1, 0);
    for (std::size_t i = 0; i < a.size(); ++i) {
        std::uint64_t carry = 0;
        for (std::size_t j = 0; j < a.size(); ++j) {
            const std::uint64_t t = static_cast<std::uint64_t>(a[i]) * a[j] + r[i + j] + carry;
            r[i + j] = static_cast<std::uint32_t>(t & 0xFFFFFFFFu);
            carry = t >> 32;
        }
        r[i + a.size()] = static_cast<std::uint32_t>(carry);
    }
    trim(r);
    return r;
}

// The number of binary digits: 2^(n - 1) <= a < 2^n. 0 for 0.
long bitLength(const Limbs& a)
{
    if (a.empty())
        return 0;
    long n = static_cast<long>(a.size() - 1) * 32;
    for (std::uint32_t top = a.back(); top != 0; top >>= 1)
        ++n;
    return n;
}

bool isPowerOfTwo(const Limbs& a)
{
    if (a.empty())
        return false;
    for (std::size_t i = 0; i + 1 < a.size(); ++i)
        if (a[i] != 0)
            return false;
    return (a.back() & (a.back() - 1)) == 0;
}

// |x| = m * 2^e with m a whole number below 2^53. x is finite; e is meaningless for 0.
void decompose(double x, std::uint64_t& m, int& e)
{
    int exponent = 0;
    const double f = std::frexp(std::fabs(x), &exponent);      // f in [0.5, 1), or 0
    m = static_cast<std::uint64_t>(std::ldexp(f, 53));
    e = exponent - 53;
}

// (hi - lo) / 2^scale as a whole number, exactly. hi >= lo, and scale is at most the e of
// decompose() of either.
Limbs extent(double hi, double lo, int scale)
{
    std::uint64_t mh = 0, ml = 0;
    int eh = 0, el = 0;
    decompose(hi, mh, eh);
    decompose(lo, ml, el);
    const Limbs a = mh == 0 ? Limbs() : shiftedLeft(mh, static_cast<unsigned>(eh - scale));
    const Limbs b = ml == 0 ? Limbs() : shiftedLeft(ml, static_cast<unsigned>(el - scale));
    if (std::signbit(hi) != std::signbit(lo) || mh == 0 || ml == 0)
        return sum(a, b);                       // opposite sides of 0, or one of them is 0
    return compare(a, b) >= 0 ? difference(a, b) : difference(b, a);
}

// M, the size of the work inside bounds, as its exponent: M = 2^k is half the
// diagonal of the box rounded up to a power of two, that is, the smallest power of two that
// is not below it. False for an empty box, a box of one point or a box that is not finite.
//
// The decision is exact. Half the diagonal computed in doubles is off by a few units in the
// last place (the two extents round, then the root), which is enough to give a power of two
// just BELOW a half diagonal that lies just above it: M would then not cover the work. So
// the doubles decide only when their result is well clear of a power of two; next to one, or
// where they would overflow or underflow, the extents are taken as the whole numbers they are
// (a double is a whole number times a power of two) and
//
//   (xmax - xmin)^2 + (ymax - ymin)^2 <= (2 * 2^k)^2
//
// is decided by the number of binary digits of the left side. k runs from -1075 (the box
// from 0 to the smallest double) to 1025 (the box of all doubles).
bool workExponent(const Box& bounds, int& k)
{
    if (!std::isfinite(bounds.xmin) || !std::isfinite(bounds.ymin) || !std::isfinite(bounds.xmax)
        || !std::isfinite(bounds.ymax))
        return false;
    if (bounds.empty() || (bounds.xmax == bounds.xmin && bounds.ymax == bounds.ymin))
        return false;

    // Halved before the square root so that a box near the largest double does not overflow.
    const double hx = 0.5 * bounds.xmax - 0.5 * bounds.xmin;
    const double hy = 0.5 * bounds.ymax - 0.5 * bounds.ymin;
    const double half = std::hypot(hx, hy);
    if (half >= 0x1p-900 && half <= 0x1p+900) {
        int exponent = 0;
        const double mantissa = std::frexp(half, &exponent);    // half = mantissa * 2^exponent
        // The true value is within a few parts in 2^53 of half; 2^-40 is a wide margin.
        if (mantissa > 0.5 + 0x1p-40 && mantissa < 1.0 - 0x1p-40) {
            k = exponent;
            return true;
        }
    }

    int scale = 0;
    bool any = false;
    for (double x : {bounds.xmin, bounds.ymin, bounds.xmax, bounds.ymax}) {
        std::uint64_t m = 0;
        int e = 0;
        decompose(x, m, e);
        if (m != 0 && (!any || e < scale)) {
            scale = e;
            any = true;
        }
    }
    const Limbs w = extent(bounds.xmax, bounds.xmin, scale);
    const Limbs h = extent(bounds.ymax, bounds.ymin, scale);
    const Limbs n = sum(square(w), square(h));        // (diagonal / 2^scale)^2, not 0
    // The smallest d with n <= 2^d. Half the diagonal is at most 2^k when
    // n * 2^(2 scale - 2) <= 2^(2 k), that is when d + 2 scale - 2 <= 2 k.
    const long d = isPowerOfTwo(n) ? bitLength(n) - 1 : bitLength(n);
    const long t = d + 2L * scale - 2L;
    k = static_cast<int>(t >= 0 ? (t + 1) / 2 : -((-t) / 2));   // t / 2 rounded up
    return true;
}

// The smallest tolerance and the smallest floor that are returned. Both are normal doubles
// and the floor is exactly a sixteenth of the tolerance down to the last box.
constexpr int kMinToleranceExponent = -1018;
constexpr int kMinFloorExponent = -1022;

// The grid term of the rule in options.h: 32 ulp(X) = 2^(ilogb(X) - 47), with X the largest
// coordinate size of the box. The spacing of the doubles is at most ulp(X) = 2^(ilogb(X) - 52)
// anywhere in the box, so a point computed there with at most two roundings per coordinate at
// the size of the coordinates (a sum, or a midpoint and an offset) is off by at most
// sqrt(2) ulp(X) <= 0.0442 of this term, inside the eps / 16 that 9.2 allows for the
// floating-point evaluation of a point. The points must lie in the box:
// an operation whose results leave the input box (offset, sweep) takes X over the box grown
// by the distance they may leave it by (options.h). For a subnormal X the term is below the
// smallest tolerance and plays no part.
int gridExponent(const Box& bounds)
{
    const double x = std::fmax(std::fmax(std::fabs(bounds.xmin), std::fabs(bounds.xmax)),
                               std::fmax(std::fabs(bounds.ymin), std::fabs(bounds.ymax)));
    return std::ilogb(x) - 47;               // x is finite and not 0 for a box with an extent
}

int largest(int a, int b, int c)
{
    const int ab = a > b ? a : b;
    return ab > c ? ab : c;
}

} // namespace

namespace detail {

// The sign of (half the diagonal of the box) - 2^j, exactly, for a finite box with an extent
// (the input domain). The doubles decide where their result is well
// clear of 2^j (half the diagonal formed in doubles is within a few parts in 2^53 of the true
// value, 2^-40 is a wide margin); next to it the extents are taken as the whole numbers they
// are, as in workExponent() above, and
//
//   half^2 = n 2^(2 scale - 2)  against  2^(2 j),  n = w^2 + h^2 in units of 2^(2 scale),
//
// is decided by comparing n with 2^(2 j - 2 scale + 2).
int compareHalfDiagonal(const Box& bounds, int j)
{
    const double hx = 0.5 * bounds.xmax - 0.5 * bounds.xmin;
    const double hy = 0.5 * bounds.ymax - 0.5 * bounds.ymin;
    const double half = std::hypot(hx, hy);
    const double target = std::ldexp(1.0, j);
    if (!(half < HUGE_VAL))
        return 1;
    if (half > target * (1.0 + 0x1p-40))
        return 1;
    if (half < target * (1.0 - 0x1p-40))
        return -1;
    int scale = 0;
    bool any = false;
    for (double x : {bounds.xmin, bounds.ymin, bounds.xmax, bounds.ymax}) {
        std::uint64_t m = 0;
        int e = 0;
        decompose(x, m, e);
        if (m != 0 && (!any || e < scale)) {
            scale = e;
            any = true;
        }
    }
    const Limbs w = extent(bounds.xmax, bounds.xmin, scale);
    const Limbs h = extent(bounds.ymax, bounds.ymin, scale);
    const Limbs n = sum(square(w), square(h));
    const long t = 2L * j - 2L * scale + 2L;
    if (t < 0)
        return n.empty() ? -1 : 1;                 // n is a whole number, 2^t below 1
    const Limbs p = shiftedLeft(1, static_cast<unsigned>(t));
    return compare(n, p);
}

} // namespace detail

double tolerance(const Box& bounds)
{
    int k = 0;
    if (!workExponent(bounds, k))
        return 0.0;
    return std::ldexp(1.0, largest(k - 32, gridExponent(bounds), kMinToleranceExponent));
}

double minTolerance(const Box& bounds)
{
    int k = 0;
    if (!workExponent(bounds, k))
        return 0.0;
    return std::ldexp(1.0, largest(k - 36, gridExponent(bounds), kMinFloorExponent));
}

const char* versionString() noexcept
{
    return "1.4.1";
}

} // namespace camclip
