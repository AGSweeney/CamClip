// CamClip 1.1. SPDX-License-Identifier: MIT
//
// Exact dyadic numbers (big.h).

#include "path3/big.h"

#include <cmath>
#include <cstddef>

namespace camclip {
namespace detail3 {

namespace {

using Mag = std::vector<std::uint32_t>;

void trimTop(Mag& m)
{
    while (!m.empty() && m.back() == 0)
        m.pop_back();
}

int compareMag(const Mag& a, const Mag& b)
{
    if (a.size() != b.size())
        return a.size() > b.size() ? 1 : -1;
    for (std::size_t i = a.size(); i-- > 0;) {
        if (a[i] != b[i])
            return a[i] > b[i] ? 1 : -1;
    }
    return 0;
}

// m shifted left by s >= 0 bits.
Mag shifted(const Mag& m, long s)
{
    const std::size_t q = static_cast<std::size_t>(s / 32);
    const unsigned r = static_cast<unsigned>(s % 32);
    Mag out(m.size() + q + 1, 0u);
    for (std::size_t i = 0; i < m.size(); ++i) {
        const std::uint64_t v = static_cast<std::uint64_t>(m[i]) << r;
        out[i + q] |= static_cast<std::uint32_t>(v & 0xffffffffu);
        out[i + q + 1] |= static_cast<std::uint32_t>(v >> 32);
    }
    trimTop(out);
    return out;
}

Mag addMag(const Mag& a, const Mag& b)
{
    const Mag& x = a.size() >= b.size() ? a : b;
    const Mag& y = a.size() >= b.size() ? b : a;
    Mag out(x.size() + 1, 0u);
    std::uint64_t carry = 0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        const std::uint64_t s = static_cast<std::uint64_t>(x[i]) + (i < y.size() ? y[i] : 0u) + carry;
        out[i] = static_cast<std::uint32_t>(s & 0xffffffffu);
        carry = s >> 32;
    }
    out[x.size()] = static_cast<std::uint32_t>(carry);
    trimTop(out);
    return out;
}

// a - b for a >= b.
Mag subMag(const Mag& a, const Mag& b)
{
    Mag out(a.size(), 0u);
    std::int64_t borrow = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        std::int64_t d = static_cast<std::int64_t>(a[i]) - (i < b.size() ? static_cast<std::int64_t>(b[i]) : 0) - borrow;
        borrow = 0;
        if (d < 0) {
            d += static_cast<std::int64_t>(1) << 32;
            borrow = 1;
        }
        out[i] = static_cast<std::uint32_t>(d);
    }
    trimTop(out);
    return out;
}

Mag mulMag(const Mag& a, const Mag& b)
{
    Mag out(a.size() + b.size(), 0u);
    for (std::size_t i = 0; i < a.size(); ++i) {
        std::uint64_t carry = 0;
        const std::uint64_t ai = a[i];
        for (std::size_t j = 0; j < b.size(); ++j) {
            const std::uint64_t t = ai * b[j] + out[i + j] + carry;
            out[i + j] = static_cast<std::uint32_t>(t & 0xffffffffu);
            carry = t >> 32;
        }
        std::size_t k = i + b.size();
        while (carry != 0) {
            const std::uint64_t t = static_cast<std::uint64_t>(out[k]) + carry;
            out[k] = static_cast<std::uint32_t>(t & 0xffffffffu);
            carry = t >> 32;
            ++k;
        }
    }
    trimTop(out);
    return out;
}

int bitLength(const Mag& m)
{
    if (m.empty())
        return 0;
    int b = 0;
    std::uint32_t top = m.back();
    while (top != 0) {
        ++b;
        top >>= 1;
    }
    return static_cast<int>((m.size() - 1) * 32) + b;
}

bool bitAt(const Mag& m, long i)
{
    const std::size_t w = static_cast<std::size_t>(i / 32);
    return w < m.size() && ((m[w] >> (i % 32)) & 1u) != 0;
}

bool anyBelow(const Mag& m, long i)   // a bit set below bit i
{
    const std::size_t w = static_cast<std::size_t>(i / 32);
    for (std::size_t k = 0; k < w && k < m.size(); ++k) {
        if (m[k] != 0)
            return true;
    }
    if (w < m.size()) {
        const unsigned r = static_cast<unsigned>(i % 32);
        if (r != 0 && (m[w] & ((1u << r) - 1u)) != 0)
            return true;
    }
    return false;
}

} // namespace

Big::Big(double x)
{
    if (x == 0.0)
        return;
    int e = 0;
    const double f = std::frexp(std::fabs(x), &e);
    const std::uint64_t m = static_cast<std::uint64_t>(std::ldexp(f, 53));
    m_sign = x < 0.0 ? -1 : 1;
    m_exp = e - 53;
    m_mag.push_back(static_cast<std::uint32_t>(m & 0xffffffffu));
    m_mag.push_back(static_cast<std::uint32_t>(m >> 32));
    trim();
}

void Big::trim()
{
    trimTop(m_mag);
    if (m_mag.empty()) {
        m_sign = 0;
        m_exp = 0;
        return;
    }
    std::size_t z = 0;
    while (z < m_mag.size() && m_mag[z] == 0)
        ++z;
    if (z > 0) {
        m_mag.erase(m_mag.begin(), m_mag.begin() + static_cast<std::ptrdiff_t>(z));
        m_exp += static_cast<long>(32 * z);
    }
}

Big operator-(const Big& a)
{
    Big r = a;
    r.m_sign = -r.m_sign;
    return r;
}

Big operator+(const Big& a, const Big& b)
{
    if (a.m_sign == 0)
        return b;
    if (b.m_sign == 0)
        return a;
    const long e = a.m_exp < b.m_exp ? a.m_exp : b.m_exp;
    const Mag ma = a.m_exp > e ? shifted(a.m_mag, a.m_exp - e) : a.m_mag;
    const Mag mb = b.m_exp > e ? shifted(b.m_mag, b.m_exp - e) : b.m_mag;
    Big r;
    r.m_exp = e;
    if (a.m_sign == b.m_sign) {
        r.m_mag = addMag(ma, mb);
        r.m_sign = a.m_sign;
    } else {
        const int c = compareMag(ma, mb);
        if (c == 0)
            return Big();
        r.m_mag = c > 0 ? subMag(ma, mb) : subMag(mb, ma);
        r.m_sign = c > 0 ? a.m_sign : b.m_sign;
    }
    r.trim();
    return r;
}

Big operator-(const Big& a, const Big& b) { return a + (-b); }

Big operator*(const Big& a, const Big& b)
{
    if (a.m_sign == 0 || b.m_sign == 0)
        return Big();
    Big r;
    r.m_sign = a.m_sign * b.m_sign;
    r.m_exp = a.m_exp + b.m_exp;
    r.m_mag = mulMag(a.m_mag, b.m_mag);
    r.trim();
    return r;
}

Big Big::timesPow2(long k) const
{
    Big r = *this;
    if (r.m_sign != 0)
        r.m_exp += k;
    return r;
}

void Big::scaled(double& mant, long& exp) const
{
    if (m_sign == 0) {
        mant = 0.0;
        exp = 0;
        return;
    }
    // The top 64 bits, with a sticky bit for everything below them: the conversion of that
    // integer to a double rounds as the exact value would.
    const int n = bitLength(m_mag);
    std::uint64_t top = 0;
    for (int i = 0; i < 64; ++i) {
        const long bit = static_cast<long>(n - 1 - i);
        top <<= 1;
        if (bit >= 0 && bitAt(m_mag, bit))
            top |= 1u;
    }
    if (n > 64 && anyBelow(m_mag, n - 64))
        top |= 1u;
    // top has its highest bit set: value = top 2^(exp + n - 64).
    const double t = static_cast<double>(top);     // rounded to 53 bits, to nearest even
    int e2 = 0;
    const double f = std::frexp(t, &e2);           // exact
    mant = m_sign < 0 ? -f : f;
    exp = m_exp + n - 64 + e2;
}

double Big::toDouble() const
{
    double m = 0.0;
    long e = 0;
    scaled(m, e);
    if (m == 0.0)
        return 0.0;
    if (e > 2000)
        return m < 0.0 ? -HUGE_VAL : HUGE_VAL;
    if (e < -2000)
        return m < 0.0 ? -0.0 : 0.0;
    return std::ldexp(m, static_cast<int>(e));
}

int signPlusSqrt(const Big& a, const Big& b, const Big& d)
{
    const int sa = a.sign();
    const int sb = d.sign() == 0 ? 0 : b.sign();
    if (sb == 0)
        return sa;
    if (sa == 0 || sa == sb)
        return sb;
    // Opposite signs: the sign of a when a^2 > b^2 d.
    const int c = (a * a - b * b * d).sign();
    return c == 0 ? 0 : (c > 0 ? sa : sb);
}

} // namespace detail3
} // namespace camclip
