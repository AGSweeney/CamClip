// CamClip v1. SPDX-License-Identifier: MIT
//
// The exact kernel of the noding method (exact.h).
// The first part is the arithmetic of the exact stage: integers of
// any length times powers of two (Big), whose word vectors come from a pool that keeps its
// capacity.

#include "arr/exact.h"
#include "arr/longdouble.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <type_traits>
#include <utility>
#include <vector>

#include "core/fpenv.h"
#include "core/threadstate.h"

namespace camclip {
namespace detail {

namespace {

using u32 = std::uint32_t;
using u64 = std::uint64_t;

inline bool same(Point a, Point b) { return a.x == b.x && a.y == b.y; }

// ---- Word vectors: kInline words in place, more from a pool.
//
// The magnitude of a Big holds up to kInline words in the object itself, so that the numbers of a
// decision (a few hundred bits each) take no allocation and no read of a thread_local: with
// MinGW's emulated TLS every such read takes a lock, and a pool reached
// that way on every construction of a number cost more than the arithmetic. A longer
// magnitude takes a vector from the pool of the thread. A vector taken from the pool is grown to
// the largest capacity any vector returned to it had (capacity), so that once a run has been
// made, a run of the same work takes no vector that must grow, and creates no vector the pool
// cannot give: it allocates nothing (G4.13 of t_noding).
struct WordPool {
    std::vector<std::vector<u32>> pool;
    std::size_t capacity = 0;
};

WordPool& wordPool()
{
    return perThread<WordPool>();
}

std::vector<u32> takeWords(std::size_t atLeast)
{
    WordPool& wp = wordPool();
    std::vector<u32> v;
    if (!wp.pool.empty()) {
        v = std::move(wp.pool.back());
        wp.pool.pop_back();
    }
    v.clear();
    const std::size_t want = std::max(atLeast, wp.capacity);
    if (v.capacity() < want)
        v.reserve(want);
    return v;
}

void giveWords(std::vector<u32>& v)
{
    if (v.capacity() > 0) {
        WordPool& wp = wordPool();
        wp.capacity = std::max(wp.capacity, v.capacity());
        wp.pool.push_back(std::move(v));
        v = std::vector<u32>();
    }
}

class Words {
public:
    static constexpr std::size_t kInline = 48;

    Words() = default;
    Words(const Words& o) { copyFrom(o); }
    Words(Words&& o) noexcept { moveFrom(o); }
    Words& operator=(const Words& o)
    {
        if (this != &o)
            copyFrom(o);
        return *this;
    }
    Words& operator=(Words&& o) noexcept
    {
        if (this != &o) {
            if (o.m_big && m_big) {
                std::swap(m_heap, o.m_heap);
                m_n = o.m_n;
            } else {
                moveFrom(o);
            }
        }
        return *this;
    }
    ~Words()
    {
        if (m_big)
            giveWords(m_heap);
    }

    std::size_t size() const { return m_n; }
    bool        empty() const { return m_n == 0; }
    u32*        data() { return m_big ? m_heap.data() : m_inl; }
    const u32*  data() const { return m_big ? m_heap.data() : m_inl; }
    u32*        begin() { return data(); }
    u32*        end() { return data() + m_n; }
    const u32*  begin() const { return data(); }
    const u32*  end() const { return data() + m_n; }
    u32&        operator[](std::size_t i) { return data()[i]; }
    const u32&  operator[](std::size_t i) const { return data()[i]; }
    u32&        back() { return data()[m_n - 1]; }
    const u32&  back() const { return data()[m_n - 1]; }
    void        clear() { m_n = 0; }
    void        pop_back() { --m_n; }
    void push_back(u32 w)
    {
        reserve(m_n + 1);
        data()[m_n++] = w;
    }
    void assign(std::size_t count, u32 w)
    {
        reserve(count);
        u32* d = data();
        for (std::size_t i = 0; i < count; ++i)
            d[i] = w;
        m_n = count;
    }
    void assign(const u32* first, const u32* last)
    {
        const std::size_t count = static_cast<std::size_t>(last - first);
        reserve(count);
        if (count > 0)
            std::memmove(data(), first, count * sizeof(u32));
        m_n = count;
    }
    // Removes the first k words.
    void dropFront(std::size_t k)
    {
        u32* d = data();
        if (k < m_n)
            std::memmove(d, d + k, (m_n - k) * sizeof(u32));
        m_n = k < m_n ? m_n - k : 0;
    }
    // Inline, as every push_back and assign calls it and nearly every call has room already.
    void reserve(std::size_t count)
    {
        if (count > (m_big ? m_heap.size() : kInline))
            grow(count);
    }

private:
#if defined(__GNUC__)
    __attribute__((noinline))
#elif defined(_MSC_VER)
    __declspec(noinline)
#endif
    void grow(std::size_t count)
    {
        const std::size_t cap = m_big ? m_heap.size() : kInline;
        std::vector<u32> v = m_big ? std::move(m_heap) : takeWords(count);
        if (!m_big) {
            v.assign(m_inl, m_inl + m_n);
        }
        // The heap vector is kept at its full size; m_n counts the words in use.
        std::size_t grown = std::max(count, 2 * cap);
        if (v.capacity() > grown)
            grown = v.capacity();
        v.resize(grown);
        m_heap = std::move(v);
        m_big = true;
    }

    void copyFrom(const Words& o)
    {
        m_n = 0;
        assign(o.begin(), o.end());
    }
    void moveFrom(Words& o)
    {
        if (o.m_big) {
            if (m_big)
                giveWords(m_heap);
            m_heap = std::move(o.m_heap);
            o.m_heap = std::vector<u32>();
            m_big = true;
            o.m_big = false;
            m_n = o.m_n;
        } else {
            m_n = 0;
            assign(o.m_inl, o.m_inl + o.m_n);
        }
        o.m_n = 0;
    }

    std::size_t      m_n = 0;
    bool             m_big = false;
    u32              m_inl[kInline];
    std::vector<u32> m_heap;
};

// ---- Big: s * m * 2^e, m an integer of any length (little-endian words, no leading zero word;
// empty for zero).

struct Big {
    Words m;
    int   s = 0;
    long  e = 0;

    Big() = default;
    Big(const Big& o) = default;
    Big(Big&& o) noexcept : m(std::move(o.m)), s(o.s), e(o.e) { o.s = 0; }
    Big& operator=(const Big& o) = default;
    Big& operator=(Big&& o) noexcept
    {
        m = std::move(o.m);
        s = o.s;
        e = o.e;
        return *this;
    }
};

void trimTop(Words& m)
{
    while (!m.empty() && m.back() == 0)
        m.pop_back();
}

// Removes whole low zero words (moving the exponent), so that numbers stay short.
void normalize(Big& b)
{
    trimTop(b.m);
    if (b.m.empty()) {
        b.s = 0;
        b.e = 0;
        return;
    }
    std::size_t k = 0;
    while (b.m[k] == 0)
        ++k;
    if (k > 0) {
        b.m.dropFront(k);
        b.e += 32 * static_cast<long>(k);
    }
}

// Set when bigOf met a non-finite double (outside every domain): the exact stage of the kernel
// then answers "invalid" instead of computing with it.
bool& nonFiniteSeen()
{
    thread_local bool seen = false;
    return seen;
}

Big bigOf(double d)
{
    Big r;
    if (d == 0.0)
        return r;
    if (!std::isfinite(d)) {
        // No integer: taken as 0 so that nothing loops on it; the caller is told by the flag.
        nonFiniteSeen() = true;
        return r;
    }
    // d = mant 2^e from its bits: the hidden bit added for a normal number, the exponent of the
    // subnormals (2^-1074) for the rest.
    u64 bits = 0;
    std::memcpy(&bits, &d, sizeof bits);
    const long field = static_cast<long>((bits >> 52) & 0x7ffu);
    u64 mant = bits & ((u64(1) << 52) - 1);
    long e = -1074;
    if (field != 0) {
        mant |= u64(1) << 52;
        e = field - 1075;
    }
    while ((mant & 1u) == 0) {
        mant >>= 1;
        ++e;
    }
    r.m.push_back(static_cast<u32>(mant & 0xffffffffu));
    if (mant >> 32)
        r.m.push_back(static_cast<u32>(mant >> 32));
    r.s = d < 0.0 ? -1 : 1;
    r.e = e;
    return r;
}

void shiftLeft(const Words& a, long k, Words& out)
{
    const std::size_t z = static_cast<std::size_t>(k / 32), n = a.size();
    const int b = static_cast<int>(k % 32);
    out.assign(z + n + 1, 0u);
    const u32* const s = a.data();
    u32* const d = out.data() + z;
    u32 carry = 0;
    if (b == 0) {
        for (std::size_t i = 0; i < n; ++i)
            d[i] = s[i];
    } else {
        for (std::size_t i = 0; i < n; ++i) {
            d[i] = (s[i] << b) | carry;
            carry = s[i] >> (32 - b);
        }
    }
    d[n] = carry;
    if (carry == 0)
        out.pop_back();
}

int cmpMag(const Words& a, const Words& b)
{
    if (a.size() != b.size())
        return a.size() < b.size() ? -1 : 1;
    for (std::size_t i = a.size(); i-- > 0;) {
        if (a[i] != b[i])
            return a[i] < b[i] ? -1 : 1;
    }
    return 0;
}

void addMag(const Words& a, const Words& b, Words& out)
{
    const Words& x = a.size() >= b.size() ? a : b;
    const Words& y = a.size() >= b.size() ? b : a;
    out.assign(x.size() + 1, 0u);
    u64 carry = 0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        const u64 t = static_cast<u64>(x[i]) + (i < y.size() ? y[i] : 0u) + carry;
        out[i] = static_cast<u32>(t & 0xffffffffu);
        carry = t >> 32;
    }
    out[x.size()] = static_cast<u32>(carry);
    trimTop(out);
}

// a - b with a >= b.
void subMag(const Words& a, const Words& b, Words& out)
{
    out.assign(a.size(), 0u);
    long long borrow = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        long long t = static_cast<long long>(a[i]) - (i < b.size() ? static_cast<long long>(b[i]) : 0) - borrow;
        borrow = 0;
        if (t < 0) {
            t += 4294967296LL;
            borrow = 1;
        }
        out[i] = static_cast<u32>(t);
    }
    trimTop(out);
}

Big operator+(const Big& a, const Big& b)
{
    if (a.s == 0)
        return b;
    if (b.s == 0)
        return a;
    const long e = std::min(a.e, b.e);
    // The operand at the lower exponent is taken as it is; only the other is shifted.
    Words shifted;
    if (a.e != e)
        shiftLeft(a.m, a.e - e, shifted);
    else if (b.e != e)
        shiftLeft(b.m, b.e - e, shifted);
    const Words& A = a.e != e ? shifted : a.m;
    const Words& B = b.e != e ? shifted : b.m;
    Big r;
    r.e = e;
    if (a.s == b.s) {
        addMag(A, B, r.m);
        r.s = a.s;
    } else {
        const int c = cmpMag(A, B);
        if (c > 0) {
            subMag(A, B, r.m);
            r.s = a.s;
        } else if (c < 0) {
            subMag(B, A, r.m);
            r.s = b.s;
        } else {
            r.m.clear();
            r.s = 0;
        }
    }
    normalize(r);
    return r;
}

Big operator*(const Big& a, const Big& b)
{
    Big r;
    if (a.s == 0 || b.s == 0)
        return r;
    r.m.assign(a.m.size() + b.m.size(), 0u);
    for (std::size_t i = 0; i < a.m.size(); ++i) {
        u64 carry = 0;
        const u64 ai = a.m[i];
        for (std::size_t j = 0; j < b.m.size(); ++j) {
            const u64 t = ai * b.m[j] + r.m[i + j] + carry;
            r.m[i + j] = static_cast<u32>(t & 0xffffffffu);
            carry = t >> 32;
        }
        std::size_t k = i + b.m.size();
        while (carry) {
            const u64 t = static_cast<u64>(r.m[k]) + carry;
            r.m[k] = static_cast<u32>(t & 0xffffffffu);
            carry = t >> 32;
            ++k;
        }
    }
    r.s = a.s * b.s;
    r.e = a.e + b.e;
    normalize(r);
    return r;
}

} // namespace

// =============================================================================================
// The kernel of the noding method (exact.h).
//
// Every predicate is a template over a number type N and returns a sign, a count, or kUnk
// when a sign it needs is not known in N. decideK() runs it with F0 (stage 0), F1 (stage 1)
// and Ex (stage 2, exact) in turn. The formulas use no division: a curve is
// E(X) = W |X|^2 + G.X + K with W >= 0, and a point (RP) is ((p + q sqrt(D)) / den) with
// den > 0, every quantity a polynomial in the input doubles.

namespace {

const int kUnk = 99;         // a sign the stage does not know (not a sign, not a count)
const int kInvalid = 98;     // a point that does not exist (a root that is not there)

// ---- The state of the thread: counters and the stage switch of gate G1.

// The anchor of the filters (see "The frame of the filters" below).
struct FilterFrame {
    bool   on = false;
    double o[2] = {0.0, 0.0};
    bool   disabled = false;    // xKernelSetFilterFrame(false)
};

struct PointIntervals;
const std::size_t kPointSlots = 4096;   // pointIntervals: about 1 MB a thread

struct KernelState {
    KernelState();
    ~KernelState();
    std::unique_ptr<PointIntervals[]> points;   // pointIntervals: made at its first use
    FilterFrame frame;                // the thread's frame, here so that a decision reads its
                                      // state once
    XFamilyStats stats[static_cast<int>(XFamily::Count)];
    XStage stage = XStage::All;
    bool undecided = false;
    long long bits = 0, degree = 0;   // of the exact evaluation in progress
    double excess = -1e300;           // its largest bits - (1378 deg + lc + 32)
    double lcPerDegree = 0.0;         // its largest lc / deg
    long long errors = 0;             // decisions that met a point that does not exist or a
                                      // value that is not finite (xKernelErrors)
    int failFamily = -1;              // xKernelFailForTest: the family made to fail, and the
    long long failAfter = -1;         // number of its decisions to take before it fails
    long long lowPrecision = 0;       // decisions entered in long double with the x87 precision below
                                      // 64 bits (xKernelLowPrecision)
};

KernelState& kstate();

// ---- Stage 0: doubles, value v, a bound m >= the sum of the absolute values of the terms of
// the exact value, and the number c of operations on the longest chain. With u = 2^-53, the
// standard bound |v - exact| <= gamma_c m, gamma_c = c u / (1 - c u), holds without underflow
// or overflow (Higham, 3.1 and 3.5): for a sum, |fl(a + b) - (x + y)| <= u |a + b| + gamma_ca
// m_a + gamma_cb m_b <= gamma_{max + 1} (m_a + m_b); for a product, gamma_{ca + cb + 1} m_a m_b.
// A product whose bound falls below 2^-960 could have lost bits to underflow: the value is then
// marked bad and the stage abstains.

// 2^k, k in [-1022, 1023].
inline double pow2(int k)
{
    const u64 bits = static_cast<u64>(k + 1023) << 52;
    double d;
    std::memcpy(&d, &bits, sizeof d);
    return d;
}

// v 2^k, the same as std::ldexp(v, k): a product by 2^k where it is exact (checked by the product
// by 2^-k coming back to v, which also holds with the x87 precision set below 64 bits) and normal,
// or v is 0 (its sign kept), which is nearly always; std::ldexp, a call into the library, for the
// rest.
template <class T>
inline T times2(T v, int k)
{
    if (k >= -1022 && k <= 1022) {
        const T r = v * static_cast<T>(pow2(k));
        if (v == T(0) || (std::fabs(r) >= std::numeric_limits<T>::min() && r * static_cast<T>(pow2(-k)) == v))
            return r;
    }
    return std::ldexp(v, k);
}

const double kF0Up = 1.0 + 0x1p-50;     // m is rounded up: (1 - u)^2 (1 + 2^-50) > 1
const double kF0Tiny = 0x1p-960;

struct F0 {
    double v = 0.0, m = 0.0;
    int    c = 0;
    bool   bad = false;
    F0() = default;
    explicit F0(double x) : v(x), m(std::fabs(x)), c(0), bad(!std::isfinite(x)) {}
};

inline F0 makeF0(double v, double m, int c, bool bad)
{
    F0 r;
    r.v = v;
    r.m = m;
    r.c = c;
    r.bad = bad || !std::isfinite(v) || !std::isfinite(m) || c > (1 << 20);
    return r;
}

inline F0 operator+(const F0& a, const F0& b) { return makeF0(a.v + b.v, (a.m + b.m) * kF0Up, std::max(a.c, b.c) + 1, a.bad || b.bad); }
inline F0 operator-(const F0& a, const F0& b) { return makeF0(a.v - b.v, (a.m + b.m) * kF0Up, std::max(a.c, b.c) + 1, a.bad || b.bad); }
inline F0 operator-(const F0& a)
{
    F0 r = a;
    r.v = -a.v;
    return r;
}
inline F0 operator*(const F0& a, const F0& b)
{
    const double m = a.m * b.m * kF0Up;
    const bool under = a.m != 0.0 && b.m != 0.0 && m < kF0Tiny;
    return makeF0(a.v * b.v, m, a.c + b.c + 1, a.bad || b.bad || under);
}
inline F0 scale2(const F0& a, int k)
{
    F0 r = a;
    r.v = times2(a.v, k);
    r.m = times2(a.m, k);
    if (a.m != 0.0 && (r.m < kF0Tiny || !std::isfinite(r.m)))
        r.bad = true;
    return r;
}
inline bool isZero(const F0& a) { return !a.bad && a.m == 0.0; }
inline double boundOf(const F0& a) { return static_cast<double>(a.c) * 0x1p-53 * a.m * (1.0 + 0x1p-20); }

int sgn(const F0& a)
{
    if (a.bad)
        return kUnk;
    if (a.m == 0.0)
        return 0;
    const double e = boundOf(a);
    if (a.v > e)
        return 1;
    if (a.v < -e)
        return -1;
    return kUnk;
}

// ---- Stage 1: long double with a running bound (unit roundoff u = 2^-p, taken as 2u = 2^(1-p):
// 2^-63 on x87, 2^-52 where long double is a double). A product of two
// nonzero operands may underflow: kLdTiny (2^-16300 on x87 and quad, 2^-940) is added to its bound, far
// above the largest error of an underflowing operation. kG1 covers the roundings of the bound's
// own evaluation (at most 8 operations, (1 + u)^8 < 1 + 2^-40 for p >= 53).

const Ld kU1 = kLdEps;
const Ld kG1 = Ld(1.0) + Ld(0x1p-40);
const Ld kTiny1 = kLdTiny;

struct F1 {
    Ld v = Ld(0.0), e = Ld(0.0);
    bool bad = false;
    F1() = default;
    explicit F1(double x) : v(x), e(Ld(0.0)), bad(!std::isfinite(x)) {}
};

inline F1 makeF1(Ld v, Ld e, bool bad)
{
    F1 r;
    r.v = v;
    r.e = e;
    r.bad = bad || !std::isfinite(v) || !std::isfinite(e);
    return r;
}
inline F1 operator+(const F1& a, const F1& b)
{
    const Ld v = a.v + b.v;
    return makeF1(v, (a.e + b.e + kU1 * std::fabs(v)) * kG1, a.bad || b.bad);
}
inline F1 operator-(const F1& a, const F1& b)
{
    const Ld v = a.v - b.v;
    return makeF1(v, (a.e + b.e + kU1 * std::fabs(v)) * kG1, a.bad || b.bad);
}
inline F1 operator-(const F1& a)
{
    F1 r = a;
    r.v = -a.v;
    return r;
}
inline F1 operator*(const F1& a, const F1& b)
{
    const Ld v = a.v * b.v;
    const bool zero = (a.v == Ld(0.0) && a.e == Ld(0.0)) || (b.v == Ld(0.0) && b.e == Ld(0.0));
    Ld e = std::fabs(a.v) * b.e + std::fabs(b.v) * a.e + a.e * b.e + kU1 * std::fabs(v);
    if (!zero)
        e += kTiny1;
    return makeF1(v, e * kG1, a.bad || b.bad);
}
inline F1 scale2(const F1& a, int k)
{
    F1 r = a;
    r.v = times2(a.v, k);
    r.e = times2(a.e, k);
    // Scaling down can underflow and round: the bound takes kTiny then, also for an exact value
    // (e = 0) that did not come back whole (scaling up again is exact).
    if (k < 0 && (r.e != Ld(0.0) || times2(r.v, -k) != a.v))
        r.e += kTiny1;
    r.bad = a.bad || !std::isfinite(r.v) || !std::isfinite(r.e);
    return r;
}
inline bool isZero(const F1& a) { return !a.bad && a.v == Ld(0.0) && a.e == Ld(0.0); }

int sgn(const F1& a)
{
    if (a.bad)
        return kUnk;
    if (a.v - a.e > Ld(0.0))
        return 1;
    if (a.v + a.e < Ld(0.0))
        return -1;
    if (a.v == Ld(0.0) && a.e == Ld(0.0))
        return 0;
    return kUnk;
}

// ---- Stage 2: Big (exact dyadic numbers), with the degree in the inputs, for gate G1's bound
// on the length of the integers.

// deg is the degree of the value as a polynomial in the inputs (doubles, eps, bulges); lc bounds
// log2 of the sum of the absolute values of its coefficients. With every input below 2^256 in
// magnitude and a multiple of 2^-1122 (a double is a multiple of 2^-1074; the weight quantum
// 2^-96 eps^2 and the lengths n 2^shift eps add at most 2^-48 per degree), the value is an
// integer multiple of 2^(-1122 deg) below 2^(256 deg + lc): its integer has at most
// 1378 deg + lc + 32 bits (32 for the zero bits a word may keep at its low end). Gate G1
// checks this bound on every value.
struct Ex {
    Big b;
    int deg = 0;
    double lc = 0.0;
    Ex() = default;
    explicit Ex(double x) : b(bigOf(x)), deg(x != 0.0 ? 1 : 0), lc(0.0) {}
};

long long bitsOf(const Big& b)
{
    if (b.m.empty())
        return 0;
    std::uint32_t top = b.m.back();
    long long n = 0;
    while (top) {
        ++n;
        top >>= 1;
    }
    return 32 * static_cast<long long>(b.m.size() - 1) + n;
}

// Whether the exact stage keeps the statistics of gate G1 (the lengths, degrees and coefficient
// bounds of its values: XFamilyStats::maxBits, maxDegree, maxExcess, maxLcPerDegree). Off by
// default: they cost a lookup of the thread's state and a log2 per operation, and no answer
// reads them. Process-wide, read with a relaxed load (a test turns it on before its work).
std::atomic<bool> g_exactStats{false};

inline bool exactStatsOn() { return g_exactStats.load(std::memory_order_relaxed); }

inline Ex track(Ex r)
{
    if (!exactStatsOn())
        return r;
    KernelState& ks = kstate();
    const long long n = bitsOf(r.b);
    if (n > ks.bits)
        ks.bits = n;
    if (r.deg > ks.degree)
        ks.degree = r.deg;
    if (n > 0) {
        const double excess = static_cast<double>(n) - (1378.0 * r.deg + r.lc + 32.0);
        if (excess > ks.excess)
            ks.excess = excess;
        if (r.deg > 0 && r.lc / r.deg > ks.lcPerDegree)
            ks.lcPerDegree = r.lc / r.deg;
    }
    return r;
}

inline double lcAdd(double a, double b)
{
    const double hi = std::max(a, b), lo = std::min(a, b);
    return hi + std::log2(1.0 + std::exp2(lo - hi)) + 1e-9;
}

inline Big negBig(Big a)
{
    a.s = -a.s;
    return a;
}

inline Ex operator+(const Ex& a, const Ex& b)
{
    Ex r;
    r.b = a.b + b.b;
    r.deg = std::max(a.deg, b.deg);
    if (exactStatsOn())
        r.lc = lcAdd(a.lc, b.lc);
    return track(std::move(r));
}
inline Ex operator-(const Ex& a, const Ex& b)
{
    Ex r;
    r.b = a.b + negBig(b.b);
    r.deg = std::max(a.deg, b.deg);
    if (exactStatsOn())
        r.lc = lcAdd(a.lc, b.lc);
    return track(std::move(r));
}
inline Ex operator-(const Ex& a)
{
    Ex r = a;
    r.b.s = -r.b.s;
    return r;
}
inline Ex operator*(const Ex& a, const Ex& b)
{
    Ex r;
    r.b = a.b * b.b;
    r.deg = a.deg + b.deg;
    r.lc = a.lc + b.lc;
    return track(std::move(r));
}
inline Ex scale2(const Ex& a, int k)
{
    Ex r = a;
    if (r.b.s != 0)
        r.b.e += k;
    if (k > 0)
        r.lc += k;          // a negative k is within the 2^-48 per degree of the inputs
    return r;
}
inline int sgn(const Ex& a) { return a.b.s; }

// Inputs (degree 1) and constants (degree 0).
template <class N> N inp(double x) { return N(x); }

// ---- The frame of the filters. Every predicate is a sign of a
// polynomial in the coordinates of its points that does not change when all of them are moved
// by one vector (the predicates are geometric: sides, orders, distances, angles); the other
// inputs (eps, a bulge, a weight, a direction) are not coordinates and are never moved. The
// filters (stages 0 and 1) evaluate the polynomial at the coordinates minus an anchor o, a
// double point near the points of the decision, so that the values they compare are of the
// size of the local geometry and not of the coordinates (the cancellation of (eps / |x|)^2
// that made them abstain). Each moved coordinate enters with its own bound: x - o is exact
// (TwoSum) or carries one rounding. The exact stage takes the coordinates as they are, so its
// result, and every result of a decision, is the same with and without the anchor.
// (FilterFrame is defined before KernelState, which holds it.)
FilterFrame& filterFrame()
{
    return kstate().frame;
}

// The rounding error of s = fl(a + b) (TwoSum; no overflow in the domain).
inline double twoSumErr(double a, double b, double s)
{
    const double bb = s - a;
    return (a - (s - bb)) + (b - bb);
}

// A double point near X, for the frame of the filters (FilterFrame): the point itself, the
// point a foot is taken from, or the centre or vertex of a condition it lies on.
Point anchorOf(const XPoint& X)
{
    switch (X.kind) {
    case XPoint::Kind::Double:
    case XPoint::Kind::Foot:
        return X.p;
    case XPoint::Kind::Meet:
        if (X.c2.kind != XCurve::Kind::Segment)
            return X.c2.a;
        return X.c1.a;
    case XPoint::Kind::Extreme:
        return X.c1.a;
    }
    return X.p;
}

Point curvesAnchor(const XCurve& c1, const XCurve& c2)
{
    return c2.kind != XCurve::Kind::Segment ? c2.a : c1.a;
}

// The coordinate `axis` of the origin of the frame the coordinates are taken in now (0 when the
// frame is off, as in the exact stage).
double frameOrigin(int axis)
{
    const FilterFrame& f = filterFrame();
    return f.on ? f.o[axis] : 0.0;
}

template <class N> N crd(double x, int) { return inp<N>(x); }
template <> F0 crd<F0>(double x, int axis)
{
    const FilterFrame& f = filterFrame();
    if (!f.on)
        return F0(x);
    const double o = f.o[axis];
    const double v = x - o;
    if (v == 0.0)
        return F0(0.0);
    if (twoSumErr(x, -o, v) == 0.0)
        return F0(v);
    // One rounding: |v - (x - o)| <= u |x - o| and |x - o| <= |v| / (1 - u) < m.
    return makeF0(v, std::fabs(v) * kF0Up * kF0Up, 1, false);
}
template <> F1 crd<F1>(double x, int axis)
{
    const FilterFrame& f = filterFrame();
    if (!f.on)
        return F1(x);
    const Ld xl = x, ol = f.o[axis];
    const Ld v = xl - ol;
    const Ld bb = v - xl;
    const Ld err = (xl - (v - bb)) + (-ol - bb);
    if (err == Ld(0.0))
        return makeF1(v, Ld(0.0), !std::isfinite(x));
    return makeF1(v, std::fabs(v) * kU1 * kG1, !std::isfinite(x));
}
template <class N> N cst(double x) { return N(x); }
template <> Ex cst<Ex>(double x)
{
    Ex r(x);
    r.deg = 0;
    r.lc = !exactStatsOn() ? 0.0 : (x != 0.0 ? std::log2(std::fabs(x)) : -1e300);
    return r;
}

// ---- Signs of P + Q sqrt(D) and of A + B sqrt(D1) + C sqrt(D2) + E sqrt(D1 D2), D >= 0.
//
// In stages 0 and 1 by intervals in long double, rounded outwards; exactly in stage 2 by the
// rule sign(P + Q sqrt D) = sign P if sign P = sign Q or Q = 0, else sign P sign(P^2 - Q^2 D),
// applied twice for two radicals (P and Q then lie in Q(sqrt D1)).

struct IV {
    Ld lo = Ld(0.0), hi = Ld(0.0);
    bool bad = false;
};

// Outward by 4 (2^(1-p)) = 8u relative and kLdTiny absolute: 2^-61 and 2^-16300 on x87.
const Ld kWiden = Ld(4.0) * kLdEps;
inline Ld downL(Ld x) { return x - std::fabs(x) * kWiden - kLdTiny; }
inline Ld upL(Ld x) { return x + std::fabs(x) * kWiden + kLdTiny; }

IV ivOf(const F0& a)
{
    IV r;
    if (a.bad) {
        r.bad = true;
        return r;
    }
    const Ld e = boundOf(a);
    r.lo = downL(static_cast<Ld>(a.v) - e);
    r.hi = upL(static_cast<Ld>(a.v) + e);
    return r;
}

IV ivOf(const F1& a)
{
    IV r;
    if (a.bad) {
        r.bad = true;
        return r;
    }
    r.lo = downL(a.v - a.e);
    r.hi = upL(a.v + a.e);
    return r;
}

IV ivAdd(const IV& a, const IV& b)
{
    IV r;
    r.bad = a.bad || b.bad;
    r.lo = downL(a.lo + b.lo);
    r.hi = upL(a.hi + b.hi);
    if (!std::isfinite(r.lo) || !std::isfinite(r.hi))
        r.bad = true;
    return r;
}

IV ivMul(const IV& a, const IV& b)
{
    IV r;
    r.bad = a.bad || b.bad;
    const Ld c[4] = {a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi};
    Ld lo = c[0], hi = c[0];
    for (int i = 1; i < 4; ++i) {
        lo = std::min(lo, c[i]);
        hi = std::max(hi, c[i]);
    }
    r.lo = downL(lo);
    r.hi = upL(hi);
    if (!std::isfinite(r.lo) || !std::isfinite(r.hi))
        r.bad = true;
    return r;
}

IV ivSqrt(const IV& d)
{
    IV r;
    r.bad = d.bad || d.hi < Ld(0.0);
    if (r.bad)
        return r;
    r.lo = downL(std::sqrt(std::max(d.lo, Ld(0.0))));
    if (r.lo < Ld(0.0))
        r.lo = Ld(0.0);
    r.hi = upL(std::sqrt(d.hi));
    return r;
}

int ivSign(const IV& a)
{
    if (a.bad)
        return kUnk;
    if (a.lo > Ld(0.0))
        return 1;
    if (a.hi < Ld(0.0))
        return -1;
    return kUnk;
}

template <class N> int sgn1F(const N& a, const N& b, const N& D)
{
    if (isZero(b) || isZero(D))
        return sgn(a);
    const int sa = sgn(a), sb = sgn(b);
    if (sa != kUnk && sb != kUnk && (sb == 0 || sa == sb))
        return sa == 0 ? sb : sa;   // no cancellation (sb == 0: a alone; sa == 0 needs D > 0)
    return ivSign(ivAdd(ivOf(a), ivMul(ivOf(b), ivSqrt(ivOf(D)))));
}

int sgn1(const F0& a, const F0& b, const F0& D)
{
    // sa == 0 with sb != 0 above relies on D > 0, which isZero(D) has not excluded: decide by
    // the interval then.
    if (!isZero(b) && !isZero(D) && sgn(a) == 0)
        return ivSign(ivMul(ivOf(b), ivSqrt(ivOf(D))));
    return sgn1F(a, b, D);
}

int sgn1(const F1& a, const F1& b, const F1& D)
{
    if (!isZero(b) && !isZero(D) && sgn(a) == 0)
        return ivSign(ivMul(ivOf(b), ivSqrt(ivOf(D))));
    return sgn1F(a, b, D);
}

int sgn1(const Ex& a, const Ex& b, const Ex& D)
{
    const int sa = sgn(a);
    const int sb = sgn(D) == 0 ? 0 : sgn(b);
    if (sb == 0)
        return sa;
    if (sa == 0 || sa == sb)
        return sa == 0 ? sb : sa;
    return sa * sgn(a * a - b * b * D);
}

template <class N> int sgn2F(const N& A, const N& B, const N& C, const N& E, const N& D1, const N& D2)
{
    const bool z1 = isZero(D1), z2 = isZero(D2);
    if ((isZero(C) && isZero(E)) || z2)
        return z1 ? sgn(A) : sgn1(A, B, D1);
    if ((isZero(B) && isZero(E)) || z1)
        return sgn1(A, C, D2);
    const IV s1 = ivSqrt(ivOf(D1)), s2 = ivSqrt(ivOf(D2));
    IV t = ivAdd(ivOf(A), ivMul(ivOf(B), s1));
    t = ivAdd(t, ivMul(ivOf(C), s2));
    t = ivAdd(t, ivMul(ivOf(E), ivMul(s1, s2)));
    return ivSign(t);
}

int sgn2(const F0& A, const F0& B, const F0& C, const F0& E, const F0& D1, const F0& D2) { return sgn2F(A, B, C, E, D1, D2); }
int sgn2(const F1& A, const F1& B, const F1& C, const F1& E, const F1& D1, const F1& D2) { return sgn2F(A, B, C, E, D1, D2); }

int sgn2(const Ex& A, const Ex& B, const Ex& C, const Ex& E, const Ex& D1, const Ex& D2)
{
    if (sgn(D2) == 0)
        return sgn1(A, B, D1);
    const int sP = sgn1(A, B, D1), sQ = sgn1(C, E, D1);
    if (sQ == 0)
        return sP;
    if (sP == 0)
        return sQ;
    if (sP == sQ)
        return sP;
    // P^2 - Q^2 D2 in Q(sqrt D1).
    const Ex two = cst<Ex>(2.0);
    const Ex t0 = A * A + B * B * D1 - (C * C + E * E * D1) * D2;
    const Ex t1 = two * (A * B - C * E * D2);
    return sP * sgn1(t0, t1, D1);
}

#define KSIGN(var, expr)                \
    const int var = sgn(expr);          \
    if (var == kUnk)                \
        return kUnk

#define KSIGN1(var, a, b, D)            \
    const int var = sgn1(a, b, D);      \
    if (var == kUnk)                \
        return kUnk

#define KSIGN2(var, A, B, C, E, D1, D2)         \
    const int var = sgn2(A, B, C, E, D1, D2);   \
    if (var == kUnk)                        \
        return kUnk

#define KTRY(var, expr)                 \
    const int var = (expr);             \
    if (var == kUnk || var == kInvalid) \
        return var

// ---- Curves and points in N.

template <class N> struct CurveN {
    N W, Gx, Gy, K;
    bool circle = false;
};

template <class N> struct RP {   // ((px + qx sqrt D) / den, (py + qy sqrt D) / den), den > 0
    N px, qx, py, qy, den, D;
};

template <class N> N lenOf(XLen r, double eps)
{
    return scale2(cst<N>(static_cast<double>(r.num)) * inp<N>(eps), r.shift);
}

// Whether the constant term of the Segment c is taken from its end b rather than a. Both ends lie
// on the curve, so the term is the same; in a filter's frame its error grows with the distance of
// that end from the origin, and is 0 for an end at the origin (the curve next to its own end,
// where it leaves its tangent by less than the error of the far form). The exact stage, which has
// no frame, takes a.
bool constantFromEndB(const XCurve& c)
{
    const FilterFrame& f = filterFrame();
    if (!f.on)
        return false;
    const double da = std::fabs(c.a.x - f.o[0]) + std::fabs(c.a.y - f.o[1]);
    const double db = std::fabs(c.b.x - f.o[0]) + std::fabs(c.b.y - f.o[1]);
    return db < da;
}

template <class N> CurveN<N> curveOf(const XCurve& c)
{
    CurveN<N> e;
    const N ax = crd<N>(c.a.x, 0), ay = crd<N>(c.a.y, 1);
    switch (c.kind) {
    case XCurve::Kind::Segment: {
        const N bx = crd<N>(c.b.x, 0), by = crd<N>(c.b.y, 1);
        const N dx = bx - ax, dy = by - ay;
        const bool fromB = constantFromEndB(c);
        const N &kx = fromB ? bx : ax, &ky = fromB ? by : ay;      // the end that gives K
        if (c.bulge == 0.0) {
            e.W = cst<N>(0.0);
            e.Gx = -dy;
            e.Gy = dx;
            e.K = dy * kx - dx * ky;
            e.circle = false;
            return e;
        }
        // S c = 2 beta (a + b) + (1 - beta^2) perp(b - a), S = 4 beta; E = S |X|^2 - 2 C.X + K
        // with K from E(a) = 0 (or E(b) = 0); negated for beta < 0 so that W > 0.
        const N beta = inp<N>(c.bulge);
        const N w = cst<N>(1.0) - beta * beta;
        const N tb = scale2(beta, 1);
        const N Cx = tb * (ax + bx) - w * dy;
        const N Cy = tb * (ay + by) + w * dx;
        const N S = scale2(beta, 2);
        N K = scale2(Cx * kx + Cy * ky, 1) - S * (kx * kx + ky * ky);
        N Gx = scale2(Cx, 1), Gy = scale2(Cy, 1);
        if (c.bulge > 0.0) {
            e.W = S;
            e.Gx = -Gx;
            e.Gy = -Gy;
            e.K = K;
        } else {
            e.W = -S;
            e.Gx = Gx;
            e.Gy = Gy;
            e.K = -K;
        }
        e.circle = true;
        return e;
    }
    case XCurve::Kind::Disc: {
        const N r = lenOf<N>(c.r, c.eps);
        e.W = cst<N>(1.0);
        e.Gx = scale2(ax, 1) * cst<N>(-1.0);
        e.Gy = scale2(ay, 1) * cst<N>(-1.0);
        e.K = ax * ax + ay * ay - r * r;
        e.circle = true;
        return e;
    }
    case XCurve::Kind::Bisector: {
        const N bx = crd<N>(c.b.x, 0), by = crd<N>(c.b.y, 1);
        const N ep = inp<N>(c.eps);
        e.W = cst<N>(0.0);
        e.Gx = scale2(bx - ax, 1);
        e.Gy = scale2(by - ay, 1);
        // The weight difference is data (below 2^48 in noding, Lemma W), an input like the
        // doubles. It is taken exactly for any two int64 weights, without an int64 subtraction
        // (which can overflow) and without rounding an integer of 2^53 or more to a double:
        // j = h 2^32 + l with h = j / 2^32 truncated (|h| <= 2^31) and |l| < 2^32, so
        // ja - jb = (ha - hb) 2^32 + (la - lb) with both differences exact in a double.
        const std::int64_t two32 = std::int64_t(1) << 32;
        const std::int64_t ha = c.ja / two32, hb = c.jb / two32;
        const std::int64_t la = c.ja - ha * two32, lb = c.jb - hb * two32;
        const double dh = static_cast<double>(ha) - static_cast<double>(hb);
        const double dl = static_cast<double>(la) - static_cast<double>(lb);
        const N dj = dh == 0.0 ? scale2(inp<N>(dl), -96)
                               : scale2(inp<N>(dh), -64) + scale2(inp<N>(dl), -96);
        e.K = (ax * ax + ay * ay) - (bx * bx + by * by) - dj * ep * ep;
        e.circle = false;
        return e;
    }
    }
    return e;
}

template <class N> RP<N> rpOf(Point p)
{
    RP<N> r;
    r.px = crd<N>(p.x, 0);
    r.py = crd<N>(p.y, 1);
    r.qx = r.qy = r.D = cst<N>(0.0);
    r.den = cst<N>(1.0);
    return r;
}

// The discriminant of the line g.X + k = 0 against the circle e, with the coefficients of its
// quadratic in s, X = (-k g + s perp(g)) / |g|^2: W s^2 + B s + C0 = 0.
template <class N> N lineCircleDelta(const N& gx, const N& gy, const N& k, const CurveN<N>& e, N& L, N& B)
{
    L = gx * gx + gy * gy;
    B = e.Gy * gx - e.Gx * gy;                       // G.perp(g)
    const N Gg = e.Gx * gx + e.Gy * gy;
    const N C0 = e.W * k * k - k * Gg + e.K * L;
    return B * B - scale2(e.W * C0, 2);
}

// Root `index` of the line against the circle, in the order along the line's direction
// (gy, -gx) = -perp(g): index 0 has +sqrt(Delta).
template <class N> int lineCircle(const N& gx, const N& gy, const N& k, const CurveN<N>& e, int index, RP<N>& out)
{
    N L, B;
    const N delta = lineCircleDelta(gx, gy, k, e, L, B);
    KSIGN(sl, L);
    if (sl == 0)
        return kInvalid;
    KSIGN(sd, delta);
    if (sd < 0 || (sd == 0 && index != 0) || index < 0 || index > 1)
        return kInvalid;
    const N tw = scale2(e.W, 1);
    const N sig = cst<N>(index == 0 ? 1.0 : -1.0);
    out.px = B * gy - tw * k * gx;
    out.py = cst<N>(0.0) - B * gx - tw * k * gy;
    if (sd == 0) {
        out.qx = out.qy = out.D = cst<N>(0.0);
    } else {
        out.qx = sig * (cst<N>(0.0) - gy);
        out.qy = sig * gx;
        out.D = delta;
    }
    out.den = tw * L;
    return 1;
}

// The radical axis of two circles: (W2 G1 - W1 G2).X + (W2 K1 - W1 K2) = 0; its normal is
// 2 W1 W2 (c2 - c1).
template <class N> void radicalAxis(const CurveN<N>& e1, const CurveN<N>& e2, N& gx, N& gy, N& k)
{
    gx = e2.W * e1.Gx - e1.W * e2.Gx;
    gy = e2.W * e1.Gy - e1.W * e2.Gy;
    k = e2.W * e1.K - e1.W * e2.K;
}

// Which circle the common points of two circles are taken on. They are
// the points of their radical axis on c1, and equally on c2: on the axis W2 E1 = W1 E2 with
// W1, W2 > 0, so E1 = 0 there exactly when E2 = 0; the roots on either circle are the same two
// points (or one, or none), in the same order along the axis (the root of index 0 has the larger
// parameter s along perp(g) on both: lineCircle). So every decision on such a point is the same
// whichever circle gives it; the numbers are not. On a circle of radius R the half chord h of the
// axis is found from a discriminant of the size of h^2 among terms of the size of R^2, so the
// filters lose (R / h)^2: about 2^53 for the joint of an arc piece on its cell's disc (R of the
// arc, h of rho eps), which stage 0 then never decided. The smaller circle loses little. The
// choice is made in doubles from the curves' data (a guess at the radii; any choice is exact).
inline double radiusGuess(const XCurve& c)
{
    if (c.kind == XCurve::Kind::Disc)
        return static_cast<double>(c.r.num) * std::ldexp(c.eps, c.r.shift);
    if (c.kind == XCurve::Kind::Segment && c.bulge != 0.0) {
        const double chord = std::hypot(c.b.x - c.a.x, c.b.y - c.a.y);
        return chord * (1.0 + c.bulge * c.bulge) / (4.0 * std::fabs(c.bulge));
    }
    return std::numeric_limits<double>::quiet_NaN();
}

inline bool meetOnSecond(const XCurve& c1, const XCurve& c2)
{
    if (!c1.circle() || !c2.circle())
        return false;
    return radiusGuess(c2) < radiusGuess(c1);      // false for a NaN
}

template <class N> int meetRP(const CurveN<N>& e1, const CurveN<N>& e2, int index, RP<N>& out, bool onSecond = false)
{
    if (!e1.circle && !e2.circle) {
        if (index != 0)
            return kInvalid;
        N det = e1.Gx * e2.Gy - e1.Gy * e2.Gx;
        KSIGN(sd, det);
        if (sd == 0)
            return kInvalid;
        N px = e1.Gy * e2.K - e1.K * e2.Gy;
        N py = e2.Gx * e1.K - e1.Gx * e2.K;
        if (sd < 0) {
            det = -det;
            px = -px;
            py = -py;
        }
        out.px = px;
        out.py = py;
        out.qx = out.qy = out.D = cst<N>(0.0);
        out.den = det;
        return 1;
    }
    if (!e1.circle)
        return lineCircle(e1.Gx, e1.Gy, e1.K, e2, index, out);
    if (!e2.circle)
        return lineCircle(e2.Gx, e2.Gy, e2.K, e1, index, out);
    N gx, gy, k;
    radicalAxis(e1, e2, gx, gy, k);
    return lineCircle(gx, gy, k, onSecond ? e2 : e1, index, out);
}

// The number of common points of two curves, -1 for one curve.
template <class N> int meetCount(const CurveN<N>& e1, const CurveN<N>& e2, bool onSecond = false)
{
    if (!e1.circle && !e2.circle) {
        KSIGN(sd, e1.Gx * e2.Gy - e1.Gy * e2.Gx);
        if (sd != 0)
            return 1;
        KSIGN(s1, e1.K * e2.Gx - e2.K * e1.Gx);
        KSIGN(s2, e1.K * e2.Gy - e2.K * e1.Gy);
        return s1 == 0 && s2 == 0 ? -1 : 0;
    }
    N gx, gy, k;
    const CurveN<N>* circ = &e1;
    if (!e1.circle) {
        gx = e1.Gx;
        gy = e1.Gy;
        k = e1.K;
        circ = &e2;
    } else if (!e2.circle) {
        gx = e2.Gx;
        gy = e2.Gy;
        k = e2.K;
    } else {
        radicalAxis(e1, e2, gx, gy, k);
        KSIGN(sg, gx * gx + gy * gy);
        if (sg == 0) {
            KSIGN(sk, k);
            return sk == 0 ? -1 : 0;
        }
        if (onSecond)
            circ = &e2;      // the same count on either circle (meetOnSecond)
    }
    N L, B;
    KSIGN(sd, lineCircleDelta(gx, gy, k, *circ, L, B));
    return sd < 0 ? 0 : (sd == 0 ? 1 : 2);
}

// The point of the circle e in the direction w from its centre (sigma +1) or opposite (-1):
// c + sigma r w / |w|, c = -G / 2W, r = sqrt(Delta_c) / 2W, Delta_c = |G|^2 - 4 W K.
template <class N> int circleFoot(const CurveN<N>& e, const N& wx, const N& wy, int sigma, RP<N>& out)
{
    const N Lw = wx * wx + wy * wy;
    KSIGN(sl, Lw);
    if (sl == 0)
        return kInvalid;
    const N dc = e.Gx * e.Gx + e.Gy * e.Gy - scale2(e.W * e.K, 2);
    const N sig = cst<N>(static_cast<double>(sigma));
    out.px = cst<N>(0.0) - e.Gx * Lw;
    out.py = cst<N>(0.0) - e.Gy * Lw;
    out.qx = sig * wx;
    out.qy = sig * wy;
    out.D = dc * Lw;
    out.den = scale2(e.W, 1) * Lw;
    return 1;
}

// A line and a circle (two Segment curves) with a stored point T in common: T lies on both (a
// curve passes through its own a and b), so their common points are T and T' = T + t' u on the
// line X = T + t u, u = b - a of the line. On it E(T + t u) =
// W |u|^2 t^2 + s t + E(T) with s = 2 W T.u + G.u and E(T) = 0, so t' = -s / (W |u|^2): one root
// (a tangency, the discriminant of lineCircle 0) when s = 0. The roots of lineCircle are ordered
// along the line's direction (gy, -gx), which for a Segment line is u: index 0 is the one of the
// smaller t. So the point of index `index` is T or T', and T' has rational coordinates (q = D = 0):
// the same point as lineCircle's, without the square root of a discriminant that is nearly 0 where
// the circle is nearly tangent to the line at T (an arc of a round join and its offset line).
inline bool sharedStoredPoint(const XCurve& c1, const XCurve& c2, const XCurve*& line, const XCurve*& circ, Point& T)
{
    if (c1.kind != XCurve::Kind::Segment || c2.kind != XCurve::Kind::Segment || (c1.bulge == 0.0) == (c2.bulge == 0.0))
        return false;
    line = c1.bulge == 0.0 ? &c1 : &c2;
    circ = c1.bulge == 0.0 ? &c2 : &c1;
    for (const Point P : {line->a, line->b})
        if (same(P, circ->a) || same(P, circ->b)) {
            T = P;
            return std::isfinite(T.x) && std::isfinite(T.y);
        }
    return false;
}

template <class N> int sharedMeetRP(const XCurve& line, const XCurve& circ, Point T, int index, RP<N>& out)
{
    if (index < 0 || index > 1)
        return kInvalid;
    const N ax = crd<N>(line.a.x, 0), ay = crd<N>(line.a.y, 1);
    const N ux = crd<N>(line.b.x, 0) - ax, uy = crd<N>(line.b.y, 1) - ay;
    const N L = ux * ux + uy * uy;
    KSIGN(sl, L);
    if (sl == 0)
        return kInvalid;
    const CurveN<N> e = curveOf<N>(circ);
    const N tx = crd<N>(T.x, 0), ty = crd<N>(T.y, 1);
    const N slope = scale2(e.W, 1) * (tx * ux + ty * uy) + e.Gx * ux + e.Gy * uy;
    KSIGN(ss, slope);
    // t' = -slope / (W L): T' comes first along u when slope > 0.
    const bool isT = ss == 0 ? true : (ss > 0 ? index == 1 : index == 0);
    if (ss == 0 && index != 0)
        return kInvalid;
    if (isT) {
        out = rpOf<N>(T);
        return 1;
    }
    out.den = e.W * L;
    out.px = tx * out.den - slope * ux;
    out.py = ty * out.den - slope * uy;
    out.qx = out.qy = out.D = cst<N>(0.0);
    return 1;
}

// A line (a Segment curve) and a disc of radius rho > 0 whose centre c is a stored point of the
// line (its a or b): c lies on the line, so their common points are c - rho u / |u| (index 0, the
// first along the line's direction u = b - a, the order of lineCircle) and c + rho u / |u|
// = ((c L + sigma rho u sqrt L) / L) with L = |u|^2, sigma = -1, +1. The
// same points as lineCircle's, without a discriminant that cancels from the size of the line's
// length to that of rho (the joint of a line piece on the cell of its own end).
inline bool discOnLine(const XCurve& c1, const XCurve& c2, const XCurve*& line, const XCurve*& disc)
{
    for (int k = 0; k < 2; ++k) {
        const XCurve& l = k == 0 ? c1 : c2;
        const XCurve& d = k == 0 ? c2 : c1;
        if (l.kind == XCurve::Kind::Segment && l.bulge == 0.0 && d.kind == XCurve::Kind::Disc && d.r.num > 0 &&
            d.eps > 0.0 && (same(d.a, l.a) || same(d.a, l.b)) && std::isfinite(d.a.x) && std::isfinite(d.a.y)) {
            line = &l;
            disc = &d;
            return true;
        }
    }
    return false;
}

template <class N> int discOnLineRP(const XCurve& line, const XCurve& disc, int index, RP<N>& out)
{
    if (index < 0 || index > 1)
        return kInvalid;
    const N ux = crd<N>(line.b.x, 0) - crd<N>(line.a.x, 0), uy = crd<N>(line.b.y, 1) - crd<N>(line.a.y, 1);
    const N L = ux * ux + uy * uy;
    KSIGN(sl, L);
    if (sl == 0)
        return kInvalid;
    const N rho = lenOf<N>(disc.r, disc.eps);
    const N sig = cst<N>(index == 0 ? -1.0 : 1.0);
    out.px = crd<N>(disc.a.x, 0) * L;
    out.py = crd<N>(disc.a.y, 1) * L;
    out.qx = sig * rho * ux;
    out.qy = sig * rho * uy;
    out.D = L;
    out.den = L;
    return 1;
}

template <class N> int pointRP(const XPoint& X, RP<N>& out)
{
    switch (X.kind) {
    case XPoint::Kind::Double:
        out = rpOf<N>(X.p);
        return 1;
    case XPoint::Kind::Meet: {
        const XCurve* line = nullptr;
        const XCurve* circ = nullptr;
        Point T;
        if (discOnLine(X.c1, X.c2, line, circ))
            return discOnLineRP(*line, *circ, X.index, out);
        if (sharedStoredPoint(X.c1, X.c2, line, circ, T))
            return sharedMeetRP(*line, *circ, T, X.index, out);
        return meetRP(curveOf<N>(X.c1), curveOf<N>(X.c2), X.index, out, meetOnSecond(X.c1, X.c2));
    }
    case XPoint::Kind::Extreme: {
        const CurveN<N> e = curveOf<N>(X.c1);
        if (!e.circle)
            return kInvalid;
        out.px = cst<N>(0.0) - e.Gx;
        out.qx = cst<N>(X.index < 0 ? -1.0 : 1.0);
        out.py = cst<N>(0.0) - e.Gy;
        out.qy = cst<N>(0.0);
        out.D = e.Gx * e.Gx + e.Gy * e.Gy - scale2(e.W * e.K, 2);
        out.den = scale2(e.W, 1);
        return 1;
    }
    case XPoint::Kind::Foot: {
        const CurveN<N> e = curveOf<N>(X.c1);
        const N px = crd<N>(X.p.x, 0), py = crd<N>(X.p.y, 1);
        if (e.circle)
            return circleFoot(e, scale2(e.W, 1) * px + e.Gx, scale2(e.W, 1) * py + e.Gy, X.index < 0 ? -1 : 1, out);
        const N L = e.Gx * e.Gx + e.Gy * e.Gy;
        KSIGN(sl, L);
        if (sl == 0)
            return kInvalid;
        const N Ep = e.Gx * px + e.Gy * py + e.K;
        out.px = px * L - Ep * e.Gx;
        out.py = py * L - Ep * e.Gy;
        out.qx = out.qy = out.D = cst<N>(0.0);
        out.den = L;
        return 1;
    }
    }
    return kInvalid;
}

// E at X times den^2: a + b sqrt(D).
template <class N> void curveAt(const CurveN<N>& e, const RP<N>& X, N& a, N& b)
{
    a = e.W * (X.px * X.px + X.py * X.py + (X.qx * X.qx + X.qy * X.qy) * X.D) +
        X.den * (e.Gx * X.px + e.Gy * X.py) + e.K * X.den * X.den;
    b = scale2(e.W * (X.px * X.qx + X.py * X.qy), 1) + X.den * (e.Gx * X.qx + e.Gy * X.qy);
}

template <class N> int curveSign(const CurveN<N>& e, const RP<N>& X)
{
    N a, b;
    curveAt(e, X, a, b);
    return sgn1(a, b, X.D);
}

// The sign of coordinate `axis` of X minus that of Y.
template <class N> int coordCompare(const RP<N>& X, const RP<N>& Y, int axis)
{
    const N& p1 = axis == 0 ? X.px : X.py;
    const N& q1 = axis == 0 ? X.qx : X.qy;
    const N& p2 = axis == 0 ? Y.px : Y.py;
    const N& q2 = axis == 0 ? Y.qx : Y.qy;
    const N zero = cst<N>(0.0);
    return sgn2(p1 * Y.den - p2 * X.den, q1 * Y.den, zero - q2 * X.den, zero, X.D, Y.D);
}

// The sign of |X - Y|^2 - r^2 (r in N).
template <class N> int distCompare(const RP<N>& X, const RP<N>& Y, const N& r)
{
    const N ux = X.px * Y.den - Y.px * X.den, uy = X.py * Y.den - Y.py * X.den;
    const N ax = X.qx * Y.den, ay = X.qy * Y.den;
    const N bx = cst<N>(0.0) - Y.qx * X.den, by = cst<N>(0.0) - Y.qy * X.den;
    const N dd = X.den * Y.den;
    const N A = ux * ux + uy * uy + (ax * ax + ay * ay) * X.D + (bx * bx + by * by) * Y.D - r * r * dd * dd;
    const N B = scale2(ux * ax + uy * ay, 1);
    const N C = scale2(ux * bx + uy * by, 1);
    const N E = scale2(ax * bx + ay * by, 1);
    return sgn2(A, B, C, E, X.D, Y.D);
}

// ---- The decisions, stage by stage.

// The anchor of the filters for one decision (see FilterFrame); restored when the decision ends,
// so that a decision inside another keeps the outer frame.
struct FrameScope {
    FilterFrame& f;
    FilterFrame saved;
    FrameScope(FilterFrame& frame, const Point* anchor) : f(frame)
    {
        saved = f;
        if (anchor && !f.disabled && std::isfinite(anchor->x) && std::isfinite(anchor->y)) {
            f.on = true;
            f.o[0] = anchor->x;
            f.o[1] = anchor->y;
        } else {
            f.on = false;
        }
    }
    ~FrameScope() { f = saved; }
    FrameScope(const FrameScope&) = delete;
    FrameScope& operator=(const FrameScope&) = delete;
    void off() { f.on = false; }
};

// The filters of decideK alone (stages 0 and 1, with all stages on and the x87 precision): its
// answer where they decide, counted and subject to xKernelFailForTest as that decision, else kUnk
// with nothing counted, so that a caller may try something else before the exact stage (decideK,
// which then counts the decision once).
template <class F> int filterK(XFamily family, F f, const Point* anchor = nullptr)
{
    KernelState& ks = kstate();
    if (ks.stage != XStage::All || !extendedPrecisionOn())
        return kUnk;
    int r = kUnk;
    bool first = false;
    {
        FrameScope frame(ks.frame, anchor);
        r = f(static_cast<F0*>(nullptr));
        first = r != kUnk;
        if (!first)
            r = f(static_cast<F1*>(nullptr));
    }
    if (r == kUnk)
        return kUnk;
    if (ks.failAfter >= 0 && ks.failFamily == static_cast<int>(family)) {
        if (ks.failAfter == 0) {
            ks.failAfter = -1;
            ++ks.errors;
            return kInvalid;
        }
        --ks.failAfter;
    }
    XFamilyStats& st = ks.stats[static_cast<int>(family)];
    if (first)
        ++st.stage0;
    else
        ++st.stage1;
    if (r == kInvalid)
        ++ks.errors;
    return r;
}

template <class F> int decideK(XFamily family, F f, const Point* anchor = nullptr)
{
    KernelState& ks = kstate();
    FrameScope frame(ks.frame, anchor);
    XFamilyStats& st = ks.stats[static_cast<int>(family)];
    if (ks.failAfter >= 0 && ks.failFamily == static_cast<int>(family)) {
        if (ks.failAfter == 0) {
            ks.failAfter = -1;
            ++ks.errors;
            return kInvalid;
        }
        --ks.failAfter;
    }
    if (ks.stage == XStage::All || ks.stage == XStage::Stage0) {
        const int r = f(static_cast<F0*>(nullptr));
        if (r != kUnk) {
            ++st.stage0;
            if (r == kInvalid)
                ++ks.errors;
            return r;
        }
        if (ks.stage == XStage::Stage0) {
            ks.undecided = true;
            return 0;
        }
    }
    if (ks.stage == XStage::All || ks.stage == XStage::Stage1) {
        if (!extendedPrecisionOn())
            ++ks.lowPrecision;   // its bound is false: a public entry did not set the precision
        const int r = f(static_cast<F1*>(nullptr));
        if (r != kUnk) {
            ++st.stage1;
            if (r == kInvalid)
                ++ks.errors;
            return r;
        }
        if (ks.stage == XStage::Stage1) {
            ks.undecided = true;
            return 0;
        }
    }
    frame.off();     // the exact stage takes the coordinates as they are
    ks.bits = 0;
    ks.degree = 0;
    ks.excess = -1e300;
    ks.lcPerDegree = 0.0;
    nonFiniteSeen() = false;
    const int r = f(static_cast<Ex*>(nullptr));
    if (nonFiniteSeen()) {
        // A non-finite input (a precondition broken): no sign exists.
        nonFiniteSeen() = false;
        ++ks.errors;
        return kInvalid;
    }
    ++st.exact;
    st.maxBits = std::max(st.maxBits, ks.bits);
    st.maxDegree = std::max(st.maxDegree, ks.degree);
    st.maxExcess = std::max(st.maxExcess, ks.excess);
    st.maxLcPerDegree = std::max(st.maxLcPerDegree, ks.lcPerDegree);
    if (r == kUnk || r == kInvalid) {
        ++ks.errors;
        return kInvalid;
    }
    return r;
}

// A decision taken without the stages (a shortcut: an identity, or a
// filter with a proved error bound): counted as a decision of stage 0 of its family and subject to
// xKernelFailForTest like every other, so that the injected kernel errors of G6.10 reach it.
// False when an injected error fires (counted in xKernelErrors).
bool kernelShortcutIn(KernelState& ks, XFamily family)
{
    if (ks.failAfter >= 0 && ks.failFamily == static_cast<int>(family)) {
        if (ks.failAfter == 0) {
            ks.failAfter = -1;
            ++ks.errors;
            return false;
        }
        --ks.failAfter;
    }
    ++ks.stats[static_cast<int>(family)].stage0;
    return true;
}

bool kernelShortcut(XFamily family)
{
    return kernelShortcutIn(kstate(), family);
}

// Whether the decisions from distances and intervals in long double, taken before the stages, may be
// tried: with all stages on, and the x87 precision that their bounds assume. Without it the miss is
// counted, as stage 1 counts its own (xKernelLowPrecision), and the stages decide.
bool shortcutsOn(KernelState& ks)
{
    if (ks.stage != XStage::All)
        return false;
    if (extendedPrecisionOn())
        return true;
    ++ks.lowPrecision;
    return false;
}

#define KDECIDE(family, ...)                                    \
    decideK(family, [&](auto* tag) -> int {                     \
        using N = std::remove_pointer_t<decltype(tag)>;         \
        __VA_ARGS__                                             \
    })

// The same with the filters in the frame of the double point `anchor` (FilterFrame).
#define KDECIDE_AT(family, anchor, ...)                                    \
    decideK(family, [&](auto* tag) -> int {                     \
        using N = std::remove_pointer_t<decltype(tag)>;         \
        __VA_ARGS__                                             \
    }, &(anchor))

// ---- X7 helpers: the key of a piece (x, or y on a vertical line).

bool sameDescription(const XCurve& c, const XCurve& d);
thread_local bool t_identityShortcutsOn = true;

// The identities of X7 and of xOnPiece below (extremeAxisSign, mirroredBisectorMeet) take
// their premises from the descriptions of the points, never from a caller: an extreme of the
// piece's own curve (the same description as piece.curve, a circle) and a point that lies on
// that curve by its description (onCurveByDescription). The call sites, checked: cells.cpp
// (the breakpoints of a piece are its ends and its meets with the cell's conditions, the visit
// ends the same; coordSign compares on a horizontal line piece, a line, where no branch
// applies), label.cpp and drawing.cpp (the ends of an edge's breakpoints on its piece),
// pieces.cpp (the positions of a class on its upper and lower pieces: ends, meets and
// extremes of the class circle), rotation.cpp (a horizontal line piece again), noding.cpp and
// struts.cpp (xOnPiece of meets of the piece's curve). A point whose description does not show
// it on the curve, a double point among them, takes the stages as before.
//
// The side (-1, +1) of X if it is an extreme of the circle c by its description, else 0.
inline int extremeSideOf(const XPoint& X, const XCurve& c)
{
    if (!t_identityShortcutsOn || X.kind != XPoint::Kind::Extreme || !c.circle() || !sameDescription(X.c1, c))
        return 0;
    return X.index < 0 ? -1 : 1;
}

// Whether X lies on the curve c by its description: a meet of c with a curve, an extreme of c,
// a foot on c (a circle's nearest or farthest point, a line's foot), or a stored end of c. Any other
// double point is not known to (that needs arithmetic).
inline bool onCurveByDescription(const XPoint& X, const XCurve& c)
{
    switch (X.kind) {
    case XPoint::Kind::Meet: return sameDescription(X.c1, c) || sameDescription(X.c2, c);
    case XPoint::Kind::Extreme:
    case XPoint::Kind::Foot: return sameDescription(X.c1, c);
    case XPoint::Kind::Double:
        return c.kind == XCurve::Kind::Segment && !same(c.a, c.b) && (same(X.p, c.a) || same(X.p, c.b));
    }
    return false;
}

int pieceAxis(const XPiece& P)
{
    return (!P.curve.circle() && P.curve.a.x == P.curve.b.x) ? 1 : 0;
}

// The sign of x_A - x_B for a point A of the circle c and the extreme B of c on the side `side`
// (-1 leftmost, +1 rightmost). Every point of c has x within [cx - r, cx + r], at an end exactly
// at the extreme of that side, the points with y = cy: x_A - x_B is -side unless y_A = cy, and
// then 0 if A is on B's side of the centre (it is B), else -side. Signs of y_A - cy and
// x_A - cx (linear in A, without the cancellation of x near an extreme, where x changes with
// the square of the distance along the circle) instead of x_A - x_B.
template <class N> int extremeAxisSign(const CurveN<N>& c, const RP<N>& A, int side)
{
    const N tw = scale2(c.W, 1);
    const int sy = sgn1(tw * A.py + c.Gy * A.den, tw * A.qy, A.D);
    if (sy == kUnk)
        return kUnk;
    if (sy != 0)
        return -side;
    const int sx = sgn1(tw * A.px + c.Gx * A.den, tw * A.qx, A.D);
    if (sx == kUnk)
        return kUnk;
    return sx == side ? 0 : -side;
}

// onCurve: X lies on P's curve by its description (extremeOf below), which lets the comparisons
// with an end of P that is an extreme of that curve take extremeAxisSign.
template <class N> int onPieceN(const XPiece& P, const CurveN<N>& e, const RP<N>& X, bool onCurve = false, int sideX = 0)
{
    if (e.circle && P.half != 0) {
        // y - cy = (2 W y + Gy) / 2W.
        KSIGN1(sy, scale2(e.W, 1) * X.py + e.Gy * X.den, scale2(e.W, 1) * X.qy, X.D);
        if (sy * P.half < 0)
            return 0;
    }
    RP<N> S, E;
    KTRY(ok1, pointRP(P.s, S));
    KTRY(ok2, pointRP(P.e, E));
    (void)ok1;
    (void)ok2;
    const int axis = pieceAxis(P);
    const int sideS = onCurve ? extremeSideOf(P.s, P.curve) : 0, sideE = onCurve ? extremeSideOf(P.e, P.curve) : 0;
    // sign(x_X - x_T) for an end T that is an extreme on the side sT (X itself may be one: sideX).
    auto byExtreme = [&](int sT) { return sideX != 0 ? (sideX < sT ? -1 : (sideX > sT ? 1 : 0)) : extremeAxisSign(e, X, sT); };
    const int a = sideS != 0 ? byExtreme(sideS) : coordCompare(X, S, axis);
    if (a == kUnk)
        return kUnk;
    const int b = sideE != 0 ? byExtreme(sideE) : coordCompare(X, E, axis);
    if (b == kUnk)
        return kUnk;
    return a * b <= 0 ? 1 : 0;
}

// ---- X10 and X11: the zones of a segment S and the sign of dist(X, S) - R.

template <class N> struct Zones {
    bool arc = false;
    N Ax, Ay, Bx, By, R;
    N dx, dy;                  // line: B - A
    CurveN<N> e;               // arc: its circle
    N dc;                      // arc: |G|^2 - 4 W K = (2 W r)^2
    N PAx, PAy, PBx, PBy;      // arc: 2 W A + G, 2 W B + G (directions from the centre)
    int sigma = 1;             // arc: +1 counter-clockwise
    int nLines = 0;
    N gx[3], gy[3], k[3];      // the lines that bound the zones
};

template <class N> Zones<N> zonesOf(const XCurve& S, const N& R)
{
    Zones<N> z;
    z.Ax = crd<N>(S.a.x, 0);
    z.Ay = crd<N>(S.a.y, 1);
    z.Bx = crd<N>(S.b.x, 0);
    z.By = crd<N>(S.b.y, 1);
    z.R = R;
    z.dx = z.Bx - z.Ax;
    z.dy = z.By - z.Ay;
    z.arc = S.bulge != 0.0;
    if (!z.arc) {
        // The normals at A and B: (X - A).d = 0, (X - B).d = 0.
        z.nLines = 2;
        z.gx[0] = z.gx[1] = z.dx;
        z.gy[0] = z.gy[1] = z.dy;
        z.k[0] = cst<N>(0.0) - (z.dx * z.Ax + z.dy * z.Ay);
        z.k[1] = cst<N>(0.0) - (z.dx * z.Bx + z.dy * z.By);
        return z;
    }
    z.e = curveOf<N>(S);
    z.sigma = S.bulge > 0.0 ? 1 : -1;
    const N tw = scale2(z.e.W, 1);
    z.dc = z.e.Gx * z.e.Gx + z.e.Gy * z.e.Gy - scale2(z.e.W * z.e.K, 2);
    z.PAx = tw * z.Ax + z.e.Gx;
    z.PAy = tw * z.Ay + z.e.Gy;
    z.PBx = tw * z.Bx + z.e.Gx;
    z.PBy = tw * z.By + z.e.Gy;
    // The lines through the centre and A, B: cross(P, 2 W X + G) = 0; the mediator of A, B:
    // 2 (B - A).X + |A|^2 - |B|^2 = 0.
    z.nLines = 3;
    z.gx[0] = cst<N>(0.0) - tw * z.PAy;
    z.gy[0] = tw * z.PAx;
    z.k[0] = z.PAx * z.e.Gy - z.PAy * z.e.Gx;
    z.gx[1] = cst<N>(0.0) - tw * z.PBy;
    z.gy[1] = tw * z.PBx;
    z.k[1] = z.PBx * z.e.Gy - z.PBy * z.e.Gx;
    z.gx[2] = scale2(z.dx, 1);
    z.gy[2] = scale2(z.dy, 1);
    z.k[2] = (z.Ax * z.Ax + z.Ay * z.Ay) - (z.Bx * z.Bx + z.By * z.By);
    return z;
}

// The sign of |X - Q|^2 - R^2 for the point Q = (qx, qy) given in N.
template <class N> int pointDistSign(const RP<N>& X, const N& Qx, const N& Qy, const N& R)
{
    const N ux = X.px - Qx * X.den, uy = X.py - Qy * X.den;
    const N a = ux * ux + uy * uy + (X.qx * X.qx + X.qy * X.qy) * X.D - R * R * X.den * X.den;
    const N b = scale2(ux * X.qx + uy * X.qy, 1);
    return sgn1(a, b, X.D);
}

// The sign of dist(X, S) - R.
template <class N> int zoneSign(const Zones<N>& z, const RP<N>& X)
{
    if (!z.arc) {
        const N ax = X.px - z.Ax * X.den, ay = X.py - z.Ay * X.den;
        const N bx = X.px - z.Bx * X.den, by = X.py - z.By * X.den;
        // The sides of the normals at A and B, taken without KSIGN1 (for an arc below).
        const int tA = sgn1(ax * z.dx + ay * z.dy, X.qx * z.dx + X.qy * z.dy, X.D);
        if (tA != kUnk && tA < 0)
            return pointDistSign(X, z.Ax, z.Ay, z.R);
        const int tB = sgn1(bx * z.dx + by * z.dy, X.qx * z.dx + X.qy * z.dy, X.D);
        if (tB != kUnk && tB > 0)
            return pointDistSign(X, z.Bx, z.By, z.R);
        const N al = z.dx * ay - z.dy * ax;
        const N be = z.dx * X.qy - z.dy * X.qx;
        const N L = z.dx * z.dx + z.dy * z.dy;
        const int band = sgn1(al * al + be * be * X.D - z.R * z.R * L * X.den * X.den, scale2(al * be, 1), X.D);
        if (tA != kUnk && tB != kUnk)
            return band;
        // X on or next to a normal at an end, on a side this stage does not decide: its distance
        // is that of the band or of the end beyond the normal; where they agree, that is the sign.
        if (band == kUnk)
            return kUnk;
        if (tA == kUnk && pointDistSign(X, z.Ax, z.Ay, z.R) != band)
            return kUnk;
        if (tB == kUnk && pointDistSign(X, z.Bx, z.By, z.R) != band)
            return kUnk;
        return band;
    }
    const N tw = scale2(z.e.W, 1);
    const N y0x = tw * X.px + z.e.Gx * X.den, y0y = tw * X.py + z.e.Gy * X.den;
    const N y1x = tw * X.qx, y1y = tw * X.qy;
    // The sides of the two rays of the cone: taken without KSIGN1, so that
    // a side that this stage does not decide leaves the two formulas below to be compared.
    const int c1 = sgn1(z.PAx * y0y - z.PAy * y0x, z.PAx * y1y - z.PAy * y1x, X.D);
    const int c2 = sgn1(y0x * z.PBy - y0y * z.PBx, y1x * z.PBy - y1y * z.PBx, X.D);
    // Inside the cone: the sign of | |X - c| - r | - R, as the larger of the signs of
    // |X - c| - (r + R) (outer) and (r - R) - |X - c| (the max of two numbers has the sign of the
    // larger sign). The side of the circle, which is not decided by the filters for a point
    // within a few units in the last place of it, is not needed.
    auto interior = [&]() -> int {
        const N zero = cst<N>(0.0);
        const N Ya = y0x * y0x + y0y * y0y + (y1x * y1x + y1y * y1y) * X.D;
        const N Yb = scale2(y0x * y1x + y0y * y1y, 1);
        const N den2 = X.den * X.den;
        const N WR = z.e.W * z.R;
        const N base = Ya - den2 * (z.dc + scale2(WR * WR, 2));
        const N cross4 = scale2(WR * den2, 2);
        // |2 W (X - c)|^2 = |Y|^2 against (2 W (r + R))^2 = dc + 4 W^2 R^2 + 4 W R sqrt(dc).
        KSIGN2(outer, base, Yb, zero - cross4, zero, X.D, z.dc);
        if (outer > 0)
            return 1;
        KSIGN(rr, z.dc - scale2(WR * WR, 2));
        if (rr < 0)
            return outer;                  // r < R: (r - R) - |X - c| < 0
        if (rr == 0) {
            KSIGN1(atc, Ya, Yb, X.D);      // r = R: (r - R) - |X - c| = -|X - c|
            return std::max(outer, atc == 0 ? 0 : -1);
        }
        // r > R: (r - R) - |X - c| against 0, i.e. -(|Y|^2 - (2 W (r - R))^2).
        KSIGN2(inner, base, Yb, cross4, zero, X.D, z.dc);
        return std::max(outer, -inner);
    };
    auto ends = [&]() -> int {
        KSIGN1(m, z.gx[2] * X.px + z.gy[2] * X.py + z.k[2] * X.den, z.gx[2] * X.qx + z.gy[2] * X.qy, X.D);
        return m <= 0 ? pointDistSign(X, z.Ax, z.Ay, z.R) : pointDistSign(X, z.Bx, z.By, z.R);
    };
    if ((c1 != kUnk && c1 * z.sigma < 0) || (c2 != kUnk && c2 * z.sigma < 0))
        return ends();
    if (c1 != kUnk && c2 != kUnk)
        return interior();
    // X on or next to a ray of the cone, on a side this stage does not decide. Its distance from
    // S is given by one of the two formulas (inside the cone or beyond it), whichever its side;
    // where both give the same sign, that is the sign.
    const int i = interior();
    if (i == kUnk)
        return kUnk;
    const int o = ends();
    if (o == kUnk)
        return kUnk;
    return i == o ? i : kUnk;
}

// A point v + t (b - v) of the spoke from the double v to b, t = tn / td with tn, td in
// Q(sqrt D): 1 and the point if 0 <= t <= 1, 0 if not (or td = 0).
template <class N> int spokePoint(const N& vx, const N& vy, const RP<N>& b, const N& tn0, const N& tn1,
                                  const N& td0, const N& td1, RP<N>& out)
{
    KSIGN1(sd, td0, td1, b.D);
    if (sd == 0)
        return 0;
    KSIGN1(sn, tn0, tn1, b.D);
    if (sn * sd < 0)
        return 0;
    KSIGN1(s1, td0 - tn0, td1 - tn1, b.D);
    if (s1 * sd < 0)
        return 0;
    const N ux = b.px - vx * b.den, uy = b.py - vy * b.den;
    // x = (v td bden + tn (u + w sqrt D)) / (td bden), w = b.q.
    const N nx0 = vx * b.den * td0 + tn0 * ux + tn1 * b.qx * b.D;
    const N nx1 = vx * b.den * td1 + tn0 * b.qx + tn1 * ux;
    const N ny0 = vy * b.den * td0 + tn0 * uy + tn1 * b.qy * b.D;
    const N ny1 = vy * b.den * td1 + tn0 * b.qy + tn1 * uy;
    const N d0 = b.den * td0, d1 = b.den * td1;
    const N norm = d0 * d0 - d1 * d1 * b.D;
    KSIGN(sm, norm);
    if (sm != 0) {
        // Times the conjugate d0 - d1 sqrt D.
        N px = nx0 * d0 - nx1 * d1 * b.D, qx = nx1 * d0 - nx0 * d1;
        N py = ny0 * d0 - ny1 * d1 * b.D, qy = ny1 * d0 - ny0 * d1;
        N den = norm;
        if (sm < 0) {
            px = -px;
            qx = -qx;
            py = -py;
            qy = -qy;
            den = -den;
        }
        out.px = px;
        out.qx = qx;
        out.py = py;
        out.qy = qy;
        out.den = den;
        out.D = b.D;
        return 1;
    }
    // d0 = d1 sqrt D != 0: sqrt D = d0 / d1 is rational, and the point is
    // (n0 d1 + n1 d0) / (2 d0 d1).
    N px = nx0 * d1 + nx1 * d0, py = ny0 * d1 + ny1 * d0;
    N den = scale2(d0 * d1, 1);
    KSIGN(sden, den);
    if (sden < 0) {
        px = -px;
        py = -py;
        den = -den;
    }
    out.px = px;
    out.py = py;
    out.qx = out.qy = out.D = cst<N>(0.0);
    out.den = den;
    return 1;
}

template <class N> int insideN(const XPrim& P, const XCurve& S, XLen Rlen, double eps)
{
    const N R = lenOf<N>(Rlen, eps);
    const Zones<N> z = zonesOf<N>(S, R);
    const N zero = cst<N>(0.0);
    // The centre of S, as cp / cden.
    N cpx, cpy, cden;
    if (z.arc) {
        cpx = zero - z.e.Gx;
        cpy = zero - z.e.Gy;
        cden = scale2(z.e.W, 1);
    }
    auto test = [&](const RP<N>& X) -> int {
        const int s = zoneSign(z, X);
        if (s == kUnk)
            return kUnk;
        return s > 0 ? 0 : 1;
    };
    if (P.kind == XPrim::Kind::Spoke) {
        RP<N> b;
        KTRY(okb, pointRP(P.b, b));
        (void)okb;
        const N vx = crd<N>(P.v.x, 0), vy = crd<N>(P.v.y, 1);
        KTRY(t0, test(rpOf<N>(P.v)));
        if (!t0)
            return 0;
        KTRY(t1, test(b));
        if (!t1)
            return 0;
        const N ux = b.px - vx * b.den, uy = b.py - vy * b.den;
        for (int i = 0; i < z.nLines; ++i) {
            RP<N> X;
            const N kv = z.gx[i] * vx + z.gy[i] * vy + z.k[i];
            KTRY(on, spokePoint(vx, vy, b, zero - kv * b.den, zero, z.gx[i] * ux + z.gy[i] * uy,
                                z.gx[i] * b.qx + z.gy[i] * b.qy, X));
            if (on) {
                KTRY(t, test(X));
                if (!t)
                    return 0;
            }
        }
        if (z.arc) {
            RP<N> X;
            const N ex = cpx - vx * cden, ey = cpy - vy * cden;
            KTRY(on, spokePoint(vx, vy, b, b.den * (ex * ux + ey * uy), b.den * (ex * b.qx + ey * b.qy),
                                cden * (ux * ux + uy * uy + (b.qx * b.qx + b.qy * b.qy) * b.D),
                                scale2(cden * (ux * b.qx + uy * b.qy), 1), X));
            if (on) {
                KTRY(t, test(X));
                if (!t)
                    return 0;
            }
        }
        return 1;
    }
    // A curve part (Part) or an arc between doubles (Arc).
    const bool isArc = P.kind == XPrim::Kind::Arc;
    const XCurve& pc = isArc ? P.arc : P.piece.curve;
    const CurveN<N> e = curveOf<N>(pc);
    auto onPrim = [&](const RP<N>& X) -> int {
        if (!isArc)
            return onPieceN(P.piece, e, X);
        const N ax = crd<N>(pc.a.x, 0), ay = crd<N>(pc.a.y, 1);
        const N dx = crd<N>(pc.b.x, 0) - ax, dy = crd<N>(pc.b.y, 1) - ay;
        if (pc.bulge == 0.0) {
            // A line segment: X is on the line of a -> b (it is a point of e), and on the
            // segment where (X - a).(b - a) >= 0 and (X - b).(b - a) <= 0 (den > 0). Same degree
            // as the chord test below.
            const N bx = crd<N>(pc.b.x, 0), by = crd<N>(pc.b.y, 1);
            const N q = dx * X.qx + dy * X.qy;
            KSIGN1(ta, dx * (X.px - ax * X.den) + dy * (X.py - ay * X.den), q, X.D);
            if (ta < 0)
                return 0;
            KSIGN1(tb, dx * (X.px - bx * X.den) + dy * (X.py - by * X.den), q, X.D);
            return tb <= 0 ? 1 : 0;
        }
        // On the arc's side of the chord a -> b, or on the chord: cross(b - a, X - a) bulge <= 0.
        KSIGN1(s, dx * (X.py - ay * X.den) - dy * (X.px - ax * X.den), dx * X.qy - dy * X.qx, X.D);
        return s * (pc.bulge > 0.0 ? 1 : -1) <= 0 ? 1 : 0;
    };
    // A critical point that passes the test needs no answer of whether it is on the primitive
    // (either way it does not fail the primitive): where this stage does not decide whether it
    // is on it (a point next to an end of the primitive), the test decides.
    auto consider = [&](const RP<N>& X) -> int {
        const int on = onPrim(X);
        if (on == kInvalid)
            return kInvalid;
        if (on == 0)
            return 1;
        const int t = test(X);
        if (on == kUnk)
            return t == 1 ? 1 : kUnk;
        return t;
    };
    // The ends.
    if (isArc) {
        KTRY(t0, test(rpOf<N>(pc.a)));
        if (!t0)
            return 0;
        KTRY(t1, test(rpOf<N>(pc.b)));
        if (!t1)
            return 0;
        // A Segment of length 0 is the point a (its curve is no curve).
        if (pc.a.x == pc.b.x && pc.a.y == pc.b.y)
            return 1;
    } else {
        RP<N> s, en;
        KTRY(oks, pointRP(P.piece.s, s));
        KTRY(oke, pointRP(P.piece.e, en));
        (void)oks;
        (void)oke;
        KTRY(t0, test(s));
        if (!t0)
            return 0;
        KTRY(t1, test(en));
        if (!t1)
            return 0;
    }
    // The points on the lines that bound the zones.
    for (int i = 0; i < z.nLines; ++i) {
        CurveN<N> line;
        line.W = zero;
        line.Gx = z.gx[i];
        line.Gy = z.gy[i];
        line.K = z.k[i];
        line.circle = false;
        if (!e.circle) {
            RP<N> X;
            const int r = meetRP(e, line, 0, X);
            if (r == kUnk)
                return kUnk;
            if (r == 1) {
                KTRY(t, consider(X));
                if (!t)
                    return 0;
            }
            continue;
        }
        for (int idx = 0; idx < 2; ++idx) {
            RP<N> X;
            const int r = lineCircle(line.Gx, line.Gy, line.K, e, idx, X);
            if (r == kUnk)
                return kUnk;
            if (r == 1) {
                KTRY(t, consider(X));
                if (!t)
                    return 0;
            }
        }
    }
    // The critical points of the distance functions of the zones on the primitive's curve.
    if (!e.circle) {
        if (z.arc) {
            // The foot of the centre of S: the least |X - c| on the line.
            const N L = e.Gx * e.Gx + e.Gy * e.Gy;
            const N Ec = e.Gx * cpx + e.Gy * cpy + e.K * cden;
            RP<N> X;
            X.px = cpx * L - Ec * e.Gx;
            X.py = cpy * L - Ec * e.Gy;
            X.qx = X.qy = X.D = zero;
            X.den = cden * L;
            KTRY(t, consider(X));
            if (!t)
                return 0;
        }
        return 1;
    }
    const N tw = scale2(e.W, 1);
    N wx[4], wy[4];
    int nw = 0;
    wx[nw] = tw * z.Ax + e.Gx;      // towards A
    wy[nw++] = tw * z.Ay + e.Gy;
    wx[nw] = tw * z.Bx + e.Gx;      // towards B
    wy[nw++] = tw * z.By + e.Gy;
    if (z.arc) {
        wx[nw] = tw * cpx + e.Gx * cden;   // towards the centre of S
        wy[nw++] = tw * cpy + e.Gy * cden;
    } else {
        wx[nw] = zero - z.dy;              // along the normal of S
        wy[nw++] = z.dx;
    }
    for (int i = 0; i < nw; ++i) {
        KSIGN(sw, wx[i] * wx[i] + wy[i] * wy[i]);
        if (sw == 0)
            continue;                      // concentric (or A at the centre): constant
        for (int sigma = -1; sigma <= 1; sigma += 2) {
            RP<N> X;
            KTRY(ok, circleFoot(e, wx[i], wy[i], sigma, X));
            (void)ok;
            KTRY(t, consider(X));
            if (!t)
                return 0;
        }
    }
    return 1;
}

// ---- X2: an estimate of a coordinate, then exact comparisons with the midpoints of doubles.

// The mantissa of Wide: long double where it has 57 digits or more (x87, IEEE quad); else a
// double-double D2 (hi + lo, |lo| <= ulp(hi) / 2: 106 bits, Dekker's exact sum and product,
// no fused multiply-add), so that the estimate of xRound is within a fraction of a unit of a
// double on every platform. Only an estimate: no decision depends on it.
struct D2 {
    double hi = 0.0, lo = 0.0;
};
[[maybe_unused]] inline D2 d2Fast(double a, double b)            // |a| >= |b| or a = 0
{
    D2 r;
    r.hi = a + b;
    r.lo = b - (r.hi - a);
    return r;
}
[[maybe_unused]] inline D2 d2Sum(double a, double b)
{
    D2 r;
    r.hi = a + b;
    const double bb = r.hi - a;
    r.lo = (a - (r.hi - bb)) + (b - bb);
    return r;
}
[[maybe_unused]] inline void d2Split(double a, double& h, double& l)
{
    const double t = 134217729.0 * a;          // 2^27 + 1; |a| < 2^996 (a mantissa here)
    h = t - (t - a);
    l = a - h;
}
[[maybe_unused]] inline D2 d2Prod(double a, double b)
{
    double ah, al, bh, bl;
    d2Split(a, ah, al);
    d2Split(b, bh, bl);
    D2 r;
    r.hi = a * b;
    r.lo = ((ah * bh - r.hi) + ah * bl + al * bh) + al * bl;
    return r;
}
[[maybe_unused]] inline D2 operator+(const D2& a, const D2& b)
{
    D2 s = d2Sum(a.hi, b.hi);
    const D2 t = d2Sum(a.lo, b.lo);
    s = d2Fast(s.hi, s.lo + t.hi);
    return d2Fast(s.hi, s.lo + t.lo);
}
[[maybe_unused]] inline D2 operator-(const D2& a) { return D2{-a.hi, -a.lo}; }
[[maybe_unused]] inline D2 operator*(const D2& a, const D2& b)
{
    const D2 p = d2Prod(a.hi, b.hi);
    return d2Fast(p.hi, p.lo + (a.hi * b.lo + a.lo * b.hi));
}
[[maybe_unused]] inline D2 operator/(const D2& a, const D2& b)
{
    const double q1 = a.hi / b.hi;
    D2 r = a + (-(D2{q1, 0.0} * b));
    const double q2 = r.hi / b.hi;
    r = r + (-(D2{q2, 0.0} * b));
    const double q3 = r.hi / b.hi;
    return d2Fast(q1, q2) + D2{q3, 0.0};
}
[[maybe_unused]] inline bool isZeroM(const D2& a) { return a.hi == 0.0; }
[[maybe_unused]] inline bool isZeroM(Ld a) { return a == Ld(0.0); }
[[maybe_unused]] inline bool positiveM(const D2& a) { return a.hi > 0.0; }
[[maybe_unused]] inline bool positiveM(Ld a) { return a > Ld(0.0); }
[[maybe_unused]] inline D2 ldexpM(const D2& a, int k) { return D2{std::ldexp(a.hi, k), std::ldexp(a.lo, k)}; }
[[maybe_unused]] inline Ld ldexpM(Ld a, int k) { return std::ldexp(a, k); }
[[maybe_unused]] inline D2 frexpM(const D2& a, int* e)
{
    std::frexp(a.hi, e);
    return ldexpM(a, -*e);
}
[[maybe_unused]] inline Ld frexpM(Ld a, int* e) { return std::frexp(a, e); }
[[maybe_unused]] inline D2 sqrtM(const D2& a)
{
    // One Newton step from the double root: q + (a - q^2) / (2 q), a > 0.
    const double q = std::sqrt(a.hi);
    const D2 r = a + (-d2Prod(q, q));
    return d2Fast(q, r.hi / (2.0 * q));
}
[[maybe_unused]] inline Ld sqrtM(Ld a) { return std::sqrt(a); }
[[maybe_unused]] inline double toDoubleM(const D2& a, int k)
{
    // hi + lo rounded once, then scaled (exact unless the result is subnormal).
    return std::ldexp(a.hi + a.lo, k);
}
[[maybe_unused]] inline double toDoubleM(Ld a, int k) { return static_cast<double>(std::ldexp(a, k)); }
[[maybe_unused]] inline Ld toLdM(const D2& a, int k) { return std::ldexp(static_cast<Ld>(a.hi), k); }
[[maybe_unused]] inline Ld toLdM(Ld a, int k) { return std::ldexp(a, k); }
[[maybe_unused]] inline D2 mOf(double x, D2*) { return D2{x, 0.0}; }
[[maybe_unused]] inline Ld mOf(double x, Ld*) { return static_cast<Ld>(x); }

using WideM = std::conditional_t<(kLdDigits >= 57), Ld, D2>;

// m 2^e with a WideM m (an approximation with a long exponent).
struct Wide {
    WideM m{};
    long e = 0;
};

Wide wideNorm(WideM m, long e)
{
    Wide w;
    if (isZeroM(m))
        return w;
    int ex = 0;
    w.m = frexpM(m, &ex);
    w.e = e + ex;
    return w;
}

Wide wideOf(const Big& b)
{
    if (b.s == 0)
        return Wide();
    // The top three words (four for a D2, which holds 106 bits).
    const std::size_t words = kLdDigits >= 57 ? 3 : 4;
    const std::size_t n = b.m.size();
    const std::size_t from = n > words ? n - words : 0;
    WideM v = mOf(0.0, static_cast<WideM*>(nullptr));
    for (std::size_t i = n; i-- > from;)
        v = v * mOf(4294967296.0, static_cast<WideM*>(nullptr)) + mOf(static_cast<double>(b.m[i]), static_cast<WideM*>(nullptr));
    Wide w = wideNorm(v, b.e + 32 * static_cast<long>(from));
    if (b.s < 0)
        w.m = -w.m;
    return w;
}

Wide wideMul(const Wide& a, const Wide& b) { return wideNorm(a.m * b.m, a.e + b.e); }
Wide wideDiv(const Wide& a, const Wide& b) { return wideNorm(a.m / b.m, a.e - b.e); }
Wide wideAdd(const Wide& a, const Wide& b)
{
    if (isZeroM(a.m))
        return b;
    if (isZeroM(b.m))
        return a;
    if (a.e >= b.e) {
        const long d = a.e - b.e;
        return wideNorm(d > 200 ? a.m : a.m + ldexpM(b.m, static_cast<int>(-d)), a.e);
    }
    return wideAdd(b, a);
}
Wide wideSqrt(const Wide& a)
{
    if (!positiveM(a.m))
        return Wide();
    WideM m = a.m;
    long e = a.e;
    if (e % 2 != 0) {
        m = ldexpM(m, 1);
        e -= 1;
    }
    return wideNorm(sqrtM(m), e / 2);
}
double wideToDouble(const Wide& a)
{
    if (isZeroM(a.m))
        return 0.0;
    if (a.e > 1100)
        return positiveM(a.m) ? std::numeric_limits<double>::max() : -std::numeric_limits<double>::max();
    if (a.e < -1200)
        return 0.0;
    return toDoubleM(a.m, static_cast<int>(a.e));
}

bool sameDescription(const XPoint& X, const XPoint& Y);
int pieceAxis(const XPiece& P);

// Coordinate `axis` of r, minus the origin of the frame r was evaluated in: an interval that holds
// it (bad where the denominator is not known to be positive).
IV coordinateInterval(const RP<F1>& r, int axis)
{
    const IV n = ivAdd(ivOf(axis == 0 ? r.px : r.py), ivMul(ivOf(axis == 0 ? r.qx : r.qy), ivSqrt(ivOf(r.D))));
    const IV d = ivOf(r.den);
    IV v;
    v.bad = n.bad || d.bad || !(d.lo > Ld(0.0));
    if (v.bad)
        return v;
    v.lo = downL(n.lo / (n.lo >= Ld(0.0) ? d.hi : d.lo));
    v.hi = upL(n.hi / (n.hi >= Ld(0.0) ? d.lo : d.hi));
    v.bad = !std::isfinite(v.lo) || !std::isfinite(v.hi);
    return v;
}

// A point, and the circle of an arc, in long double relative to an origin, each coordinate (and
// the radius) within e.
struct LPoint {
    Ld x = Ld(0.0), y = Ld(0.0), e = Ld(0.0);
};
struct LCircle {
    Ld x = Ld(0.0), y = Ld(0.0), r = Ld(0.0), e = Ld(0.0);
};

LPoint localDouble(Point p, Point o)
{
    LPoint q;
    q.x = static_cast<Ld>(p.x) - o.x;
    q.y = static_cast<Ld>(p.y) - o.y;
    q.e = kLdEps * (std::fabs(q.x) + std::fabs(q.y));
    return q;
}

// The coordinates of X minus those of anchorOf(X), each as an interval that holds it, from one
// evaluation in stage 1 in the frame of that anchor. They depend on the description of X alone,
// so the thread keeps the last ones in a table by description: the passes of one operation ask for
// the same ends, meets and joints many times. Null where stage 1 does not give them.
struct PointIntervals {
    XPoint key;
    IV x, y;
    bool used = false, known = false;
};

KernelState::KernelState() = default;
KernelState::~KernelState() = default;

KernelState& kstate()
{
    return perThread<KernelState>();
}

// The place of X in the table.
std::size_t pointSlot(const XPoint& X)
{
    auto mix = [](std::uint64_t h, double v) {
        std::uint64_t b = 0;
        std::memcpy(&b, &v, sizeof b);
        return (h ^ b) * 0x9e3779b97f4a7c15ULL ^ (h >> 29);
    };
    std::uint64_t h = static_cast<std::uint64_t>(static_cast<int>(X.kind) * 8 + X.index + 1);
    h = mix(mix(h, X.c1.a.x), X.c1.a.y);
    h = mix(mix(h, X.c1.b.x), X.c1.b.y);
    if (X.kind == XPoint::Kind::Meet) {
        h = mix(mix(h, X.c2.a.x), X.c2.a.y);
        h = mix(mix(h, X.c2.b.x), X.c2.b.y);
    } else {
        h = mix(mix(h, X.p.x), X.p.y);
    }
    return static_cast<std::size_t>(h >> 32) % kPointSlots;
}

// Whether the point is a double or in the table: asking for it costs no evaluation.
bool pointKept(const KernelState& ks, const XPoint& X)
{
    if (X.kind == XPoint::Kind::Double)
        return true;
    if (!ks.points)
        return false;
    const PointIntervals& e = ks.points[pointSlot(X)];
    return e.used && sameDescription(e.key, X);
}

const PointIntervals* pointIntervals(KernelState& ks, const XPoint& X)
{
    const Point anc = anchorOf(X);
    if (ks.frame.disabled || !std::isfinite(anc.x) || !std::isfinite(anc.y))
        return nullptr;
    if (!ks.points)
        ks.points.reset(new PointIntervals[kPointSlots]);
    PointIntervals& e = ks.points[pointSlot(X)];
    if (e.used && sameDescription(e.key, X))
        return e.known ? &e : nullptr;
    if (!extendedPrecisionOn())
        return nullptr;
    e.used = false;
    e.key = X;
    FrameScope frame(ks.frame, &anc);
    RP<F1> r;
    e.known = pointRP(X, r) == 1;
    if (e.known) {
        e.x = coordinateInterval(r, 0);
        e.y = coordinateInterval(r, 1);
        e.known = !e.x.bad && !e.y.bad;
    }
    e.used = true;
    return e.known ? &e : nullptr;
}

bool localPoint(KernelState& ks, const XPoint& X, Point o, LPoint& q)
{
    if (X.kind == XPoint::Kind::Double) {
        q = localDouble(X.p, o);
        return true;
    }
    const PointIntervals* v = pointIntervals(ks, X);
    if (!v)
        return false;
    const LPoint a = localDouble(anchorOf(X), o);
    const Ld mx = Ld(0.5) * (v->x.lo + v->x.hi), my = Ld(0.5) * (v->y.lo + v->y.hi);
    q.x = a.x + mx;
    q.y = a.y + my;
    q.e = a.e + (v->x.hi - v->x.lo) + (v->y.hi - v->y.lo) +
          Ld(2.0) * kLdEps * (std::fabs(mx) + std::fabs(my) + std::fabs(q.x) + std::fabs(q.y)) + kLdTiny;
    return true;
}

// c = (a + b) / 2 + (1 - h^2) / (4 h) perp(b - a), r = |b - a| (1 + h^2) / (4 |h|), h the bulge:
// at most 8 roundings of terms of at most |a| + |b| + r.
LCircle localCircle(const XCurve& c, Point o)
{
    const LPoint a = localDouble(c.a, o), b = localDouble(c.b, o);
    const Ld dx = static_cast<Ld>(c.b.x) - c.a.x, dy = static_cast<Ld>(c.b.y) - c.a.y;
    const Ld h = c.bulge, q = (Ld(1.0) - h * h) / (Ld(4.0) * h);
    LCircle k;
    k.x = Ld(0.5) * (a.x + b.x) - q * dy;
    k.y = Ld(0.5) * (a.y + b.y) + q * dx;
    k.r = ldHypot(dx, dy) * (Ld(1.0) + h * h) / (Ld(4.0) * std::fabs(h));
    k.e = Ld(16.0) * kLdEps * (std::fabs(a.x) + std::fabs(a.y) + std::fabs(b.x) + std::fabs(b.y) + k.r);
    return k;
}

// The signs below are taken from such points where the value is farther from 0 than its error,
// else they are kUnk. They are tried before the stages, with all stages on only.

int clearSign(Ld v, Ld err)
{
    return v > err ? 1 : (v < -err ? -1 : kUnk);      // kUnk also where a value is not a number
}

// Coordinate `axis` of X where a double is exactly that by the description of X: a double point, or
// a point of a line along the other axis.
bool exactCoordinate(const XPoint& X, int axis, double& out)
{
    auto flat = [axis, &out](const XCurve& c) {
        if (c.kind != XCurve::Kind::Segment || c.bulge != 0.0 || (axis == 0 ? c.a.x != c.b.x : c.a.y != c.b.y))
            return false;
        out = axis == 0 ? c.a.x : c.a.y;
        return true;
    };
    if (X.kind == XPoint::Kind::Double) {
        out = axis == 0 ? X.p.x : X.p.y;
        return true;
    }
    if (X.kind == XPoint::Kind::Meet)
        return flat(X.c1) || flat(X.c2);
    return X.kind == XPoint::Kind::Foot && flat(X.c1);
}

// Coordinate `axis` of X minus that of Y where both are doubles by their descriptions, else kUnk.
int exactCoordinateSign(const XPoint& X, const XPoint& Y, int axis)
{
    double x = 0.0, y = 0.0;
    if (!exactCoordinate(X, axis, x) || !exactCoordinate(Y, axis, y))
        return kUnk;
    return x > y ? 1 : (x < y ? -1 : (x == y ? 0 : kUnk));
}

// The number of common points of two curves where it is clear: from the distance between two
// centres, or of a centre from a line, against the radii, and from the angle of two lines. A
// tangency, parallel lines and one curve given twice are kUnk.
int clearMeetCount(const XCurve& c1, const XCurve& c2)
{
    const Point o = curvesAnchor(c1, c2);
    if (!std::isfinite(o.x) || !std::isfinite(o.y))
        return kUnk;
    auto circleOf = [o](const XCurve& c) {
        if (c.kind == XCurve::Kind::Segment)
            return localCircle(c, o);
        const LPoint a = localDouble(c.a, o);
        LCircle k;
        k.x = a.x;
        k.y = a.y;
        k.r = std::ldexp(static_cast<Ld>(c.r.num) * c.eps, c.r.shift);
        k.e = Ld(4.0) * kLdEps * (std::fabs(a.x) + std::fabs(a.y) + k.r);
        return k;
    };
    if (c1.circle() && c2.circle()) {
        const LCircle a = circleOf(c1), b = circleOf(c2);
        if (!(a.r > kLdSquareSafe) || !(b.r > kLdSquareSafe))
            return kUnk;
        const Ld d = ldHypot(a.x - b.x, a.y - b.y);
        const Ld err = Ld(4.0) * (a.e + b.e) + Ld(8.0) * kLdEps * (d + a.r + b.r);
        const int outer = clearSign(d - (a.r + b.r), err), inner = clearSign(d - std::fabs(a.r - b.r), err);
        return outer == 1 || inner == -1 ? 0 : (outer == -1 && inner == 1 ? 2 : kUnk);
    }
    // The line g.X + k = 0 of a Segment or a Bisector (curveOf), k within e.
    struct Line {
        Ld gx, gy, n, k, e;
    };
    auto lineOf = [o](const XCurve& c) {
        const LPoint a = localDouble(c.a, o), b = localDouble(c.b, o);
        const Ld dx = static_cast<Ld>(c.b.x) - c.a.x, dy = static_cast<Ld>(c.b.y) - c.a.y;
        Line l;
        const Ld a1 = std::fabs(a.x) + std::fabs(a.y), b1 = std::fabs(b.x) + std::fabs(b.y);
        if (c.kind == XCurve::Kind::Segment) {
            l.gx = -dy;
            l.gy = dx;
            l.k = dy * a.x - dx * a.y;
            l.e = Ld(8.0) * kLdEps * (std::fabs(dx) + std::fabs(dy)) * a1;
        } else {
            l.gx = Ld(2.0) * dx;
            l.gy = Ld(2.0) * dy;
            const Ld unit = std::ldexp(static_cast<Ld>(c.eps) * c.eps, -96);
            const Ld ja = static_cast<Ld>(c.ja), jb = static_cast<Ld>(c.jb);
            l.k = (a.x * a.x + a.y * a.y) - (b.x * b.x + b.y * b.y) - (ja - jb) * unit;
            l.e = Ld(16.0) * kLdEps * (a1 * a1 + b1 * b1 + (std::fabs(ja) + std::fabs(jb)) * unit);
        }
        l.n = ldHypot(l.gx, l.gy);
        l.e += kLdTiny;
        return l;
    };
    const bool first = c1.circle();
    const Line l = lineOf(first ? c2 : c1);
    if (!(l.n > kLdSquareSafe))
        return kUnk;
    if (!first && !c2.circle()) {
        const Line m = lineOf(c2);
        if (!(m.n > kLdSquareSafe))
            return kUnk;
        return clearSign(std::fabs(l.gx * m.gy - l.gy * m.gx), Ld(16.0) * kLdEps * l.n * m.n) == 1 ? 1 : kUnk;
    }
    const LCircle c = circleOf(first ? c1 : c2);
    if (!(c.r > kLdSquareSafe))
        return kUnk;
    const Ld h = std::fabs(l.gx * c.x + l.gy * c.y + l.k) / l.n;
    const Ld err = Ld(4.0) * c.e + Ld(2.0) * l.e / l.n + Ld(16.0) * kLdEps * (std::fabs(c.x) + std::fabs(c.y) + c.r + h);
    const int s = clearSign(h - c.r, err);
    return s == 1 ? 0 : (s == -1 ? 2 : kUnk);
}

// Coordinate `axis` of X minus that of Y, two points on the piece P: directly, or where that is
// not clear on an arc by y inside one quarter (pieceAxisSign).
int clearAxisSign(KernelState& ks, const XPiece& P, const XPoint& X, const XPoint& Y, int axis)
{
    const int byDoubles = exactCoordinateSign(X, Y, axis);
    if (byDoubles != kUnk)
        return byDoubles;
    const Point o = anchorOf(X);
    LPoint a, b;
    if (!std::isfinite(o.x) || !std::isfinite(o.y) || !localPoint(ks, X, o, a) || !localPoint(ks, Y, o, b))
        return kUnk;
    const Ld err = Ld(2.0) * (a.e + b.e) + Ld(4.0) * kLdEps * (std::fabs(a.x) + std::fabs(a.y) + std::fabs(b.x) + std::fabs(b.y));
    const int plain = clearSign(axis == 0 ? a.x - b.x : a.y - b.y, err);
    if (plain != kUnk || axis != 0 || !P.curve.circle() || P.curve.kind != XCurve::Kind::Segment || P.half == 0)
        return plain;
    const LCircle c = localCircle(P.curve, o);
    const Ld e2 = err + Ld(2.0) * c.e;
    const int qX = clearSign(a.x - c.x, e2);
    if (qX == kUnk || clearSign(b.x - c.x, e2) != qX || clearSign(a.y - c.y, e2) != P.half ||
        clearSign(b.y - c.y, e2) != P.half)
        return kUnk;
    const int sy = clearSign(a.y - b.y, err);
    return sy == kUnk ? kUnk : P.half * (qX < 0 ? 1 : -1) * sy;
}

// Whether X, a point of the curve of P, lies on P (onPieceN).
int clearOnPiece(KernelState& ks, const XPiece& P, const XPoint& X)
{
    if (P.curve.circle() && P.half != 0) {
        const Point o = anchorOf(X);
        LPoint a;
        if (P.curve.kind != XCurve::Kind::Segment || !std::isfinite(o.x) || !std::isfinite(o.y) || !localPoint(ks, X, o, a))
            return kUnk;
        const LCircle c = localCircle(P.curve, o);
        const int sy = clearSign(a.y - c.y, Ld(2.0) * (a.e + c.e) + Ld(4.0) * kLdEps * (std::fabs(a.y) + std::fabs(c.y)));
        if (sy == kUnk)
            return kUnk;
        if (sy != P.half)
            return 0;
    }
    const int axis = pieceAxis(P);
    const int a = clearAxisSign(ks, P, X, P.s, axis);
    if (a == kUnk)
        return kUnk;
    const int b = clearAxisSign(ks, P, X, P.e, axis);
    return b == kUnk ? kUnk : (a * b <= 0 ? 1 : 0);
}

// |X - Y|^2 - r^2.
int clearDistanceSign(KernelState& ks, const XPoint& X, const XPoint& Y, XLen r, double eps)
{
    const Point o = anchorOf(X);
    const Ld R = std::ldexp(static_cast<Ld>(r.num) * eps, r.shift);
    LPoint a, b;
    if (!(R > kLdSquareSafe) || !std::isfinite(o.x) || !std::isfinite(o.y) || !localPoint(ks, X, o, a) || !localPoint(ks, Y, o, b))
        return kUnk;
    const Ld d = ldHypot(a.x - b.x, a.y - b.y);
    return clearSign(d - R, Ld(2.0) * (a.e + b.e) +
                                Ld(8.0) * kLdEps * (std::fabs(a.x) + std::fabs(a.y) + std::fabs(b.x) + std::fabs(b.y) + d + R));
}

// The answer of xAngleCompare.
int clearAngleOrder(KernelState& ks, Point v, const XPoint& b1, const XPoint& b2)
{
    LPoint a, b;
    if (!std::isfinite(v.x) || !std::isfinite(v.y) || !localPoint(ks, b1, v, a) || !localPoint(ks, b2, v, b))
        return kUnk;
    // The half of each ray: y > 0, or y = 0 and x > 0, is the first.
    auto halfOf = [v](const XPoint& X, const LPoint& p) {
        double y = 0.0;
        int sy = clearSign(p.y, p.e);
        if (sy == kUnk && exactCoordinate(X, 1, y))
            sy = y > v.y ? 1 : (y < v.y ? -1 : 0);
        if (sy == 0)
            sy = clearSign(p.x, p.e);
        return sy == kUnk ? kUnk : (sy > 0 ? 0 : 1);
    };
    const int h1 = halfOf(b1, a), h2 = halfOf(b2, b);
    if (h1 == kUnk || h2 == kUnk)
        return kUnk;
    if (h1 != h2)
        return h1 < h2 ? -1 : 1;
    const Ld na = std::fabs(a.x) + std::fabs(a.y), nb = std::fabs(b.x) + std::fabs(b.y);
    const int c = clearSign(a.x * b.y - a.y * b.x,
                            Ld(2.0) * (na * b.e + nb * a.e + a.e * b.e) + Ld(8.0) * kLdEps * na * nb + kLdTiny);
    return c == kUnk ? kUnk : -c;
}

} // namespace

void xRayOf(XKernel k, Point v, const XPoint& b, XRay& out)
{
    KernelState& ks = *static_cast<KernelState*>(k.state);
    out.ok = false;
    if (ks.stage != XStage::All || !extendedPrecisionOn() || !std::isfinite(v.x) || !std::isfinite(v.y))
        return;
    LPoint a;
    if (!localPoint(ks, b, v, a))
        return;
    // The half as clearAngleOrder takes it.
    double y = 0.0;
    int sy = clearSign(a.y, a.e);
    if (sy == kUnk && exactCoordinate(b, 1, y))
        sy = y > v.y ? 1 : (y < v.y ? -1 : 0);
    if (sy == 0)
        sy = clearSign(a.x, a.e);
    if (sy == kUnk)
        return;
    out.x = a.x;
    out.y = a.y;
    out.e = a.e;
    out.half = sy > 0 ? 0 : 1;
    out.ok = true;
}

int xAngleOrderOfRays(const XRay& a, const XRay& b)
{
    if (!a.ok || !b.ok)
        return kRayOrderUnknown;
    if (a.half != b.half)
        return a.half < b.half ? -1 : 1;
    const Ld na = std::fabs(a.x) + std::fabs(a.y), nb = std::fabs(b.x) + std::fabs(b.y);
    const int c = clearSign(a.x * b.y - a.y * b.x,
                            Ld(2.0) * (na * b.e + nb * a.e + a.e * b.e) + Ld(8.0) * kLdEps * na * nb + kLdTiny);
    return c == kUnk ? kRayOrderUnknown : -c;
}

namespace {

// The rounding of x = o + t for t in the interval v: Certain if every such x rounds to d (the
// interval lies strictly between the midpoints of d and its neighbours, and above the flush of
// xRound to 0), Near if d is an estimate within a few units in the last place, else None.
enum class RoundGuess { None, Near, Certain };

RoundGuess roundInterval(const IV& v, double o, double eps, double& d)
{
    if (v.bad)
        return RoundGuess::None;
    d = static_cast<double>(static_cast<Ld>(o) + Ld(0.5) * (v.lo + v.hi));
    if (!(std::fabs(d) < 0x1p1000) || !(std::fabs(d) > 0x1p-900) || !(std::fabs(d) > eps * 0x1p-599))
        return RoundGuess::None;
    const Ld dl = d;
    const Ld up = Ld(0.5) * (static_cast<Ld>(std::nextafter(d, std::numeric_limits<double>::infinity())) - dl);
    const Ld dn = Ld(0.5) * (dl - static_cast<Ld>(std::nextafter(d, -std::numeric_limits<double>::infinity())));
    // x - d = (o - d) + t: one rounding in the difference and one in each sum.
    const Ld rel = static_cast<Ld>(o) - dl;
    const Ld slack = Ld(4.0) * kLdEps * (std::fabs(rel) + std::fabs(v.lo) + std::fabs(v.hi)) + kLdTiny;
    if (rel + v.hi + slack < up && rel + v.lo - slack > -dn)
        return RoundGuess::Certain;
    return v.hi - v.lo <= Ld(16.0) * up ? RoundGuess::Near : RoundGuess::None;
}

// Coordinate `axis` of X from its exact values in a long mantissa, with no subtraction of
// values of like size: false where X has no such point.
bool wideCoordinate(const XPoint& X, int axis, Wide& out)
{
    RP<Ex> r;
    if (pointRP(X, r) != 1)
        return false;
    const Ex& p = axis == 0 ? r.px : r.py;
    const Ex& q = axis == 0 ? r.qx : r.qy;
    Wide num;
    if (sgn(q) == 0 || sgn(r.D) == 0 || sgn(p) == 0 || sgn(p) == sgn(q)) {
        num = wideAdd(wideOf(p.b), wideMul(wideOf(q.b), wideSqrt(wideOf(r.D.b))));
    } else {
        // (p^2 - q^2 D) / (p - q sqrt D): no cancellation.
        const Ex t = p * p - q * q * r.D;
        const Wide den = wideAdd(wideOf(p.b), wideMul(wideOf((-q).b), wideSqrt(wideOf(r.D.b))));
        num = wideDiv(wideOf(t.b), den);
    }
    out = wideDiv(num, wideOf(r.den.b));
    return true;
}

// An estimate of coordinate `axis` of X, within a few units in the last place of a double, by the
// exact values and a long mantissa.
double roundEstimate(const XPoint& X, int axis)
{
    Wide w;
    return wideCoordinate(X, axis, w) ? wideToDouble(w) : 0.0;
}

// The rounding of the coordinate w of wideCoordinate where its error bound decides it (a shortcut of
// X2): true and d the nearest double where the coordinate x is certainly strictly between the
// midpoints on either side of d. With a 64-bit significand (u = 2^-64, the x87 precision of
// shortcutsOn) w is within 12 u |x| of x, from any rounding direction within 24 u: wideOf takes the
// top three words of a Big, a truncation below 2^-64 relative (the top word is at least 1) and one
// rounding; a square root, product or quotient adds the errors of its operands and one rounding
// (the root half of its operand's); a sum of terms of one sign (no subtraction of like values:
// wideCoordinate) the larger error and one rounding, and a term dropped 200 binades below adds
// 2^-199. So 2 u for p, q, D, den and t, 2 u for sqrt D, 5 u for q sqrt D, 6 u for the sum, and
// 9 u or 12 u after the divisions. The test below allows e = 2^-59 |w| = 32 u |w|: w - e and
// w + e round by at most u |w| (the sums of adjacent doubles and the halving are exact in 64
// bits), so a computed w - e above lo puts w above lo + 31 u |w|, and x, within 24 u |w| (1 +
// 2^-58) of w, above lo; likewise below hi. |x| in [2^-900, 2^1000]: d, its neighbours and the
// midpoints are finite normal doubles and the scaling of w is exact.
bool wideRoundCertain(const Wide& w, double& d)
{
    if constexpr (kLdDigits != 64) {
        (void)w;
        (void)d;
        return false;
    } else {
        if (isZeroM(w.m) || w.e < -900 || w.e > 1000)
            return false;
        const Ld x = static_cast<Ld>(toLdM(w.m, static_cast<int>(w.e)));
        if (!std::isfinite(x))
            return false;
        d = static_cast<double>(x);
        const double dn = std::nextafter(d, -std::numeric_limits<double>::infinity());
        const double up = std::nextafter(d, std::numeric_limits<double>::infinity());
        const Ld lo = Ld(0.5) * (static_cast<Ld>(dn) + static_cast<Ld>(d));
        const Ld hi = Ld(0.5) * (static_cast<Ld>(d) + static_cast<Ld>(up));
        const Ld e = std::fabs(x) * ldPow2(-59);
        return d != 0.0 && x - e > lo && x + e < hi;
    }
}

// The sign of coordinate `axis` of X minus (lo + hi) / 2.
int midCompare(const XPoint& X, int axis, double lo, double hi)
{
    // In the frame of a point whose coordinate `axis` is lo (FilterFrame): the comparison is of
    // x - lo with (hi - lo) / 2, both of the size of an ulp, not of x.
    Point anc = anchorOf(X);
    (axis == 0 ? anc.x : anc.y) = lo;
    return KDECIDE_AT(XFamily::X2, anc, {
        RP<N> r;
        KTRY(ok, pointRP(X, r));
        (void)ok;
        const N& p = axis == 0 ? r.px : r.py;
        const N& q = axis == 0 ? r.qx : r.qy;
        return sgn1(scale2(p, 1) - r.den * (crd<N>(lo, axis) + crd<N>(hi, axis)), scale2(q, 1), r.D);
    });
}

// midCompare by the filters alone (filterK): kUnk where they do not decide.
int midFilter(const XPoint& X, int axis, double lo, double hi)
{
    // In the frame of a point whose coordinate `axis` is lo (FilterFrame): the comparison is of
    // x - lo with (hi - lo) / 2, both of the size of an ulp, not of x.
    Point anc = anchorOf(X);
    (axis == 0 ? anc.x : anc.y) = lo;
    return filterK(XFamily::X2, [&](auto* tag) -> int {
        using N = std::remove_pointer_t<decltype(tag)>;
        RP<N> r;
        KTRY(ok, pointRP(X, r));
        (void)ok;
        const N& p = axis == 0 ? r.px : r.py;
        const N& q = axis == 0 ? r.qx : r.qy;
        return sgn1(scale2(p, 1) - r.den * (crd<N>(lo, axis) + crd<N>(hi, axis)), scale2(q, 1), r.D);
    }, &anc);
}

double evenOf(double a, double b)
{
    if (a == 0.0 || b == 0.0)
        return 0.0;
    std::uint64_t ba = 0;
    std::memcpy(&ba, &a, sizeof ba);
    return (ba & 1u) == 0 ? a : b;
}

// The doubles in increasing order as integers (both zeros 0), and back (0 as +0.0).
std::int64_t orderedKey(double x)
{
    std::uint64_t b = 0;
    std::memcpy(&b, &x, sizeof b);
    const std::int64_t m = static_cast<std::int64_t>(b & 0x7fffffffffffffffULL);
    return (b >> 63) != 0 ? -m : m;
}

double fromOrderedKey(std::int64_t k)
{
    const std::uint64_t b = k < 0 ? (static_cast<std::uint64_t>(-k) | 0x8000000000000000ULL) : static_cast<std::uint64_t>(k);
    double x = 0.0;
    std::memcpy(&x, &b, sizeof x);
    return x;
}

} // namespace

// ---- The public functions.

XCurve XCurve::segment(Point a, Point b, double bulge)
{
    XCurve c;
    c.kind = Kind::Segment;
    c.a = a;
    c.b = b;
    c.bulge = bulge;
    return c;
}

XCurve XCurve::disc(Point centre, XLen radius, double eps)
{
    XCurve c;
    c.kind = Kind::Disc;
    c.a = centre;
    c.r = radius;
    c.eps = eps;
    return c;
}

XCurve XCurve::bisector(Point v, std::int64_t jv, Point u, std::int64_t ju, double eps)
{
    XCurve c;
    c.kind = Kind::Bisector;
    c.a = v;
    c.b = u;
    c.ja = jv;
    c.jb = ju;
    c.eps = eps;
    return c;
}

bool XCurve::circle() const
{
    return kind == Kind::Disc || (kind == Kind::Segment && bulge != 0.0);
}

XPoint XPoint::at(Point p)
{
    XPoint x;
    x.kind = Kind::Double;
    x.p = p;
    return x;
}

XPoint XPoint::meet(const XCurve& c1, const XCurve& c2, int index)
{
    XPoint x;
    x.kind = Kind::Meet;
    x.c1 = c1;
    x.c2 = c2;
    x.index = static_cast<std::int8_t>(index);
    return x;
}

XPoint XPoint::extreme(const XCurve& circle, int side)
{
    XPoint x;
    x.kind = Kind::Extreme;
    x.c1 = circle;
    x.index = static_cast<std::int8_t>(side < 0 ? -1 : 1);
    return x;
}

XPoint XPoint::foot(const XCurve& curve, Point p, int side)
{
    XPoint x;
    x.kind = Kind::Foot;
    x.c1 = curve;
    x.p = p;
    x.index = static_cast<std::int8_t>(side < 0 ? -1 : 1);
    return x;
}

XPrim XPrim::spoke(Point v, const XPoint& b)
{
    XPrim p;
    p.kind = Kind::Spoke;
    p.v = v;
    p.b = b;
    return p;
}

XPrim XPrim::part(const XPiece& piece)
{
    XPrim p;
    p.kind = Kind::Part;
    p.piece = piece;
    return p;
}

XPrim XPrim::arcOf(const XCurve& segmentCurve)
{
    XPrim p;
    p.kind = Kind::Arc;
    p.arc = segmentCurve;
    return p;
}

int xCurvesMeet(const XCurve& c1, const XCurve& c2, XPoint out[2])
{
    // Two lines whose directions are certainly not parallel meet in one point. The differences
    // and products carry at most four roundings each (relative 2^-53), so the computed
    // determinant is within 8 u (|l| + |r|) of cross(b1 - a1, b2 - a2) (no underflow: the sum
    // above 2^-900).
    if (c1.kind == XCurve::Kind::Segment && c2.kind == XCurve::Kind::Segment && c1.bulge == 0.0 && c2.bulge == 0.0) {
        const double l = (c1.b.x - c1.a.x) * (c2.b.y - c2.a.y), r = (c1.b.y - c1.a.y) * (c2.b.x - c2.a.x);
        const double det = l - r, sum = std::fabs(l) + std::fabs(r);
        if (std::isfinite(det) && std::isfinite(sum) && sum >= 0x1p-900 && std::fabs(det) > 8.0 * 0x1p-53 * sum) {
            if (!kernelShortcut(XFamily::X1))
                return 0;
            out[0] = XPoint::meet(c1, c2, 0);
            return 1;
        }
    }
    KernelState& ks = kstate();
    if (shortcutsOn(ks)) {
        const int q = clearMeetCount(c1, c2);
        if (q != kUnk) {
            if (!kernelShortcutIn(ks, XFamily::X1))
                return 0;
            for (int i = 0; i < q; ++i)
                out[i] = XPoint::meet(c1, c2, i);
            return q;
        }
    }
    const Point anc = curvesAnchor(c1, c2);
    const bool second = meetOnSecond(c1, c2);
    const int n = KDECIDE_AT(XFamily::X1, anc, { return meetCount(curveOf<N>(c1), curveOf<N>(c2), second); });
    for (int i = 0; i < n && i < 2; ++i)
        out[i] = XPoint::meet(c1, c2, i);
    return n == kInvalid ? 0 : n;
}

// Whether meet k of the n common points X of the Segment curves c1 and c2 is a common stored end u of both (a double
// point). Both curves pass through their stored ends, so a common end is one of their common points: with one common
// point and one common end, that is the end; with two, meet k is the common end that the interval of the other meet
// (stage 1) shows to differ from it. False where that is not shown.
bool xMeetIsEnd(const XCurve& c1, const XCurve& c2, const XPoint X[2], int n, int k, Point& u)
{
    if (c1.kind != XCurve::Kind::Segment || c2.kind != XCurve::Kind::Segment || n < 1 || n > 2 || k < 0 || k >= n)
        return false;
    Point common[2];
    int   m = 0;
    for (const Point a : {c1.a, c1.b})
        for (const Point b : {c2.a, c2.b})
            if (same(a, b) && (m == 0 || !same(common[0], a)) && m < 2)
                common[m++] = a;
    if (m == 0)
        return false;
    if (n == 1) {
        if (m != 1)
            return false;
        u = common[0];
        return true;
    }
    KernelState& ks = kstate();
    if (ks.stage != XStage::All)
        return false;
    const XPoint& other = X[1 - k];
    const PointIntervals* v = pointIntervals(ks, other);
    if (!v)
        return false;
    const Point o = anchorOf(other);
    if (!std::isfinite(o.x) || !std::isfinite(o.y))
        return false;
    int found = -1;
    for (int j = 0; j < m; ++j) {
        const LPoint q = localDouble(common[j], o);
        const bool apart = q.x + q.e < v->x.lo || q.x - q.e > v->x.hi || q.y + q.e < v->y.lo || q.y - q.e > v->y.hi;
        if (!apart)
            continue;
        if (m == 1 || found >= 0)
            found = m == 1 ? j : -2;           // with two common ends, exactly one may be shown apart from the other meet
        else
            found = j;
    }
    if (found < 0)
        return false;
    u = common[found];
    return true;
}

bool xOnPiece(const XPiece& piece, const XPoint& X)
{
    KernelState& ks = kstate();
    // An end of the piece, by its description, is on it: the piece is closed.
    if (ks.stage == XStage::All && (sameDescription(X, piece.s) || sameDescription(X, piece.e)))
        return kernelShortcutIn(ks, XFamily::X7);
    if (shortcutsOn(ks)) {
        const int q = clearOnPiece(ks, piece, X);
        if (q != kUnk)
            return kernelShortcutIn(ks, XFamily::X7) && q == 1;
    }
    const Point anc = anchorOf(X);
    const bool onCurve = onCurveByDescription(X, piece.curve);
    const int sideX = extremeSideOf(X, piece.curve);
    return KDECIDE_AT(XFamily::X7, anc, {
               RP<N> r;
               KTRY(ok, pointRP(X, r));
               (void)ok;
               return onPieceN(piece, curveOf<N>(piece.curve), r, onCurve, sideX);
           }) == 1;
}

namespace {

// xRound by the stages, from the estimate `near` where there is one.
double roundByStages(const XPoint& X, int axis, double eps, const double* near)
{
    // |coordinate| < eps 2^-600: +0.0. In the frame of the filters: the
    // filters see x - o, o the frame's origin, and o is added back as an input (it is a double),
    // so the sign is of x itself, with the error of x - o (of the size of the local geometry)
    // rather than of a point computed from coordinates of the size of x. The exact stage has
    // no frame (o = 0): the expression is the one it had.
    const Point anc = anchorOf(X);
    const int flush = KDECIDE_AT(XFamily::X2, anc, {
        RP<N> r;
        KTRY(ok, pointRP(X, r));
        (void)ok;
        const N& q = axis == 0 ? r.qx : r.qy;
        const double o = frameOrigin(axis);
        const N p = o == 0.0 ? (axis == 0 ? r.px : r.py) : (axis == 0 ? r.px : r.py) + r.den * inp<N>(o);
        const N t = scale2(inp<N>(eps), -600) * r.den;
        KSIGN1(hi, p - t, q, r.D);
        if (hi >= 0)
            return 0;
        KSIGN1(lo, p + t, q, r.D);
        return lo > 0 ? 1 : 0;
    });
    if (flush == 1)
        return 0.0;
    if (flush == kInvalid)
        return std::numeric_limits<double>::quiet_NaN();   // no such point, or a non-finite input
    const double big = std::numeric_limits<double>::max();
    double d = 0.0;
    KernelState& ks = kstate();
    // With an estimate from the intervals, the midpoints next to it are compared by the filters
    // first; where they do not decide, the long-mantissa value is tried once (below), and only then
    // the exact stage.
    bool wideTried = false;
    double wideD = 0.0;
    bool wideCertain = false;
    auto mid = [&](double lo, double hi) -> int {
        if (near && kLdDigits == 64 && shortcutsOn(ks)) {
            const int f = midFilter(X, axis, lo, hi);
            if (f != kUnk)
                return f;
            if (!wideTried) {
                wideTried = true;
                Wide w;
                if (wideCoordinate(X, axis, w) && wideRoundCertain(w, wideD)) {
                    wideCertain = true;
                    return 0;   // unused: the caller returns wideD
                }
            }
        }
        return midCompare(X, axis, lo, hi);
    };
    if (near) {
        d = *near;
    } else if (shortcutsOn(ks) && kLdDigits == 64) {
        // No estimate from the intervals: the long-mantissa value, and where its error bound
        // decides the rounding no midpoint need be compared.
        Wide w;
        const bool have = wideCoordinate(X, axis, w);
        if (have && wideRoundCertain(w, d))
            return kernelShortcutIn(ks, XFamily::X2) ? d : std::numeric_limits<double>::quiet_NaN();
        d = have ? wideToDouble(w) : 0.0;
    } else {
        d = roundEstimate(X, axis);
    }
    if (!std::isfinite(d) || std::fabs(d) >= 0x1p1023) {
        // Near or beyond the top of the doubles. IEEE 754 round to nearest: a magnitude of at
        // least DBL_MAX + 2^970 (the midpoint between DBL_MAX and 2^1024, a tie that goes to
        // the even 2^1024) rounds to infinity; below it the nearest double is finite.
        const int over = KDECIDE(XFamily::X2, {
            RP<N> r;
            KTRY(ok, pointRP(X, r));
            (void)ok;
            const N& p = axis == 0 ? r.px : r.py;
            const N& q = axis == 0 ? r.qx : r.qy;
            // The two doubles of the threshold are taken as inputs, as midCompare takes its two.
            const N t = (inp<N>(big) + inp<N>(0x1p970)) * r.den;
            KSIGN1(hi, p - t, q, r.D);
            if (hi >= 0)
                return 1;
            KSIGN1(lo, p + t, q, r.D);
            return lo <= 0 ? -1 : 0;
        });
        if (over == kInvalid)
            return std::numeric_limits<double>::quiet_NaN();
        if (over != 0)
            return over * std::numeric_limits<double>::infinity();
        // Finite: start from the estimate, clamped to the doubles.
        if (std::isnan(d))
            d = 0.0;
        d = std::max(-big, std::min(big, d));
    }
    auto certainResult = [&]() {
        return kernelShortcutIn(ks, XFamily::X2) ? wideD : std::numeric_limits<double>::quiet_NaN();
    };
    for (int guard = 0; guard < 64; ++guard) {
        const double up = std::nextafter(d, std::numeric_limits<double>::infinity());
        if (std::isfinite(up)) {
            const int s = mid(d, up);
            if (wideCertain)
                return certainResult();
            if (s > 0) {
                d = up;
                continue;
            }
            if (s == 0)
                return evenOf(d, up);
        }
        const double dn = std::nextafter(d, -std::numeric_limits<double>::infinity());
        if (std::isfinite(dn)) {
            const int s = mid(dn, d);
            if (wideCertain)
                return certainResult();
            if (s < 0) {
                d = dn;
                continue;
            }
            if (s == 0)
                return evenOf(dn, d);
        }
        return d == 0.0 ? 0.0 : d;
    }
    // The estimate was far off (it never is by the bound of roundEstimate, but the answer must
    // not depend on that): bisect over the ordered doubles. -big < x < big here.
    if (midCompare(X, axis, -big, -big) <= 0)
        return -big;
    if (midCompare(X, axis, big, big) >= 0)
        return big;
    // The keys span nearly 2^64: their difference is taken in unsigned arithmetic (hi - lo in
    // std::int64_t would overflow). It is below 2^64, and half of it is
    // below 2^63, so m is between lo and hi.
    std::int64_t lo = orderedKey(-big), hi = orderedKey(big);   // value(lo) < x < value(hi)
    auto gap = [](std::int64_t a, std::int64_t b) { return static_cast<std::uint64_t>(b) - static_cast<std::uint64_t>(a); };
    while (gap(lo, hi) > 1u) {
        const std::int64_t m = lo + static_cast<std::int64_t>(gap(lo, hi) / 2u);
        const int s = midCompare(X, axis, fromOrderedKey(m), fromOrderedKey(m));
        if (s == 0)
            return fromOrderedKey(m);
        if (s > 0)
            lo = m;
        else
            hi = m;
    }
    const double a = fromOrderedKey(lo), b = fromOrderedKey(hi);
    const int s = midCompare(X, axis, a, b);
    return s < 0 ? a : (s > 0 ? b : evenOf(a, b));
}

// The roundings of the coordinates axis0 .. axis1 of X. The point is evaluated once in stage 1, in
// the frame of its anchor; a coordinate whose interval lies between two midpoints is decided
// (a shortcut of X2), any other goes through the stages, from the estimate where it is near.
void roundCoordinates(const XPoint& X, int axis0, int axis1, double eps, double out[2])
{
    KernelState& ks = kstate();
    const Point anc = anchorOf(X);
    const bool on = shortcutsOn(ks);
    const PointIntervals* v = std::isfinite(eps) && (on || ks.stage != XStage::All) ? pointIntervals(ks, X) : nullptr;
    for (int axis = axis0; axis <= axis1; ++axis) {
        double d = 0.0;
        RoundGuess g = RoundGuess::None;
        if (v)
            g = axis == 0 ? roundInterval(v->x, anc.x, eps, d) : roundInterval(v->y, anc.y, eps, d);
        if (g == RoundGuess::Certain && on)
            out[axis] = kernelShortcutIn(ks, XFamily::X2) ? d : std::numeric_limits<double>::quiet_NaN();
        else
            out[axis] = roundByStages(X, axis, eps, g != RoundGuess::None ? &d : nullptr);
    }
}

} // namespace

double xRound(const XPoint& X, int axis, double eps)
{
    double out[2] = {0.0, 0.0};
    roundCoordinates(X, axis, axis, eps, out);
    return out[axis];
}

Point xRoundPoint(const XPoint& X, double eps)
{
    double out[2] = {0.0, 0.0};
    roundCoordinates(X, 0, 1, eps, out);
    return Point{out[0], out[1]};
}

namespace {

// The sign of |p - q|^2 - r^2 for two double points and r = num 2^shift eps, decided in long
// double where that is certain, else 2 (undecided). With u = 2^-p
// the unit roundoff of long double: a difference of two doubles is one rounding, so d^2 is within
// 4u (1 + 4u) of itself; r is at most one rounding (num eps is exact on x87, |num| < 2^11) and r^2
// within 3u (1 + 3u); the products by 1 -+ margin one more: a relative margin of 2^13 (2u) =
// 2^(14 - p) (2^-50 on x87, 2^-39 for a 53-bit long double) holds them all. Where r^2 is under
// 2^2p times the smallest normal number (only for a 53-bit long double and eps under about
// 2^-480) the underflow errors are not relative: undecided. Equal points give -1 for r > 0
// without arithmetic.
int quickDistanceSign(Point p, Point q, std::int32_t num, std::int32_t shift, double eps)
{
    if (!(eps > 0.0) || num <= 0 || num >= 2048 || !std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(q.x) ||
        !std::isfinite(q.y))
        return 2;
    if (same(p, q))
        return -1;
    if (!extendedPrecisionOn()) {        // counted, as in shortcutsOn
        ++kstate().lowPrecision;
        return 2;
    }
    const Ld dx = static_cast<Ld>(p.x) - q.x, dy = static_cast<Ld>(p.y) - q.y;
    const Ld d2 = dx * dx + dy * dy;
    const Ld r = std::ldexp(static_cast<Ld>(num) * eps, shift);
    const Ld r2 = r * r;
    if (!(r2 >= kLdSquareSafe * kLdSquareSafe) || !(r2 < std::numeric_limits<Ld>::infinity()))
        return 2;
    const Ld margin = Ld(0x1p13) * kLdEps;
    if (d2 < r2 * (Ld(1.0) - margin))
        return -1;
    if (d2 > r2 * (Ld(1.0) + margin))
        return 1;
    return 2;
}

// The sign of cross(b - a, c - a) for double points where the filter of Shewchuk's orient2d
// (error bound (3 + 16 u) u (|l| + |r|), u = 2^-53, no underflow: the sum above 2^-900, no
// overflow in the domain) certifies it; else 2.
int quickOrient(Point a, Point b, Point c)
{
    const double l = (b.x - a.x) * (c.y - a.y), r = (b.y - a.y) * (c.x - a.x);
    const double det = l - r, sum = std::fabs(l) + std::fabs(r);
    if (!std::isfinite(det) || !std::isfinite(sum))
        return 2;
    if (sum == 0.0) {
        // Both products are exactly 0 when a factor of each is (a difference of doubles is 0
        // only for equal doubles, and a product of nonzero normal doubles here is not 0 unless
        // it underflows, which the bound below excludes): then det is exactly 0 only if one
        // factor of each product is exactly 0.
        const bool lz = b.x == a.x || c.y == a.y, rz = b.y == a.y || c.x == a.x;
        return lz && rz ? 0 : 2;
    }
    if (sum < 0x1p-900)
        return 2;
    const double bound = (3.0 + 16.0 * 0x1p-53) * 0x1p-53 * sum;
    if (det > bound)
        return 1;
    if (-det > bound)
        return -1;
    return 2;
}

} // namespace

int xWeldCompare(Point p, Point v, double eps)
{
    const int q = quickDistanceSign(p, v, 1, -1, eps);
    if (q != 2)
        return kernelShortcut(XFamily::X3) ? q : kInvalid;
    return KDECIDE_AT(XFamily::X3, v, {
        const N dx = crd<N>(p.x, 0) - crd<N>(v.x, 0), dy = crd<N>(p.y, 1) - crd<N>(v.y, 1);
        const N e = inp<N>(eps);
        return sgn(dx * dx + dy * dy - scale2(e * e, -2));
    });
}

int xConditionSign(const XCurve& curve, const XPoint& X)
{
    const XFamily f = curve.kind == XCurve::Kind::Bisector ? XFamily::X4
                    : curve.kind == XCurve::Kind::Disc   ? XFamily::X5
                                                         : XFamily::X11;
    // The curve of a Segment passes through its own ends exactly (E(a) = E(b) = 0 by its
    // construction, curveOf): no evaluation.
    if (curve.kind == XCurve::Kind::Segment && X.kind == XPoint::Kind::Double && !same(curve.a, curve.b) &&
        (same(X.p, curve.a) || same(X.p, curve.b)) && std::isfinite(curve.bulge)) {
        kernelShortcut(f);               // an injected error answers 0, as the stages' kInvalid does
        return 0;
    }
    // A line and a double point: E(p) = cross(b - a, p - a) (curveOf), the orientation.
    if (curve.kind == XCurve::Kind::Segment && curve.bulge == 0.0 && X.kind == XPoint::Kind::Double &&
        !same(curve.a, curve.b)) {
        const int q = quickOrient(curve.a, curve.b, X.p);
        if (q != 2)
            return kernelShortcut(f) ? q : 0;
    }
    if (curve.kind == XCurve::Kind::Disc) {
        KernelState& ks = kstate();
        const int q = shortcutsOn(ks) ? clearDistanceSign(ks, X, XPoint::at(curve.a), curve.r, curve.eps) : kUnk;
        if (q != kUnk)
            return kernelShortcutIn(ks, f) ? q : 0;
    }
    const Point anc = anchorOf(X);
    const int r = KDECIDE_AT(f, anc, {
        RP<N> p;
        KTRY(ok, pointRP(X, p));
        (void)ok;
        return curveSign(curveOf<N>(curve), p);
    });
    return r == kInvalid ? 0 : r;
}

int xDistanceCompare(XKernel k, const XPoint& X, const XPoint& Y, XLen r, double eps)
{
    if (k.state && X.kind == XPoint::Kind::Double && Y.kind == XPoint::Kind::Double) {
        const int q = quickDistanceSign(X.p, Y.p, r.num, r.shift, eps);
        if (q != 2)
            return kernelShortcutIn(*static_cast<KernelState*>(k.state), XFamily::X5) ? q : 0;
    }
    return xDistanceCompare(X, Y, r, eps);
}

int xDistanceCompare(const XPoint& X, const XPoint& Y, XLen r, double eps)
{
    if (X.kind == XPoint::Kind::Double && Y.kind == XPoint::Kind::Double) {
        const int q = quickDistanceSign(X.p, Y.p, r.num, r.shift, eps);
        if (q != 2)
            return kernelShortcut(XFamily::X5) ? q : 0;
    } else {
        KernelState& ks = kstate();
        const int q = shortcutsOn(ks) ? clearDistanceSign(ks, X, Y, r, eps) : kUnk;
        if (q != kUnk)
            return kernelShortcutIn(ks, XFamily::X5) ? q : 0;
    }
    const Point anc = anchorOf(X);
    const int s = KDECIDE_AT(XFamily::X5, anc, {
        RP<N> a, b;
        KTRY(oka, pointRP(X, a));
        KTRY(okb, pointRP(Y, b));
        (void)oka;
        (void)okb;
        return distCompare(a, b, lenOf<N>(r, eps));
    });
    return s == kInvalid ? 0 : s;
}

int xPieceMeets(const XPiece& piece, const XCurve& cond, XPoint out[2])
{
    const Point anc = curvesAnchor(piece.curve, cond);
    const bool second = meetOnSecond(piece.curve, cond);
    KernelState& ks = kstate();
    const bool all = shortcutsOn(ks);
    const int q = all ? clearMeetCount(piece.curve, cond) : kUnk;
    const int n = q != kUnk ? (kernelShortcutIn(ks, XFamily::X6) ? q : kInvalid)
                            : KDECIDE_AT(XFamily::X6, anc, { return meetCount(curveOf<N>(piece.curve), curveOf<N>(cond), second); });
    if (n == -1)
        return -1;
    int m = 0;
    for (int i = 0; i < n && i < 2; ++i) {
        const XPoint X = XPoint::meet(piece.curve, cond, i);
        const int known = all ? clearOnPiece(ks, piece, X) : kUnk;
        if (known != kUnk) {
            if (kernelShortcutIn(ks, XFamily::X6) && known == 1)
                out[m++] = X;
            continue;
        }
        const int on = KDECIDE_AT(XFamily::X6, anc, {
            RP<N> r;
            KTRY(ok, pointRP(X, r));
            (void)ok;
            return onPieceN(piece, curveOf<N>(piece.curve), r, true);   // X is a meet of the curve
        });
        if (on == 1)
            out[m++] = X;
    }
    return m;
}

namespace {

// The same description of a curve or a point, field by field: two equal
// descriptions name one curve or one point, whatever the arithmetic would make of them.
bool sameDescription(const XCurve& c, const XCurve& d)
{
    return c.kind == d.kind && same(c.a, d.a) && same(c.b, d.b) && c.bulge == d.bulge && c.eps == d.eps &&
           c.ja == d.ja && c.jb == d.jb && c.r.num == d.r.num && c.r.shift == d.r.shift;
}

bool sameDescription(const XPoint& X, const XPoint& Y)
{
    if (X.kind != Y.kind)
        return false;
    switch (X.kind) {
    case XPoint::Kind::Double:
        return same(X.p, Y.p);
    case XPoint::Kind::Meet:
        return X.index == Y.index && sameDescription(X.c1, Y.c1) && sameDescription(X.c2, Y.c2);
    case XPoint::Kind::Extreme:
        return X.index == Y.index && sameDescription(X.c1, Y.c1);
    case XPoint::Kind::Foot:
        return X.index == Y.index && same(X.p, Y.p) && sameDescription(X.c1, Y.c1);
    }
    return false;
}

// Two meets of one curve c with the power bisector of v and u, one given as Bisector(v, u) and
// the other as Bisector(u, v): the second curve is the first negated (E = pi_v - pi_u against
// pi_u - pi_v: G, K negated, W = 0), so its points are the same. Two lines meet once (index 0;
// the formula of meetRP negates det, px and py together, the same point). A circle c meets the
// line in the order along the line's direction (gy, -gx) (lineCircle): negating g leaves the
// discriminant and the base point (px, py) as they are and negates (qx, qy), so root i of one is
// root 1 - i of the other. Indices {0, 1} name one point; {0, 0} names one point only at a
// tangency, which this does not decide (X7 does). It does not show that the points exist: the
// caller (xComparePosition) still constructs both, which the stages decide without the
// comparison of two equal points that only the exact stage can make.
bool mirroredBisectorMeet(const XPoint& X, const XPoint& Y)
{
    if (X.kind != XPoint::Kind::Meet || Y.kind != XPoint::Kind::Meet || X.c2.kind != XCurve::Kind::Bisector ||
        Y.c2.kind != XCurve::Kind::Bisector)
        return false;
    const XCurve& b = X.c2;
    const XCurve& d = Y.c2;
    if (!same(b.a, d.b) || !same(b.b, d.a) || b.ja != d.jb || b.jb != d.ja || b.eps != d.eps || !sameDescription(X.c1, Y.c1))
        return false;
    if (X.c1.circle())
        return X.index + Y.index == 1;
    return X.c1.kind == XCurve::Kind::Segment && X.index == 0 && Y.index == 0;
}

} // namespace

void setKernelIdentityShortcutsForTest(bool enabled) { t_identityShortcutsOn = enabled; }

namespace {

// The sign of the coordinate `axis` of X minus that of Y, for X and Y on the piece P whose curve
// is c. Near the leftmost or rightmost point of a circle the x coordinate
// changes with the square of the distance along it, and the filters of stages 0 and 1 rarely
// decide x against x there; y changes linearly. On an arc piece (one closed half of its circle)
// and inside one quarter (both points strictly left of the centre, or both strictly right), x
// and y are both strictly monotone along the arc: on the upper half (half = +1) y grows with x
// left of the centre and falls with it right of it, on the lower half the other way round. So
// sign(x_X - x_Y) = half * (left ? +1 : -1) * sign(y_X - y_Y) there, an identity: where the
// x comparison is not decided, the quarter test and the y comparison are tried. Each is a
// decision of the same stage, so an answer is the exact sign whichever of them gives it.
template <class N> int pieceAxisSign(const XPiece& P, const RP<N>& X, const RP<N>& Y, int axis)
{
    const int plain = coordCompare(X, Y, axis);
    if (plain != kUnk || axis != 0 || !P.curve.circle() || P.half == 0)
        return plain;
    // x - cx = (2 W x + Gx) / (2 W), W > 0 for a circle.
    const CurveN<N> c = curveOf<N>(P.curve);
    const N tw = scale2(c.W, 1);
    const int qX = sgn1(tw * X.px + c.Gx * X.den, tw * X.qx, X.D);
    if (qX == kUnk || qX == 0)
        return kUnk;
    const int qY = sgn1(tw * Y.px + c.Gx * Y.den, tw * Y.qx, Y.D);
    if (qY != qX)
        return kUnk;
    // Both on the half of the piece (X7 takes points of the curve, which may lie on the other
    // half; there the order of x is not that of y).
    const int hX = sgn1(tw * X.py + c.Gy * X.den, tw * X.qy, X.D);
    if (hX != P.half)
        return kUnk;
    const int hY = sgn1(tw * Y.py + c.Gy * Y.den, tw * Y.qy, Y.D);
    if (hY != P.half)
        return kUnk;
    const int sy = coordCompare(X, Y, 1);
    if (sy == kUnk)
        return kUnk;
    return P.half * (qX < 0 ? 1 : -1) * sy;
}

} // namespace

int xComparePosition(const XPiece& piece, const XPoint& A, const XPoint& B)
{
    return xComparePosition(piece, A, B, 0);
}

int xEndFromCentre(const XCurve& c, int end, int axis)
{
    // With h the bulge, d = b - a: 4 h (a - c) = -(2 h d + (1 - h^2) perp(d)) and
    // 4 h (b - c) = 2 h d - (1 - h^2) perp(d) (curveOf), perp(d) = (-dy, dx).
    const int r = KDECIDE_AT(XFamily::X7, c.a, {
        const N dx = crd<N>(c.b.x, 0) - crd<N>(c.a.x, 0), dy = crd<N>(c.b.y, 1) - crd<N>(c.a.y, 1);
        const N h = inp<N>(c.bulge);
        const N w = cst<N>(1.0) - h * h;
        const N along = scale2(h * (axis == 0 ? dx : dy), 1);
        const N across = axis == 0 ? -(w * dy) : w * dx;
        return sgn(end == 0 ? -(along + across) : along - across);
    });
    return r == kInvalid ? 0 : (c.bulge > 0.0 ? r : -r);
}

int xPieceDirection(const XPiece& piece)
{
    int sideS = extremeSideOf(piece.s, piece.curve), sideE = extremeSideOf(piece.e, piece.curve);
    if (sideS != 0 && sideE == 0 && !onCurveByDescription(piece.e, piece.curve))
        sideS = 0;
    if (sideE != 0 && sideS == 0 && !onCurveByDescription(piece.s, piece.curve))
        sideE = 0;
    KernelState& ks = kstate();
    if (shortcutsOn(ks)) {
        const int q = clearAxisSign(ks, piece, piece.e, piece.s, pieceAxis(piece));
        if (q != kUnk)
            return kernelShortcutIn(ks, XFamily::X7) ? q : 0;
    }
    const Point anc = anchorOf(piece.s);
    const int r = KDECIDE_AT(XFamily::X7, anc, {
        RP<N> s, e;
        KTRY(o1, pointRP(piece.s, s));
        KTRY(o2, pointRP(piece.e, e));
        (void)o1;
        (void)o2;
        if (sideS != 0 && sideE != 0)
            return sideE < sideS ? -1 : (sideE > sideS ? 1 : 0);   // two extremes of the circle
        if (sideS != 0) {
            const int t = extremeAxisSign(curveOf<N>(piece.curve), e, sideS);
            return t == kUnk ? kUnk : t;
        }
        if (sideE != 0) {
            const int t = extremeAxisSign(curveOf<N>(piece.curve), s, sideE);
            return t == kUnk ? kUnk : -t;
        }
        return pieceAxisSign(piece, e, s, pieceAxis(piece));
    });
    return r == kInvalid ? 0 : r;
}

int xComparePosition(const XPiece& piece, const XPoint& A, const XPoint& B, int dir)
{
    // One point given twice (the start or end of a piece against itself, in the checks of the
    // cell walk): equal, without arithmetic. Counted as a shortcut of X7;
    // an injected error answers 0 as the stages' kInvalid does.
    if (sameDescription(A, B) && std::isfinite(A.p.x) && std::isfinite(A.p.y)) {
        kernelShortcut(XFamily::X7);
        return 0;
    }
    KernelState& ks = kstate();
    if (shortcutsOn(ks)) {
        const int axis = pieceAxis(piece);
        const int c = clearAxisSign(ks, piece, A, B, axis);
        const int d = c == kUnk || dir != 0 ? dir : clearAxisSign(ks, piece, piece.e, piece.s, axis);
        if (c != kUnk && d != kUnk)
            return !kernelShortcutIn(ks, XFamily::X7) ? 0 : (d < 0 ? -c : c);
    }
    // One meet given through the bisector of v and u and through that of u and v (the end of a
    // run of v and the start of the next run, of u, in the walk's check): equal, as above.
    // The points must exist: a meet that is not there is a kernel error, as in the comparison.
    const Point anc = anchorOf(A);
    if (t_identityShortcutsOn && mirroredBisectorMeet(A, B)) {
        const int r = KDECIDE_AT(XFamily::X7, anc, {
            RP<N> a, b;
            KTRY(o1, pointRP(A, a));
            KTRY(o2, pointRP(B, b));
            (void)o1;
            (void)o2;
            return 0;
        });
        return r == kInvalid ? 0 : r;
    }
    // An extreme of the piece's own circle against a point of that circle (both by their
    // descriptions): the order of x by extremeAxisSign. The same sign, so the same answer.
    auto sides = [&piece](const XPoint& X, const XPoint& Y, int& sx, int& sy) {
        sx = extremeSideOf(X, piece.curve);
        sy = extremeSideOf(Y, piece.curve);
        if (sx != 0 && sy == 0 && !onCurveByDescription(Y, piece.curve))
            sx = 0;
        if (sy != 0 && sx == 0 && !onCurveByDescription(X, piece.curve))
            sy = 0;
    };
    int sideS = 0, sideE = 0, sideA = 0, sideB = 0;
    if (dir == 0)
        sides(piece.e, piece.s, sideE, sideS);
    sides(A, B, sideA, sideB);
    const int r = KDECIDE_AT(XFamily::X7, anc, {
        const int axis = pieceAxis(piece);
        // sign(x_X - x_Y) on the piece, by an extreme where one is (pieceAxisSign else).
        auto axisSign = [&](const RP<N>& X, const RP<N>& Y, int sX, int sY) {
            if (sX != 0 && sY != 0)
                return sX < sY ? -1 : (sX > sY ? 1 : 0);   // two extremes of the circle
            if (sY != 0)
                return extremeAxisSign(curveOf<N>(piece.curve), X, sY);
            if (sX != 0) {
                const int t = extremeAxisSign(curveOf<N>(piece.curve), Y, sX);
                return t == kUnk ? kUnk : -t;
            }
            return pieceAxisSign(piece, X, Y, axis);
        };
        int d = dir;
        if (d == 0) {
            RP<N> s, e;
            KTRY(o1, pointRP(piece.s, s));
            KTRY(o2, pointRP(piece.e, e));
            (void)o1;
            (void)o2;
            d = axisSign(e, s, sideE, sideS);
            if (d == kUnk)
                return kUnk;
        }
        RP<N> a, b;
        KTRY(o3, pointRP(A, a));
        KTRY(o4, pointRP(B, b));
        (void)o3;
        (void)o4;
        const int c = axisSign(a, b, sideA, sideB);
        if (c == kUnk)
            return kUnk;
        return d < 0 ? -c : c;
    });
    return r == kInvalid ? 0 : r;
}

namespace {

template <class N> int angleN(Point v, const RP<N>& b1, const RP<N>& b2)
{
    const N vx = crd<N>(v.x, 0), vy = crd<N>(v.y, 1);
    const N a1x = b1.px - vx * b1.den, a1y = b1.py - vy * b1.den;
    const N a2x = b2.px - vx * b2.den, a2y = b2.py - vy * b2.den;
    KSIGN1(y1, a1y, b1.qy, b1.D);
    KSIGN1(x1, a1x, b1.qx, b1.D);
    KSIGN1(y2, a2y, b2.qy, b2.D);
    KSIGN1(x2, a2x, b2.qx, b2.D);
    const int h1 = (y1 > 0 || (y1 == 0 && x1 > 0)) ? 0 : 1;
    const int h2 = (y2 > 0 || (y2 == 0 && x2 > 0)) ? 0 : 1;
    if (h1 != h2)
        return h1 < h2 ? -1 : 1;
    KSIGN2(c, a1x * a2y - a1y * a2x, b1.qx * a2y - b1.qy * a2x, a1x * b2.qy - a1y * b2.qx,
           b1.qx * b2.qy - b1.qy * b2.qx, b1.D, b2.D);
    return -c;
}

} // namespace

int xAngleCompare(Point v, const XPoint& b1, const XPoint& b2)
{
    // Two double points: the halves by exact comparisons of doubles, then the orientation.
    if (b1.kind == XPoint::Kind::Double && b2.kind == XPoint::Kind::Double && !same(b1.p, v) && !same(b2.p, v) &&
        std::isfinite(v.x) && std::isfinite(v.y)) {
        const Point p = b1.p, q = b2.p;
        const int h1 = (p.y > v.y || (p.y == v.y && p.x > v.x)) ? 0 : 1;
        const int h2 = (q.y > v.y || (q.y == v.y && q.x > v.x)) ? 0 : 1;
        if (h1 != h2)
            return kernelShortcut(XFamily::X8) ? (h1 < h2 ? -1 : 1) : 0;
        const int o = quickOrient(v, p, q);
        if (o != 2)
            return kernelShortcut(XFamily::X8) ? -o : 0;
    }
    auto order = [&](auto* tag) -> int {
        using N = std::remove_pointer_t<decltype(tag)>;
        RP<N> p1, p2;
        KTRY(o1, pointRP(b1, p1));
        KTRY(o2, pointRP(b2, p2));
        (void)o1;
        (void)o2;
        return angleN(v, p1, p2);
    };
    KernelState& ks = kstate();
    if (shortcutsOn(ks)) {
        // Points not in the table: stage 0 first, which decides most fans for less than an entry.
        int q = kUnk;
        if (!pointKept(ks, b1) || !pointKept(ks, b2)) {
            FrameScope frame(ks.frame, &v);
            q = order(static_cast<F0*>(nullptr));
        }
        if (q == kUnk)
            q = clearAngleOrder(ks, v, b1, b2);
        if (q != kUnk && q != kInvalid)
            return kernelShortcutIn(ks, XFamily::X8) ? q : 0;
    }
    const int r = decideK(XFamily::X8, order, &v);
    return r == kInvalid ? 0 : r;
}

int xAngleCompareDirection(Point v, const XPoint& b, Point d)
{
    // A double point against an axis direction: every sign is a comparison of doubles.
    if (b.kind == XPoint::Kind::Double && !same(b.p, v) && (d.x == 0.0) != (d.y == 0.0) && std::isfinite(v.x) &&
        std::isfinite(v.y) && std::isfinite(b.p.x) && std::isfinite(b.p.y)) {
        const int bx = b.p.x > v.x ? 1 : (b.p.x < v.x ? -1 : 0), by = b.p.y > v.y ? 1 : (b.p.y < v.y ? -1 : 0);
        const int dx = d.x > 0.0 ? 1 : (d.x < 0.0 ? -1 : 0), dy = d.y > 0.0 ? 1 : (d.y < 0.0 ? -1 : 0);
        const int h1 = (by > 0 || (by == 0 && bx > 0)) ? 0 : 1;
        const int h2 = (dy > 0 || (dy == 0 && dx > 0)) ? 0 : 1;
        if (!kernelShortcut(XFamily::X8))
            return 0;
        if (h1 != h2)
            return h1 < h2 ? -1 : 1;
        // cross(b - v, d) with one component of d zero.
        const int c = dx == 0 ? bx * dy : -by * dx;
        return -c;
    }
    const int r = KDECIDE_AT(XFamily::X8, v, {
        RP<N> p1;
        KTRY(o1, pointRP(b, p1));
        (void)o1;
        RP<N> p2 = rpOf<N>(v);
        p2.px = p2.px + inp<N>(d.x);
        p2.py = p2.py + inp<N>(d.y);
        return angleN(v, p1, p2);
    });
    return r == kInvalid ? 0 : r;
}

int xBelow(const XPrim& prim, Point y)
{
    const int r = KDECIDE_AT(XFamily::X9, y, {
        const N yx = crd<N>(y.x, 0), yy = crd<N>(y.y, 1);
        if (prim.kind == XPrim::Kind::Spoke) {
            RP<N> b;
            KTRY(ok, pointRP(prim.b, b));
            (void)ok;
            const N vx = crd<N>(prim.v.x, 0), vy = crd<N>(prim.v.y, 1);
            const N ux = b.px - vx * b.den, uy = b.py - vy * b.den;
            KSIGN1(dir, ux, b.qx, b.D);
            if (dir == 0)
                return 0;
            const N ex = yx - vx, ey = yy - vy;
            KSIGN1(s, ux * ey - uy * ex, b.qx * ey - b.qy * ex, b.D);
            return s * dir;
        }
        const bool isArc = prim.kind == XPrim::Kind::Arc;
        const XCurve& c = isArc ? prim.arc : prim.piece.curve;
        const CurveN<N> e = curveOf<N>(c);
        if (!e.circle) {
            if (c.a.x == c.b.x)
                return 0;
            const int dir = c.b.x > c.a.x ? 1 : -1;
            KSIGN(s, e.Gx * yx + e.Gy * yy + e.K);
            return s * dir;
        }
        // The half of the circle that holds the primitive. An x-monotone arc of a Segment lies
        // in one half, on the side of its chord a -> b that its turn gives (counter-clockwise
        // for bulge > 0: right of a -> b); a sub-arc of the upper half lies above its chord and
        // one of the lower half below, so the arc is lower exactly when it is right of a chord
        // that runs to +x.
        int half = prim.piece.half;
        if (isArc) {
            if (c.a.x == c.b.x)
                return 0;   // vertical chord: no x-monotone arc (outside the precondition)
            half = (c.bulge > 0.0) == (c.b.x > c.a.x) ? -1 : 1;
        }
        KSIGN(Ey, e.W * (yx * yx + yy * yy) + e.Gx * yx + e.Gy * yy + e.K);
        KSIGN(dy, scale2(e.W, 1) * yy + e.Gy);
        if (half >= 0) {
            if (dy < 0)
                return -1;
            if (dy == 0)
                return Ey == 0 ? 0 : -1;
            return Ey;
        }
        if (dy > 0)
            return 1;
        if (dy == 0)
            return Ey == 0 ? 0 : 1;
        return -Ey;
    });
    return r == kInvalid ? 0 : r;
}

namespace {

// Whether the primitive lies in N(S, R) for an arc S of at most half a turn, centre c, radius r,
// where long double shows it: 1 or 0, else kUnk.
//
// 0: one of its points X (an end, or the point M below) is farther than R from S: | |X - c| - r |
// > R, or X is outside the cone of S, where the nearest point of S is an end, and both ends are
// farther than R.
//
// 1: For a point X write f = |X - c| and psi for
// the angle of X - c beyond the cone of S (0 inside it). Then dist(X, S) <= |f - r| + r psi: along
// the ray to the circle, then along the circle to the end of S.
//   f on the primitive: on a chord of length L, f^2 is a quadratic of second derivative 2, so it is
// at most the larger end value and at least the smaller less L^2 / 4. On an arc of radius rp,
// centre cp, sweep w <= pi, f^2 = |c - cp|^2 + rp^2 + 2 rp |c - cp| cos(angle), so it is within
// rp |c - cp| w^2 / 4 of the line through its end values, and w^2 / 4 <= 0.62 L^2 / rp^2.
//   psi on the primitive: with |c - cp| <= rp / 4 the angle about c is monotone along the arc, and
// each half of it (cut at a point M) turns by at most (4/3)(pi / 2) about c; a chord that
// qualifies below turns by less than 1. The cone of S widened by asin(1/4) on both sides is
// narrower than 2 pi less that, so between two points in the widened cone the primitive stays in
// it, and psi is at most the larger of its values at the two. M, the ends: psi <= 1.02 sin psi.
// The errors of the values are gathered in `err`, with a factor of 4 or more to spare.
int insideByDistance(KernelState& ks, const XPrim& P, const XCurve& S, XLen Rlen, double eps)
{
    if (S.kind != XCurve::Kind::Segment || S.bulge == 0.0 || !(std::fabs(S.bulge) <= 1.0))
        return kUnk;
    const Ld R = std::ldexp(static_cast<Ld>(Rlen.num) * eps, Rlen.shift);
    if (!(R > Ld(0x1p-400)) || !(R < Ld(0x1p400)))
        return kUnk;
    const Point o = S.a;
    const LCircle C = localCircle(S, o);
    if (!(C.e <= R * Ld(0x1p-8)))                // also where a value is not finite
        return kUnk;
    LPoint pt3[3];                               // the ends, and M for an arc
    LCircle K;
    bool arc = false;
    if (P.kind == XPrim::Kind::Spoke) {
        pt3[0] = localDouble(P.v, o);
        if (!localPoint(ks, P.b, o, pt3[1]))
            return kUnk;
    } else {
        const bool isArc = P.kind == XPrim::Kind::Arc;
        const XCurve& pc = isArc ? P.arc : P.piece.curve;
        if (pc.kind != XCurve::Kind::Segment || !(std::fabs(pc.bulge) <= 1.0))
            return kUnk;
        arc = pc.bulge != 0.0 && !same(pc.a, pc.b);
        if (arc)
            K = localCircle(pc, o);
        if (isArc) {
            pt3[0] = localDouble(pc.a, o);
            pt3[1] = localDouble(pc.b, o);
            if (arc) {
                // The apex: h / 2 |b - a| to the right of a -> b for h > 0.
                const Ld h2 = Ld(0.5) * static_cast<Ld>(pc.bulge);
                pt3[2].x = Ld(0.5) * (pt3[0].x + pt3[1].x) + h2 * (static_cast<Ld>(pc.b.y) - pc.a.y);
                pt3[2].y = Ld(0.5) * (pt3[0].y + pt3[1].y) - h2 * (static_cast<Ld>(pc.b.x) - pc.a.x);
                pt3[2].e = K.e;
            }
        } else {
            if (!localPoint(ks, P.piece.s, o, pt3[0]) || !localPoint(ks, P.piece.e, o, pt3[1]))
                return kUnk;
            if (arc) {
                // The part lies in one half of its circle: it is the shorter arc between its ends,
                // and where they are nearly opposite it holds the top (bottom) of the circle.
                if (P.piece.half == 0)
                    return kUnk;
                Ld vx = pt3[0].x + pt3[1].x - Ld(2.0) * K.x, vy = pt3[0].y + pt3[1].y - Ld(2.0) * K.y;
                Ld n = ldHypot(vx, vy);
                if (!(n >= Ld(0.5) * K.r)) {
                    vx = Ld(0.0);
                    vy = P.piece.half > 0 ? Ld(1.0) : Ld(-1.0);
                    n = Ld(1.0);
                }
                pt3[2].x = K.x + K.r * (vx / n);
                pt3[2].y = K.y + K.r * (vy / n);
                pt3[2].e = Ld(8.0) * (K.e + pt3[0].e + pt3[1].e);
            }
        }
    }
    // The ends, and M, seen from c: f, and sin psi from the crosses with the rays to the ends of S
    // (on the side of the middle of S, so that a point behind c does not pass).
    const Ld ax = -C.x, ay = -C.y;
    const LPoint sb = localDouble(S.b, o);
    const Ld bx = sb.x - C.x, by = sb.y - C.y;
    const Ld sg = S.bulge > 0.0 ? Ld(1.0) : Ld(-1.0);
    const Ld ux = sg * sb.y, uy = -sg * sb.x;    // towards the middle of S
    Ld f[3] = {Ld(0.0), Ld(0.0), Ld(0.0)}, sine = Ld(0.0), err = C.e + K.e;
    for (int i = 0; i < (arc ? 3 : 2); ++i) {
        const Ld yx = pt3[i].x - C.x, yy = pt3[i].y - C.y;
        f[i] = ldHypot(yx, yy);
        const Ld c1 = sg * (ax * yy - ay * yx), c2 = sg * (yx * by - yy * bx);
        const Ld slack = Ld(32.0) * (C.e + pt3[i].e) + Ld(64.0) * kLdEps * (C.r + f[i]);
        const Ld far = R * (Ld(1.0) + Ld(0x1p-20)) + slack;
        if (std::fabs(f[i] - C.r) > far)
            return 0;
        if (std::min(c1, c2) < -slack * (C.r + f[i]) && ldHypot(pt3[i].x, pt3[i].y) > far &&
            ldHypot(pt3[i].x - sb.x, pt3[i].y - sb.y) > far)
            return 0;
        if (!(f[i] >= Ld(0.5) * C.r) || !(f[i] <= Ld(2.0) * C.r))
            return kUnk;
        if (!(ux * yx + uy * yy >= -Ld(0.25) * ldHypot(ux, uy) * f[i]))
            return kUnk;
        sine = std::max(sine, -std::min(c1, c2) / (C.r * f[i]));
        err += pt3[i].e;
    }
    if (!(sine <= Ld(0.24)))
        return kUnk;
    const Ld fmin = std::min(f[0], f[1]), fmax = std::max(f[0], f[1]);
    const Ld lx = pt3[1].x - pt3[0].x, ly = pt3[1].y - pt3[0].y, L2 = lx * lx + ly * ly;
    Ld below = Ld(0.25) * L2, above = Ld(0.0);
    if (arc) {
        const Ld delta = ldHypot(C.x - K.x, C.y - K.y) + Ld(2.0) * (C.e + K.e);
        if (!(delta <= Ld(0.24) * K.r))
            return kUnk;
        below = above = Ld(0.63) * delta * (L2 / K.r);       // delta L2 can underflow where Ld is double
    } else if (!(L2 <= Ld(0.2) * C.r * C.r)) {
        return kUnk;
    }
    const Ld low2 = fmin * fmin - below;
    if (!(low2 >= Ld(0.1) * C.r * C.r))
        return kUnk;
    const Ld rho = std::max(std::sqrt(fmax * fmax + above) - C.r, C.r - std::sqrt(low2));
    err = Ld(32.0) * err + Ld(64.0) * kLdEps * C.r;
    return std::max(rho, Ld(0.0)) + Ld(1.02) * C.r * sine + err <= R * (Ld(1.0) - Ld(0x1p-20)) ? 1 : kUnk;
}

} // namespace

bool xInside(const XPrim& prim, const XCurve& S, XLen r, double eps)
{
    KernelState& ks = kstate();
    if (shortcutsOn(ks)) {
        const int known = insideByDistance(ks, prim, S, r, eps);
        if (known != kUnk)
            return kernelShortcutIn(ks, XFamily::X10) && known == 1;
    }
    const Point anc = prim.kind == XPrim::Kind::Spoke ? prim.v
                    : prim.kind == XPrim::Kind::Arc ? prim.arc.a
                                                    : anchorOf(prim.piece.s);
    return KDECIDE_AT(XFamily::X10, anc, { return insideN<N>(prim, S, r, eps); }) == 1;
}

bool xFootInterior(const XCurve& S, Point p)
{
    // An end of S is on the boundary of its zone (t0 = 0 or t1 = 0; on the arc's cone): not
    // interior, without evaluation.
    if (same(p, S.a) || same(p, S.b)) {
        kernelShortcut(XFamily::X11);    // false either way, as the stages' kInvalid gives
        return false;
    }
    return KDECIDE_AT(XFamily::X11, p, {
               const N px = crd<N>(p.x, 0), py = crd<N>(p.y, 1);
               const N ax = crd<N>(S.a.x, 0), ay = crd<N>(S.a.y, 1), bx = crd<N>(S.b.x, 0), by = crd<N>(S.b.y, 1);
               if (S.bulge == 0.0) {
                   const N dx = bx - ax, dy = by - ay;
                   KSIGN(t0, (px - ax) * dx + (py - ay) * dy);
                   KSIGN(t1, (px - bx) * dx + (py - by) * dy);
                   return t0 > 0 && t1 < 0 ? 1 : 0;
               }
               const CurveN<N> e = curveOf<N>(S);
               const N tw = scale2(e.W, 1);
               const N Yx = tw * px + e.Gx, Yy = tw * py + e.Gy;
               const N PAx = tw * ax + e.Gx, PAy = tw * ay + e.Gy;
               const N PBx = tw * bx + e.Gx, PBy = tw * by + e.Gy;
               KSIGN(c1, PAx * Yy - PAy * Yx);
               KSIGN(c2, Yx * PBy - Yy * PBx);
               const int sg = S.bulge > 0.0 ? 1 : -1;
               return c1 * sg > 0 && c2 * sg > 0 ? 1 : 0;
           }) == 1;
}

int xSegmentDistanceCompare(const XCurve& S, const XPoint& X, XLen d, double eps)
{
    const Point anc = anchorOf(X);
    const int r = KDECIDE_AT(XFamily::X11, anc, {
        RP<N> p;
        KTRY(ok, pointRP(X, p));
        (void)ok;
        if (same(S.a, S.b))   // a segment of length 0 (any bulge) is the point a
            return distCompare(p, rpOf<N>(S.a), lenOf<N>(d, eps));
        const Zones<N> z = zonesOf<N>(S, lenOf<N>(d, eps));
        return zoneSign(z, p);
    });
    return r == kInvalid ? 0 : r;
}

XFamilyStats* xKernelStats() { return kstate().stats; }

void xKernelSetFilterFrame(bool on)
{
    filterFrame().disabled = !on;
    filterFrame().on = false;
}

void xKernelResetStats()
{
    KernelState& ks = kstate();
    for (XFamilyStats& s : ks.stats)
        s = XFamilyStats();
}

void xKernelSetStage(XStage stage) { kstate().stage = stage; }

void xKernelSetExactStats(bool on) { g_exactStats.store(on, std::memory_order_relaxed); }

long long xKernelErrors() { return kstate().errors; }
long long xKernelLowPrecision() { return kstate().lowPrecision; }

bool xKernelShortcut(XFamily family) { return kernelShortcut(family); }

XKernel xKernelOfThread()
{
    XKernel k;
    k.state = &kstate();
    return k;
}

bool xKernelShortcut(XKernel k, XFamily family)
{
    return k.state ? kernelShortcutIn(*static_cast<KernelState*>(k.state), family) : kernelShortcut(family);
}

void xKernelFailForTest(XFamily family, long long after)
{
    KernelState& ks = kstate();
    ks.failFamily = static_cast<int>(family);
    ks.failAfter = after;
}

bool xKernelTestHooksOn()
{
    const KernelState& ks = kstate();
    return ks.failAfter >= 0 || ks.stage != XStage::All;
}

bool xKernelUndecided()
{
    KernelState& ks = kstate();
    const bool u = ks.undecided;
    ks.undecided = false;
    return u;
}

} // namespace detail
} // namespace camclip
