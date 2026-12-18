// CamClip 1.1. SPDX-License-Identifier: MIT
//
// Frames, primitives and the 3D result (camclip/geometry3.h; docs/geometry3d.md V1 to V5).
//
//   V1.1  lift(project(p)) and project(lift(q)) within 36 u D + 2 ulp(X) + 2^-1071; within
//         epsL / 8 when D <= 2^11 M, else epsL / 16 + 36 u D (random frames, tilted, origins near
//         and far, features of 2^-10 at 2^40, scales 2^-200 to 2^200; and at subnormal scale,
//         errors against big integers in units of 2^-1074)
//   V1.2  axis-aligned frames: lift and project exact, round trips bit for bit (origin 0, or
//         integers below 2^40)
//   V1.3  derived axes: max |A^T A - I| <= 8 u; det A > 0; z within 2 u of the normal; x within
//         12 u of the exact component of the hint perpendicular to the normal (hints down to
//         2^-60 from the normal, one ulp off, subnormal and huge components)
//   V1.4  lift against the exact o + A q of the stored axes: 6 u D + ulp(X) + 2^-1072; a vector:
//         6 u |v| + 2^-1072, never translated
//   V1.5  project against the exact A^T (p - o): 7 u D + 2^-1072; a vector: 6 u |w| + 2^-1072
//   V1.6  toWorld is [x y z], origin; toLocal is inverse(toWorld()) bit for bit and refuses a
//         translation outside the domain; the vector forms of lift and project are the rotations
//         of toWorld and toLocal bit for bit; frame equality compares origins and axes
//   V2.1  |compose(A, B)(p) - A(B(p))| <= 64 u (|p| + |tA| + |tB|) + 2 ulp(X) + 2^-1070
//   V2.2  |inverse(T)(T(p)) - p| <= 64 u (|p| + |t|) + 2 ulp(X) + 3 2^-1072
//   V2.3  chains of 2^10 compositions: n times the bound of V2.1 with the sizes along the chain
//   V2.4  every transform made: max |R^T R - I| <= 16 u, det R > 0
//   V2.5  caller matrices: accepted at deviation 2^-34, refused beyond 2^-32 (NotOrthonormal),
//         reflections (LeftHanded), singular (CollinearAxes); the deviation reported within
//         4 u + 5 u dev + 2^-1072 of the exact one for any finite matrix (big integers), +infinity
//         only beyond the doubles, never NaN
//   V2.6  rotation3 against the exact rotation, |angle| <= 8 pi: every entry within 32 u; the
//         right-hand rule
//   V2.7  distances: | |T(p) - T(q)| - |p - q| | <= 8 u |p - q| + 6 u (|p| + |q|) + 2 ulp(X)
//         + 2^-1071 (V2.1, V2.2 and V2.7 also at subnormal scale)
//   V3.1  sideOf against an independent integer oracle, both stages and the exact stage alone
//   V3.2  parallel, anti-parallel and coincident planes (relation of two planes)
//   V3.3  a line against a plane
//   V3.4  a hint collinear with the normal (makeFrame refuses exactly then)
//   V3.5  handedness of three axes (three-axis makeFrame, caller matrices)
//   V3.6  zero and non-finite vectors refused
//   V4.1  norm: |norm(v) - |v|| <= 3 u |v| + 2^-1075, components 2^-1074 to 2^1023
//   V4.2  | |unitVector(v)| - 1 | <= 4 u
//   V4.3  direction of unitVector(v) within 2 u
//   V4.4  distance: 4 u |a - b| + 2^-1075
//   V4.5  signedDistance: 11 u |q - point| + 2^-1070
//   V4.6  exact sums of products (volume products, areas to 2^502 times thicknesses to 2^251,
//         subnormal areas, slabs one ulp thick): rounded within 2^-53 |V| + 2^-1075; ties
//         decided by bits far below the 64 kept rounded correctly
//   V5.1  an invalid request and a valid empty result, each entry point
//   V5.2  determinism: the same call twice, bit for bit
//   V5.3  nested reports: every one kept with its slab and operation, every counter summed and
//         eps, bias, attempt, maxWeld the largest, Repaired
//         carried, Fallback refused before use (NumericFailure, NestedFallback)
//   V5.4  a planar input outside the planar domain (PlanarDomain, checked first); a nested
//         InvalidInput after the check (NumericFailure, NestedInvalidInput)
//   V5.5  power-of-two scaling exact
//   V5.6  8 threads at once give the results of one, bit for bit (the workload includes
//         decisions of the exact integer stage)
//   V5.7  the tolerances of section 4: tolerance3 rule, angle and caller eps, domain refusals;
//         invalid boxes (a NaN or an infinity, an empty box included) refused, never 0; boxes
//         without an extent Ok
//   V5.8  the tolerances each primitive reports

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <initializer_list>
#include <limits>
#include <map>
#include <string>
#include <thread>
#include <vector>

#include "camclip/camclip3d.h"
#include "check.h"
#include "gen.h"
#include "geometry3/exact3.h"
#include "geometry3/nested3.h"
#include "real.h"

using namespace camclip;
using camclip::test::DD;
using camclip::test::Rng;

namespace {

constexpr double u = 0x1p-53;
const double kPi = 3.14159265358979323846;

// ---- Worst cases with their reproducing input: the case being checked is named before its
// checks (section, seed, case number and its main doubles in hexadecimal); every GW keeps, per
// guarantee id, the case that used the largest fraction of its bound, printed at the end.

std::string g_case;
std::map<std::string, std::pair<double, std::string>> g_worst;

void setCase(const char* section, std::uint64_t seed, long c, const std::string& data = std::string())
{
    char buf[160];
    std::snprintf(buf, sizeof buf, "%s seed %llu case %ld", section, static_cast<unsigned long long>(seed), c);
    g_case = buf;
    if (!data.empty())
        g_case += ": " + data;
    camclip::test::setContext(g_case);
}

std::string hex(std::initializer_list<double> vs)
{
    std::string out;
    char buf[40];
    for (double v : vs) {
        std::snprintf(buf, sizeof buf, out.empty() ? "%a" : " %a", v);
        out += buf;
    }
    return out;
}

bool GW(const char* id, double measured, double bound)
{
    const bool ok = GUARANTEE(id, measured, bound);
    double f = bound > 0.0 ? measured / bound : (measured == 0.0 ? 0.0 : HUGE_VAL);
    if (std::isnan(f))
        f = HUGE_VAL;
    auto it = g_worst.find(id);
    if (it == g_worst.end() || f > it->second.first)
        g_worst[id] = {f, g_case};
    return ok;
}

void printWorst()
{
    for (const auto& kv : g_worst)
        std::printf("WORST %s: %.4f of the bound at %s\n", kv.first.c_str(), kv.second.first, kv.second.second.c_str());
}

// ---- Reference arithmetic.

double ulpOf(double x)
{
    x = std::fabs(x);
    if (x == 0.0 || x < 0x1p-1022)
        return 0x1p-1074;
    return std::ldexp(1.0, std::ilogb(x) - 52);
}

double maxAbs(std::initializer_list<Point3> pts)
{
    double m = 0.0;
    for (const Point3& p : pts)
        m = std::max({m, std::fabs(p.x), std::fabs(p.y), std::fabs(p.z)});
    return m;
}

Point3 P(Vector3 v) { return {v.x, v.y, v.z}; }
Vector3 V(Point3 p) { return {p.x, p.y, p.z}; }

struct DV {
    DD x, y, z;
};

DV dv(Vector3 v) { return {DD(v.x), DD(v.y), DD(v.z)}; }
DV dv(Point3 v) { return {DD(v.x), DD(v.y), DD(v.z)}; }
DV operator+(const DV& a, const DV& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
DV operator*(const DD& s, const DV& a) { return {s * a.x, s * a.y, s * a.z}; }
DD ddot(const DV& a, const DV& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
DV dcross(const DV& a, const DV& b)
{
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

// |a| in DD, scaled by a power of two first (no overflow or underflow of the squares).
double dnorm(const DV& a)
{
    const double m = std::max({std::fabs(a.x.hi), std::fabs(a.y.hi), std::fabs(a.z.hi)});
    if (m == 0.0)
        return 0.0;
    const int e = std::ilogb(m);
    const DV s{ldexp(a.x, -e), ldexp(a.y, -e), ldexp(a.z, -e)};
    const DD n = sqrt(ddot(s, s));
    return std::ldexp(static_cast<double>(n), e);
}

// The exact difference of two doubles as DD (TwoSum: exact for any finite doubles).
DD diff(double a, double b)
{
    const double s = a - b;
    const double bb = s - a;
    const double e = (a - (s - bb)) + (-b - bb);
    return DD(s, e, 0);
}

double ddist(Point3 a, Point3 b)
{
    return dnorm(DV{diff(a.x, b.x), diff(a.y, b.y), diff(a.z, b.z)});
}

// Angle between two non-zero vectors (DD, scaled), in radians, accurate for small angles.
double dangle(const DV& a, const DV& b)
{
    auto scaleOf = [](const DV& v) {
        const double m = std::max({std::fabs(v.x.hi), std::fabs(v.y.hi), std::fabs(v.z.hi)});
        return std::ilogb(m);
    };
    const int ea = scaleOf(a), eb = scaleOf(b);
    const DV sa{ldexp(a.x, -ea), ldexp(a.y, -ea), ldexp(a.z, -ea)};
    const DV sb{ldexp(b.x, -eb), ldexp(b.y, -eb), ldexp(b.z, -eb)};
    const DD c = sqrt(ddot(dcross(sa, sb), dcross(sa, sb)));
    const DD d = ddot(sa, sb);
    return std::atan2(static_cast<double>(c), static_cast<double>(d));
}

// ---- An independent integer oracle for the exact predicates: sums of products of doubles,
// as signed big integers in base 2^32.

struct Big {
    bool neg = false;
    std::vector<std::uint32_t> m;   // little-endian magnitude, no leading zeros
};

void trim(std::vector<std::uint32_t>& m)
{
    while (!m.empty() && m.back() == 0)
        m.pop_back();
}

int cmpMag(const std::vector<std::uint32_t>& a, const std::vector<std::uint32_t>& b)
{
    if (a.size() != b.size())
        return a.size() < b.size() ? -1 : 1;
    for (std::size_t i = a.size(); i-- > 0;) {
        if (a[i] != b[i])
            return a[i] < b[i] ? -1 : 1;
    }
    return 0;
}

std::vector<std::uint32_t> addMag(const std::vector<std::uint32_t>& a, const std::vector<std::uint32_t>& b)
{
    std::vector<std::uint32_t> r(std::max(a.size(), b.size()) + 1, 0);
    std::uint64_t c = 0;
    for (std::size_t i = 0; i < r.size(); ++i) {
        const std::uint64_t s = c + (i < a.size() ? a[i] : 0u) + (i < b.size() ? b[i] : 0u);
        r[i] = static_cast<std::uint32_t>(s);
        c = s >> 32;
    }
    trim(r);
    return r;
}

// a - b, |a| >= |b|.
std::vector<std::uint32_t> subMag(const std::vector<std::uint32_t>& a, const std::vector<std::uint32_t>& b)
{
    std::vector<std::uint32_t> r(a.size(), 0);
    std::int64_t br = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        std::int64_t d = static_cast<std::int64_t>(a[i]) - (i < b.size() ? b[i] : 0u) - br;
        br = d < 0 ? 1 : 0;
        if (d < 0)
            d += (static_cast<std::int64_t>(1) << 32);
        r[i] = static_cast<std::uint32_t>(d);
    }
    trim(r);
    return r;
}

std::vector<std::uint32_t> mulMag(const std::vector<std::uint32_t>& a, const std::vector<std::uint32_t>& b)
{
    if (a.empty() || b.empty())
        return {};
    std::vector<std::uint32_t> r(a.size() + b.size(), 0);
    for (std::size_t i = 0; i < a.size(); ++i) {
        std::uint64_t c = 0;
        for (std::size_t j = 0; j < b.size(); ++j) {
            const std::uint64_t t = static_cast<std::uint64_t>(a[i]) * b[j] + r[i + j] + c;
            r[i + j] = static_cast<std::uint32_t>(t);
            c = t >> 32;
        }
        std::size_t k = i + b.size();
        while (c != 0) {
            const std::uint64_t t = static_cast<std::uint64_t>(r[k]) + c;
            r[k] = static_cast<std::uint32_t>(t);
            c = t >> 32;
            ++k;
        }
    }
    trim(r);
    return r;
}

std::vector<std::uint32_t> shlMag(const std::vector<std::uint32_t>& a, long bits)
{
    if (a.empty())
        return {};
    const std::size_t w = static_cast<std::size_t>(bits / 32);
    const int b = static_cast<int>(bits % 32);
    std::vector<std::uint32_t> r(a.size() + w + 1, 0);
    for (std::size_t i = 0; i < a.size(); ++i) {
        const std::uint64_t v = static_cast<std::uint64_t>(a[i]) << b;
        r[i + w] |= static_cast<std::uint32_t>(v);
        r[i + w + 1] |= static_cast<std::uint32_t>(v >> 32);
    }
    trim(r);
    return r;
}

Big addBig(const Big& a, const Big& b)
{
    Big r;
    if (a.neg == b.neg) {
        r.m = addMag(a.m, b.m);
        r.neg = a.neg;
    } else if (cmpMag(a.m, b.m) >= 0) {
        r.m = subMag(a.m, b.m);
        r.neg = a.neg;
    } else {
        r.m = subMag(b.m, a.m);
        r.neg = b.neg;
    }
    if (r.m.empty())
        r.neg = false;
    return r;
}

int signBig(const Big& b) { return b.m.empty() ? 0 : (b.neg ? -1 : 1); }

// A term: sign * product of doubles, as a big integer times 2^exp.
struct BigTerm {
    Big v;
    long e = 0;
};

BigTerm bigProduct(std::initializer_list<double> fs, int sign = 1, long shift = 0)
{
    BigTerm t;
    t.v.m = {1};
    t.e = shift;
    bool neg = sign < 0;
    for (double f : fs) {
        if (f == 0.0) {
            t.v.m.clear();
            t.v.neg = false;
            return t;
        }
        int x = 0;
        const double fr = std::frexp(std::fabs(f), &x);
        const std::uint64_t m = static_cast<std::uint64_t>(std::ldexp(fr, 53));
        t.e += x - 53;
        t.v.m = mulMag(t.v.m, {static_cast<std::uint32_t>(m), static_cast<std::uint32_t>(m >> 32)});
        if (f < 0.0)
            neg = !neg;
    }
    t.v.neg = neg;
    return t;
}

// The exact sum of the terms, as a big integer times 2^e.
BigTerm bigSum(const std::vector<BigTerm>& ts)
{
    long emin = 0;
    bool any = false;
    for (const BigTerm& t : ts) {
        if (!t.v.m.empty() && (!any || t.e < emin)) {
            emin = t.e;
            any = true;
        }
    }
    BigTerm r;
    r.e = emin;
    for (const BigTerm& t : ts) {
        if (t.v.m.empty())
            continue;
        Big s;
        s.neg = t.v.neg;
        s.m = shlMag(t.v.m, t.e - emin);
        r.v = addBig(r.v, s);
    }
    return r;
}

int bigSign(const std::vector<BigTerm>& ts) { return signBig(bigSum(ts).v); }

// The exponent of the highest bit of a big value plus one (0 for zero): |value| < 2^bigExponent.
long bigExponent(const BigTerm& b)
{
    if (b.v.m.empty())
        return -100000;
    long bits = 32L * static_cast<long>(b.v.m.size() - 1);
    std::uint32_t top = b.v.m.back();
    while (top != 0) {
        ++bits;
        top >>= 1;
    }
    return bits + b.e;
}

// A big value times 2^-scale as DD (its top 128 bits).
DD bigToDD(const BigTerm& b, long scale = 0)
{
    if (b.v.m.empty())
        return DD(0.0);
    const std::size_t n = b.v.m.size();
    DD r(0.0);
    for (std::size_t k = 0; k < 5 && k < n; ++k) {
        const std::size_t i = n - 1 - k;
        const long e = 32 * static_cast<long>(i) + b.e - scale;
        r = r + DD(std::ldexp(static_cast<double>(b.v.m[i]), static_cast<int>(std::max(-2000L, std::min(2000L, e)))));
    }
    return b.v.neg ? -r : r;
}

// The same terms for the library's exact stage.
detail3::Term3 libTerm(std::initializer_list<double> fs, int sign = 1, int shift = 0)
{
    detail3::Term3 t;
    int i = 0;
    for (double f : fs)
        t.f[i++] = f;
    t.n = i;
    t.sign = sign;
    t.shift = shift;
    return t;
}

// ---- Random data.

double signedUnit(Rng& rng) { return rng.uniform(-1.0, 1.0); }

Vector3 randomVector(Rng& rng, int e)
{
    Vector3 v;
    do {
        v = {std::ldexp(signedUnit(rng), e), std::ldexp(signedUnit(rng), e), std::ldexp(signedUnit(rng), e)};
    } while (v.x == 0.0 && v.y == 0.0 && v.z == 0.0);
    return v;
}

// A direction of mixed sizes: components with exponents spread over the doubles.
Vector3 wildVector(Rng& rng)
{
    auto comp = [&rng]() {
        const int k = rng.range(0, 9);
        if (k == 0)
            return 0.0;
        if (k == 1)
            return std::ldexp(static_cast<double>(rng.range(1, 7)), -1074) * (rng.coin() ? 1 : -1);
        const int e = rng.range(-1060, 1020);
        return std::ldexp(signedUnit(rng), e);
    };
    Vector3 v;
    do {
        v = {comp(), comp(), comp()};
    } while (v.x == 0.0 && v.y == 0.0 && v.z == 0.0);
    return v;
}

Point3 randomPoint(Rng& rng, Point3 centre, int e)
{
    return centre + randomVector(rng, e);
}

Frame3 frameOrDie(Point3 o, Vector3 n, Vector3 h)
{
    const Result3<Frame3> f = makeFrame(o, n, h);
    CHECK(f.status == Status3::Ok && f.hasValue());
    return f.hasValue() ? *f.value : Frame3();
}

// max |A^T A - I| in DD, and det A (DD) for the axes of a frame or the columns of a matrix.
double orthonormality(Vector3 a, Vector3 b, Vector3 c)
{
    const DV v[3] = {dv(a), dv(b), dv(c)};
    double m = 0.0;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            const DD d = ddot(v[i], v[j]) - DD(i == j ? 1.0 : 0.0);
            m = std::max(m, std::fabs(static_cast<double>(d)));
        }
    }
    return m;
}

double determinant(Vector3 a, Vector3 b, Vector3 c)
{
    return static_cast<double>(ddot(dv(a), dcross(dv(b), dv(c))));
}

Vector3 columnOf(const RigidTransform3& t, int j)
{
    return {t.rotation(0, j), t.rotation(1, j), t.rotation(2, j)};
}

double dvDist(const DV& a, Point3 b)
{
    return dnorm(DV{a.x - DD(b.x), a.y - DD(b.y), a.z - DD(b.z)});
}

// ---- V1: frames.

template <class T>
bool invalid(const Result3<T>& r, Reason3 why)
{
    return r.status == Status3::InvalidInput && r.reason == why && !r.hasValue();
}

double vlen(Vector3 v) { return dnorm(dv(v)); }

// Mismatches of the vector forms of lift and project against the rotations of toWorld() and
// toLocal() (V1.6, counted over every frame of V1.1).
long g_vectorMismatch = 0;

// The public length tolerance of a box, 0 where the box is refused (a box of work outside the
// domain has no epsL form).
double toleranceOrZero(const Box3& b)
{
    const Result3<double> t = tolerance3(b);
    return t.hasValue() ? *t.value : 0.0;
}

int halfDiagonalExponent(const Box3& b)
{
    const DV e{diff(b.xmax, b.xmin), diff(b.ymax, b.ymin), diff(b.zmax, b.zmin)};
    const double half = 0.5 * dnorm(e);
    if (half == 0.0)
        return -2000;
    int x = 0;
    const double f = std::frexp(half, &x);
    return f == 0.5 ? x - 1 : x;
}

Box3 boxOf(std::initializer_list<Point3> pts)
{
    Box3 b;
    bool first = true;
    for (const Point3& p : pts) {
        if (first) {
            b = {p.x, p.y, p.z, p.x, p.y, p.z};
            first = false;
        }
        b.xmin = std::min(b.xmin, p.x);
        b.ymin = std::min(b.ymin, p.y);
        b.zmin = std::min(b.zmin, p.z);
        b.xmax = std::max(b.xmax, p.x);
        b.ymax = std::max(b.ymax, p.y);
        b.zmax = std::max(b.zmax, p.z);
    }
    return b;
}

void roundTrip(const Frame3& f, Point3 p, Point3 q)
{
    // World p: project then lift.
    const Result3<Point3> pl = project(f, p);
    CHECK(pl.status == Status3::Ok);
    if (!pl.hasValue())
        return;
    const Result3<Point3> pw = lift(f, *pl.value);
    CHECK(pw.status == Status3::Ok);
    // Local q: lift then project.
    const Result3<Point3> qw = lift(f, q);
    CHECK(qw.status == Status3::Ok);
    if (!pw.hasValue() || !qw.hasValue())
        return;
    const Result3<Point3> ql = project(f, *qw.value);
    CHECK(ql.status == Status3::Ok);
    if (!ql.hasValue())
        return;
    const Point3 o = f.origin();
    {
        const double D = ddist(p, o);
        const double X = maxAbs({p, o, *pl.value, *pw.value});
        const double err = ddist(*pw.value, p);
        GW("V1.1 lift(project(p)) - p <= 36uD + 2ulp(X) + 2^-1071", err, 36.0 * u * D + 2.0 * ulpOf(X) + 0x1p-1071);
        const Box3 work = boxOf({p, *pl.value});
        const double eps = toleranceOrZero(work);
        const int k = halfDiagonalExponent(work);
        const double bound = D <= std::ldexp(1.0, k + 11) ? eps / 8.0 : eps / 16.0 + 36.0 * u * D;
        if (eps > 0.0)
            GW("V1.1 lift(project(p)) - p, epsL form", err, bound);
        // V1.5: the projection against the exact A^T (p - o) of the stored axes.
        const DV d{diff(p.x, o.x), diff(p.y, o.y), diff(p.z, o.z)};
        const DV exact{ddot(dv(f.xAxis()), d), ddot(dv(f.yAxis()), d), ddot(dv(f.zAxis()), d)};
        GW("V1.5 project vs exact A^T(p - o) <= 7uD + 2^-1072", dvDist(exact, *pl.value), 7.0 * u * D + 0x1p-1072);
        // A vector only rotates: project(f, w) against the exact A^T w, and bit for bit the
        // rotation of toLocal().
        const Vector3 w = p - o;
        const Result3<Vector3> wl = project(f, w);
        if (CHECK(wl.status == Status3::Ok)) {
            const DV ew{ddot(dv(f.xAxis()), dv(w)), ddot(dv(f.yAxis()), dv(w)), ddot(dv(f.zAxis()), dv(w))};
            GW("V1.5 project(vector) vs exact A^T w <= 6u|w| + 2^-1072", dvDist(ew, P(*wl.value)), 6.0 * u * vlen(w) + 0x1p-1072);
            const Result3<RigidTransform3> toL = f.toLocal();
            if (toL.hasValue())
                g_vectorMismatch += *apply(*toL.value, w).value == *wl.value ? 0 : 1;
        }
    }
    {
        const double D = dnorm(dv(q));
        const double X = maxAbs({q, o, *qw.value, *ql.value});
        const double err = ddist(*ql.value, q);
        GW("V1.1 project(lift(q)) - q <= 36uD + 2ulp(X) + 2^-1071", err, 36.0 * u * D + 2.0 * ulpOf(X) + 0x1p-1071);
        const Box3 work = boxOf({q, *qw.value});
        const double eps = toleranceOrZero(work);
        const int k = halfDiagonalExponent(work);
        const double bound = D <= std::ldexp(1.0, k + 11) ? eps / 8.0 : eps / 16.0 + 36.0 * u * D;
        if (eps > 0.0)
            GW("V1.1 project(lift(q)) - q, epsL form", err, bound);
        // V1.4: the lift against the exact o + A q of the stored axes.
        const DV exact = dv(o) + (DD(q.x) * dv(f.xAxis()) + DD(q.y) * dv(f.yAxis()) + DD(q.z) * dv(f.zAxis()));
        GW("V1.4 lift vs exact o + Aq <= 6uD + ulp(X) + 2^-1072", dvDist(exact, *qw.value), 6.0 * u * D + ulpOf(X) + 0x1p-1072);
        // A vector only rotates: lift(f, v) against the exact A v, and bit for bit the rotation
        // of toWorld().
        const Vector3 v = V(q);
        const Result3<Vector3> vw = lift(f, v);
        if (CHECK(vw.status == Status3::Ok)) {
            const DV ev = DD(q.x) * dv(f.xAxis()) + DD(q.y) * dv(f.yAxis()) + DD(q.z) * dv(f.zAxis());
            GW("V1.4 lift(vector) vs exact A v <= 6u|v| + 2^-1072", dvDist(ev, P(*vw.value)), 6.0 * u * vlen(v) + 0x1p-1072);
            g_vectorMismatch += *apply(f.toWorld(), v).value == *vw.value ? 0 : 1;
        }
    }
}

void t1Frames(std::uint64_t seed, long count)
{
    Rng rng(seed);
    long cases = 0;
    for (long c = 0; c < count; ++c) {
        // Origins near, far and at the ends of the scales; features of 2^-10 at 2^40; scales.
        const int kind = static_cast<int>(c % 6);
        int originExp = 0, featureExp = 0;
        Point3 centre;
        switch (kind) {
        case 0: originExp = 0; featureExp = 0; break;
        case 1: originExp = 40; featureExp = -10; centre = {0x1p40, -0x1p40, 0x1p39}; break;
        case 2: originExp = -10; featureExp = -10; centre = {0x1p40, 0x1p40, -0x1p40}; break;
        case 3: originExp = 200; featureExp = 200; break;
        case 4: originExp = -200; featureExp = -200; break;
        default: originExp = 40; featureExp = 30; break;
        }
        const Point3 o = randomPoint(rng, centre, originExp);
        const Vector3 n = c % 3 == 0 ? wildVector(rng) : randomVector(rng, rng.range(-100, 100));
        setCase("t1Frames", seed, c);
        Vector3 h = c % 4 == 0 ? wildVector(rng) : randomVector(rng, rng.range(-100, 100));
        const Result3<bool> par = parallel(n, h);
        if (par.hasValue() && *par.value)
            h = {n.y, -n.x + 1.0, n.z};
        const Result3<Frame3> fr = makeFrame(o, n, h);
        if (!CHECK(fr.status == Status3::Ok))
            continue;
        const Frame3& f = *fr.value;
        const Point3 p = randomPoint(rng, centre, featureExp);
        const Point3 q = randomPoint(rng, Point3{}, featureExp + (kind == 1 ? 50 : 0));
        setCase("t1Frames", seed, c, "origin " + hex({o.x, o.y, o.z}) + " normal " + hex({n.x, n.y, n.z}) + " hint " +
                hex({h.x, h.y, h.z}) + " p " + hex({p.x, p.y, p.z}) + " q " + hex({q.x, q.y, q.z}));
        roundTrip(f, p, q);
        ++cases;
    }
    std::printf("V1.1, V1.4, V1.5: %ld random frames\n", cases);
}

// ---- V1 at the bottom of the doubles: points, origins and offsets of subnormal size, where the
// products of a lift or a projection underflow. Errors are measured in units of 2^-1074 against
// big-integer references (double-double products lose their low part there).

// |a - b| 2^s, the difference exact (TwoSum), scaled before the norm.
double ddistScaled(Point3 a, Point3 b, int s)
{
    return dnorm(DV{ldexp(diff(a.x, b.x), s), ldexp(diff(a.y, b.y), s), ldexp(diff(a.z, b.z), s)});
}

double vlenScaled(Vector3 v, int s) { return ddistScaled(P(v), Point3{}, s); }

// |got - exact| in units of 2^-1074, the exact components given as big sums.
double bigErrorUnits(const BigTerm exact[3], Point3 got)
{
    const double g[3] = {got.x, got.y, got.z};
    BigTerm err[3];
    long top = -100000;
    for (int i = 0; i < 3; ++i) {
        std::vector<BigTerm> ts{exact[i]};
        ts[0].v.neg = !ts[0].v.neg;
        if (g[i] != 0.0)
            ts.push_back(bigProduct({g[i]}));
        err[i] = bigSum(ts);
        top = std::max(top, bigExponent(err[i]));
    }
    if (top == -100000)
        return 0.0;
    const DV e{bigToDD(err[0], top), bigToDD(err[1], top), bigToDD(err[2], top)};
    return std::ldexp(dnorm(e), static_cast<int>(top + 1074));
}

// A coordinate k 2^(-1074 + shift), |k| < 2^30: subnormal, or a small normal double.
double tinyCoordinate(Rng& rng)
{
    const int bits = rng.range(0, 30);
    const double k = static_cast<double>(rng.range(-(1 << bits), 1 << bits));
    return std::ldexp(k, -1074 + rng.range(0, 40));
}

Point3 tinyPoint(Rng& rng) { return {tinyCoordinate(rng), tinyCoordinate(rng), tinyCoordinate(rng)}; }

void roundTripTiny(const Frame3& f, Point3 p, Point3 q)
{
    constexpr int s = 1074;                  // results in units of 2^-1074
    const Point3 o = f.origin();
    const Vector3 a[3] = {f.xAxis(), f.yAxis(), f.zAxis()};
    const Result3<Point3> pl = project(f, p);
    const Result3<Point3> qw = lift(f, q);
    if (!CHECK(pl.status == Status3::Ok && qw.status == Status3::Ok))
        return;
    const Result3<Point3> pw = lift(f, *pl.value);
    const Result3<Point3> ql = project(f, *qw.value);
    if (!CHECK(pw.status == Status3::Ok && ql.status == Status3::Ok))
        return;
    {
        const double D = ddistScaled(p, o, s);
        const double X = maxAbs({p, o, *pl.value, *pw.value});
        GW("V1.1 lift(project(p)) - p <= 36uD + 2ulp(X) + 2^-1071", ddistScaled(*pw.value, p, s),
           36.0 * u * D + std::ldexp(2.0 * ulpOf(X), s) + 8.0);
        BigTerm exact[3];
        const double av[3][3] = {{a[0].x, a[0].y, a[0].z}, {a[1].x, a[1].y, a[1].z}, {a[2].x, a[2].y, a[2].z}};
        const double pv[3] = {p.x, p.y, p.z}, ov[3] = {o.x, o.y, o.z};
        for (int i = 0; i < 3; ++i) {
            std::vector<BigTerm> ts;
            for (int k = 0; k < 3; ++k) {
                ts.push_back(bigProduct({av[i][k], pv[k]}));
                ts.push_back(bigProduct({av[i][k], ov[k]}, -1));
            }
            exact[i] = bigSum(ts);
        }
        GW("V1.5 project vs exact A^T(p - o) <= 7uD + 2^-1072", bigErrorUnits(exact, *pl.value), 7.0 * u * D + 4.0);
    }
    {
        const double D = vlenScaled(V(q), s);
        const double X = maxAbs({q, o, *qw.value, *ql.value});
        GW("V1.1 project(lift(q)) - q <= 36uD + 2ulp(X) + 2^-1071", ddistScaled(*ql.value, q, s),
           36.0 * u * D + std::ldexp(2.0 * ulpOf(X), s) + 8.0);
        BigTerm exact[3];
        const double ov[3] = {o.x, o.y, o.z}, qv[3] = {q.x, q.y, q.z};
        for (int i = 0; i < 3; ++i) {
            const double ai[3] = {i == 0 ? a[0].x : i == 1 ? a[0].y : a[0].z, i == 0 ? a[1].x : i == 1 ? a[1].y : a[1].z,
                                  i == 0 ? a[2].x : i == 1 ? a[2].y : a[2].z};
            std::vector<BigTerm> ts{bigProduct({ov[i]})};
            for (int k = 0; k < 3; ++k)
                ts.push_back(bigProduct({qv[k], ai[k]}));
            exact[i] = bigSum(ts);
        }
        GW("V1.4 lift vs exact o + Aq <= 6uD + ulp(X) + 2^-1072", bigErrorUnits(exact, *qw.value),
           6.0 * u * D + std::ldexp(ulpOf(X), s) + 4.0);
    }
}

// A direction for a tiny frame: of any size (wild), or with components near 2^-1070.
Vector3 tinyDirection(Rng& rng, long c)
{
    if (c % 2 == 0)
        return wildVector(rng);
    Vector3 v;
    do {
        v = V(tinyPoint(rng));
    } while (v.x == 0.0 && v.y == 0.0 && v.z == 0.0);
    return v;
}

void t1Tiny(std::uint64_t seed, long count)
{
    // Two fixed inputs first: the frame of normal (1, 2, 3) projecting (1, 0, -1) 2^-1074, and
    // a frame of subnormal normal lifting its projection back.
    setCase("t1Tiny", seed, -1, "normal 1 2 3, hint 1 0 0, p 0x1p-1074 0 -0x1p-1074");
    roundTripTiny(frameOrDie(Point3{}, Vector3{1, 2, 3}, Vector3{1, 0, 0}), Point3{0x1p-1074, 0, -0x1p-1074},
                  Point3{0x1p-1074, 0, -0x1p-1074});
    setCase("t1Tiny", seed, -2, "normal 0x1p-1074 0x1p-1073 0x1p-1073, p 0x1p-1074 0 -0x1p-1074");
    roundTripTiny(frameOrDie(Point3{}, Vector3{0x1p-1074, 0x1p-1073, 0x1p-1073},
                             Vector3{-0x1.0aefdb14cb6c4p-3, 0x1.0654a9a4e929p-5, 0x1.9365d807589e8p-3}),
                  Point3{0x1p-1074, 0, -0x1p-1074}, Point3{0x1p-1074, 0, -0x1p-1074});
    Rng rng(seed);
    long cases = 0;
    for (long c = 0; c < count; ++c) {
        const Point3 o = c % 3 == 0 ? Point3{} : tinyPoint(rng);
        const Vector3 n = tinyDirection(rng, c);
        Vector3 h = tinyDirection(rng, c / 2);
        const Result3<bool> par = parallel(n, h);
        if (par.hasValue() && *par.value)
            h = {n.y, -n.x + 1.0, n.z};
        const Result3<bool> par2 = parallel(n, h);
        if (!par2.hasValue() || *par2.value)
            continue;
        const Point3 p = c % 5 == 0 ? o + V(tinyPoint(rng)) : tinyPoint(rng);
        const Point3 q = tinyPoint(rng);
        setCase("t1Tiny", seed, c, "origin " + hex({o.x, o.y, o.z}) + " normal " + hex({n.x, n.y, n.z}) + " hint " +
                hex({h.x, h.y, h.z}) + " p " + hex({p.x, p.y, p.z}) + " q " + hex({q.x, q.y, q.z}));
        roundTripTiny(frameOrDie(o, n, h), p, q);
        ++cases;
    }
    std::printf("V1.1, V1.4, V1.5 at subnormal scale: %ld frames\n", cases);
}

// V1.6: the transforms of a frame. toWorld is R = [x y z], t = origin, bit for bit; toLocal is
// inverse(toWorld()) bit for bit, its translation the projection of the world origin; the
// vector forms of lift and project are the rotations of toWorld and toLocal (counted in
// roundTrip); frame equality compares origins and axes; toLocal refuses a translation outside
// the domain.
void t1FrameTransforms(std::uint64_t seed, long count)
{
    Rng rng(seed);
    long wrong = 0;
    for (long c = 0; c < count; ++c) {
        setCase("t1FrameTransforms", seed, c);
        const Point3 o = randomPoint(rng, Point3{}, rng.range(-60, 200));
        const Vector3 n = c % 3 == 0 ? wildVector(rng) : randomVector(rng, rng.range(-100, 100));
        const Vector3 h = randomVector(rng, rng.range(-100, 100));
        const Result3<bool> par = parallel(n, h);
        if (!par.hasValue() || *par.value)
            continue;
        const Frame3 f = frameOrDie(o, n, h);
        const RigidTransform3 W = f.toWorld();
        const Vector3 ax[3] = {f.xAxis(), f.yAxis(), f.zAxis()};
        for (int j = 0; j < 3; ++j)
            wrong += columnOf(W, j) == ax[j] ? 0 : 1;
        wrong += W.translation() == V(o) ? 0 : 1;
        const Result3<RigidTransform3> L = f.toLocal();
        const Result3<RigidTransform3> Wi = inverse(W);
        if (!CHECK(L.status == Status3::Ok && Wi.status == Status3::Ok))
            continue;
        wrong += *L.value == *Wi.value ? 0 : 1;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                wrong += L.value->rotation(i, j) == W.rotation(j, i) ? 0 : 1;
        wrong += P(L.value->translation()) == *project(f, Point3{}).value ? 0 : 1;
        // A point: apply(toWorld) is lift bit for bit; toLocal undoes it within V2.2.
        const Point3 q = randomPoint(rng, Point3{}, rng.range(-60, 200));
        const Point3 w = *lift(f, q).value;
        wrong += *apply(W, q).value == w ? 0 : 1;
        const Point3 back = *apply(*L.value, w).value;
        const double X = maxAbs({q, w, back, o, P(L.value->translation())});
        GW("V2.2 inverse(T)(T(p)) - p <= 64u(|p|+|t|) + 2ulp(X) + 3*2^-1072", ddist(back, q),
           64.0 * u * (vlen(V(q)) + vlen(V(o))) + 2.0 * ulpOf(X) + 3.0 * 0x1p-1072);
        // Equality: same data equal, another origin or another hint direction not.
        // (the normal scaled only where its components stay normal doubles, the hint by 2)
        const double sn = c % 3 == 0 ? 1.0 : std::ldexp(1.0, rng.range(-3, 3));
        const Frame3 same = frameOrDie(o, sn * n, 2.0 * h);
        wrong += (same == f && !(same != f)) ? 0 : 1;
        const Point3 o2{std::nextafter(o.x, HUGE_VAL), o.y, o.z};
        const Frame3 moved = frameOrDie(o2, n, h);
        wrong += (moved != f && moved.xAxis() == f.xAxis() && moved.zAxis() == f.zAxis()) ? 0 : 1;
        const Frame3 turned = frameOrDie(o, n, -1.0 * h);
        wrong += turned != f ? 0 : 1;
    }
    // toLocal of a frame whose -R^T origin leaves the domain.
    const Frame3 far = frameOrDie(Point3{0x1p250, 0x1p250, 0x1p250}, Vector3{1, 1, 1}, Vector3{1, -1, 0});
    const Result3<RigidTransform3> farL = far.toLocal();
    wrong += (farL.status == Status3::InvalidInput && farL.reason == Reason3::OutsideDomain && !farL.hasValue()) ? 0 : 1;
    const Frame3 edge = frameOrDie(Point3{0x1p250, 0, 0}, Vector3{0, 0, 1}, Vector3{1, 0, 0});
    const Result3<RigidTransform3> edgeL = edge.toLocal();
    wrong += (edgeL.status == Status3::Ok && edgeL.value->translation() == (Vector3{-0x1p250, 0, 0})) ? 0 : 1;
    GW("V1.6 frame transforms, vector forms and equality: wrong", static_cast<double>(wrong + g_vectorMismatch), 0.0);
}

void t1AxisAligned(std::uint64_t seed)
{
    setCase("t1AxisAligned", seed, 0);
    Rng rng(seed);
    const Vector3 axes[6] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
    long inexact = 0, cases = 0;
    for (const Vector3& n0 : axes) {
        for (const Vector3& h0 : axes) {
            if (std::fabs(dot(n0, h0)) != 0.0)
                continue;
            for (int rep = 0; rep < 40; ++rep) {
                const double sn = std::ldexp(1.0, rng.range(-1074, 1000)), sh = std::ldexp(1.0, rng.range(-1074, 1000));
                const Frame3 f0 = frameOrDie(Point3{}, sn * n0, sh * h0);
                // The axes are exactly the signed unit axes.
                inexact += f0.zAxis() == n0 ? 0 : 1;
                inexact += f0.xAxis() == h0 ? 0 : 1;
                inexact += f0.yAxis() == cross(n0, h0) ? 0 : 1;
                const Point3 q = randomPoint(rng, Point3{}, rng.range(-300, 240));
                const Result3<Point3> w = lift(f0, q);
                const Point3 expect = Point3{} + ((q.x * h0 + q.y * cross(n0, h0)) + q.z * n0);
                inexact += (w.hasValue() && *w.value == expect) ? 0 : 1;
                const Result3<Point3> back = project(f0, *w.value);
                inexact += (back.hasValue() && *back.value == q) ? 0 : 1;
                // Integer origin and points below 2^40: round trips bit for bit.
                auto integer = [&rng]() { return std::trunc(rng.uniform(-0x1p40, 0x1p40)); };
                const Point3 o{integer(), integer(), integer()};
                const Frame3 f1 = frameOrDie(o, sn * n0, sh * h0);
                const Point3 p{integer(), integer(), integer()};
                const Result3<Point3> pl = project(f1, p);
                const Result3<Point3> pw = lift(f1, *pl.value);
                inexact += (pw.hasValue() && *pw.value == p) ? 0 : 1;
                const Point3 qi{integer(), integer(), integer()};
                const Result3<Point3> qw = lift(f1, qi);
                const Result3<Point3> ql = project(f1, *qw.value);
                inexact += (ql.hasValue() && *ql.value == qi) ? 0 : 1;
                ++cases;
            }
        }
    }
    GW("V1.2 axis-aligned frames: inexact results", static_cast<double>(inexact), 0.0);
    std::printf("V1.2: %ld axis-aligned frames\n", cases);
}

// The exact component of h perpendicular to n, h (n . n) - n (n . h), from the integer oracle.
DV exactPerpendicular(Vector3 n, Vector3 h)
{
    const double nv[3] = {n.x, n.y, n.z}, hv[3] = {h.x, h.y, h.z};
    BigTerm comp[3];
    long top = -100000;
    for (int i = 0; i < 3; ++i) {
        std::vector<BigTerm> ts;
        for (int k = 0; k < 3; ++k) {
            ts.push_back(bigProduct({hv[i], nv[k], nv[k]}));
            ts.push_back(bigProduct({nv[i], nv[k], hv[k]}, -1));
        }
        comp[i] = bigSum(ts);
        top = std::max(top, bigExponent(comp[i]));
    }
    // Scaled so that the largest component is near 1 (the direction is what is compared).
    return {bigToDD(comp[0], top), bigToDD(comp[1], top), bigToDD(comp[2], top)};
}

void checkAxes(Vector3 n, Vector3 h, const Frame3& f)
{
    const double orth = orthonormality(f.xAxis(), f.yAxis(), f.zAxis());
    GW("V1.3 derived axes max|A^T A - I| <= 8u", orth, 8.0 * u);
    CHECK(determinant(f.xAxis(), f.yAxis(), f.zAxis()) > 0.5);
    // The reference vectors are DD; huge or tiny components are scaled into DD's range first.
    const int en = std::ilogb(std::max({std::fabs(n.x), std::fabs(n.y), std::fabs(n.z)}));
    const Vector3 ns{std::ldexp(n.x, -en), std::ldexp(n.y, -en), std::ldexp(n.z, -en)};
    GW("V1.3 z within 2u of the normal (rad)", dangle(dv(f.zAxis()), dv(n)), 2.0 * u);
    const DV perp = exactPerpendicular(n, h);
    GW("V1.3 x within 12u of the perpendicular part of the hint (rad)", dangle(dv(f.xAxis()), perp), 12.0 * u);
    (void)ns;
}

void t1Axes(std::uint64_t seed, long count)
{
    Rng rng(seed);
    long cases = 0;
    for (long c = 0; c < count; ++c) {
        const Vector3 n = c % 2 == 0 ? randomVector(rng, 0) : wildVector(rng);
        Vector3 h;
        const int mode = static_cast<int>(c % 5);
        if (mode == 0) {
            h = c % 3 == 0 ? wildVector(rng) : randomVector(rng, rng.range(-50, 50));
        } else if (mode == 1 || mode == 2) {
            // A hint 2^-k from the normal: n plus a small perpendicular-ish vector.
            const int k = rng.range(1, 60);
            const Vector3 w = randomVector(rng, 0);
            const double s = std::ldexp(norm(n), -k);
            h = n + s * w;
        } else if (mode == 3) {
            // One ulp off the normal in one component.
            h = n;
            double* comp[3] = {&h.x, &h.y, &h.z};
            double& x = *comp[rng.range(0, 2)];
            x = std::nextafter(x, rng.coin() ? HUGE_VAL : -HUGE_VAL);
        } else {
            // A multiple of the normal by a power of two plus one ulp somewhere: nearly collinear.
            h = std::ldexp(1.0, rng.range(-20, 20)) * n;
            h.z = std::nextafter(h.z, HUGE_VAL);
        }
        if (!std::isfinite(h.x) || !std::isfinite(h.y) || !std::isfinite(h.z) || (h.x == 0.0 && h.y == 0.0 && h.z == 0.0))
            continue;                     // a hint beyond the doubles, or 2^-k n below them (V3.6)
        setCase("t1Axes", seed, c, "normal " + hex({n.x, n.y, n.z}) + " hint " + hex({h.x, h.y, h.z}));
        const Result3<Frame3> f = makeFrame(Point3{}, n, h);
        const bool collinear = bigSign({bigProduct({n.y, h.z}), bigProduct({n.z, h.y}, -1)}) == 0 &&
                               bigSign({bigProduct({n.z, h.x}), bigProduct({n.x, h.z}, -1)}) == 0 &&
                               bigSign({bigProduct({n.x, h.y}), bigProduct({n.y, h.x}, -1)}) == 0;
        if (collinear) {
            CHECK(f.status == Status3::InvalidInput && f.reason == Reason3::CollinearAxes && !f.hasValue());
            continue;
        }
        if (!CHECK(f.status == Status3::Ok && f.hasValue())) {
            continue;
        }
        checkAxes(n, h, *f.value);
        ++cases;
    }
    std::printf("V1.3: %ld frames, hints down to 2^-60 from the normal\n", cases);
}

// ---- V2: rigid transforms.

RigidTransform3 randomRotation(Rng& rng, int translationExp)
{
    const Vector3 axis = randomVector(rng, rng.range(-30, 30));
    const double angle = rng.uniform(-8.0 * kPi, 8.0 * kPi);
    const Point3 about = randomPoint(rng, Point3{}, translationExp);
    const Result3<RigidTransform3> r = rotation3(axis, angle, about);
    CHECK(r.status == Status3::Ok);
    return r.hasValue() ? *r.value : RigidTransform3();
}

void checkRotation(const RigidTransform3& t, const char* id)
{
    const double orth = orthonormality(columnOf(t, 0), columnOf(t, 1), columnOf(t, 2));
    GW(id, orth, 16.0 * u);
    CHECK(determinant(columnOf(t, 0), columnOf(t, 1), columnOf(t, 2)) > 0.5);
}

void t2Transforms(std::uint64_t seed, long count)
{
    Rng rng(seed);
    for (long c = 0; c < count; ++c) {
        const int te = c % 4 == 0 ? 40 : c % 4 == 1 ? 0 : c % 4 == 2 ? -100 : 200;
        setCase("t2Transforms", seed, c);
        const RigidTransform3 A = randomRotation(rng, te), B = randomRotation(rng, te);
        checkRotation(A, "V2.4 rotation3: max|R^T R - I| <= 16u");
        const Point3 p = randomPoint(rng, Point3{}, te + rng.range(-20, 5));
        setCase("t2Transforms", seed, c, "p " + hex({p.x, p.y, p.z}));
        const Result3<RigidTransform3> AB = compose(A, B);
        if (!CHECK(AB.status == Status3::Ok))
            continue;
        checkRotation(*AB.value, "V2.4 compose: max|R^T R - I| <= 16u");
        const Point3 bp = *apply(B, p).value;
        const Point3 abp = *apply(A, bp).value;
        const Point3 cp = *apply(*AB.value, p).value;
        const double X = maxAbs({p, bp, abp, cp, P(A.translation()), P(B.translation())});
        GW("V2.1 compose(A,B)(p) - A(B(p)) <= 64u(|p|+|tA|+|tB|) + 2ulp(X) + 2^-1070", ddist(cp, abp),
                  64.0 * u * (vlen(V(p)) + vlen(A.translation()) + vlen(B.translation())) + 2.0 * ulpOf(X) + 0x1p-1070);
        // V2.2
        const Result3<RigidTransform3> Ai = inverse(A);
        if (!CHECK(Ai.status == Status3::Ok))
            continue;
        checkRotation(*Ai.value, "V2.4 inverse: max|R^T R - I| <= 16u");
        const Point3 ap = *apply(A, p).value;
        const Point3 back = *apply(*Ai.value, ap).value;
        const double X2 = maxAbs({p, ap, back, P(A.translation()), P(Ai.value->translation())});
        GW("V2.2 inverse(T)(T(p)) - p <= 64u(|p|+|t|) + 2ulp(X) + 3*2^-1072", ddist(back, p),
                  64.0 * u * (vlen(V(p)) + vlen(A.translation())) + 2.0 * ulpOf(X2) + 3.0 * 0x1p-1072);
        // V2.7: distances.
        const Point3 q = c % 2 == 0 ? randomPoint(rng, p, te - 30) : randomPoint(rng, Point3{}, te);
        const Point3 aq = *apply(A, q).value;
        const double X3 = maxAbs({p, q, ap, aq});
        const double dpq = ddist(p, q);
        GW("V2.7 | |T(p)-T(q)| - |p-q| | <= 8u|p-q| + 6u(|p|+|q|) + 2ulp(X) + 2^-1071", std::fabs(ddist(ap, aq) - dpq),
                  8.0 * u * dpq + 6.0 * u * (vlen(V(p)) + vlen(V(q))) + 2.0 * ulpOf(X3) + 0x1p-1071);
    }
}

void t2Chains(std::uint64_t seed)
{
    Rng rng(seed);
    for (int chain = 0; chain < 6; ++chain) {
        setCase("t2Chains", seed, chain);
        const int te = chain % 3 == 0 ? 0 : chain % 3 == 1 ? 30 : -60;
        const int n = 1024;
        RigidTransform3 C;
        std::vector<RigidTransform3> ts;
        for (int i = 0; i < n; ++i) {
            ts.push_back(randomRotation(rng, te));
            const Result3<RigidTransform3> next = compose(ts.back(), C);
            if (!CHECK(next.status == Status3::Ok))
                return;
            C = *next.value;
        }
        checkRotation(C, "V2.4 chain of 2^10: max|R^T R - I| <= 16u");
        for (int k = 0; k < 8; ++k) {
            const Point3 p = randomPoint(rng, Point3{}, te);
            Point3 s = p;
            double sizes = vlen(V(p)), X = maxAbs({p});
            double sumT = 0.0;
            for (const RigidTransform3& t : ts) {
                s = *apply(t, s).value;
                sumT += vlen(t.translation());
                X = std::max(X, maxAbs({s, P(t.translation())}));
                sizes = std::max(sizes, vlen(V(s)));
            }
            const Point3 cp = *apply(C, p).value;
            X = std::max(X, maxAbs({cp, P(C.translation())}));
            // Each of the n steps: the bound of V2.1 with |p| the largest point along the chain
            // and the translations so far.
            const double bound = n * (64.0 * u * (sizes + 2.0 * sumT) + 2.0 * ulpOf(X) + 0x1p-1070);
            GW("V2.3 chain of 2^10 compositions vs one at a time", ddist(cp, s), bound);
        }
    }
}

void t2Matrices(std::uint64_t seed, long count)
{
    Rng rng(seed);
    long wrong = 0, cases = 0;
    double worstDev = 0.0;
    for (long c = 0; c < count; ++c) {
        setCase("t2Matrices", seed, c);
        const RigidTransform3 R = randomRotation(rng, 0);
        double m[9];
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                m[3 * i + j] = R.rotation(i, j);
        const Vector3 t = randomVector(rng, 10);
        const int mode = static_cast<int>(c % 5);
        double delta = 0.0;
        if (mode == 1)
            delta = 0x1p-36;              // accepted: deviation about 2^-35
        else if (mode == 2)
            delta = 0x1p-29;              // refused: deviation about 2^-28
        if (delta != 0.0) {
            for (double& x : m)
                x += delta * signedUnit(rng);
        }
        if (mode == 3) {
            for (int i = 0; i < 3; ++i)
                m[3 * i] = -m[3 * i];     // a reflection
        }
        if (mode == 4) {
            for (int i = 0; i < 3; ++i)
                m[3 * i + 2] = m[3 * i] + m[3 * i + 1];   // singular in exact arithmetic?
        }
        double dev = -1.0;
        const Result3<RigidTransform3> r = rigidTransform3(m, t, &dev);
        // The oracle: det sign in integers, the deviation in DD.
        std::vector<BigTerm> det;
        auto at = [&m](int i, int j) { return m[3 * i + j]; };
        det.push_back(bigProduct({at(0, 0), at(1, 1), at(2, 2)}));
        det.push_back(bigProduct({at(0, 0), at(1, 2), at(2, 1)}, -1));
        det.push_back(bigProduct({at(0, 1), at(1, 2), at(2, 0)}));
        det.push_back(bigProduct({at(0, 1), at(1, 0), at(2, 2)}, -1));
        det.push_back(bigProduct({at(0, 2), at(1, 0), at(2, 1)}));
        det.push_back(bigProduct({at(0, 2), at(1, 1), at(2, 0)}, -1));
        const int ds = bigSign(det);
        const double odev = orthonormality(Vector3{m[0], m[3], m[6]}, Vector3{m[1], m[4], m[7]}, Vector3{m[2], m[5], m[8]});
        GW("V2.5 reported deviation vs exact <= 4u + 5u dev + 2^-1072", std::fabs(dev - odev),
           4.0 * u + 5.0 * u * odev + 0x1p-1072);
        Status3 expect = Status3::Ok;
        Reason3 why = Reason3::None;
        if (ds == 0) {
            expect = Status3::InvalidInput;
            why = Reason3::CollinearAxes;
        } else if (ds < 0) {
            expect = Status3::InvalidInput;
            why = Reason3::LeftHanded;
        } else if (odev > 0x1p-32 * (1.0 + 0x1p-20)) {
            expect = Status3::InvalidInput;
            why = Reason3::NotOrthonormal;
        } else if (odev > 0x1p-32 * (1.0 - 0x1p-20)) {
            continue;                     // within the rounding of the deviation: either answer
        }
        const bool ok = r.status == expect && r.reason == why && r.hasValue() == (expect == Status3::Ok);
        wrong += ok ? 0 : 1;
        if (r.hasValue()) {
            checkRotation(*r.value, "V2.4 caller matrix: max|R^T R - I| <= 16u");
            worstDev = std::max(worstDev, odev);
        }
        ++cases;
    }
    GW("V2.5 caller matrices: wrong decisions", static_cast<double>(wrong), 0.0);
    std::printf("V2.5: %ld caller matrices, largest accepted deviation %.3g\n", cases, worstDev);
}

// V2.1, V2.2, V2.7 at the bottom of the doubles: rotations about subnormal points, applied to
// subnormal points (errors in units of 2^-1074, every difference exact).
void checkTransformsTiny(const RigidTransform3& A, const RigidTransform3& B, Point3 p, Point3 q)
{
    constexpr int s = 1074;
    const Result3<RigidTransform3> AB = compose(A, B);
    const Result3<RigidTransform3> Ai = inverse(A);
    if (!CHECK(AB.status == Status3::Ok && Ai.status == Status3::Ok))
        return;
    const Point3 bp = *apply(B, p).value, abp = *apply(A, bp).value, cp = *apply(*AB.value, p).value;
    const double X = maxAbs({p, bp, abp, cp, P(A.translation()), P(B.translation()), P(AB.value->translation())});
    GW("V2.1 compose(A,B)(p) - A(B(p)) <= 64u(|p|+|tA|+|tB|) + 2ulp(X) + 2^-1070", ddistScaled(cp, abp, s),
       64.0 * u * (vlenScaled(V(p), s) + vlenScaled(A.translation(), s) + vlenScaled(B.translation(), s)) +
           std::ldexp(2.0 * ulpOf(X), s) + 16.0);
    const Point3 ap = *apply(A, p).value, back = *apply(*Ai.value, ap).value;
    const double X2 = maxAbs({p, ap, back, P(A.translation()), P(Ai.value->translation())});
    GW("V2.2 inverse(T)(T(p)) - p <= 64u(|p|+|t|) + 2ulp(X) + 3*2^-1072", ddistScaled(back, p, s),
       64.0 * u * (vlenScaled(V(p), s) + vlenScaled(A.translation(), s)) + std::ldexp(2.0 * ulpOf(X2), s) + 6.0);
    const Point3 aq = *apply(A, q).value;
    const double X3 = maxAbs({p, q, ap, aq});
    const double dpq = ddistScaled(p, q, s);
    GW("V2.7 | |T(p)-T(q)| - |p-q| | <= 8u|p-q| + 6u(|p|+|q|) + 2ulp(X) + 2^-1071",
       std::fabs(ddistScaled(ap, aq, s) - dpq),
       8.0 * u * dpq + 6.0 * u * (vlenScaled(V(p), s) + vlenScaled(V(q), s)) + std::ldexp(2.0 * ulpOf(X3), s) + 8.0);
}

void t2Tiny(std::uint64_t seed, long count)
{
    // A fixed input: a rotation of 0.3 rad about (1, 2, 3) through the origin, the point
    // (3, -3, 3) 2^-1074.
    setCase("t2Tiny", seed, -1, "axis 1 2 3, angle 0x1.3333333333333p-2, p 3 -3 3 times 0x1p-1074");
    const RigidTransform3 R = *rotation3(Vector3{1, 2, 3}, 0x1.3333333333333p-2).value;
    checkTransformsTiny(R, R, Point3{0x3p-1074, -0x3p-1074, 0x3p-1074}, Point3{0x1p-1074, 0, -0x1p-1074});
    Rng rng(seed);
    for (long c = 0; c < count; ++c) {
        setCase("t2Tiny", seed, c);
        auto rot = [&rng, c]() {
            const Vector3 axis = c % 3 == 0 ? wildVector(rng) : randomVector(rng, rng.range(-30, 30));
            const double angle = rng.uniform(-8.0 * kPi, 8.0 * kPi);
            const Point3 about = c % 4 == 0 ? Point3{} : tinyPoint(rng);
            const Result3<RigidTransform3> r = rotation3(axis, angle, about);
            CHECK(r.status == Status3::Ok);
            return r.hasValue() ? *r.value : RigidTransform3();
        };
        const RigidTransform3 A = rot(), B = rot();
        const Point3 p = tinyPoint(rng), q = c % 2 == 0 ? p + V(tinyPoint(rng)) : tinyPoint(rng);
        setCase("t2Tiny", seed, c, "p " + hex({p.x, p.y, p.z}) + " q " + hex({q.x, q.y, q.z}));
        checkTransformsTiny(A, B, p, q);
    }
}

// V2.5: the deviation reported for any finite caller matrix, against the exact max |R^T R - I|
// (big integers): within 4u + 5u dev + 2^-1072, +infinity only where the exact deviation is
// within that bound of the largest double or beyond it, never NaN; the decisions exact.
void t2Deviation(std::uint64_t seed, long count)
{
    Rng rng(seed);
    long wrong = 0, cases = 0, overflowed = 0;
    for (long c = 0; c < count; ++c) {
        setCase("t2Deviation", seed, c);
        double m[9];
        const int mode = static_cast<int>(c % 5);
        if (mode == 0 || mode == 1) {
            // A rotation scaled by 2^k (deviation about 2^2k), or one perturbed in one entry.
            const RigidTransform3 R = randomRotation(rng, 0);
            const int k = mode == 0 ? rng.range(-600, 600) : 0;
            for (int i = 0; i < 9; ++i)
                m[i] = std::ldexp(R.rotation(i / 3, i % 3), k);
            if (mode == 1)
                m[rng.range(0, 8)] += std::ldexp(signedUnit(rng), -rng.range(1, 60));
        } else if (mode == 2) {
            for (double& x : m) {                       // any finite sizes
                const int e = rng.range(-1074, 1023);
                x = rng.coin(0.1) ? 0.0 : std::ldexp(rng.uniform(0.5, 1.0) * (rng.coin() ? 1 : -1), e);
            }
        } else if (mode == 3) {
            for (double& x : m)
                x = rng.uniform(-2.0, 2.0);
        } else {
            // Huge columns whose products overflow (case 4: 1e300 entries).
            const double big = std::ldexp(rng.uniform(0.5, 1.0), rng.range(500, 1023));
            const double v[9] = {big, -big, 0, big, big, 0, 0, 0, 1};
            for (int i = 0; i < 9; ++i)
                m[i] = c == 4 ? (i == 8 ? 1.0 : i == 2 || i == 5 || i >= 6 ? 0.0 : (i == 1 ? -1e300 : 1e300)) : v[i];
        }
        setCase("t2Deviation", seed, c, "matrix " + hex({m[0], m[1], m[2], m[3], m[4], m[5], m[6], m[7], m[8]}));
        double dev = -1.0;
        const Result3<RigidTransform3> r = rigidTransform3(m, Vector3{1, 2, 3}, &dev);
        // The exact entries of R^T R - I (columns of the row-major matrix).
        BigTerm e[6];
        long top = -100000;
        int n = 0;
        for (int i = 0; i < 3; ++i) {
            for (int j = i; j < 3; ++j) {
                std::vector<BigTerm> ts;
                for (int k = 0; k < 3; ++k)
                    ts.push_back(bigProduct({m[3 * k + i], m[3 * k + j]}));
                if (i == j)
                    ts.push_back(bigProduct({1.0}, -1));
                e[n] = bigSum(ts);
                top = std::max(top, bigExponent(e[n]));
                ++n;
            }
        }
        const long sc = std::max(top, 0L);
        DD exact(0.0);
        for (const BigTerm& t : e) {
            const DD x = fabs(bigToDD(t, sc));
            if (x > exact)
                exact = x;
        }
        const double allowance = std::ldexp(4.0 * u + 0x1p-1072, static_cast<int>(-sc));
        if (std::isnan(dev)) {
            ++wrong;
        } else if (std::isinf(dev)) {
            // Infinite only when the exact deviation is (nearly) beyond the doubles.
            const double ex = std::ldexp(static_cast<double>(exact), static_cast<int>(sc));
            wrong += ex >= std::numeric_limits<double>::max() * (1.0 - 8.0 * u) ? 0 : 1;
            ++overflowed;
        } else {
            const DD got(std::ldexp(dev, static_cast<int>(-sc)));
            const DD err = fabs(got - exact);
            GW("V2.5 reported deviation vs exact <= 4u + 5u dev + 2^-1072", static_cast<double>(err),
               allowance + 5.0 * u * static_cast<double>(exact));
        }
        // The decision (determinant sign exact; the deviation away from its rounding).
        std::vector<BigTerm> det;
        auto at = [&m](int i, int j) { return m[3 * i + j]; };
        det.push_back(bigProduct({at(0, 0), at(1, 1), at(2, 2)}));
        det.push_back(bigProduct({at(0, 0), at(1, 2), at(2, 1)}, -1));
        det.push_back(bigProduct({at(0, 1), at(1, 2), at(2, 0)}));
        det.push_back(bigProduct({at(0, 1), at(1, 0), at(2, 2)}, -1));
        det.push_back(bigProduct({at(0, 2), at(1, 0), at(2, 1)}));
        det.push_back(bigProduct({at(0, 2), at(1, 1), at(2, 0)}, -1));
        const int ds = bigSign(det);
        const double exactDev = std::ldexp(static_cast<double>(exact), static_cast<int>(sc));
        Reason3 why = Reason3::None;
        if (ds == 0)
            why = Reason3::CollinearAxes;
        else if (ds < 0)
            why = Reason3::LeftHanded;
        else if (exactDev > 0x1p-32 * (1.0 + 0x1p-20))
            why = Reason3::NotOrthonormal;
        else if (exactDev > 0x1p-32 * (1.0 - 0x1p-20))
            continue;
        wrong += (why == Reason3::None ? r.status == Status3::Ok && r.hasValue() : invalid(r, why)) ? 0 : 1;
        ++cases;
    }
    GW("V2.5 wild caller matrices: wrong deviations or decisions", static_cast<double>(wrong), 0.0);
    std::printf("V2.5: %ld wild caller matrices, %ld deviations beyond the doubles\n", cases, overflowed);
}

void t2RotationAccuracy(std::uint64_t seed, long count)
{
    Rng rng(seed);
    for (long c = 0; c < count; ++c) {
        const Vector3 axis = c % 3 == 0 ? wildVector(rng) : randomVector(rng, rng.range(-40, 40));
        const double angle = c % 7 == 0 ? std::ldexp(signedUnit(rng), -rng.range(1, 60)) : rng.uniform(-8.0 * kPi, 8.0 * kPi);
        setCase("t2RotationAccuracy", seed, c, "axis " + hex({axis.x, axis.y, axis.z}) + " angle " + hex({angle}));
        const Result3<RigidTransform3> r = rotation3(axis, angle);
        if (!CHECK(r.status == Status3::Ok))
            continue;
        // Reference: Rodrigues in DD with the DD unit axis and DD sine and cosine.
        const int e = std::ilogb(std::max({std::fabs(axis.x), std::fabs(axis.y), std::fabs(axis.z)}));
        const DV s{DD(std::ldexp(axis.x, -e)), DD(std::ldexp(axis.y, -e)), DD(std::ldexp(axis.z, -e))};
        const DD len = sqrt(ddot(s, s));
        const DD a[3] = {s.x / len, s.y / len, s.z / len};
        const DD th(angle);
        const DD cs = cos(th), sn = sin(th);
        const DD v = DD(1.0) - cs;
        double worst = 0.0;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                DD x = v * a[i] * a[j];
                if (i == j)
                    x = x + cs;
                const int k = 3 - i - j;
                if (i != j) {
                    const int sign = ((j - i + 3) % 3 == 1) ? -1 : 1;   // -s a_k above the diagonal (cyclic)
                    x = x + DD(static_cast<double>(sign)) * sn * a[k];
                }
                worst = std::max(worst, std::fabs(static_cast<double>(x - DD(r.value->rotation(i, j)))));
            }
        }
        GW("V2.6 rotation3 entries vs exact rotation <= 32u (|angle| <= 8pi)", worst, 32.0 * u);
    }
    // The right-hand rule: a quarter turn about +z takes x to y, about +x takes y to z.
    const Result3<RigidTransform3> qz = rotation3(Vector3{0, 0, 1}, kPi / 2);
    const Point3 xz = *apply(*qz.value, Point3{1, 0, 0}).value;
    CHECK(std::fabs(xz.x) <= 4.0 * u && std::fabs(xz.y - 1.0) <= 4.0 * u && xz.z == 0.0);
    const Result3<RigidTransform3> qx = rotation3(Vector3{2, 0, 0}, kPi / 2);
    const Point3 yx = *apply(*qx.value, Point3{0, 1, 0}).value;
    CHECK(std::fabs(yx.y) <= 4.0 * u && std::fabs(yx.z - 1.0) <= 4.0 * u && yx.x == 0.0);
    // About a point: the point stays (within the bound of V2.2's form).
    const Point3 about{3, -4, 5};
    const Result3<RigidTransform3> ra = rotation3(Vector3{1, 1, 1}, 1.0, about);
    CHECK(ddist(*apply(*ra.value, about).value, about) <= 64.0 * u * 2.0 * vlen(V(about)));
    // Translations move points only.
    const Result3<RigidTransform3> tr = translation3(Vector3{1, 2, 3});
    CHECK(*apply(*tr.value, Point3{1, 1, 1}).value == (Point3{2, 3, 4}));
    CHECK(*apply(*tr.value, Vector3{1, 1, 1}).value == (Vector3{1, 1, 1}));
}

// ---- V3: exact predicates against the integer oracle.

// A pool of coordinates that make exact zeros likely, plus extremes.
double poolValue(Rng& rng)
{
    static const double pool[] = {0.0, 1.0, -1.0, 2.0, 3.0, -3.0, 0.5, 0.1, -0.1, 1e-300, 0x1p-1074, -0x1p-1074,
                                  0x1p250, -0x1p250, 0x1p-250, 7.0, 0x1p1000, 0x1p-1000, 1.0 + 0x1p-52, 1.0 - 0x1p-53};
    if (rng.coin(0.7))
        return pool[rng.range(0, static_cast<int>(sizeof pool / sizeof pool[0]) - 1)];
    return std::ldexp(signedUnit(rng), rng.range(-60, 60));
}

double poolCoordinate(Rng& rng)
{
    for (;;) {
        const double v = poolValue(rng);
        if (std::fabs(v) <= 0x1p250)
            return v;
    }
}

Point3 poolPoint(Rng& rng) { return {poolCoordinate(rng), poolCoordinate(rng), poolCoordinate(rng)}; }

Vector3 poolVector(Rng& rng)
{
    Vector3 v;
    do {
        v = {poolValue(rng), poolValue(rng), poolValue(rng)};
    } while (v.x == 0.0 && v.y == 0.0 && v.z == 0.0);
    return v;
}

int oracleSide(Vector3 n, Point3 p, Point3 q)
{
    return bigSign({bigProduct({n.x, q.x}), bigProduct({n.y, q.y}), bigProduct({n.z, q.z}),
                    bigProduct({n.x, p.x}, -1), bigProduct({n.y, p.y}, -1), bigProduct({n.z, p.z}, -1)});
}

bool oracleCrossZero(Vector3 a, Vector3 b)
{
    return bigSign({bigProduct({a.y, b.z}), bigProduct({a.z, b.y}, -1)}) == 0 &&
           bigSign({bigProduct({a.z, b.x}), bigProduct({a.x, b.z}, -1)}) == 0 &&
           bigSign({bigProduct({a.x, b.y}), bigProduct({a.y, b.x}, -1)}) == 0;
}

int oracleDet(Vector3 a, Vector3 b, Vector3 c)
{
    return bigSign({bigProduct({a.x, b.y, c.z}), bigProduct({a.x, b.z, c.y}, -1), bigProduct({a.y, b.z, c.x}),
                    bigProduct({a.y, b.x, c.z}, -1), bigProduct({a.z, b.x, c.y}), bigProduct({a.z, b.y, c.x}, -1)});
}

// A point exactly on the plane through p with normal n, for small-integer data: q = p + w with
// n . w = 0 exactly (w = n x r for an integer r), then possibly one ulp off.
Point3 nearPlane(Rng& rng, Vector3 n, Point3 p)
{
    const Vector3 r{static_cast<double>(rng.range(-9, 9)), static_cast<double>(rng.range(-9, 9)),
                    static_cast<double>(rng.range(-9, 9))};
    Point3 q = p + cross(n, r);
    if (rng.coin(0.5)) {
        double* comp[3] = {&q.x, &q.y, &q.z};
        double& x = *comp[rng.range(0, 2)];
        x = std::nextafter(x, rng.coin() ? HUGE_VAL : -HUGE_VAL);
    }
    return q;
}

Vector3 smallIntegerVector(Rng& rng, int scaleExp)
{
    Vector3 v;
    do {
        v = {std::ldexp(static_cast<double>(rng.range(-5, 5)), scaleExp), std::ldexp(static_cast<double>(rng.range(-5, 5)), scaleExp),
             std::ldexp(static_cast<double>(rng.range(-5, 5)), scaleExp)};
    } while (v.x == 0.0 && v.y == 0.0 && v.z == 0.0);
    return v;
}

void t3Predicates(std::uint64_t seed, long count)
{
    Rng rng(seed);
    long wrongSide = 0, wrongStage = 0, wrongPlanes = 0, wrongLines = 0, wrongHint = 0, wrongHand = 0;
    long zeros = 0, coincident = 0, parallelCount = 0, inPlane = 0, collinear = 0, coplanar = 0;
    for (long c = 0; c < count; ++c) {
        setCase("t3Predicates", seed, c);
        // V3.1: side of a point.
        Vector3 n;
        Point3 p, q;
        if (c % 2 == 0) {
            n = poolVector(rng);
            p = poolPoint(rng);
            q = poolPoint(rng);
        } else {
            const int s = rng.range(-200, 200);
            n = smallIntegerVector(rng, rng.range(-1000, 1000));
            p = P(smallIntegerVector(rng, s));
            q = nearPlane(rng, smallIntegerVector(rng, s), p);
            // Re-aim: q on the plane of n through p.
            q = nearPlane(rng, n, p);
            if (std::fabs(q.x) > 0x1p250 || std::fabs(q.y) > 0x1p250 || std::fabs(q.z) > 0x1p250)
                q = p;
        }
        const int want = oracleSide(n, p, q);
        zeros += want == 0 ? 1 : 0;
        const Result3<int> s = sideOf(Plane3{p, n}, q);
        wrongSide += (s.hasValue() && *s.value == want) ? 0 : 1;
        // Each stage alone: the exact stage without the filter must agree as well.
        const detail3::Term3 ts[6] = {libTerm({n.x, q.x}), libTerm({n.y, q.y}), libTerm({n.z, q.z}),
                                      libTerm({n.x, p.x}, -1), libTerm({n.y, p.y}, -1), libTerm({n.z, p.z}, -1)};
        wrongStage += detail3::exactSign(ts, 6, false) == want ? 0 : 1;
        wrongStage += detail3::exactSign(ts, 6, true) == want ? 0 : 1;

        // V3.2: two planes. The second normal a multiple of the first (by a power of two, by 3,
        // negated) or random; the second point on the first plane or one ulp off.
        Vector3 n2 = n;
        const int pick = rng.range(0, 4);
        if (pick == 0)
            n2 = std::ldexp(1.0, rng.range(-30, 30)) * n;
        else if (pick == 1)
            n2 = -std::ldexp(1.0, rng.range(-30, 30)) * n;
        else if (pick == 2)
            n2 = 3.0 * n;
        else if (pick == 3)
            n2 = poolVector(rng);
        if (!std::isfinite(n2.x) || !std::isfinite(n2.y) || !std::isfinite(n2.z) || (n2.x == 0.0 && n2.y == 0.0 && n2.z == 0.0))
            n2 = n;
        const Point3 p2 = c % 2 == 1 ? nearPlane(rng, n, p) : poolPoint(rng);
        const Point3 p2c = (std::fabs(p2.x) <= 0x1p250 && std::fabs(p2.y) <= 0x1p250 && std::fabs(p2.z) <= 0x1p250) ? p2 : p;
        const Result3<PlaneRelation3> pr = relation(Plane3{p, n}, Plane3{p2c, n2});
        PlaneRelation3 expect = PlaneRelation3::Crossing;
        if (oracleCrossZero(n, n2)) {
            const int same = bigSign({bigProduct({n.x, n2.x}), bigProduct({n.y, n2.y}), bigProduct({n.z, n2.z})});
            const bool on = oracleSide(n2, p2c, p) == 0;
            expect = on ? (same > 0 ? PlaneRelation3::Coincident : PlaneRelation3::CoincidentOpposite)
                        : (same > 0 ? PlaneRelation3::Parallel : PlaneRelation3::AntiParallel);
            parallelCount += 1;
            coincident += on ? 1 : 0;
        }
        wrongPlanes += (pr.hasValue() && *pr.value == expect) ? 0 : 1;

        // V3.3: a line against the plane.
        const Point3 la = c % 3 == 0 ? q : poolPoint(rng);
        const Point3 lb = c % 3 == 0 ? nearPlane(rng, n, p) : (c % 3 == 1 ? la + std::ldexp(1.0, rng.range(-20, 20)) * cross(n, Vector3{1, 2, 3}) : poolPoint(rng));
        const bool lbOk = std::fabs(lb.x) <= 0x1p250 && std::fabs(lb.y) <= 0x1p250 && std::fabs(lb.z) <= 0x1p250;
        const Point3 lbc = lbOk ? lb : la;
        const int sa = oracleSide(n, p, la), sb = oracleSide(n, p, lbc);
        const int sd = oracleSide(n, la, lbc);
        LineRelation3 le;
        if (sa == 0 && sb == 0)
            le = LineRelation3::InPlane;
        else if (sd == 0)
            le = LineRelation3::Parallel;
        else if (sa * sb <= 0)
            le = LineRelation3::Crossing;
        else
            le = LineRelation3::Missing;
        inPlane += le == LineRelation3::InPlane ? 1 : 0;
        const Result3<LineRelation3> lr = relation(Line3{la, lbc}, Plane3{p, n});
        wrongLines += (lr.hasValue() && *lr.value == le) ? 0 : 1;

        // V3.4: a hint collinear with the normal.
        Vector3 h = pick == 4 ? poolVector(rng) : n2;
        if (rng.coin(0.3)) {
            h.y = std::nextafter(h.y, HUGE_VAL);
        }
        if (h.x == 0.0 && h.y == 0.0 && h.z == 0.0)
            h.x = 1.0;                    // -2^-1074 one ulp up is 0: not a direction (V3.6)
        const bool col = oracleCrossZero(n, h);
        collinear += col ? 1 : 0;
        const Result3<Frame3> fr = makeFrame(Point3{}, n, h);
        const bool refusedCollinear = fr.status == Status3::InvalidInput && fr.reason == Reason3::CollinearAxes;
        wrongHint += (refusedCollinear == col && fr.hasValue() == !col) ? 0 : 1;
        const Result3<bool> par = parallel(n, h);
        wrongHint += (par.hasValue() && *par.value == col) ? 0 : 1;

        // V3.5: handedness, also with an exactly coplanar third axis.
        const Vector3 a = poolVector(rng), b = poolVector(rng);
        Vector3 z = rng.coin(0.4) ? a + b : poolVector(rng);
        if (!std::isfinite(z.x) || !std::isfinite(z.y) || !std::isfinite(z.z))
            z = a;
        const int dw = oracleDet(a, b, z);
        coplanar += dw == 0 ? 1 : 0;
        const Result3<int> hd = handedness(a, b, z);
        wrongHand += (hd.hasValue() && *hd.value == dw) ? 0 : 1;
        const detail3::Term3 dt[6] = {libTerm({a.x, b.y, z.z}), libTerm({a.x, b.z, z.y}, -1), libTerm({a.y, b.z, z.x}),
                                      libTerm({a.y, b.x, z.z}, -1), libTerm({a.z, b.x, z.y}), libTerm({a.z, b.y, z.x}, -1)};
        wrongStage += detail3::exactSign(dt, 6, false) == dw ? 0 : 1;
        if (!(z.x == 0.0 && z.y == 0.0 && z.z == 0.0)) {
            const Result3<Frame3> f3 = makeFrame(Point3{}, a, b, z);
            if (dw == 0)
                wrongHand += (f3.status == Status3::InvalidInput && f3.reason == Reason3::CollinearAxes) ? 0 : 1;
            else if (dw < 0)
                wrongHand += (f3.status == Status3::InvalidInput && f3.reason == Reason3::LeftHanded) ? 0 : 1;
        }
    }
    GW("V3.1 sideOf: wrong answers", static_cast<double>(wrongSide), 0.0);
    GW("V3.1 stages (filter, exact alone): wrong answers", static_cast<double>(wrongStage), 0.0);
    GW("V3.2 plane relations: wrong answers", static_cast<double>(wrongPlanes), 0.0);
    GW("V3.3 line against plane: wrong answers", static_cast<double>(wrongLines), 0.0);
    GW("V3.4 collinear hint: wrong answers", static_cast<double>(wrongHint), 0.0);
    GW("V3.5 handedness: wrong answers", static_cast<double>(wrongHand), 0.0);
    std::printf("V3: %ld cases; exact zeros: %ld sides, %ld parallel planes (%ld coincident), %ld lines in plane, "
                "%ld collinear hints, %ld coplanar triples\n",
                count, zeros, parallelCount, coincident, inPlane, collinear, coplanar);
    CHECK(zeros > 0 && parallelCount > 0 && coincident > 0 && inPlane > 0 && collinear > 0 && coplanar > 0);

    // A three-axis frame: right-handed orthonormal axes accepted; skewed beyond 2^-32 refused.
    const Result3<Frame3> good = makeFrame(Point3{1, 2, 3}, Vector3{2, 0, 0}, Vector3{0, 3, 0}, Vector3{0, 0, 5});
    CHECK(good.status == Status3::Ok && good.value->xAxis() == (Vector3{1, 0, 0}) && good.value->zAxis() == (Vector3{0, 0, 1}));
    const Result3<Frame3> skew = makeFrame(Point3{}, Vector3{1, 0x1p-30, 0}, Vector3{0, 1, 0}, Vector3{0, 0, 1});
    CHECK(skew.status == Status3::InvalidInput && skew.reason == Reason3::NotOrthonormal);
    const Result3<Frame3> slight = makeFrame(Point3{}, Vector3{1, 0x1p-34, 0}, Vector3{0, 1, 0}, Vector3{0, 0, 1});
    CHECK(slight.status == Status3::Ok);
    // Frames from (0,0,1) and (0,0,2) are equal.
    CHECK(frameOrDie(Point3{1, 1, 1}, Vector3{0, 0, 1}, Vector3{1, 0, 0}) == frameOrDie(Point3{1, 1, 1}, Vector3{0, 0, 2}, Vector3{3, 0, 1}));
}

void t3Zero()
{
    setCase("t3Zero", 0, 0);
    long wrong = 0;
    const double nan = std::numeric_limits<double>::quiet_NaN(), inf = HUGE_VAL;
    const Vector3 bad[] = {{0, 0, 0}, {nan, 0, 1}, {0, inf, 0}, {-inf, 1, 1}};
    for (const Vector3& v : bad) {
        const Reason3 why = (v.x == 0.0 && v.y == 0.0 && v.z == 0.0) ? Reason3::ZeroVector : Reason3::NonFinite;
        auto refusedAs = [&](const Result3Info& r, bool has) { return r.status == Status3::InvalidInput && r.reason == why && !has; };
        { const auto r = unitVector(v); wrong += refusedAs(r, r.hasValue()) ? 0 : 1; }
        { const auto r = parallel(v, Vector3{1, 0, 0}); wrong += refusedAs(r, r.hasValue()) ? 0 : 1; }
        { const auto r = makeFrame(Point3{}, v, Vector3{1, 0, 0}); wrong += refusedAs(r, r.hasValue()) ? 0 : 1; }
        { const auto r = makeFrame(Point3{}, Vector3{0, 0, 1}, v); wrong += refusedAs(r, r.hasValue()) ? 0 : 1; }
        { const auto r = sideOf(Plane3{Point3{}, v}, Point3{}); wrong += refusedAs(r, r.hasValue()) ? 0 : 1; }
        { const auto r = signedDistance(Plane3{Point3{}, v}, Point3{}); wrong += refusedAs(r, r.hasValue()) ? 0 : 1; }
        { const auto r = rotation3(v, 1.0); wrong += refusedAs(r, r.hasValue()) ? 0 : 1; }
    }
    GW("V3.6 zero and non-finite vectors: not refused", static_cast<double>(wrong), 0.0);
}

// ---- V4: norms.

void t4Norms(std::uint64_t seed, long count)
{
    Rng rng(seed);
    for (long c = 0; c < count; ++c) {
        const Vector3 v = c % 2 == 0 ? wildVector(rng) : randomVector(rng, rng.range(-1070, 1020));
        setCase("t4Norms", seed, c, "v " + hex({v.x, v.y, v.z}));
        const double exact = dnorm(dv(v));   // DD after scaling
        // dnorm itself rounds to double at the end; the error measured against a DD value:
        const int e = std::ilogb(std::max({std::fabs(v.x), std::fabs(v.y), std::fabs(v.z)}));
        const DV s{DD(std::ldexp(v.x, -e)), DD(std::ldexp(v.y, -e)), DD(std::ldexp(v.z, -e))};
        const DD ns = sqrt(ddot(s, s));
        const double n = norm(v);
        // In units of 2^e (DD holds the scaled values; 2^-1075 is below the doubles).
        const DD errScaled = fabs(DD(std::ldexp(n, -e)) - ns);
        const double boundScaled = 3.0 * u * static_cast<double>(ns) + std::ldexp(1.0, std::max(-2000, -1075 - e));
        if (std::ldexp(static_cast<double>(ns), e) >= 0x1p-1022)
            GW("V4.1 norm, |v| normal: relative error <= 3u", static_cast<double>(errScaled / ns), 3.0 * u);
        else
            GW("V4.1 norm, |v| below 2^-1022: |error| / (3u|v| + 2^-1075)", static_cast<double>(errScaled) / boundScaled, 1.0);
        (void)exact;
        const Result3<Vector3> uv = unitVector(v);
        if (!CHECK(uv.status == Status3::Ok))
            continue;
        const DD len = sqrt(ddot(dv(*uv.value), dv(*uv.value)));
        GW("V4.2 | |unitVector(v)| - 1 | <= 4u", std::fabs(static_cast<double>(len - DD(1.0))), 4.0 * u);
        GW("V4.3 direction of unitVector(v) <= 2u (rad)", dangle(dv(*uv.value), s), 2.0 * u);
        // V4.4: distance.
        const Point3 a = randomPoint(rng, Point3{}, rng.range(-1000, 249));
        const Point3 b = c % 3 == 0 ? randomPoint(rng, a, std::ilogb(std::fabs(a.x) + 0x1p-1074) - rng.range(0, 60))
                                    : randomPoint(rng, Point3{}, rng.range(-1000, 249));
        if (!(std::fabs(b.x) <= 0x1p250 && std::fabs(b.y) <= 0x1p250 && std::fabs(b.z) <= 0x1p250))
            continue;
        const double dref = ddist(a, b);
        setCase("t4Norms", seed, c, "v " + hex({v.x, v.y, v.z}) + " a " + hex({a.x, a.y, a.z}) + " b " + hex({b.x, b.y, b.z}));
        {
            const DV dd{diff(a.x, b.x), diff(a.y, b.y), diff(a.z, b.z)};
            const double big = std::max({std::fabs(dd.x.hi), std::fabs(dd.y.hi), std::fabs(dd.z.hi)});
            if (big > 0.0) {
                const int ed = std::ilogb(big);
                const DV ds{ldexp(dd.x, -ed), ldexp(dd.y, -ed), ldexp(dd.z, -ed)};
                const DD ref = sqrt(ddot(ds, ds));
                const DD got(std::ldexp(distance(a, b), -ed));
                const double boundScaled = 4.0 * u * static_cast<double>(ref) + std::ldexp(1.0, std::max(-2000, -1075 - ed));
                if (std::ldexp(static_cast<double>(ref), ed) >= 0x1p-1022)
                    GW("V4.4 distance, normal: relative error <= 4u", static_cast<double>(fabs(got - ref) / ref), 4.0 * u);
                else
                    GW("V4.4 distance, below 2^-1022: |error| / (4u|a-b| + 2^-1075)",
                       static_cast<double>(fabs(got - ref)) / boundScaled, 1.0);
            }
        }
        // V4.5: signed distance to a plane.
        const Vector3 n2 = c % 2 == 0 ? wildVector(rng) : randomVector(rng, 0);
        setCase("t4Norms", seed, c, "plane point " + hex({a.x, a.y, a.z}) + " normal " + hex({n2.x, n2.y, n2.z}) + " q " + hex({b.x, b.y, b.z}));
        const Result3<double> sd = signedDistance(Plane3{a, n2}, b);
        if (!CHECK(sd.status == Status3::Ok))
            continue;
        const int en = std::ilogb(std::max({std::fabs(n2.x), std::fabs(n2.y), std::fabs(n2.z)}));
        const DV ns2{DD(std::ldexp(n2.x, -en)), DD(std::ldexp(n2.y, -en)), DD(std::ldexp(n2.z, -en))};
        const DD nl = sqrt(ddot(ns2, ns2));
        const DV d{diff(b.x, a.x), diff(b.y, a.y), diff(b.z, a.z)};
        const DD ref = ddot(ns2, d) / nl;
        GW("V4.5 signedDistance <= 11u|q-p| + 2^-1070", std::fabs(static_cast<double>(DD(*sd.value) - ref)),
                  11.0 * u * dref + 0x1p-1070);
        // Its sign agrees with the exact side wherever the distance exceeds the bound.
        const Result3<int> side = sideOf(Plane3{a, n2}, b);
        if (std::fabs(static_cast<double>(ref)) > 11.0 * u * dref + 0x1p-1070)
            CHECK((*sd.value > 0.0 ? 1 : -1) == *side.value);
    }
}

// V4.6: exact sums of products in the form of a volume: areas times exact thicknesses.
void t4Volumes(std::uint64_t seed, long count)
{
    Rng rng(seed);
    for (long c = 0; c < count; ++c) {
        setCase("t4Volumes", seed, c);
        std::vector<detail3::Term3> ts;
        std::vector<BigTerm> bs;
        const int slabs = rng.range(1, 10);
        for (int i = 0; i < slabs; ++i) {
            double area, lo, hi;
            const int mode = rng.range(0, 5);
            if (mode == 0) {
                area = std::ldexp(rng.uniform(0.5, 1.0), 502);        // the largest areas
                lo = std::ldexp(signedUnit(rng), 250);
                hi = lo + std::ldexp(rng.uniform(0.5, 1.0), 250);
            } else if (mode == 1) {
                area = std::ldexp(static_cast<double>(rng.range(1, 1000)), -1074);   // subnormal areas
                lo = signedUnit(rng);
                hi = std::nextafter(lo, HUGE_VAL);                     // a slab one ulp thick
            } else if (mode == 2) {
                area = std::ldexp(rng.uniform(0.5, 1.0), -500);
                lo = std::ldexp(signedUnit(rng), -250);
                hi = std::nextafter(lo, HUGE_VAL);
            } else if (mode == 3) {
                area = std::ldexp(rng.uniform(0.5, 1.0), -1000);       // volumes below 2^-1022
                lo = signedUnit(rng);
                hi = lo + std::ldexp(rng.uniform(0.5, 1.0), -rng.range(20, 70));
            } else {
                area = std::ldexp(rng.uniform(0.5, 1.0), rng.range(-200, 200));
                lo = std::ldexp(signedUnit(rng), rng.range(-100, 100));
                hi = lo + std::ldexp(rng.uniform(0.1, 1.0), rng.range(-100, 100));
            }
            if (!(hi > lo))
                hi = std::nextafter(lo, HUGE_VAL);
            const int sign = rng.coin(0.8) ? 1 : -1;   // holes and cancellation
            ts.push_back(libTerm({area, hi}, sign));
            ts.push_back(libTerm({area, lo}, -sign));
            bs.push_back(bigProduct({area, hi}, sign));
            bs.push_back(bigProduct({area, lo}, -sign));
        }
        const double v = detail3::roundedSum(ts.data(), static_cast<int>(ts.size()));
        const BigTerm exact = bigSum(bs);
        // Compare in the exponent of the exact value: (v - V) as a big integer.
        std::vector<BigTerm> d = bs;
        for (BigTerm& t : d)
            t.v.neg = !t.v.neg;
        if (v != 0.0)
            d.push_back(bigProduct({v}));
        const BigTerm err = bigSum(d);
        // Both scaled by a common power of two, so that DD holds them; the allowance 2^-1075
        // scaled with them (0 where it is far below 2^-53 |V|).
        const long top = std::max({bigExponent(exact), bigExponent(err), -1100L});
        const DD evDD = fabs(bigToDD(err, top)), vvDD = fabs(bigToDD(exact, top));
        const double ev = static_cast<double>(evDD);
        const double vv = static_cast<double>(vvDD);
        const double allowance = std::ldexp(1.0, static_cast<int>(std::max(-2000L, -1075L - top)));
        const double denom = 0x1p-53 * vv + allowance;
        const bool normal = vv > 0.0 && std::ilogb(vv) + top >= -1022;
        if (normal)
            // The ratio in DD: correct rounding reaches 2^-53 |V| in the limit, and two rounded
            // doubles divided could show it above.
            GW("V4.6 volume products, V normal: |error| / (2^-53 |V|)", static_cast<double>(ldexp(evDD, 53) / vvDD), 1.0);
        else
            GW("V4.6 volume products, V below 2^-1022: |error| / (2^-53|V| + 2^-1075)", ev == 0.0 ? 0.0 : ev / denom, 1.0);
        CHECK(std::isfinite(v));
    }
    // Correct rounding where only bits far below the 64 the evaluator keeps decide: m + ulp(m)/2
    // + d with m of even last bit is a tie broken upward by d > 0 (to the next double) and
    // downward by d < 0 (to m). Without the sticky bit the first rounds to even, down.
    long wrongRounding = 0;
    for (long c = 0; c < count; ++c) {
        setCase("t4Volumes sticky", seed, c);
        const int k = rng.range(-900, 900);
        double m = std::ldexp(rng.uniform(1.0, 2.0), k);
        std::uint64_t bits = 0;
        std::memcpy(&bits, &m, sizeof bits);
        bits &= ~std::uint64_t{1};                         // an even last bit
        std::memcpy(&m, &bits, sizeof bits);
        const double half = std::ldexp(1.0, k - 53);
        const double d = std::ldexp(1.0, k - 53 - rng.range(12, std::min(500, k + 1074 - 53)));
        const int sign = rng.coin() ? 1 : -1;
        const detail3::Term3 up[3] = {libTerm({m}, sign), libTerm({half}, sign), libTerm({d}, sign)};
        const detail3::Term3 down[3] = {libTerm({m}, sign), libTerm({half}, sign), libTerm({d}, -sign)};
        const double next = std::nextafter(m, HUGE_VAL);
        wrongRounding += detail3::roundedSum(up, 3) == sign * next ? 0 : 1;
        wrongRounding += detail3::roundedSum(down, 3) == sign * m ? 0 : 1;
    }
    GW("V4.6 correct rounding of ties broken below the 64 kept bits: wrong", static_cast<double>(wrongRounding), 0.0);
}

// ---- V5: the result.


void t5Discipline()
{
    setCase("t5Discipline", 0, 0);
    long wrong = 0;
    // A default Result3 holds no value and does not claim success.
    const Result3<int> def;
    wrong += (def.status != Status3::Ok && !def.hasValue()) ? 0 : 1;
    // A valid empty result: Ok, a value, empty.
    const Result3<Box3> empty = bounds3(std::vector<Point3>{});
    wrong += (empty.status == Status3::Ok && empty.hasValue() && empty.value->empty()) ? 0 : 1;
    // A deliberately invalid request: InvalidInput, no value.
    const double nan = std::numeric_limits<double>::quiet_NaN();
    wrong += invalid(bounds3(std::vector<Point3>{Point3{nan, 0, 0}}), Reason3::NonFinite) ? 0 : 1;
    wrong += invalid(bounds3(std::vector<Point3>{Point3{0x1p251, 0, 0}}), Reason3::OutsideDomain) ? 0 : 1;
    // The two are distinguishable by status alone.
    CHECK(empty.status != bounds3(std::vector<Point3>{Point3{nan, 0, 0}}).status);
    // The domain edge: 2^250 in, the next double out, for every entry point taking a point.
    const Point3 edge{0x1p250, -0x1p250, 0x1p250}, beyond{std::nextafter(0x1p250, HUGE_VAL), 0, 0};
    const Frame3 world;
    wrong += lift(world, edge).status == Status3::Ok ? 0 : 1;
    wrong += invalid(lift(world, beyond), Reason3::OutsideDomain) ? 0 : 1;
    wrong += invalid(project(world, beyond), Reason3::OutsideDomain) ? 0 : 1;
    wrong += invalid(apply(RigidTransform3(), beyond), Reason3::OutsideDomain) ? 0 : 1;
    wrong += invalid(sideOf(Plane3{beyond, Vector3{0, 0, 1}}, Point3{}), Reason3::OutsideDomain) ? 0 : 1;
    wrong += invalid(sideOf(Plane3{Point3{}, Vector3{0, 0, 1}}, beyond), Reason3::OutsideDomain) ? 0 : 1;
    wrong += invalid(signedDistance(Plane3{Point3{}, Vector3{0, 0, 1}}, beyond), Reason3::OutsideDomain) ? 0 : 1;
    wrong += invalid(relation(Line3{Point3{}, beyond}, Plane3{Point3{}, Vector3{0, 0, 1}}), Reason3::OutsideDomain) ? 0 : 1;
    wrong += invalid(relation(Plane3{Point3{}, Vector3{0, 0, 1}}, Plane3{beyond, Vector3{0, 0, 1}}), Reason3::OutsideDomain) ? 0 : 1;
    wrong += invalid(makeFrame(beyond, Vector3{0, 0, 1}, Vector3{1, 0, 0}), Reason3::OutsideDomain) ? 0 : 1;
    wrong += invalid(translation3(Vector3{0x1p251, 0, 0}), Reason3::OutsideDomain) ? 0 : 1;
    wrong += invalid(rotation3(Vector3{0, 0, 1}, nan), Reason3::NonFinite) ? 0 : 1;
    wrong += invalid(rotation3(Vector3{0, 0, 1}, 1.0, beyond), Reason3::OutsideDomain) ? 0 : 1;
    // A result that would leave the domain is refused, not rounded into it.
    const Frame3 far = frameOrDie(edge, Vector3{0, 0, 1}, Vector3{1, 0, 0});
    wrong += invalid(lift(far, Point3{0x1p250, 0, 0}), Reason3::OutsideDomain) ? 0 : 1;
    const RigidTransform3 big = *translation3(Vector3{0x1p250, 0, 0}).value;
    wrong += invalid(compose(big, big), Reason3::OutsideDomain) ? 0 : 1;
    wrong += invalid(apply(big, Point3{0x1p250, 0, 0}), Reason3::OutsideDomain) ? 0 : 1;
    // A valid answer that is "nothing": a line that misses a plane is Ok (Missing), not an error.
    const Result3<LineRelation3> miss = relation(Line3{Point3{0, 0, 1}, Point3{1, 1, 2}}, Plane3{Point3{}, Vector3{0, 0, 1}});
    wrong += (miss.status == Status3::Ok && miss.hasValue() && *miss.value == LineRelation3::Missing) ? 0 : 1;
    // Texts exist for every status and reason.
    for (int s = 0; s <= static_cast<int>(Status3::ResourceLimit); ++s)
        wrong += std::string(statusText(static_cast<Status3>(s))) == "?" ? 1 : 0;
    for (int r = 0; r <= static_cast<int>(Reason3::NestedInvalidInput); ++r)
        wrong += std::string(reasonText(static_cast<Reason3>(r))) == "?" ? 1 : 0;
    // Limits3 and Options3 defaults.
    const Limits3 lim;
    wrong += (lim.segments == 0 && lim.turns == 0 && lim.contacts == 0 && lim.slabs == 0 && lim.bytes == 0) ? 0 : 1;
    wrong += Options3().eps == 0.0 ? 0 : 1;
    GW("V5.1 invalid requests and valid empty results: wrong statuses", static_cast<double>(wrong), 0.0);
}

void t5Nested()
{
    setCase("t5Nested", 0, 0);
    long wrong = 0;
    // Real planar operations: a union of two rectangles (Ok) and its report.
    Report rep;
    const Region a = makeRegion(rect(0, 0, 2, 2));
    const Region b = makeRegion(rect(1, 1, 3, 3));
    const Region uni = unite(a, b, Options(), &rep);
    CHECK(uni.status() == Status::Ok);
    Result3<int> r;
    r.status = Status3::Ok;
    r.value = 7;
    wrong += detail3::absorb(r, rep, 0, -1) ? 0 : 1;
    wrong += (r.status == Status3::Ok && r.hasValue() && r.nested.size() == 1 && r.nested[0].slab == 0) ? 0 : 1;
    // A repaired report: the result becomes Repaired, the value stays, counters are summed.
    Report repaired;
    repaired.status = Status::Repaired;
    repaired.chordedArcs = 3;
    repaired.chordEdges = 5;
    repaired.attempt = 1;
    repaired.eps = 0x1p-30;
    repaired.bias = 0.25;
    repaired.maxWeld = 0x1p-40;
    repaired.fanTies = 7;
    repaired.kernelResiduals = 11;
    repaired.droppedSlivers = 13;
    repaired.bypassedContours = 17;
    repaired.doubtfulFaces = 19;
    repaired.rejectedEdges = 23;
    wrong += detail3::absorb(r, repaired, 1, 2) ? 0 : 1;
    wrong += (r.status == Status3::Repaired && r.hasValue()) ? 0 : 1;
    wrong += (r.totals.status == Status::Repaired && r.totals.chordedArcs == 3 + rep.chordedArcs &&
              r.totals.chordEdges == 5 + rep.chordEdges && r.totals.attempt == 1 && r.totals.eps == std::max(rep.eps, 0x1p-30)) ? 0 : 1;
    wrong += (r.nested.size() == 2 && r.nested[1].slab == 1 && r.nested[1].operation == 2 && r.nested[1].report.chordedArcs == 3) ? 0 : 1;
    // A fallback is refused before use: NumericFailure, NestedFallback, the slab named, no value.
    Report fb;
    fb.status = Status::Fallback;
    fb.eps = 0x1p-31;
    fb.bias = 0.125;
    fb.attempt = 3;
    fb.maxWeld = 0x1p-41;
    fb.chordedArcs = 1;
    fb.chordEdges = 2;
    fb.fanTies = 4;
    fb.kernelResiduals = 8;
    fb.droppedSlivers = 16;
    fb.bypassedContours = 32;
    fb.doubtfulFaces = 64;
    fb.rejectedEdges = 128;
    wrong += detail3::absorb(r, fb, 4, 5) ? 1 : 0;
    // Every counter summed over the three reports, eps, bias, attempt and maxWeld the largest.
    {
        const Report& t = r.totals;
        wrong += (t.chordedArcs == rep.chordedArcs + 3 + 1 && t.chordEdges == rep.chordEdges + 5 + 2 &&
                  t.fanTies == rep.fanTies + 7 + 4 && t.kernelResiduals == rep.kernelResiduals + 11 + 8 &&
                  t.droppedSlivers == rep.droppedSlivers + 13 + 16 && t.bypassedContours == rep.bypassedContours + 17 + 32 &&
                  t.doubtfulFaces == rep.doubtfulFaces + 19 + 64 && t.rejectedEdges == rep.rejectedEdges + 23 + 128) ? 0 : 1;
        wrong += (t.eps == std::max({rep.eps, 0x1p-30, 0x1p-31}) && t.bias == std::max({rep.bias, 0.25, 0.125}) &&
                  t.attempt == std::max({rep.attempt, 1, 3}) && t.maxWeld == std::max({rep.maxWeld, 0x1p-40, 0x1p-41})) ? 0 : 1;
    }
    wrong += (r.status == Status3::NumericFailure && r.reason == Reason3::NestedFallback && r.slab == 4 &&
              r.operation == 5 && !r.hasValue() && r.nested.size() == 3 && r.totals.status == Status::Fallback) ? 0 : 1;
    // A later report is still kept, the first failure stays.
    Report iv;
    iv.status = Status::InvalidInput;
    wrong += detail3::absorb(r, iv, 6, 7) ? 1 : 0;
    wrong += (r.reason == Reason3::NestedFallback && r.slab == 4 && r.nested.size() == 4 && r.totals.status == Status::InvalidInput) ? 0 : 1;
    GW("V5.3 nested reports: wrong handling", static_cast<double>(wrong), 0.0);

    long wrong4 = 0;
    // V5.4: the planar domain is checked first; an input outside it is PlanarDomain.
    Result3<int> s;
    s.status = Status3::Ok;
    s.value = 1;
    const Path tooBig = rect(0, 0, 0x1p251, 1);
    if (!inDomain(tooBig))
        detail3::refusePlanar(s, 3, 0);
    wrong4 += (s.status == Status3::InvalidInput && s.reason == Reason3::PlanarDomain && s.slab == 3 && !s.hasValue() && s.nested.empty()) ? 0 : 1;
    // An input inside the domain that a planar operation still refuses is a library defect.
    Result3<int> d;
    d.status = Status3::Ok;
    d.value = 1;
    const Path fine = rect(0, 0, 1, 1);
    CHECK(inDomain(fine));
    wrong4 += detail3::absorb(d, iv, 2, 9) ? 1 : 0;
    wrong4 += (d.status == Status3::NumericFailure && d.reason == Reason3::NestedInvalidInput && d.slab == 2 && d.operation == 9 && !d.hasValue()) ? 0 : 1;
    GW("V5.4 planar domain and nested InvalidInput: wrong handling", static_cast<double>(wrong4), 0.0);
}

// The outputs of a fixed set of calls, as doubles (for determinism, scaling and threads).
std::vector<double> workload(std::uint64_t seed, int scaleExp)
{
    Rng rng(seed);
    std::vector<double> out;
    const double s = std::ldexp(1.0, scaleExp);
    for (int c = 0; c < 200; ++c) {
        const Point3 o = Point3{} + s * randomVector(rng, 10);
        const Vector3 n = randomVector(rng, 0), h = randomVector(rng, 0);
        const Result3<Frame3> f = makeFrame(o, n, h);
        if (!f.hasValue())
            continue;
        const Point3 p = Point3{} + s * randomVector(rng, 12);
        const Point3 l = *project(*f.value, p).value;
        const Point3 w = *lift(*f.value, l).value;
        const RigidTransform3 A = *rotation3(randomVector(rng, 0), rng.uniform(-3.0, 3.0), Point3{} + s * randomVector(rng, 5)).value;
        const RigidTransform3 B = *compose(A, f.value->toWorld()).value;
        const Point3 bp = *apply(B, p).value;
        const RigidTransform3 Bi = *inverse(B).value;
        const double sd = *signedDistance(Plane3{o, n}, p).value;
        // Decisions only the exact integer stage makes: a point exactly on a plane of integer
        // data (q = a + n x r), and two coincident planes.
        auto integer = [&rng]() { return static_cast<double>(rng.range(-1000000, 1000000)); };
        const Vector3 ni{integer(), integer(), integer() + 0.5}, ri{integer(), integer(), integer()};
        const Point3 ai = Point3{} + s * Vector3{integer(), integer(), integer()};
        const Point3 qi = ai + s * cross(ni, ri);
        const double onPlane = static_cast<double>(*sideOf(Plane3{ai, ni}, qi).value);
        const double coincident = static_cast<double>(*relation(Plane3{ai, ni}, Plane3{qi, -2.0 * ni}).value);
        for (double v : {l.x, l.y, l.z, w.x, w.y, w.z, bp.x, bp.y, bp.z, Bi.translation().x, Bi.translation().y, sd,
                         f.value->xAxis().x, f.value->yAxis().z, B.rotation(1, 2), static_cast<double>(*sideOf(Plane3{o, n}, p).value),
                         onPlane, coincident})
            out.push_back(v);
    }
    return out;
}

void t5Determinism(std::uint64_t seed)
{
    setCase("t5Determinism", seed, 0);
    const std::vector<double> a = workload(seed, 0), b = workload(seed, 0);
    long diffs = 0;
    for (std::size_t i = 0; i < a.size(); ++i)
        diffs += (i < b.size() && std::memcmp(&a[i], &b[i], sizeof(double)) == 0) ? 0 : 1;
    for (std::size_t i = 16; i < a.size(); i += 18)
        diffs += (a[i] == 0.0 && a[i + 1] == static_cast<double>(PlaneRelation3::CoincidentOpposite)) ? 0 : 1;
    GW("V5.2 determinism: differing bits", static_cast<double>(diffs + (a.size() == b.size() ? 0 : 1)), 0.0);

    // V5.5: scaling every coordinate by 2^k scales every length output by 2^k exactly; axes,
    // rotations and sides are unchanged.
    long inexact = 0;
    for (int k : {-300, -37, 1, 13, 200}) {
        const std::vector<double> sc = workload(seed, k);
        if (sc.size() != a.size()) {
            ++inexact;
            continue;
        }
        for (std::size_t i = 0; i < a.size(); ++i) {
            const std::size_t slot = i % 18;
            const bool length = slot <= 11;
            const double want = length ? std::ldexp(a[i], k) : a[i];
            inexact += sc[i] == want ? 0 : 1;
        }
    }
    GW("V5.5 power-of-two scaling: inexact outputs", static_cast<double>(inexact), 0.0);
}

void t5Threads(std::uint64_t seed)
{
    setCase("t5Threads", seed, 0);
    const std::vector<double> one = workload(seed, 3);
    std::vector<std::vector<double>> results(8);
    std::vector<std::thread> threads;
    for (int t = 0; t < 8; ++t)
        threads.emplace_back([&results, t, seed]() {
            for (int rep = 0; rep < 5; ++rep)
                results[static_cast<std::size_t>(t)] = workload(seed, 3);
        });
    for (std::thread& t : threads)
        t.join();
    long diffs = 0;
    for (const std::vector<double>& r : results) {
        diffs += r.size() == one.size() ? 0 : 1;
        for (std::size_t i = 0; i < r.size() && i < one.size(); ++i)
            diffs += std::memcmp(&r[i], &one[i], sizeof(double)) == 0 ? 0 : 1;
    }
    GW("V5.6 8 threads vs one: differing bits", static_cast<double>(diffs), 0.0);
}

// ---- V5.7: the tolerances.

void t5Tolerances(std::uint64_t seed, long count)
{
    Rng rng(seed);
    long wrong = 0;
    for (long c = 0; c < count; ++c) {
        setCase("t5Tolerances", seed, c);
        const int e = rng.range(-240, 240);
        const Point3 a = randomPoint(rng, Point3{}, e + rng.range(0, 8));
        const Point3 b = c % 4 == 0 ? a + Vector3{std::ldexp(1.0, e), 0, 0} : randomPoint(rng, Point3{}, e);
        const Box3 box = boxOf({a, b});
        const Result3<double> epsR = tolerance3(box), floorR = minTolerance3(box);
        if (!CHECK(epsR.status == Status3::Ok && floorR.status == Status3::Ok))
            continue;
        const double eps = *epsR.value, floor = *floorR.value;
        // M from DD (exact enough away from powers of two; the library decides those exactly).
        const int k = halfDiagonalExponent(box);
        const double X = maxAbs({a, b});
        const int grid = std::ilogb(X) - 47;
        const double want = std::ldexp(1.0, std::max({k - 32, grid, -1018}));
        const double wantFloor = std::ldexp(1.0, std::max({k - 36, grid, -1022}));
        wrong += (eps == want && floor == wantFloor) ? 0 : 1;
        const Result3<Tolerance3> t = tolerances3(box);
        wrong += (t.status == Status3::Ok && t.value->length == eps &&
                  t.value->angle == std::min(std::ldexp(1.0, -32), 0x1p-16) && t.value->parameter == 0.0) ? 0 : 1;
        // A caller eps: honoured down to the floor; the angle follows from max(eps, M 2^-36).
        const double callerEps = std::ldexp(1.0, std::max(k - rng.range(20, 40), -250));   // the domain: >= 2^-250
        Options3 opt;
        opt.eps = callerEps;
        const Result3<Tolerance3> tc = tolerances3(box, opt);
        const double M = std::ldexp(1.0, k);
        wrong += (tc.status == Status3::Ok && tc.value->length == std::max(callerEps, floor) &&
                  tc.value->angle == std::min(std::max(callerEps, std::ldexp(1.0, k - 36)) / M, 0x1p-16)) ? 0 : 1;
    }
    // A box at a power of two: the half diagonal decided exactly.
    {
        auto value = [](const Result3<double>& r) { return r.status == Status3::Ok && r.hasValue() ? *r.value : -1.0; };
        const Box3 unit{0, 0, 0, 2, 0, 0};                      // half diagonal exactly 1: M = 1
        wrong += value(tolerance3(unit)) == 0x1p-32 ? 0 : 1;
        const Box3 above{0, 0, 0, 2, 0x1p-500, 0};               // just above 1: M = 2
        wrong += value(tolerance3(above)) == 0x1p-31 ? 0 : 1;
        // A valid box without an extent: Ok with 0 (one point, empty).
        const Box3 point{1, 2, 3, 1, 2, 3};
        wrong += value(tolerance3(point)) == 0.0 && value(minTolerance3(point)) == 0.0 ? 0 : 1;
        wrong += value(tolerance3(Box3())) == 0.0 && value(minTolerance3(Box3())) == 0.0 ? 0 : 1;
        // Deliberately invalid boxes: refused with no value, never 0. An empty box with a NaN or
        // an infinity, a box with a coordinate beyond 2^250, a half diagonal below 2^-250 (a
        // subnormal extent).
        const double nan = std::numeric_limits<double>::quiet_NaN(), inf = HUGE_VAL;
        const Box3 bad[] = {Box3{0, nan, 0, -1, 1, 1}, Box3{0, 0, 0, -inf, 1, 1}, Box3{nan, 0, 0, 1, 1, 1},
                            Box3{0, 0, 0, inf, 1, 1}, Box3{0, 0, 0, 0x1p300, 0, 0}, Box3{0x1p300, 0, 0, -1, -1, -1},
                            Box3{0, 0, 0, 0x1p-1073, 0, 0}};
        const Reason3 why[] = {Reason3::NonFinite, Reason3::NonFinite, Reason3::NonFinite, Reason3::NonFinite,
                               Reason3::OutsideDomain, Reason3::OutsideDomain, Reason3::OutsideDomain};
        Options3 withEps;
        withEps.eps = 0x1p-20;
        for (int i = 0; i < 7; ++i) {
            wrong += invalid(tolerance3(bad[i]), why[i]) ? 0 : 1;
            wrong += invalid(minTolerance3(bad[i]), why[i]) ? 0 : 1;
            wrong += invalid(tolerances3(bad[i]), why[i]) ? 0 : 1;
            wrong += invalid(tolerances3(bad[i], withEps), why[i]) ? 0 : 1;
        }
        // tolerances3 without an extent: the length the caller's eps (0 automatic), angle and
        // parameter 0, for a box of one point and for an empty box alike.
        for (const Box3& b : {point, Box3()}) {
            const Result3<Tolerance3> a = tolerances3(b), e = tolerances3(b, withEps);
            wrong += (a.status == Status3::Ok && a.value->length == 0.0 && a.value->angle == 0.0 && a.value->parameter == 0.0) ? 0 : 1;
            wrong += (e.status == Status3::Ok && e.value->length == 0x1p-20 && e.value->angle == 0.0 && e.value->parameter == 0.0) ? 0 : 1;
        }
    }
    GW("V5.7 tolerances: wrong values or statuses", static_cast<double>(wrong), 0.0);
}

// V5.8: the tolerances each primitive reports (section 4.4): the length tolerance3 of the box of
// the points it reads and writes (with the frame origin or the translation), the angle 2^-32
// where a unit vector, a frame or a matrix is involved and 0 for an exact decision, the
// parameter 0.
void t5Reported(std::uint64_t seed, long count)
{
    Rng rng(seed);
    long wrong = 0;
    auto lengthOf = [](std::initializer_list<Point3> pts) {
        const Result3<double> t = tolerance3(boxOf(pts));
        CHECK(t.status == Status3::Ok);
        return t.hasValue() ? *t.value : -1.0;
    };
    auto is = [&wrong](const Result3Info& r, double length, double angle) {
        const bool ok = r.status == Status3::Ok && r.tolerance.length == length && r.tolerance.angle == angle &&
                        r.tolerance.parameter == 0.0;
        wrong += ok ? 0 : 1;
    };
    const double a32 = 0x1p-32;
    for (long c = 0; c < count; ++c) {
        setCase("t5Reported", seed, c);
        const int e = rng.range(-40, 40);
        const Point3 o = randomPoint(rng, Point3{}, e), p = randomPoint(rng, Point3{}, e), q = randomPoint(rng, Point3{}, e);
        const Vector3 n = randomVector(rng, 0), h = randomVector(rng, 0), v = randomVector(rng, e);
        const Result3<Frame3> f = makeFrame(o, n, h);
        if (!CHECK(f.status == Status3::Ok))
            continue;
        is(f, lengthOf({o}), a32);
        is(makeFrame(o, f.value->xAxis(), f.value->yAxis(), f.value->zAxis()), lengthOf({o}), a32);
        const Result3<Point3> lp = lift(*f.value, p), pp = project(*f.value, p);
        is(lp, lengthOf({p, *lp.value, o}), a32);
        is(pp, lengthOf({p, *pp.value, o}), a32);
        const Result3<Vector3> lv = lift(*f.value, v), pv = project(*f.value, v);
        is(lv, lengthOf({P(v), P(*lv.value)}), a32);
        is(pv, lengthOf({P(v), P(*pv.value)}), a32);
        const Result3<RigidTransform3> L = f.value->toLocal();
        is(L, lengthOf({o, P(L.value->translation())}), a32);
        const Result3<RigidTransform3> T = translation3(V(q));
        is(T, lengthOf({q}), a32);
        const Result3<RigidTransform3> R = rotation3(n, rng.uniform(-3.0, 3.0), p);
        is(R, lengthOf({p, P(R.value->translation())}), a32);
        double m[9];
        for (int i = 0; i < 9; ++i)
            m[i] = R.value->rotation(i / 3, i % 3);
        is(rigidTransform3(m, V(q), nullptr), lengthOf({q}), a32);
        const Result3<RigidTransform3> C = compose(*R.value, *T.value);
        is(C, lengthOf({P(R.value->translation()), q, P(C.value->translation())}), a32);
        const Result3<RigidTransform3> I = inverse(*R.value);
        is(I, lengthOf({P(R.value->translation()), P(I.value->translation())}), a32);
        const Result3<Point3> ap = apply(*R.value, q);
        is(ap, lengthOf({q, *ap.value, P(R.value->translation())}), a32);
        const Result3<Vector3> av = apply(*R.value, v);
        is(av, lengthOf({P(v), P(*av.value)}), a32);
        const Plane3 pl{p, n}, pl2{q, h};
        is(sideOf(pl, q), lengthOf({p, q}), 0.0);
        is(signedDistance(pl, q), lengthOf({p, q}), a32);
        is(relation(pl, pl2), lengthOf({p, q}), 0.0);
        is(relation(Line3{o, q}, pl), lengthOf({p, o, q}), 0.0);
        is(unitVector(v), 0.0, a32);
        is(parallel(n, h), 0.0, 0.0);
        is(handedness(n, h, v), 0.0, 0.0);
        is(bounds3(std::vector<Point3>{o, p, q}), lengthOf({o, p, q}), 0.0);
    }
    GW("V5.8 reported tolerances of the primitives: wrong", static_cast<double>(wrong), 0.0);
}

} // namespace

int main(int argc, char** argv)
{
    const camclip::test::Args args = camclip::test::parseArgs(argc, argv, 20261216, 4000);
    t1Frames(args.seed, args.count);
    t1Tiny(args.seed + 13, args.count);
    t1FrameTransforms(args.seed + 14, args.count);
    t1AxisAligned(args.seed + 1);
    t1Axes(args.seed + 2, args.count);
    t2Transforms(args.seed + 3, args.count);
    t2Chains(args.seed + 4);
    t2Tiny(args.seed + 15, args.count);
    t2Matrices(args.seed + 5, args.count);
    t2Deviation(args.seed + 16, args.count);
    t2RotationAccuracy(args.seed + 6, args.count);
    t3Predicates(args.seed + 7, 4 * args.count);
    t3Zero();
    t4Norms(args.seed + 8, args.count);
    t4Volumes(args.seed + 9, args.count);
    t5Discipline();
    t5Nested();
    t5Determinism(args.seed + 10);
    t5Threads(args.seed + 11);
    t5Tolerances(args.seed + 12, args.count);
    t5Reported(args.seed + 17, args.count / 4 + 1);
    camclip::test::setContext("");
    printWorst();
    return camclip::test::finish();
}
