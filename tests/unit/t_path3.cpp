// CamClip 1.1. SPDX-License-Identifier: MIT
//
// 3D paths of lines, arcs and helices (camclip/path3.h; docs/geometry3d.md V6 to V14).
//
//   V6.0  library assumptions A1 to A3 on this platform: sin, cos within 2 u absolutely for
//         |x| <= 8 pi, sin within 2 u relatively for |x| <= 2; atan2, hypot, acos within 2 ulp
//         of their result; tan within 4 ulp on [0, pi / 2)
//   V6.1  evaluation against the exact curve (double-double reference from the stored doubles,
//         independent of the library): within E = 256 u (|muS| + r min(theta, 2) + |h|)
//         + ulp(X) (lines 4 u |E - S| + ulp(X)), lifted with V1.4; and within epsL / 4 + 36 u D
//   V6.2  the stored ends at t = 0 and 1 bit for bit where the curve passes through them
//   V6.3  unit tangent within 256 u radians
//   V6.4  invalid requests and valid empty results; caps; zero length; turn counts
//   V6.5  determinism, and 8 threads at once give the results of one bit for bit
//   V6.6  the end mismatch arc3 reports: within 8 u of the exact one; 0 on circles of integer data
//   V7.1  length within 32 u L (lines 8 u L)
//   V7.2  arc-length lookup: |L* t(d) - d| <= 34 u L
//   V7.3  first demonstration: each half has length hypot(30 pi, 6)
//   V8.1  split and trim: the split point shared bit for bit; a split at a level has the level as
//         its axial coordinate bit for bit; split == (trim(0, t), trim(t, 1)); the pieces of an
//         arc or helix are arcs or helices; refusals only within pi E (1 + |h| / (r theta)) of an end
//         (2 pi E at a level), or on the axis for a radius below E (2 E)
//   V8.2  each piece's exact curve within E (1 + |h| / (r theta)) of the original's
//   V8.3  turn counts add up exactly and the joint lies within 8 E across the pitch: every
//         accepted split joins back, join(split(s)) == s (far from the origin, steep, lifted);
//         reversed(reversed(s)) == s; reversed negates a planar bulge; the reversed segment is
//         the same curve backward
//   V8.4  first demonstration: the Z = -6 split of r = 10, theta = 6 pi, h = -12 from (10, 0, 0)
//         is (-10, 0, -6) within E; pieces of 1 + 1/2 turns each; the original recovered
//   V9.1  bounds contain the exact curve (dense reference samples and reference extrema)
//   V9.2  each face within epsL / 2 + 12 u D of an exact extremum
//   V9.3  known extrema: the demonstration helix, circles in tilted planes (closed forms)
//   V10   exact contacts of lines, arcs and helices with planes perpendicular or parallel to
//         their axis (small-integer data scaled by powers of two, an integer oracle; tangencies,
//         contacts at the ends, whole turns, coincident arcs); V10.5 a path at scales 2^-250
//         to 2^-196 (automatic tolerance below 2^-250)
//   V11.1 contact parameters: lines 5 u t, perpendicular planes 4 u t, sinusoids 40 u t; the
//         reported interval holds the exact parameter; nondecreasing
//   V11.2 t = 0 or 1 only for an exact contact at that end; contacts within rounding of an end
//         inside (0, 1) with their exact parameter in [tLow, tHigh]
//   V12   oblique helix: every reference root in a reported bracket (no missed root), each
//         bracket at most epsT / 4 wide and holding a sign change, or an explicit unresolved
//         interval (NumericFailure) whose middle has |f| within 2 E_f + F' w / 2; V12.5 the
//         plane function within E_f of the exact one
//   V13   planar paths: lifted and recovered in the same frame bit for bit; the lifted arc
//         within its bound of the planar arc; recovered in another frame of the same plane
//         within epsL / 4; whole turns as two half arcs; several turns, helices and tilted arcs
//         refused
//   V14   tessellation: every vertex within E of the curve, every chord within the deviation
//         of the curve at the same parameters; the chord count of the stated rule; path caps
//         count chords (V8.5, V6.4)

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <initializer_list>
#include <map>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "camclip/camclip3d.h"
#include "check.h"
#include "core/fpenv.h"
#include "gen.h"
#include "real.h"

// The plane function of the oblique helix and its error bound (V12.5), from the library's own
// arithmetic.
#include "path3/seg3.h"

using namespace camclip;
using camclip::test::DD;
using camclip::test::Rng;

namespace {

constexpr double u = 0x1p-53;
const double kPi = 3.14159265358979323846;
const double kTwoPi = 6.283185307179586;

// ---- Worst cases with their reproducing input (as t_geometry3).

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

double ulpOf(double x)
{
    x = std::fabs(x);
    if (!(x >= 0x1p-1022))
        return 0x1p-1074;
    return std::ldexp(1.0, std::ilogb(x) - 52);
}

double maxAbs(Point3 p) { return std::max({std::fabs(p.x), std::fabs(p.y), std::fabs(p.z)}); }

// ---- Double-double vectors.

const DD& ddPi()
{
    static const DD p = camclip::test::ddn::dd::pi();
    return p;
}

struct D3 {
    DD x, y, z;
};

DD diff(double a, double b)
{
    const double s = a - b;
    const double bb = s - a;
    const double e = (a - (s - bb)) + (-b - bb);
    return DD(s, e, 0);
}

double dlen(const D3& a)
{
    const double m = std::max({std::fabs(a.x.hi), std::fabs(a.y.hi), std::fabs(a.z.hi)});
    if (m == 0.0)
        return 0.0;
    const int e = std::ilogb(m);
    const DD x = ldexp(a.x, -e), y = ldexp(a.y, -e), z = ldexp(a.z, -e);
    return std::ldexp(static_cast<double>(sqrt(x * x + y * y + z * z)), e);
}

double ddist(const D3& a, Point3 b)
{
    return dlen(D3{a.x - DD(b.x), a.y - DD(b.y), a.z - DD(b.z)});
}

double ddist(const D3& a, const D3& b) { return dlen(D3{a.x - b.x, a.y - b.y, a.z - b.z}); }

// ---- The test's own coordinates of an axis (cyclic: (x, y, z), (y, z, x), (z, x, y)).

struct U3 {
    double u = 0.0, v = 0.0, w = 0.0;
};

U3 uvwOf(Point3 p, Axis3 a)
{
    if (a == Axis3::X)
        return {p.y, p.z, p.x};
    if (a == Axis3::Y)
        return {p.z, p.x, p.y};
    return {p.x, p.y, p.z};
}

Point3 xyzOf(U3 q, Axis3 a)
{
    if (a == Axis3::X)
        return {q.w, q.u, q.v};
    if (a == Axis3::Y)
        return {q.v, q.w, q.u};
    return {q.u, q.v, q.w};
}

D3 xyzOfD(const DD& uu, const DD& vv, const DD& ww, Axis3 a)
{
    if (a == Axis3::X)
        return {ww, uu, vv};
    if (a == Axis3::Y)
        return {vv, ww, uu};
    return {uu, vv, ww};
}

// ---- The exact curve of section 2.3, from the stored doubles alone, in double-double.

struct Ref {
    bool line = true;
    Axis3 axis = Axis3::Z;
    int dir = 0, k = 0;
    U3 S, E;
    double cu = 0.0, cv = 0.0, au = 0.0, av = 0.0;
    DD R, rS, Xu, Xv, Yu, Yv, beta, Theta, h, muS;
    bool betaZero = false;

    // The local point at t (xyz).
    D3 at(const DD& t) const
    {
        if (line) {
            return {DD(S.u) + t * diff(E.u, S.u), DD(S.v) + t * diff(E.v, S.v), DD(S.w) + t * diff(E.w, S.w)};
        }
        const DD ang = Theta * t;
        const DD c = cos(ang), s = sin(ang);
        const DD pu = DD(cu) + R * (c * Xu + s * Yu);
        const DD pv = DD(cv) + R * (c * Xv + s * Yv);
        const DD pw = DD(S.w) + h * t;
        return xyzOfD(pu, pv, pw, axis);
    }
    // d P / d t (xyz).
    D3 derivative(const DD& t) const
    {
        if (line)
            return xyzOfD(diff(E.u, S.u), diff(E.v, S.v), diff(E.w, S.w), Axis3::Z);
        const DD ang = Theta * t;
        const DD c = cos(ang), s = sin(ang);
        const DD rt = R * Theta;
        return xyzOfD(rt * (c * Yu - s * Xu), rt * (c * Yv - s * Xv), h, axis);
    }
    double length() const
    {
        if (line)
            return dlen(D3{diff(E.u, S.u), diff(E.v, S.v), diff(E.w, S.w)});
        const DD a = R * Theta;
        return static_cast<double>(sqrt(a * a + h * h));
    }
};

Ref refOf(const Segment3& s)
{
    Ref r;
    r.line = s.kind() == SegmentKind3::Line;
    r.axis = r.line ? Axis3::Z : s.axis();
    r.S = uvwOf(s.start(), r.axis);
    r.E = uvwOf(s.end(), r.axis);
    if (r.line)
        return r;
    r.dir = s.direction();
    r.k = s.turns();
    const U3 c = uvwOf(s.centre(), r.axis), a = uvwOf(s.anchor(), r.axis);
    r.cu = c.u;
    r.cv = c.v;
    r.au = a.u;
    r.av = a.v;
    const DD dSu = diff(r.S.u, r.cu), dSv = diff(r.S.v, r.cv), dEu = diff(r.E.u, r.cu), dEv = diff(r.E.v, r.cv);
    const DD ru = diff(r.au, r.cu), rv = diff(r.av, r.cv);
    r.R = sqrt(ru * ru + rv * rv);
    r.rS = sqrt(dSu * dSu + dSv * dSv);
    r.muS = r.R - r.rS;
    r.Xu = dSu / r.rS;
    r.Xv = dSv / r.rS;
    r.Yu = DD(-r.dir) * r.Xv;
    r.Yv = DD(r.dir) * r.Xu;
    const DD cr = dSu * dEv - dSv * dEu, dt = dSu * dEu + dSv * dEv;
    if (cr.hi == 0.0 && dt.hi > 0.0) {
        r.beta = DD(0.0);
        r.betaZero = true;
    } else {
        r.beta = atan2(DD(r.dir) * cr, dt);
        if (r.beta.hi < 0.0)
            r.beta = r.beta + DD(2.0) * ddPi();
    }
    r.Theta = r.beta + DD(2.0 * r.k) * ddPi();
    r.h = diff(r.E.w, r.S.w);
    return r;
}

// The lift of a local point through the stored axes, exactly (double-double).
D3 liftD(const Frame3& f, const D3& q)
{
    const Point3 o = f.origin();
    const Vector3 x = f.xAxis(), y = f.yAxis(), z = f.zAxis();
    return {DD(o.x) + (q.x * DD(x.x) + q.y * DD(y.x) + q.z * DD(z.x)),
            DD(o.y) + (q.x * DD(x.y) + q.y * DD(y.y) + q.z * DD(z.y)),
            DD(o.z) + (q.x * DD(x.z) + q.y * DD(y.z) + q.z * DD(z.z))};
}

D3 liftVD(const Frame3& f, const D3& q)
{
    const Vector3 x = f.xAxis(), y = f.yAxis(), z = f.zAxis();
    return {q.x * DD(x.x) + q.y * DD(y.x) + q.z * DD(z.x), q.x * DD(x.y) + q.y * DD(y.y) + q.z * DD(z.y),
            q.x * DD(x.z) + q.y * DD(y.z) + q.z * DD(z.z)};
}

// The stated bound of V6 (section 5.2) for a computed local point p of the segment.
double boundLocal(const Ref& r, Point3 p)
{
    const double X = std::max({maxAbs(p), maxAbs(xyzOf(r.S, r.axis)), maxAbs(xyzOf(r.E, r.axis))});
    if (r.line) {
        const double L = r.length();
        return 4.0 * u * L + ulpOf(X) + 0x1p-1060;
    }
    const double R = static_cast<double>(r.R);
    return 256.0 * u * (std::fabs(static_cast<double>(r.muS)) + R * std::min(static_cast<double>(r.Theta), 2.0) +
                        std::fabs(static_cast<double>(r.h))) +
           ulpOf(X) + 0x1p-1060;
}

double boundWorld(const Ref& r, const Frame3& f, Point3 local, Point3 world)
{
    const double e = (1.0 + 0x1p-40) * boundLocal(r, local);
    if (f == Frame3())
        return e;
    const double D = std::sqrt(local.x * local.x + local.y * local.y + local.z * local.z);
    const double X = std::max({maxAbs(local), maxAbs(world), maxAbs(f.origin())});
    return e + 6.0 * u * D + ulpOf(X) + 0x1p-1072;
}

// ---- Random data.

double unit(Rng& rng) { return rng.uniform(-1.0, 1.0); }

Axis3 randomAxis(Rng& rng)
{
    const int a = rng.range(0, 2);
    return a == 0 ? Axis3::X : (a == 1 ? Axis3::Y : Axis3::Z);
}

Frame3 randomFrame(Rng& rng, double scale, bool far)
{
    if (rng.coin(0.2))
        return Frame3();
    const double off = far ? std::ldexp(scale, rng.range(10, 30)) : scale;
    const Point3 o{off * unit(rng), off * unit(rng), off * unit(rng)};
    for (;;) {
        const Vector3 n{unit(rng), unit(rng), unit(rng)}, h{unit(rng), unit(rng), unit(rng)};
        const Result3<Frame3> f = makeFrame(o, n, h);
        if (f.hasValue())
            return *f.value;
    }
}

// A random arc or helix of the families: 0 ordinary, 1 near-full turn, 2 whole turns with a
// small extra turn, 3 flat (large radius), 4 many turns, 5 an arc (no rise).
Segment3 randomCircular(Rng& rng, double scale, int family, Point3 offset)
{
    for (;;) {
        const Axis3 axis = randomAxis(rng);
        const bool cw = rng.coin();
        const double dir = cw ? -1.0 : 1.0;
        const double cu = offset.x + scale * unit(rng), cv = offset.y + scale * unit(rng);
        double R = scale * std::ldexp(rng.uniform(0.5, 1.0), -rng.range(0, 6));
        double beta = rng.uniform(0.01, kTwoPi - 0.01);
        int k = rng.coin(0.6) ? 0 : rng.range(1, 4);
        if (family == 1) {
            beta = kTwoPi - std::ldexp(1.0, -rng.range(8, 50));
        } else if (family == 2) {
            beta = std::ldexp(1.0, -rng.range(8, 50));
            k = rng.range(1, 3);
        } else if (family == 3) {
            R = scale * std::ldexp(1.0, rng.range(8, 30));
            beta = scale / R * rng.uniform(0.1, 2.0);
            k = 0;
        } else if (family == 4) {
            k = rng.coin(0.5) ? rng.range(20, 200) : rng.range(1000, kMaxTurns3 - 1);
        }
        const double phi0 = rng.uniform(0.0, kTwoPi);
        const double su = cu + R * std::cos(phi0), sv = cv + R * std::sin(phi0);
        const double phi1 = phi0 + dir * beta;
        const double eu = cu + R * std::cos(phi1), ev = cv + R * std::sin(phi1);
        const double sw = offset.z + scale * unit(rng);
        const double ew = family == 5 || rng.coin(0.25) ? sw : sw + scale * rng.uniform(-2.0, 2.0);
        const Point3 S = xyzOf(U3{su, sv, sw}, axis), E = xyzOf(U3{eu, ev, ew}, axis);
        const Point3 C = xyzOf(U3{cu, cv, offset.z + scale * unit(rng)}, axis);
        const Result3<Segment3> s = arc3(S, E, C, cw, k, axis);
        if (s.hasValue())
            return *s.value;
    }
}

Segment3 randomLine(Rng& rng, double scale, Point3 offset)
{
    for (;;) {
        const Point3 a{offset.x + scale * unit(rng), offset.y + scale * unit(rng), offset.z + scale * unit(rng)};
        Point3 b{offset.x + scale * unit(rng), offset.y + scale * unit(rng), offset.z + scale * unit(rng)};
        if (rng.coin(0.2))
            b = Point3{a.x, a.y, b.z};   // along z
        const Result3<Segment3> s = line3(a, b);
        if (s.hasValue())
            return *s.value;
    }
}

// Any segment: lines, the families above, and pieces of them (whose ends are off the circle by
// the rounding of the split point).
Segment3 randomSegment(Rng& rng, double scale, Point3 offset, int& family)
{
    family = rng.range(0, 7);
    if (family == 6)
        return randomLine(rng, scale, offset);
    if (family == 7) {
        int f2 = 0;
        const Segment3 s = randomCircular(rng, scale, rng.range(0, 5), offset);
        (void)f2;
        const Result3<std::pair<Segment3, Segment3>> p = split(s, rng.uniform(0.05, 0.95));
        if (p.hasValue())
            return rng.coin() ? p.value->first : p.value->second;
        return s;
    }
    return randomCircular(rng, scale, family, offset);
}

std::string segHex(const Segment3& s)
{
    const Point3 a = s.start(), b = s.end(), c = s.centre(), r = s.anchor();
    char buf[80];
    std::snprintf(buf, sizeof buf, " kind %d axis %d dir %d k %d", static_cast<int>(s.kind()),
                  static_cast<int>(s.axis()), s.direction(), s.turns());
    return hex({a.x, a.y, a.z, b.x, b.y, b.z, c.x, c.y, c.z, r.x, r.y, r.z}) + buf;
}

// ---- V6.0: the library assumptions.

void t6Assumptions(std::uint64_t seed, long count)
{
    Rng rng(seed);
    double sinAbs = 0.0, cosAbs = 0.0, sinRel = 0.0, at2 = 0.0, hyp = 0.0, acs = 0.0, tn = 0.0;
    for (long c = 0; c < 4 * count; ++c) {
        setCase("t6Assumptions", seed, c);
        double x = rng.uniform(-8.0 * kPi, 8.0 * kPi);
        if (c % 5 == 0)
            x = std::ldexp(unit(rng), -rng.range(0, 60));
        if (c % 7 == 0)
            x = std::nextafter(kPi * rng.range(-8, 8) / 2.0, rng.coin() ? 10.0 : -10.0);
        const DD X(x);
        const double es = std::fabs(static_cast<double>(DD(std::sin(x)) - sin(X)));
        const double ec = std::fabs(static_cast<double>(DD(std::cos(x)) - cos(X)));
        sinAbs = std::max(sinAbs, es);
        cosAbs = std::max(cosAbs, ec);
        GW("V6.0 A1 sin absolute (|x| <= 8 pi)", es, 2.0 * u);
        GW("V6.0 A1 cos absolute (|x| <= 8 pi)", ec, 2.0 * u);
        if (std::fabs(x) <= 2.0 && x != 0.0) {
            const double rel = es / std::fabs(static_cast<double>(sin(X)));
            GW("V6.0 A1 sin relative (|x| <= 2)", rel, 2.0 * u);
            sinRel = std::max(sinRel, rel);
        }
        const double y = std::ldexp(unit(rng), rng.range(-40, 40)), z = std::ldexp(unit(rng), rng.range(-40, 40));
        if (y != 0.0 || z != 0.0) {
            const double a = std::atan2(y, z);
            const DD ra = atan2(DD(y), DD(z));
            const double e = std::fabs(static_cast<double>(DD(a) - ra)) / ulpOf(static_cast<double>(ra));
            GW("V6.0 A2 atan2 (ulp of the result)", e, 2.0);
            at2 = std::max(at2, e);
            const double hv = std::hypot(y, z);
            const DD rh = hypot(DD(y), DD(z));
            const double eh = std::fabs(static_cast<double>(DD(hv) - rh)) / ulpOf(static_cast<double>(rh));
            GW("V6.0 A2 hypot (ulp of the result)", eh, 2.0);
            hyp = std::max(hyp, eh);
        }
        const double q = c % 3 == 0 ? 1.0 - std::ldexp(rng.uniform(), -rng.range(1, 52)) * (rng.coin() ? 1 : -1)
                                    : unit(rng);
        if (q >= -1.0 && q <= 1.0) {
            const double ac = std::acos(q);
            const DD rac = acos(DD(q));
            if (static_cast<double>(rac) > 0.0) {
                const double e = std::fabs(static_cast<double>(DD(ac) - rac)) / ulpOf(static_cast<double>(rac));
                GW("V6.0 A2 acos (ulp of the result)", e, 2.0);
                acs = std::max(acs, e);
            }
        }
        const double w = rng.uniform(0.0, kPi / 2.0 - 1e-9);
        const DD rt = tan(DD(w));
        if (static_cast<double>(rt) > 0.0) {
            const double e = std::fabs(static_cast<double>(DD(std::tan(w)) - rt)) / ulpOf(static_cast<double>(rt));
            GW("V6.0 A3 tan (ulp of the result, [0, pi / 2))", e, 4.0);
            tn = std::max(tn, e);
        }
    }
    std::printf("V6.0 assumptions: sin %.3g u, cos %.3g u absolute; sin %.3g u relative; atan2 %.3g, hypot %.3g, acos "
                "%.3g, tan %.3g ulp\n",
                sinAbs / u, cosAbs / u, sinRel / u, at2, hyp, acs, tn);
}

// ---- V6.6: the reported end mismatch of arc3.

void t6Mismatch(std::uint64_t seed, long count)
{
    Rng rng(seed);
    long zeros = 0;
    for (long c = 0; c < count; ++c) {
        const double scale = std::ldexp(1.0, rng.range(-30, 30));
        const Axis3 axis = randomAxis(rng);
        double su = 0.0, sv = 0.0, eu = 0.0, ev = 0.0, cu = 0.0, cv = 0.0;
        if (c % 4 == 0) {
            // On one circle of integer data, scaled: the mismatch is 0 exactly.
            static const int trip[][2] = {{3, 4}, {5, 12}, {8, 15}, {20, 21}, {0, 5}};
            const int* a = trip[rng.range(0, 4)];
            const int* b = trip[rng.range(0, 4)];
            const double ra = std::hypot(a[0], a[1]), rb = std::hypot(b[0], b[1]);
            const double m = ra == rb ? 1.0 : 0.0;
            if (m == 0.0)
                continue;
            cu = std::ldexp(static_cast<double>(rng.range(-40, 40)), rng.range(-30, 30));
            cv = std::ldexp(static_cast<double>(rng.range(-40, 40)), rng.range(-30, 30));
            const double f = std::ldexp(1.0, rng.range(-30, 30));
            su = cu + f * a[0] * (rng.coin() ? 1 : -1);
            sv = cv + f * a[1] * (rng.coin() ? 1 : -1);
            eu = cu + f * b[1] * (rng.coin() ? 1 : -1);
            ev = cv + f * b[0] * (rng.coin() ? 1 : -1);
            // Every coordinate exact at these scales (else not a circle of the stored doubles).
            if (std::fabs(su - cu) != f * a[0] || std::fabs(sv - cv) != f * a[1] || std::fabs(eu - cu) != f * b[1] ||
                std::fabs(ev - cv) != f * b[0])
                continue;
            const DD d0 = diff(su, cu), d1 = diff(sv, cv), d2 = diff(eu, cu), d3 = diff(ev, cv);
            if (d0.lo != 0.0 || d1.lo != 0.0 || d2.lo != 0.0 || d3.lo != 0.0)
                continue;
        } else {
            cu = scale * unit(rng);
            cv = scale * unit(rng);
            const double R = scale * rng.uniform(0.01, 1.0);
            const double p0 = rng.uniform(0.0, kTwoPi), p1 = rng.uniform(0.0, kTwoPi);
            const double R2 = R * (1.0 + std::ldexp(unit(rng), -rng.range(1, 40)));
            su = cu + R * std::cos(p0);
            sv = cv + R * std::sin(p0);
            eu = cu + R2 * std::cos(p1);
            ev = cv + R2 * std::sin(p1);
        }
        const Point3 S = xyzOf(U3{su, sv, 0.0}, axis), E = xyzOf(U3{eu, ev, scale}, axis);
        const Point3 C = xyzOf(U3{cu, cv, 0.0}, axis);
        double mm = -1.0;
        setCase("t6Mismatch", seed, c, hex({su, sv, eu, ev, cu, cv}));
        const Result3<Segment3> r = arc3(S, E, C, rng.coin(), rng.range(0, 3), axis, Tag(), &mm);
        if (!r.hasValue() && r.reason == Reason3::ZeroRadius)
            continue;
        // Reference: (|E - c|^2 - |S - c|^2) / (|E - c| + |S - c|) in double-double, every
        // difference of doubles exact.
        const DD dSu = diff(su, cu), dSv = diff(sv, cv), dEu = diff(eu, cu), dEv = diff(ev, cv);
        const DD num = (dEu * dEu + dEv * dEv) - (dSu * dSu + dSv * dSv);
        const DD den = sqrt(dEu * dEu + dEv * dEv) + sqrt(dSu * dSu + dSv * dSv);
        const double want = std::fabs(static_cast<double>(num / den));
        if (c % 4 == 0) {
            ++zeros;
            GW("V6.6 mismatch on a circle of integer data is 0 (wrong)", mm == 0.0 ? 0.0 : 1.0, 0.0);
        } else {
            GW("V6.6 reported mismatch against the exact one", std::fabs(mm - want),
               8.0 * u * want + 0x1p-1060);
        }
    }
    std::printf("V6.6: %ld circles of integer data\n", zeros);
}

// ---- V6, V7: evaluation, tangent, length, arc-length lookup.

void t6Evaluate(std::uint64_t seed, long count)
{
    Rng rng(seed);
    long ends = 0;
    for (long c = 0; c < count; ++c) {
        const double scale = std::ldexp(1.0, rng.range(-20, 20));
        const bool far = rng.coin(0.2);
        const Point3 offset = far ? Point3{std::ldexp(scale, 20) * unit(rng), std::ldexp(scale, 20) * unit(rng),
                                           std::ldexp(scale, 20) * unit(rng)}
                                  : Point3{};
        int family = 0;
        const Segment3 s = randomSegment(rng, scale, offset, family);
        const Frame3 f = randomFrame(rng, scale, rng.coin(0.2));
        setCase("t6Evaluate", seed, c, segHex(s));
        const Ref r = refOf(s);
        const Result3<double> L = length(s);
        if (!CHECK(L.hasValue()))
            continue;
        // V7.1
        const double Lref = r.length();
        GW(r.line ? "V7.1 length (line), units of L" : "V7.1 length, units of L", std::fabs(*L.value - Lref) / Lref,
           r.line ? 8.0 * u : 32.0 * u);
        for (int i = 0; i < 6; ++i) {
            double t = rng.uniform();
            if (i == 0)
                t = 0.0;
            if (i == 1)
                t = 1.0;
            if (i == 2)
                t = std::ldexp(1.0, -rng.range(1, 60));
            const Result3<Point3> pl = pointAt(s, t);
            const Result3<Point3> pw = pointAt(s, t, f);
            if (!CHECK(pl.hasValue() && pw.hasValue()))
                continue;
            const D3 local = r.at(DD(t));
            const D3 world = f == Frame3() ? local : liftD(f, local);
            const double err = ddist(world, *pw.value);
            GW("V6.1 evaluation against the exact curve", err, boundWorld(r, f, *pl.value, *pw.value));
            const double D = std::sqrt(pl.value->x * pl.value->x + pl.value->y * pl.value->y + pl.value->z * pl.value->z);
            GW("V6.1 evaluation within epsL / 4 + 36 u D", err, pw.tolerance.length / 4.0 + 36.0 * u * D);
            // V6.2
            if ((t == 0.0 || t == 1.0) && !r.line && static_cast<double>(r.muS) == 0.0 && t == 0.0) {
                ++ends;
                GW("V6.2 start returned bit for bit (wrong)", *pl.value == s.start() ? 0.0 : 1.0, 0.0);
            }
            if (r.line && (t == 0.0 || t == 1.0)) {
                ++ends;
                GW("V6.2 line ends returned bit for bit (wrong)", *pl.value == (t == 0.0 ? s.start() : s.end()) ? 0.0 : 1.0,
                   0.0);
            }
            // V6.3
            const Result3<Vector3> tg = tangentAt(s, t, f);
            if (CHECK(tg.hasValue())) {
                const D3 d = r.derivative(DD(t));
                const D3 dw = f == Frame3() ? d : liftVD(f, d);
                const Vector3 v = *tg.value;
                const D3 cr{dw.y * DD(v.z) - dw.z * DD(v.y), dw.z * DD(v.x) - dw.x * DD(v.z),
                            dw.x * DD(v.y) - dw.y * DD(v.x)};
                const double ang = std::atan2(dlen(cr), static_cast<double>(dw.x * DD(v.x) + dw.y * DD(v.y) + dw.z * DD(v.z)));
                GW("V6.3 tangent direction (radians)", ang, 256.0 * u);
            }
            // V7.2
            const double d = t * *L.value;
            const Result3<double> tp = parameterAt(s, std::min(d, *L.value));
            if (CHECK(tp.hasValue()))
                GW("V7.2 arc-length lookup, units of L", std::fabs(*tp.value * Lref - d) / Lref, 34.0 * u);
        }
    }
    std::printf("V6.2: %ld stored ends checked\n", ends);
}

// ---- V8: split, trim, join, reverse.

// A steep helix of small radius: R from scale 2^-30 to scale 2^-7, a rise of scale to 2 scale,
// up to 3 turns (the slope |h| / (R theta) up to about 2^31).
Segment3 randomSteep(Rng& rng, double scale, Point3 offset)
{
    for (;;) {
        const Axis3 axis = randomAxis(rng);
        const bool cw = rng.coin();
        const double cu = offset.x + scale * unit(rng), cv = offset.y + scale * unit(rng);
        const double R = scale * std::ldexp(rng.uniform(0.5, 1.0), -rng.range(7, 30));
        const double phi0 = rng.uniform(0.0, kTwoPi);
        const double beta = rng.coin(0.3) ? 0.0 : rng.uniform(0.01, kTwoPi - 0.01);
        const int k = beta == 0.0 ? rng.range(1, 3) : rng.range(0, 3);
        const double phi1 = phi0 + (cw ? -beta : beta);
        const double sw = offset.z + scale * unit(rng);
        const double ew = sw + (rng.coin() ? 1.0 : -1.0) * scale * rng.uniform(1.0, 2.0);
        const double su = cu + R * std::cos(phi0), sv = cv + R * std::sin(phi0);
        const double eu = beta == 0.0 ? su : cu + R * std::cos(phi1), ev = beta == 0.0 ? sv : cv + R * std::sin(phi1);
        const Point3 S = xyzOf(U3{su, sv, sw}, axis), E = xyzOf(U3{eu, ev, ew}, axis);
        const Result3<Segment3> s = arc3(S, E, xyzOf(U3{cu, cv, 0.0}, axis), cw, k, axis);
        if (s.hasValue() && s.value->kind() != SegmentKind3::Line)
            return *s.value;
    }
}

// The joint of a split (the end of its first piece a) across the pitch of the original r: its
// axial misfit at its own exact turning angle times R Theta / L (exact, double-double).
double acrossPitch(const Ref& r, const Segment3& a)
{
    const Ref ra = refOf(a);
    const DD expected = DD(r.S.w) + ra.Theta / r.Theta * r.h;
    const DD rt = r.R * r.Theta;
    const DD L = sqrt(rt * rt + r.h * r.h);
    return static_cast<double>(abs(DD(ra.E.w) - expected) * rt / L);
}

// The same segment without a planar bulge (the curve data and tag kept).
Segment3 withoutBulge(const Segment3& s)
{
    if (!s.hasPlanarBulge())
        return s;
    if (s.kind() == SegmentKind3::Line)
        return *line3(s.start(), s.end(), s.tag()).value;
    return *arc3(s.start(), s.end(), s.centre(), s.direction() < 0, s.turns(), s.axis(), s.tag()).value;
}

void t8Split(std::uint64_t seed, long count)
{
    Rng rng(seed);
    long refusedSplits = 0, farSplits = 0, steepSplits = 0, liftedSplits = 0;
    for (long c = 0; c < count; ++c) {
        const double scale = std::ldexp(1.0, rng.range(-20, 20));
        int family = 0;
        // A quarter far from the origin (2^1 to 2^30 times the scale).
        Point3 offset{};
        if (rng.coin(0.25)) {
            const double off = std::ldexp(scale, rng.range(1, 30));
            offset = Point3{off * unit(rng), off * unit(rng), off * unit(rng)};
            ++farSplits;
        }
        Segment3 s;
        const int pick = rng.range(0, 9);
        if (pick == 0) {
            s = randomSteep(rng, scale, offset);
            ++steepSplits;
        } else if (pick == 1) {
            // A lifted planar arc or line, which carries its planar bulge.
            Path q;
            q.v.resize(2);
            q.v[0].p = Point{offset.x + scale * unit(rng), offset.y + scale * unit(rng)};
            q.v[1].p = Point{q.v[0].p.x + scale * unit(rng), q.v[0].p.y + scale * unit(rng)};
            q.v[0].bulge = rng.coin(0.2) ? 0.0 : rng.uniform(-2.0, 2.0);
            q.v[0].tag.user = 9;
            const Result3<Path3> lp = liftPath(q, Frame3(), offset.z);
            if (!lp.hasValue() || lp.value->size() != 1)
                continue;
            s = lp.value->segments()[0];
            ++liftedSplits;
        } else {
            s = randomSegment(rng, scale, offset, family);
        }
        double t = rng.uniform(0.001, 0.999);
        if (c % 9 == 0)
            t = rng.coin() ? std::ldexp(1.0, -rng.range(10, 40)) : 1.0 - std::ldexp(1.0, -rng.range(10, 40));
        if (c % 9 == 1)
            t = rng.coin() ? std::ldexp(1.0, -rng.range(41, 70)) : 1.0 - std::ldexp(1.0, -rng.range(41, 53));
        setCase("t8Split", seed, c, segHex(s) + " t " + hex({t}));
        const Ref r = refOf(s);
        const Result3<std::pair<Segment3, Segment3>> p = split(s, t);
        if (!p.hasValue()) {
            // Only t so close to an end in turning angle that the split point rounds onto it
            // (ZeroLength), onto its ray or beyond it (BadParameter): the point is within E of
            // the curve, so its angle within pi E / R of the exact one and the shorter piece
            // shorter than pi E (1 + |h| / (r theta)); or, for a radius below E, onto the axis
            // (NumericFailure, ZeroRadius).
            const double E = boundLocal(r, s.end());
            if (p.status == Status3::NumericFailure && p.reason == Reason3::ZeroRadius) {
                GW("V8.1 a split point on the axis only for a radius below E", static_cast<double>(r.R), E);
                ++refusedSplits;
                continue;
            }
            CHECK_MSG(p.status == Status3::InvalidInput &&
                          (p.reason == Reason3::ZeroLength || p.reason == Reason3::BadParameter),
                      reasonText(p.reason));
            const double slope =
                r.line ? 0.0 : std::fabs(static_cast<double>(r.h)) / static_cast<double>(r.R * r.Theta);
            GW("V8.1 a refused split has a piece shorter than pi E (1 + slope)", std::min(t, 1.0 - t) * r.length(),
               kPi * E * (1.0 + slope));
            const Result3<Segment3> ta = trim(s, 0.0, t), tb = trim(s, t, 1.0);
            GW("V8.1 a refused split is a refused trim (wrong)", ta.hasValue() && tb.hasValue() ? 1.0 : 0.0, 0.0);
            ++refusedSplits;
            continue;
        }
        const Segment3& a = p.value->first;
        const Segment3& b = p.value->second;
        GW("V8.1 split point shared bit for bit (wrong)", a.end() == b.start() ? 0.0 : 1.0, 0.0);
        const Result3<Point3> pt = pointAt(s, t);
        GW("V8.1 split point is pointAt(t) bit for bit (wrong)", pt.hasValue() && *pt.value == a.end() ? 0.0 : 1.0, 0.0);
        const Result3<Segment3> ta = trim(s, 0.0, t), tb = trim(s, t, 1.0);
        GW("V8.1 split == (trim(0, t), trim(t, 1)) (wrong)",
           ta.hasValue() && tb.hasValue() && *ta.value == a && *tb.value == b ? 0.0 : 1.0, 0.0);
        // V8.3: every accepted split joins back (a planar bulge is not carried by the pieces).
        const Result3<Segment3> j = join(a, b);
        const bool circular = !r.line;
        if (circular) {
            GW("V8.1 the pieces of an arc or helix are arcs or helices (wrong)",
               a.kind() != SegmentKind3::Line && b.kind() != SegmentKind3::Line ? 0.0 : 1.0, 0.0);
            GW("V8.3 turns add up: k1 + k2 + carry == k (join == original, wrong)",
               j.hasValue() && *j.value == withoutBulge(s) ? 0.0 : 1.0, 0.0);
        } else {
            GW("V8.3 lines join back (wrong)", j.hasValue() && *j.value == withoutBulge(s) ? 0.0 : 1.0, 0.0);
        }
        if (circular && a.kind() != SegmentKind3::Line && b.kind() != SegmentKind3::Line)
            GW("V8.3 joint across the pitch against 8 E (the join test without its rounding)", acrossPitch(r, a),
               8.0 * boundLocal(r, a.end()));
        GW("V8.3 reversed(reversed(s)) == s (wrong)", reversed(reversed(s)) == s ? 0.0 : 1.0, 0.0);
        GW("V8.3 reversed negates the planar bulge (wrong)",
           reversed(s).hasPlanarBulge() == s.hasPlanarBulge() &&
                   (!s.hasPlanarBulge() || reversed(s).planarBulge() == -s.planarBulge())
               ? 0.0
               : 1.0,
           0.0);
        // The reversed segment is the same curve backward.
        const Segment3 rs = reversed(s);
        const Ref rr = refOf(rs);
        const double tt = rng.uniform();
        const double back = ddist(rr.at(DD(1.0) - DD(tt)), Point3{0, 0, 0}) * 0.0 + ddist(rr.at(DD(1.0) - DD(tt)), r.at(DD(tt)));
        GW("V8.3 reversed curve is the curve backward", back, 8.0 * u * (maxAbs(s.start()) + maxAbs(s.end()) + r.length()) + 0x1p-1000);
        // V8.2: each piece's exact curve against the original at the same turning angle.
        const Ref ra = refOf(a), rb = refOf(b);
        const double E = boundLocal(r, a.end());
        const double slope = circular ? std::fabs(static_cast<double>(r.h)) / static_cast<double>(r.R * r.Theta) : 0.0;
        const double bound = E * (1.0 + slope);
        const DD Lt = circular ? r.Theta : DD(1.0);
        for (int i = 0; i < 5; ++i) {
            const DD sp = DD(rng.uniform());
            if (circular && !ra.line && !rb.line) {
                // Piece a at sp is the angle sp Theta_a: the original at sp Theta_a / Theta.
                const DD ta2 = sp * ra.Theta / Lt;
                GW("V8.2 first piece against the original", ddist(ra.at(sp), r.at(ta2)), bound);
                const DD tb2 = (ra.Theta + sp * rb.Theta) / Lt;
                GW("V8.2 second piece against the original", ddist(rb.at(sp), r.at(tb2)), bound);
            } else if (r.line) {
                GW("V8.2 first piece against the original (line)", ddist(ra.at(sp), r.at(sp * DD(t))), bound);
                GW("V8.2 second piece against the original (line)",
                   ddist(rb.at(sp), r.at(DD(t) + sp * (DD(1.0) - DD(t)))), bound);
            }
        }
        // splitAtLevel: the level bit for bit.
        if (!r.line && r.S.w != r.E.w) {
            const double lev = r.S.w + rng.uniform(0.01, 0.99) * (r.E.w - r.S.w);
            const Result3<std::pair<Segment3, Segment3>> q = splitAtLevel(s, lev, s.axis());
            if (lev != r.S.w && lev != r.E.w && !q.hasValue()) {
                // As a split, the point within 2 E of the curve (a small radius far from the
                // origin turns coarsely): the shorter piece shorter than 2 pi E (1 + slope), or
                // the point on the axis for a radius below 2 E.
                const double E2 = 2.0 * boundLocal(r, s.end());
                if (q.status == Status3::NumericFailure && q.reason == Reason3::ZeroRadius) {
                    GW("V8.1 a split point on the axis only for a radius below E (level: 2 E)",
                       static_cast<double>(r.R), E2);
                } else {
                    CHECK_MSG(q.status == Status3::InvalidInput &&
                                  (q.reason == Reason3::ZeroLength || q.reason == Reason3::BadParameter),
                              reasonText(q.reason));
                    const double tl = (lev - r.S.w) / (r.E.w - r.S.w);
                    const double slope = std::fabs(static_cast<double>(r.h)) / static_cast<double>(r.R * r.Theta);
                    GW("V8.1 a refused split at a level has a piece shorter than 2 pi E (1 + slope)",
                       std::min(tl, 1.0 - tl) * r.length(), kPi * E2 * (1.0 + slope));
                }
                ++refusedSplits;
            }
            if (lev != r.S.w && lev != r.E.w && q.hasValue()) {
                GW("V8.1 split at a level: axial coordinate is the level (wrong)",
                   uvwOf(q.value->first.end(), s.axis()).w == lev && q.value->first.end() == q.value->second.start() ? 0.0 : 1.0,
                   0.0);
                GW("V8.3 joint across the pitch against 8 E (the join test without its rounding)",
                   acrossPitch(r, q.value->first), 8.0 * boundLocal(r, q.value->first.end()));
                const Result3<Segment3> jq = join(q.value->first, q.value->second);
                GW("V8.3 join(splitAtLevel) == original (wrong)",
                   jq.hasValue() && *jq.value == withoutBulge(s) ? 0.0 : 1.0, 0.0);
            }
        }
    }
    std::printf("V8.1: %ld splits refused within rounding of an end; %ld far from the origin, %ld steep, %ld "
                "lifted\n",
                refusedSplits, farSplits, steepSplits, liftedSplits);
}

// Splits and joins of fixed segments: every split of a steep helix of small radius far from the
// origin joins back; a split point on the ray of an end is refused, not made a line.
void t8Fixed()
{
    setCase("t8Fixed", 0, 0);
    const Segment3 far1 = *arc3(Point3{100000.001, 100000, 0}, Point3{100000.001, 100000, -10},
                                Point3{100000, 100000, 0}, false, 1).value;
    const Segment3 far2 = *arc3(Point3{10000.0001, 10000, 0}, Point3{10000.0001, 10000, -10},
                                Point3{10000, 10000, 0}, false, 1).value;
    long bad = 0, splits = 0;
    for (const Segment3& h : {far1, far2}) {
        for (int i = 1; i <= 999; ++i) {
            const double t = i / 1000.0;
            const Result3<std::pair<Segment3, Segment3>> p = split(h, t);
            const Result3<std::pair<Segment3, Segment3>> q = splitAtLevel(h, -i / 100.0);
            ++splits;
            bad += p.hasValue() && join(p.value->first, p.value->second).value == h ? 0 : 1;
            bad += q.hasValue() && join(q.value->first, q.value->second).value == h ? 0 : 1;
        }
    }
    GW("V8.3 steep helices of small radius far from the origin: join(split) == s (wrong)", static_cast<double>(bad),
       0.0);
    // The rounded split point on the ray of the end: refused (BadParameter), or two pieces that
    // are not lines and join back.
    const Segment3 ray = *arc3(Point3{-0x1.b324407395569p-1, 0x1.79e6117e5c6bcp+0, 0x1.0fb7f1e05335fp-1},
                               Point3{-0x1.b3344944e2155p-1, 0x1.564ad5d2d548cp+2, 0x1.0fb7a59b84a7fp-1},
                               Point3{-0x1.b32ce3bf52a3ap-1, 0x1.79e6117e5c6bcp+0, 0x1.0fd9331c505dcp-1}, true, 5,
                               Axis3::Y)
                              .value;
    const Result3<std::pair<Segment3, Segment3>> pr = split(ray, 0x1.fffffffffffep-1);
    const bool rayOk = pr.hasValue() ? pr.value->first.kind() != SegmentKind3::Line &&
                                           pr.value->second.kind() != SegmentKind3::Line &&
                                           join(pr.value->first, pr.value->second).value == ray
                                     : pr.status == Status3::InvalidInput && pr.reason == Reason3::BadParameter;
    GW("V8.1 a split point on the ray of an end: refused or joined back (wrong)", rayOk ? 0.0 : 1.0, 0.0);
    // reversed negates the planar bulge of a lifted circle.
    Path circle;
    circle.v.resize(2);
    circle.v[0].p = Point{1, 0};
    circle.v[0].bulge = 1.0;
    circle.v[1].p = Point{-1, 0};
    circle.v[1].bulge = 1.0;
    circle.closed = true;
    const Path3 lc = *liftPath(circle, Frame3(), 0.0).value;
    const Segment3 back = reversed(lc.segments()[0]);
    GW("V8.3 reversed lifted circle: bulge -1 (wrong)",
       back.hasPlanarBulge() && back.planarBulge() == -1.0 ? 0.0 : 1.0, 0.0);
    std::printf("V8 fixed: %ld splits of two steep helices far from the origin\n", splits);
}

// ---- V8.5: paths, against their segments.

// A continuous random path: each segment starts at the end of the one before, bit for bit.
std::vector<Segment3> randomChain(Rng& rng, double scale, bool& closed)
{
    std::vector<Segment3> segs;
    const int n = rng.range(1, 6);
    Point3 at{scale * unit(rng), scale * unit(rng), scale * unit(rng)};
    const Point3 first = at;
    closed = n > 1 && rng.coin(0.4);
    for (int i = 0; i < n; ++i) {
        const bool last = closed && i + 1 == n;
        for (int tries = 0; tries < 50; ++tries) {
            Point3 e{at.x + scale * unit(rng), at.y + scale * unit(rng), at.z + scale * unit(rng)};
            if (last)
                e = first;
            Result3<Segment3> s;
            if (rng.coin(0.3)) {
                s = line3(at, e);
            } else {
                const Axis3 axis = randomAxis(rng);
                const U3 su = uvwOf(at, axis), eu = uvwOf(e, axis);
                // The centre on the bisector of the chord (in the plane of the axis): no mismatch
                // beyond rounding.
                const double mu = 0.5 * (su.u + eu.u), mv = 0.5 * (su.v + eu.v);
                const double lam = rng.uniform(-2.0, 2.0);
                const U3 cu{mu - lam * (eu.v - su.v), mv + lam * (eu.u - su.u), 0.0};
                s = arc3(at, e, xyzOf(cu, axis), rng.coin(), rng.coin(0.8) ? 0 : rng.range(1, 3), axis);
            }
            if (s.hasValue()) {
                segs.push_back(*s.value);
                at = e;
                break;
            }
        }
        if (static_cast<int>(segs.size()) != i + 1) {
            closed = false;
            break;
        }
    }
    return segs;
}

void t8Paths(std::uint64_t seed, long count)
{
    Rng rng(seed);
    long paths = 0, contacts = 0, capCases = 0;
    for (long c = 0; c < count; ++c) {
        const double scale = std::ldexp(1.0, rng.range(-20, 20));
        bool closed = false;
        const std::vector<Segment3> segs = randomChain(rng, scale, closed);
        if (segs.empty())
            continue;
        const Frame3 f = randomFrame(rng, scale, rng.coin(0.2));
        setCase("t8Paths", seed, c, segHex(segs[0]));
        const Result3<Path3> pr = makePath3(f, segs, closed);
        if (!CHECK_MSG(pr.hasValue(), reasonText(pr.reason)))
            continue;
        ++paths;
        const Path3& P = *pr.value;
        long wrong = 0, capWrong = 0;
        // Length: the sum of the segments' lengths.
        double sum = 0.0;
        for (const Segment3& s : segs)
            sum += *length(s).value;
        const Result3<double> L = length(P);
        const double n = static_cast<double>(segs.size());
        GW("V8.5 path length against the sum of the segments' (units of L)", std::fabs(*L.value - sum) / sum,
           (n + 1.0) * u);
        // Bounds: the union of the segments' world bounds, bit for bit.
        Box3 u3;
        for (const Segment3& s : segs) {
            const Box3 b = *bounds3(s, f).value;
            u3.xmin = std::min(u3.xmin, b.xmin);
            u3.ymin = std::min(u3.ymin, b.ymin);
            u3.zmin = std::min(u3.zmin, b.zmin);
            u3.xmax = &s == &segs[0] ? b.xmax : std::max(u3.xmax, b.xmax);
            u3.ymax = &s == &segs[0] ? b.ymax : std::max(u3.ymax, b.ymax);
            u3.zmax = &s == &segs[0] ? b.zmax : std::max(u3.zmax, b.zmax);
            if (&s == &segs[0]) {
                u3.xmin = b.xmin;
                u3.ymin = b.ymin;
                u3.zmin = b.zmin;
            }
        }
        const Box3 pb = *bounds3(P).value;
        wrong += pb.xmin == u3.xmin && pb.ymin == u3.ymin && pb.zmin == u3.zmin && pb.xmax == u3.xmax &&
                         pb.ymax == u3.ymax && pb.zmax == u3.zmax
                     ? 0
                     : 1;
        // Points: the segments' world points, bit for bit.
        for (std::size_t i = 0; i < segs.size(); ++i) {
            const double t = rng.uniform();
            wrong += *pointAt(P, i, t).value == *pointAt(segs[i], t, f).value ? 0 : 1;
        }
        // Reversed: the reversed segments in reverse order; twice: the path.
        const Result3<Path3> rv = reversed(P);
        for (std::size_t i = 0; i < segs.size(); ++i)
            wrong += rv.value->segments()[i] == reversed(segs[segs.size() - 1 - i]) ? 0 : 1;
        const Result3<Path3> rv2 = reversed(*rv.value);
        wrong += rv2.value->segments() == P.segments() && rv2.value->closed() == P.closed() &&
                         rv2.value->frame() == P.frame()
                     ? 0
                     : 1;
        // Transformed: the stored data unchanged, the frame the composition; points of the exact
        // curve lifted through the new frame (V6.1).
        const Result3<RigidTransform3> T =
            rotation3(Vector3{unit(rng), unit(rng), unit(rng)}, rng.uniform(-kPi, kPi),
                      Point3{scale * unit(rng), scale * unit(rng), scale * unit(rng)});
        if (T.hasValue()) {
            const Result3<Path3> tp = transformed(P, *T.value);
            if (CHECK_MSG(tp.hasValue(), reasonText(tp.reason))) {
                wrong += tp.value->segments() == P.segments() && tp.value->closed() == P.closed() ? 0 : 1;
                const Frame3& g = tp.value->frame();
                for (std::size_t i = 0; i < segs.size(); ++i) {
                    const double t = rng.uniform();
                    const Ref r = refOf(segs[i]);
                    const Point3 pl = *pointAt(segs[i], t).value, pw = *pointAt(*tp.value, i, t).value;
                    GW("V8.5 transformed path against the exact curve in the composed frame",
                       ddist(liftD(g, r.at(DD(t))), pw), boundWorld(r, g, pl, pw));
                    // And against the transform applied to the old world point: within both
                    // evaluations and the composition (V2).
                    const Point3 old = *pointAt(P, i, t).value;
                    const Point3 moved = *apply(*T.value, old).value;
                    const double D = maxAbs(pw) + maxAbs(old) + maxAbs(g.origin());
                    GW("V8.5 transformed path against the transformed points (units of D)",
                       distance(moved, pw) / D, 64.0 * u + (boundWorld(r, g, pl, pw) + boundWorld(r, f, pl, old)) / D);
                }
            }
        }
        // Contacts: the segments' contacts with the path's tolerance, in order, with their index.
        const Point3 q0 = segs[0].start();
        const Plane3 pl{Point3{q0.x + scale * 0.1 * unit(rng), q0.y, q0.z}, Vector3{unit(rng), unit(rng), unit(rng)}};
        const Result3<std::vector<Contact3>> pc = intersect(P, pl);
        if (pc.hasValue()) {
            Options3 o;
            o.eps = pc.tolerance.length;
            std::vector<Contact3> want;
            for (std::size_t i = 0; i < segs.size(); ++i) {
                const Result3<std::vector<Contact3>> sc = intersect(segs[i], pl, f, o);
                if (!CHECK(sc.hasValue()))
                    break;
                for (Contact3 ct : *sc.value) {
                    ct.segment = static_cast<std::int64_t>(i);
                    want.push_back(ct);
                }
            }
            bool same = want.size() == pc.value->size();
            for (std::size_t i = 0; same && i < want.size(); ++i) {
                const Contact3& a = want[i];
                const Contact3& b = (*pc.value)[i];
                same = a.segment == b.segment && a.kind == b.kind && a.t == b.t && a.tLow == b.tLow &&
                       a.tHigh == b.tHigh && a.point == b.point;
            }
            contacts += static_cast<long>(want.size());
            wrong += same ? 0 : 1;
            // The contacts cap: one below the count refused; at the count (or the most a
            // segment can have, 2 (k + 3) + 1, if more) the same contacts.
            const std::int64_t nc = static_cast<std::int64_t>(want.size());
            std::int64_t most = nc;
            for (const Segment3& sg : segs)
                most = std::max<std::int64_t>(most, 2 * (static_cast<std::int64_t>(sg.turns()) + 3) + 1);
            Limits3 lc;
            lc.contacts = most;
            const Result3<std::vector<Contact3>> capped = intersect(P, pl, Options3(), lc);
            capWrong += capped.hasValue() && capped.value->size() == want.size() ? 0 : 1;
            if (nc >= 2) {
                lc.contacts = nc - 1;
                capWrong += intersect(P, pl, Options3(), lc).status == Status3::ResourceLimit ? 0 : 1;
            }
            ++capCases;
        } else {
            CHECK(pc.status == Status3::NumericFailure && pc.segment >= 0);
        }
        // Tessellation: the segments' polylines joined, a shared joint once.
        const double dev = std::ldexp(L.tolerance.length, rng.range(2, 20));
        const Result3<std::vector<Point3>> tp = tessellate(P, dev);
        if (tp.hasValue()) {
            std::vector<Point3> want;
            for (const Segment3& s : segs) {
                const std::vector<Point3> part = *tessellate(s, dev, f).value;
                const std::size_t from = !want.empty() && want.back() == part.front() ? 1 : 0;
                want.insert(want.end(), part.begin() + static_cast<std::ptrdiff_t>(from), part.end());
            }
            if (closed && want.size() > 1 && want.back() == want.front())
                want.pop_back();
            wrong += want == *tp.value ? 0 : 1;
            // The chord cap: the chords of the polyline (a closed one with its closing chord);
            // the same points at that cap, ResourceLimit one below.
            const std::size_t np = tp.value->size();
            const std::int64_t chords = static_cast<std::int64_t>(closed && np > 1 ? np : np - 1);
            Limits3 lt;
            lt.segments = chords;
            const Result3<std::vector<Point3>> atCap = tessellate(P, dev, lt);
            capWrong += atCap.hasValue() && *atCap.value == *tp.value ? 0 : 1;
            if (chords >= 2) {
                lt.segments = chords - 1;
                capWrong += tessellate(P, dev, lt).status == Status3::ResourceLimit ? 0 : 1;
            }
            ++capCases;
        }
        GW("V8.5 path operations against their segments (wrong)", static_cast<double>(wrong), 0.0);
        GW("V8.5 path caps: the count itself accepted, one below refused (wrong)", static_cast<double>(capWrong), 0.0);
    }
    std::printf("V8.5: %ld paths, %ld contacts, %ld cap checks\n", paths, contacts, capCases);
}

// The first demonstration (V7.3, V8.4, V9.3).
void t8Demo()
{
    setCase("t8Demo", 0, 0);
    const Result3<Segment3> h = arc3(Point3{10, 0, 0}, Point3{10, 0, -12}, Point3{0, 0, 0}, false, 3);
    if (!CHECK(h.hasValue()))
        return;
    const Result3<HelixForm3> form = helixForm(*h.value);
    CHECK(form.hasValue() && form.value->radius == 10.0 && form.value->rise == -12.0);
    CHECK(form.hasValue() && std::fabs(form.value->sweep - 6.0 * kPi) <= 16.0 * u * 6.0 * kPi);
    for (const double t : {0.0, 1.0})
        CHECK(*pointAt(*h.value, t).value == (t == 0.0 ? Point3{10, 0, 0} : Point3{10, 0, -12}));
    const Result3<std::pair<Segment3, Segment3>> p = splitAtLevel(*h.value, -6.0);
    if (!CHECK(p.hasValue()))
        return;
    const Segment3& a = p.value->first;
    const Segment3& b = p.value->second;
    const Ref r = refOf(*h.value);
    const double E = boundLocal(r, a.end());
    std::printf("V8.4 demonstration: split point (%.17g, %.17g, %.17g), turns %d and %d\n", a.end().x, a.end().y,
                a.end().z, a.turns(), b.turns());
    GW("V8.4 Z = -6 split point is (-10, 0, -6)", ddist(D3{DD(-10.0), DD(0.0), DD(-6.0)}, a.end()), E);
    GW("V8.4 split point within epsL / 4", ddist(D3{DD(-10.0), DD(0.0), DD(-6.0)}, a.end()), p.tolerance.length / 4.0);
    GW("V8.4 axial coordinate -6 bit for bit (wrong)", a.end().z == -6.0 && b.start() == a.end() ? 0.0 : 1.0, 0.0);
    GW("V8.4 pieces of one and a half turns (wrong)",
       a.turns() == 1 && b.turns() == 1 && a.kind() == SegmentKind3::Helix && b.kind() == SegmentKind3::Helix ? 0.0
                                                                                                                : 1.0,
       0.0);
    const Result3<Segment3> j = join(a, b);
    GW("V8.4 original recovered bit for bit (wrong)", j.hasValue() && *j.value == *h.value ? 0.0 : 1.0, 0.0);
    const DD half = sqrt(DD(30.0) * ddPi() * DD(30.0) * ddPi() + DD(36.0));
    const double hv = static_cast<double>(half);
    for (const Segment3* sp : {&a, &b}) {
        const Result3<double> L = length(*sp);
        GW("V7.3 each half has length hypot(30 pi, 6), units of L",
           std::fabs(static_cast<double>(DD(*L.value) - half)) / hv, 32.0 * u + E / hv);
    }
    std::printf("V7.3 demonstration: hypot(30 pi, 6) = %.17g, pieces %.17g and %.17g\n", hv, *length(a).value,
                *length(b).value);
    // V9.3: its box is [-10, 10] x [-10, 10] x [-12, 0].
    const Result3<Box3> bx = bounds3(*h.value);
    if (CHECK(bx.hasValue())) {
        const Box3 B = *bx.value;
        GW("V9.3 demonstration box contains [-10, 10]^2 x [-12, 0] (wrong)",
           B.xmin <= -10 && B.ymin <= -10 && B.zmin <= -12 && B.xmax >= 10 && B.ymax >= 10 && B.zmax >= 0 ? 0.0 : 1.0,
           0.0);
        const double slack = std::max({-10 - B.xmin, -10 - B.ymin, -12 - B.zmin, B.xmax - 10, B.ymax - 10, B.zmax});
        GW("V9.3 demonstration box tight", slack, bx.tolerance.length / 2.0);
    }
}

// ---- V9: bounds.

// The exact extremum of world coordinate i over the curve (double-double): the ends and every
// stationary point, found on a grid and refined by bisection on the derivative.
void refExtrema(const Ref& r, const Frame3& f, int i, double& lo, double& hi)
{
    auto coordAt = [&](const DD& t) {
        const D3 p = f == Frame3() ? r.at(t) : liftD(f, r.at(t));
        return i == 0 ? p.x : (i == 1 ? p.y : p.z);
    };
    auto derivAt = [&](const DD& t) {
        const D3 d = f == Frame3() ? r.derivative(t) : liftVD(f, r.derivative(t));
        return i == 0 ? d.x : (i == 1 ? d.y : d.z);
    };
    DD mn = coordAt(DD(0.0)), mx = mn;
    auto take = [&](const DD& v) {
        if (v < mn)
            mn = v;
        if (mx < v)
            mx = v;
    };
    take(coordAt(DD(1.0)));
    if (!r.line) {
        const int n = 64 * (r.k + 1);
        // Only the first and last turns hold the extremes (the values at one phase of
        // successive turns change linearly); every turn is scanned for k <= 4.
        DD prev = derivAt(DD(0.0));
        for (int j = 1; j <= n; ++j) {
            if (r.k > 4) {
                const int turn = j * (r.k + 1) / n;
                if (turn > 1 && turn < r.k - 1)
                    continue;
            }
            const DD t1 = DD(j) / DD(n);
            const DD t0 = DD(j - 1) / DD(n);
            const DD d1 = derivAt(t1);
            const DD d0 = derivAt(t0);
            prev = d1;
            if ((d0.hi < 0.0) != (d1.hi < 0.0)) {
                DD a = t0, b = t1, da = d0;
                for (int it = 0; it < 110; ++it) {
                    const DD m = (a + b) * DD(0.5);
                    const DD dm = derivAt(m);
                    if ((dm.hi < 0.0) == (da.hi < 0.0)) {
                        a = m;
                        da = dm;
                    } else {
                        b = m;
                    }
                }
                take(coordAt((a + b) * DD(0.5)));
            }
        }
        (void)prev;
    }
    lo = static_cast<double>(mn);
    hi = static_cast<double>(mx);
}

void t9Bounds(std::uint64_t seed, long count)
{
    Rng rng(seed);
    for (long c = 0; c < count; ++c) {
        const double scale = std::ldexp(1.0, rng.range(-20, 20));
        int family = 0;
        Segment3 s = randomSegment(rng, scale, Point3{}, family);
        if (s.turns() > 50)
            s = randomCircular(rng, scale, 0, Point3{});
        const Frame3 f = randomFrame(rng, scale, false);
        setCase("t9Bounds", seed, c, segHex(s));
        const Result3<Box3> bx = bounds3(s, f);
        if (!CHECK(bx.hasValue()))
            continue;
        const Ref r = refOf(s);
        const Box3 B = *bx.value;
        const double lo3[3] = {B.xmin, B.ymin, B.zmin}, hi3[3] = {B.xmax, B.ymax, B.zmax};
        double D = 0.0;
        {
            const Box3 lb = *bounds3(s).value;
            D = std::sqrt(3.0) * std::max({std::fabs(lb.xmin), std::fabs(lb.xmax), std::fabs(lb.ymin),
                                           std::fabs(lb.ymax), std::fabs(lb.zmin), std::fabs(lb.zmax)});
        }
        for (int i = 0; i < 3; ++i) {
            double lo = 0.0, hi = 0.0;
            refExtrema(r, f, i, lo, hi);
            const double out = std::max(lo3[i] - lo, hi - hi3[i]);
            GW("V9.1 bounds contain the exact extrema (excess)", std::max(0.0, out), 0.0);
            GW("V9.2 each face within epsL / 2 + 12 u D of the exact extremum",
               std::max(lo - lo3[i], hi3[i] - hi), bx.tolerance.length / 2.0 + 12.0 * u * D);
        }
        // Dense samples inside.
        for (int j = 0; j <= 32; ++j) {
            const D3 p = f == Frame3() ? r.at(DD(j) / DD(32)) : liftD(f, r.at(DD(j) / DD(32)));
            const double px = static_cast<double>(p.x), py = static_cast<double>(p.y), pz = static_cast<double>(p.z);
            const bool in = px >= B.xmin && px <= B.xmax && py >= B.ymin && py <= B.ymax && pz >= B.zmin && pz <= B.zmax;
            GW("V9.1 bounds contain dense samples (outside)", in ? 0.0 : 1.0, 0.0);
        }
    }
    // V9.3: circles in tilted planes, closed form: the extent of coordinate i is r sqrt(1 - n_i^2).
    for (long c = 0; c < count / 10 + 10; ++c) {
        const double R = std::ldexp(rng.uniform(0.5, 1.0), rng.range(-10, 10));
        const Frame3 f = randomFrame(rng, R, false);
        const Result3<Segment3> s = arc3(Point3{R, 0, 0}, Point3{R, 0, 0}, Point3{0, 0, 0}, rng.coin(), 0, Axis3::Z);
        // A whole circle needs a turn: equal ends with no turn is refused.
        CHECK(!s.hasValue() && s.reason == Reason3::ZeroLength);
        const Result3<Segment3> full = arc3(Point3{R, 0, 0}, Point3{R, 0, 0}, Point3{0, 0, 0}, rng.coin(), 1, Axis3::Z);
        if (!CHECK(full.hasValue()))
            continue;
        setCase("t9Circles", seed, c, hex({R}));
        const Result3<Box3> bx = bounds3(*full.value, f);
        const Vector3 n = f.zAxis();
        const Point3 o = f.origin();
        const double nn[3] = {n.x, n.y, n.z}, oo[3] = {o.x, o.y, o.z};
        const double lo3[3] = {bx.value->xmin, bx.value->ymin, bx.value->zmin};
        const double hi3[3] = {bx.value->xmax, bx.value->ymax, bx.value->zmax};
        for (int i = 0; i < 3; ++i) {
            const DD ext = DD(R) * sqrt(DD(1.0) - DD(nn[i]) * DD(nn[i]));
            const double lo = static_cast<double>(DD(oo[i]) - ext), hi = static_cast<double>(DD(oo[i]) + ext);
            // The stored axes are unit within 8 u (V1.3): the exact extent of the lifted circle is
            // within 8 u R of the closed form for the stored normal.
            const double slackAxes = 16.0 * u * R;
            GW("V9.3 circle box contains the closed-form extent (excess)",
               std::max(0.0, std::max(lo3[i] - lo, hi - hi3[i]) - slackAxes), 0.0);
            GW("V9.3 circle box faces within epsL / 2 of the closed form", std::max(lo - lo3[i], hi3[i] - hi),
               bx.tolerance.length / 2.0 + slackAxes);
        }
    }
}

// ---- V10, V11: exact contacts. An integer oracle for small-integer data (exact in 64 bits).

using I = long long;

int sgn(I x) { return x > 0 ? 1 : (x < 0 ? -1 : 0); }

// The sign of a + b sqrt(d), d >= 0 (|a|, |b| below 2^31, d below 2^62 / b^2).
int sgnPlusSqrt(I a, I b, I d)
{
    const int sa = sgn(a), sb = d == 0 ? 0 : sgn(b);
    if (sb == 0)
        return sa;
    if (sa == 0 || sa == sb)
        return sb;
    const I c = a * a - b * b * d;
    return c == 0 ? 0 : (c > 0 ? sa : sb);
}

struct OracleContact {
    int kind = 0;          // 0 crossing, 1 tangent, 2 coincident
    int at = -1;           // 0: t = 0, 1: t = 1, -1 interior
    double t = 0.0;        // reference parameter (double-double, rounded)
};

// The oracle's contacts of an integer arc or helix (anchor = start) with an integer plane whose
// normal is perpendicular (mu = mv = 0) or parallel (nw = 0) to the axis, or any for an arc.
std::vector<OracleContact> oracleCircular(I cu, I cv, I su, I sv, I sw, I eu, I ev, I ew, int dir, int k, I mu, I mv, I nw,
                                          I pu, I pv, I pw)
{
    std::vector<OracleContact> out;
    const DD twoPi = DD(2.0) * ddPi();
    const I dSu = su - cu, dSv = sv - cv, dEu = eu - cu, dEv = ev - cv;
    // beta and its class.
    const I crSE = dSu * dEv - dSv * dEu, dtSE = dSu * dEu + dSv * dEv;
    const int qE = crSE == 0 ? (dtSE > 0 ? 0 : 2) : (dir * sgn(crSE) > 0 ? 1 : 3);
    DD beta = qE == 0 ? DD(0.0) : atan2(DD(static_cast<double>(dir * crSE)), DD(static_cast<double>(dtSE)));
    if (beta.hi < 0.0)
        beta = beta + twoPi;
    const DD Theta = beta + DD(static_cast<double>(k)) * twoPi;
    if (mu == 0 && mv == 0) {
        if (sw == ew) {
            if (sw == pw)
                out.push_back(OracleContact{2, 0, 0.0});
            return out;
        }
        const I lo = std::min(sw, ew), hi = std::max(sw, ew);
        if (pw < lo || pw > hi)
            return out;
        OracleContact c;
        c.at = pw == sw ? 0 : (pw == ew ? 1 : -1);
        c.t = static_cast<double>(DD(static_cast<double>(pw - sw)) / DD(static_cast<double>(ew - sw)));
        out.push_back(c);
        return out;
    }
    const I D0 = mu * (cu - pu) + mv * (cv - pv) + nw * (sw - pw);
    const I R2 = dSu * dSu + dSv * dSv;
    const I M2 = mu * mu + mv * mv;
    const I Delta = R2 * M2 - D0 * D0;
    if (Delta < 0)
        return out;
    const I Cs = dSu * mv - dSv * mu, Ds = dSu * mu + dSv * mv;
    const I Ce = dEu * mv - dEv * mu, De = dEu * mu + dEv * mv;
    for (int sigma : {1, -1}) {
        if (Delta == 0 && sigma < 0)
            break;
        const int cs = sgnPlusSqrt(-D0 * Cs, sigma * Ds, Delta);
        int cls = 0;
        if (cs == 0)
            cls = sgnPlusSqrt(-D0 * Ds, -sigma * Cs, Delta) > 0 ? 0 : 2;
        else
            cls = dir * cs > 0 ? 1 : 3;
        bool le = cls < qE, eq = false;
        if (cls == qE) {
            if (cls == 0 || cls == 2) {
                le = true;
                eq = true;
            } else {
                const int ce = sgnPlusSqrt(D0 * Ce, -sigma * De, Delta);
                le = dir * ce >= 0;
                eq = ce == 0;
            }
        }
        // The root's angle from the start in double-double.
        const DD sq = sqrt(DD(static_cast<double>(Delta)));
        const DD vu = DD(static_cast<double>(-D0 * mu)) - DD(static_cast<double>(sigma)) * sq * DD(static_cast<double>(mv));
        const DD vv = DD(static_cast<double>(-D0 * mv)) + DD(static_cast<double>(sigma)) * sq * DD(static_cast<double>(mu));
        DD alpha = DD(0.0);
        if (cls == 2)
            alpha = ddPi();
        else if (cls != 0) {
            const DD cr = DD(static_cast<double>(dSu)) * vv - DD(static_cast<double>(dSv)) * vu;
            const DD dt = DD(static_cast<double>(dSu)) * vu + DD(static_cast<double>(dSv)) * vv;
            alpha = atan2(DD(static_cast<double>(dir)) * cr, dt);
            if (alpha.hi < 0.0)
                alpha = alpha + twoPi;
        }
        const int last = cls == 0 ? k : (le ? k : k - 1);
        for (int j = 0; j <= last; ++j) {
            OracleContact c;
            c.kind = Delta == 0 ? 1 : 0;
            if (cls == 0 && j == 0)
                c.at = 0;
            else if (j == k && ((cls == 0 && qE == 0) || (cls != 0 && eq)))
                c.at = 1;
            c.t = c.at == 0 ? 0.0 : (c.at == 1 ? 1.0 : static_cast<double>((alpha + DD(static_cast<double>(j)) * twoPi) / Theta));
            out.push_back(c);
        }
    }
    std::stable_sort(out.begin(), out.end(), [](const OracleContact& a, const OracleContact& b) { return a.t < b.t; });
    return out;
}

void t10Exact(std::uint64_t seed, long count)
{
    Rng rng(seed);
    long cases[4] = {0, 0, 0, 0}, tangents = 0, atEnds = 0, coincident = 0, contacts = 0, wholeTurns = 0;
    for (long c = 0; c < count; ++c) {
        const int fam = static_cast<int>(c % 4);   // 0 line, 1 arc, 2 helix parallel plane, 3 helix perpendicular
        const int sc = rng.range(-30, 30);
        auto S2 = [&](I v) { return std::ldexp(static_cast<double>(v), sc); };
        const Axis3 axis = randomAxis(rng);
        const Frame3 f = randomFrame(rng, std::ldexp(1.0, sc + 6), false);
        auto ri = [&](int lo, int hi) { return static_cast<I>(rng.range(lo, hi)); };
        if (fam == 0) {
            const I a[3] = {ri(-60, 60), ri(-60, 60), ri(-60, 60)};
            I b[3] = {ri(-60, 60), ri(-60, 60), ri(-60, 60)};
            if (a[0] == b[0] && a[1] == b[1] && a[2] == b[2])
                b[2] += 1;
            const I n[3] = {ri(-4, 4), ri(-4, 4), ri(-4, 4)};
            if (n[0] == 0 && n[1] == 0 && n[2] == 0)
                continue;
            I p[3] = {ri(-60, 60), ri(-60, 60), ri(-60, 60)};
            if (rng.coin(0.3))
                for (int i = 0; i < 3; ++i)
                    p[i] = rng.coin() ? a[i] : b[i];   // the plane through an end
            const Segment3 s = *line3(Point3{S2(a[0]), S2(a[1]), S2(a[2])}, Point3{S2(b[0]), S2(b[1]), S2(b[2])}).value;
            const Plane3 pl{Point3{S2(p[0]), S2(p[1]), S2(p[2])},
                            Vector3{static_cast<double>(n[0]), static_cast<double>(n[1]), static_cast<double>(n[2])}};
            setCase("t10Lines", seed, c, segHex(s));
            const Result3<std::vector<Contact3>> r = intersect(s, pl, f);
            if (!CHECK(r.hasValue()))
                continue;
            const I fs = n[0] * (a[0] - p[0]) + n[1] * (a[1] - p[1]) + n[2] * (a[2] - p[2]);
            const I fe = n[0] * (b[0] - p[0]) + n[1] * (b[1] - p[1]) + n[2] * (b[2] - p[2]);
            std::vector<OracleContact> want;
            if (fs == 0 && fe == 0)
                want.push_back(OracleContact{2, 0, 0.0});
            else if (fs == 0)
                want.push_back(OracleContact{0, 0, 0.0});
            else if (fe == 0)
                want.push_back(OracleContact{0, 1, 1.0});
            else if (sgn(fs) != sgn(fe))
                want.push_back(OracleContact{0, -1, static_cast<double>(DD(static_cast<double>(fs)) / DD(static_cast<double>(fs - fe)))});
            ++cases[0];
            bool same = r.value->size() == want.size();
            for (std::size_t i = 0; same && i < want.size(); ++i) {
                const Contact3& got = (*r.value)[i];
                same = static_cast<int>(got.kind) == want[i].kind &&
                       (want[i].at < 0 ? (got.t > 0.0 && got.t < 1.0) : got.t == static_cast<double>(want[i].at));
                if (same && want[i].at < 0) {
                    GW("V11.1 line contact parameter, units of t", std::fabs(got.t - want[i].t) / want[i].t, 5.0 * u);
                    GW("V11.1 reported interval holds the exact parameter (wrong)",
                       got.tLow <= want[i].t && want[i].t <= got.tHigh ? 0.0 : 1.0, 0.0);
                }
                if (want[i].kind == 2)
                    ++coincident;
                if (want[i].at >= 0)
                    ++atEnds;
            }
            contacts += static_cast<long>(want.size());
            GW("V10.1 line against a plane: classification (wrong)", same ? 0.0 : 1.0, 0.0);
            continue;
        }
        // An integer circle: centre, a Pythagorean radius vector for the start.
        static const I trip[][3] = {{3, 4, 5}, {5, 12, 13}, {8, 15, 17}, {7, 24, 25}, {20, 21, 29}, {1, 0, 1}, {0, 1, 1}};
        const I* tr = trip[rng.range(0, 6)];
        const I mult = ri(1, 3);
        auto rot = [&](I x, I y, int q, I& ox, I& oy) {
            // a quarter-turn rotation q times (exact), with swapped legs.
            I a = x, b = y;
            for (int i = 0; i < q; ++i) {
                const I t = a;
                a = -b;
                b = t;
            }
            ox = a;
            oy = b;
        };
        const I cu = ri(-30, 30), cv = ri(-30, 30);
        I su = 0, sv = 0, eu = 0, ev = 0;
        rot(tr[0] * mult, tr[1] * mult, rng.range(0, 3), su, sv);
        // The end on the same circle: another Pythagorean point of the same radius (the same
        // triple rotated or reflected), or the start itself for whole turns.
        const int eq = rng.range(0, 4);
        if (eq == 0) {
            eu = su;
            ev = sv;
        } else if (eq == 1) {
            rot(tr[1] * mult, tr[0] * mult, rng.range(0, 3), eu, ev);
        } else {
            rot(tr[0] * mult, tr[1] * mult, rng.range(0, 3), eu, ev);
        }
        su += cu;
        sv += cv;
        eu += cu;
        ev += cv;
        int k = rng.coin(0.6) ? 0 : rng.range(1, 3);
        if (su == eu && sv == ev && k == 0)
            k = 1;
        const int dir = rng.coin() ? 1 : -1;
        const I sw = ri(-20, 20);
        const I ew = fam == 1 ? sw : (rng.coin(0.5) ? sw + ri(1, 30) : sw - ri(1, 30));
        I mu = ri(-4, 4), mv = ri(-4, 4), nw = ri(-4, 4);
        if (fam == 2)
            nw = 0;
        if (fam == 3) {
            mu = 0;
            mv = 0;
            if (nw == 0)
                nw = 1;
        }
        if (mu == 0 && mv == 0 && nw == 0)
            continue;
        I pu = ri(-40, 40), pv = ri(-40, 40), pw = ri(-25, 25);
        if (rng.coin(0.3)) {
            // Through the start or the end, or tangent: the plane through a point of the circle
            // with the normal along the radius there.
            const int w = rng.range(0, 2);
            if (w == 0) {
                pu = su;
                pv = sv;
                pw = sw;
            } else if (w == 1) {
                pu = eu;
                pv = ev;
                pw = ew;
            } else if (fam != 3) {
                I tu = 0, tv = 0;
                rot(tr[0] * mult, tr[1] * mult, rng.range(0, 3), tu, tv);
                pu = cu + tu;
                pv = cv + tv;
                mu = tu;
                mv = tv;
                if (fam == 1)
                    nw = 0;
            }
        }
        if (fam == 3 && rng.coin(0.4))
            pw = rng.coin() ? sw : ew;
        const Point3 S = xyzOf(U3{S2(su), S2(sv), S2(sw)}, axis), E = xyzOf(U3{S2(eu), S2(ev), S2(ew)}, axis);
        const Point3 C = xyzOf(U3{S2(cu), S2(cv), 0.0}, axis);
        const Result3<Segment3> sr = arc3(S, E, C, dir < 0, k, axis);
        if (!CHECK(sr.hasValue()))
            continue;
        const Segment3 s = *sr.value;
        const Point3 P = xyzOf(U3{S2(pu), S2(pv), S2(pw)}, axis);
        const Point3 Nn = xyzOf(U3{static_cast<double>(mu), static_cast<double>(mv), static_cast<double>(nw)}, axis);
        const Plane3 pl{P, Vector3{Nn.x, Nn.y, Nn.z}};
        setCase("t10Circular", seed, c, segHex(s) + " plane " + hex({P.x, P.y, P.z, Nn.x, Nn.y, Nn.z}));
        const Result3<std::vector<Contact3>> r = intersect(s, pl, f);
        const std::vector<OracleContact> want =
            oracleCircular(cu, cv, su, sv, sw, eu, ev, ew, dir, k, mu, mv, nw, pu, pv, pw);
        if (!CHECK(r.hasValue()))
            continue;
        ++cases[fam];
        if (su == eu && sv == ev)
            ++wholeTurns;
        bool same = r.value->size() == want.size();
        for (std::size_t i = 0; same && i < want.size(); ++i) {
            const Contact3& got = (*r.value)[i];
            same = static_cast<int>(got.kind) == want[i].kind &&
                   (want[i].at < 0 ? true : got.t == static_cast<double>(want[i].at));
            if (want[i].kind == 1)
                ++tangents;
            if (want[i].kind == 2)
                ++coincident;
            if (want[i].at >= 0)
                ++atEnds;
            if (same && want[i].at < 0 && want[i].kind != 2) {
                const char* id = fam == 3 ? "V11.1 perpendicular plane contact parameter, units of t"
                                          : "V11.1 sinusoid contact parameter, units of t";
                GW(id, std::fabs(got.t - want[i].t) / want[i].t, fam == 3 ? 4.0 * u : 40.0 * u);
                GW("V11.1 reported interval holds the exact parameter (wrong)",
                   got.tLow <= want[i].t * (1.0 + 2.0 * u) && want[i].t * (1.0 - 2.0 * u) <= got.tHigh ? 0.0 : 1.0, 0.0);
            }
            if (i > 0)
                GW("V11.1 parameters nondecreasing (wrong)", got.t >= (*r.value)[i - 1].t ? 0.0 : 1.0, 0.0);
            GW("V11.1 contact point is pointAt(t) (wrong)", got.point == *pointAt(s, got.t, f).value ? 0.0 : 1.0, 0.0);
        }
        contacts += static_cast<long>(want.size());
        const char* id = fam == 1 ? "V10.2 arc against a plane: classification (wrong)"
                                  : (fam == 2 ? "V10.3 helix against a parallel plane: classification (wrong)"
                                              : "V10.4 helix against a perpendicular plane: classification (wrong)");
        if (!same) {
            std::printf("  got %zu contacts, oracle %zu:", r.value->size(), want.size());
            for (const Contact3& g : *r.value)
                std::printf(" (%d %.17g)", static_cast<int>(g.kind), g.t);
            std::printf(" |");
            for (const OracleContact& w : want)
                std::printf(" (%d %d %.17g)", w.kind, w.at, w.t);
            std::printf("\n");
        }
        GW(id, same ? 0.0 : 1.0, 0.0);
    }
    std::printf("V10: %ld lines, %ld arcs, %ld helices against parallel planes, %ld against perpendicular planes; "
                "%ld contacts, %ld tangent, %ld at an end, %ld coincident, %ld whole-turn segments\n",
                cases[0], cases[1], cases[2], cases[3], contacts, tangents, atEnds, coincident, wholeTurns);
}

// ---- V11.2: contacts within rounding of an end. A reported t of 0 or 1 is an exact contact at
// that end (tLow == tHigh == t, the plane through the end exactly); any other contact has t
// strictly inside (0, 1) and its interval holds the exact parameter.

// The exact plane function n . (x - p) (double-double; exact zero when x == p).
DD planeAt(const Plane3& pl, Point3 x)
{
    return DD(pl.normal.x) * diff(x.x, pl.point.x) + DD(pl.normal.y) * diff(x.y, pl.point.y) +
           DD(pl.normal.z) * diff(x.z, pl.point.z);
}

void t11Ends(std::uint64_t seed, long count)
{
    Rng rng(seed);
    long contacts = 0, ends = 0, nearEnds = 0;
    // One contact against its exact parameter tStar (exact at an end: 0 or 1).
    auto checkContact = [&](const Contact3& ct, const DD& tStar, bool endExact) {
        ++contacts;
        if (ct.t == 0.0 || ct.t == 1.0) {
            ++ends;
            GW("V11.2 a contact reported at t = 0 or 1 is exact at that end (wrong)",
               endExact && ct.tLow == ct.t && ct.tHigh == ct.t && static_cast<double>(tStar) == ct.t ? 0.0 : 1.0, 0.0);
            return;
        }
        if (static_cast<double>(tStar) > 1.0 - 0x1p-40 || static_cast<double>(tStar) < 0x1p-40)
            ++nearEnds;
        GW("V11.2 an interior contact: t inside (0, 1), its interval holds the exact parameter (wrong)",
           !endExact && ct.tLow <= ct.t && ct.t <= ct.tHigh && DD(ct.tLow) <= tStar && tStar <= DD(ct.tHigh) ? 0.0
                                                                                                         : 1.0,
           0.0);
    };
    for (long c = 0; c < count; ++c) {
        const double scale = std::ldexp(1.0, rng.range(-20, 20));
        const double e = std::ldexp(1.0, -rng.range(1, 90));
        const double tNear = rng.coin() ? e : 1.0 - e;
        if (c % 2 == 0) {
            // A line against a plane through (or next to) its point near an end.
            const Segment3 s = randomLine(rng, scale, Point3{});
            Point3 p = *pointAt(s, tNear).value;
            if (rng.coin(0.3))
                p.x = std::nextafter(p.x, rng.coin() ? 1e300 : -1e300);
            const Plane3 pl{p, Vector3{unit(rng), unit(rng), unit(rng)}};
            setCase("t11Ends", seed, c, segHex(s) + " plane " + hex({p.x, p.y, p.z, pl.normal.x, pl.normal.y, pl.normal.z}));
            const Result3<std::vector<Contact3>> r = intersect(s, pl);
            if (!CHECK(r.hasValue()))
                continue;
            const DD f0 = planeAt(pl, s.start()), f1 = planeAt(pl, s.end());
            for (const Contact3& ct : *r.value) {
                if (ct.kind == ContactKind3::Coincident)
                    continue;
                const bool atS = f0.hi == 0.0, atE = f1.hi == 0.0;
                const DD tStar = atS ? DD(0.0) : (atE ? DD(1.0) : f0 / (f0 - f1));
                checkContact(ct, tStar, atS || atE);
            }
        } else {
            // A helix against a plane perpendicular to its axis at a level near an end.
            Segment3 s;
            do
                s = randomCircular(rng, scale, rng.range(0, 4), Point3{});
            while (s.kind() != SegmentKind3::Helix);
            const Ref r = refOf(s);
            double level = r.S.w + tNear * (r.E.w - r.S.w);
            if (rng.coin(0.3))
                level = std::nextafter(rng.coin() ? r.E.w : r.S.w, rng.coin() ? 1e300 : -1e300);
            const Point3 p = xyzOf(U3{0.0, 0.0, level}, r.axis), n = xyzOf(U3{0.0, 0.0, 1.0}, r.axis);
            const Plane3 pl{p, Vector3{n.x, n.y, n.z}};
            setCase("t11Ends", seed, c, segHex(s) + " level " + hex({level}));
            const Result3<std::vector<Contact3>> res = intersect(s, pl);
            if (!CHECK(res.hasValue()))
                continue;
            for (const Contact3& ct : *res.value) {
                const bool atS = level == r.S.w, atE = level == r.E.w;
                const DD tStar = atS ? DD(0.0) : (atE ? DD(1.0) : diff(level, r.S.w) / diff(r.E.w, r.S.w));
                checkContact(ct, tStar, atS || atE);
            }
        }
    }
    // Fixed: roots within 2^-80 of the end (the computed parameter rounds to 1).
    setCase("t11Fixed", 0, 0);
    const DD halfPi = ddPi() * DD(0.5);
    const Segment3 ln = *line3(Point3{0, 0, 0}, Point3{1, 1, 0}).value;
    const Result3<std::vector<Contact3>> rl = intersect(ln, Plane3{Point3{1, 0, 0}, Vector3{1, 0x1p-80, 0}});
    if (CHECK(rl.hasValue() && rl.value->size() == 1))
        checkContact(rl.value->front(), DD(1.0) / (DD(1.0) + DD(0x1p-80)), false);
    const Segment3 arc = *arc3(Point3{1, 0, 0}, Point3{0, 1, 0}, Point3{0, 0, 0}, false).value;
    const Segment3 hel = *arc3(Point3{1, 0, 0}, Point3{0, 1, 5}, Point3{0, 0, 0}, false).value;
    for (const Segment3& sg : {arc, hel}) {
        const Result3<std::vector<Contact3>> ra = intersect(sg, Plane3{Point3{0x1p-80, 0, 0}, Vector3{1, 0, 0}});
        if (CHECK(ra.hasValue() && ra.value->size() == 1))
            checkContact(ra.value->front(), acos(DD(0x1p-80)) / halfPi, false);
    }
    std::printf("V11.2: %ld contacts, %ld exact at an end, %ld interior within 2^-40 of an end\n", contacts, ends,
                nearEnds);
}

// ---- V12: the oblique helix.

void t12Oblique(std::uint64_t seed, long count)
{
    Rng rng(seed);
    long resolved = 0, unresolved = 0, roots = 0, tangentPlanes = 0, nearPlanes = 0, nearUnresolved = 0;
    long deepPlanes = 0, deepUnresolved = 0, deepRoots = 0;
    for (long c = 0; c < count; ++c) {
        const double scale = std::ldexp(1.0, rng.range(-20, 20));
        Segment3 s;
        for (;;) {
            s = randomCircular(rng, scale, rng.coin(0.8) ? 0 : 1, Point3{});
            if (s.kind() == SegmentKind3::Helix && s.turns() <= 6)
                break;
        }
        if (rng.coin(0.3)) {
            // more turns
            const Point3 a = s.start(), b = s.end();
            const Result3<Segment3> m = arc3(a, b, s.centre(), s.direction() < 0, rng.range(5, 24), s.axis());
            if (m.hasValue() && m.value->kind() == SegmentKind3::Helix)
                s = *m.value;
        }
        const Ref r = refOf(s);
        const Frame3 f = randomFrame(rng, scale, false);
        // The plane: through a point of the curve or near it, an oblique normal; a fifth of the
        // points at an end or within 2^-50 to 2^-20 of one (a tangency there lies in the first
        // or last enclosure of a stationary point, decided by the exact signs at the ends).
        double tp = rng.uniform();
        const int endPick = rng.range(0, 19);
        if (endPick == 0)
            tp = 0.0;
        else if (endPick == 1)
            tp = 1.0;
        else if (endPick == 2)
            tp = std::ldexp(1.0, -rng.range(20, 50));
        else if (endPick == 3)
            tp = 1.0 - std::ldexp(1.0, -rng.range(20, 50));
        const DD t0 = DD(tp);
        const D3 q = r.at(t0);
        Vector3 n{unit(rng), unit(rng), unit(rng)};
        bool tangent = false;
        if (rng.coin(0.25)) {
            // Tangent at t0: the normal perpendicular to the tangent there (rounded).
            const D3 d = r.derivative(t0);
            const Vector3 dv{static_cast<double>(d.x), static_cast<double>(d.y), static_cast<double>(d.z)};
            n = cross(dv, Vector3{unit(rng), unit(rng), unit(rng)});
            tangent = true;
        }
        const U3 nu = uvwOf(Point3{n.x, n.y, n.z}, r.axis);
        if (nu.u == 0.0 && nu.v == 0.0)
            continue;
        if (nu.w == 0.0)
            continue;
        Point3 p0{static_cast<double>(q.x), static_cast<double>(q.y), static_cast<double>(q.z)};
        if (!tangent && rng.coin(0.5))
            p0 = Point3{p0.x + scale * 0.3 * unit(rng), p0.y + scale * 0.3 * unit(rng), p0.z + scale * 0.3 * unit(rng)};
        bool shifted = false, deep = false;
        if (tangent && rng.coin(0.5)) {
            // Near-tangent: the tangent plane moved along its normal by r 2^-8 to r 2^-30 (two
            // close roots or none), or by r 2^-40 to r 2^-60 (the roots, if any, inside the
            // enclosure of the stationary point, where the error bound decides).
            deep = rng.coin(0.5);
            const double nn = std::sqrt(n.x * n.x + n.y * n.y + n.z * n.z);
            const double d = static_cast<double>(r.R) *
                             std::ldexp(rng.coin() ? 1.0 : -1.0, deep ? -rng.range(40, 60) : -rng.range(8, 30)) / nn;
            p0 = Point3{p0.x + d * n.x, p0.y + d * n.y, p0.z + d * n.z};
            shifted = true;
        }
        const Plane3 pl{p0, n};
        if (tangent && !shifted)
            ++tangentPlanes;
        if (shifted)
            ++nearPlanes;
        if (deep)
            ++deepPlanes;
        setCase("t12Oblique", seed, c, segHex(s) + " plane " + hex({p0.x, p0.y, p0.z, n.x, n.y, n.z}));
        const Result3<std::vector<Contact3>> res = intersect(s, pl, f);
        // Reference: f(t) = n . (P(t) - p0) in double-double. A grid of 256 cells per turn; each
        // cell split at the zeros of f' in it (f' = n . P', bisected), so that a pair of close
        // roots about a stationary point inside one cell is found; every sign change bisected.
        auto fr = [&](const DD& t) {
            const D3 p = r.at(t);
            return DD(n.x) * (p.x - DD(p0.x)) + DD(n.y) * (p.y - DD(p0.y)) + DD(n.z) * (p.z - DD(p0.z));
        };
        auto dfr = [&](const DD& t) {
            const D3 d = r.derivative(t);
            return DD(n.x) * d.x + DD(n.y) * d.y + DD(n.z) * d.z;
        };
        auto bisectOn = [](auto&& fn, DD a, DD b, DD fa) {
            for (int it = 0; it < 110; ++it) {
                const DD m = (a + b) * DD(0.5);
                const DD fm = fn(m);
                if (fm.hi == 0.0)
                    return m;
                if ((fm.hi < 0.0) == (fa.hi < 0.0)) {
                    a = m;
                    fa = fm;
                } else {
                    b = m;
                }
            }
            return (a + b) * DD(0.5);
        };
        const int N = 256 * (r.k + 1);
        std::vector<double> refRoots;
        std::vector<DD> knots{DD(0.0)};
        {
            DD prevT = DD(0.0), prevD = dfr(prevT);
            for (int j = 1; j <= N; ++j) {
                const DD t = DD(j) / DD(N);
                const DD dv = dfr(t);
                if (prevD.hi != 0.0 && dv.hi != 0.0 && (dv.hi < 0.0) != (prevD.hi < 0.0))
                    knots.push_back(bisectOn(dfr, prevT, t, prevD));
                knots.push_back(t);
                prevT = t;
                prevD = dv;
            }
        }
        DD prevT = knots[0];
        DD prevF = fr(prevT);
        if (prevF.hi == 0.0)
            refRoots.push_back(0.0);
        for (std::size_t j = 1; j < knots.size(); ++j) {
            const DD t = knots[j];
            const DD v = fr(t);
            if (v.hi == 0.0) {
                refRoots.push_back(static_cast<double>(t));
            } else if (prevF.hi != 0.0 && (v.hi < 0.0) != (prevF.hi < 0.0)) {
                refRoots.push_back(static_cast<double>(bisectOn(fr, prevT, t, prevF)));
            }
            prevT = t;
            prevF = v;
        }
        roots += static_cast<long>(refRoots.size());
        if (deep)
            deepRoots += static_cast<long>(refRoots.size());
        // V12.5: the library's plane function against the exact one (both with the scaled normal),
        // at random parameters, near the ends and at the reference roots.
        detail3::Geom geo;
        Reason3 gwhy;
        const detail::ExtendedPrecision precision;
        if (!CHECK(detail3::makeGeom(s, geo, gwhy)))
            continue;
        const detail3::LocalPlane L = detail3::localPlaneOf(pl, r.axis);
        const detail3::ObliqueFunction ob = detail3::obliqueFunction(geo, L);
        auto exactF = [&](const DD& t) {
            const DD ang = r.Theta * t;
            const DD cs = cos(ang), sn = sin(ang);
            const DD pu = DD(r.cu) + r.R * (cs * r.Xu + sn * r.Yu);
            const DD pv = DD(r.cv) + r.R * (cs * r.Xv + sn * r.Yv);
            const DD pw = DD(r.S.w) + r.h * t;
            return DD(L.mu) * (pu - DD(L.pu)) + DD(L.mv) * (pv - DD(L.pv)) + DD(L.nw) * (pw - DD(L.pw));
        };
        {
            std::vector<double> ts{0.0, 1.0, rng.uniform(), rng.uniform(), std::ldexp(1.0, -rng.range(1, 60)),
                                   1.0 - std::ldexp(1.0, -rng.range(1, 53))};
            for (double t : refRoots)
                ts.push_back(t);
            for (double t : ts) {
                const double got = ob.value(t);
                GW("V12.5 plane function within E_f of the exact one",
                   static_cast<double>(abs(DD(got) - exactF(DD(t)))), ob.Ef);
            }
        }
        if (!res.hasValue()) {
            if (!CHECK(res.status == Status3::NumericFailure && res.reason == Reason3::UnresolvedContact))
                continue;
            ++unresolved;
            if (shifted)
                ++nearUnresolved;
            if (deep)
                ++deepUnresolved;
            GW("V12.4 unresolved interval inside [0, 1] and not empty (wrong)",
               res.tLow >= 0.0 && res.tHigh <= 1.0 && res.tLow <= res.tHigh ? 0.0 : 1.0, 0.0);
            // The interval holds the undecided contact: the exact f at its middle is within what
            // the error bound cannot decide (2 E_f, at a point of the interval) plus its change
            // over half the interval.
            const DD mid = (DD(res.tLow) + DD(res.tHigh)) * DD(0.5);
            GW("V12.4 unresolved interval: |f| at its middle within 2 E_f + F' w / 2",
               static_cast<double>(abs(exactF(mid))),
               (2.0 * ob.Ef + 0.5 * ob.Fmax * (res.tHigh - res.tLow)) * (1.0 + 0x1p-20));
            continue;
        }
        ++resolved;
        const double epsT = res.tolerance.parameter;
        for (const Contact3& ct : *res.value) {
            GW("V12.2 bracket width, units of epsT", (ct.tHigh - ct.tLow) / epsT, 0.25);
            // A sign change (or a zero) of the reference between the bracket's ends.
            const DD fl = fr(DD(ct.tLow)), fh = fr(DD(ct.tHigh));
            bool change = fl.hi == 0.0 || fh.hi == 0.0 || (fl.hi < 0.0) != (fh.hi < 0.0);
            if (ct.tLow == ct.tHigh && (ct.t == 0.0 || ct.t == 1.0)) {
                // An exact contact at an end: the reference's value there is 0 within its own
                // rounding (double-double).
                const double nmax = std::max({std::fabs(n.x), std::fabs(n.y), std::fabs(n.z)});
                const double size = maxAbs(p0) + static_cast<double>(r.R) + std::fabs(static_cast<double>(r.h)) +
                                    std::max(std::fabs(r.cu), std::fabs(r.cv));
                change = static_cast<double>(abs(fl)) <= 0x1p-95 * nmax * size;
            }
            GW("V12.3 every bracket holds a sign change (wrong)", change ? 0.0 : 1.0, 0.0);
        }
        for (double t : refRoots) {
            bool in = false;
            for (const Contact3& ct : *res.value)
                in = in || (t >= ct.tLow - 0x1p-60 && t <= ct.tHigh + 0x1p-60);
            GW("V12.1 every reference root in a reported bracket (missed)", in ? 0.0 : 1.0, 0.0);
        }
    }
    std::printf("V12: %ld resolved, %ld unresolved (NumericFailure), %ld reference roots, %ld tangent planes, %ld "
                "near-tangent planes (%ld of them unresolved); %ld of them moved r 2^-40 to r 2^-60 (%ld unresolved, "
                "%ld reference roots)\n",
                resolved, unresolved, roots, tangentPlanes, nearPlanes, nearUnresolved, deepPlanes, deepUnresolved,
                deepRoots);
}

// ---- V13: planar paths.

bool samePath(const Path& a, const Path& b)
{
    if (a.closed != b.closed || a.v.size() != b.v.size())
        return false;
    for (std::size_t i = 0; i < a.v.size(); ++i) {
        const Vertex& x = a.v[i];
        const Vertex& y = b.v[i];
        if (!(x.p.x == y.p.x && x.p.y == y.p.y && x.bulge == y.bulge && x.tag.path == y.tag.path &&
              x.tag.seg == y.tag.seg && x.tag.user == y.tag.user))
            return false;
    }
    return true;
}

// The planar exact arc from a to b with bulge (double-double): its point at angle fraction s.
D3 planarArcAt(Point a, Point b, double bulge, const DD& s, const DD& level)
{
    const DD ax(a.x), ay(a.y);
    const DD wx = diff(b.x, a.x), wy = diff(b.y, a.y);
    if (bulge == 0.0)
        return {ax + s * wx, ay + s * wy, level};
    const DD B(bulge);
    const DD lam = (DD(1.0) - B * B) / (DD(4.0) * B);
    const DD cx = (ax + DD(b.x)) * DD(0.5) - lam * wy, cy = (ay + DD(b.y)) * DD(0.5) + lam * wx;
    const DD sweep = DD(4.0) * atan(B);
    const DD ang = sweep * s;
    const DD c = cos(ang), sn = sin(ang);
    const DD rx = ax - cx, ry = ay - cy;
    return {cx + c * rx - sn * ry, cy + sn * rx + c * ry, level};
}

Path randomPlanar(Rng& rng, double scale, int& arcs)
{
    Path p;
    const int n = rng.range(2, 7);
    arcs = 0;
    for (int i = 0; i < n; ++i) {
        Vertex v;
        v.p = Point{scale * unit(rng), scale * unit(rng)};
        const int kind = rng.range(0, 4);
        v.bulge = kind == 0 ? 0.0 : (kind == 1 ? (rng.coin() ? 1.0 : -1.0) : rng.uniform(-2.0, 2.0));
        if (v.bulge != 0.0)
            ++arcs;
        v.tag.path = 7;
        v.tag.seg = i;
        v.tag.user = rng.range(0, 100);
        p.v.push_back(v);
    }
    p.closed = rng.coin();
    if (!p.closed) {
        // The last vertex of an open path starts no segment: a point only, as the builders make it.
        p.v.back().bulge = 0.0;
        p.v.back().tag = Tag();
    }
    return p;
}

void t13Planar(std::uint64_t seed, long count)
{
    Rng rng(seed);
    long trips = 0, other = 0;
    for (long c = 0; c < count; ++c) {
        const double scale = std::ldexp(1.0, rng.range(-20, 20));
        int arcs = 0;
        const Path planar = randomPlanar(rng, scale, arcs);
        const Frame3 f = randomFrame(rng, scale, rng.coin(0.2));
        const double level = rng.coin(0.3) ? 0.0 : scale * unit(rng);
        setCase("t13Planar", seed, c);
        const Result3<Path3> lifted = liftPath(planar, f, level);
        if (!CHECK(lifted.hasValue()))
            continue;
        const Result3<Path> back = planarPath(*lifted.value, f, level);
        ++trips;
        GW("V13.1 lifted and recovered in the same frame bit for bit (wrong)",
           back.hasValue() && samePath(*back.value, planar) ? 0.0 : 1.0, 0.0);
        // The lifted curves against the planar curves (local coordinates, same fraction of the turn).
        for (std::size_t i = 0; i < lifted.value->size(); ++i) {
            const Segment3& s = lifted.value->segments()[i];
            const Ref r = refOf(s);
            const Point a = planar.start(i), b = planar.end(i);
            const double bulge = planar.v[i].bulge;
            const double wl = std::hypot(b.x - a.x, b.y - a.y);
            const double Mx = std::max({std::fabs(a.x + b.x), std::fabs(a.y + b.y)}) * 0.5;
            const double lam = bulge == 0.0 ? 0.0 : std::fabs((1.0 - bulge * bulge) / (4.0 * bulge));
            const double beta = std::fabs(4.0 * std::atan(bulge));
            const double X = std::max({maxAbs(s.start()), maxAbs(s.end()), maxAbs(s.centre())});
            const double bound =
                6.0 * std::min(beta, 2.0) * (2.0 * u * Mx + 7.0 * u * lam * wl + ulpOf(X)) + 4.0 * u * wl + 2.0 * ulpOf(X);
            for (int j = 0; j <= 4; ++j) {
                const DD sfrac = DD(j) / DD(4);
                const D3 want = planarArcAt(a, b, bulge, sfrac, DD(level));
                GW("V13.2 lifted curve against the planar curve", ddist(r.at(sfrac), want), bound);
            }
        }
        // Another frame of the same plane: the origin moved in the plane and the x axis turned.
        const Vector3 z = f.zAxis();
        const Point3 o2 = lift(f, Point3{scale * unit(rng), scale * unit(rng), 0.0}).value.value();
        const Vector3 hint{unit(rng), unit(rng), unit(rng)};
        const Result3<Frame3> f2 = makeFrame(o2, rng.coin(0.5) ? z : -z, hint);
        if (!f2.hasValue())
            continue;
        const Result3<Point3> lv = project(*f2.value, lift(f, Point3{0.0, 0.0, level}).value.value());
        const double level2 = lv.value->z;
        const Result3<Path> other2 = planarPath(*lifted.value, *f2.value, level2);
        if (!other2.hasValue()) {
            // Only when the carried ends are off the plane by more than epsL (rounding): never
            // for work near the frames' origins.
            CHECK(other2.status == Status3::Unsupported);
            continue;
        }
        ++other;
        const double eps = other2.tolerance.length;
        // Each recovered vertex against the exact image of the original vertex, and each recovered
        // arc against the original curve at the same fraction.
        const Path& q = *other2.value;
        std::size_t vi = 0;
        for (std::size_t i = 0; i < lifted.value->size() && vi < q.v.size(); ++i) {
            const Segment3& s = lifted.value->segments()[i];
            const Ref r = refOf(s);
            const Point a = q.v[vi].p;
            const Point b = vi + 1 < q.v.size() ? q.v[vi + 1].p : q.v[0].p;
            for (int j = 0; j <= 4; ++j) {
                const DD sfrac = DD(j) / DD(4);
                const D3 got = planarArcAt(a, b, q.v[vi].bulge, sfrac, DD(level2));
                const D3 wantW = liftD(f, r.at(sfrac));
                const D3 gotW = liftD(*f2.value, got);
                GW("V13.3 recovered in another frame within epsL / 4", ddist(gotW, wantW), eps / 4.0);
            }
            ++vi;
        }
    }
    // Whole turns, several turns, helices, tilted arcs.
    setCase("t13Fixed", seed, 0);
    const Frame3 w;
    const Segment3 full = *arc3(Point3{3, 4, 2}, Point3{3, 4, 2}, Point3{0, 0, 0}, true, 1).value;
    const Result3<Path3> pf = makePath3(w, {full}, true);
    const Result3<Path> two = planarPath(*pf.value, w, 2.0);
    GW("V13.4 a whole turn becomes two half arcs (wrong)",
       two.hasValue() && two.value->v.size() == 2 && two.value->v[0].bulge == -1.0 && two.value->v[1].bulge == -1.0 &&
               two.value->closed && std::fabs(two.value->v[1].p.x + 3.0) <= 1e-14 &&
               std::fabs(two.value->v[1].p.y + 4.0) <= 1e-14
           ? 0.0
           : 1.0,
       0.0);
    const Segment3 twice = *arc3(Point3{3, 4, 2}, Point3{3, 4, 2}, Point3{0, 0, 0}, true, 2).value;
    const Result3<Path> t2 = planarPath(*makePath3(w, {twice}, true).value, w, 2.0);
    GW("V13.4 two whole turns Unsupported (wrong)",
       !t2.hasValue() && t2.status == Status3::Unsupported && t2.reason == Reason3::NotRepresentable ? 0.0 : 1.0, 0.0);
    const Segment3 helix = *arc3(Point3{3, 4, 2}, Point3{-3, 4, 3}, Point3{0, 0, 0}, false, 0).value;
    const Result3<Path> th = planarPath(*makePath3(w, {helix}).value, w, 2.0);
    GW("V13.4 a helix is not coplanar (wrong)", !th.hasValue() && th.reason == Reason3::NotCoplanar ? 0.0 : 1.0, 0.0);
    const Segment3 tilted = *arc3(Point3{0, 3, 4}, Point3{0, -3, 4}, Point3{0, 0, 0}, false, 0, Axis3::X).value;
    const Result3<Path> tt = planarPath(*makePath3(w, {tilted}).value, w, 4.0);
    GW("V13.4 an arc about another axis is not coplanar (wrong)",
       !tt.hasValue() && tt.reason == Reason3::NotCoplanar ? 0.0 : 1.0, 0.0);
    // A valid planar arc whose rounded centre lands on an end of its very short chord: not
    // representable (the input is valid).
    {
        Path tiny;
        tiny.v.resize(2);
        tiny.v[0].p = Point{1.0, 0.0};
        tiny.v[0].bulge = 1.0;
        tiny.v[1].p = Point{1.0 + 0x1p-52, 0.0};
        const Result3<Path3> lt = liftPath(tiny, w);
        GW("V13.4 a rounded centre on an end: Unsupported NotRepresentable (wrong)",
           inDomain(tiny) && !lt.hasValue() && lt.status == Status3::Unsupported &&
                   lt.reason == Reason3::NotRepresentable && lt.segment == 0
               ? 0.0
               : 1.0,
           0.0);
    }
    // In the path's own frame the ends may lie within epsL of the level, as in another frame.
    {
        Path q;
        q.v.resize(3);
        q.v[0].p = Point{0, 0};
        q.v[0].bulge = 0.5;
        q.v[1].p = Point{1, 0};
        q.v[2].p = Point{1, 1};
        const Path3 lq = *liftPath(q, w, 0.0).value;
        const Result3<Path> near = planarPath(lq, w, 1e-300);
        GW("V13.4 own frame, a level 1e-300 off: accepted (wrong)",
           near.hasValue() && near.value->v.size() == 3 && near.value->v[0].p.x == 0.0 &&
                   std::fabs(near.value->v[0].bulge - 0.5) <= 1e-15
               ? 0.0
               : 1.0,
           0.0);
        // An empty closed path stays closed.
        Path empty;
        empty.closed = true;
        const Result3<Path3> le = liftPath(empty, w);
        const Result3<Path> be = le.hasValue() ? planarPath(*le.value, w) : Result3<Path>();
        GW("V13.4 an empty closed path comes back closed (wrong)",
           le.hasValue() && le.value->closed() && be.hasValue() && be.value->closed && be.value->v.empty() ? 0.0 : 1.0,
           0.0);
    }
    std::printf("V13: %ld round trips, %ld recoveries in another frame\n", trips, other);
}

// ---- V14: tessellation.

void t14Tessellate(std::uint64_t seed, long count)
{
    Rng rng(seed);
    double sagittaRatio = 0.0;
    for (long c = 0; c < count; ++c) {
        const double scale = std::ldexp(1.0, rng.range(-20, 20));
        int family = 0;
        Segment3 s = randomSegment(rng, scale, Point3{}, family);
        if (s.turns() > 8)
            s = randomCircular(rng, scale, 0, Point3{});
        const Frame3 f = randomFrame(rng, scale, false);
        const Ref r = refOf(s);
        // The tolerance of the work: the segment's local and world boxes together.
        const double eps = pointAt(s, 0.0, f).tolerance.length;
        const double dev = std::ldexp(eps, rng.range(1, 24));
        setCase("t14Tessellate", seed, c, segHex(s) + " deviation " + hex({dev}));
        const Result3<std::vector<Point3>> poly = tessellate(s, dev, f);
        if (!poly.hasValue()) {
            CHECK_MSG(poly.status == Status3::ResourceLimit, reasonText(poly.reason));
            continue;
        }
        const std::vector<Point3>& v = *poly.value;
        const std::size_t n = v.size() - 1;
        if (!r.line) {
            // The rule with E at most epsL / 2: at most the chords of sqrt(8 (deviation - epsL / 2) / r).
            const double D = std::min(kPi / 2.0, std::sqrt(8.0 * (dev - eps / 2.0) / static_cast<double>(r.R)));
            const double want = std::ceil(static_cast<double>(r.Theta) / D);
            GW("V14.2 chord count at most the rule's (excess)", std::max(0.0, static_cast<double>(n) - (want + 1.0)), 0.0);
            const double sag = static_cast<double>(r.R) * (1.0 - std::cos(0.5 * static_cast<double>(r.Theta) / static_cast<double>(n)));
            sagittaRatio = std::max(sagittaRatio, sag / dev);
        } else {
            GW("V14.2 one chord per line (wrong)", n == 1 ? 0.0 : 1.0, 0.0);
        }
        // Vertices and chords against the curve at the same parameters.
        for (std::size_t i = 0; i < n; ++i) {
            const double t0 = i == 0 ? 0.0 : static_cast<double>(i) / static_cast<double>(n);
            const double t1 = i + 1 == n ? 1.0 : static_cast<double>(i + 1) / static_cast<double>(n);
            for (int j = 0; j <= 4; ++j) {
                const DD sp = DD(j) / DD(4);
                const D3 q{DD(v[i].x) + sp * (DD(v[i + 1].x) - DD(v[i].x)), DD(v[i].y) + sp * (DD(v[i + 1].y) - DD(v[i].y)),
                           DD(v[i].z) + sp * (DD(v[i + 1].z) - DD(v[i].z))};
                const DD t = DD(t0) + sp * (DD(t1) - DD(t0));
                const D3 p = f == Frame3() ? r.at(t) : liftD(f, r.at(t));
                GW("V14.1 chord within the deviation of the curve at the same parameter", ddist(q, p), dev);
            }
        }
    }
    std::printf("V14: the largest sagitta reached, r (1 - cos(D / 2)), was %.4f of the deviation\n", sagittaRatio);
}

// ---- V6.4: invalid requests, valid empty results, caps.

// V10.5: contacts of a path at the lower end of the domain. A path of scale S = 2^k down to
// 2^-250 (box half diagonal 2 sqrt(2) S and more), whose automatic tolerance M 2^-32 is below
// 2^-250, the smallest eps a caller may give: a line and a quarter arc about z against the
// plane x = 2 S give one exact crossing each (the line at t = 1/2), Ok.
void t10Small()
{
    long wrong = 0;
    for (int k = -250; k <= -196; ++k) {
        setCase("t10Small", 0, k);
        const double S = std::ldexp(1.0, k);
        const Result3<Segment3> a = line3(Point3{0, 0, 0}, Point3{4 * S, 0, 0});
        const Result3<Segment3> b = arc3(Point3{4 * S, 0, 0}, Point3{0, 4 * S, 0}, Point3{0, 0, 0}, false, 0);
        if (!a.hasValue() || !b.hasValue()) {
            ++wrong;
            continue;
        }
        const Result3<Path3> p = makePath3(Frame3(), std::vector<Segment3>{*a.value, *b.value});
        if (!p.hasValue()) {
            ++wrong;
            continue;
        }
        const Result3<std::vector<Contact3>> c = intersect(*p.value, Plane3{Point3{2 * S, 0, 0}, Vector3{1, 0, 0}});
        wrong += c.hasValue() && c.status == Status3::Ok && c.value->size() == 2 && (*c.value)[0].segment == 0 &&
                         (*c.value)[0].t == 0.5 && (*c.value)[1].segment == 1
                     ? 0
                     : 1;
    }
    GW("V10.5 path contacts at the lower end of the domain (scales 2^-250 to 2^-196) (wrong)", static_cast<double>(wrong), 0.0);
}

void t6Discipline()
{
    setCase("t6Discipline", 0, 0);
    long wrong = 0;
    auto expect = [&](bool ok, const char* what) {
        if (!ok) {
            ++wrong;
            std::printf("  V6.4 wrong: %s\n", what);
        }
    };
    const double nan = std::nan("");
    const double big = std::nextafter(0x1p250, 1e300);
    expect(line3(Point3{nan, 0, 0}, Point3{1, 0, 0}).reason == Reason3::NonFinite, "line3 NaN");
    expect(line3(Point3{big, 0, 0}, Point3{1, 0, 0}).reason == Reason3::OutsideDomain, "line3 beyond 2^250");
    expect(line3(Point3{1, 2, 3}, Point3{1, 2, 3}).reason == Reason3::ZeroLength, "line3 zero length");
    expect(!line3(Point3{1, 2, 3}, Point3{1, 2, 3}).hasValue(), "a refusal holds no value");
    expect(arc3(Point3{1, 0, 0}, Point3{0, 1, 0}, Point3{1, 0, 5}, false).reason == Reason3::ZeroRadius, "centre at start");
    expect(arc3(Point3{1, 0, 0}, Point3{0, 1, 0}, Point3{0, 0, 0}, false, kMaxTurns3).reason == Reason3::TooManyTurns,
           "turns 2^14");
    expect(arc3(Point3{1, 0, 0}, Point3{0, 1, 0}, Point3{0, 0, 0}, false, -1).reason == Reason3::TooManyTurns, "turns -1");
    expect(arc3(Point3{1, 0, 0}, Point3{0, 1, 0}, Point3{0, 0, 0}, false, kMaxTurns3 - 1).hasValue(), "turns 2^14 - 1");
    double mm = 0.0;
    const Result3<Segment3> mis = arc3(Point3{1, 0, 0}, Point3{0, 2, 0}, Point3{0, 0, 0}, false, 0, Axis3::Z, Tag(), &mm);
    expect(mis.hasValue() && mm == 1.0, "mismatch reported");
    // Canonical forms.
    expect(arc3(Point3{1, 0, 0}, Point3{2, 0, 5}, Point3{0, 0, 0}, false).value->kind() == SegmentKind3::Line,
           "zero sweep with rise is a line");
    expect(arc3(Point3{1, 0, 0}, Point3{0, 1, 0}, Point3{0, 0, 0}, false).value->kind() == SegmentKind3::Arc,
           "zero rise is an arc");
    expect(arc3(Point3{1, 0, 0}, Point3{0, 1, 0x1p-1000}, Point3{0, 0, 0}, false).value->kind() == SegmentKind3::Helix,
           "a small rise stays a helix");
    expect(arc3(Point3{1, 0, 0}, Point3{1, 0, 0}, Point3{0, 0, 0}, false).reason == Reason3::ZeroLength,
           "equal ends without a turn: zero length");
    expect(arc3(Point3{1, 0, 0}, Point3{1, 0, 3}, Point3{0, 0, 0}, false).value->kind() == SegmentKind3::Line,
           "equal planar ends without a turn: a vertical line");
    expect(arc3(Point3{1, 0, 0}, Point3{1, 0, 3}, Point3{0, 0, 0}, false, 1).value->kind() == SegmentKind3::Helix,
           "equal planar ends with a turn: a helix");
    const Segment3 zero;
    expect(pointAt(zero, 0.5).reason == Reason3::ZeroLength, "default segment refused");
    const Segment3 s = *arc3(Point3{1, 0, 0}, Point3{0, 1, 1}, Point3{0, 0, 0}, false).value;
    expect(pointAt(s, 1.5).reason == Reason3::BadParameter, "t outside [0, 1]");
    expect(pointAt(s, nan).reason == Reason3::BadParameter, "t NaN");
    expect(split(s, 0.0).reason == Reason3::BadParameter, "split at 0");
    expect(trim(s, 0.5, 0.5).reason == Reason3::BadParameter, "trim of no length");
    expect(parameterAt(s, -1.0).reason == Reason3::BadParameter, "negative arc length");
    // A plane that misses: Ok and empty; a zero normal: InvalidInput.
    const Result3<std::vector<Contact3>> miss = intersect(s, Plane3{Point3{0, 0, 10}, Vector3{0, 0, 1}});
    expect(miss.status == Status3::Ok && miss.hasValue() && miss.value->empty(), "a missing plane is Ok and empty");
    expect(intersect(s, Plane3{Point3{0, 0, 10}, Vector3{0, 0, 0}}).reason == Reason3::ZeroVector, "zero normal");
    // Caps, before allocation.
    const Segment3 many = *arc3(Point3{1, 0, 0}, Point3{1, 0, -100}, Point3{0, 0, 0}, false, 1000).value;
    Limits3 lim;
    lim.contacts = 10;
    expect(intersect(many, Plane3{Point3{0, 0, 0}, Vector3{1, 0, 0}}, Frame3(), Options3(), lim).status ==
               Status3::ResourceLimit,
           "contacts cap");
    lim = Limits3();
    lim.turns = 100;
    expect(intersect(many, Plane3{Point3{0, 0, 0}, Vector3{1, 0, 0}}, Frame3(), Options3(), lim).status ==
               Status3::ResourceLimit,
           "turns cap");
    expect(makePath3(Frame3(), {many}, false, lim).status == Status3::ResourceLimit, "turns cap of a path");
    lim = Limits3();
    lim.segments = 1;
    const Segment3 l1 = *line3(Point3{0, 0, 0}, Point3{1, 0, 0}).value, l2 = *line3(Point3{1, 0, 0}, Point3{1, 1, 0}).value;
    expect(makePath3(Frame3(), {l1, l2}, false, lim).status == Status3::ResourceLimit, "segments cap");
    expect(tessellate(many, 1e-6, Frame3(), lim).status == Status3::ResourceLimit, "tessellation cap");
    {
        const Result3<std::vector<Point3>> fine = tessellate(s, pointAt(s, 0.0).tolerance.length / 2.0);
        expect(fine.status == Status3::InvalidInput && fine.reason == Reason3::BadParameter, "deviation below epsL");
        expect(tessellate(s, 1e300).reason == Reason3::BadParameter, "deviation beyond 2^250");
        expect(tessellate(s, nan).reason == Reason3::BadParameter, "deviation NaN");
        const Box3 lb = *bounds3(l2).value;
        expect(lb.xmin == 1 && lb.xmax == 1 && lb.ymin == 0 && lb.ymax == 1 && lb.zmin == 0 && lb.zmax == 0,
               "a line's box in its own frame: its ends exactly");
    }
    const Result3<std::vector<Contact3>> all = intersect(many, Plane3{Point3{0, 0, 0}, Vector3{1, 0, 0}});
    expect(all.hasValue() && all.value->size() == 2000, "1000 turns: 2000 crossings");
    // The contacts cap by case: an arc has at most 2, a plane perpendicular to the axis 1.
    {
        const Segment3 half = *arc3(Point3{10, 0, 0}, Point3{-10, 0, 0}, Point3{0, 0, 0}, false).value;
        Limits3 l2c;
        l2c.contacts = 2;
        const Result3<std::vector<Contact3>> h2 =
            intersect(half, Plane3{Point3{0, 0, 0}, Vector3{1, 0.5, 0}}, Frame3(), Options3(), l2c);
        expect(h2.hasValue() && h2.value->size() == 1, "an arc under a cap of 2 contacts");
        l2c.contacts = 1;
        const Result3<std::vector<Contact3>> perp =
            intersect(many, Plane3{Point3{0, 0, -6}, Vector3{0, 0, 1}}, Frame3(), Options3(), l2c);
        expect(perp.hasValue() && perp.value->size() == 1, "1000 turns against a perpendicular plane under a cap of 1");
        // A path whose cap is used up by its first segment: a later arc with no contact is kept.
        const Segment3 down = *line3(Point3{-10, 0, -1}, Point3{10, 0, 1}).value;
        const Segment3 arcAfter = *arc3(Point3{10, 0, 1}, Point3{-10, 0, 1}, Point3{0, 0, 1}, false).value;
        const Path3 pa = *makePath3(Frame3(), {down, arcAfter}).value;
        const Result3<std::vector<Contact3>> pc = intersect(pa, Plane3{Point3{0, 0, 0}, Vector3{0, 0, 1}}, Options3(), l2c);
        expect(pc.hasValue() && pc.value->size() == 1, "a path: the cap used up exactly, then an arc without contacts");
        // A contact at a joint is reported by each segment that has it.
        const Path3 two = *makePath3(Frame3(), {*line3(Point3{0, 0, -1}, Point3{0, 0, 0}).value,
                                                *line3(Point3{0, 0, 0}, Point3{1, 0, 1}).value})
                               .value;
        const Result3<std::vector<Contact3>> jc = intersect(two, Plane3{Point3{0, 0, 0}, Vector3{0, 0, 1}});
        expect(jc.hasValue() && jc.value->size() == 2 && (*jc.value)[0].t == 1.0 && (*jc.value)[1].t == 0.0,
               "a joint contact from each segment");
    }
    // The tessellation cap of a path counts chords (a closed path with its closing chord).
    {
        const Segment3 a1 = *arc3(Point3{10, 0, 0}, Point3{-10, 0, 0}, Point3{0, 0, 0}, false).value;
        const Segment3 a2 = *arc3(Point3{-10, 0, 0}, Point3{10, 0, 0}, Point3{0, 0, 0}, false).value;
        const Path3 circ = *makePath3(Frame3(), {a1, a2}, true).value;
        const std::size_t n8 = tessellate(circ, 1.0).value->size();
        expect(n8 == 8, "a circle of radius 10 at deviation 1: 8 chords");
        for (std::int64_t cap = 1; cap <= 10; ++cap) {
            Limits3 lt;
            lt.segments = cap;
            const Result3<std::vector<Point3>> tc = tessellate(circ, 1.0, lt);
            expect(cap >= 8 ? tc.hasValue() && tc.value->size() == 8 : tc.status == Status3::ResourceLimit,
                   "closed path: chord cap");
        }
        std::vector<Segment3> lines;
        for (int i = 0; i < 10; ++i)
            lines.push_back(*line3(Point3{static_cast<double>(i), 0, 0}, Point3{i + 1.0, 0, 0}).value);
        const Path3 ten = *makePath3(Frame3(), lines).value;
        for (std::int64_t cap = 1; cap <= 12; ++cap) {
            Limits3 lt;
            lt.segments = cap;
            const Result3<std::vector<Point3>> tc = tessellate(ten, 1.0, lt);
            expect(cap >= 10 ? tc.hasValue() && tc.value->size() == 11 : tc.status == Status3::ResourceLimit,
                   "ten lines: chord cap");
        }
    }
    // arc3 ignores the centre's axial coordinate; a mismatch is NaN only when refused.
    expect(arc3(Point3{1, 0, 0}, Point3{0, 1, 0}, Point3{0, 0, nan}, false).hasValue(), "a NaN axial centre ignored");
    expect(arc3(Point3{nan, 0, 0}, Point3{0, 1, 0}, Point3{0, 0, 0}, false).reason == Reason3::NonFinite,
           "a NaN in the plane refused");
    // Paths: a gap is refused with its index; continuity exact.
    const Segment3 l3 = *line3(Point3{1, 1, 1e-300}, Point3{0, 0, 0}).value;
    const Result3<Path3> gap = makePath3(Frame3(), {l1, l2, l3});
    expect(gap.reason == Reason3::Discontinuous && gap.segment == 2, "gap refused with its index");
    expect(makePath3(Frame3(), {}).status == Status3::Ok, "an empty path is Ok");
    expect(makePath3(Frame3(), {l1, l2}, true).reason == Reason3::Discontinuous, "closed with a gap");
    // An unresolved contact: a helix and a plane tangent to it (in the transcendental sense).
    const Segment3 hx = *arc3(Point3{1, 0, 0}, Point3{1, 0, -1}, Point3{0, 0, 0}, false, 3).value;
    const Result3<Vector3> tg = tangentAt(hx, 0.5);
    const Result3<Point3> pm = pointAt(hx, 0.5);
    const Vector3 nrm = cross(*tg.value, Vector3{0.3, -0.2, 0.9});
    const Result3<std::vector<Contact3>> un = intersect(hx, Plane3{*pm.value, nrm});
    expect(un.hasValue() || (un.status == Status3::NumericFailure && un.reason == Reason3::UnresolvedContact &&
                             un.tLow <= 0.5 && un.tHigh >= 0.5),
           "a tangent plane: resolved or the unresolved interval around the contact");
    std::printf("V6.4: the tangent plane of the fixed helix is %s\n", un.hasValue() ? "resolved" : "unresolved");
    GW("V6.4 invalid requests and empty results (wrong)", static_cast<double>(wrong), 0.0);
}

// ---- V6.5: determinism and threads.

std::vector<double> workload(std::uint64_t seed)
{
    Rng rng(seed);
    std::vector<double> out;
    for (int c = 0; c < 60; ++c) {
        int family = 0;
        const Segment3 s = randomSegment(rng, 1.0, Point3{}, family);
        const Frame3 f = randomFrame(rng, 1.0, false);
        const double t = rng.uniform();
        const Result3<Point3> p = pointAt(s, t, f);
        if (p.hasValue())
            out.insert(out.end(), {p.value->x, p.value->y, p.value->z});
        const Result3<Box3> b = bounds3(s, f);
        if (b.hasValue())
            out.insert(out.end(), {b.value->xmin, b.value->ymax, b.value->zmax});
        const Result3<std::vector<Contact3>> k = intersect(s, Plane3{p.value.value_or(Point3()), Vector3{0.1, 0.2, 1}});
        out.push_back(static_cast<double>(k.status));
        if (k.hasValue())
            for (const Contact3& ct : *k.value)
                out.push_back(ct.t);
        const Result3<std::pair<Segment3, Segment3>> sp = split(s, t);
        if (sp.hasValue())
            out.insert(out.end(), {sp.value->first.end().x, static_cast<double>(sp.value->first.turns())});
    }
    return out;
}

void t6Threads(std::uint64_t seed)
{
    setCase("t6Threads", seed, 0);
    const std::vector<double> one = workload(seed);
    const std::vector<double> again = workload(seed);
    GW("V6.5 the same calls twice give the same bits (differing)", one == again ? 0.0 : 1.0, 0.0);
    std::vector<std::vector<double>> results(8);
    std::vector<std::thread> threads;
    for (int i = 0; i < 8; ++i)
        threads.emplace_back([&results, i, seed] {
            for (int rep = 0; rep < 3; ++rep)
                results[static_cast<std::size_t>(i)] = workload(seed);
        });
    for (std::thread& t : threads)
        t.join();
    long differ = 0;
    for (const std::vector<double>& r : results)
        differ += r == one ? 0 : 1;
    GW("V6.5 8 threads give the results of one (differing)", static_cast<double>(differ), 0.0);
}

} // namespace

int main(int argc, char** argv)
{
    const camclip::test::Args args = camclip::test::parseArgs(argc, argv, 20261216, 2000);
    t6Assumptions(args.seed, args.count);
    t6Evaluate(args.seed + 1, args.count);
    t6Mismatch(args.seed + 10, args.count);
    t8Split(args.seed + 2, args.count);
    t8Fixed();
    t8Demo();
    t8Paths(args.seed + 9, args.count / 4 + 1);
    t9Bounds(args.seed + 3, args.count / 4 + 1);
    t10Exact(args.seed + 4, 4 * args.count);
    t10Small();
    t11Ends(args.seed + 11, args.count);
    t12Oblique(args.seed + 5, args.count / 2 + 1);
    t13Planar(args.seed + 6, args.count / 4 + 1);
    t14Tessellate(args.seed + 7, args.count / 4 + 1);
    t6Discipline();
    t6Threads(args.seed + 8);
    camclip::test::setContext("");
    printWorst();
    return camclip::test::finish();
}
