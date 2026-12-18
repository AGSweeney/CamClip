// CamClip 1.1. SPDX-License-Identifier: MIT
//
// Contacts of a segment with a plane (camclip/path3.h; docs/geometry3d.md V10 to V12).
//
// Lines, arcs, and helices against a plane perpendicular or parallel to their axis: the signed
// plane distance along the curve is linear in t, or a constant plus a sinusoid of the turning
// angle; the contacts are decided exactly (signs of polynomials in the stored doubles, with one
// square root, in exact dyadic arithmetic) and their parameters rounded. A helix against an
// oblique plane: f(t) = D + a cos(theta t) + b sin(theta t) + l t is transcendental; its
// stationary points are enclosed, f is monotone between them, every sign change is bracketed by
// bisection and every enclosure that the error bound of f cannot clear is reported unresolved.

#include <algorithm>
#include <cmath>
#include <vector>

#include "core/fpenv.h"
#include "geometry3/exact3.h"
#include "path3/big.h"
#include "path3/seg3.h"

namespace camclip {

using detail3::Big;
using detail3::Geom;
using detail3::kTwoPi;
using detail3::kU;
using detail3::LocalPlane;
using detail3::ObliqueFunction;
using detail3::term;
using detail3::Term3;
using detail3::UVW;

namespace detail3 {

LocalPlane localPlaneOf(const Plane3& pl, Axis3 axis)
{
    const Vector3 n = pl.normal;
    const double m = std::fmax(std::fabs(n.x), std::fmax(std::fabs(n.y), std::fabs(n.z)));
    const int e = std::ilogb(m);
    const UVW nn = toUVW(Vector3{std::ldexp(n.x, -e), std::ldexp(n.y, -e), std::ldexp(n.z, -e)}, axis);
    const UVW p = toUVW(pl.point, axis);
    LocalPlane L;
    L.mu = nn.u;
    L.mv = nn.v;
    L.nw = nn.w;
    L.pu = p.u;
    L.pv = p.v;
    L.pw = p.w;
    return L;
}

double ObliqueFunction::value(double t) const
{
    const double psi = reducedAngle(*g, t);
    return ((D0 + a * std::cos(psi)) + b * std::sin(psi)) + lin * t;
}

int ObliqueFunction::proven(double t) const
{
    const double v = value(t);
    if (std::fabs(v) > Ef)
        return v > 0.0 ? 1 : -1;
    return 0;
}

ObliqueFunction obliqueFunction(const Geom& g, const LocalPlane& L)
{
    ObliqueFunction ob;
    ob.g = &g;
    const double rho = g.R / g.rS;
    const Term3 tD[6] = {term(1, L.mu, g.cu), term(-1, L.mu, L.pu), term(1, L.mv, g.cv),
                         term(-1, L.mv, L.pv), term(1, L.nw, g.S.w), term(-1, L.nw, L.pw)};
    const Term3 tDs[4] = {term(1, g.S.u, L.mu), term(-1, g.cu, L.mu), term(1, g.S.v, L.mv), term(-1, g.cv, L.mv)};
    const Term3 tCs[4] = {term(1, g.S.u, L.mv), term(-1, g.cu, L.mv), term(-1, g.S.v, L.mu), term(1, g.cv, L.mu)};
    ob.D0 = roundedSum(tD, 6);
    ob.a = rho * roundedSum(tDs, 4);
    ob.b = rho * (g.dir * roundedSum(tCs, 4));
    ob.lin = L.nw * g.h;
    ob.Ef = 256.0 * kU * (std::fabs(ob.a) + std::fabs(ob.b)) + 16.0 * kU * (std::fabs(ob.D0) + std::fabs(ob.lin)) +
            0x1p-1060;
    const double A = std::hypot(ob.a, ob.b);
    ob.Fmax = (g.Theta * A + std::fabs(ob.lin)) * (1.0 + 64.0 * kU);
    ob.F2max = (g.Theta * g.Theta * A) * (1.0 + 64.0 * kU);
    if (A > 0.0)
        ob.dq = 40.0 * kU * std::fabs(-ob.lin / (g.Theta * A)) + 0x1p-1060;
    return ob;
}

} // namespace detail3

namespace {

Reason3 planeReason(const Plane3& pl)
{
    const Point3 p = pl.point;
    const Vector3 n = pl.normal;
    if (!(std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z) && std::isfinite(n.x) &&
          std::isfinite(n.y) && std::isfinite(n.z)))
        return Reason3::NonFinite;
    if (!(std::fabs(p.x) <= kDomainLimit && std::fabs(p.y) <= kDomainLimit && std::fabs(p.z) <= kDomainLimit))
        return Reason3::OutsideDomain;
    if (n.x == 0.0 && n.y == 0.0 && n.z == 0.0)
        return Reason3::ZeroVector;
    return Reason3::None;
}

// A value m 2^e (m 0 or 0.5 <= |m| < 1).
struct Scaled {
    double m = 0.0;
    long e = 0;
};

Scaled scaledOf(const Big& b)
{
    Scaled s;
    b.scaled(s.m, s.e);
    return s;
}

Scaled normalise(double m, long e)
{
    if (m == 0.0 || !std::isfinite(m))
        return {m, 0};
    int k = 0;
    const double f = std::frexp(m, &k);
    return {f, e + k};
}

Scaled mul(Scaled a, Scaled b) { return normalise(a.m * b.m, a.e + b.e); }
Scaled quot(Scaled a, Scaled b) { return normalise(a.m / b.m, a.e - b.e); }
Scaled sqrtOf(Scaled a)
{
    if (a.m == 0.0)
        return a;
    double m = a.m;
    long e = a.e;
    if (e % 2 != 0) {
        m *= 2.0;
        e -= 1;
    }
    return normalise(std::sqrt(m), e / 2);
}
Scaled add(Scaled a, Scaled b)
{
    if (a.m == 0.0)
        return b;
    if (b.m == 0.0)
        return a;
    const long e = std::max(a.e, b.e);
    const long da = a.e - e, db = b.e - e;
    const double x = da < -1100 ? 0.0 : std::ldexp(a.m, static_cast<int>(da));
    const double y = db < -1100 ? 0.0 : std::ldexp(b.m, static_cast<int>(db));
    return normalise(x + y, e);
}

// a + b sqrt(d) (d >= 0), with a relative error of a few units of roundoff whatever the signs:
// where a and b sqrt(d) have opposite signs it is (a^2 - b^2 d) / (a - b sqrt(d)), the
// numerator exact and rounded once.
Scaled plusSqrt(const Big& a, const Big& b, const Big& d)
{
    const int sa = a.sign();
    const int sb = d.sign() == 0 ? 0 : b.sign();
    if (sb == 0)
        return scaledOf(a);
    const Scaled bs = mul(scaledOf(b), sqrtOf(scaledOf(d)));
    if (sa == 0)
        return bs;
    if (sa == sb)
        return add(scaledOf(a), bs);
    const Big num = a * a - b * b * d;
    if (num.isZero())
        return {0.0, 0};
    const Scaled den = add(scaledOf(a), Scaled{-bs.m, bs.e});
    return quot(scaledOf(num), den);
}

// atan2(y, x) of two scaled values.
double atan2Scaled(Scaled y, Scaled x)
{
    const long e = std::max(y.m == 0.0 ? -100000L : y.e, x.m == 0.0 ? -100000L : x.e);
    const long dy = y.e - e, dx = x.e - e;
    const double yy = y.m == 0.0 || dy < -1100 ? 0.0 : std::ldexp(y.m, static_cast<int>(dy));
    const double xx = x.m == 0.0 || dx < -1100 ? 0.0 : std::ldexp(x.m, static_cast<int>(dx));
    return std::atan2(yy, xx);
}

// The sign of x sqrt(p) + y sqrt(q), p, q >= 0.
int signTwoSqrt(const Big& x, const Big& p, const Big& y, const Big& q)
{
    const int sx = p.sign() == 0 ? 0 : x.sign();
    const int sy = q.sign() == 0 ? 0 : y.sign();
    if (sx == 0)
        return sy;
    if (sy == 0 || sx == sy)
        return sx;
    const int c = (x * x * p - y * y * q).sign();
    return c == 0 ? 0 : (c > 0 ? sx : sy);
}

Big B(double x) { return Big(x); }

Contact3 makeContact(const Geom& g, const Frame3& f, ContactKind3 kind, double t, double lo, double hi)
{
    Contact3 c;
    c.kind = kind;
    c.t = t;
    c.tLow = lo;
    c.tHigh = hi;
    double b = 0.0;
    c.point = detail3::evalWorld(g, f, t, b);
    return c;
}

// The largest double below 1.
constexpr double kBelowOne = 1.0 - 0x1p-53;

// A parameter strictly inside (0, 1): a contact whose exact parameter is not an end (the exact
// sign of the plane function there is not 0) never reports t = 0 or 1, which are reserved for
// exact contacts at the ends.
double interior(double t) { return std::fmin(kBelowOne, std::fmax(0x1p-1074, t)); }

// An exact contact at an end (t = 0 or 1).
Contact3 contactAtEnd(const Geom& g, const Frame3& f, ContactKind3 kind, double t)
{
    return makeContact(g, f, kind, t, t, t);
}

// An interior contact: the computed parameter t with relative error at most rel against the
// exact one t* in (0, 1); [lo, hi] holds t*, the reported parameter is t moved inside (0, 1).
Contact3 contactAt(const Geom& g, const Frame3& f, ContactKind3 kind, double t, double rel)
{
    const double lo = std::fmin(kBelowOne, std::fmax(0.0, t - rel * t - 0x1p-1074));
    const double hi = std::fmin(1.0, std::fmax(0x1p-1074, t + rel * t + 0x1p-1074));
    return makeContact(g, f, kind, std::fmin(hi, std::fmax(lo, interior(t))), lo, hi);
}

bool sortByT(const Contact3& a, const Contact3& b) { return a.t < b.t; }

// ---- Lines.

void lineContacts(const Geom& g, const Frame3& f, const LocalPlane& L, std::vector<Contact3>& out)
{
    // f(P) = n . (P - p0) at the stored ends, exact.
    auto terms = [&](const UVW& P, Term3* t) {
        t[0] = term(1, L.mu, P.u);
        t[1] = term(-1, L.mu, L.pu);
        t[2] = term(1, L.mv, P.v);
        t[3] = term(-1, L.mv, L.pv);
        t[4] = term(1, L.nw, P.w);
        t[5] = term(-1, L.nw, L.pw);
    };
    Term3 ts[6], te[6];
    terms(g.S, ts);
    terms(g.E, te);
    const int s0 = detail3::exactSign(ts, 6), s1 = detail3::exactSign(te, 6);
    if (s0 == 0 && s1 == 0) {
        out.push_back(makeContact(g, f, ContactKind3::Coincident, 0.0, 0.0, 1.0));
        return;
    }
    if (s0 == 0) {
        out.push_back(contactAtEnd(g, f, ContactKind3::Crossing, 0.0));
        return;
    }
    if (s1 == 0) {
        out.push_back(contactAtEnd(g, f, ContactKind3::Crossing, 1.0));
        return;
    }
    if (s0 == s1)
        return;
    const double f0 = detail3::roundedSum(ts, 6), f1 = detail3::roundedSum(te, 6);
    const double t = std::fmin(1.0, std::fmax(0.0, f0 / (f0 - f1)));
    out.push_back(contactAt(g, f, ContactKind3::Crossing, t, 5.0 * kU));
}

// ---- A plane perpendicular to the axis (m = 0).

void perpendicularContacts(const Geom& g, const Frame3& f, const LocalPlane& L, std::vector<Contact3>& out)
{
    if (g.S.w == g.E.w) {
        if (g.S.w == L.pw)
            out.push_back(makeContact(g, f, ContactKind3::Coincident, 0.0, 0.0, 1.0));
        return;
    }
    const double lo = std::fmin(g.S.w, g.E.w), hi = std::fmax(g.S.w, g.E.w);
    if (!(L.pw >= lo && L.pw <= hi))
        return;
    if (L.pw == g.S.w) {
        out.push_back(contactAtEnd(g, f, ContactKind3::Crossing, 0.0));
        return;
    }
    if (L.pw == g.E.w) {
        out.push_back(contactAtEnd(g, f, ContactKind3::Crossing, 1.0));
        return;
    }
    const double t = std::fmin(1.0, std::fmax(0.0, (L.pw - g.S.w) / (g.E.w - g.S.w)));
    out.push_back(contactAt(g, f, ContactKind3::Crossing, t, 4.0 * kU));
}

// ---- The exact sinusoid: an arc against any plane, a helix against a plane parallel to its axis.

struct Sinusoid {
    Big D0, R2, M2, Delta;
    Big Cs, Ds, Ce, De;     // cross(dS, m), dS . m, and the same for dE
};

Sinusoid sinusoid(const Geom& g, const LocalPlane& L)
{
    Sinusoid s;
    const Big cu = B(g.cu), cv = B(g.cv);
    const Big mu = B(L.mu), mv = B(L.mv), nw = B(L.nw);
    const Big dSu = B(g.S.u) - cu, dSv = B(g.S.v) - cv, dEu = B(g.E.u) - cu, dEv = B(g.E.v) - cv;
    const Big ru = B(g.au) - cu, rv = B(g.av) - cv;
    s.D0 = mu * (cu - B(L.pu)) + mv * (cv - B(L.pv)) + nw * (B(g.S.w) - B(L.pw));
    s.R2 = ru * ru + rv * rv;
    s.M2 = mu * mu + mv * mv;
    s.Delta = s.R2 * s.M2 - s.D0 * s.D0;
    s.Cs = dSu * mv - dSv * mu;
    s.Ds = dSu * mu + dSv * mv;
    s.Ce = dEu * mv - dEv * mu;
    s.De = dEu * mu + dEv * mv;
    return s;
}

// Upper bound on the count of contacts of the sinusoid case.
std::int64_t sinusoidCount(const Geom& g) { return 2 * (static_cast<std::int64_t>(g.k) + 1); }

void sinusoidContacts(const Geom& g, const Frame3& f, const Sinusoid& s, std::vector<Contact3>& out)
{
    const int sd = s.Delta.sign();
    if (sd < 0)
        return;
    const ContactKind3 kind = sd == 0 ? ContactKind3::Tangent : ContactKind3::Crossing;
    const double theta = g.Theta;
    for (int sigma : {1, -1}) {
        if (sd == 0 && sigma < 0)
            break;
        const Big sg = B(static_cast<double>(sigma));
        // v = -D0 m + sigma sqrt(Delta) J m: cross(dS, v) = -D0 Cs + sigma sqrt(Delta) Ds,
        // dS . v = -D0 Ds - sigma sqrt(Delta) Cs; cross(v, dE) = D0 Ce - sigma sqrt(Delta) De.
        const Big aC = -(s.D0 * s.Cs), bC = sg * s.Ds;
        const Big aD = -(s.D0 * s.Ds), bD = -(sg * s.Cs);
        const int cs = detail3::signPlusSqrt(aC, bC, s.Delta);
        int cls = 0;
        if (cs == 0)
            cls = detail3::signPlusSqrt(aD, bD, s.Delta) > 0 ? 0 : 2;
        else
            cls = g.dir * cs > 0 ? 1 : 3;
        bool le = cls < g.qE, eqEnd = false;
        if (cls == g.qE) {
            if (cls == 0 || cls == 2) {
                le = true;
                eqEnd = true;
            } else {
                const int ce = detail3::signPlusSqrt(s.D0 * s.Ce, -(sg * s.De), s.Delta);
                le = g.dir * ce >= 0;
                eqEnd = ce == 0;
            }
        }
        // The angle of the root from the start, in [0, 2 pi), rounded.
        double alpha = 0.0;
        if (cls == 2) {
            alpha = detail3::kPi;
        } else if (cls != 0) {
            const Scaled y = plusSqrt(aC, bC, s.Delta), x = plusSqrt(aD, bD, s.Delta);
            alpha = atan2Scaled(Scaled{g.dir * y.m, y.e}, x);
            if (cls == 3)
                alpha += kTwoPi;
            if (!(alpha > 0.0))
                alpha = 0x1p-1074;
        }
        const int last = cls == 0 ? g.k : (le ? g.k : g.k - 1);
        for (int j = 0; j <= last; ++j) {
            if (cls == 0 && j == 0)
                out.push_back(contactAtEnd(g, f, kind, 0.0));
            else if (j == g.k && ((cls == 0 && g.qE == 0) || (cls != 0 && eqEnd)))
                out.push_back(contactAtEnd(g, f, kind, 1.0));
            else
                out.push_back(contactAt(g, f, kind, (alpha + kTwoPi * j) / theta, 40.0 * kU));
        }
    }
}

// ---- The oblique helix.

struct Group {
    double lo = 0.0, hi = 0.0;     // clipped to [0, 1]
    double ulo = 0.0, uhi = 0.0;   // not clipped: every stationary point of its members inside
    int count = 0;
};

enum class Bisect { Found, Unresolved };

// One sign change of f in [lo, hi] (sl at lo, sh = -sl at hi): narrowed to width w.
Bisect bisect(const ObliqueFunction& ob, double lo, double hi, int sl, double w, double& outLo, double& outHi)
{
    for (int it = 0; it < 200 && hi - lo > w; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (!(mid > lo && mid < hi))
            break;
        const int sm = ob.proven(mid);
        if (sm == 0) {
            const double l2 = std::fmax(lo, mid - 0.5 * w), h2 = std::fmin(hi, mid + 0.5 * w);
            const int a = l2 == lo ? sl : ob.proven(l2);
            const int b = h2 == hi ? -sl : ob.proven(h2);
            if (a == sl && b == -sl) {
                lo = l2;
                hi = h2;
            }
            break;
        }
        if (sm == sl)
            lo = mid;
        else
            hi = mid;
    }
    outLo = lo;
    outHi = hi;
    return hi - lo <= w ? Bisect::Found : Bisect::Unresolved;
}

// False with the unresolved interval in lo, hi.
bool obliqueContacts(const Geom& g, const Frame3& f, const LocalPlane& L, double epsT, std::vector<Contact3>& out,
                     double& badLo, double& badHi)
{
    // Exact signs of f at the ends of the curve (its ends are the points of the circle in the
    // directions of S and E).
    const Big cu = B(g.cu), cv = B(g.cv);
    const Big mu = B(L.mu), mv = B(L.mv), nw = B(L.nw);
    const Big dSu = B(g.S.u) - cu, dSv = B(g.S.v) - cv, dEu = B(g.E.u) - cu, dEv = B(g.E.v) - cv;
    const Big ru = B(g.au) - cu, rv = B(g.av) - cv;
    const Big R2 = ru * ru + rv * rv;
    const Big base = mu * (cu - B(L.pu)) + mv * (cv - B(L.pv));
    const Big D0 = base + nw * (B(g.S.w) - B(L.pw));
    const Big D1 = base + nw * (B(g.E.w) - B(L.pw));
    const Big Ds = dSu * mu + dSv * mv, De = dEu * mu + dEv * mv;
    const int s0 = signTwoSqrt(D0, dSu * dSu + dSv * dSv, Ds, R2);
    const int s1 = signTwoSqrt(D1, dEu * dEu + dEv * dEv, De, R2);

    const ObliqueFunction ob = obliqueFunction(g, L);
    const double A = std::hypot(ob.a, ob.b);

    // The stationary points: A cos(psi + phi) = -lin / Theta.
    std::vector<Group> groups;
    if (A > 0.0) {
        const double q = -ob.lin / (g.Theta * A);
        const double dq = ob.dq;
        if (std::fabs(q) <= 1.0 + dq) {
            const double phi = std::atan2(ob.a, ob.b);
            const double ac = std::acos(std::fmax(-1.0, std::fmin(1.0, q)));
            const double fixed = 32.0 * kU + 4.0 * kU * detail3::kPi + 2.3 * std::sqrt(dq);
            std::vector<Group> raw;
            for (double fam : {ac, -ac}) {
                double b0 = std::fmod(fam - phi, kTwoPi);
                if (b0 < 0.0)
                    b0 += kTwoPi;
                for (int j = -1; j <= g.k + 1; ++j) {
                    const double psi = b0 + kTwoPi * j;
                    const double dpsi = fixed + 20.0 * kU * std::fabs(psi);
                    if (psi + dpsi < 0.0 || psi - dpsi > g.Theta)
                        continue;
                    const double tc = psi / g.Theta;
                    const double w = (dpsi / g.Theta) * (1.0 + 0x1p-40) + 0x1p-1074;
                    Group gr;
                    gr.ulo = tc - w;
                    gr.uhi = tc + w;
                    gr.lo = std::fmax(0.0, gr.ulo);
                    gr.hi = std::fmin(1.0, gr.uhi);
                    gr.count = 1;
                    raw.push_back(gr);
                }
            }
            std::sort(raw.begin(), raw.end(), [](const Group& x, const Group& y) { return x.lo < y.lo; });
            for (const Group& gr : raw) {
                if (!groups.empty() && gr.lo <= groups.back().hi) {
                    groups.back().hi = std::fmax(groups.back().hi, gr.hi);
                    groups.back().ulo = std::fmin(groups.back().ulo, gr.ulo);
                    groups.back().uhi = std::fmax(groups.back().uhi, gr.uhi);
                    groups.back().count += gr.count;
                } else {
                    groups.push_back(gr);
                }
            }
        }
    }

    const double width = 0.25 * epsT;
    double cur = 0.0;
    int curSign = s0;
    bool rootAtZero = false;
    auto crossing = [&](double lo, double hi, int sl) -> bool {
        double a = lo, b = hi;
        if (bisect(ob, lo, hi, sl, width, a, b) != Bisect::Found) {
            badLo = a;
            badHi = b;
            return false;
        }
        out.push_back(makeContact(g, f, ContactKind3::Crossing, std::fmin(b, std::fmax(a, interior(0.5 * (a + b)))),
                                  a, b));
        return true;
    };
    for (const Group& gr : groups) {
        if (gr.lo > cur) {
            // A gap: f strictly monotone.
            const int sr = ob.proven(gr.lo);
            if (sr == 0) {
                badLo = gr.lo;
                badHi = gr.hi;
                return false;
            }
            if (curSign == 0 && cur == 0.0) {
                out.push_back(contactAtEnd(g, f, ContactKind3::Crossing, 0.0));
                rootAtZero = true;
            } else if (curSign * sr < 0 && !crossing(cur, gr.lo, curSign)) {
                return false;
            }
            cur = gr.lo;
            curSign = sr;
        }
        // An enclosure of stationary points.
        const double tc = 0.5 * (gr.lo + gr.hi);
        const double r = std::fmax(tc - gr.lo, gr.hi - tc);
        const double fc = ob.value(tc);
        const int sl = gr.lo == 0.0 ? s0 : ob.proven(gr.lo);
        const int sh = gr.hi == 1.0 ? s1 : ob.proven(gr.hi);
        // f changes over the enclosure by at most Fmax r from tc (first order), or (second
        // order) by at most 2 (|f'(t*)| d + Theta^2 A d^2 / 2): t* in the group's unclipped span
        // (width d) is an exact stationary point (f'(t*) = 0), or, when the computed q is within
        // dq of +-1 but the exact one beyond, the point where |f'| is least, |f'(t*)| =
        // Theta A (|q| - 1) <= 2 dq Theta A; f(t) = f(t*) + f'(t*) (t - t*) + f''(xi) (t - t*)^2 / 2
        // with |f''| <= Theta^2 A, for every t of the group and for tc.
        const double d = gr.uhi - gr.ulo;
        const double second = ob.F2max * d * d + 4.0 * ob.dq * ob.Fmax * d;
        const double change = std::fmin(ob.Fmax * r, second);
        if (std::fabs(fc) > (ob.Ef + change) * (1.0 + 0x1p-40) && !(gr.lo == 0.0 && s0 == 0) &&
            !(gr.hi == 1.0 && s1 == 0)) {
            // No root in it.
        } else if (gr.count == 1 && sl != 0 && sh != 0 && sl == -sh) {
            // One stationary point: unimodal, one sign change, exactly one root.
            if (!crossing(gr.lo, gr.hi, sl))
                return false;
        } else {
            badLo = gr.lo;
            badHi = gr.hi;
            return false;
        }
        cur = gr.hi;
        curSign = gr.hi == 1.0 ? s1 : (std::fabs(fc) > ob.Ef ? (sh != 0 ? sh : (fc > 0.0 ? 1 : -1)) : sh);
        if (cur >= 1.0)
            break;
    }
    if (cur < 1.0) {
        if (curSign == 0 && cur == 0.0 && !rootAtZero) {
            out.push_back(contactAtEnd(g, f, ContactKind3::Crossing, 0.0));
        } else if (s1 == 0) {
            out.push_back(contactAtEnd(g, f, ContactKind3::Crossing, 1.0));
        } else if (curSign * s1 < 0 && !crossing(cur, 1.0, curSign)) {
            return false;
        }
    }
    return true;
}

template <class T>
Result3<T> invalid(Reason3 why)
{
    return detail3::refused3<T>(Status3::InvalidInput, why);
}

} // namespace

Result3<std::vector<Contact3>> intersect(const Segment3& s, const Plane3& plane, const Frame3& frame,
                                         const Options3& opt, const Limits3& limits)
{
    const detail::ExtendedPrecision precision;
    using V = std::vector<Contact3>;
    Geom g;
    Reason3 why;
    if (!detail3::makeGeom(s, g, why))
        return invalid<V>(why);
    why = planeReason(plane);
    if (why != Reason3::None)
        return invalid<V>(why);
    Result3<V> res;
    if (!detail3::segmentTolerance(g, frame, opt, res))
        return res;
    if (limits.turns > 0 && g.k > limits.turns)
        return detail3::refused3<V>(Status3::ResourceLimit, Reason3::TooManyTurns);
    const LocalPlane L = detail3::localPlaneOf(plane, g.line ? Axis3::Z : g.axis);
    // The most contacts the case can have: one for a line or a plane perpendicular to the axis,
    // two per visit of the circle for the sinusoid, one per monotone piece for the oblique helix.
    const bool perpendicular = !g.line && L.mu == 0.0 && L.mv == 0.0;
    const bool sinusoidCase = !g.line && !perpendicular && (g.S.w == g.E.w || L.nw == 0.0);
    const std::int64_t most = g.line || perpendicular ? 1
                              : sinusoidCase          ? sinusoidCount(g)
                                                      : 2 * (static_cast<std::int64_t>(g.k) + 3) + 1;
    if (limits.contacts > 0 && most > limits.contacts)
        return detail3::refused3<V>(Status3::ResourceLimit, Reason3::None);
    V out;
    if (g.line) {
        lineContacts(g, frame, L, out);
    } else if (perpendicular) {
        perpendicularContacts(g, frame, L, out);
    } else if (sinusoidCase) {
        out.reserve(static_cast<std::size_t>(sinusoidCount(g)));
        sinusoidContacts(g, frame, sinusoid(g, L), out);
    } else {
        double lo = 0.0, hi = 0.0;
        if (!obliqueContacts(g, frame, L, res.tolerance.parameter, out, lo, hi)) {
            Result3<V> bad;
            static_cast<Result3Info&>(bad) = static_cast<const Result3Info&>(res);
            bad.status = Status3::NumericFailure;
            bad.reason = Reason3::UnresolvedContact;
            bad.tLow = lo;
            bad.tHigh = hi;
            return bad;
        }
    }
    std::stable_sort(out.begin(), out.end(), sortByT);
    res.status = Status3::Ok;
    res.reason = Reason3::None;
    res.value = std::move(out);
    return res;
}

Result3<Plane3> project(const Frame3& frame, const Plane3& worldPlane)
{
    const detail::ExtendedPrecision precision;
    const Reason3 why = planeReason(worldPlane);
    if (why != Reason3::None)
        return invalid<Plane3>(why);
    const Result3<Point3> p = project(frame, worldPlane.point);
    if (!p.hasValue())
        return invalid<Plane3>(p.reason);
    const Vector3 n = worldPlane.normal;
    const double m = std::fmax(std::fabs(n.x), std::fmax(std::fabs(n.y), std::fabs(n.z)));
    const int e = std::ilogb(m);
    const Vector3 ns{std::ldexp(n.x, -e), std::ldexp(n.y, -e), std::ldexp(n.z, -e)};
    const Result3<Vector3> v = project(frame, ns);
    if (!v.hasValue())
        return invalid<Plane3>(v.reason);
    Result3<Plane3> r;
    static_cast<Result3Info&>(r) = static_cast<const Result3Info&>(p);
    r.status = Status3::Ok;
    r.value = Plane3{*p.value, *v.value};
    return r;
}

} // namespace camclip
