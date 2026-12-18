// CamClip v1. SPDX-License-Identifier: MIT
//
// The exact drawing oracle of gate G4,
// built on noding_oracle.h and namespace xo of planarity_oracle.h (rationals and Q(sqrt r1, ...,
// sqrt rk) with exact signs). It shares no code with the kernel (arr/exact.cpp). From node() it
// reads the vertices (doubles) and their weights, the pieces (the three doubles of their segment,
// their half and their exact ends), and per live edge its two vertices, its piece and its two
// joints as references (a condition of a cell and a root index), which it turns into points with
// its own formulas. Everything else it decides itself, exactly; nothing is left undecided and no
// decision has a margin.
//
//   planarity  (K1) every pair of primitives of two different live edges is tested for a common
//              point other than a common end vertex (two spokes at one vertex: a common point
//              other than the vertex, which is when they lie on one ray); the candidate pairs are
//              all pairs, or the pairs whose boxes meet, where a box holds its primitive for
//              certain (every coordinate bounded from the oracle's own error bound and rounded
//              outward, an arc part's box with its exact extreme in y when it holds it), so a pair
//              left out is disjoint. Each pair is decided by interval filters that are proofs
//              about it (orientation signs, a segment inside the open disc or outside the circle,
//              the x and y ranges of a monotone part, two circles apart or nested), else by the
//              exact predicate. Within one drawing (a simple path): the spoke [v0, b] and
//              the curve part meet only at b, the curve part and the spoke [a, v1] only at a, the
//              two spokes not at all (only at b when b = a). Joints of two edges that coincide
//              are counted too.
//   shape      (K2, K3) v0 != v1; both joints on the piece, b not after a; the piece inside one
//              half of its circle; the oracle's number of primitives the code's (edgePrims).
//   joints     (K4) at b the spoke towards v0 and the curve part leave in different directions;
//              the same at a.
//   fans       (K5) the ends of the live edges at every vertex sorted by the angle of their
//              joints about it (half-plane, then the sign of a cross product): two on one ray;
//              and the order against the code's rotation (computeRotation).
//   faces      (Theorem 3) the boundary cycles of the rotation, per connected component:
//              V - E + F = 2.
//   separation (K6) every vertex against every primitive of a drawing that does not end at it:
//              closer than 1/4 - 2^-48 (exact), with the measured least distance. The distance to
//              a curve part on a circle is | |w - c| - R | when the point of the circle nearest to
//              w lies on the part (decided exactly), else the distance to the nearer end; it is
//              measured as |d2 - R2| / (|w - c| + R) with d2 - R2 exact, so that it has no
//              cancellation for a short or flat arc (item d).
//   ends       (N5.3a, K10) every end vertex within rho of its joint (exact), with the largest.
//   labels     (K9, Theorem 8) at sample points on no drawing and farther than 33/16 eps
//              from every input segment, the winding number of the live edges weighted by dw
//              against that of the input, in each channel, both by exact ray crossings.
//
// ocOf, oPointX, the oracle's pieces and the planarity of the primitives were in t_cells (N3.8,
// N3.10); they moved here when t_noding came to use them, and gained the rigorous boxes,
// the checks within one drawing and the rest of the list above.
#pragma once

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <cstdint>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

#include "arr/noding.h"
#include "noding_oracle.h"

namespace noracle {

// ---- Oracle curves of the kernel's conditions, and the oracle's value of its points.

inline Rat pow2r(int k) { return ro(std::ldexp(1.0, k)); }

// The oracle's curve of any XCurve, as an OSeg (only the fields oMeet reads, and for a Segment all
// of them). A Disc is the circle (a, r eps); a Bisector of v = a (weight ja) and u = b (weight jb)
// is the line 2 X.(b - a) + |a|^2 - |b|^2 - (ja - jb) eps^2 2^-96 = 0, directed as the kernel's
// lines are, (Gy, -Gx) for G = 2 (b - a).
inline OSeg ocOf(const XCurve& c, double eps)
{
    switch (c.kind) {
    case XCurve::Kind::Segment:
        return oseg(c.a, c.b, c.bulge, eps);
    case XCurve::Kind::Disc: {
        OSeg o;
        o.circle = true;
        o.bulge = 1.0;
        o.Cx = ro(c.a.x);
        o.Cy = ro(c.a.y);
        const Rat r = ri(c.r.num) * pow2r(c.r.shift) * ro(eps);
        o.r2 = r * r;
        return o;
    }
    case XCurve::Kind::Bisector: {
        OSeg o;
        o.circle = false;
        const Rat ax_ = ro(c.a.x), ay_ = ro(c.a.y), bx = ro(c.b.x), by = ro(c.b.y);
        const Rat Gx = ri(2) * (bx - ax_), Gy = ri(2) * (by - ay_);
        const Rat K = ax_ * ax_ + ay_ * ay_ - bx * bx - by * by -
                      (ri(c.ja) - ri(c.jb)) * ro(eps) * ro(eps) * pow2r(-96);
        const Rat L = Gx * Gx + Gy * Gy;
        o.Px = (ri(0) - K) * Gx / L;
        o.Py = (ri(0) - K) * Gy / L;
        xo::reduce(o.Px);
        xo::reduce(o.Py);
        o.Tx = Gy;
        o.Ty = ri(0) - Gx;
        return o;
    }
    }
    return OSeg();
}

// The oracle's value of a point of the code: a double, a common point of two curves of any kind, an
// x-extreme.
inline bool oPointX(const XPoint& X, double eps, OP& out)
{
    if (X.kind != XPoint::Kind::Meet)
        return oPoint(X, eps, out);
    std::vector<OP> pts;
    const int n = oMeet(ocOf(X.c1, eps), ocOf(X.c2, eps), pts);
    if (X.index < 0 || n <= X.index)
        return false;
    out = pts[static_cast<std::size_t>(X.index)];
    return true;
}

// ---- Intervals of long doubles that hold a value for certain: every bound moved outward after
// every operation by 2^-62 of itself (the rounding of one operation is at most 2^-64) and by
// 2^-16000 (below every quantity of the domain, above the long doubles that underflow). A sign
// is known when the interval excludes 0; NaN or infinite bounds leave it unknown.

struct Iv {
    long double lo = 0.0L, hi = 0.0L;
};

// In the format of long double: 2^-62 is 2^(2-p) with p = 64 on x87 (four
// units of the rounding 2^-p; 2^-51 where long double is a double), and 2^-16000 is an absolute
// term above the error of an operation that underflows (2^-1072 where long double is a double,
// whose exponent range is that of the doubles).
inline constexpr int kOracleDigits = std::numeric_limits<long double>::digits;
inline const long double kIvRel = std::ldexp(1.0L, 2 - kOracleDigits);
inline const long double kIvRel60 = std::ldexp(1.0L, 4 - kOracleDigits);   // 2^-60 on x87
inline const long double kIvAbs = std::ldexp(std::numeric_limits<long double>::denorm_min(), kOracleDigits >= 64 ? 445 : 2);

inline long double ivDown(long double v) { return v - std::fabs(v) * kIvRel - kIvAbs; }
inline long double ivUp(long double v) { return v + std::fabs(v) * kIvRel + kIvAbs; }
inline Iv operator+(Iv a, Iv b) { return Iv{ivDown(a.lo + b.lo), ivUp(a.hi + b.hi)}; }
inline Iv operator-(Iv a, Iv b) { return Iv{ivDown(a.lo - b.hi), ivUp(a.hi - b.lo)}; }
inline Iv operator*(Iv a, Iv b)
{
    const long double p1 = a.lo * b.lo, p2 = a.lo * b.hi, p3 = a.hi * b.lo, p4 = a.hi * b.hi;
    return Iv{ivDown(std::min(std::min(p1, p2), std::min(p3, p4))), ivUp(std::max(std::max(p1, p2), std::max(p3, p4)))};
}
// 1 or -1 if the sign is certain, 0 if not.
inline int ivSign(Iv a)
{
    if (a.lo > 0.0L && std::isfinite(a.hi))
        return 1;
    if (a.hi < 0.0L && std::isfinite(a.lo))
        return -1;
    return 0;
}

// ---- The oracle's pieces.

struct OPiece {
    OSeg c;
    int half = 0;       // 0 on a line
    int axis = 0;       // 1 on a vertical line
    int dir = 1;        // the sign of the coordinate's change from s to e
    OP s, e;
    Iv cx, cy, R;       // a circle's centre and radius, for certain (the filters below)
};

inline const QS& coordOf(const OP& p, int axis) { return axis == 0 ? p.x : p.y; }

inline bool makeOPiece(const XPieceRec& P, double eps, OPiece& o)
{
    o.c = oseg(P.x.curve.a, P.x.curve.b, P.x.curve.bulge, eps);
    o.half = P.x.half;
    o.axis = (!o.c.circle && P.x.curve.a.x == P.x.curve.b.x) ? 1 : 0;
    if (!oPoint(P.x.s, eps, o.s) || !oPoint(P.x.e, eps, o.e))
        return false;
    o.dir = sg(coordOf(o.e, o.axis) - coordOf(o.s, o.axis));
    return o.dir != 0;
}

inline int posCmp(const OPiece& P, const OP& A, const OP& B) { return sg(coordOf(A, P.axis) - coordOf(B, P.axis)) * P.dir; }

// X, a point of the piece's curve, on the closed piece.
inline bool onOPiece(const OPiece& P, const OP& X)
{
    if (P.c.circle && P.half * sg(X.y - qr(P.c.Cy)) < 0)
        return false;
    return posCmp(P, X, P.s) >= 0 && posCmp(P, X, P.e) <= 0;
}

// ---- Boxes that hold their objects for certain.

struct OBox {
    long double x0 = 0, y0 = 0, x1 = 0, y1 = 0;
};

// An approximation of a with a small relative error.
// xo::approx is within 2^-50 of the sum of the magnitudes of the terms of a, which can be far above
// |a| (a difference of two points near each other that are given through the centre of a large
// circle). Here a = P + Q sqrt(r) on its last radical, P and Q free of it: where P and Q sqrt(r)
// have opposite signs, a = (P^2 - Q^2 r) / (P - Q sqrt(r)), whose numerator has one radical less
// (and is approximated the same way) and whose denominator is a sum of two terms of one sign; else
// a is such a sum itself. No step subtracts nearly equal numbers, so the relative error is a sum
// of the relative errors of the steps: xo::approx of a rational (the top 96 bits of numerator and
// denominator, then one division: below 2^-62), a square root and a product or quotient (2^-63
// each), at most 6 levels deep (xo has at most 6 radicals): below 2^-55 in all. boundOf takes
// 2^-40 of it as its bound.
inline long double approxSure(const QS& a)
{
    int h = -1;
    for (std::size_t m = 0; m < a.c.size(); ++m)
        if (xo::sgn(a.c[m]) != 0)
            for (std::size_t k = 0; k < a.rad.size(); ++k)
                if (m >> k & 1)
                    h = std::max(h, static_cast<int>(k));
    if (h < 0)
        return a.c.empty() ? 0.0L : xo::approx(a.c[0]);
    QS P = a, Q = a;
    for (std::size_t m = 0; m < a.c.size(); ++m)
        Q.c[m] = xo::zeroRat();
    const std::size_t bit = static_cast<std::size_t>(1) << h;
    for (std::size_t m = 0; m < a.c.size(); ++m)
        if (m & bit) {
            Q.c[m & ~bit] = a.c[m];
            P.c[m] = xo::zeroRat();
        }
    const Rat& r = a.rad[static_cast<std::size_t>(h)];
    const long double p = approxSure(P), q = approxSure(Q) * std::sqrt(std::max(0.0L, xo::approx(r)));
    if (p == 0.0L || q == 0.0L || (p > 0.0L) == (q > 0.0L))
        return p + q;
    const QS T = P * P - Q * Q * r;
    return approxSure(T) / (p - q);
}

// lo <= a <= hi for certain: the tighter of the bound of xo::approxQS (|value - v| <= e, widened
// by 2^-10 of itself and by 2^-60 of |v| for the rounding of v - e and v + e) and the relative
// bound 2^-40 of approxSure. A number whose coefficients are all 0 is exactly 0.
inline void boundOf(const QS& a, long double& lo, long double& hi)
{
    bool zero = true;
    for (const Rat& c : a.c)
        if (xo::sgn(c) != 0) {
            zero = false;
            break;
        }
    if (zero) {
        lo = hi = 0.0L;
        return;
    }
    long double v = 0.0L, e = 0.0L;
    xo::approxQS(a, v, e);
    if (!std::isfinite(v) || !std::isfinite(e)) {
        lo = -HUGE_VALL;
        hi = HUGE_VALL;
        return;
    }
    const long double w = e * (1.0L + 0x1p-10L) + std::fabs(v) * kIvRel60 + kIvAbs;
    lo = v - w;
    hi = v + w;
    if (w > std::fabs(v) * 0x1p-40L) {
        const long double u = approxSure(a);
        const long double t = std::fabs(u) * 0x1p-40L + kIvAbs;
        if (std::isfinite(u)) {
            lo = std::max(lo, u - t);
            hi = std::min(hi, u + t);
        }
    }
}

inline OBox boxOfPoint(const OP& p)
{
    OBox b;
    boundOf(p.x, b.x0, b.x1);
    boundOf(p.y, b.y0, b.y1);
    return b;
}

inline OBox joinBoxes(const OBox& a, const OBox& b)
{
    OBox r;
    r.x0 = std::min(a.x0, b.x0);
    r.y0 = std::min(a.y0, b.y0);
    r.x1 = std::max(a.x1, b.x1);
    r.y1 = std::max(a.y1, b.y1);
    return r;
}

inline bool boxesMeetO(const OBox& a, const OBox& b) { return a.x0 <= b.x1 && b.x0 <= a.x1 && a.y0 <= b.y1 && b.y0 <= a.y1; }

// ---- The primitives of the live edges' drawings.

struct OPrim {
    int kind = 0;            // 0 spoke from the vertex p to the joint q; 1 curve part from p to q
                             // in the piece's order
    std::int32_t edge = -1;
    std::int32_t vtx = -1;   // spoke: its vertex
    OP p, q;
    const OPiece* piece = nullptr;
    OBox box;
    Iv px, py, qx, qy;       // p and q, for certain
};

inline int orientQ(const OP& a, const OP& b, const OP& c) { return sg((b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x)); }

inline bool inBoxQ(const OP& a, const OP& b, const OP& c)
{
    return sg(c.x - a.x) * sg(c.x - b.x) <= 0 && sg(c.y - a.y) * sg(c.y - b.y) <= 0;
}

// Closed segments [p1, p2] and [q1, q2] have a common point.
inline bool segMeet(const OP& p1, const OP& p2, const OP& q1, const OP& q2)
{
    const int o1 = orientQ(p1, p2, q1), o2 = orientQ(p1, p2, q2), o3 = orientQ(q1, q2, p1), o4 = orientQ(q1, q2, p2);
    if (o1 * o2 < 0 && o3 * o4 < 0)
        return true;
    return (o1 == 0 && inBoxQ(p1, p2, q1)) || (o2 == 0 && inBoxQ(p1, p2, q2)) || (o3 == 0 && inBoxQ(q1, q2, p1)) ||
           (o4 == 0 && inBoxQ(q1, q2, p2));
}

// X on the curve of the part: on the part.
inline bool onPart(const OPrim& A, const OP& X)
{
    const OPiece& P = *A.piece;
    if (P.c.circle && P.half * sg(X.y - qr(P.c.Cy)) < 0)
        return false;
    return posCmp(P, X, A.p) >= 0 && posCmp(P, X, A.q) <= 0;
}

struct Fr {
    QS n, d;   // n / d, d > 0
};

inline Fr fr(const QS& n, const QS& d)
{
    if (sg(d) < 0)
        return Fr{-n, -d};
    return Fr{n, d};
}

inline int frCmp(const Fr& a, const Fr& b) { return sg(a.n * b.d - b.n * a.d); }

// A segment [P, Q] against a part on a circle: a root of |X(t) - c|^2 = r^2, X(t) = P + t (Q - P),
// for t in [0, 1] with X(t) in the part's x range and on its half.
inline bool segArcMeet(const OP& P0, const OP& Q0, const OPrim& A)
{
    const OPiece& Pc = *A.piece;
    const QS cx = qr(Pc.c.Cx), cy = qr(Pc.c.Cy);
    const QS Dx = Q0.x - P0.x, Dy = Q0.y - P0.y;
    const QS ex = P0.x - cx, ey = P0.y - cy;
    const QS al = Dx * Dx + Dy * Dy;
    if (sg(al) == 0)
        return onPart(A, P0) && sg(ex * ex + ey * ey - qr(Pc.c.r2)) == 0;
    const QS be = qr(ri(2)) * (ex * Dx + ey * Dy);
    const QS ga = ex * ex + ey * ey - qr(Pc.c.r2);
    const QS one = qr(ri(1)), zero = qr(ri(0));
    Fr lo{zero, one}, hi{one, one};
    auto lower = [&lo](const Fr& f) {
        if (frCmp(f, lo) > 0)
            lo = f;
    };
    auto upper = [&hi](const Fr& f) {
        if (frCmp(f, hi) < 0)
            hi = f;
    };
    // The x range of the part.
    const bool pFirst = sg(A.p.x - A.q.x) <= 0;
    const QS& xlo = pFirst ? A.p.x : A.q.x;
    const QS& xhi = pFirst ? A.q.x : A.p.x;
    const int sdx = sg(Dx);
    if (sdx > 0) {
        lower(fr(xlo - P0.x, Dx));
        upper(fr(xhi - P0.x, Dx));
    } else if (sdx < 0) {
        lower(fr(xhi - P0.x, Dx));
        upper(fr(xlo - P0.x, Dx));
    } else if (sg(P0.x - xlo) < 0 || sg(xhi - P0.x) < 0) {
        return false;
    }
    // The half: h (y(t) - cy) >= 0.
    const QS k0 = Pc.half > 0 ? ey : -ey;
    const QS k1 = Pc.half > 0 ? Dy : -Dy;
    const int s1 = sg(k1);
    if (s1 > 0)
        lower(fr(-k0, k1));
    else if (s1 < 0)
        upper(fr(-k0, k1));
    else if (sg(k0) < 0)
        return false;
    if (frCmp(lo, hi) > 0)
        return false;
    auto qAt = [&](const Fr& f) { return sg(al * f.n * f.n + be * f.n * f.d + ga * f.d * f.d); };
    const int sL = qAt(lo), sU = qAt(hi);
    if (sL == 0 || sU == 0 || sL != sU)
        return true;
    if (sL < 0)
        return false;
    // Both positive: the least of the quadratic, at t* = -be / (2 al), inside (lo, hi) and <= 0.
    const QS two_al = qr(ri(2)) * al;
    const bool afterLo = sg(zero - be * lo.d - two_al * lo.n) > 0;
    const bool beforeHi = sg(two_al * hi.n + be * hi.d) > 0;
    return afterLo && beforeHi && sg(be * be - qr(ri(4)) * al * ga) >= 0;
}

inline bool partPartMeet(const OPrim& A, const OPrim& B)
{
    const OPiece& P = *A.piece;
    const OPiece& Q = *B.piece;
    if (!P.c.circle && !Q.c.circle)
        return segMeet(A.p, A.q, B.p, B.q);
    std::vector<OP> pts;
    const int n = oMeet(P.c, Q.c, pts);
    if (n < 0) {
        // One circle.
        if (P.half == Q.half) {
            const QS a0 = sg(A.p.x - A.q.x) <= 0 ? A.p.x : A.q.x, a1 = sg(A.p.x - A.q.x) <= 0 ? A.q.x : A.p.x;
            const QS b0 = sg(B.p.x - B.q.x) <= 0 ? B.p.x : B.q.x, b1 = sg(B.p.x - B.q.x) <= 0 ? B.q.x : B.p.x;
            return sg(a0 - b1) <= 0 && sg(b0 - a1) <= 0;
        }
        const QS r = xo::qsRoot(P.c.r2);
        for (int side = -1; side <= 1; side += 2) {
            const OP E{side < 0 ? qr(P.c.Cx) - r : qr(P.c.Cx) + r, qr(P.c.Cy)};
            if (onPart(A, E) && onPart(B, E))
                return true;
        }
        return false;
    }
    for (const OP& X : pts)
        if (onPart(A, X) && onPart(B, X))
            return true;
    return false;
}

// Filters in front of the exact decisions, from intervals that hold their values for certain:
// 0 if A and B surely have no common point (other than their common vertex for two spokes at one
// vertex), 1 if they surely have one, -1 if the intervals cannot tell. Every pair is decided: a
// filter is a proof about the pair, not a box that leaves the pair out.
inline int ivOrient(Iv ax_, Iv ay_, Iv bx, Iv by, Iv cx, Iv cy) { return ivSign((bx - ax_) * (cy - ay_) - (by - ay_) * (cx - ax_)); }

inline int segSegFast(const OPrim& A, const OPrim& B)
{
    const int o1 = ivOrient(A.px, A.py, A.qx, A.qy, B.px, B.py), o2 = ivOrient(A.px, A.py, A.qx, A.qy, B.qx, B.qy);
    const int o3 = ivOrient(B.px, B.py, B.qx, B.qy, A.px, A.py), o4 = ivOrient(B.px, B.py, B.qx, B.qy, A.qx, A.qy);
    if (o1 * o2 > 0 || o3 * o4 > 0)
        return 0;
    if (o1 * o2 < 0 && o3 * o4 < 0)
        return 1;
    return -1;
}

// The x range of a primitive that is a segment or a part monotone in x: its ends'.
inline void xRangeOf(const OPrim& A, long double& lo, long double& hi)
{
    lo = std::min(A.px.lo, A.qx.lo);
    hi = std::max(A.px.hi, A.qx.hi);
}

inline int segArcFast(const OPrim& S, const OPrim& C)
{
    long double s0, s1, c0, c1;
    xRangeOf(S, s0, s1);
    xRangeOf(C, c0, c1);
    if (s1 < c0 || c1 < s0)
        return 0;
    // The y range of the part (its certain box: its ends, and its extreme in y if it holds it).
    if (std::max(S.py.hi, S.qy.hi) < C.box.y0 || std::min(S.py.lo, S.qy.lo) > C.box.y1)
        return 0;
    const OPiece& P = *C.piece;
    const Iv R2 = P.R * P.R;
    const Iv wx = P.cx - S.px, wy = P.cy - S.py;          // c - p
    const Iv fp = wx * wx + wy * wy - R2;
    const Iv ux = P.cx - S.qx, uy = P.cy - S.qy;          // c - q
    const Iv fq = ux * ux + uy * uy - R2;
    const int sp = ivSign(fp), sq_ = ivSign(fq);
    if (sp < 0 && sq_ < 0)
        return 0;                                          // inside the open disc
    const Iv dx = S.qx - S.px, dy = S.qy - S.py;
    const Iv t = wx * dx + wy * dy, L = dx * dx + dy * dy;
    if (ivSign(t) < 0 && sp > 0)
        return 0;                                          // nearest point p, outside
    if (ivSign(t - L) > 0 && sq_ > 0)
        return 0;                                          // nearest point q, outside
    if (ivSign(t) > 0 && ivSign(L - t) > 0 && ivSign((wx * wx + wy * wy) * L - t * t - R2 * L) > 0)
        return 0;                                          // the nearest point between, outside
    return -1;
}

inline int arcArcFast(const OPrim& A, const OPrim& B)
{
    long double a0, a1, b0, b1;
    xRangeOf(A, a0, a1);
    xRangeOf(B, b0, b1);
    if (a1 < b0 || b1 < a0 || A.box.y1 < B.box.y0 || B.box.y1 < A.box.y0)
        return 0;
    const OPiece& P = *A.piece;
    const OPiece& Q = *B.piece;
    const Iv dx = P.cx - Q.cx, dy = P.cy - Q.cy;
    const Iv d2 = dx * dx + dy * dy;
    const Iv sum = P.R + Q.R, dif = P.R - Q.R;
    if (ivSign(d2 - sum * sum) > 0 || ivSign(dif * dif - d2) > 0)
        return 0;                                          // apart, or one inside the other
    return -1;
}

inline int primsMeetFast(const OPrim& A, const OPrim& B)
{
    const bool aArc = A.kind == 1 && A.piece->c.circle, bArc = B.kind == 1 && B.piece->c.circle;
    if (!aArc && !bArc) {
        if (A.kind == 0 && B.kind == 0 && A.vtx == B.vtx)
            return ivOrient(A.px, A.py, A.qx, A.qy, B.qx, B.qy) != 0 ? 0 : -1;
        return segSegFast(A, B);
    }
    if (aArc && bArc)
        return arcArcFast(A, B);
    return aArc ? segArcFast(B, A) : segArcFast(A, B);
}

// A and B of two different edges have a common point, other than their common vertex if both are
// spokes at one vertex.
inline bool primsMeetO(const OPrim& A, const OPrim& B)
{
    const int fast = primsMeetFast(A, B);
    if (fast >= 0)
        return fast == 1;
    if (A.kind == 0 && B.kind == 0) {
        if (A.vtx == B.vtx) {
            // Two spokes from one vertex v: a common point other than v iff they lie on one ray.
            const OP& v = A.p;
            if (orientQ(v, A.q, B.q) != 0)
                return false;
            return sg((A.q.x - v.x) * (B.q.x - v.x) + (A.q.y - v.y) * (B.q.y - v.y)) > 0;
        }
        return segMeet(A.p, A.q, B.p, B.q);
    }
    if (A.kind == 1 && B.kind == 1)
        return partPartMeet(A, B);
    const OPrim& S = A.kind == 0 ? A : B;
    const OPrim& C = A.kind == 0 ? B : A;
    if (!C.piece->c.circle)
        return segMeet(S.p, S.q, C.p, C.q);
    return segArcMeet(S.p, S.q, C);
}

// Segments [p1, X] and [q1, X] with the common end X: a common point other than X. Two segments
// on different lines meet at most once; on one line they overlap beyond X iff they leave X on
// the same side.
inline bool segMeetBeyond(const OP& p1, const OP& q1, const OP& X)
{
    if (orientQ(p1, X, q1) != 0)
        return false;
    return sg((p1.x - X.x) * (q1.x - X.x) + (p1.y - X.y) * (q1.y - X.y)) > 0;
}

// The spoke [S, X] against the part A on a circle, X a point of A on its circle: a common point
// other than X. The line X + t (S - X) meets the circle at t = 0 and t2 = -be / al, al = |S - X|^2,
// be = 2 (S - X).(X - c); the point at t2 is on the spoke iff 0 < t2 <= 1, and on the part iff
// it is on the part's half and in its x range (multiplied through by al > 0).
inline bool spokeArcBeyond(const OP& S, const OP& X, const OPrim& A)
{
    const OPiece& Pc = *A.piece;
    const QS cx = qr(Pc.c.Cx), cy = qr(Pc.c.Cy);
    const QS Dx = S.x - X.x, Dy = S.y - X.y;
    const QS al = Dx * Dx + Dy * Dy;
    const QS mbe = qr(ri(-2)) * (Dx * (X.x - cx) + Dy * (X.y - cy));
    if (sg(mbe) <= 0 || sg(al - mbe) < 0)
        return false;
    // al Y = al X + mbe D.
    const QS Yx = al * X.x + mbe * Dx, Yy = al * X.y + mbe * Dy;
    if (Pc.half * sg(Yy - al * cy) < 0)
        return false;
    const bool pFirst = sg(A.p.x - A.q.x) <= 0;
    const QS& xlo = pFirst ? A.p.x : A.q.x;
    const QS& xhi = pFirst ? A.q.x : A.p.x;
    return sg(Yx - al * xlo) >= 0 && sg(al * xhi - Yx) >= 0;
}

// The spoke [S, X] against the part A that ends at X (a line or a circle): a common point other
// than X.
inline bool spokePartBeyond(const OP& S, const OP& X, const OPrim& A)
{
    if (!A.piece->c.circle) {
        const OP& other = equalOP(A.p, X) ? A.q : A.p;
        return segMeetBeyond(S, other, X);
    }
    return spokeArcBeyond(S, X, A);
}

// The tangent of the part at X in the direction of the piece (lines: from p to q; circles:
// counter-clockwise, the direction of every circle piece).
inline void tangentAt(const OPrim& A, const OP& X, QS& tx, QS& ty)
{
    const OPiece& P = *A.piece;
    if (!P.c.circle) {
        tx = A.q.x - A.p.x;
        ty = A.q.y - A.p.y;
        return;
    }
    tx = qr(P.c.Cy) - X.y;
    ty = X.x - qr(P.c.Cx);
}

// K4: the spoke from X towards S and the direction (tx, ty) leave X on one ray.
inline bool sameRay(const OP& X, const OP& S, const QS& tx, const QS& ty)
{
    const QS ux = S.x - X.x, uy = S.y - X.y;
    return sg(ux * ty - uy * tx) == 0 && sg(ux * tx + uy * ty) > 0;
}

// ---- The drawings of the live edges, as the oracle reads them.

struct ODrawings {
    bool built = true;
    std::string why;
    double eps = 0.0;
    std::vector<OPiece> pieces;
    std::vector<std::uint8_t> made;
    std::vector<OPrim> prim;
    std::vector<std::int32_t> first;   // per edge: its first primitive, -1 if not live
    std::vector<std::int32_t> count;   // per edge: its number of primitives (2 or 3)
    std::vector<OP> joint;             // per edge end 2 e + end: b (end 0) or a (end 1)
    long shapeDefects = 0;             // K2, K3 (see the head)
};

inline void setIv(OPrim& m)
{
    boundOf(m.p.x, m.px.lo, m.px.hi);
    boundOf(m.p.y, m.py.lo, m.py.hi);
    boundOf(m.q.x, m.qx.lo, m.qx.hi);
    boundOf(m.q.y, m.qy.lo, m.qy.hi);
}

inline void buildDrawings(const Workspace& ws, ODrawings& d, long maxPrims)
{
    d = ODrawings();
    d.eps = ws.stats.eps;
    const double eps = d.eps;
    const std::size_t ne = ws.arr.edge.size();
    d.pieces.resize(ws.xpiece.size());
    d.made.assign(ws.xpiece.size(), 0);
    d.first.assign(ne, -1);
    d.count.assign(ne, 0);
    d.joint.resize(2 * ne);
    for (std::size_t e = 0; e < ne; ++e) {
        const Edge& E = ws.arr.edge[e];
        if (E.flags & EdgeRemoved)
            continue;
        const std::size_t pi = static_cast<std::size_t>(E.piece);
        if (!d.made[pi]) {
            if (!makeOPiece(ws.xpiece[pi], eps, d.pieces[pi])) {
                d.built = false;
                d.why = "a piece the oracle cannot read";
                return;
            }
            d.made[pi] = 1;
            if (d.pieces[pi].c.circle) {
                OPiece& Pw = d.pieces[pi];
                boundOf(qr(Pw.c.Cx), Pw.cx.lo, Pw.cx.hi);
                boundOf(qr(Pw.c.Cy), Pw.cy.lo, Pw.cy.hi);
                boundOf(xo::qsRoot(Pw.c.r2), Pw.R.lo, Pw.R.hi);
            }
            // K3: a piece on a circle lies in one half.
            const OPiece& P = d.pieces[pi];
            if (P.c.circle && (P.half == 0 || P.half * sg(P.s.y - qr(P.c.Cy)) < 0 || P.half * sg(P.e.y - qr(P.c.Cy)) < 0))
                ++d.shapeDefects;
        }
        const OPiece* P = &d.pieces[pi];
        OP b, a;
        if (!oPointX(xBreakPoint(ws, E.piece, E.v0, E.b), eps, b) || !oPointX(xBreakPoint(ws, E.piece, E.v1, E.a), eps, a)) {
            d.built = false;
            d.why = "a joint the oracle cannot read";
            return;
        }
        // K2: v0 != v1; b and a on the piece's curve and on the piece, b not after a.
        if (E.v0 == E.v1)
            ++d.shapeDefects;
        auto onCurve = [&P](const OP& X) {
            if (P->c.circle)
                return sg(sq(X.x - qr(P->c.Cx)) + sq(X.y - qr(P->c.Cy)) - qr(P->c.r2)) == 0;
            return sg(qr(P->c.Tx) * (X.y - qr(P->c.Py)) - qr(P->c.Ty) * (X.x - qr(P->c.Px))) == 0;
        };
        if (!onCurve(b) || !onCurve(a) || !onOPiece(*P, b) || !onOPiece(*P, a) || posCmp(*P, b, a) > 0)
            ++d.shapeDefects;
        d.joint[2 * e] = b;
        d.joint[2 * e + 1] = a;
        d.first[e] = static_cast<std::int32_t>(d.prim.size());
        OPrim s0;
        s0.kind = 0;
        s0.edge = static_cast<std::int32_t>(e);
        s0.vtx = E.v0;
        s0.p = op(ws.arr.vertex[static_cast<std::size_t>(E.v0)].p);
        s0.q = b;
        s0.box = joinBoxes(boxOfPoint(s0.p), boxOfPoint(b));
        setIv(s0);
        d.prim.push_back(s0);
        if (!equalOP(b, a)) {
            OPrim m;
            m.kind = 1;
            m.edge = static_cast<std::int32_t>(e);
            m.p = b;
            m.q = a;
            m.piece = P;
            m.box = joinBoxes(boxOfPoint(b), boxOfPoint(a));
            setIv(m);
            if (P->c.circle) {
                // The extreme in y of the half, if the part holds it (its x between the ends').
                const QS cx = qr(P->c.Cx);
                const int s1 = sg(cx - b.x), s2 = sg(cx - a.x);
                if (s1 * s2 <= 0) {
                    long double r0, r1;
                    boundOf(xo::qsRoot(P->c.r2), r0, r1);
                    long double c0, c1;
                    boundOf(qr(P->c.Cy), c0, c1);
                    if (P->half > 0)
                        m.box.y1 = std::max(m.box.y1, c1 + r1 + (std::fabs(c1) + r1) * kIvRel60);
                    else
                        m.box.y0 = std::min(m.box.y0, c0 - r1 - (std::fabs(c0) + r1) * kIvRel60);
                }
            }
            d.prim.push_back(m);
        }
        OPrim s1;
        s1.kind = 0;
        s1.edge = static_cast<std::int32_t>(e);
        s1.vtx = E.v1;
        s1.p = op(ws.arr.vertex[static_cast<std::size_t>(E.v1)].p);
        s1.q = a;
        s1.box = joinBoxes(boxOfPoint(s1.p), boxOfPoint(a));
        setIv(s1);
        d.prim.push_back(s1);
        d.count[e] = static_cast<std::int32_t>(d.prim.size()) - d.first[e];
        // The code's primitives: as many.
        XPrim xp[3];
        if (edgePrims(ws, static_cast<std::int32_t>(e), xp) != d.count[e])
            ++d.shapeDefects;
        if (static_cast<long>(d.prim.size()) > maxPrims) {
            d.built = false;
            d.why = "more primitives than the oracle takes";
            return;
        }
    }
}

struct PlanarityResult {
    long meetings = 0;        // primitives of two different edges with a common point they may not have
    long sharedJoints = 0;    // joints of two different edges at one point
    long selfMeetings = 0;    // drawings that are not simple paths
    long joints = 0;          // K4: joints where the spoke and the curve part leave on one ray
    long pairs = 0, prims = 0;
    long exactPairs = 0;      // pairs the interval filters could not decide
    double withinSeconds = 0.0;
    bool built = true;
    std::string example;
};

// Within one drawing: simple path (selfMeetings) and K4 (joints).
inline void checkWithin(const ODrawings& d, std::size_t e, PlanarityResult& r)
{
    const std::int32_t f = d.first[e];
    const OPrim& s0 = d.prim[static_cast<std::size_t>(f)];
    const OP& b = d.joint[2 * e];
    const OP& a = d.joint[2 * e + 1];
    if (d.count[e] == 2) {
        const OPrim& s1 = d.prim[static_cast<std::size_t>(f) + 1];
        if (segMeetBeyond(s0.p, s1.p, b))
            ++r.selfMeetings;
        return;
    }
    const OPrim& m = d.prim[static_cast<std::size_t>(f) + 1];
    const OPrim& s1 = d.prim[static_cast<std::size_t>(f) + 2];
    if (spokePartBeyond(s0.p, b, m) || spokePartBeyond(s1.p, a, m) || segMeet(s0.p, s0.q, s1.p, s1.q))
        ++r.selfMeetings;
    QS tx, ty;
    tangentAt(m, b, tx, ty);
    if (sameRay(b, s0.p, tx, ty))
        ++r.joints;
    tangentAt(m, a, tx, ty);
    if (sameRay(a, s1.p, -tx, -ty))
        ++r.joints;
}

// Every pair of primitives of two different live edges (all pairs, or the pairs whose certain
// boxes meet), every drawing within itself, and the joints.
inline PlanarityResult planarityOf(const ODrawings& d, bool allPairs)
{
    PlanarityResult res;
    res.built = d.built;
    if (!d.built)
        return res;
    res.prims = static_cast<long>(d.prim.size());
    const auto tw = std::chrono::steady_clock::now();
    for (std::size_t e = 0; e < d.first.size(); ++e)
        if (d.first[e] >= 0)
            checkWithin(d, e, res);
    res.withinSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - tw).count();
    const std::vector<OPrim>& prim = d.prim;
    std::vector<std::size_t> order(prim.size());
    for (std::size_t i = 0; i < prim.size(); ++i)
        order[i] = i;
    std::sort(order.begin(), order.end(), [&prim](std::size_t a, std::size_t b) { return prim[a].box.x0 < prim[b].box.x0; });
    for (std::size_t i = 0; i < order.size(); ++i) {
        const OPrim& A = prim[order[i]];
        for (std::size_t j = i + 1; j < order.size(); ++j) {
            const OPrim& B = prim[order[j]];
            if (!allPairs && B.box.x0 > A.box.x1)
                break;
            if (A.edge == B.edge)
                continue;
            if (!allPairs && !boxesMeetO(A.box, B.box))
                continue;
            ++res.pairs;
            if (primsMeetFast(A, B) < 0)
                ++res.exactPairs;
            if (primsMeetO(A, B)) {
                ++res.meetings;
                if (res.example.empty())
                    res.example = "edges " + std::to_string(A.edge) + " and " + std::to_string(B.edge);
            }
        }
    }
    // Joints of two edges at one point.
    std::vector<std::pair<OBox, std::size_t>> jb;
    for (std::size_t k = 0; k < d.joint.size(); ++k)
        if (d.first[k / 2] >= 0)
            jb.emplace_back(boxOfPoint(d.joint[k]), k);
    std::sort(jb.begin(), jb.end(), [](const std::pair<OBox, std::size_t>& a, const std::pair<OBox, std::size_t>& b) {
        return a.first.x0 < b.first.x0;
    });
    for (std::size_t i = 0; i < jb.size(); ++i)
        for (std::size_t j = i + 1; j < jb.size() && jb[j].first.x0 <= jb[i].first.x1; ++j)
            if (jb[i].second / 2 != jb[j].second / 2 && boxesMeetO(jb[i].first, jb[j].first) &&
                equalOP(d.joint[jb[i].second], d.joint[jb[j].second]))
                ++res.sharedJoints;
    return res;
}

// The planarity of the live edges of ws (gate G4w and N3.10 of t_cells call it).
inline PlanarityResult planarity(const Workspace& ws, bool allPairs, long maxPrims)
{
    ODrawings d;
    buildDrawings(ws, d, maxPrims);
    PlanarityResult r = planarityOf(d, allPairs);
    r.built = d.built;
    return r;
}

// ---- K5 and the faces.

// The order of the directions a - v and b - v by angle from (1, 0), counter-clockwise: -1, 0
// (one ray), 1.
inline int angleCmpO(const OP& v, const OP& a, const OP& b)
{
    const QS ax_ = a.x - v.x, ay_ = a.y - v.y, bx = b.x - v.x, by = b.y - v.y;
    auto half = [](const QS& x, const QS& y) {
        const int sy = sg(y);
        return (sy > 0 || (sy == 0 && sg(x) > 0)) ? 0 : 1;
    };
    const int ha = half(ax_, ay_), hb = half(bx, by);
    if (ha != hb)
        return ha < hb ? -1 : 1;
    const int c = sg(ax_ * by - ay_ * bx);
    return c > 0 ? -1 : (c < 0 ? 1 : 0);
}

struct FanResult {
    long ties = 0;            // two ends of one vertex on one ray (K5)
    long mismatches = 0;      // vertices whose order differs from the code's rotation
    long eulerDefects = 0;    // components with V - E + F != 2
    long components = 0, faces = 0;
    long comparisons = 0;
    int maxDegree = 0;
};

// The fans by the oracle, against arr.fan (the caller runs computeRotation first), and the faces
// of the oracle's rotation.
inline FanResult fansAndFaces(const Workspace& ws, const ODrawings& d)
{
    FanResult r;
    const std::size_t nv = ws.arr.vertex.size(), ne = ws.arr.edge.size();
    std::vector<std::vector<std::int32_t>> fan(nv);
    for (std::size_t e = 0; e < ne; ++e) {
        if (d.first[e] < 0)
            continue;
        const Edge& E = ws.arr.edge[e];
        fan[static_cast<std::size_t>(E.v0)].push_back(static_cast<std::int32_t>(2 * e));
        fan[static_cast<std::size_t>(E.v1)].push_back(static_cast<std::int32_t>(2 * e + 1));
    }
    std::vector<std::int32_t> pos(2 * ne, -1);
    for (std::size_t v = 0; v < nv; ++v) {
        std::vector<std::int32_t>& f = fan[v];
        r.maxDegree = std::max(r.maxDegree, static_cast<int>(f.size()));
        const OP V = op(ws.arr.vertex[v].p);
        if (f.size() > 1) {
            std::sort(f.begin(), f.end(), [&](std::int32_t p, std::int32_t q) {
                ++r.comparisons;
                const int c = angleCmpO(V, d.joint[static_cast<std::size_t>(p)], d.joint[static_cast<std::size_t>(q)]);
                return c != 0 ? c < 0 : p < q;
            });
            for (std::size_t k = 0; k + 1 < f.size(); ++k)
                if (angleCmpO(V, d.joint[static_cast<std::size_t>(f[k])], d.joint[static_cast<std::size_t>(f[k + 1])]) == 0)
                    ++r.ties;
        }
        // Against the code's rotation.
        bool same = ws.arr.fanStart.size() == nv + 1 &&
                    ws.arr.fanStart[v + 1] - ws.arr.fanStart[v] == static_cast<std::int32_t>(f.size());
        for (std::size_t k = 0; same && k < f.size(); ++k)
            same = ws.arr.fan[static_cast<std::size_t>(ws.arr.fanStart[v]) + k] == f[k];
        if (!same)
            ++r.mismatches;
        for (std::size_t k = 0; k < f.size(); ++k)
            pos[static_cast<std::size_t>(f[k])] = static_cast<std::int32_t>(k);
    }
    // Components (union-find over the vertices of live edges) and boundary cycles: the dart
    // 2 e + s runs from the end s of e to the other; at its head h the next dart leaves h along
    // the end that precedes the reversed dart's end in the counter-clockwise fan of h.
    std::vector<std::int32_t> parent(nv);
    for (std::size_t v = 0; v < nv; ++v)
        parent[v] = static_cast<std::int32_t>(v);
    auto root = [&parent](std::int32_t x) {
        while (parent[static_cast<std::size_t>(x)] != x)
            x = parent[static_cast<std::size_t>(x)] = parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(x)])];
        return x;
    };
    for (std::size_t e = 0; e < ne; ++e) {
        if (d.first[e] < 0)
            continue;
        const std::int32_t a = root(ws.arr.edge[e].v0), b = root(ws.arr.edge[e].v1);
        if (a != b)
            parent[static_cast<std::size_t>(std::max(a, b))] = std::min(a, b);
    }
    std::vector<long> V(nv, 0), E(nv, 0), F(nv, 0);
    for (std::size_t v = 0; v < nv; ++v)
        if (!fan[v].empty())
            ++V[static_cast<std::size_t>(root(static_cast<std::int32_t>(v)))];
    std::vector<std::uint8_t> seen(2 * ne, 0);
    for (std::size_t e = 0; e < ne; ++e) {
        if (d.first[e] < 0)
            continue;
        const std::size_t c = static_cast<std::size_t>(root(ws.arr.edge[e].v0));
        ++E[c];
        for (int s = 0; s < 2; ++s) {
            const std::size_t start = 2 * e + static_cast<std::size_t>(s);
            if (seen[start])
                continue;
            ++F[c];
            ++r.faces;
            std::size_t dart = start;
            long guard = 0;
            while (!seen[dart] && guard++ <= static_cast<long>(2 * ne)) {
                seen[dart] = 1;
                const std::size_t ed = dart / 2;
                const int tail = static_cast<int>(dart % 2);
                const std::size_t headEnd = 2 * ed + static_cast<std::size_t>(1 - tail);
                const Edge& Ed = ws.arr.edge[ed];
                const std::size_t h = static_cast<std::size_t>(tail == 0 ? Ed.v1 : Ed.v0);
                const std::vector<std::int32_t>& f = fan[h];
                const std::int32_t k = pos[headEnd];
                const std::int32_t prev = f[static_cast<std::size_t>((k + static_cast<std::int32_t>(f.size()) - 1) % static_cast<std::int32_t>(f.size()))];
                dart = static_cast<std::size_t>(prev);   // leaves h along that end: dart 2 f + end
            }
        }
    }
    for (std::size_t v = 0; v < nv; ++v) {
        if (V[v] == 0)
            continue;
        ++r.components;
        if (V[v] - E[v] + F[v] != 2)
            ++r.eulerDefects;
    }
    return r;
}

// ---- K6 and N5.3a.

struct SeparationResult {
    long violations = 0;           // a vertex closer than 1/4 - 2^-48 to a drawing not ending at it
    long tested = 0;               // (vertex, primitive) pairs decided exactly
    double least = 1e300;          // the least distance found up to 1/2, in eps (approximately)
    long endDefects = 0;           // an end vertex farther than rho from its joint
    double largestEnd = 0.0;       // the largest |v - joint| of an end, in eps (approximately)
    std::string example;
};

// The distance from W to the primitive A compared with r (squared r2, all in absolute units):
// returns the sign of dist - r, and, if approxDist is given, an approximation of dist there.
inline int distanceSign(const OPrim& A, const OP& W, const QS& r, const QS& r2, long double* approxDist)
{
    long double scratch = 0.0L;
    const bool want = approxDist != nullptr;
    if (!want)
        approxDist = &scratch;
    auto segment = [&](const OP& P, const OP& Q) {
        const QS Dx = Q.x - P.x, Dy = Q.y - P.y;
        const QS Wx = W.x - P.x, Wy = W.y - P.y;
        const QS t = Wx * Dx + Wy * Dy, len2 = Dx * Dx + Dy * Dy;
        if (sg(t) <= 0) {
            const QS d2 = Wx * Wx + Wy * Wy;
            if (want)
                *approxDist = std::sqrt(std::max(0.0L, approxSure(d2)));
            return sg(d2 - r2);
        }
        if (sg(t - len2) >= 0) {
            const QS d2 = sq(W.x - Q.x) + sq(W.y - Q.y);
            if (want)
                *approxDist = std::sqrt(std::max(0.0L, approxSure(d2)));
            return sg(d2 - r2);
        }
        const QS cr = Dx * Wy - Dy * Wx;
        if (want) {
            const long double L = approxSure(len2);
            *approxDist = L > 0.0L ? std::fabs(approxSure(cr)) / std::sqrt(L) : 0.0L;
        }
        return sg(cr * cr - r2 * len2);
    };
    if (A.kind == 0 || !A.piece->c.circle)
        return segment(A.p, A.q);
    const OPiece& P = *A.piece;
    const QS cx = qr(P.c.Cx), cy = qr(P.c.Cy);
    const QS ux = W.x - cx, uy = W.y - cy;
    const QS d2 = ux * ux + uy * uy;
    const QS R = xo::qsRoot(P.c.r2);
    if (sg(d2) == 0) {
        *approxDist = std::sqrt(xo::approx(P.c.r2));
        return sg(R - r);
    }
    const QS rho = xo::qsRoot(d2.c.empty() ? ri(0) : d2.c[0]);   // d2 is rational (W and c are)
    // N = c + R u / rho: on the part iff on its half and in its x range (multiplied by rho > 0).
    const bool halfOk = P.half * sg(uy) >= 0;
    const QS Nx_rho = cx * rho + R * ux;
    const bool pFirst = sg(A.p.x - A.q.x) <= 0;
    const QS& xlo = pFirst ? A.p.x : A.q.x;
    const QS& xhi = pFirst ? A.q.x : A.p.x;
    if (halfOk && sg(Nx_rho - xlo * rho) >= 0 && sg(xhi * rho - Nx_rho) >= 0) {
        if (want) {
            const QS diff = d2 - qr(P.c.r2);
            const long double den = std::sqrt(xo::approx(d2)) + std::sqrt(xo::approx(P.c.r2));
            *approxDist = std::fabs(approxSure(diff)) / den;
        }
        // |rho - R| - r: compare (rho - R)^2 with r^2.
        return sg(sq(rho - R) - r2);
    }
    long double d1 = 0.0L, d2a = 0.0L;
    const int s1 = segment(A.p, A.p);
    d1 = *approxDist;
    const int s2 = segment(A.q, A.q);
    d2a = *approxDist;
    *approxDist = std::min(d1, d2a);
    return std::min(s1, s2);
}

// K6 over every live drawing and every vertex in its certain box grown by 1/4 eps, and N5.3a.
inline SeparationResult separation(const Workspace& ws, const ODrawings& d)
{
    SeparationResult res;
    const double eps = d.eps;
    const Rat rr = (ri(1) / ri(4) - pow2r(-48)) * ro(eps);
    const QS r = qr(rr), r2 = qr(rr * rr);
    const Rat rhoR = ri(11) / ri(16) * ro(eps);
    const QS rho2 = qr(rhoR * rhoR);
    const Rat halfR = ro(0.5 * eps);
    const QS half = qr(halfR), half2 = qr(halfR * halfR);
    const std::size_t nv = ws.arr.vertex.size();
    std::vector<std::pair<double, std::int32_t>> byX(nv);
    for (std::size_t v = 0; v < nv; ++v)
        byX[v] = {ws.arr.vertex[v].p.x, static_cast<std::int32_t>(v)};
    std::sort(byX.begin(), byX.end());
    const long double g = 0.25L * eps * (1.0L + 0x1p-20L);
    for (const OPrim& A : d.prim) {
        const Edge& E = ws.arr.edge[static_cast<std::size_t>(A.edge)];
        if (A.kind == 0) {
            // N5.3a: the end vertex within rho of its joint.
            const QS dd = sq(A.q.x - A.p.x) + sq(A.q.y - A.p.y);
            if (sg(dd - rho2) > 0)
                ++res.endDefects;
            // The largest, measured where it can be the largest so far (approxQS's bound decides).
            long double v = 0.0L, e = 0.0L;
            xo::approxQS(dd, v, e);
            const long double now = static_cast<long double>(res.largestEnd) * eps;
            if (!(std::isfinite(v) && std::isfinite(e) && v + e < now * now)) {
                const double de = static_cast<double>(std::sqrt(std::max(0.0L, approxSure(dd))) / eps);
                res.largestEnd = std::max(res.largestEnd, de);
            }
        }
        const long double x0 = A.box.x0 - g, x1 = A.box.x1 + g, y0 = A.box.y0 - g, y1 = A.box.y1 + g;
        auto it = std::lower_bound(byX.begin(), byX.end(), std::make_pair(static_cast<double>(x0) - eps, INT32_MIN));
        for (; it != byX.end() && static_cast<long double>(it->first) <= x1; ++it) {
            const std::int32_t w = it->second;
            if (w == E.v0 || w == E.v1)
                continue;
            const Point wp = ws.arr.vertex[static_cast<std::size_t>(w)].p;
            if (static_cast<long double>(wp.x) < x0 || static_cast<long double>(wp.y) < y0 || static_cast<long double>(wp.y) > y1)
                continue;
            ++res.tested;
            // Farther than eps / 2 (exact): not within 1/4 - 2^-48, and not measured (the least
            // distance is reported up to eps / 2).
            if (distanceSign(A, op(wp), half, half2, nullptr) > 0) {
                res.least = std::min(res.least, 0.5);
                continue;
            }
            long double ad = 0.0L;
            const int s = distanceSign(A, op(wp), r, r2, &ad);
            res.least = std::min(res.least, static_cast<double>(ad / eps));
            if (s < 0) {
                ++res.violations;
                if (res.example.empty())
                    res.example = "vertex " + std::to_string(w) + " and edge " + std::to_string(A.edge);
            }
        }
    }
    return res;
}

// ---- K9 (Theorems 8 and 9): labels at sample points.
//
// The winding number of a weighted 1-cycle of monotone primitives about q is the signed number of
// its crossings with the downward vertical ray from q, the ray taken just right of q (Theorem
// 4): a primitive that is not vertical counts when its closed-open x range [x0, x1) holds
// q.x and it passes below q at q.x, with +1 if it is run in increasing x. The drawings' cycle is
// the live edges weighted by dw (spoke [v0, b] from v0, the part from b to a, the spoke [a, v1]
// towards v1); the input's is every piece of an input segment weighted by the directions of its
// owners that are neither Open nor Strut (the pieces are the segments, cut at owner-interval ends
// and x-extremes, C2 of noding.h, checked by gate G2). Every decision is exact; a sample point on
// a drawing, or within `far` of an input segment (33/16 eps before the moves, 4 eps after them),
// is not used.

// The crossing of the ray from q with A run from p to q of A (reversed: from q to p): +1, -1 or
// 0; *on set if q lies on A.
inline int rayCross(const OPrim& A, bool reversed, const OP& Q, Iv Qx, Iv Qy, bool* on)
{
    // Certainly outside the x range, or certainly above Q: no crossing, Q not on A.
    long double x0, x1;
    xRangeOf(A, x0, x1);
    if (Qx.hi < x0 || Qx.lo > x1)
        return 0;
    const long double ylo = std::min(A.py.lo, A.qy.lo);
    const bool arc = A.kind == 1 && A.piece->c.circle;
    if (!arc && Qy.hi < ylo)
        return 0;
    const int dx = sg(A.q.x - A.p.x);
    if (dx == 0) {
        // Vertical: never crosses; Q on it?
        if (sg(Q.x - A.p.x) == 0 && sg(Q.y - A.p.y) * sg(Q.y - A.q.y) <= 0)
            *on = true;
        return 0;
    }
    const OP& L = dx > 0 ? A.p : A.q;     // the left end
    const OP& R = dx > 0 ? A.q : A.p;
    const int inL = sg(Q.x - L.x), inR = sg(R.x - Q.x);
    if (inL < 0 || inR < 0)
        return 0;
    int below;                             // the primitive at Q.x below Q: 1, on it: 0, above: -1
    if (!arc) {
        below = orientQ(L, R, Q);
    } else {
        const OPiece& P = *A.piece;
        const QS cx = qr(P.c.Cx);
        const QS D = qr(P.c.r2) - sq(Q.x - cx);
        const QS root = xo::qsRoot(D.c.empty() ? ri(0) : D.c[0]);   // D is rational: Q.x a double
        below = sg(Q.y - qr(P.c.Cy) - (P.half > 0 ? root : -root));
    }
    if (below == 0) {
        *on = true;
        return 0;
    }
    if (below < 0 || inR == 0)
        return 0;                          // above Q, or Q.x at the right end (closed-open)
    return reversed ? -dx : dx;
}

struct LabelResult {
    long samples = 0;          // points drawn
    long used = 0;             // on no drawing and farther than `far` from every input segment
    long wrong = 0;            // a channel whose label is not the input's winding number
    std::string example;
};

// far = farNum / farDen eps: the distance from the input beyond which a sample point is used
// (33/16 for Theorem 8, before the moves; 4 for K9 after them, Theorem 9).
//
// The sample points: with band = false, uniform in the box of the vertices grown by 8 eps; with
// band = true, near the input, where a wrong move or a wrong sub-edge would change a label: a
// point of a random input segment (uniform in its parameter, computed in doubles) moved by a
// distance uniform in [far, far + 2 eps] in a uniform direction (the exact test below decides
// whether it is farther than far from every input segment). A uniform point is that close to the
// input with a probability of about the input's length times 4 eps over the box's area (2e-7 for
// a pocket of 12 by 6 units at eps 2^-24), so only the band tests the labels the moves can change.
inline LabelResult labels(const Workspace& ws, const ODrawings& d, int count, std::uint64_t seed, long farNum = 33, long farDen = 16,
                          bool band = false)
{
    LabelResult res;
    const double eps = d.eps;
    if (!d.built || ws.arr.vertex.empty() || count <= 0)
        return res;
    // The input pieces (every piece with an owner that is an input segment), as primitives.
    std::vector<OPiece> ip(ws.xpiece.size());
    std::vector<OPrim> inPrim;
    std::vector<std::int32_t> inPiece;
    for (std::size_t p = 0; p < ws.xpiece.size(); ++p) {
        const XPieceRec& X = ws.xpiece[p];
        bool input = false;
        for (std::int32_t k = 0; k < X.owners; ++k)
            if (ws.xowner[static_cast<std::size_t>(X.firstOwner + k)].seg < ws.xinputSegs)
                input = true;
        if (!input)
            continue;
        if (!makeOPiece(X, eps, ip[p])) {
            res.example = "an input piece the oracle cannot read";
            ++res.wrong;
            return res;
        }
        if (ip[p].c.circle) {
            boundOf(qr(ip[p].c.Cx), ip[p].cx.lo, ip[p].cx.hi);
            boundOf(qr(ip[p].c.Cy), ip[p].cy.lo, ip[p].cy.hi);
            boundOf(xo::qsRoot(ip[p].c.r2), ip[p].R.lo, ip[p].R.hi);
        }
        OPrim m;
        m.kind = 1;
        m.p = ip[p].s;
        m.q = ip[p].e;
        m.piece = &ip[p];
        m.box = joinBoxes(boxOfPoint(m.p), boxOfPoint(m.q));
        if (ip[p].c.circle) {
            // Its extreme in y, if it holds it.
            const int s1 = sg(qr(ip[p].c.Cx) - m.p.x), s2 = sg(qr(ip[p].c.Cx) - m.q.x);
            if (s1 * s2 <= 0) {
                if (ip[p].half > 0)
                    m.box.y1 = std::max(m.box.y1, ip[p].cy.hi + ip[p].R.hi + (std::fabs(ip[p].cy.hi) + ip[p].R.hi) * kIvRel60);
                else
                    m.box.y0 = std::min(m.box.y0, ip[p].cy.lo - ip[p].R.hi - (std::fabs(ip[p].cy.lo) + ip[p].R.hi) * kIvRel60);
            }
        }
        setIv(m);
        inPrim.push_back(m);
        inPiece.push_back(static_cast<std::int32_t>(p));
    }
    // The box of the vertices, grown by 8 eps.
    long double bx0 = HUGE_VALL, by0 = HUGE_VALL, bx1 = -HUGE_VALL, by1 = -HUGE_VALL;
    for (const detail::Vertex& v : ws.arr.vertex) {
        bx0 = std::min<long double>(bx0, v.p.x);
        by0 = std::min<long double>(by0, v.p.y);
        bx1 = std::max<long double>(bx1, v.p.x);
        by1 = std::max<long double>(by1, v.p.y);
    }
    bx0 -= 8.0L * eps;
    by0 -= 8.0L * eps;
    bx1 += 8.0L * eps;
    by1 += 8.0L * eps;
    const Rat far = ri(farNum) / ri(farDen) * ro(eps);
    const QS farQ = qr(far), far2 = qr(far * far);
    const long double reach = (static_cast<long double>(farNum) / static_cast<long double>(farDen) + 0.05L) * eps;
    std::uint64_t st = seed * 0x9e3779b97f4a7c15ULL + 1;
    auto next = [&st]() {
        st ^= st << 13;
        st ^= st >> 7;
        st ^= st << 17;
        return static_cast<long double>(st >> 11) * 0x1p-53L;
    };
    // The input segments (local frame), for the band.
    std::vector<std::int32_t> inSegs;
    for (std::int32_t sgi = 0; sgi < ws.xinputSegs; ++sgi)
        inSegs.push_back(sgi);
    if (band && inSegs.empty())
        return res;
    const long double farL = static_cast<long double>(farNum) / static_cast<long double>(farDen);
    for (int k = 0; k < count; ++k) {
        ++res.samples;
        double qx, qy;
        if (!band) {
            qx = static_cast<double>(bx0 + (bx1 - bx0) * next());
            qy = static_cast<double>(by0 + (by1 - by0) * next());
        } else {
            const std::size_t pick = std::min(inSegs.size() - 1, static_cast<std::size_t>(next() * static_cast<long double>(inSegs.size())));
            const XSeg& S = ws.xseg[static_cast<std::size_t>(inSegs[pick])];
            const long double t = next();
            long double px, py;
            if (S.bulge == 0.0) {
                px = S.a.x + t * (static_cast<long double>(S.b.x) - S.a.x);
                py = S.a.y + t * (static_cast<long double>(S.b.y) - S.a.y);
            } else {
                // Centre m + (1 - k^2) / (4 k) * perp(b - a), perp turning left; the sweep from a
                // is 4 atan(k) (counter-clockwise for k > 0).
                const long double kb = S.bulge, dx = static_cast<long double>(S.b.x) - S.a.x, dy = static_cast<long double>(S.b.y) - S.a.y;
                const long double f = (1.0L - kb * kb) / (4.0L * kb);
                const long double cx = (static_cast<long double>(S.a.x) + S.b.x) / 2.0L - f * dy;
                const long double cy = (static_cast<long double>(S.a.y) + S.b.y) / 2.0L + f * dx;
                const long double r = std::hypot(S.a.x - cx, S.a.y - cy);
                const long double a0 = std::atan2(S.a.y - cy, S.a.x - cx) + t * 4.0L * std::atan(kb);
                px = cx + r * std::cos(a0);
                py = cy + r * std::sin(a0);
            }
            const long double dist = (farL + 2.0L * next()) * eps, ang = 6.283185307179586L * next();
            qx = static_cast<double>(px + dist * std::cos(ang));
            qy = static_cast<double>(py + dist * std::sin(ang));
        }
        const OP Q = op(Point{qx, qy});
        const Iv Qx{qx, qx}, Qy{qy, qy};
        // Farther than `far` from every input segment.
        bool near = false;
        for (const OPrim& m : inPrim) {
            if (qx < m.box.x0 - reach || qx > m.box.x1 + reach || qy < m.box.y0 - reach || qy > m.box.y1 + reach)
                continue;
            if (distanceSign(m, Q, farQ, far2, nullptr) <= 0) {
                near = true;
                break;
            }
        }
        if (near)
            continue;
        long label[2] = {0, 0}, input[2] = {0, 0};
        bool on = false;
        for (std::size_t e = 0; e < d.first.size() && !on; ++e) {
            if (d.first[e] < 0)
                continue;
            const Edge& E = ws.arr.edge[e];
            if (E.dw[0] == 0 && E.dw[1] == 0)
                continue;
            int c = 0;
            const std::int32_t f = d.first[e];
            for (std::int32_t i = 0; i < d.count[e]; ++i) {
                const OPrim& A = d.prim[static_cast<std::size_t>(f + i)];
                const bool reversed = i == d.count[e] - 1;   // the last spoke is run from a to v1
                c += rayCross(A, reversed, Q, Qx, Qy, &on);
            }
            label[0] += c * E.dw[0];
            label[1] += c * E.dw[1];
        }
        // A point on a drawing with dw 0 is still on a drawing: tested too.
        for (std::size_t e = 0; e < d.first.size() && !on; ++e) {
            if (d.first[e] < 0 || ws.arr.edge[e].dw[0] != 0 || ws.arr.edge[e].dw[1] != 0)
                continue;
            for (std::int32_t i = 0; i < d.count[e]; ++i)
                rayCross(d.prim[static_cast<std::size_t>(d.first[e] + i)], false, Q, Qx, Qy, &on);
        }
        if (on)
            continue;
        for (std::size_t i = 0; i < inPrim.size(); ++i) {
            bool onIn = false;
            const int c = rayCross(inPrim[i], false, Q, Qx, Qy, &onIn);
            if (c == 0)
                continue;
            const XPieceRec& X = ws.xpiece[static_cast<std::size_t>(inPiece[i])];
            for (std::int32_t k = 0; k < X.owners; ++k) {
                const XOwnerRef& r = ws.xowner[static_cast<std::size_t>(X.firstOwner + k)];
                const XSeg& S = ws.xseg[static_cast<std::size_t>(r.seg)];
                if (r.seg >= ws.xinputSegs || S.role == detail::Open || S.role == detail::Strut || S.channel > 1)
                    continue;
                input[S.channel] += c * r.dir;
            }
        }
        ++res.used;
        if (label[0] != input[0] || label[1] != input[1]) {
            ++res.wrong;
            if (res.example.empty()) {
                char buf[200];
                std::snprintf(buf, sizeof buf, "at (%.17g, %.17g): labels %ld %ld, input %ld %ld", qx, qy, label[0], label[1], input[0], input[1]);
                res.example = buf;
            }
        }
    }
    return res;
}

// ---- The owner of a point: the vertex of least power |X - v|^2 - j eps^2 2^-96 among those
// within rho (ties to the smaller index); -1 if none is within rho.
inline std::int32_t ownerOfPoint(const Workspace& ws, const std::vector<std::pair<double, std::int32_t>>& byX, Point X)
{
    const double eps = ws.stats.eps;
    const Rat rhoR = ri(11) / ri(16) * ro(eps);
    const Rat rho2 = rhoR * rhoR;
    const Rat q = ro(eps) * ro(eps) * pow2r(-96);
    std::int32_t best = -1;
    Rat bestP;
    auto it = std::lower_bound(byX.begin(), byX.end(), std::make_pair(X.x - eps, INT32_MIN));
    for (; it != byX.end() && it->first <= X.x + eps; ++it) {
        const detail::Vertex& v = ws.arr.vertex[static_cast<std::size_t>(it->second)];
        if (std::fabs(v.p.y - X.y) > eps)
            continue;
        const Rat dx = ro(X.x) - ro(v.p.x), dy = ro(X.y) - ro(v.p.y);
        const Rat d2 = dx * dx + dy * dy;
        if (xo::sgn(d2 - rho2) > 0)
            continue;
        const Rat pw = d2 - ri(v.j) * q;
        const int c = best < 0 ? -1 : xo::sgn(pw - bestP);
        if (c < 0 || (c == 0 && it->second < best)) {
            best = it->second;
            bestP = pw;
        }
    }
    return best;
}

} // namespace noracle
