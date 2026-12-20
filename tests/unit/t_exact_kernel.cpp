// CamClip v1. SPDX-License-Identifier: MIT
//
// Gate G1 of the noding method: the kernel of src/arr/exact.h against the independent exact
// oracle of
// planarity_oracle.h (namespace xo, a port of proto-C/xnum.h that shares no code with
// exact.cpp).
//
//   N1.1 to N1.11   every family X1 to X11: random predicates (count per family, default
//                   1,000,000; a third argument X1 .. X11 runs one family) and degenerate ones
//                   (count / 10): points on cell boundaries, tangencies, x-extremes on other
//                   curves, crossings on power bisectors, copies on the eps/8 grid,
//                   coordinates at 2^-250 and at the edge 2^250 of the domain (exactly
//                   +-2^250, the double below it, the eps/8 grid at 2^250 - 64 eps), bulges
//                   down to 2^-1074 (circles far larger than the doubles), meets of nearly
//                   parallel lines beyond DBL_MAX. Each is run
//                   with stage 0 alone, stage 1 alone, the exact stage alone and all stages;
//                   every answer a stage gives must be the oracle's.
//   N1.12           per family, the wrong answers of the filters (bound 0) and the share each
//                   stage decided.
//   N1.13           per family, the longest integer of the exact stage, against the bound
//                   1,378 bits per degree times the largest degree of the
//                   family's formulas, and that degree against the degree written below.
//   N1.14           X2: every rounding is the nearest double (ties to even), or +0.0 below
//                   eps 2^-600, from the oracle's exact value.
//   N1.15           X10: the oracle's answer against exact samples of the primitive.
//   N1.16           X2 commutes with scaling by 2^k: the rounding of a
//                   point scaled exactly inside the domain is the rounding scaled (where both
//                   roundings are finite).
//   N1.17           regressions with known answers: X2 of meets beyond DBL_MAX (IEEE: +-inf
//                   from DBL_MAX + 2^970 on, the tie included), just below it (+-DBL_MAX) and
//                   inside; a non-finite input returns (it looped); a Segment of length 0 is
//                   the point a for xSegmentDistanceCompare and has no interior.
//   N1.18           the filters of the speed pass h3: predicates
//                   that only the exact stage decided before it, answered as the oracle does
//                   by every stage and without the exact stage by the run with all stages.
//   N1.19           the meets of the speed pass h3: a line and an
//                   arc through one stored point, a line and a disc at its end, an arc and a small
//                   disc, against the oracle stage by stage, and the share of calls left to stage 1
//                   or the exact stage.
//   N1.21           the identities of X7: an extreme of the piece's
//                   circle against points of that circle (y = cy, units in the last place off
//                   it, meets of small discs next to an extreme) and the meets of a curve with
//                   the bisector of v and u against those with that of u and v (indices {0, 1}
//                   and {0, 0}), against the oracle stage by stage and with the identities off.
//   N1.20           the exact signs of core/exactsign.h against the
//                   oracle's rationals: chordAtMostHalfEps on chords at eps / 2 within a few units,
//                   with differences and eps from 2^-1074 to 2^250 (squares that underflow or are
//                   subnormal, a component far below the other) and in frames up to 2^250 away,
//                   the reported cases among them; productSumSign on sums of up to 8 products of
//                   doubles of any exponent that cancel to a few units of the smallest.
//
// The oracle's formulas differ from the kernel's: centres and radii as rationals with
// division, two circles met from c1 + a d +- h perp(d), a line and a circle along the line,
// membership of N(S, R) as a union of discs, slab and annulus.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <functional>
#include <limits>
#include <random>
#include <string>
#include <vector>

#include "arr/exact.h"
#include "core/exactsign.h"
#include "check.h"
#include "planarity_oracle.h"

namespace {

using camclip::Point;
using namespace camclip::detail;
using xo::QS;
using xo::Rat;

// ---- Random numbers.

std::mt19937_64 g_rng;

double uni() { return std::uniform_real_distribution<double>(-1.0, 1.0)(g_rng); }
double uni01() { return std::uniform_real_distribution<double>(0.0, 1.0)(g_rng); }
int irand(int lo, int hi) { return std::uniform_int_distribution<int>(lo, hi)(g_rng); }
bool coin(double p) { return uni01() < p; }

Point pt(double x, double y) { return Point{x, y}; }

// ---- Oracle numbers and points.

Rat ro(double x) { return xo::ratOf(x); }
Rat ri(long long v) { return xo::ratOf(static_cast<std::int64_t>(v)); }
QS qr(const Rat& r) { return xo::qs(r); }
QS qd(double x) { return xo::qs(x); }

struct OP {
    QS x, y;
};

OP op(Point p) { return OP{qd(p.x), qd(p.y)}; }
OP opR(const Rat& x, const Rat& y) { return OP{qr(x), qr(y)}; }
int sg(const QS& a) { return xo::sign(a); }
int sg(const Rat& a) { return xo::sgn(a); }
QS sq(const QS& a) { return a * a; }

Rat lenR(XLen l, double eps) { return ri(l.num) * ro(std::ldexp(1.0, l.shift)) * ro(eps); }

// ---- Oracle curves: a line through P with direction T, or a circle (C, r2).

struct OC {
    XCurve::Kind kind = XCurve::Kind::Segment;
    bool circle = false;
    Rat Px, Py, Tx, Ty;            // line
    Rat Cx, Cy, r2;                // circle
    Rat vx, vy, ux, uy, wv, wu;    // bisector: the two vertices and their weights
};

OC ocMake(const XCurve& c)
{
    OC o;
    o.kind = c.kind;
    const Rat ax = ro(c.a.x), ay = ro(c.a.y);
    if (c.kind == XCurve::Kind::Segment) {
        const Rat bx = ro(c.b.x), by = ro(c.b.y);
        const Rat dx = bx - ax, dy = by - ay;
        if (c.bulge == 0.0) {
            o.Px = ax;
            o.Py = ay;
            o.Tx = dx;
            o.Ty = dy;
            return o;
        }
        // The centre m + k perp(b - a), k = (1 - b^2) / (4 b); r^2 = |b - a|^2 (1 + b^2)^2 / (16 b^2).
        const Rat b = ro(c.bulge);
        const Rat one = ri(1);
        const Rat k = (one - b * b) / (ri(4) * b);
        const Rat half = ro(0.5);
        o.circle = true;
        o.Cx = (ax + bx) * half - k * dy;
        o.Cy = (ay + by) * half + k * dx;
        const Rat opb = one + b * b;
        o.r2 = (dx * dx + dy * dy) * opb * opb / (ri(16) * b * b);
        xo::reduce(o.Cx);
        xo::reduce(o.Cy);
        xo::reduce(o.r2);
        return o;
    }
    if (c.kind == XCurve::Kind::Disc) {
        const Rat r = lenR(c.r, c.eps);
        o.circle = true;
        o.Cx = ax;
        o.Cy = ay;
        o.r2 = r * r;
        return o;
    }
    // Bisector of v = a (weight ja q) and u = b (jb q), q = eps^2 2^-96: the points X with
    // |X - v|^2 - wv = |X - u|^2 - wu, through m + s (u - v), s = (wv - wu) / (2 |u - v|^2),
    // directed along (u - v) turned clockwise.
    const Rat bx = ro(c.b.x), by = ro(c.b.y);
    const Rat q = ro(c.eps) * ro(c.eps) * ro(std::ldexp(1.0, -96));
    o.vx = ax;
    o.vy = ay;
    o.ux = bx;
    o.uy = by;
    o.wv = ri(c.ja) * q;
    o.wu = ri(c.jb) * q;
    const Rat dx = bx - ax, dy = by - ay;
    const Rat s = (o.wv - o.wu) / (ri(2) * (dx * dx + dy * dy));
    o.Px = (ax + bx) * ro(0.5) + s * dx;
    o.Py = (ay + by) * ro(0.5) + s * dy;
    o.Tx = dy;
    o.Ty = ri(0) - dx;
    xo::reduce(o.Px);
    xo::reduce(o.Py);
    return o;
}

// The oracle's curves and meets of one case, kept for the case (the generators and the checks
// ask for the same ones many times).
bool sameCurve(const XCurve& a, const XCurve& b)
{
    return a.kind == b.kind && a.a.x == b.a.x && a.a.y == b.a.y && a.b.x == b.b.x && a.b.y == b.b.y &&
           a.bulge == b.bulge && a.eps == b.eps && a.ja == b.ja && a.jb == b.jb && a.r.num == b.r.num &&
           a.r.shift == b.r.shift;
}

struct MeetMemo {
    XCurve c1, c2;
    int n = 0;
    std::vector<OP> pts;
};

std::vector<std::pair<XCurve, OC>> g_ocMemo;
std::vector<MeetMemo> g_meetMemo;

void clearMemo()
{
    g_ocMemo.clear();
    g_meetMemo.clear();
}

OC oc(const XCurve& c)
{
    for (const auto& m : g_ocMemo)
        if (sameCurve(m.first, c))
            return m.second;
    g_ocMemo.emplace_back(c, ocMake(c));
    return g_ocMemo.back().second;
}

// The sign of the curve's condition at X (the meaning of xConditionSign).
int oSign(const OC& c, const OP& X)
{
    if (c.kind == XCurve::Kind::Bisector) {
        const QS a = sq(X.x - qr(c.vx)) + sq(X.y - qr(c.vy)) - qr(c.wv);
        const QS b = sq(X.x - qr(c.ux)) + sq(X.y - qr(c.uy)) - qr(c.wu);
        return sg(a - b);
    }
    if (c.circle)
        return sg(sq(X.x - qr(c.Cx)) + sq(X.y - qr(c.Cy)) - qr(c.r2));
    return sg(qr(c.Tx) * (X.y - qr(c.Py)) - qr(c.Ty) * (X.x - qr(c.Px)));
}

// The common points of two curves: -1 for one curve, else their number, in the order of
// XPoint::Meet.
int oMeet(const OC& a, const OC& b, std::vector<OP>& pts)
{
    pts.clear();
    if (!a.circle && !b.circle) {
        const Rat cr = a.Tx * b.Ty - a.Ty * b.Tx;
        if (sg(cr) == 0) {
            const Rat w = (b.Px - a.Px) * a.Ty - (b.Py - a.Py) * a.Tx;
            return sg(w) == 0 ? -1 : 0;
        }
        const Rat t = ((b.Px - a.Px) * b.Ty - (b.Py - a.Py) * b.Tx) / cr;
        pts.push_back(opR(a.Px + t * a.Tx, a.Py + t * a.Ty));
        return 1;
    }
    if (!a.circle || !b.circle) {
        const OC& L = a.circle ? b : a;
        const OC& C = a.circle ? a : b;
        const Rat ex = L.Px - C.Cx, ey = L.Py - C.Cy;
        const Rat al = L.Tx * L.Tx + L.Ty * L.Ty;
        const Rat be = L.Tx * ex + L.Ty * ey;
        const Rat ga = ex * ex + ey * ey - C.r2;
        Rat disc = be * be - al * ga;
        xo::reduce(disc);
        const int sd = sg(disc);
        if (sd < 0)
            return 0;
        const Rat ia = xo::inv(al);
        if (sd == 0) {
            const Rat t = (ri(0) - be) * ia;
            pts.push_back(opR(L.Px + t * L.Tx, L.Py + t * L.Ty));
            return 1;
        }
        const QS rt = xo::qsRoot(disc);
        for (int k = 0; k < 2; ++k) {
            const QS t = (qr(ri(0) - be) + (k == 0 ? -rt : rt)) * ia;
            pts.push_back(OP{qr(L.Px) + t * L.Tx, qr(L.Py) + t * L.Ty});
        }
        return 2;
    }
    const Rat dx = b.Cx - a.Cx, dy = b.Cy - a.Cy;
    const Rat L = dx * dx + dy * dy;
    if (sg(L) == 0)
        return sg(a.r2 - b.r2) == 0 ? -1 : 0;
    const Rat al = (a.r2 - b.r2 + L) / (ri(2) * L);
    Rat h2 = a.r2 / L - al * al;
    xo::reduce(h2);
    const int sh = sg(h2);
    if (sh < 0)
        return 0;
    const Rat x0 = a.Cx + al * dx, y0 = a.Cy + al * dy;
    if (sh == 0) {
        pts.push_back(opR(x0, y0));
        return 1;
    }
    const QS h = xo::qsRoot(h2);
    // perp(d) = (-dy, dx); the first along the radical axis directed by (dy, -dx) is the one at
    // +h perp(d).
    pts.push_back(OP{qr(x0) - h * dy, qr(y0) + h * dx});
    pts.push_back(OP{qr(x0) + h * dy, qr(y0) - h * dx});
    return 2;
}

int oMeetX(const XCurve& c1, const XCurve& c2, std::vector<OP>& pts)
{
    for (const MeetMemo& m : g_meetMemo)
        if (sameCurve(m.c1, c1) && sameCurve(m.c2, c2)) {
            pts = m.pts;
            return m.n;
        }
    MeetMemo m;
    m.c1 = c1;
    m.c2 = c2;
    m.n = oMeet(oc(c1), oc(c2), m.pts);
    pts = m.pts;
    g_meetMemo.push_back(m);
    return m.n;
}

// The oracle's value of a kernel point; false if it does not exist.
bool oPoint(const XPoint& X, OP& out)
{
    switch (X.kind) {
    case XPoint::Kind::Double:
        out = op(X.p);
        return true;
    case XPoint::Kind::Meet: {
        std::vector<OP> pts;
        const int n = oMeetX(X.c1, X.c2, pts);
        if (n <= X.index || X.index < 0)
            return false;
        out = pts[static_cast<std::size_t>(X.index)];
        return true;
    }
    case XPoint::Kind::Extreme: {
        const OC c = oc(X.c1);
        if (!c.circle)
            return false;
        const QS r = xo::qsRoot(c.r2);
        out = OP{X.index < 0 ? qr(c.Cx) - r : qr(c.Cx) + r, qr(c.Cy)};
        return true;
    }
    case XPoint::Kind::Foot: {
        const OC c = oc(X.c1);
        if (c.circle) {
            const Rat wx = ro(X.p.x) - c.Cx, wy = ro(X.p.y) - c.Cy;
            const Rat L = wx * wx + wy * wy;
            if (sg(L) == 0)
                return false;
            Rat rad = c.r2 / L;
            xo::reduce(rad);
            const QS f = xo::qsRoot(rad);
            const QS s = X.index < 0 ? -f : f;
            out = OP{qr(c.Cx) + s * wx, qr(c.Cy) + s * wy};
            return true;
        }
        const Rat t = ((ro(X.p.x) - c.Px) * c.Tx + (ro(X.p.y) - c.Py) * c.Ty) / (c.Tx * c.Tx + c.Ty * c.Ty);
        out = opR(c.Px + t * c.Tx, c.Py + t * c.Ty);
        return true;
    }
    }
    return false;
}

// ---- The oracle on pieces.

int pieceAxisO(const XPiece& P) { return (!P.curve.circle() && P.curve.a.x == P.curve.b.x) ? 1 : 0; }
const QS& keyOf(const OP& X, int axis) { return axis == 0 ? X.x : X.y; }

bool oOnPiece(const XPiece& P, const OP& X)
{
    const OC c = oc(P.curve);
    if (c.circle && P.half != 0 && sg(X.y - qr(c.Cy)) * P.half < 0)
        return false;
    OP s, e;
    oPoint(P.s, s);
    oPoint(P.e, e);
    const int ax = pieceAxisO(P);
    return sg(keyOf(X, ax) - keyOf(s, ax)) * sg(keyOf(X, ax) - keyOf(e, ax)) <= 0;
}

int oPosition(const XPiece& P, const OP& A, const OP& B)
{
    OP s, e;
    oPoint(P.s, s);
    oPoint(P.e, e);
    const int ax = pieceAxisO(P);
    const int dir = sg(keyOf(e, ax) - keyOf(s, ax));
    const int c = sg(keyOf(A, ax) - keyOf(B, ax));
    return dir < 0 ? -c : c;
}

// ---- Scenes: the scale of a case and how its coordinates are drawn.

struct Scene {
    double unit = 1.0;    // size of the work
    double eps = 0.0;
    int mode = 0;         // 0 reals in [-unit, unit]; 1 the eps/8 grid; 2 any magnitude
    double edge = 0.0;    // an edge scene (unit 2^250): 2^250 - 64 eps, a base of the grid
};

const double kTop = 0x1p250;   // the largest coordinate of the domain

double inDomain(double x) { return std::max(-kTop, std::min(kTop, x)); }

// A point made from approximations (of the centre of a circle far larger than the doubles, of a
// point on it) can leave the domain or the doubles: such a case is not one of the kernel's.
bool inDomain(Point p) { return std::fabs(p.x) <= kTop && std::fabs(p.y) <= kTop; }

// A coordinate at the edge of the domain: +-2^250, the double below it, or the eps/8 grid
// below 2^250.
double edgeValue(const Scene& s)
{
    double v = kTop;
    switch (irand(0, 3)) {
    case 0:
        break;
    case 1:
        v = std::nextafter(kTop, 0.0);
        break;
    case 2:
        v = kTop - s.eps * 0.125 * irand(0, 600);
        break;
    default:
        v = s.edge + s.eps * 0.125 * irand(-40, 40);
        break;
    }
    return coin(0.5) ? v : -v;
}

const int kScales[11] = {-250, -200, -150, -100, -50, 0, 50, 100, 150, 200, 249};

Scene sceneOf(bool degenerate)
{
    Scene s;
    if (coin(0.08)) {
        // The edge of the domain: coordinates up to 2^250 exactly, eps = 2^(250 - j). The grid
        // base 2^250 - 64 eps and its eps/8 steps are doubles (eps/8 >= 2^207, the unit in the
        // last place there is 2^197).
        s.unit = kTop;
        s.eps = std::ldexp(1.0, 250 - irand(8, 40));
        s.edge = kTop - 64.0 * s.eps;
    } else {
        const int k = coin(0.6) ? 0 : kScales[irand(0, 10)];
        s.unit = std::ldexp(1.0, k);
        if (coin(0.85))
            s.eps = std::ldexp(s.unit, -irand(1, 8));
        else
            s.eps = s.unit * (0.01 + 0.4 * uni01());
        if (k == 249)
            s.eps = std::ldexp(s.unit, -irand(2, 8));
    }
    const double r = uni01();
    s.mode = degenerate ? 1 : (r < 0.55 ? 0 : (r < 0.9 ? 1 : 2));
    return s;
}

double coordOf(const Scene& s)
{
    if (s.mode == 0) {
        if (s.edge == 0.0)
            return s.unit * 0.5 * uni();
        return coin(0.4) ? edgeValue(s) : s.unit * uni();
    }
    if (s.mode == 1) {
        const double base = s.edge == 0.0 ? 0.0 : (coin(0.4) ? s.edge : (coin(0.5) ? -s.edge : 0.0));
        return base + s.eps * 0.125 * irand(-40, 40);
    }
    if (coin(0.03))
        return coin(0.5) ? kTop : -kTop;
    const double m = std::ldexp(1.0 + 0.5 * uni01(), irand(-250, 249));
    return coin(0.1) ? 0.0 : (coin(0.5) ? m : -m);
}

Point pointOf(const Scene& s) { return pt(coordOf(s), coordOf(s)); }

Point nearOf(const Scene& s, Point b, double r)
{
    if (s.mode == 1)
        return pt(inDomain(b.x + s.eps * 0.125 * irand(-12, 12)), inDomain(b.y + s.eps * 0.125 * irand(-12, 12)));
    return pt(inDomain(b.x + r * uni()), inDomain(b.y + r * uni()));
}

const XLen kLens[] = {{11, -4}, {1, -1}, {3, -1}, {1, 2}, {1, 0}, {5, -3}, {1, -4}, {13, -4}};

XLen lenOf() { return kLens[irand(0, 7)]; }

double bulgeOf()
{
    const double r = uni01();
    if (r < 0.04) {
        // Tiny bulges: circles far larger than the doubles (their extremes and meets lie
        // beyond DBL_MAX).
        const int e[] = {-1074, -1060, -1000, -700, -400, -200, -100, -60};
        const int k = e[irand(0, 7)];
        const double b = k <= -1060 ? std::ldexp(static_cast<double>(irand(1, 7)), k) : std::ldexp(1.0 + uni01(), k);
        return coin(0.5) ? b : -b;
    }
    if (r < 0.2)
        return coin(0.5) ? 1.0 : -1.0;
    if (r < 0.35) {
        const double v[] = {0.5, 0.25, 0.75, 0.125, 0x1p-20, 0.375};
        return (coin(0.5) ? 1.0 : -1.0) * v[irand(0, 5)];
    }
    double b = uni();
    if (b == 0.0)
        b = 0.5;
    return b;
}

XCurve segmentOf(const Scene& s, double arcShare = 0.5)
{
    for (;;) {
        const Point a = pointOf(s), b = pointOf(s);
        if (a.x == b.x && a.y == b.y)
            continue;
        if (s.mode == 2 && coin(0.5)) {
            // A segment whose ends differ by a few orders only, somewhere in the domain.
            const Point c = nearOf(s, a, std::max(std::fabs(a.x), std::fabs(a.y)) * 0.5 + 1e-300);
            if (c.x == a.x && c.y == a.y)
                continue;
            return XCurve::segment(a, c, coin(arcShare) ? bulgeOf() : 0.0);
        }
        return XCurve::segment(a, b, coin(arcShare) ? bulgeOf() : 0.0);
    }
}

XCurve discOf(const Scene& s) { return XCurve::disc(pointOf(s), lenOf(), s.eps); }

std::int64_t weightOf()
{
    if (coin(0.5))
        return 0;
    if (coin(0.8))
        return irand(0, 30);
    return static_cast<std::int64_t>(uni01() * 0x1p40);
}

XCurve bisectorOf(const Scene& s)
{
    for (;;) {
        const Point v = pointOf(s);
        const Point u = coin(0.7) ? nearOf(s, v, s.eps) : pointOf(s);
        if (v.x == u.x && v.y == u.y)
            continue;
        return XCurve::bisector(v, weightOf(), u, weightOf(), s.eps);
    }
}

XCurve curveOf(const Scene& s)
{
    const double r = uni01();
    if (r < 0.55)
        return segmentOf(s);
    if (r < 0.8)
        return discOf(s);
    return bisectorOf(s);
}

// A point of any kind; with `near` close to a given point.
XPoint xpointOf(const Scene& s)
{
    const double r = uni01();
    if (r < 0.25)
        return XPoint::at(pointOf(s));
    if (r < 0.65) {
        for (int tries = 0; tries < 12; ++tries) {
            const XCurve c1 = curveOf(s), c2 = curveOf(s);
            std::vector<OP> pts;
            const int n = oMeetX(c1, c2, pts);
            if (n > 0)
                return XPoint::meet(c1, c2, irand(0, n - 1));
        }
        return XPoint::at(pointOf(s));
    }
    if (r < 0.8) {
        XCurve c = segmentOf(s, 1.0);
        if (!c.circle())
            c = discOf(s);
        return XPoint::extreme(c, coin(0.5) ? -1 : 1);
    }
    for (;;) {
        const XCurve c = coin(0.7) ? segmentOf(s) : discOf(s);
        const Point p = pointOf(s);
        const OC o = oc(c);
        if (o.circle && sg(ro(p.x) - o.Cx) == 0 && sg(ro(p.y) - o.Cy) == 0)
            continue;
        return XPoint::foot(c, p, coin(0.5) ? -1 : 1);
    }
}

// ---- Pieces: monotone parts of a segment's curve.

bool pieceOf(const Scene& s, XPiece& P)
{
    const XCurve c = segmentOf(s);
    P.curve = c;
    const OC o = oc(c);
    if (!o.circle) {
        P.half = 0;
        P.s = XPoint::at(c.a);
        P.e = XPoint::at(c.b);
        if (coin(0.3)) {
            // An end replaced by a crossing with another line.
            const XCurve l = segmentOf(s, 0.0);
            std::vector<OP> pts;
            if (oMeetX(c, l, pts) == 1)
                (coin(0.5) ? P.s : P.e) = XPoint::meet(c, l, 0);
        }
        if (coin(0.5))
            std::swap(P.s, P.e);
        return true;
    }
    P.half = static_cast<std::int8_t>(coin(0.5) ? 1 : -1);
    P.s = XPoint::extreme(c, -1);
    P.e = XPoint::extreme(c, 1);
    // Ends replaced by points of the curve on that half: crossings, feet, the segment's ends.
    for (int end = 0; end < 2; ++end) {
        if (!coin(0.6))
            continue;
        XPoint cand;
        const double r = uni01();
        if (r < 0.4) {
            cand = XPoint::at(end == 0 ? c.a : c.b);
        } else if (r < 0.8) {
            const XCurve l = curveOf(s);
            std::vector<OP> pts;
            const int n = oMeetX(c, l, pts);
            if (n <= 0)
                continue;
            cand = XPoint::meet(c, l, irand(0, n - 1));
        } else {
            const Point p = pointOf(s);
            if (sg(ro(p.x) - o.Cx) == 0 && sg(ro(p.y) - o.Cy) == 0)
                continue;
            cand = XPoint::foot(c, p, coin(0.5) ? 1 : -1);
        }
        OP X;
        if (!oPoint(cand, X) || sg(X.y - qr(o.Cy)) * P.half < 0)
            continue;
        (end == 0 ? P.s : P.e) = cand;
    }
    if (coin(0.5))
        std::swap(P.s, P.e);
    return true;
}

// A point on the piece's curve (not necessarily on the piece).
XPoint pointOnCurve(const Scene& s, const XPiece& P)
{
    const OC o = oc(P.curve);
    const double r = uni01();
    if (r < 0.15)
        return P.s;
    if (r < 0.3)
        return P.e;
    if (r < 0.45 && P.curve.circle())
        return XPoint::extreme(P.curve, coin(0.5) ? -1 : 1);
    if (r < 0.65) {
        const Point p = pointOf(s);
        if (!(o.circle && sg(ro(p.x) - o.Cx) == 0 && sg(ro(p.y) - o.Cy) == 0))
            return XPoint::foot(P.curve, p, coin(0.5) ? 1 : -1);
    }
    for (int tries = 0; tries < 12; ++tries) {
        const XCurve l = curveOf(s);
        std::vector<OP> pts;
        const int n = oMeetX(P.curve, l, pts);
        if (n > 0)
            return XPoint::meet(P.curve, l, irand(0, n - 1));
    }
    return P.s;
}

// ---- Running one call stage by stage.

const char* const kFamilyName[11] = {"X1", "X2", "X3", "X4", "X5", "X6", "X7", "X8", "X9", "X10", "X11"};

struct FamilyTally {
    long long cases = 0, random = 0, degenerate = 0;
    long long decided0 = 0, decided1 = 0, wrong0 = 0, wrong1 = 0, wrongAll = 0;
};

FamilyTally g_tally[11];
long long g_undecidedExact = 0;
XFamilyStats g_allRuns[11];   // the decisions of the runs with all stages, per kernel family

template <class T, class F, class Ok>
void stages(int family, F call, Ok ok, const std::function<std::string()>& describe)
{
    static const XStage modes[4] = {XStage::Stage0, XStage::Stage1, XStage::Exact, XStage::All};
    FamilyTally& t = g_tally[family];
    ++t.cases;
    for (const XStage m : modes) {
        xKernelSetStage(m);
        XFamilyStats before[11];
        if (m == XStage::All)
            std::copy(xKernelStats(), xKernelStats() + 11, before);
        const T r = call();
        const bool und = xKernelUndecided();
        xKernelSetStage(XStage::All);
        if (m == XStage::All) {
            for (int k = 0; k < 11; ++k) {
                g_allRuns[k].stage0 += xKernelStats()[k].stage0 - before[k].stage0;
                g_allRuns[k].stage1 += xKernelStats()[k].stage1 - before[k].stage1;
                g_allRuns[k].exact += xKernelStats()[k].exact - before[k].exact;
            }
        }
        if (m == XStage::Stage0 || m == XStage::Stage1) {
            if (und)
                continue;
            const bool good = ok(r);
            if (m == XStage::Stage0) {
                ++t.decided0;
                if (!good)
                    ++t.wrong0;
            } else {
                ++t.decided1;
                if (!good)
                    ++t.wrong1;
            }
            CHECK_MSG(good, std::string(kFamilyName[family]) + (m == XStage::Stage0 ? " stage 0: " : " stage 1: ") + describe());
            continue;
        }
        if (und)
            ++g_undecidedExact;
        CHECK_MSG(!und, std::string(kFamilyName[family]) + " undecided in the exact stage: " + describe());
        const bool good = ok(r);
        if (!good)
            ++t.wrongAll;
        CHECK_MSG(good, std::string(kFamilyName[family]) + (m == XStage::Exact ? " exact stage: " : " all stages: ") + describe());
    }
}

std::string fmtPoint(Point p)
{
    char b[96];
    std::snprintf(b, sizeof b, "(%a, %a)", p.x, p.y);
    return b;
}

std::string fmtCurve(const XCurve& c)
{
    char b[256];
    if (c.kind == XCurve::Kind::Segment)
        std::snprintf(b, sizeof b, "seg[%s %s %a]", fmtPoint(c.a).c_str(), fmtPoint(c.b).c_str(), c.bulge);
    else if (c.kind == XCurve::Kind::Disc)
        std::snprintf(b, sizeof b, "disc[%s %d*2^%d eps=%a]", fmtPoint(c.a).c_str(), c.r.num, c.r.shift, c.eps);
    else
        std::snprintf(b, sizeof b, "bis[%s %lld %s %lld eps=%a]", fmtPoint(c.a).c_str(), static_cast<long long>(c.ja),
                      fmtPoint(c.b).c_str(), static_cast<long long>(c.jb), c.eps);
    return b;
}

std::string fmtX(const XPoint& X)
{
    switch (X.kind) {
    case XPoint::Kind::Double:
        return "pt" + fmtPoint(X.p);
    case XPoint::Kind::Meet:
        return "meet{" + fmtCurve(X.c1) + ", " + fmtCurve(X.c2) + ", " + std::to_string(X.index) + "}";
    case XPoint::Kind::Extreme:
        return "extreme{" + fmtCurve(X.c1) + ", " + std::to_string(X.index) + "}";
    case XPoint::Kind::Foot:
        return "foot{" + fmtCurve(X.c1) + ", " + fmtPoint(X.p) + ", " + std::to_string(X.index) + "}";
    }
    return "?";
}

std::string fmtPiece(const XPiece& P)
{
    return "piece{" + fmtCurve(P.curve) + " half " + std::to_string(P.half) + " s " + fmtX(P.s) + " e " + fmtX(P.e) + "}";
}

// ---- X2: the definition of correct rounding against the oracle's exact value.

// The rounding of xRound: +0.0 below eps 2^-600 in magnitude, else the nearest double, ties to
// even.
bool roundedRight(const QS& v, double r, double eps)
{
    // IEEE 754 at the top: a magnitude of at least DBL_MAX + 2^970 (the midpoint between
    // DBL_MAX and 2^1024; a tie goes to the even 2^1024) rounds to infinity.
    const Rat top = ro(std::numeric_limits<double>::max()) + ro(0x1p970);
    if (std::isnan(r))
        return false;
    if (std::isinf(r))
        return r > 0 ? sg(v - qr(top)) >= 0 : sg(v + qr(top)) <= 0;
    if (r == std::numeric_limits<double>::max() && sg(v - qr(top)) >= 0)
        return false;
    if (r == -std::numeric_limits<double>::max() && sg(v + qr(top)) <= 0)
        return false;
    const Rat t = ro(eps) * ro(std::ldexp(1.0, -600));
    if (sg(v - qr(t)) < 0 && sg(v + qr(t)) > 0)
        return r == 0.0 && !std::signbit(r);
    if (r == 0.0)
        return false;                                  // |v| >= eps 2^-600 is far from 0
    const double up = std::nextafter(r, HUGE_VAL), dn = std::nextafter(r, -HUGE_VAL);
    auto isEven = [](double x) {
        std::uint64_t b = 0;
        std::memcpy(&b, &x, sizeof b);
        return (b & 1u) == 0;
    };
    if (std::isfinite(up)) {
        const int sgu = sg(v - qr((ro(r) + ro(up)) * ro(0.5)));
        if (sgu > 0 || (sgu == 0 && !isEven(r)))
            return false;
    }
    if (std::isfinite(dn)) {
        const int sgd = sg(v - qr((ro(dn) + ro(r)) * ro(0.5)));
        if (sgd < 0 || (sgd == 0 && !isEven(r)))
            return false;
    }
    return true;
}

void checkRound(const XPoint& X, const OP& o, double eps)
{
    for (int axis = 0; axis < 2; ++axis) {
        const QS& v = axis == 0 ? o.x : o.y;
        stages<double>(1, [&] { return xRound(X, axis, eps); }, [&](double r) { return roundedRight(v, r, eps); },
                       [&] { return "xRound(" + fmtX(X) + ", " + std::to_string(axis) + ")"; });
        const double r = xRound(X, axis, eps);
        GUARANTEE("N1.14 X2 rounding errors", roundedRight(v, r, eps) ? 0.0 : 1.0, 0.0);
    }
}

// N1.16: the rounding commutes with scaling by 2^k wherever the scaled
// input is exact and inside the domain. Without the flush below eps 2^-600 a crossing at
// 3 2^-1075 (a tie between two subnormals at scale 1, the double 3 2^-875 at scale 2^200)
// breaks it.
bool scaleExact(double x, int k, double& out)
{
    out = std::ldexp(x, k);
    return std::isfinite(out) && std::fabs(out) <= 0x1p250 && std::ldexp(out, -k) == x;
}

bool scaleCurve(const XCurve& c, int k, XCurve& out)
{
    out = c;
    return scaleExact(c.a.x, k, out.a.x) && scaleExact(c.a.y, k, out.a.y) && scaleExact(c.b.x, k, out.b.x) &&
           scaleExact(c.b.y, k, out.b.y) && (c.kind == XCurve::Kind::Segment || scaleExact(c.eps, k, out.eps));
}

bool scalePoint(const XPoint& X, int k, XPoint& out)
{
    out = X;
    return scaleExact(X.p.x, k, out.p.x) && scaleExact(X.p.y, k, out.p.y) && scaleCurve(X.c1, k, out.c1) &&
           scaleCurve(X.c2, k, out.c2);
}

void checkScale(const XPoint& X, double eps)
{
    const int k = kScales[irand(0, 10)] + irand(-3, 3);
    XPoint Y;
    double epsK = 0.0;
    if (!scalePoint(X, k, Y) || !scaleExact(eps, k, epsK) || epsK < 0x1p-286)
        return;
    for (int axis = 0; axis < 2; ++axis) {
        const double r = xRound(X, axis, eps), rk = xRound(Y, axis, epsK);
        // Rounding commutes with 2^k only where both results are finite: past DBL_MAX + 2^970
        // one scale gives infinity and the other a double (N1.14 checks both against the oracle).
        if (!std::isfinite(r) || !std::isfinite(rk))
            continue;
        const double want = std::ldexp(r, k);
        GUARANTEE("N1.16 X2 roundings that do not commute with 2^k", (rk == want && !(rk == 0.0 && std::signbit(rk))) ? 0.0 : 1.0, 0.0);
        if (!(rk == want && !(rk == 0.0 && std::signbit(rk))) && std::getenv("G1DEBUG"))
            std::printf("scale %d axis %d: %a scaled %a, at the scale %a; %s\n", k, axis, r, want, rk, fmtX(X).c_str());
    }
}


// ---- The families.

void caseX1(const Scene& s, bool degenerate)
{
    XCurve c1, c2;
    if (!degenerate) {
        c1 = curveOf(s);
        c2 = curveOf(s);
    } else {
        // Identical, reversed, tangent, concentric and parallel curves on the eps/8 grid.
        const double g = s.eps * 0.125;
        const Point a = pointOf(s);
        const double r = g * irand(1, 16);
        const int kind = irand(0, 9);
        switch (kind) {
        case 0:
            c1 = segmentOf(s);
            c2 = c1;
            break;
        case 1:
            c1 = segmentOf(s);
            c2 = XCurve::segment(c1.b, c1.a, -c1.bulge);
            break;
        case 2:   // two diameters of one circle: (3, 4, 5)
            c1 = XCurve::segment(pt(a.x - 5 * g, a.y), pt(a.x + 5 * g, a.y), 1.0);
            c2 = XCurve::segment(pt(a.x + 3 * g, a.y + 4 * g), pt(a.x - 3 * g, a.y - 4 * g), coin(0.5) ? 1.0 : -1.0);
            break;
        case 3:   // a disc and a half circle of the same circle
            c1 = XCurve::disc(a, XLen{5, -3}, s.eps);
            c2 = XCurve::segment(pt(a.x - 5 * g, a.y), pt(a.x + 5 * g, a.y), coin(0.5) ? 1.0 : -1.0);
            break;
        case 4:   // a line tangent to a circle at its top or bottom
            c1 = XCurve::segment(pt(a.x - r, a.y), pt(a.x + r, a.y), 1.0);
            c2 = XCurve::segment(pt(a.x - 3 * r, a.y + (coin(0.5) ? r : -r)), pt(a.x + 2 * r, a.y + (coin(0.5) ? r : -r)), 0.0);
            break;
        case 5:   // two circles tangent at a point, inside or outside
            c1 = XCurve::segment(pt(a.x - r, a.y), pt(a.x + r, a.y), 1.0);
            c2 = coin(0.5) ? XCurve::segment(pt(a.x + r, a.y), pt(a.x + 3 * r, a.y), 1.0)
                           : XCurve::segment(pt(a.x + r, a.y), pt(a.x, a.y), -1.0);
            break;
        case 6:   // concentric
            c1 = XCurve::disc(a, XLen{11, -4}, s.eps);
            c2 = XCurve::disc(a, coin(0.5) ? XLen{1, -1} : XLen{11, -4}, s.eps);
            break;
        case 7:   // parallel and collinear lines
            c1 = XCurve::segment(a, pt(a.x + 3 * g, a.y + 2 * g), 0.0);
            c2 = XCurve::segment(pt(a.x + 6 * g, a.y + (coin(0.5) ? 4 * g : 5 * g)), pt(a.x + 9 * g, a.y + 6 * g + (coin(0.5) ? 0.0 : g)), 0.0);
            break;
        case 8:   // a vertical line through an x-extreme
            c1 = XCurve::segment(pt(a.x - r, a.y), pt(a.x + r, a.y), coin(0.5) ? 1.0 : -1.0);
            c2 = XCurve::segment(pt(a.x + (coin(0.5) ? r : -r), a.y - 7 * g), pt(a.x + (coin(0.5) ? r : -r), a.y + 5 * g), 0.0);
            break;
        default:  // a bisector and a disc through the same grid points
            c1 = XCurve::bisector(a, 0, pt(a.x + 10 * g, a.y), 0, s.eps);
            c2 = XCurve::disc(pt(a.x + 2 * g, a.y), XLen{coin(0.5) ? 3 : 5, -3}, s.eps);
            break;
        }
    }
    std::vector<OP> pts;
    const int n = oMeetX(c1, c2, pts);
    XPoint out[2];
    stages<int>(0, [&] { return xCurvesMeet(c1, c2, out); }, [&](int k) { return k == n; },
                [&] { return "xCurvesMeet(" + fmtCurve(c1) + ", " + fmtCurve(c2) + ") oracle " + std::to_string(n); });
    const int k = xCurvesMeet(c1, c2, out);
    if (k == n && n > 0) {
        for (int i = 0; i < n; ++i) {
            checkRound(out[i], pts[static_cast<std::size_t>(i)], s.eps);
            // The point itself, exactly: its side of a random curve.
            const XCurve t = curveOf(s);
            const int want = oSign(oc(t), pts[static_cast<std::size_t>(i)]);
            stages<int>(0, [&] { return xConditionSign(t, out[i]); }, [&](int v) { return v == want; },
                        [&] { return "side of meet " + std::to_string(i) + " " + fmtCurve(c1) + " " + fmtCurve(c2) + " against " + fmtCurve(t); });
        }
    }
}

// The meet of two nearly parallel lines far outside the doubles, every input in the domain: the
// line through (0, 0) and (bx, sl) and the horizontal line y = c meet at x = c bx / sl. nearTop:
// bx = (2^27 + 1) 2^222, c = (2^27 - 1) 2^(m - 326), sl = 2^(m - 1074), so that x is exactly
// DBL_MAX + 2^970 (the tie between DBL_MAX and 2^1024), or c is moved by one unit either way,
// or halved (the tie 2^1023 - 2^969).
XPoint farMeet(bool nearTop)
{
    double bx = 0.0, sl = 0.0, c = 0.0;
    if (nearTop) {
        const int m = irand(0, 540);
        bx = (0x1p27 + 1.0) * 0x1p222;
        sl = std::ldexp(1.0, m - 1074);
        c = (0x1p27 - 1.0) * std::ldexp(1.0, m - 326);
        switch (irand(0, 3)) {
        case 0:
            break;
        case 1:
            c = std::nextafter(c, 0.0);
            break;
        case 2:
            c = std::nextafter(c, HUGE_VAL);
            break;
        default:
            c *= 0.5;
            break;
        }
    } else {
        bx = std::ldexp(1.0 + uni01(), irand(150, 249));
        sl = coin(0.3) ? std::ldexp(static_cast<double>(irand(1, 7)), -1074) : std::ldexp(1.0 + uni01(), irand(-1022, -600));
        c = std::ldexp(1.0 + uni01(), irand(-400, 249));
    }
    if (coin(0.5))
        c = -c;
    if (coin(0.5)) {
        bx = -bx;
        sl = -sl;
    }
    const XCurve l1 = XCurve::segment(pt(0.0, 0.0), pt(bx, sl), 0.0);
    const XCurve l2 = XCurve::segment(pt(-1.0, c), pt(coin(0.5) ? 1.0 : 0x1p200, c), 0.0);
    return coin(0.5) ? XPoint::meet(l1, l2, 0) : XPoint::meet(l2, l1, 0);
}

void caseX2(const Scene& s, bool degenerate)
{
    XPoint X;
    if (!degenerate) {
        X = coin(0.05) ? farMeet(false) : xpointOf(s);
    } else if (coin(0.1)) {
        X = farMeet(true);
    } else {
        // Crossings exactly at, and next to, the midpoint of two doubles; at 0; subnormal.
        const double d = coordOf(s);
        const double up = std::nextafter(d, HUGE_VAL);
        const double off = coin(0.5) ? up : (coin(0.5) ? std::nextafter(up, HUGE_VAL) : d);
        const double y0 = coin(0.2) ? 0x1p-1060 : coordOf(s);
        const double h = s.eps * (coin(0.5) ? 1.0 : 3.0);
        const XCurve l1 = XCurve::segment(pt(d, y0 - h), pt(off, y0 + h), 0.0);
        const XCurve l2 = XCurve::segment(pt(d - 4.0 * h, y0), pt(d + 4.0 * h, y0), 0.0);
        if (coin(0.5))
            X = XPoint::meet(l1, l2, 0);
        else
            X = XPoint::meet(XCurve::segment(pt(-h, 0x1p-1070 * irand(-3, 3)), pt(h, 0x1p-1072 * irand(-3, 3)), 0.0),
                             XCurve::segment(pt(0.0, -h), pt(0x1p-1074 * irand(-5, 5), h), 0.0), 0);
    }
    OP o;
    if (!oPoint(X, o))
        return;
    checkRound(X, o, s.eps);
    checkScale(X, s.eps);
}

void caseX3(const Scene& s, bool degenerate)
{
    const Point v = pointOf(s);
    Point p;
    const double h = 0.5 * s.eps;
    if (!degenerate) {
        const double a = 3.14159265358979 * uni();
        const double f = coin(0.5) ? 1.0 : 1.0 + 1e-15 * uni();
        p = pt(v.x + h * f * std::cos(a), v.y + h * f * std::sin(a));
        if (coin(0.3))
            p = pointOf(s);
    } else {
        const double dx[] = {h, -h, 0.0, 0.0};
        const int i = irand(0, 3);
        p = pt(v.x + dx[i], v.y + (i == 2 ? h : (i == 3 ? -h : 0.0)));
        if (coin(0.5))
            p.x = std::nextafter(p.x, coin(0.5) ? HUGE_VAL : -HUGE_VAL);
    }
    const Rat dx = ro(p.x) - ro(v.x), dy = ro(p.y) - ro(v.y);
    const int want = sg(dx * dx + dy * dy - ro(h) * ro(h));
    stages<int>(2, [&] { return xWeldCompare(p, v, s.eps); }, [&](int r) { return r == want; },
                [&] { return "xWeldCompare(" + fmtPoint(p) + ", " + fmtPoint(v) + ")"; });
}

void caseX4(const Scene& s, bool degenerate)
{
    XCurve b;
    XPoint X;
    if (!degenerate) {
        b = bisectorOf(s);
        X = xpointOf(s);
    } else {
        // The bisector tie of judge-proof/bisector_tie.py and its grid variants: two lines
        // crossing exactly on the power bisector of two vertices, with and without weights.
        const double g = s.eps * 0.125;
        const Point Z = pointOf(s);
        const int k = irand(1, 8);
        const Point Y = pt(Z.x + 2 * k * g * (coin(0.5) ? 1 : -1), Z.y);
        const double mx = 0.5 * (Z.x + Y.x);
        const double t = g * irand(-6, 6);
        const Point M = pt(mx, Z.y + t);
        const Point d1 = pt(g * irand(1, 5), g * irand(-5, 5)), d2 = pt(g * irand(-5, 5), g * irand(1, 5));
        const XCurve l1 = XCurve::segment(pt(M.x - d1.x, M.y - d1.y), pt(M.x + d1.x, M.y + d1.y), 0.0);
        const XCurve l2 = XCurve::segment(pt(M.x - d2.x, M.y - d2.y), pt(M.x + d2.x, M.y + d2.y), 0.0);
        std::vector<OP> pts;
        if (oMeetX(l1, l2, pts) != 1)
            return;
        X = XPoint::meet(l1, l2, 0);
        const std::int64_t jz = coin(0.6) ? 0 : irand(0, 3), jy = coin(0.6) ? 0 : irand(0, 3);
        b = coin(0.5) ? XCurve::bisector(Z, jz, Y, jy, s.eps) : XCurve::bisector(Y, jy, Z, jz, s.eps);
    }
    OP o;
    if (!oPoint(X, o))
        return;
    const int want = oSign(oc(b), o);
    stages<int>(3, [&] { return xConditionSign(b, X); }, [&](int r) { return r == want; },
                [&] { return "power " + fmtCurve(b) + " at " + fmtX(X); });
}

void caseX5(const Scene& s, bool degenerate)
{
    XPoint X, Y;
    XLen r = lenOf();
    if (!degenerate) {
        X = xpointOf(s);
        Y = coin(0.6) ? XPoint::at(pointOf(s)) : xpointOf(s);
    } else {
        // Points exactly at the distance: (3, 4, 5) on the eps/8 grid, and the meets of a disc.
        const double g = s.eps * 0.125;
        const Point v = pointOf(s);
        r = XLen{5, -3};
        if (coin(0.5)) {
            const int sx = coin(0.5) ? 1 : -1, sy = coin(0.5) ? 1 : -1;
            const bool swap = coin(0.5);
            X = XPoint::at(pt(v.x + sx * g * (swap ? 4 : 3) + (coin(0.3) ? g : 0.0), v.y + sy * g * (swap ? 3 : 4)));
        } else {
            const XCurve d = XCurve::disc(v, r, s.eps);
            const XCurve l = coin(0.5) ? segmentOf(s) : XCurve::segment(v, pt(v.x + g * irand(1, 9), v.y + g * irand(-9, 9)), 0.0);
            std::vector<OP> pts;
            const int n = oMeetX(d, l, pts);
            if (n <= 0)
                return;
            X = XPoint::meet(d, l, irand(0, n - 1));
        }
        Y = XPoint::at(v);
    }
    OP ox, oy;
    if (!oPoint(X, ox) || !oPoint(Y, oy))
        return;
    const Rat rr = lenR(r, s.eps);
    const int want = sg(sq(ox.x - oy.x) + sq(ox.y - oy.y) - qr(rr * rr));
    stages<int>(4, [&] { return xDistanceCompare(X, Y, r, s.eps); }, [&](int v) { return v == want; },
                [&] { return "distance " + fmtX(X) + " " + fmtX(Y) + " r " + std::to_string(r.num) + "*2^" + std::to_string(r.shift); });
    if (Y.kind == XPoint::Kind::Double) {
        const XCurve d = XCurve::disc(Y.p, r, s.eps);
        const int w2 = oSign(oc(d), ox);
        stages<int>(4, [&] { return xConditionSign(d, X); }, [&](int v) { return v == w2; },
                    [&] { return "disc " + fmtCurve(d) + " at " + fmtX(X); });
    }
}

void caseX6(const Scene& s, bool degenerate)
{
    XPiece P;
    pieceOf(s, P);
    XCurve cond;
    if (!degenerate) {
        cond = coin(0.5) ? discOf(s) : (coin(0.5) ? bisectorOf(s) : segmentOf(s));
    } else {
        // A cell disc or bisector through an end of the piece, or the piece's own circle.
        OP e;
        oPoint(P.s, e);
        const double g = s.eps * 0.125;
        const int kind = irand(0, 2);
        if (kind == 0 && P.s.kind == XPoint::Kind::Double) {
            cond = XCurve::disc(pt(P.s.p.x + 5 * g * (coin(0.5) ? 1 : -1), P.s.p.y), XLen{5, -3}, s.eps);
        } else if (kind == 1 && P.s.kind == XPoint::Kind::Double) {
            cond = XCurve::bisector(pt(P.s.p.x - 2 * g, P.s.p.y), 0, pt(P.s.p.x + 2 * g, P.s.p.y), 0, s.eps);
        } else if (P.curve.circle()) {
            cond = XCurve::segment(P.curve.b, P.curve.a, -P.curve.bulge);
        } else {
            cond = XCurve::segment(P.curve.a, pt(2.0 * P.curve.b.x - P.curve.a.x, 2.0 * P.curve.b.y - P.curve.a.y), 0.0);
        }
    }
    std::vector<OP> pts;
    const int n = oMeetX(P.curve, cond, pts);
    std::vector<OP> on;
    if (n > 0)
        for (const OP& X : pts)
            if (oOnPiece(P, X))
                on.push_back(X);
    const int want = n < 0 ? -1 : static_cast<int>(on.size());
    XPoint out[2];
    stages<int>(5, [&] { return xPieceMeets(P, cond, out); }, [&](int k) { return k == want; },
                [&] { return "xPieceMeets(" + fmtPiece(P) + ", " + fmtCurve(cond) + ")"; });
    const int k = xPieceMeets(P, cond, out);
    if (k == want && k > 0)
        for (int i = 0; i < k; ++i)
            checkRound(out[i], on[static_cast<std::size_t>(i)], s.eps);
}

void caseX7(const Scene& s, bool)
{
    XPiece P;
    pieceOf(s, P);
    const XPoint A = pointOnCurve(s, P), B = pointOnCurve(s, P);
    OP a, b;
    if (!oPoint(A, a) || !oPoint(B, b))
        return;
    const int want = oPosition(P, a, b);
    stages<int>(6, [&] { return xComparePosition(P, A, B); }, [&](int r) { return r == want; },
                [&] { return "xComparePosition(" + fmtPiece(P) + ", " + fmtX(A) + ", " + fmtX(B) + ")"; });
    const bool won = oOnPiece(P, a);
    stages<bool>(6, [&] { return xOnPiece(P, A); }, [&](bool r) { return r == won; },
                 [&] { return "xOnPiece(" + fmtPiece(P) + ", " + fmtX(A) + ")"; });
}

int oHalf(const QS& x, const QS& y)
{
    const int sy = sg(y), sx = sg(x);
    return (sy > 0 || (sy == 0 && sx > 0)) ? 0 : 1;
}

int oAngle(Point v, const OP& b1, const OP& b2)
{
    const QS x1 = b1.x - qd(v.x), y1 = b1.y - qd(v.y), x2 = b2.x - qd(v.x), y2 = b2.y - qd(v.y);
    const int h1 = oHalf(x1, y1), h2 = oHalf(x2, y2);
    if (h1 != h2)
        return h1 < h2 ? -1 : 1;
    return -sg(x1 * y2 - y1 * x2);
}

void caseX8(const Scene& s, bool degenerate)
{
    const Point v = pointOf(s);
    XPoint b1, b2;
    const double g = s.eps * 0.125;
    if (!degenerate) {
        b1 = xpointOf(s);
        b2 = coin(0.2) ? b1 : xpointOf(s);
    } else {
        // The same ray, opposite rays, the axes (the boundary of the two halves).
        const int dx = irand(-3, 3), dy = irand(-3, 3);
        if (dx == 0 && dy == 0)
            return;
        const int k = irand(-2, 3);
        b1 = XPoint::at(pt(v.x + dx * g, v.y + dy * g));
        b2 = k == 0 ? XPoint::at(pt(v.x + (coin(0.5) ? g : -g), v.y)) : XPoint::at(pt(v.x + k * dx * g, v.y + k * dy * g));
        if (coin(0.3)) {
            // A meet on the ray: the line v + t (dx, dy) against a disc about v.
            const XCurve l = XCurve::segment(v, pt(v.x + dx * g, v.y + dy * g), 0.0);
            const XCurve d = XCurve::disc(v, XLen{11, -4}, s.eps);
            b2 = XPoint::meet(l, d, irand(0, 1));
        }
    }
    OP o1, o2;
    if (!oPoint(b1, o1) || !oPoint(b2, o2))
        return;
    if ((sg(o1.x - qd(v.x)) == 0 && sg(o1.y - qd(v.y)) == 0) || (sg(o2.x - qd(v.x)) == 0 && sg(o2.y - qd(v.y)) == 0))
        return;
    const int want = oAngle(v, o1, o2);
    stages<int>(7, [&] { return xAngleCompare(v, b1, b2); }, [&](int r) { return r == want; },
                [&] { return "xAngleCompare(" + fmtPoint(v) + ", " + fmtX(b1) + ", " + fmtX(b2) + ")"; });
    const Point d = coin(0.5) ? pt(0.0, -1.0) : pt(static_cast<double>(irand(-2, 2)), static_cast<double>(irand(-2, 2)));
    if (d.x == 0.0 && d.y == 0.0)
        return;
    const int w2 = oAngle(pt(0.0, 0.0), OP{o1.x - qd(v.x), o1.y - qd(v.y)}, op(d));
    stages<int>(7, [&] { return xAngleCompareDirection(v, b1, d); }, [&](int r) { return r == w2; },
                [&] { return "xAngleCompareDirection(" + fmtPoint(v) + ", " + fmtX(b1) + ", " + fmtPoint(d) + ")"; });
}

void caseX9(const Scene& s, bool degenerate)
{
    const double g = s.eps * 0.125;
    if (coin(0.5)) {
        // A spoke from v to b.
        const Point v = pointOf(s);
        XPoint b = degenerate ? XPoint::at(pt(v.x + 2 * g * irand(1, 4), v.y + 2 * g * irand(-4, 4))) : xpointOf(s);
        OP ob;
        if (!oPoint(b, ob))
            return;
        const QS ux = ob.x - qd(v.x), uy = ob.y - qd(v.y);
        const int dir = sg(ux);
        if (dir == 0)
            return;
        // y.x inside the closed x range, y.y near the spoke.
        const long double bx = xo::approx(ob.x), by = xo::approx(ob.y);
        const double t = degenerate ? 0.5 : uni01();
        double yx = static_cast<double>(v.x + t * (bx - v.x));
        double yy = static_cast<double>(v.y + t * (by - v.y));
        if (!degenerate || coin(0.5))
            yy += (coin(0.5) ? 0.0 : s.eps * uni() * (coin(0.5) ? 1.0 : 1e-12));
        if (coin(0.1))
            yx = v.x;
        if (!inDomain(pt(yx, yy)))
            return;
        const QS dx = qd(yx) - qd(v.x);
        if (sg(dx) * dir < 0 || sg(dx - ux) * dir > 0)
            return;
        const int want = sg((qd(yy) - qd(v.y)) * ux - uy * dx) * dir;
        const XPrim P = XPrim::spoke(v, b);
        const Point y = pt(yx, yy);
        stages<int>(8, [&] { return xBelow(P, y); }, [&](int r) { return r == want; },
                    [&] { return "xBelow(spoke " + fmtPoint(v) + " " + fmtX(b) + ", " + fmtPoint(y) + ")"; });
        return;
    }
    if (coin(0.3)) {
        // An arc between doubles (or a line segment, bulge 0) that is x-monotone. Its half is
        // the side of the centre that holds its apex m + (bulge / 2) perp_right(b - a); it is
        // x-monotone when neither x-extreme of the circle lies strictly on the arc's side of
        // the chord (counter-clockwise for bulge > 0: right of a -> b).
        XCurve c = segmentOf(s);
        if (std::fabs(c.bulge) > 1.0)
            c.bulge = 1.0;
        if (coin(0.2))
            c.bulge = 0.0;
        if (c.a.x == c.b.x)
            return;
        const OC o = oc(c);
        const Rat ax = ro(c.a.x), ay = ro(c.a.y), bx = ro(c.b.x), by = ro(c.b.y);
        const Rat dx = bx - ax, dy = by - ay;
        int half = 0;
        if (o.circle) {
            const int sb = c.bulge > 0.0 ? 1 : -1;
            Rat r2 = o.r2;
            xo::reduce(r2);
            const QS rr = xo::qsRoot(r2);
            for (int k = -1; k <= 1; k += 2) {
                const QS ex = qr(o.Cx) + (k < 0 ? -rr : rr);
                if (sg((qr(dx) * qr(o.Cy - ay) - qr(dy) * (ex - qr(ax))) * qr(ri(sb))) < 0)
                    return;
            }
            const Rat apexY = (ay + by) / ri(2) - ro(c.bulge) * dx / ri(2);
            half = sg(qr(apexY - o.Cy));
            if (half == 0)
                return;
        }
        const long double sx = static_cast<long double>(c.a.x), ex = static_cast<long double>(c.b.x);
        double yx = static_cast<double>(sx + (degenerate ? (coin(0.5) ? 0.0L : 1.0L) : uni01()) * (ex - sx));
        const double lo = std::min(c.a.x, c.b.x), hi = std::max(c.a.x, c.b.x);
        yx = std::min(hi, std::max(lo, yx));
        if (!inDomain(pt(yx, 0.0)))
            return;
        QS z;
        if (o.circle) {
            Rat rad = o.r2 - (ro(yx) - o.Cx) * (ro(yx) - o.Cx);
            xo::reduce(rad);
            if (sg(qr(rad)) < 0)
                return;
            z = qr(o.Cy) + (half > 0 ? xo::qsRoot(rad) : -xo::qsRoot(rad));
        } else {
            z = qr(ay + dy * (ro(yx) - ax) / dx);
        }
        double yy = static_cast<double>(xo::approx(z));
        if (!degenerate)
            yy += s.eps * uni() * (coin(0.5) ? 1.0 : 1e-12);
        else if (coin(0.5))
            yy = std::nextafter(yy, coin(0.5) ? HUGE_VAL : -HUGE_VAL);
        if (!inDomain(pt(yx, yy)))
            return;
        const int want = sg(qd(yy) - z);
        const XPrim prim = XPrim::arcOf(c);
        const Point y = pt(yx, yy);
        stages<int>(8, [&] { return xBelow(prim, y); }, [&](int r) { return r == want; },
                    [&] { return "xBelow(arc " + fmtCurve(c) + ", " + fmtPoint(y) + ")"; });
        return;
    }
    XPiece P;
    pieceOf(s, P);
    const OC o = oc(P.curve);
    if (!o.circle && P.curve.a.x == P.curve.b.x)
        return;
    OP os, oe;
    oPoint(P.s, os);
    oPoint(P.e, oe);
    const long double sx = xo::approx(os.x), ex = xo::approx(oe.x);
    double yx = static_cast<double>(sx + (degenerate ? (coin(0.5) ? 0.0L : 1.0L) : uni01()) * (ex - sx));
    if (!inDomain(pt(yx, 0.0)))
        return;
    const QS lo = sg(os.x - oe.x) < 0 ? os.x : oe.x, hi = sg(os.x - oe.x) < 0 ? oe.x : os.x;
    if (sg(qd(yx) - lo) < 0 || sg(qd(yx) - hi) > 0)
        return;
    QS z;
    if (o.circle) {
        Rat rad = o.r2 - (ro(yx) - o.Cx) * (ro(yx) - o.Cx);
        xo::reduce(rad);
        if (sg(rad) < 0)
            return;
        z = qr(o.Cy) + (P.half >= 0 ? xo::qsRoot(rad) : -xo::qsRoot(rad));
    } else {
        z = qr(o.Py + o.Ty * (ro(yx) - o.Px) / o.Tx);
    }
    double yy = static_cast<double>(xo::approx(z));
    if (!degenerate)
        yy += s.eps * uni() * (coin(0.5) ? 1.0 : 1e-12);
    else if (coin(0.5))
        yy = std::nextafter(yy, coin(0.5) ? HUGE_VAL : -HUGE_VAL);
    if (!inDomain(pt(yx, yy)))
        return;
    const int want = sg(qd(yy) - z);
    const XPrim prim = XPrim::part(P);
    const Point y = pt(yx, yy);
    stages<int>(8, [&] { return xBelow(prim, y); }, [&](int r) { return r == want; },
                [&] { return "xBelow(" + fmtPiece(P) + ", " + fmtPoint(y) + ")"; });
}

// ---- X10: the oracle of containment in N(S, R).

struct OSeg {
    bool arc = false;
    Rat Ax, Ay, Bx, By, dx, dy, R, R2;
    Rat Cx, Cy, r2;
    int sigma = 1;
};

OSeg oseg(const XCurve& S, XLen r, double eps)
{
    OSeg z;
    z.Ax = ro(S.a.x);
    z.Ay = ro(S.a.y);
    z.Bx = ro(S.b.x);
    z.By = ro(S.b.y);
    z.dx = z.Bx - z.Ax;
    z.dy = z.By - z.Ay;
    z.R = lenR(r, eps);
    z.R2 = z.R * z.R;
    z.arc = S.bulge != 0.0;
    if (z.arc) {
        const OC c = oc(S);
        z.Cx = c.Cx;
        z.Cy = c.Cy;
        z.r2 = c.r2;
        z.sigma = S.bulge > 0.0 ? 1 : -1;
    }
    return z;
}

// dist(x, S) <= R (closed, strict false) or < R (strict true), as a union of discs, slab and
// annulus.
bool oInN(const OSeg& z, const OP& x, bool strict)
{
    auto le = [&](const QS& a) { const int s = sg(a); return strict ? s < 0 : s <= 0; };
    const QS ax = x.x - qr(z.Ax), ay = x.y - qr(z.Ay), bx = x.x - qr(z.Bx), by = x.y - qr(z.By);
    if (le(ax * ax + ay * ay - qr(z.R2)) || le(bx * bx + by * by - qr(z.R2)))
        return true;
    if (!z.arc) {
        const QS t = ax * z.dx + ay * z.dy;
        if (sg(t) < 0 || sg(t - qr(z.dx * z.dx + z.dy * z.dy)) > 0)
            return false;
        const QS cr = ay * z.dx - ax * z.dy;
        return le(cr * cr - qr(z.R2 * (z.dx * z.dx + z.dy * z.dy)));
    }
    const QS cx = x.x - qr(z.Cx), cy = x.y - qr(z.Cy);
    const Rat Ac_x = z.Ax - z.Cx, Ac_y = z.Ay - z.Cy, Bc_x = z.Bx - z.Cx, Bc_y = z.By - z.Cy;
    const int c1 = sg(cy * Ac_x - cx * Ac_y) * z.sigma;
    const int c2 = sg(cx * Bc_y - cy * Bc_x) * z.sigma;
    if (c1 < 0 || c2 < 0)
        return false;
    const QS rr = cx * cx + cy * cy;
    const QS rt = xo::qsRoot(z.r2);
    const QS twoRr = rt * (ri(2) * z.R);
    if (!le(rr - (qr(z.r2 + z.R2) + twoRr)))
        return false;
    if (sg(z.r2 - z.R2) >= 0) {       // r = R: the centre is at distance R, not nearer
        const int s = sg(rr - (qr(z.r2 + z.R2) - twoRr));
        if (strict ? s <= 0 : s < 0)
            return false;
    }
    return true;
}

// The lines that bound the zones of S: a point and a direction each.
void oZoneLines(const OSeg& z, std::vector<std::array<Rat, 4>>& lines)
{
    lines.clear();
    if (!z.arc) {
        lines.push_back({z.Ax, z.Ay, ri(0) - z.dy, z.dx});
        lines.push_back({z.Bx, z.By, ri(0) - z.dy, z.dx});
        return;
    }
    lines.push_back({z.Cx, z.Cy, z.Ax - z.Cx, z.Ay - z.Cy});
    lines.push_back({z.Cx, z.Cy, z.Bx - z.Cx, z.By - z.Cy});
    lines.push_back({(z.Ax + z.Bx) * ro(0.5), (z.Ay + z.By) * ro(0.5), ri(0) - z.dy, z.dx});
}

// The oracle of xInside, with the points it examined.
bool oInside(const XPrim& P, const OSeg& z, std::vector<OP>* samples)
{
    std::vector<OP> cand;
    std::vector<std::array<Rat, 4>> lines;
    oZoneLines(z, lines);
    std::function<bool(const OP&)> onPrim;
    if (P.kind == XPrim::Kind::Spoke) {
        OP b;
        oPoint(P.b, b);
        const OP v = op(P.v);
        const QS ux = b.x - v.x, uy = b.y - v.y;
        cand.push_back(v);
        cand.push_back(b);
        // v + t u on a line Q + s U: t = cross(U, Q - v) / cross(U, u).
        for (const auto& L : lines) {
            const QS td = qr(L[2]) * uy - qr(L[3]) * ux;
            const QS tn = qr(L[2]) * (qr(L[1]) - v.y) - qr(L[3]) * (qr(L[0]) - v.x);
            const int sd = sg(td);
            if (sd == 0 || sg(tn) * sd < 0 || sg(td - tn) * sd < 0)
                continue;
            // X = v + (tn / td) u: solve with the inverse of td, which may hold a radical:
            // multiply out by its conjugate in the radical of b (at most one).
            cand.push_back(OP{});
            OP& X = cand.back();
            // td = t0 + t1 sqrt(r): 1 / td = (t0 - t1 sqrt r) / (t0^2 - t1^2 r).
            if (td.rad.empty()) {
                const Rat it = xo::inv(td.c[0]);
                X = OP{v.x + tn * ux * it, v.y + tn * uy * it};
            } else {
                QS conj = td;
                for (std::size_t m = 1; m < conj.c.size(); ++m)
                    conj.c[m] = ri(0) - conj.c[m];
                const QS nn = td * conj;
                if (!nn.rad.empty() || xo::sgn(nn.c[0]) == 0) {
                    cand.pop_back();
                    continue;
                }
                const Rat it = xo::inv(nn.c[0]);
                const QS t = tn * conj * it;
                X = OP{v.x + t * ux, v.y + t * uy};
            }
        }
        if (z.arc) {
            const QS td = ux * ux + uy * uy;
            const QS tn = (qr(z.Cx) - v.x) * ux + (qr(z.Cy) - v.y) * uy;
            if (sg(tn) >= 0 && sg(td - tn) >= 0) {
                QS conj = td;
                for (std::size_t m = 1; m < conj.c.size(); ++m)
                    conj.c[m] = ri(0) - conj.c[m];
                const QS nn = td * conj;
                if (td.rad.empty()) {
                    const QS t = tn * xo::inv(td.c[0]);
                    cand.push_back(OP{v.x + t * ux, v.y + t * uy});
                } else if (nn.rad.empty() && xo::sgn(nn.c[0]) != 0) {
                    const QS t = tn * conj * xo::inv(nn.c[0]);
                    cand.push_back(OP{v.x + t * ux, v.y + t * uy});
                }
            }
        }
        if (samples) {
            for (int k = 1; k < 8; ++k) {
                const Rat t = ri(k) / ri(8);
                samples->push_back(OP{v.x + ux * t, v.y + uy * t});
            }
        }
    } else {
        const bool isArc = P.kind == XPrim::Kind::Arc;
        const XCurve& cu = isArc ? P.arc : P.piece.curve;
        const OC o = oc(cu);
        if (isArc) {
            cand.push_back(op(cu.a));
            cand.push_back(op(cu.b));
            const Rat dx = ro(cu.b.x) - ro(cu.a.x), dy = ro(cu.b.y) - ro(cu.a.y);
            const Point a = cu.a, b = cu.b;
            if (cu.bulge == 0.0) {
                // A line segment: a point of its line between a and b.
                onPrim = [dx, dy, a, b](const OP& X) {
                    return sg(qr(dx) * (X.x - qd(a.x)) + qr(dy) * (X.y - qd(a.y))) >= 0 &&
                           sg(qr(dx) * (X.x - qd(b.x)) + qr(dy) * (X.y - qd(b.y))) <= 0;
                };
            } else {
                const int sb = cu.bulge > 0.0 ? 1 : -1;
                onPrim = [dx, dy, sb, a](const OP& X) { return sg(qr(dx) * (X.y - qd(a.y)) - qr(dy) * (X.x - qd(a.x))) * sb <= 0; };
            }
        } else {
            OP s, e;
            oPoint(P.piece.s, s);
            oPoint(P.piece.e, e);
            cand.push_back(s);
            cand.push_back(e);
            const XPiece pc = P.piece;
            onPrim = [pc](const OP& X) { return oOnPiece(pc, X); };
        }
        for (const auto& L : lines) {
            OC lo;
            lo.kind = XCurve::Kind::Segment;
            lo.Px = L[0];
            lo.Py = L[1];
            lo.Tx = L[2];
            lo.Ty = L[3];
            std::vector<OP> pts;
            if (oMeet(o, lo, pts) > 0)
                for (const OP& X : pts)
                    if (onPrim(X))
                        cand.push_back(X);
        }
        if (!o.circle) {
            if (z.arc) {
                const Rat t = ((z.Cx - o.Px) * o.Tx + (z.Cy - o.Py) * o.Ty) / (o.Tx * o.Tx + o.Ty * o.Ty);
                const OP X = opR(o.Px + t * o.Tx, o.Py + t * o.Ty);
                if (onPrim(X))
                    cand.push_back(X);
            }
            if (samples) {
                OP s, e;
                oPoint(isArc ? XPoint::at(cu.a) : P.piece.s, s);
                oPoint(isArc ? XPoint::at(cu.b) : P.piece.e, e);
                for (int k = 1; k < 8; ++k) {
                    const Rat t = ri(k) / ri(8);
                    samples->push_back(OP{s.x + (e.x - s.x) * t, s.y + (e.y - s.y) * t});
                }
            }
        } else {
            // c' + s sqrt(r'^2 / |w|^2) w for the directions w of the distance functions.
            std::vector<std::pair<Rat, Rat>> dirs;
            dirs.push_back({z.Ax - o.Cx, z.Ay - o.Cy});
            dirs.push_back({z.Bx - o.Cx, z.By - o.Cy});
            if (z.arc)
                dirs.push_back({z.Cx - o.Cx, z.Cy - o.Cy});
            else
                dirs.push_back({ri(0) - z.dy, z.dx});
            auto addDir = [&](const Rat& wx, const Rat& wy, std::vector<OP>& into) {
                const Rat L = wx * wx + wy * wy;
                if (sg(L) == 0)
                    return;
                Rat rad = o.r2 / L;
                xo::reduce(rad);
                const QS f = xo::qsRoot(rad);
                for (int sgn = -1; sgn <= 1; sgn += 2) {
                    const QS fs = sgn < 0 ? -f : f;
                    const OP X{qr(o.Cx) + fs * wx, qr(o.Cy) + fs * wy};
                    if (onPrim(X))
                        into.push_back(X);
                }
            };
            for (const auto& w : dirs)
                addDir(w.first, w.second, cand);
            if (samples)
                for (int k = 0; k < 10; ++k)
                    addDir(ro(uni()), ro(uni()), *samples);
        }
    }
    for (const OP& X : cand)
        if (!oInN(z, X, false))
            return false;
    return true;
}

XPrim primNear(const Scene& s, const XCurve& S, bool degenerate)
{
    const double r = uni01();
    if (r < 0.4) {
        const Point v = nearOf(s, coin(0.5) ? S.a : S.b, 4.0 * s.eps);
        XPoint b;
        if (degenerate || coin(0.3)) {
            b = XPoint::at(nearOf(s, coin(0.5) ? S.b : S.a, 4.0 * s.eps));
        } else {
            // A joint: a meet of S's curve or a random curve with a disc about v.
            const XCurve d = XCurve::disc(v, XLen{11, -4}, s.eps);
            const XCurve c = coin(0.5) ? S : curveOf(s);
            std::vector<OP> pts;
            const int n = oMeetX(c, d, pts);
            b = n > 0 ? XPoint::meet(c, d, irand(0, n - 1)) : XPoint::at(nearOf(s, S.b, 4.0 * s.eps));
        }
        OP ob;
        if (oPoint(b, ob) && sg(ob.x - qd(v.x)) == 0 && sg(ob.y - qd(v.y)) == 0)
            b = XPoint::at(pt(v.x + s.eps, v.y));
        return XPrim::spoke(v, b);
    }
    if (r < 0.7) {
        // An arc between doubles near S: S itself shifted on the grid, or a random arc.
        const double g = s.eps * 0.125;
        const int kx = irand(-40, 40), ky = irand(-40, 40);
        const Point a = pt(S.a.x + kx * g, S.a.y + ky * g), b = pt(S.b.x + kx * g, S.b.y + ky * g);
        double bulge = S.bulge != 0.0 ? S.bulge : bulgeOf();
        if (coin(0.3))
            bulge = bulgeOf();
        // Line segments as Arc primitives too (an output edge on a line).
        if (coin(0.2))
            bulge = 0.0;
        if (std::fabs(bulge) > 1.0)
            bulge = 1.0;
        if (a.x == b.x && a.y == b.y)
            return XPrim::spoke(a, XPoint::at(pt(a.x + s.eps, a.y)));
        return XPrim::arcOf(XCurve::segment(a, b, bulge));
    }
    // A part of a piece of S's own curve or of a nearby one.
    XPiece P;
    pieceOf(s, P);
    if (coin(0.6)) {
        const double g = s.eps * 0.125;
        const int kx = irand(-40, 40), ky = irand(-40, 40);
        const XCurve c = XCurve::segment(pt(S.a.x + kx * g, S.a.y + ky * g), pt(S.b.x + kx * g, S.b.y + ky * g), S.bulge);
        if (!(c.a.x == c.b.x && c.a.y == c.b.y)) {
            P.curve = c;
            if (c.circle()) {
                P.half = static_cast<std::int8_t>(coin(0.5) ? 1 : -1);
                P.s = XPoint::extreme(c, -1);
                P.e = XPoint::extreme(c, 1);
                if (coin(0.6)) {
                    OP pa;
                    oPoint(XPoint::at(c.a), pa);
                    const OC o = oc(c);
                    if (sg(pa.y - qr(o.Cy)) * P.half >= 0)
                        P.s = XPoint::at(c.a);
                }
            } else {
                P.half = 0;
                P.s = XPoint::at(c.a);
                P.e = XPoint::at(c.b);
            }
        }
    }
    return XPrim::part(P);
}

void caseX10(const Scene& s0, bool degenerate)
{
    Scene s = s0;
    if (s.mode == 2)
        s.mode = 0;
    // S of the size of a few R, so that both answers are frequent.
    const double g = s.eps * 0.125;
    XCurve S;
    for (;;) {
        const Point a = pointOf(s);
        const Point b = s.mode == 1 ? pt(a.x + g * irand(-80, 80), a.y + g * irand(-80, 80))
                                    : pt(a.x + s.eps * 12.0 * uni(), a.y + s.eps * 12.0 * uni());
        if (a.x == b.x && a.y == b.y)
            continue;
        double bulge = coin(0.5) ? 0.0 : bulgeOf();
        if (std::fabs(bulge) > 1.0)
            bulge = 1.0;
        S = XCurve::segment(a, b, bulge);
        break;
    }
    const XLen R = coin(0.5) ? XLen{1, 2} : lenOf();
    XPrim P = primNear(s, S, degenerate);
    const OSeg z = oseg(S, R, s.eps);
    std::vector<OP> samples;
    const bool want = oInside(P, z, &samples);
    if (want)
        for (const OP& X : samples)
            GUARANTEE("N1.15 X10 samples outside N(S,R) of a primitive inside", oInN(z, X, false) ? 0.0 : 1.0, 0.0);
    stages<bool>(9, [&] { return xInside(P, S, R, s.eps); }, [&](bool r) { return r == want; }, [&] {
        std::string p;
        if (P.kind == XPrim::Kind::Spoke)
            p = "spoke " + fmtPoint(P.v) + " " + fmtX(P.b);
        else if (P.kind == XPrim::Kind::Arc)
            p = "arc " + fmtCurve(P.arc);
        else
            p = fmtPiece(P.piece);
        return "xInside(" + p + ", " + fmtCurve(S) + ", " + std::to_string(R.num) + "*2^" + std::to_string(R.shift) + ")";
    });
}

void caseX11(const Scene& s, bool degenerate)
{
    XCurve S = segmentOf(s);
    if (std::fabs(S.bulge) > 1.0)
        S.bulge = 1.0;
    const double g = s.eps * 0.125;
    Point p = coin(0.5) ? pointOf(s) : nearOf(s, coin(0.5) ? S.a : S.b, 6.0 * s.eps);
    if (degenerate) {
        const int k = irand(0, 3);
        const OC o = oc(S);
        if (k == 0 && !S.circle()) {
            // On the normal at an end: the foot is the end.
            p = pt(S.a.x - (S.b.y - S.a.y) * 0.5, S.a.y + (S.b.x - S.a.x) * 0.5);
        } else if (k == 1) {
            p = pt(S.a.x + g * irand(-8, 8), S.a.y + g * irand(-8, 8));
        } else if (k == 2 && S.circle()) {
            // The centre (when it is a double), or on the ray through an end.
            const double cx = static_cast<double>(xo::approx(o.Cx)), cy = static_cast<double>(xo::approx(o.Cy));
            p = coin(0.5) ? pt(cx, cy) : pt(2.0 * S.a.x - cx, 2.0 * S.a.y - cy);
        }
    }
    if (!inDomain(p))
        return;
    const OSeg z = oseg(S, XLen{1, 0}, s.eps);
    const OP op_ = op(p);
    bool wantFoot;
    if (!S.circle()) {
        const Rat t = (ro(p.x) - z.Ax) * z.dx + (ro(p.y) - z.Ay) * z.dy;
        wantFoot = sg(t) > 0 && sg(t - (z.dx * z.dx + z.dy * z.dy)) < 0;
    } else {
        const Rat cx = ro(p.x) - z.Cx, cy = ro(p.y) - z.Cy;
        const Rat Acx = z.Ax - z.Cx, Acy = z.Ay - z.Cy, Bcx = z.Bx - z.Cx, Bcy = z.By - z.Cy;
        wantFoot = !(sg(cx) == 0 && sg(cy) == 0) && sg(cy * Acx - cx * Acy) * z.sigma > 0 && sg(cx * Bcy - cy * Bcx) * z.sigma > 0;
    }
    stages<bool>(10, [&] { return xFootInterior(S, p); }, [&](bool r) { return r == wantFoot; },
                 [&] { return "xFootInterior(" + fmtCurve(S) + ", " + fmtPoint(p) + ")"; });
    const int wantSide = oSign(oc(S), op_);
    const XPoint X = coin(0.7) ? XPoint::at(p) : xpointOf(s);
    stages<int>(10, [&] { return xConditionSign(S, XPoint::at(p)); }, [&](int r) { return r == wantSide; },
                [&] { return "side " + fmtCurve(S) + " " + fmtPoint(p); });
    OP ox;
    if (!oPoint(X, ox))
        return;
    XLen d = lenOf();
    if (degenerate)
        d = XLen{irand(1, 8), -3};
    const OSeg zd = oseg(S, d, s.eps);
    const int wantD = !oInN(zd, ox, false) ? 1 : (oInN(zd, ox, true) ? -1 : 0);
    stages<int>(10, [&] { return xSegmentDistanceCompare(S, X, d, s.eps); }, [&](int r) { return r == wantD; },
                [&] { return "xSegmentDistanceCompare(" + fmtCurve(S) + ", " + fmtX(X) + ", " + std::to_string(d.num) + "*2^" + std::to_string(d.shift) + ")"; });
}

// ---- N1.13: the largest degree, in the inputs (doubles, eps, bulges), of a value the exact
// stage forms, per family, from the formulas of exact.cpp. Degrees of the parts: a Segment
// circle has W 1, G 3, K 4 (a line or Disc: W 0, G 1, K 2; a Bisector K 3, its weight difference
// being data); the points (p, q, den, D)
// are at most (11, 4, 9, 14), reached by the meet of two Segment circles (radical axis g 4, k 5;
// Delta 14), then the foot on a circle (9, 3, 7, 12). One step of the sign rule squares: a sign
// of P + Q sqrt(D) of degree n costs 2n, two radicals 4n.
//
//   X1  Delta of two circles                                        14
//   X2  sign of 2 p - den (lo + hi) + 2 q sqrt D, squared            22
//   X3  |p - v|^2 - eps^2 / 4                                         2
//   X4  a bisector at a point: E den^2, 22, squared                  44
//   X5  |X - Y|^2 - r^2 for two points: 40, two radicals            160
//   X6  as X7 (the meets are X1)                                     80
//   X7  x of two points: p1 d2 - p2 d1, 20, two radicals              80
//   X8  cross of two vectors: 22, two radicals                        88
//   X9  a spoke against a double point: 12, squared                  24
//   X10 the foot of the centre of S on a spoke to a point of degree (11, 4, 9, 14), made
//       rational in its radical (66, 59, 64, 14), in the annulus test: 134, two radicals 536
//   X11 the annulus test at a point (11, 4, 9, 14): 24, two radicals  96
//
// The bits of a value of degree d are at most 1378 d + lc + 32, lc = log2 of its coefficient
// sum (exact.cpp, struct Ex; checked on every value: "bits over 1378 deg + lc + 32", bound 0).
// With lc <= 6 d (checked: "coefficient bits per degree", bound 6) and d >= 2 that is at most
// 1384 d + 32 <= 1400 d: the bound written per family is 1400 bits per degree of the table.
const long long kDegreeBound[11] = {
    /* X1  */ 14,
    /* X2  */ 22,
    /* X3  */ 2,
    /* X4  */ 44,
    /* X5  */ 160,
    /* X6  */ 80,
    /* X7  */ 80,
    /* X8  */ 88,
    /* X9  */ 24,
    /* X10 */ 536,
    /* X11 */ 96,
};
const long long kBitsPerDegree = 1400;

// ---- N1.17: regressions with known answers.

std::string hexOf(double x)
{
    char buf[64];
    std::snprintf(buf, sizeof buf, "%a", x);
    return buf;
}

// xRound of X on one axis is `want` bit for bit, and the oracle agrees in every stage.
void roundIs(const XPoint& X, int axis, double eps, double want, const char* what)
{
    const double r = xRound(X, axis, eps);
    const bool same = (r == want && std::signbit(r) == std::signbit(want)) || (std::isnan(r) && std::isnan(want));
    GUARANTEE("N1.17 X2 roundings of known value wrong", same ? 0.0 : 1.0, 0.0);
    CHECK_MSG(same, std::string("N1.17 ") + what + ": xRound axis " + std::to_string(axis) + " gave " + hexOf(r) +
                        ", want " + hexOf(want));
    OP o;
    if (std::isfinite(want) || std::isinf(want)) {
        CHECK_MSG(oPoint(X, o), std::string("N1.17 ") + what + ": the oracle has no point");
        checkRound(X, o, eps);
    }
}

void regressions()
{
    const double big = std::numeric_limits<double>::max(), inf = std::numeric_limits<double>::infinity();
    // (a) The report: l1 through (0, 0) and (2^250, 2^-1074), l2 horizontal at y; the exact x
    // is y 2^1324: beyond DBL_MAX for y = 1 and y = 2^-300 (2^1024), inside for 2^-900. The
    // kernel gave 4096 2^-1074 for the first two (a walk from 0 that stopped at its guard).
    {
        const double eps = 0x1p218;
        const XCurve l1 = XCurve::segment(pt(0.0, 0.0), pt(0x1p250, 0x1p-1074), 0.0);
        const double ys[3] = {1.0, 0x1p-300, 0x1p-900};
        const double want[3] = {inf, inf, 0x1p424};
        for (int i = 0; i < 3; ++i) {
            const XCurve l2 = XCurve::segment(pt(0.0, ys[i]), pt(0x1p250, ys[i]), 0.0);
            XPoint out[2];
            CHECK(xCurvesMeet(l1, l2, out) == 1);
            roundIs(out[0], 0, eps, want[i], "far meet of the report");
            roundIs(out[0], 1, eps, ys[i] < eps * 0x1p-600 ? 0.0 : ys[i], "far meet of the report");
            const XPoint mirrored = XPoint::meet(XCurve::segment(pt(0.0, 0.0), pt(-0x1p250, 0x1p-1074), 0.0), l2, 0);
            roundIs(mirrored, 0, eps, -want[i], "far meet of the report, mirrored");
        }
    }
    // (b) The top of the doubles: x = c bx / sl exactly.
    {
        const double bx = (0x1p27 + 1.0) * 0x1p222, sl = 0x1p-1074, c = (0x1p27 - 1.0) * 0x1p-326;
        struct Row {
            double c, want;
            const char* what;
        };
        const Row rows[] = {
            {c, inf, "x = DBL_MAX + 2^970, the tie, goes to infinity"},
            {std::nextafter(c, HUGE_VAL), inf, "x just above DBL_MAX + 2^970"},
            // c less one unit (2^-352): x = DBL_MAX - 2^970 - 2^944, just below the midpoint of
            // DBL_MAX and the double before it.
            {std::nextafter(c, 0.0), std::nextafter(big, 0.0), "x just below DBL_MAX - 2^970"},
            {0.5 * c, 0x1p1023, "x = 2^1023 - 2^969, a tie that goes to the even 2^1023"},
            {-c, -inf, "x = -(DBL_MAX + 2^970)"},
        };
        for (const Row& r : rows) {
            const XCurve l1 = XCurve::segment(pt(0.0, 0.0), pt(bx, sl), 0.0);
            const XCurve l2 = XCurve::segment(pt(-1.0, r.c), pt(1.0, r.c), 0.0);
            roundIs(XPoint::meet(l1, l2, 0), 0, 1.0, r.want, r.what);
        }
        // x = DBL_MAX exactly: 2^53 - 1 = 441650591 * 20394401.
        const XCurve l1 = XCurve::segment(pt(0.0, 0.0), pt(20394401.0 * 0x1p200, 0x1p-1074), 0.0);
        const double y = 441650591.0 * 0x1p-303;
        const XCurve l2 = XCurve::segment(pt(-1.0, y), pt(1.0, y), 0.0);
        roundIs(XPoint::meet(l1, l2, 0), 0, 1.0, big, "x = DBL_MAX exactly");
        roundIs(XPoint::meet(l2, l1, 0), 0, 1.0, big, "x = DBL_MAX exactly, the curves swapped");
    }
    // (c) A non-finite input (outside every domain) returns at once (it looped in the exact
    // stage: the integer of an infinity).
    {
        const double nan = std::numeric_limits<double>::quiet_NaN();
        const int b = xBelow(XPrim::spoke(pt(0.0, 0.0), XPoint::at(pt(1.0, 1.0))), pt(0.5, -inf));
        CHECK(b >= -1 && b <= 1);
        const XCurve S = XCurve::segment(pt(0x1p+174, -0x1.8p+178), pt(0x1.8p+178, -0x1.ep+178), -0x1p-1074);
        (void)xFootInterior(S, pt(inf, inf));
        (void)xSegmentDistanceCompare(S, XPoint::at(pt(nan, 0.0)), XLen{1, 0}, 1.0);
        roundIs(XPoint::at(pt(inf, 0.0)), 0, 1.0, nan, "a non-finite point");
        XPoint out[2];
        CHECK(xCurvesMeet(XCurve::segment(pt(0.0, 0.0), pt(inf, 1.0), 0.0), XCurve::segment(pt(0.0, 1.0), pt(1.0, 0.0), 0.0), out) == 0);
        GUARANTEE("N1.17 non-finite inputs that did not return", 0.0, 0.0);
    }
    // (d) A Segment of length 0 is the point a for the distance (the kernel gave 0 whatever the
    // distance: its zones were empty) and has no interior.
    for (const double bulge : {0.0, 0.5, -1.0}) {
        const XCurve z = XCurve::segment(pt(1.0, 1.0), pt(1.0, 1.0), bulge);
        struct Row {
            XPoint X;
            XLen d;
            double eps;
            int want;
        };
        const Row rows[] = {
            {XPoint::at(pt(0.0, 0.0)), XLen{1, 0}, 1.0, 1},        // sqrt 2 > 1
            {XPoint::at(pt(0.0, 0.0)), XLen{3, -1}, 1.0, -1},      // sqrt 2 < 3/2
            {XPoint::at(pt(-2.0, -3.0)), XLen{5, 0}, 1.0, 0},       // 5 = 5
            {XPoint::at(pt(1.0, 1.0)), XLen{1, -4}, 1.0, -1},
        };
        for (const Row& r : rows) {
            stages<int>(10, [&] { return xSegmentDistanceCompare(z, r.X, r.d, r.eps); }, [&](int v) { return v == r.want; },
                        [&] { return "N1.17 length-0 segment, bulge " + hexOf(bulge) + ", point " + fmtX(r.X); });
            const int v = xSegmentDistanceCompare(z, r.X, r.d, r.eps);
            GUARANTEE("N1.17 distances to a segment of length 0 wrong", v == r.want ? 0.0 : 1.0, 0.0);
        }
        CHECK(!xFootInterior(z, pt(0.0, 0.0)));
        CHECK(!xFootInterior(z, pt(1.0, 1.0)));
    }
    // (e) X10 of an Arc primitive with bulge 0, a line segment: only the segment counts (the
    // kernel took every point of its line on the chord's "arc side", so a zone line met far
    // beyond the ends made it outside).
    {
        struct Row {
            XCurve S;
            XLen R;
            XCurve prim;
            bool want;
        };
        const Row rows[] = {
            {XCurve::segment(pt(0.0, 0.0), pt(1.0, 0.0), 0.0), XLen{1, 0},
             XCurve::segment(pt(0.4, -0.5), pt(0.5, 0.5), 0.0), true},
            {XCurve::segment(pt(0.0, 0.0), pt(1.0, 0.0), 0.0), XLen{1, 0},
             XCurve::segment(pt(0.5, 0.5), pt(0.4, -0.5), 0.0), true},
            {XCurve::segment(pt(0.0, 0.0), pt(2.0, 0.0), 1.0), XLen{1, -1},
             XCurve::segment(pt(1.0, -1.2), pt(1.05, -0.8), 0.0), true},
            {XCurve::segment(pt(0.0, 0.0), pt(1.0, 0.0), 0.0), XLen{1, 0},
             XCurve::segment(pt(0.4, -0.5), pt(0.5, 2.0), 0.0), false},
            {XCurve::segment(pt(0.0, 0.0), pt(1.0, 0.0), 0.0), XLen{1, 0},
             XCurve::segment(pt(0.25, 0.5), pt(0.25, 0.5), 0.0), true},
        };
        int wrong = 0;
        for (const Row& r : rows) {
            const XPrim P = XPrim::arcOf(r.prim);
            stages<bool>(9, [&] { return xInside(P, r.S, r.R, 1.0); }, [&](bool v) { return v == r.want; },
                         [&] { return "N1.17 xInside(arc " + fmtCurve(r.prim) + ", " + fmtCurve(r.S) + ")"; });
            if (xInside(P, r.S, r.R, 1.0) != r.want)
                ++wrong;
            // The same segment as a spoke answers the same.
            CHECK(xInside(XPrim::spoke(r.prim.a, XPoint::at(r.prim.b)), r.S, r.R, 1.0) == r.want ||
                  (r.prim.a.x == r.prim.b.x && r.prim.a.y == r.prim.b.y));
        }
        GUARANTEE("N1.17 X10 of bulge-0 Arc primitives wrong", static_cast<double>(wrong), 0.0);
    }
    // (f) X9 of an Arc primitive (it returned 0, "on the primitive", for every point).
    {
        struct Row {
            XCurve arc;
            Point y;
            int want;
        };
        // The circle of radius 5 about the origin ((3, 4) is on it).
        const XCurve upper = XCurve::segment(pt(-5.0, 0.0), pt(5.0, 0.0), -1.0);  // clockwise: the upper half
        const XCurve lower = XCurve::segment(pt(-5.0, 0.0), pt(5.0, 0.0), 1.0);   // counter-clockwise: lower
        const XCurve upperRev = XCurve::segment(pt(5.0, 0.0), pt(-5.0, 0.0), 1.0); // the upper half again
        const XCurve line = XCurve::segment(pt(0.0, 0.0), pt(2.0, 2.0), 0.0);
        const Row rows[] = {
            {upper, pt(0.0, 10.0), 1},    {upper, pt(0.0, 2.5), -1},    {upper, pt(0.0, 5.0), 0},
            {upper, pt(3.0, 4.0), 0},     {upper, pt(3.0, 0.0), -1},    {lower, pt(0.0, -2.5), 1},
            {lower, pt(0.0, -10.0), -1},  {lower, pt(-3.0, -4.0), 0},   {upperRev, pt(0.0, 10.0), 1},
            {upperRev, pt(0.0, 2.5), -1}, {line, pt(1.0, 3.0), 1},      {line, pt(1.0, 0.0), -1},
            {line, pt(1.0, 1.0), 0},
        };
        int wrong = 0;
        for (const Row& r : rows) {
            const XPrim P = XPrim::arcOf(r.arc);
            stages<int>(8, [&] { return xBelow(P, r.y); }, [&](int v) { return v == r.want; },
                        [&] { return "N1.17 xBelow(arc " + fmtCurve(r.arc) + ", " + fmtPoint(r.y) + ")"; });
            if (xBelow(P, r.y) != r.want)
                ++wrong;
        }
        GUARANTEE("N1.17 X9 of Arc primitives wrong", static_cast<double>(wrong), 0.0);
    }
    // (g) A bisector's weight difference of 2^53 or more, and one that overflows int64: taken
    // exactly. E = 2x - 1 - (ja - jb) eps^2 2^-96.
    {
        struct Row {
            std::int64_t ja, jb;
            double eps, x;
            int want;
        };
        const std::int64_t big53 = (std::int64_t(1) << 53) + 1;
        const std::int64_t mx = std::numeric_limits<std::int64_t>::max(), mn = std::numeric_limits<std::int64_t>::min();
        const Row rows[] = {
            {big53, 0, 0x1p24, 16.5, -1},             // 32 - 1 - (2^53 + 1) 2^-48 = -2^-48
            {0, -big53, 0x1p24, 16.5, -1},
            {big53 - 2, 0, 0x1p24, 16.5, 1},          // 2^-48
            {mx, mn, 1.0, 0.5, -1},                   // -(2^64 - 1) 2^-96
            {mx, mn, 1.0, 0.5 + 0x1p-33, 1},          // 2^-32 - (2^64 - 1) 2^-96 = 2^-96
            {mn, mx, 1.0, 0.5 - 0x1p-33, -1},         // -2^-32 + (2^64 - 1) 2^-96 = -2^-96
            {mn, mn, 1.0, 0.5, 0},
        };
        int wrong = 0;
        for (const Row& r : rows) {
            const XCurve b = XCurve::bisector(pt(0.0, 0.0), r.ja, pt(1.0, 0.0), r.jb, r.eps);
            const XPoint X = XPoint::at(pt(r.x, 0.0));
            stages<int>(3, [&] { return xConditionSign(b, X); }, [&](int v) { return v == r.want; },
                        [&] { return "N1.17 bisector weights " + std::to_string(r.ja) + " " + std::to_string(r.jb); });
            if (xConditionSign(b, X) != r.want)
                ++wrong;
        }
        GUARANTEE("N1.17 X4 of bisectors with large weights wrong", static_cast<double>(wrong), 0.0);
    }
    // (h) The centre of an arc is at distance r from it: farther than, at, and nearer than R for
    // R below, equal to and above r. The kernel and the oracle are both held to it.
    for (const double scale : {1.0, 0x1p100}) {
        for (const double bulge : {-1.0, 1.0}) {
            const XCurve half = XCurve::segment(pt(0.0, 0.0), pt(0.0, -scale), bulge);     // r = scale / 2
            const XPoint centre = XPoint::at(pt(0.0, -0.5 * scale));
            for (int k = -2; k <= 2; ++k) {
                const double eps = std::ldexp(scale, k - 1);
                const XLen d{1, 0};
                const int want = k < 0 ? 1 : (k > 0 ? -1 : 0);
                stages<int>(10, [&] { return xSegmentDistanceCompare(half, centre, d, eps); }, [&](int v) { return v == want; },
                            [&] { return "N1.17 distance of the centre, " + fmtCurve(half) + ", R = " + hexOf(eps); });
                OP o;
                CHECK(oPoint(centre, o));
                const OSeg z = oseg(half, d, eps);
                CHECK((!oInN(z, o, false) ? 1 : (oInN(z, o, true) ? -1 : 0)) == want);
            }
        }
    }
}

// ---- N1.18: the filters of the speed pass h3.

// The decisions of the exact stage that one call with all stages makes.
template <class F> long long exactDecisionsOf(F call)
{
    long long before = 0, after = 0;
    for (int k = 0; k < 11; ++k)
        before += xKernelStats()[k].exact;
    (void)call();
    for (int k = 0; k < 11; ++k)
        after += xKernelStats()[k].exact;
    return after - before;
}

// Predicates the exact stage decided before pass h3 and the filters decide since, each run
// stage by stage against the oracle (as N1.1 to N1.11: every answer a stage gives is the
// oracle's) and once with all stages, which must not reach the exact stage:
//   a. X7, a point given twice: the meets of an arc and a line, the foot of a point on an
//      arc: equal, decided without arithmetic;
//   b. X7, two points of an arc piece in one quarter within 2^-30 of its leftmost or rightmost
//      point: x differs there by about 2^-60 of the radius, y by 2^-30;
//   c. X10, spokes from a point exactly on the circle of an arc S (its side of the circle is 0)
//      and from a point exactly on the normal of a line S at an end (its side of the zones is 0),
//      which the filters cannot decide, and where the answer does not depend on them.
void h3Filters(int rounds)
{
    std::mt19937_64 r(20261212);
    auto uni = [&r] { return static_cast<double>(r() >> 11) * 0x1p-53; };
    auto irand = [&r](int lo, int hi) { return lo + static_cast<int>(r() % static_cast<std::uint64_t>(hi - lo + 1)); };
    long long exactA = 0, exactB = 0, exactC = 0;
    long casesA = 0, casesB = 0, casesC = 0, wrong = 0;
    for (int it = 0; it < rounds; ++it) {
        const double g = 0x1p-13;   // eps / 8 for eps = 2^-10
        const double eps = 0x1p-10;
        const double cx = g * irand(-80000, 80000), cy = g * irand(-80000, 80000);
        const double rad = g * irand(64, 80000);
        const int h = irand(0, 1) == 0 ? 1 : -1;
        // A half circle about (cx, cy): its centre is exactly (cx, cy).
        const XCurve C = XCurve::segment(pt(cx - rad, cy), pt(cx + rad, cy), irand(0, 1) == 0 ? 1.0 : -1.0);
        XPiece P;
        P.curve = C;
        P.half = static_cast<std::int8_t>(h);
        P.s = XPoint::extreme(C, -1);
        P.e = XPoint::extreme(C, 1);
        auto run7 = [&](const XPoint& A, const XPoint& B, long long& ex) {
            OP a, b;
            if (!oPoint(A, a) || !oPoint(B, b))
                return;
            const int want = oPosition(P, a, b);
            stages<int>(6, [&] { return xComparePosition(P, A, B); }, [&](int v) { return v == want; },
                        [&] { return "N1.18 xComparePosition(" + fmtPiece(P) + ", " + fmtX(A) + ", " + fmtX(B) + ")"; });
            ex += exactDecisionsOf([&] { return xComparePosition(P, A, B); });
            if (xComparePosition(P, A, B) != want)
                ++wrong;
        };
        // a.
        {
            const XCurve L = XCurve::segment(pt(cx - 2.0 * rad, cy + h * rad * (0.25 + 0.5 * uni())),
                                             pt(cx + 2.0 * rad, cy + h * rad * (0.25 + 0.5 * uni())), 0.0);
            const XPoint M = XPoint::meet(C, L, irand(0, 1));
            run7(M, M, exactA);
            const XPoint F = XPoint::foot(C, pt(cx + rad * (uni() - 0.5), cy + h * 3.0 * rad), 1);
            run7(F, F, exactA);
            casesA += 2;
        }
        // b.
        {
            const int side = irand(0, 1) == 0 ? 1 : -1;
            const double d1 = std::ldexp(1.0 + uni(), -irand(30, 40)), d2 = std::ldexp(1.0 + uni(), -irand(30, 40));
            if (d1 != d2) {
                const XPoint A = XPoint::foot(C, pt(cx + side * 2.0 * rad, cy + h * d1 * rad), 1);
                const XPoint B = XPoint::foot(C, pt(cx + side * 2.0 * rad, cy + h * d2 * rad), 1);
                run7(A, B, exactB);
                ++casesB;
            }
        }
        // c.
        {
            const XLen R{1, 2};   // 4 eps
            const double across = g * irand(1, 12) * (irand(0, 1) == 0 ? 1 : -1), along = g * irand(-12, 12);
            XCurve S;
            Point v, b;
            bool arc = irand(0, 1) == 0;
            if (arc) {
                // A half circle of radius 5 m eps / 8 and a point exactly on its circle, (3, 4) m
                // eps / 8 or (4, 3) m eps / 8 from the centre (on the arc or on the other half):
                // its side of the circle is 0, which the filters cannot decide.
                const int m = irand(4, 4000);
                const double R5 = 5.0 * m * g;
                S = XCurve::segment(pt(cx - R5, cy), pt(cx + R5, cy), irand(0, 1) == 0 ? 1.0 : -1.0);
                const bool swap = irand(0, 1) == 0;
                const double ux = (swap ? 4.0 : 3.0) * m * g * (irand(0, 1) == 0 ? 1 : -1);
                const double uy = (swap ? 3.0 : 4.0) * m * g * (irand(0, 1) == 0 ? 1 : -1);
                v = pt(cx + ux, cy + uy);
                b = pt(v.x + along, v.y + across);
            } else {
                // A line and a point on the normal at an end, k eps / 8 from it (k != 32: not at R),
                // and the spoke from it to a point off the normal (not at R from the line).
                const double len = g * irand(8, 8000);
                S = XCurve::segment(pt(cx, cy), pt(cx + len, cy), 0.0);
                const int k = irand(1, 40);
                const double o = irand(0, 1) == 0 ? 1.0 : -1.0;
                if (k == 32 || k + static_cast<int>(along / g) == 32)
                    continue;
                v = pt(cx, cy + o * g * k);
                b = pt(v.x - across, v.y + o * along);
            }
            const XPrim Q = XPrim::spoke(v, XPoint::at(b));
            const OSeg z = oseg(S, R, eps);
            const bool want = oInside(Q, z, nullptr);
            stages<bool>(9, [&] { return xInside(Q, S, R, eps); }, [&](bool w) { return w == want; }, [&] {
                return "N1.18 xInside(spoke " + fmtPoint(Q.v) + " " + fmtX(Q.b) + ", " + fmtCurve(S) + ", 1*2^2)";
            });
            exactC += exactDecisionsOf([&] { return xInside(Q, S, R, eps); });
            if (xInside(Q, S, R, eps) != want)
                ++wrong;
            ++casesC;
        }
    }
    std::printf("N1.18: %ld points given twice (X7), %ld pairs near x-extremes (X7), %ld spokes on zone sides (X10); "
                "exact-stage decisions %lld, %lld, %lld\n",
                casesA, casesB, casesC, exactA, exactB, exactC);
    GUARANTEE("N1.18 wrong answers", static_cast<double>(wrong), 0.0);
    GUARANTEE("N1.18a X7 of a point given twice: decisions of the exact stage", static_cast<double>(exactA), 0.0);
    GUARANTEE("N1.18b X7 near the x-extremes of an arc: decisions of the exact stage", static_cast<double>(exactB), 0.0);
    // c: a few spokes keep a degenerate critical point (a spoke parallel to the line, a meet at
    // its end), which only the exact stage decides; the filters keep the rest from it.
    GUARANTEE("N1.18c X10 on the sides of the zones: share of the spokes the exact stage decided",
              static_cast<double>(exactC) / static_cast<double>(std::max(1L, casesC)), 0.01);
}

// ---- N1.21: the identities of X7.
//
//   a. the extreme branch (extremeAxisSign): a half circle about an exact centre, its piece from
//      its leftmost to its rightmost point (as buildClasses cuts a class), and points of its circle
//      by their descriptions: its meets with horizontal lines through the centre (the extremes
//      themselves, y = cy) and one to four units in the last place of cy off it, with random
//      lines, and with small discs about doubles next to an extreme (the meets of a cell's disc);
//      each against both ends and the ends against each other, by X7 (xComparePosition, both
//      forms) and by xOnPiece, every stage against the oracle; and double points one unit in the
//      last place off an extreme (off the circle, outside the domain of X7, where no identity may
//      answer) against the ends and the meets, the same with the identities on and off;
//   b. the mirrored bisectors (mirroredBisectorMeet): a line or an arc and the power bisector of
//      two vertices within 2 rho of it, given as Bisector(v, u) and as Bisector(u, v), every pair
//      of their meets compared by X7, every stage against the oracle;
//   c. mirrored bisectors that miss the piece's curve (a bisector beyond the circle, or parallel
//      to the line): the meets do not exist, and X7 counts a kernel error with the identities on
//      as it does with them off.
// Each answer is also asked with the identities off (setKernelIdentityShortcutsForTest(false)):
// the same answer. Reported: the calls of each branch and the decisions of the exact stage.
void identityBranches(int rounds)
{
    std::mt19937_64 r(20261216);
    auto uni = [&r] { return static_cast<double>(r() >> 11) * 0x1p-53; };
    auto irand = [&r](int lo, int hi) { return lo + static_cast<int>(r() % static_cast<std::uint64_t>(hi - lo + 1)); };
    long casesA = 0, casesB = 0, casesC = 0, casesOff = 0, wrong = 0, offDiffers = 0, missDiffers = 0;
    long long exactA = 0, exactB = 0, exactAoff = 0, exactBoff = 0;
    auto run7 = [&](const XPiece& P, const XPoint& A, const XPoint& B, long long& ex, long long& exOff, const char* tag) {
        OP a, b;
        if (!oPoint(A, a) || !oPoint(B, b))
            return;
        const int want = oPosition(P, a, b);
        stages<int>(6, [&] { return xComparePosition(P, A, B); }, [&](int v) { return v == want; },
                    [&] { return std::string("N1.21") + tag + " xComparePosition(" + fmtPiece(P) + ", " + fmtX(A) + ", " + fmtX(B) + ")"; });
        ex += exactDecisionsOf([&] { return xComparePosition(P, A, B); });
        const int got = xComparePosition(P, A, B);
        OP s, e;
        oPoint(P.s, s);
        oPoint(P.e, e);
        const int dir = sg(keyOf(e, pieceAxisO(P)) - keyOf(s, pieceAxisO(P)));
        const int gotDir = xComparePosition(P, A, B, dir);
        if (got != want || gotDir != want || xPieceDirection(P) != dir)
            ++wrong;
        setKernelIdentityShortcutsForTest(false);
        exOff += exactDecisionsOf([&] { return xComparePosition(P, A, B); });
        if (xComparePosition(P, A, B) != got)
            ++offDiffers;
        setKernelIdentityShortcutsForTest(true);
    };
    auto runOn = [&](const XPiece& P, const XPoint& A) {
        OP a;
        if (!oPoint(A, a))
            return;
        const bool want = oOnPiece(P, a);
        stages<bool>(6, [&] { return xOnPiece(P, A); }, [&](bool v) { return v == want; },
                     [&] { return "N1.21a xOnPiece(" + fmtPiece(P) + ", " + fmtX(A) + ")"; });
        if (xOnPiece(P, A) != want)
            ++wrong;
    };
    for (int it = 0; it < rounds; ++it) {
        const double g = 0x1p-13;
        const double eps = 0x1p-10;
        // Far from the origin in some rounds, where an ulp of cy is far above the local scale.
        const double far = irand(0, 3) == 0 ? std::ldexp(1.0, irand(4, 30)) : 0.0;
        const double cx = far + g * irand(-80000, 80000), cy = far + g * irand(-80000, 80000);
        const double rad = g * irand(64, 80000);
        const int h = irand(0, 1) == 0 ? 1 : -1;
        // a.
        {
            const XCurve C = XCurve::segment(pt(cx - rad, cy), pt(cx + rad, cy), irand(0, 1) == 0 ? 1.0 : -1.0);
            XPiece P;
            P.curve = C;
            P.half = static_cast<std::int8_t>(h);
            const bool flip = irand(0, 1) == 0;
            P.s = XPoint::extreme(C, flip ? 1 : -1);
            P.e = XPoint::extreme(C, flip ? -1 : 1);
            std::vector<XPoint> pts;
            const double ulp = std::ldexp(1.0, std::ilogb(std::fabs(cy) + 1e-300) - 52);
            const int k = irand(-4, 4);
            const double y = (k == 0 || cy == 0.0) ? cy : cy + k * ulp;
            const XCurve H = XCurve::segment(pt(cx - 2.0 * rad, y), pt(cx + 2.0 * rad, y), 0.0);
            for (int i = 0; i < 2; ++i)
                pts.push_back(XPoint::meet(C, H, i));
            const XCurve L = XCurve::segment(pt(cx - 2.0 * rad, cy + rad * (uni() - 0.5)), pt(cx + 2.0 * rad, cy + rad * (uni() - 0.5)), 0.0);
            for (int i = 0; i < 2; ++i)
                pts.push_back(XPoint::meet(C, L, i));
            const int side = irand(0, 1) == 0 ? 1 : -1;
            const Point v = pt(cx + side * rad + g * irand(-3, 3), cy + g * irand(-3, 3));
            const XCurve D = XCurve::disc(v, XLen{11, -4}, eps);
            for (int i = 0; i < 2; ++i)
                pts.push_back(XPoint::meet(C, D, i));
            pts.push_back(P.s);
            pts.push_back(P.e);
            for (const XPoint& A : pts) {
                run7(P, A, P.s, exactA, exactAoff, "a");
                run7(P, P.e, A, exactA, exactAoff, "a");
                runOn(P, A);
                casesA += 2;
            }
            // Doubles next to the extremes, off the circle: outside the domain of X7 (points of the
            // piece), so no answer is checked against the oracle, but the identities must not fire
            // there: the same answer and the same kernel errors with them on and off.
            for (const double sx : {-1.0, 1.0}) {
                const double ex = cx + sx * rad;
                for (const Point q : {pt(std::nextafter(ex, 1e300), cy), pt(std::nextafter(ex, -1e300), cy),
                                      pt(ex, std::nextafter(cy, 1e300)), pt(ex, std::nextafter(cy, -1e300))}) {
                    const XPoint A = XPoint::at(q);
                    const XPoint others[] = {P.s, P.e, XPoint::meet(C, H, 0), XPoint::meet(C, H, 1)};
                    for (const XPoint& B : others) {
                        const long long e0 = xKernelErrors();
                        const int on = xComparePosition(P, A, B), onRev = xComparePosition(P, B, A);
                        const long long e1 = xKernelErrors();
                        setKernelIdentityShortcutsForTest(false);
                        const int off = xComparePosition(P, A, B), offRev = xComparePosition(P, B, A);
                        const long long e2 = xKernelErrors();
                        setKernelIdentityShortcutsForTest(true);
                        if (on != off || onRev != offRev || e1 - e0 != e2 - e1)
                            ++offDiffers;
                        ++casesOff;
                    }
                }
            }
        }
        // b.
        {
            XPiece P;
            const bool arc = irand(0, 1) == 0;
            const Point a0 = pt(cx - rad, cy + g * irand(-40, 40)), b0 = pt(cx + rad, cy + g * irand(-40, 40));
            P.curve = XCurve::segment(a0, b0, arc ? (irand(0, 1) == 0 ? 1.0 : -1.0) * uni() : 0.0);
            P.half = 0;
            P.s = XPoint::at(a0);
            P.e = XPoint::at(b0);
            if (arc) {
                // One half of the arc's circle, between its own extremes, as a noding piece.
                P.half = static_cast<std::int8_t>(h);
                P.s = XPoint::extreme(P.curve, -1);
                P.e = XPoint::extreme(P.curve, 1);
            }
            // Two vertices on either side of the curve near a point of it, within 2 rho of each other.
            const double t = uni();
            const Point m = pt(a0.x + t * (b0.x - a0.x), a0.y + t * (b0.y - a0.y));
            const Point v = pt(m.x + g * irand(-6, 6), m.y + g * irand(1, 5));
            const Point u = pt(m.x + g * irand(-6, 6), m.y - g * irand(1, 5));
            const std::int64_t jv = irand(0, 3), ju = irand(0, 3);
            const XCurve B1 = XCurve::bisector(v, jv, u, ju, eps), B2 = XCurve::bisector(u, ju, v, jv, eps);
            for (int i = 0; i < 2; ++i)
                for (int j = 0; j < 2; ++j) {
                    run7(P, XPoint::meet(P.curve, B1, i), XPoint::meet(P.curve, B2, j), exactB, exactBoff, "b");
                    ++casesB;
                }
        }
        // c.
        {
            XPiece P;
            const bool arc = irand(0, 1) == 0;
            const Point a0 = pt(cx - rad, cy), b0 = pt(cx + rad, cy);
            P.curve = XCurve::segment(a0, b0, arc ? (irand(0, 1) == 0 ? 1.0 : -1.0) : 0.0);
            P.half = 0;
            P.s = XPoint::at(a0);
            P.e = XPoint::at(b0);
            if (arc) {
                P.half = static_cast<std::int8_t>(h);
                P.s = XPoint::extreme(P.curve, -1);
                P.e = XPoint::extreme(P.curve, 1);
            }
            // v and u one above the other: their bisector is horizontal, parallel to the line, and
            // beyond the circle where they are more than its radius above it.
            const double x = cx + g * irand(-40, 40), y = cy + (arc ? 3.0 * rad : g * (irand(0, 1) == 0 ? 1 : -1) * irand(41, 80));
            const Point v = pt(x, y + g * irand(1, 5)), u = pt(x, y - g * irand(1, 5));
            const std::int64_t jv = irand(0, 3), ju = irand(0, 3);
            const XCurve B1 = XCurve::bisector(v, jv, u, ju, eps), B2 = XCurve::bisector(u, ju, v, jv, eps);
            for (int i = 0; i < 2; ++i)
                for (int j = 0; j < 2; ++j) {
                    const XPoint A = XPoint::meet(P.curve, B1, i), B = XPoint::meet(P.curve, B2, j);
                    const long long e0 = xKernelErrors();
                    const int on = xComparePosition(P, A, B);
                    const long long e1 = xKernelErrors();
                    setKernelIdentityShortcutsForTest(false);
                    const int off = xComparePosition(P, A, B);
                    const long long e2 = xKernelErrors();
                    setKernelIdentityShortcutsForTest(true);
                    if (on != off || e1 - e0 != e2 - e1 || e1 - e0 == 0)
                        ++missDiffers;
                    ++casesC;
                }
        }
    }
    std::printf("N1.21: %ld comparisons with an extreme (a), %ld of mirrored bisector meets (b); exact-stage decisions with "
                "the identities %lld, %lld, without %lld, %lld\n",
                casesA, casesB, exactA, exactB, exactAoff, exactBoff);
    GUARANTEE("N1.21 wrong answers", static_cast<double>(wrong), 0.0);
    GUARANTEE("N1.21 answers that differ with the identities off", static_cast<double>(offDiffers), 0.0);
    GUARANTEE("N1.21c meets that do not exist: answers or kernel errors that differ from the identities off",
              static_cast<double>(missDiffers), 0.0);
    std::printf("N1.21c: %ld comparisons of mirrored meets that do not exist; %ld of doubles off the circle\n", casesC,
                casesOff);
    CHECK_MSG(exactA < exactAoff && exactB < exactBoff, "N1.21: the identities took no decision from the exact stage");
}

// ---- N1.19: the meets of the speed pass h3.

// The decisions of stage 1 and of the exact stage that one call with all stages makes.
template <class F> long long lateDecisionsOf(F call)
{
    long long before = 0, after = 0;
    for (int k = 0; k < 11; ++k)
        before += xKernelStats()[k].stage1 + xKernelStats()[k].exact;
    (void)call();
    for (int k = 0; k < 11; ++k)
        after += xKernelStats()[k].stage1 + xKernelStats()[k].exact;
    return after - before;
}

// The meets the noding and the extraction of an offset make most, at the scale of bird1 (eps 2^-28,
// coordinates up to 5 away from the origin). Every call runs stage by stage against the oracle
// (the number of meets; every meet, in the oracle's order, through its rounding X2 and its side of
// a random curve; the angles at a joint X8: as N1.1 to N1.14), and once with all stages, counting
// the decisions that stage 0 left to stage 1 or the exact stage:
//   a. a line and an arc with a stored point T in common, an end of both (T and the second
//      meet as rational points; their roundings, with the flush test in the frame of the
//      filters);
//   b. a line and a disc of radius 11/16 eps centred at an end of it (c +- rho u / |u|);
//   c. an arc and a disc of radius 11/16 eps centred at an end of the arc or next to its middle,
//      as at a joint of the cells (the radical axis met with the small circle), and the
//      angle at the centre between a meet of the arc and a meet of a line from the centre.
// The runs are those of the seed of the test, so the shares are the same on every run: (a
// roundings) 0.98, (b) 0.08, (c roundings) 2.24 and (c meets and sides) 0.74; without the
// shortcuts for these forms they are 1.97, 1.50, 2.75 and 0.87. Each bound lies between. (The angles at the
// joint, X8, compare points with two different radicals, which stage 0 leaves to stage 1 either
// way: checked against the oracle, their share printed.)
void h3Meets(int rounds)
{
    // Its own stream (the shares below are those of this seed), the others' left as they were.
    const auto saved = g_rng;
    g_rng.seed(20261212);
    const double eps = 0x1p-28;
    const XLen rho{11, -4};
    long long roundLate[3] = {}, roundCalls[3] = {}, otherLate[3] = {}, otherCalls[3] = {};
    long long angleLate = 0, angleCalls = 0;
    long pairs[3] = {};
    auto coordinate = [] { return (uni01() - 0.5) * 10.0; };
    auto direction = [](double len) {
        const double a = uni01() * 6.283185307179586;
        return pt(len * std::cos(a), len * std::sin(a));
    };
    // One pair: its meets (returned in out, with their oracle points), checked and counted.
    auto run = [&](const XCurve& c1, const XCurve& c2, int kind, XPoint* out, std::vector<OP>& pts) -> int {
        pts.clear();
        const int n = oMeetX(c1, c2, pts);
        ++pairs[kind];
        stages<int>(0, [&] { return xCurvesMeet(c1, c2, out); }, [&](int k) { return k == n; },
                    [&] { return "N1.19 xCurvesMeet(" + fmtCurve(c1) + ", " + fmtCurve(c2) + ") oracle " + std::to_string(n); });
        otherLate[kind] += lateDecisionsOf([&] { return xCurvesMeet(c1, c2, out); });
        ++otherCalls[kind];
        const int k = xCurvesMeet(c1, c2, out);
        if (k != n)
            return 0;
        for (int i = 0; i < n; ++i) {
            const OP& o = pts[static_cast<std::size_t>(i)];
            checkRound(out[i], o, eps);
            for (int axis = 0; axis < 2; ++axis) {
                roundLate[kind] += lateDecisionsOf([&] { return xRound(out[i], axis, eps); });
                ++roundCalls[kind];
            }
            const XCurve t = XCurve::segment(pt(coordinate(), coordinate()), pt(coordinate(), coordinate()), coin(0.5) ? 0.0 : uni01() - 0.5);
            const int want = oSign(oc(t), o);
            stages<int>(0, [&] { return xConditionSign(t, out[i]); }, [&](int v) { return v == want; },
                        [&] { return "N1.19 side of meet " + std::to_string(i) + " " + fmtCurve(c1) + " " + fmtCurve(c2) + " against " + fmtCurve(t); });
            otherLate[kind] += lateDecisionsOf([&] { return xConditionSign(t, out[i]); });
            ++otherCalls[kind];
        }
        return n;
    };
    XPoint out[2], lout[2];
    std::vector<OP> pts, lpts;
    for (int it = 0; it < rounds; ++it) {
        const Point T = pt(coordinate(), coordinate());
        // a.
        {
            const Point d = direction(0.01 + 5.0 * uni01());
            const Point B = pt(T.x + d.x, T.y + d.y);
            const double bulge = (coin(0.5) ? 1.0 : -1.0) * (0.05 + 0.9 * uni01());
            const XCurve A = coin(0.5) ? XCurve::segment(T, B, bulge) : XCurve::segment(B, T, -bulge);
            const Point e = direction(0.01 + 5.0 * uni01());
            const Point C = pt(T.x + e.x, T.y + e.y);
            const XCurve L = coin(0.5) ? XCurve::segment(T, C, 0.0) : XCurve::segment(C, T, 0.0);
            if (coin(0.5))
                run(L, A, 0, out, pts);
            else
                run(A, L, 0, out, pts);
        }
        // b.
        {
            const Point e = direction(0.001 + 5.0 * uni01());
            const Point C = pt(T.x + e.x, T.y + e.y);
            const XCurve L = XCurve::segment(T, C, 0.0);
            const XCurve D = XCurve::disc(coin(0.5) ? T : C, rho, eps);
            if (coin(0.5))
                run(L, D, 1, out, pts);
            else
                run(D, L, 1, out, pts);
        }
        // c.
        {
            const Point d = direction(0.01 + 5.0 * uni01());
            const Point B = pt(T.x + d.x, T.y + d.y);
            const double bulge = (coin(0.5) ? 1.0 : -1.0) * (0.05 + 0.9 * uni01());
            const XCurve A = XCurve::segment(T, B, bulge);
            Point v = coin(0.5) ? T : B;
            if (coin(0.5)) {
                // Next to the middle of the arc: its apex in doubles (within a few ulps of it).
                v = pt((T.x + B.x) / 2.0 + bulge * d.y / 2.0, (T.y + B.y) / 2.0 - bulge * d.x / 2.0);
            }
            const XCurve D = XCurve::disc(v, rho, eps);
            const int n = coin(0.5) ? run(A, D, 2, out, pts) : run(D, A, 2, out, pts);
            // The joint at v: a meet of the arc against a meet of a line from v with the disc.
            const Point e = direction(0.01 + 5.0 * uni01());
            const XCurve L = XCurve::segment(v, pt(v.x + e.x, v.y + e.y), 0.0);
            const int m = run(L, D, 1, lout, lpts);
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < m; ++j) {
                    const OP& o1 = pts[static_cast<std::size_t>(i)];
                    const OP& o2 = lpts[static_cast<std::size_t>(j)];
                    const int want = oAngle(v, o1, o2);
                    stages<int>(7, [&] { return xAngleCompare(v, out[i], lout[j]); }, [&](int r) { return r == want; },
                                [&] { return "N1.19 xAngleCompare(" + fmtPoint(v) + ", " + fmtX(out[i]) + ", " + fmtX(lout[j]) + ")"; });
                    angleLate += lateDecisionsOf([&] { return xAngleCompare(v, out[i], lout[j]); });
                    ++angleCalls;
                }
        }
    }
    auto share = [](long long late, long long calls) {
        return static_cast<double>(late) / static_cast<double>(std::max(1LL, calls));
    };
    std::printf("N1.19: decisions past stage 0 per call: a (%ld line-arc pairs with a stored point) roundings %.4f, "
                "meets and sides %.4f; b (%ld lines with a disc at an end) roundings %.4f, meets and sides %.4f; "
                "c (%ld arc-disc pairs) roundings %.4f, meets and sides %.4f, angles at the joint %.4f (%lld)\n",
                pairs[0], share(roundLate[0], roundCalls[0]), share(otherLate[0], otherCalls[0]), pairs[1],
                share(roundLate[1], roundCalls[1]), share(otherLate[1], otherCalls[1]), pairs[2],
                share(roundLate[2], roundCalls[2]), share(otherLate[2], otherCalls[2]), share(angleLate, angleCalls),
                angleCalls);
    g_rng = saved;
    GUARANTEE("N1.19a roundings of a line-arc pair with a stored point: decisions past stage 0 per call",
              share(roundLate[0], roundCalls[0]), 1.5);
    GUARANTEE("N1.19b roundings, meets and sides of a line and a disc at its end: decisions past stage 0 per call",
              std::max(share(roundLate[1], roundCalls[1]), share(otherLate[1], otherCalls[1])), 0.5);
    GUARANTEE("N1.19c roundings of an arc and a small disc: decisions past stage 0 per call",
              share(roundLate[2], roundCalls[2]), 2.5);
    GUARANTEE("N1.19c meets and sides of an arc and a small disc: decisions past stage 0 per call",
              share(otherLate[2], otherCalls[2]), 0.8);
}

// ---- N1.20: core/exactsign.h against the oracle.

double pow2(int k) { return std::ldexp(1.0, k); }

bool chordTruth(Point a, Point b, double eps)
{
    const Rat dx = xo::ratOf(a.x) - xo::ratOf(b.x), dy = xo::ratOf(a.y) - xo::ratOf(b.y);
    const Rat h = xo::ratOf(eps) * xo::ratOf(0.5);
    return xo::sgn(dx * dx + dy * dy - h * h) <= 0;
}

void exactSigns(int rounds)
{
    long chords = 0, sums = 0, wrong = 0;
    auto chord = [&](Point a, Point b, double eps, const char* what) {
        const bool got = chordAtMostHalfEps(a, b, eps), want = chordTruth(a, b, eps);
        ++chords;
        if (got != want) {
            ++wrong;
            if (wrong <= 8)
                std::printf("  N1.20 %s: a (%a, %a) b (%a, %a) eps %a: %d, exact %d\n", what, a.x, a.y, b.x, b.y, eps,
                            static_cast<int>(got), static_cast<int>(want));
        }
    };
    // The reported cases (exact false where a filter could say true), and their kin.
    chord(pt(0.0, 0.0), pt(0.5, 0x1p-1000), 1.0, "dy 2^-1000");
    chord(pt(0.0, 0.0), pt(0.5, 0x1p-600), 1.0, "dy 2^-600");
    chord(pt(0.0, 0.0), pt(0.5, 0x1p-530), 1.0, "dy 2^-530");
    chord(pt(1e10, 0.0), pt(1e10 + 0.5, 0x1p-600), 1.0, "frame 1e10");
    chord(pt(0.0, 0.0), pt(0.5, 0x1p-1074), 1.0, "dy 2^-1074");
    chord(pt(0.0, 0.0), pt(0.5, 0.0), 1.0, "exactly eps / 2");
    chord(pt(0.0, 0.0), pt(0x1p-1074, 0.0), 0x1p-1073, "subnormal, exactly eps / 2");
    chord(pt(0.0, 0.0), pt(0x1p-1074, 0x1p-1074), 0x1p-1073, "subnormal, above");
    chord(pt(0.0, 0.0), pt(3 * 0x1p-1074, 4 * 0x1p-1074), 10 * 0x1p-1074, "subnormal 3-4-5, equal");
    chord(pt(0.0, 0.0), pt(3 * 0x1p-1074, 4 * 0x1p-1074), 9 * 0x1p-1074, "subnormal 3-4-5, above");
    chord(pt(0x1p250, -0x1p250), pt(0x1p250 - 0x1p-500, -0x1p250), 0x1p-499, "far frame, tiny eps");
    for (int i = 0; i < rounds; ++i) {
        const int k = static_cast<int>(g_rng() % 1324) - 1074;        // eps from 2^-1074 to 2^250
        const double eps = std::max(pow2(k) * (1.0 + uni01()), 0x1p-1074);
        const double h = 0.5 * eps;
        const double t = uni() * 3.14159265358979;
        // One component near eps / 2 and the other far smaller (or both comparable).
        const int far = static_cast<int>(g_rng() % 4);
        double dx = h * std::cos(t), dy = h * std::sin(t);
        if (far == 1)
            dy = std::ldexp(uni(), k - static_cast<int>(g_rng() % 1100));
        if (far == 2) {
            dx = h;
            dy = std::ldexp(1.0, std::max(-1074, k - static_cast<int>(g_rng() % 1200)));
        }
        // A few units either way.
        const int units = static_cast<int>(g_rng() % 7) - 3;
        for (int u = 0; u < std::abs(units); ++u)
            dx = std::nextafter(dx, units > 0 ? HUGE_VAL : -HUGE_VAL);
        const int fk = static_cast<int>(g_rng() % 4);
        double ox = 0.0, oy = 0.0;
        if (fk == 1) {
            ox = std::ldexp(uni(), std::min(250, k + static_cast<int>(g_rng() % 60)));
            oy = std::ldexp(uni(), std::min(250, k + static_cast<int>(g_rng() % 60)));
        } else if (fk == 2) {
            ox = std::ldexp(uni(), static_cast<int>(g_rng() % 250));
            oy = std::ldexp(uni(), static_cast<int>(g_rng() % 250));
        }
        const Point a = pt(ox, oy), b = pt(ox + dx, oy + dy);
        if (!(std::isfinite(b.x) && std::isfinite(b.y)))
            continue;
        chord(a, b, eps, "random");
    }
    // productSumSign: sums that cancel down to a few units of the smallest term.
    for (int i = 0; i < rounds; ++i) {
        const int n = 2 + static_cast<int>(g_rng() % 7);
        double x[8], y[8];
        int sg[8], sh[8];
        Rat sum = xo::zeroRat();
        for (int k = 0; k < n; ++k) {
            const int ex = static_cast<int>(g_rng() % 2000) - 1074 - 52;
            x[k] = std::ldexp(uni(), std::max(-1074, std::min(970, ex / 2)));
            y[k] = std::ldexp(uni(), std::max(-1074, std::min(970, ex - ex / 2)));
            if (k == n - 1 && n > 2) {        // the last term cancels the one before it within a unit
                x[k] = x[k - 1];
                y[k] = std::nextafter(y[k - 1], (g_rng() & 1) ? HUGE_VAL : -HUGE_VAL);
                if (g_rng() & 1)
                    y[k] = y[k - 1];
            }
            sg[k] = (g_rng() & 1) ? 1 : -1;
            if (k == n - 1 && n > 2)
                sg[k] = -sg[k - 1];
            sh[k] = (k == n - 1 && n > 2) ? sh[k - 1] : static_cast<int>(g_rng() % 5) - 2;
            Rat term = xo::ratOf(x[k]) * xo::ratOf(y[k]) * xo::ratOf(std::ldexp(1.0, sh[k]));
            sum = sg[k] > 0 ? sum + term : sum - term;
        }
        ++sums;
        const int got = productSumSign(x, y, sg, sh, n), want = xo::sgn(sum);
        if (got != want) {
            ++wrong;
            if (wrong <= 8)
                std::printf("  N1.20 productSumSign: %d terms, %d, exact %d\n", n, got, want);
        }
    }
    std::printf("N1.20 exact signs: %ld chords, %ld sums of products, %ld wrong\n", chords, sums, wrong);
    GUARANTEE("N1.20 exact signs (core/exactsign.h) against the oracle, wrong", static_cast<double>(wrong), 0.0);
}

using Case = void (*)(const Scene&, bool);
const Case kCases[11] = {caseX1, caseX2, caseX3, caseX4, caseX5, caseX6, caseX7, caseX8, caseX9, caseX10, caseX11};

} // namespace

int main(int argc, char** argv)
{
    // count is per family (G1: 10^6 random predicates of every family, plus 10^5
    // degenerate ones, read per family); a third argument X1 .. X11 runs that family alone, so
    // that the gate's eleven runs can go side by side.
    const camclip::test::Args args = camclip::test::parseArgs(argc, argv, 20261130, 1000000);
    // G1 checks the lengths, degrees and coefficient bounds of stage 2 (maxBits, maxExcess,
    // maxLcPerDegree), which the kernel records only on request.
    camclip::detail::xKernelSetExactStats(true);
    int only = -1;
    if (argc > 3) {
        for (int f = 0; f < 11; ++f)
            if (std::strcmp(argv[3], kFamilyName[f]) == 0)
                only = f;
        if (only < 0) {
            std::printf("usage: %s [seed] [count per family] [X1 .. X11]\n", argv[0]);
            return 2;
        }
    }
    xKernelResetStats();
    regressions();
    h3Filters(2000);
    h3Meets(2000);
    identityBranches(1500);
    exactSigns(20000);
    const long perFamily = std::max(1L, args.count);
    const long degenerate = std::max(1L, perFamily / 10);
    const auto t0 = std::chrono::steady_clock::now();
    for (int f = 0; f < 11; ++f) {
        if (only >= 0 && f != only)
            continue;
        // Each family has its own stream, the same whether it runs alone or with the others.
        g_rng.seed(args.seed + 1000003ULL * static_cast<unsigned long long>(f));
        const auto tf = std::chrono::steady_clock::now();
        const long long before = g_tally[f].cases;
        for (long i = 0; i < perFamily + degenerate; ++i) {
            const bool deg = i >= perFamily;
            const Scene s = sceneOf(deg);
            clearMemo();
            try {
                kCases[f](s, deg);
            } catch (const std::exception& e) {
                CHECK_MSG(false, std::string(kFamilyName[f]) + " oracle exception: " + e.what());
            }
            if (deg)
                ++g_tally[f].degenerate;
            else
                ++g_tally[f].random;
        }
        std::printf("%-4s %7ld random, %6ld degenerate generated, %8lld predicate calls checked, %.1f s\n", kFamilyName[f],
                    perFamily, degenerate, g_tally[f].cases - before,
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - tf).count());
        std::fflush(stdout);
    }
    // N1.12 and N1.13 from the counters of the kernel: the shares from the runs with all stages,
    // the lengths from every run of the exact stage.
    const XFamilyStats* st = xKernelStats();
    // Every family that was called is reported (a family's cases call others: X1 rounds its
    // meets with X2); the checks that a family had cases and reached the exact stage are made
    // for the families that ran.
    for (int f = 0; f < 11; ++f) {
        const bool ran = only < 0 || f == only;
        const FamilyTally& t = g_tally[f];
        if (!ran && t.cases == 0 && st[f].stage0 + st[f].stage1 + st[f].exact == 0)
            continue;
        const XFamilyStats& k = st[f];
        const XFamilyStats& a = g_allRuns[f];
        const double total = static_cast<double>(a.stage0 + a.stage1 + a.exact);
        std::printf("%-4s with all stages: stage 0 %lld (%.2f%%), stage 1 %lld (%.2f%%), exact %lld (%.2f%%); "
                    "filter-only runs decided %lld + %lld of %lld calls; exact integers up to %lld bits, degree %lld, "
                    "coefficient bits per degree %.2f\n",
                    kFamilyName[f], a.stage0, total > 0 ? 100.0 * static_cast<double>(a.stage0) / total : 0.0, a.stage1,
                    total > 0 ? 100.0 * static_cast<double>(a.stage1) / total : 0.0, a.exact,
                    total > 0 ? 100.0 * static_cast<double>(a.exact) / total : 0.0, t.decided0, t.decided1, t.cases,
                    k.maxBits, k.maxDegree, k.maxLcPerDegree);
        const std::string id = std::string("N1.12 ") + kFamilyName[f];
        GUARANTEE((id + " stage 0 wrong answers").c_str(), static_cast<double>(t.wrong0), 0.0);
        GUARANTEE((id + " stage 1 wrong answers").c_str(), static_cast<double>(t.wrong1), 0.0);
        GUARANTEE((id + " wrong answers, exact and all").c_str(), static_cast<double>(t.wrongAll), 0.0);
        const std::string id13 = std::string("N1.13 ") + kFamilyName[f];
        GUARANTEE((id13 + " degree").c_str(), static_cast<double>(k.maxDegree), static_cast<double>(kDegreeBound[f]));
        GUARANTEE((id13 + " exact bits").c_str(), static_cast<double>(k.maxBits),
                  static_cast<double>(kDegreeBound[f] * kBitsPerDegree));
        if (k.exact > 0) {
            GUARANTEE((id13 + " bits over 1378 deg + lc + 32").c_str(), k.maxExcess, 0.0);
            GUARANTEE((id13 + " coefficient bits per degree").c_str(), k.maxLcPerDegree, 6.0);
        }
        if (ran) {
            CHECK_MSG(t.cases > 0, std::string(kFamilyName[f]) + ": no case");
            CHECK_MSG(k.exact > 0, std::string(kFamilyName[f]) + ": the exact stage never ran");
        }
    }
    std::printf("N1.0 G1: %s: %ld random and %ld degenerate cases per family, %lld exact-stage abstentions, "
                "oracle signs %lld filtered, %lld exact, %.1f s\n",
                only < 0 ? "X1 to X11" : kFamilyName[only], perFamily, degenerate, g_undecidedExact, xo::counters().filtered, xo::counters().exact,
                std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    return camclip::test::finish();
}
