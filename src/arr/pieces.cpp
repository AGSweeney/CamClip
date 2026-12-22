// CamClip v1. SPDX-License-Identifier: MIT
//
// Steps 2 and 3 of noding: the input points
// welded exactly (step 2), and the curve classes with their owner intervals and pieces (step 3).
//
// Classes. Two segments are put in one class when their boxes meet and their exact curves are
// equal (two lines: both ends of one on the line of the other; two circles: xCurvesMeet says one
// curve), and the classes are the connected sets of that relation. So two segments with one
// curve whose point sets share more than a point are in one class (their boxes meet), and two
// segments with one curve in different classes share at most ends: two closed arcs (or
// segments) of one curve that share no arc of positive length meet only where an end of each is
// (a common point inside one of them would put an arc of the other into it). Those ends are
// input points or strut ends, so they are piece ends of both classes and in P*.
//
// Pieces. A line class is ordered by x (by y if vertical): its positions are the ends of its
// segments, which lie exactly on the line, so two of them with the same x are the same point. A
// circle class is ordered counter-clockwise from its rightmost point R: the band of a position is
// 0 for R, 1 for the open upper half (y > cy, decreasing x), 2 for the leftmost point L, 3 for
// the open lower half (increasing x); R and L are always positions (the x-extremes, exact
// XPoint::Extreme unless an end is one of them). Two positions with one band and one x are one
// point. The arcs between consecutive positions each lie in one half, so a piece is monotone; a
// segment covers the arcs from the position of its counter-clockwise start to that of its end.
// An arc covered by no segment is no piece, and an x-extreme is used only where it ends a piece:
// it is then strictly inside the union of the owner intervals (an extreme that is no segment end
// has its two arcs both covered or both not).

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstring>
#include <numeric>

#include "arr/longdouble.h"
#include "arr/noding.h"
#include "geom/arcmath.h"
#include "geom/curve.h"

#include "core/threadstate.h"

namespace camclip {
namespace detail {

// ---- The construction.

namespace {

// The circle of the segment (a, b, bulge), bulge != 0, in long double: for boxes and filters
// only, never for a decision. The centre is m + k perp(b - a), k = (1 - bulge^2) / (4 bulge).
struct CircleL {
    Ld cx = Ld(0.0), cy = Ld(0.0), r = Ld(0.0);
    Ld rTiny = Ld(0.0);       // kLdHypotTiny (1 + bulge^2) / (4 |bulge|): the underflow term of r
};

CircleL circleL(Point a, Point b, double bulge)
{
    const Ld dx = static_cast<Ld>(b.x) - a.x, dy = static_cast<Ld>(b.y) - a.y;
    const Ld be = bulge;
    const Ld k = (Ld(1.0) - be * be) / (Ld(4.0) * be);
    CircleL c;
    c.cx = Ld(0.5) * (static_cast<Ld>(a.x) + b.x) - k * dy;
    c.cy = Ld(0.5) * (static_cast<Ld>(a.y) + b.y) + k * dx;
    c.r = ldHypot(dx, dy) * (Ld(1.0) + be * be) / (Ld(4.0) * std::fabs(be));
    // ldHypot errs absolutely only where its result is subnormal, so only for a 53-bit Ld and a
    // chord under Ld's smallest normal (the result is at least the larger of |dx| and |dy|). The
    // term is 0 elsewhere: computing it there would put subnormal operands through every circle,
    // which the x87 unit handles slowly (about 10 % on the bird1 offset).
    if (kLdDigits == 53 && std::fabs(dx) < LdLimits::min() && std::fabs(dy) < LdLimits::min())
        c.rTiny = kLdHypotTiny * (Ld(1.0) + be * be) / (Ld(4.0) * std::fabs(be));
    return c;
}

// The error of circleL, far above it: with u = 2^-p the unit
// roundoff of long double, its values are within 10 u of S = |cx| + |cy| + r (under 2^-60 S on
// x87, 2^-49 S for a 53-bit long double) apart from underflow; the slack is 2^13 (2u) S =
// 2^(14-p) S, 2^-50 S on x87, 2^-39 S, plus kLdTiny for the underflow errors of the centre (each
// at most half Ld's smallest subnormal, added to values of the circle's size: 2^-940 for a 53-bit
// long double; 2^-16300 on x87, which adds nothing to the rounded sum there), plus rTiny for the
// radius: ldHypot errs by up to kLdHypotTiny / 2 absolutely where the chord is subnormal (a 53-bit
// long double only), and r multiplies that by (1 + bulge^2) / (4 |bulge|), 2^138 for a bulge of
// 2^-140 (an error of 2^-937 against kLdTiny = 2^-940).
Ld circleSlack(const CircleL& c)
{
    return (std::fabs(c.cx) + std::fabs(c.cy) + c.r) * (Ld(0x1p13) * kLdEps) + kLdTiny + c.rTiny;
}

Box boxOf(Ld xmin, Ld ymin, Ld xmax, Ld ymax, Ld grow)
{
    Box b;
    b.xmin = static_cast<double>(xmin - grow);
    b.ymin = static_cast<double>(ymin - grow);
    b.xmax = static_cast<double>(xmax + grow);
    b.ymax = static_cast<double>(ymax + grow);
    return b;
}

// A position of a class (see the head of this part).
struct XPos {
    XPoint       x;
    int          band = 0;
    double       key = 0.0;
    std::int32_t endSeg = -1;          // 2 seg + end, -1 for an x-extreme
    std::int32_t vertex = -1;          // an x-extreme: its vertex once welded
    Ld  ax = Ld(0.0), ay = Ld(0.0); // approximately, for boxes
};

bool posLess(const XPos& p, const XPos& q)
{
    if (p.band != q.band)
        return p.band < q.band;
    if (p.key != q.key)
        return p.key < q.key;
    const unsigned a = p.endSeg < 0 ? UINT_MAX : static_cast<unsigned>(p.endSeg);
    const unsigned b = q.endSeg < 0 ? UINT_MAX : static_cast<unsigned>(q.endSeg);
    return a < b;
}

bool posSame(const XPos& p, const XPos& q) { return p.band == q.band && p.key == q.key; }

std::int32_t rootOf(std::vector<std::int32_t>& parent, std::int32_t i)
{
    while (parent[static_cast<std::size_t>(i)] != i) {
        const std::int32_t g = parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(i)])];
        parent[static_cast<std::size_t>(i)] = g;
        i = g;
    }
    return i;
}

// Whether two arcs (bulges not 0, of at most half a turn) lie on one circle, from their ends:
// 1 yes, 0 no, -1 not decided here. The answer of xCurvesMeet (one curve: -1), by other questions.
//  - Both ends in common. The circle of a to b with bulge beta has its centre at
//    m + (1 - beta^2) / (4 beta) perp(b - a), m the middle of a and b. So an arc of b to a with
//    bulge gamma has the same centre (and, through a, the same radius) exactly when
//    (1 - beta^2) / beta = -(1 - gamma^2) / gamma, that is (beta + gamma)(1 - beta gamma) = 0; an
//    arc of a to b exactly when (beta - gamma)(1 + beta gamma) = 0. With |beta|, |gamma| <= 1 a
//    product of +-1 is of two bulges of magnitude 1, compared as doubles.
//  - Otherwise there are three different ends or more among the four. The circle of each
//    holds its own two ends; it holds the other's ends that are not its own exactly when its
//    condition there is 0 (xConditionSign). If both hold all of them, two circles share three
//    different points and are one; if one fails to, the circles differ.
int sameCircleByEnds(const XSeg& s, const XSeg& t)
{
    if (!(std::fabs(s.bulge) <= 1.0) || !(std::fabs(t.bulge) <= 1.0) || same(s.a, s.b) || same(t.a, t.b))
        return -1;
    const bool aa = same(s.a, t.a), ab = same(s.a, t.b), ba = same(s.b, t.a), bb = same(s.b, t.b);
    if (aa && bb)
        return s.bulge == t.bulge || (std::fabs(s.bulge) == 1.0 && t.bulge == -s.bulge) ? 1 : 0;
    if (ab && ba)
        return t.bulge == -s.bulge || (std::fabs(s.bulge) == 1.0 && t.bulge == s.bulge) ? 1 : 0;
    const XCurve cs = XCurve::segment(s.a, s.b, s.bulge), ct = XCurve::segment(t.a, t.b, t.bulge);
    for (const Point p : {t.a, t.b}) {
        if (same(p, s.a) || same(p, s.b))
            continue;
        const int c = xConditionSign(cs, XPoint::at(p));
        if (c != 0)
            return c == 1 || c == -1 ? 0 : -1;
    }
    for (const Point p : {s.a, s.b}) {
        if (same(p, t.a) || same(p, t.b))
            continue;
        const int c = xConditionSign(ct, XPoint::at(p));
        if (c != 0)
            return c == 1 || c == -1 ? 0 : -1;
    }
    return 1;
}

// Whether two segments have one exact curve.
bool sameCurve(const XSeg& s, const XSeg& t)
{
    if ((s.bulge == 0.0) != (t.bulge == 0.0))
        return false;
    if (s.bulge == 0.0) {
        // Both ends of t on the line of s. The end of t that is not an end of s is asked first:
        // it decides most pairs (two segments of a path meet at an end) in one question.
        const XCurve L = XCurve::segment(s.a, s.b, 0.0);
        const bool aShared = same(t.a, s.a) || same(t.a, s.b);
        const Point first = aShared ? t.b : t.a, second = aShared ? t.a : t.b;
        return xConditionSign(L, XPoint::at(first)) == 0 && xConditionSign(L, XPoint::at(second)) == 0;
    }
    // Circles whose long double centres or radii differ by more than their error are not one.
    const CircleL c = circleL(s.a, s.b, s.bulge), d = circleL(t.a, t.b, t.bulge);
    const Ld tol = circleSlack(c) + circleSlack(d);
    if (std::fabs(c.cx - d.cx) > tol || std::fabs(c.cy - d.cy) > tol || std::fabs(c.r - d.r) > tol)
        return false;
    if (nodingFastPaths()) {
        const int k = sameCircleByEnds(s, t);
        if (k >= 0)
            return k == 1;
    }
    XPoint out[2];
    return xCurvesMeet(XCurve::segment(s.a, s.b, s.bulge), XCurve::segment(t.a, t.b, t.bulge), out) == -1;
}

} // namespace

Box xSegmentBox(Point a, Point b, double bulge, double margin)
{
    // An arc of at most half a turn lies over its chord, within its sagitta |bulge| |b - a| / 2 of
    // it: inside the chord's box grown by the sagitta.
    const Ld dx = static_cast<Ld>(b.x) - a.x, dy = static_cast<Ld>(b.y) - a.y;
    const Ld sag = std::fabs(static_cast<Ld>(bulge)) * ldHypot(dx, dy) * Ld(0.5);
    return boxOf(std::min(a.x, b.x), std::min(a.y, b.y), std::max(a.x, b.x), std::max(a.y, b.y),
                 sag * (Ld(1.0) + Ld(0x1p-40)) + margin);
}

// Whether the pieces P and Q lie on lines (Segment curves with bulge 0) and have a common end that
// is a double point (in *at).
bool xSharedLineEnd(const XPiece& P, const XPiece& Q, Point& at)
{
    if (P.curve.kind != XCurve::Kind::Segment || Q.curve.kind != XCurve::Kind::Segment || P.curve.bulge != 0.0 ||
        Q.curve.bulge != 0.0)
        return false;
    for (const XPoint* a : {&P.s, &P.e}) {
        if (a->kind != XPoint::Kind::Double)
            continue;
        for (const XPoint* b : {&Q.s, &Q.e})
            if (b->kind == XPoint::Kind::Double && a->p.x == b->p.x && a->p.y == b->p.y && std::isfinite(a->p.x) &&
                std::isfinite(a->p.y)) {
                at = a->p;
                return true;
            }
    }
    return false;
}


namespace {

bool arcPieceAway(const XPiece& C, Point at, double& tx, double& ty, double& halfSweep, double& err);
thread_local bool t_cornerBoundOn = true;

} // namespace

void setSharedEndCornerBoundForTest(bool enabled) { t_cornerBoundOn = enabled; }

bool xSharedEndApart(const XPiece& P, const XPiece& Q, Point& at)
{
    if (P.curve.kind != XCurve::Kind::Segment || Q.curve.kind != XCurve::Kind::Segment)
        return false;
    if ((P.curve.bulge == 0.0) == (Q.curve.bulge == 0.0))
        return false;
    const XPiece& L = P.curve.bulge == 0.0 ? P : Q;
    const XPiece& C = P.curve.bulge == 0.0 ? Q : P;
    // The common end: a double end of both pieces.
    bool found = false;
    for (const XPoint* a : {&L.s, &L.e}) {
        if (found || a->kind != XPoint::Kind::Double || !finite(a->p))
            continue;
        for (const XPoint* b : {&C.s, &C.e})
            if (b->kind == XPoint::Kind::Double && same(a->p, b->p)) {
                at = a->p;
                found = true;
                break;
            }
    }
    if (!found)
        return false;
    const XCurve& c = C.curve;
    const bool atS = C.s.kind == XPoint::Kind::Double && same(C.s.p, at);
    const bool atE = C.e.kind == XPoint::Kind::Double && same(C.e.p, at);
    // The line piece runs from at to its other end, a double point (the ends of a line piece
    // are stored ends of segments); w is its direction.
    const XPoint& lo = L.s.kind == XPoint::Kind::Double && same(L.s.p, at) ? L.e : L.s;
    if (lo.kind != XPoint::Kind::Double || same(lo.p, at) || atS == atE)
        return false;
    const Point w = sub(lo.p, at);
    // The direction t in which the arc piece leaves at. A piece of the noding (half +1 or -1) is
    // the arc of its class circle counter-clockwise from s to e, inside one half of the circle
    // (the positions of a circle class run counter-clockwise, buildClasses): t is the
    // counter-clockwise tangent at s, the clockwise one at e. A piece with half 0 is its own
    // segment from s = a to e = b (xSegmentsMeetOnlyAtSharedEnd), of at most half a turn.
    double tx = 0.0, ty = 0.0;
    if (C.half != 0) {
        const CircleL cl = circleL(c.a, c.b, c.bulge);
        if (!(cl.r > Ld(0.0)) || !(Ld(16.0) * circleSlack(cl) < cl.r))
            return false;
        const Ld nx = static_cast<Ld>(at.x) - cl.cx, ny = static_cast<Ld>(at.y) - cl.cy;
        tx = static_cast<double>(atS ? -ny : ny);
        ty = static_cast<double>(atS ? nx : -nx);
    } else {
        if (!(std::fabs(c.bulge) <= 1.0) || !same(C.s.p, c.a) || !same(C.e.p, c.b) || same(c.a, c.b))
            return false;
        const Point t = atS ? tangentOnSeg(c.a, c.b, c.bulge, 0.0) : mul(tangentOnSeg(c.a, c.b, c.bulge, 1.0), -1.0);
        tx = t.x;
        ty = t.y;
    }
    const double wl = std::hypot(w.x, w.y), tl = std::hypot(tx, ty);
    if (!(wl > 0.0) || !(tl > 0.0) || !std::isfinite(wl) || !std::isfinite(tl))
        return false;
    // The ray from at along w meets the circle again only when it points into the circle, at the
    // point the arc from at along t reaches after sweeping twice the angle between t and w: over
    // 240 degrees when the cosine is under -1/2, beyond a piece of at most half a turn. So at is
    // the only common point of the two pieces. The directions err by far less than the margin
    // (the centre within circleSlack, under r / 16; tangentOnSeg by a few units in the last
    // place).
    if ((w.x * tx + w.y * ty) / (wl * tl) < -0.5)
        return true;
    // The same with the sweep of this piece: a common point W != at is reached along the arc after a
    // sweep phi, and the chord at -> W, which has the direction w, makes the angle phi / 2 with t
    // (the tangent-chord angle). W on the piece has phi at most its sweep, so an angle between t and
    // w above half of it leaves at as the only common point, whether w points into the circle or
    // not. Both directions are made unit vectors, so that no product underflows; the margins are
    // those of xSharedEndArcsApart (w errs by a rounding of each coordinate).
    double ax = 0.0, ay = 0.0, halfSweep = 0.0, err = 0.0;
    if (!t_cornerBoundOn || !(wl >= 0x1p-900) || !arcPieceAway(C, at, ax, ay, halfSweep, err))
        return false;
    const double al = std::hypot(ax, ay);
    if (!(al >= 0x1p-900) || !std::isfinite(al))
        return false;
    const double ux = w.x / wl, uy = w.y / wl, vx = ax / al, vy = ay / al;
    return std::atan2(std::fabs(ux * vy - uy * vx), ux * vx + uy * vy) > halfSweep + err + 1e-9;
}

// Two arc pieces (Segment circles) with a common end `at`
// that is a double point and a stored end of both: the curves meet at `at` and at most at one more
// point W (two circles). By the tangent-chord angle, a point W != at of a circle lies on the piece
// that leaves `at` along the tangent t only if the chord at -> W makes the angle phi / 2 with t,
// phi in (0, sigma] the sweep from at to W along the piece (sigma the piece's sweep, at most half a
// turn). So W on both pieces needs angle(t1, t2) <= sigma1 / 2 + sigma2 / 2. Where the angle between
// the two tangents exceeds that bound (with margins far above the errors of the doubles: the centre
// within circleSlack, the sweep from the chord to the piece's other end), `at` is the only common
// point of the two closed pieces. A tangent chain of arcs (offset or fitArcs output: the tangents
// opposite, the sweeps small) is the typical case.
namespace {

// The direction away from `at` along the arc piece C (half != 0), the half sweep bound of the piece
// and the error of the direction, in radians. False if any is not usable.
bool arcPieceAway(const XPiece& C, Point at, double& tx, double& ty, double& halfSweep, double& err)
{
    const XCurve& c = C.curve;
    const bool atS = C.s.kind == XPoint::Kind::Double && same(C.s.p, at);
    const bool atE = C.e.kind == XPoint::Kind::Double && same(C.e.p, at);
    if (atS == atE)
        return false;
    if (C.half == 0) {
        // A whole segment from s = a to e = b of at most half a turn (xSegmentsMeetOnlyAtSharedEnd).
        if (!(std::fabs(c.bulge) <= 1.0) || !same(C.s.p, c.a) || !same(C.e.p, c.b) || same(c.a, c.b))
            return false;
        const Point t = atS ? tangentOnSeg(c.a, c.b, c.bulge, 0.0) : mul(tangentOnSeg(c.a, c.b, c.bulge, 1.0), -1.0);
        tx = t.x;
        ty = t.y;
        halfSweep = 2.0 * std::atan(std::fabs(c.bulge)) * (1.0 + 1e-12) + 1e-15;
        err = 1e-12;
        return std::isfinite(tx) && std::isfinite(ty) && (tx != 0.0 || ty != 0.0);
    }
    const CircleL cl = circleL(c.a, c.b, c.bulge);
    const Ld slack = circleSlack(cl);
    // The radius within 2^+-480: the direction below is a double of the size of r, and
    // the products of two of them in xSharedEndArcsApart must neither underflow nor overflow.
    // Every piece of the domain is far inside: r >= eps / 4 (its ends are vertices, at least the
    // weld radius eps / 2 apart) and r <= Rmax = eps 2^44, with eps in [2^-286, 2^250].
    if (!(cl.r > Ld(0.0)) || !(Ld(64.0) * slack < cl.r) || !(cl.r >= Ld(0x1p-480) && cl.r <= Ld(0x1p+480)))

        return false;
    const Ld nx = static_cast<Ld>(at.x) - cl.cx, ny = static_cast<Ld>(at.y) - cl.cy;
    tx = static_cast<double>(atS ? -ny : ny);
    ty = static_cast<double>(atS ? nx : -nx);
    // The other end of the piece: a double point or an x-extreme (the centre +- r on the x axis).
    const XPoint& o = atS ? C.e : C.s;
    Ld ox = Ld(0.0), oy = Ld(0.0), oerr = Ld(0.0);
    if (o.kind == XPoint::Kind::Double) {
        ox = o.p.x;
        oy = o.p.y;
    } else if (o.kind == XPoint::Kind::Extreme) {
        ox = cl.cx + (o.index > 0 ? cl.r : -cl.r);
        oy = cl.cy;
        oerr = Ld(4.0) * slack;
    } else {
        return false;
    }
    const Ld chord = std::sqrt((ox - at.x) * (ox - at.x) + (oy - at.y) * (oy - at.y)) + oerr + Ld(4.0) * slack;
    const Ld s = chord / (Ld(2.0) * (cl.r - slack));
    halfSweep = s >= Ld(1.0) ? 1.5707963267948966 : static_cast<double>(std::asin(s)) * (1.0 + 1e-12) + 1e-15;
    err = static_cast<double>(Ld(8.0) * slack / cl.r) + 1e-12;
    return std::isfinite(tx) && std::isfinite(ty) && (tx != 0.0 || ty != 0.0);
}

thread_local bool t_meetBoundOn = true;

// The second bound of the lemma above, by the second common point W of the two circles. Two
// distinct circles through `at` meet again only at the mirror image W of `at` in the line through
// their centres (W = at where they are tangent), so |at - W| = 2 d, d the distance of `at` from
// that line. If W != at lies on both pieces, W is reached from `at` along piece i after a sweep
// theta_i <= sigma_i <= pi, so |at - W| = 2 r_i sin(theta_i / 2), theta_i / 2 = asin(d / r_i), and
// the chord at -> W makes the angle theta_i / 2 with t_i: angle(t1, t2) <= asin(d / r1) +
// asin(d / r2). Where the angle exceeds that with every half sweep h_i replaced by the smaller of
// h_i and an upper bound of asin(d / r_i), `at` is the only common point; where the circles are
// tangent (d = 0), and the pieces leave `at` apart, that is the case for any sweeps.
// Bounds, with the centres c_i within s_i (circleSlack) of the true ones: for a = c2 - c1 and
// b = at - c1, moving the centres changes cross(a, b) by at most |a| s1 + (s1 + s2)(|b| + s1)
// and |a| by at most s1 + s2, so d <= (|cross(a, b)| + |a| s1 + (s1 + s2)(|b| + s1)) /
// (|a| - s1 - s2); the long double roundings of these few operations (2^-52 relative each at
// most) are covered by the factors 1 +- 2^-40 and the term 2^-40 |a| |b|. The centres must be
// more than 4 (s1 + s2) apart (else no line is known: concentric or one circle, the exact path).
// asin is taken only of q <= 1/2, where its slope is below 1.2 and the double's errors are far
// under the factor 1 + 2^-40 and the term 1e-15; above it the bound is pi / 2.
bool meetBound(const XPiece& P, const XPiece& Q, Point at, double& b1, double& b2)
{
    if (!t_meetBoundOn)
        return false;
    const CircleL c1 = circleL(P.curve.a, P.curve.b, P.curve.bulge), c2 = circleL(Q.curve.a, Q.curve.b, Q.curve.bulge);
    const Ld s1 = circleSlack(c1), s2 = circleSlack(c2), S = s1 + s2;
    for (const CircleL* c : {&c1, &c2})
        if (!(c->r >= Ld(0x1p-480) && c->r <= Ld(0x1p+480)))
            return false;
    if (!(Ld(64.0) * s1 < c1.r) || !(Ld(64.0) * s2 < c2.r))
        return false;
    const Ld ax = c2.cx - c1.cx, ay = c2.cy - c1.cy, bx = static_cast<Ld>(at.x) - c1.cx, by = static_cast<Ld>(at.y) - c1.cy;
    const Ld A = std::sqrt(ax * ax + ay * ay), B = std::sqrt(bx * bx + by * by);
    if (!std::isfinite(static_cast<double>(A)) || !std::isfinite(static_cast<double>(B)) || !(A > Ld(4.0) * S))
        return false;
    const Ld num = std::fabs(ax * by - ay * bx) + A * s1 + S * (B + s1) + Ld(0x1p-40) * A * B;
    const Ld den = A * (Ld(1.0) - Ld(0x1p-40)) - S;
    if (!(den > Ld(0.0)))
        return false;
    const Ld d = num / den * (Ld(1.0) + Ld(0x1p-40));
    auto half = [&d](const CircleL& c, Ld s) {
        const Ld q = d / (c.r - s);
        if (!(q <= Ld(0.5)))
            return 1.5707963267948966;
        return std::asin(static_cast<double>(q)) * (1.0 + 0x1p-40) + 1e-15;
    };
    b1 = half(c1, s1);
    b2 = half(c2, s2);
    return std::isfinite(b1) && std::isfinite(b2);
}

} // namespace

void setSharedEndMeetBoundForTest(bool enabled) { t_meetBoundOn = enabled; }

bool xEndApprox(const XPoint& X, Ld& x, Ld& y, Ld& err)
{
    if (X.kind == XPoint::Kind::Double) {
        x = X.p.x;
        y = X.p.y;
        err = Ld(0.0);
        return finite(X.p);
    }
    if (X.kind != XPoint::Kind::Extreme || X.c1.kind != XCurve::Kind::Segment || X.c1.bulge == 0.0)
        return false;
    // The centre and the radius each within the slack (circleSlack); cx +- r then within twice it
    // and the rounding of the sum (far below it), cy within it: the point within 3 slack.
    const CircleL cl = circleL(X.c1.a, X.c1.b, X.c1.bulge);
    const Ld slack = circleSlack(cl);
    if (!(cl.r > Ld(0.0)) || !(Ld(64.0) * slack < cl.r))
        return false;
    x = cl.cx + (X.index > 0 ? cl.r : -cl.r);
    y = cl.cy;
    err = Ld(4.0) * slack;
    return std::isfinite(static_cast<double>(x)) && std::isfinite(static_cast<double>(y)) && std::isfinite(static_cast<double>(err));
}

bool xCircleApprox(Point a, Point b, double bulge, Ld& cx, Ld& cy, Ld& r, Ld& err)
{
    if (bulge == 0.0)
        return false;
    const CircleL cl = circleL(a, b, bulge);
    cx = cl.cx;
    cy = cl.cy;
    r = cl.r;
    err = circleSlack(cl);
    return std::isfinite(static_cast<double>(cx)) && std::isfinite(static_cast<double>(cy)) &&
           std::isfinite(static_cast<double>(r)) && std::isfinite(static_cast<double>(err));
}

bool xSharedEndArcsApart(const XPiece& P, const XPiece& Q, Point& at)
{
    if (P.curve.kind != XCurve::Kind::Segment || Q.curve.kind != XCurve::Kind::Segment || P.curve.bulge == 0.0 ||
        Q.curve.bulge == 0.0)
        return false;
    bool found = false;
    for (const XPoint* a : {&P.s, &P.e}) {
        if (found || a->kind != XPoint::Kind::Double || !finite(a->p))
            continue;
        for (const XPoint* b : {&Q.s, &Q.e})
            if (b->kind == XPoint::Kind::Double && same(a->p, b->p)) {
                at = a->p;
                found = true;
                break;
            }
    }
    if (!found)
        return false;
    double t1x, t1y, h1, e1, t2x, t2y, h2, e2;
    if (!arcPieceAway(P, at, t1x, t1y, h1, e1) || !arcPieceAway(Q, at, t2x, t2y, h2, e2))
        return false;
    // The proof: h >= sweep / 2, e >= the error of the direction by 1e-12,
    // and the atan2 and the sum err by under 4e-15; the 1e-9 is a spare margin the proof does not use.
    const double angle = std::atan2(std::fabs(t1x * t2y - t1y * t2x), t1x * t2x + t1y * t2y);
    if (angle > h1 + h2 + e1 + e2 + 1e-9)
        return true;
    // The bound by the second common point (meetBound): the same test with smaller halves.
    double b1 = 0.0, b2 = 0.0;
    if (!meetBound(P, Q, at, b1, b2))
        return false;
    return angle > std::min(h1, b1) + std::min(h2, b2) + e1 + e2 + 1e-9;
}

bool xSegmentsMeetOnlyAtSharedEnd(Point a1, Point b1, double bulge1, Point a2, Point b2, double bulge2)
{
    XPiece P, Q;
    P.curve = XCurve::segment(a1, b1, bulge1);
    P.s = XPoint::at(a1);
    P.e = XPoint::at(b1);
    Q.curve = XCurve::segment(a2, b2, bulge2);
    Q.s = XPoint::at(a2);
    Q.e = XPoint::at(b2);
    Point at;
    return xSharedEndApart(P, Q, at) || xSharedEndArcsApart(P, Q, at);
}

XPoint xStarPoint(const Workspace& ws, const XStar& s)
{
    const XPieceRec& P = ws.xpiece[static_cast<std::size_t>(s.a)];
    if (s.b < 0)
        return s.index == 0 ? P.x.s : P.x.e;
    // Two line pieces with a common double end meet there (crossingPass): the same point, given
    // as a double (every predicate answers for the point, not its form).
    Point common;
    if (s.index == 0 && xSharedLineEnd(P.x, ws.xpiece[static_cast<std::size_t>(s.b)].x, common))
        return XPoint::at(common);
    // A line piece and an arc piece that leave a common stored end apart meet only there
    // Whatever root index the crossing pass recorded, the point is that end.
    if (s.index >= 0 && xSharedEndApart(P.x, ws.xpiece[static_cast<std::size_t>(s.b)].x, common))
        return XPoint::at(common);
    // Two arc pieces that leave a common stored end apart: the same.
    if (s.index >= 0 && xSharedEndArcsApart(P.x, ws.xpiece[static_cast<std::size_t>(s.b)].x, common))
        return XPoint::at(common);
    return XPoint::meet(P.x.curve, ws.xpiece[static_cast<std::size_t>(s.b)].x.curve, s.index);
}

void weldInputPoints(Workspace& ws)
{
    Arrangement& arr = ws.arr;
    const double eps = ws.stats.eps;
    const std::size_t rows = arr.original.size();
    ws.grid.reset(2.0 * eps, rows + rows / 4 + 16);      // cells of 2 eps
    ws.pathVertex.assign(rows, -1);
    ws.xpointOfRow.assign(rows, -1);
    ws.xpoint.clear();
    ws.xseg.clear();
    ws.xinputSegs = 0;
    if (!(eps > 0.0) || rows == 0)
        return;
    const std::size_t paths = ws.normalized.size();
    std::vector<Point>& local = ws.scratchP;
    local.assign(rows, Point());
    for (std::size_t i = 0; i < paths; ++i) {
        const Path& path = ws.normalized[i];
        const std::size_t first = static_cast<std::size_t>(ws.firstPathVertex[i]);
        for (std::size_t j = 0; j < path.v.size(); ++j)
            local[first + j] = sub(path.v[j].p, arr.origin);
    }

    // The distinct points, each in the order of its first row.
    // Sorted with their points beside them (the order of (point, row)).
    struct RowPoint {
        Point p;
        std::int32_t row;
    };
    std::vector<RowPoint>& sorted = perThread<std::vector<RowPoint>>();
    sorted.resize(rows);
    for (std::size_t r = 0; r < rows; ++r)
        sorted[r] = RowPoint{local[r], static_cast<std::int32_t>(r)};
    std::sort(sorted.begin(), sorted.end(), [](const RowPoint& a, const RowPoint& b) {
        if (lexLess(a.p, b.p))
            return true;
        if (lexLess(b.p, a.p))
            return false;
        return a.row < b.row;
    });
    std::vector<std::int32_t>& order = ws.xscratchA;
    order.resize(rows);
    for (std::size_t k = 0; k < rows; ++k)
        order[k] = sorted[k].row;
    std::vector<std::int32_t>& firstRow = ws.xscratchB;
    firstRow.assign(rows, -1);
    for (std::size_t k = 0; k < rows;) {
        std::size_t m = k + 1;
        while (m < rows && same(local[static_cast<std::size_t>(order[m])], local[static_cast<std::size_t>(order[k])]))
            ++m;
        for (std::size_t t = k; t < m; ++t)
            firstRow[static_cast<std::size_t>(order[t])] = order[k];
        k = m;
    }
    for (std::size_t r = 0; r < rows; ++r) {
        if (firstRow[r] != static_cast<std::int32_t>(r))
            continue;
        XInputPoint xp;
        xp.p = local[r];
        xp.row = static_cast<std::int32_t>(r);
        xp.vertex = weldExact(ws, xp.p, VertexInput, xp.row, nullptr);
        ws.xpointOfRow[r] = static_cast<std::int32_t>(ws.xpoint.size());
        ws.xpoint.push_back(xp);
    }
    for (std::size_t r = 0; r < rows; ++r) {
        const std::int32_t id = ws.xpointOfRow[static_cast<std::size_t>(firstRow[r])];
        ws.xpointOfRow[r] = id;
        ws.pathVertex[r] = ws.xpoint[static_cast<std::size_t>(id)].vertex;
    }

    // The input segments (a segment of length 0 has no curve).
    const double margin = 0.125 * eps;
    for (std::size_t i = 0; i < paths; ++i) {
        const Path& path = ws.normalized[i];
        const std::size_t first = static_cast<std::size_t>(ws.firstPathVertex[i]);
        const std::size_t n = path.v.size();
        const std::size_t segs = segCount(path);
        for (std::size_t j = 0; j < segs; ++j) {
            const std::size_t ra = first + j, rb = first + (j + 1 < n ? j + 1 : 0);
            if (same(local[ra], local[rb]))
                continue;
            XSeg s;
            s.a = local[ra];
            s.b = local[rb];
            s.bulge = path.v[j].bulge;
            s.path = static_cast<std::int32_t>(i);
            s.seg = static_cast<std::int32_t>(j);
            s.pa = ws.xpointOfRow[ra];
            s.pb = ws.xpointOfRow[rb];
            s.va = ws.pathVertex[ra];
            s.vb = ws.pathVertex[rb];
            s.channel = ws.inputChannel[i];
            s.role = ws.inputRole[i];
            s.tag = path.v[j].tag;
            s.box = xSegmentBox(s.a, s.b, s.bulge, margin);
            ws.xseg.push_back(s);
        }
    }
    ws.xinputSegs = static_cast<std::int32_t>(ws.xseg.size());
}

void buildClasses(Workspace& ws)
{
    const double eps = ws.stats.eps;
    const std::size_t n = ws.xseg.size();
    ws.xclass.clear();
    ws.xclassSeg.clear();
    ws.xpiece.clear();
    ws.xowner.clear();
    ws.xstar.clear();
    ws.stats.xSegments = static_cast<std::int32_t>(n);
    ws.xcopyOf.clear();
    if (n == 0)
        return;

    // Copies: segments given by the same three doubles, or reversed
    // ((b, a, -bulge)), have one exact curve and boxes that meet, so they are in one class
    // whatever else is in it. Each joins the least segment of its copies, and only those least
    // segments are paired below: k copies of one segment cost k log k, not k^2 pairs.
    std::vector<std::int32_t>& parent = ws.xscratchA;
    parent.resize(n);
    std::iota(parent.begin(), parent.end(), 0);
    std::vector<std::int32_t>& reps = ws.xscratchC;
    {
        struct Key {
            Point a, b;
            double bulge;
        };
        auto keyOf = [&ws](std::int32_t i) {
            const XSeg& s = ws.xseg[static_cast<std::size_t>(i)];
            return lexLess(s.b, s.a) ? Key{s.b, s.a, -s.bulge} : Key{s.a, s.b, s.bulge};
        };
        // Equal keys (==, so -0.0 and 0.0 are one value) found by hashing, in index order
        // (a sort before): the first segment of a key is the least of its copies, and the
        // copies join it.
        auto keyEqual = [](const Key& p, const Key& q) {
            return p.a.x == q.a.x && p.a.y == q.a.y && p.b.x == q.b.x && p.b.y == q.b.y && p.bulge == q.bulge;
        };
        auto bitsOf = [](double v) {
            v += 0.0;                       // -0.0 as 0.0
            std::uint64_t u;
            std::memcpy(&u, &v, sizeof u);
            return u;
        };
        auto hashOf = [&bitsOf](const Key& k) {
            std::uint64_t h = 0;
            for (const double v : {k.a.x, k.a.y, k.b.x, k.b.y, k.bulge}) {
                h = (h ^ bitsOf(v)) * 0x9e3779b97f4a7c15ULL;
                h ^= h >> 29;
            }
            return h;
        };
        std::vector<std::int32_t>& table = ws.xscratchB;
        std::size_t cap = 16;
        while (cap < 2 * n)
            cap *= 2;
        table.assign(cap, -1);
        const std::size_t mask = cap - 1;
        reps.clear();
        for (std::size_t i = 0; i < n; ++i) {
            const Key k = keyOf(static_cast<std::int32_t>(i));
            std::size_t slot = static_cast<std::size_t>(hashOf(k)) & mask;
            bool copy = false;
            for (; table[slot] >= 0; slot = (slot + 1) & mask) {
                const std::int32_t j = table[slot];
                if (keyEqual(keyOf(j), k)) {
                    parent[i] = j;          // the least of its copies
                    copy = true;
                    break;
                }
            }
            if (copy)
                continue;
            table[slot] = static_cast<std::int32_t>(i);
            reps.push_back(static_cast<std::int32_t>(i));
        }
        ws.xcopyOf.assign(parent.begin(), parent.end());
    }

    // Candidate pairs of those segments: boxes that meet (each box holds its segment, so two
    // segments with a common point are a pair).
    std::vector<std::pair<std::int32_t, std::int32_t>>& pairs = ws.xscratchPairs;
    pairs.clear();
    const std::size_t nr = reps.size();
    ws.xbox.resize(nr);
    for (std::size_t i = 0; i < nr; ++i)
        ws.xbox[i] = ws.xseg[static_cast<std::size_t>(reps[i])].box;
    if (nr < 48) {
        for (std::size_t i = 0; i < nr; ++i)
            for (std::size_t j = i + 1; j < nr; ++j)
                if (BoxTree::meet(ws.xbox[i], ws.xbox[j]))
                    pairs.emplace_back(reps[i], reps[j]);
    } else {
        if (!ws.xtree.holds(ws.xbox))
            ws.xtree.build(ws.xbox);        // else the tree of the input segments of buildStruts
        ws.xtree.selfJoin(0.0, [&pairs, &reps](std::int32_t a, std::int32_t b) {
            const std::int32_t i = reps[static_cast<std::size_t>(a)], j = reps[static_cast<std::size_t>(b)];
            pairs.emplace_back(std::min(i, j), std::max(i, j));
        });
        sortPairs(ws, pairs, n);
    }

    // Classes: the connected sets of "boxes meet and one exact curve". The root of a set is its
    // least segment.
    for (const auto& pr : pairs) {
        const std::int32_t ri = rootOf(parent, pr.first), rj = rootOf(parent, pr.second);
        if (ri == rj)
            continue;
        if (!sameCurve(ws.xseg[static_cast<std::size_t>(pr.first)], ws.xseg[static_cast<std::size_t>(pr.second)]))
            continue;
        if (ri < rj)
            parent[static_cast<std::size_t>(rj)] = ri;
        else
            parent[static_cast<std::size_t>(ri)] = rj;
    }
    std::vector<std::int32_t>& clsOf = ws.xscratchB;
    clsOf.assign(n, -1);
    std::int32_t classes = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t r = static_cast<std::size_t>(rootOf(parent, static_cast<std::int32_t>(i)));
        if (clsOf[r] < 0)
            clsOf[r] = classes++;
        ws.xseg[i].cls = clsOf[r];
    }
    ws.xclass.assign(static_cast<std::size_t>(classes), XClass());
    for (std::size_t i = 0; i < n; ++i)
        ++ws.xclass[static_cast<std::size_t>(ws.xseg[i].cls)].segs;
    std::int32_t at = 0;
    for (XClass& k : ws.xclass) {
        k.firstSeg = at;
        at += k.segs;
    }
    std::vector<std::int32_t>& cursor = ws.xscratchC;
    cursor.resize(static_cast<std::size_t>(classes));
    for (std::size_t c = 0; c < ws.xclass.size(); ++c)
        cursor[c] = ws.xclass[c].firstSeg;
    ws.xclassSeg.resize(n);
    for (std::size_t i = 0; i < n; ++i)
        ws.xclassSeg[static_cast<std::size_t>(cursor[static_cast<std::size_t>(ws.xseg[i].cls)]++)] = static_cast<std::int32_t>(i);

    // Pieces, class by class.
    const double margin = 0.125 * eps;
    const XKernel XK = xKernelOfThread();     // read once (thread_locals)
    const bool fast = nodingFastPaths();
    // The scratch of the classes, kept with its capacity per thread (a warm run allocates
    // nothing).
    struct Scratch {
        std::vector<XPos> pos;
        std::vector<std::pair<int, double>> endKey;  // per end of a segment of the class
        std::vector<std::int32_t> span;              // per segment of the class: first and last position
        std::vector<std::int32_t> cov, arcPiece, fill;
        std::vector<std::uint8_t> starred;
    };
    Scratch& scratch = perThread<Scratch>();
    std::vector<XPos>& pos = scratch.pos;
    std::vector<std::pair<int, double>>& endKey = scratch.endKey;
    std::vector<std::int32_t>& span = scratch.span;
    std::vector<std::int32_t>& cov = scratch.cov;
    std::vector<std::int32_t>& arcPiece = scratch.arcPiece;
    std::vector<std::int32_t>& fill = scratch.fill;
    std::vector<std::uint8_t>& starred = scratch.starred;
    for (std::size_t c = 0; c < ws.xclass.size(); ++c) {
        XClass& K = ws.xclass[c];
        const XSeg& s0 = ws.xseg[static_cast<std::size_t>(ws.xclassSeg[static_cast<std::size_t>(K.firstSeg)])];
        K.curve = XCurve::segment(s0.a, s0.b, s0.bulge);
        K.firstPiece = static_cast<std::int32_t>(ws.xpiece.size());
        const XCurve& C = K.curve;
        const bool circle = C.bulge != 0.0;
        const int axis = (!circle && C.a.x == C.b.x) ? 1 : 0;
        if (!circle && K.segs == 1) {
            // A line class of one segment (most classes): the steps below give one piece from
            // the end of smaller key to the other, owned by the segment, and its two entries of
            // P*. Made directly, with the same values; equal keys take the general way.
            const std::int32_t si = ws.xclassSeg[static_cast<std::size_t>(K.firstSeg)];
            const XSeg& S = ws.xseg[static_cast<std::size_t>(si)];
            const double ka = axis == 1 ? S.a.y : S.a.x, kb = axis == 1 ? S.b.y : S.b.x;
            if (ka != kb) {
                const bool forward = ka < kb;
                const Point ps = forward ? S.a : S.b, pe = forward ? S.b : S.a;
                XPieceRec P;
                P.cls = static_cast<std::int32_t>(c);
                P.x.curve = C;
                P.x.half = 0;
                P.x.s = XPoint::at(ps);
                P.x.e = XPoint::at(pe);
                P.endSeg[0] = 2 * si + (forward ? 0 : 1);
                P.endSeg[1] = 2 * si + (forward ? 1 : 0);
                P.firstOwner = static_cast<std::int32_t>(ws.xowner.size());
                P.owners = 1;
                const Ld sx = ps.x, sy = ps.y, ex = pe.x, ey = pe.y;
                P.box = boxOf(std::min(sx, ex), std::min(sy, ey), std::max(sx, ex), std::max(sy, ey), margin);
                const std::int32_t pi = static_cast<std::int32_t>(ws.xpiece.size());
                ws.xpiece.push_back(P);
                K.pieces = 1;
                XOwnerRef o;
                o.seg = si;
                o.dir = static_cast<std::int8_t>(forward ? 1 : -1);
                ws.xowner.push_back(o);
                for (int e = 0; e < 2; ++e) {
                    XStar st;
                    st.a = pi;
                    st.b = -1;
                    st.index = static_cast<std::int8_t>(e);
                    ws.xstar.push_back(st);
                }
                continue;
            }
        }
        CircleL cl;
        XPiece upper, lower;
        if (circle) {
            cl = circleL(C.a, C.b, C.bulge);
            upper.curve = lower.curve = C;
            upper.half = 1;
            upper.s = XPoint::extreme(C, 1);
            upper.e = XPoint::extreme(C, -1);
            lower.half = -1;
            lower.s = XPoint::extreme(C, -1);
            lower.e = XPoint::extreme(C, 1);
        }
        pos.clear();
        endKey.clear();
        for (std::int32_t k = 0; k < K.segs; ++k) {
            const std::int32_t si = ws.xclassSeg[static_cast<std::size_t>(K.firstSeg + k)];
            const XSeg& S = ws.xseg[static_cast<std::size_t>(si)];
            for (int end = 0; end < 2; ++end) {
                const Point p = end == 0 ? S.a : S.b;
                XPos q;
                q.x = XPoint::at(p);
                q.endSeg = 2 * si + end;
                q.ax = p.x;
                q.ay = p.y;
                if (!circle) {
                    q.band = 0;
                    q.key = axis == 1 ? p.y : p.x;
                } else {
                    // A stored end lies on the circle; it is on the closed upper half where y >= cy
                    // and on the lower where y <= cy. Where the long double centre (within
                    // circleSlack of the true one) decides the side, the two decisions of X7 are
                    // made here, counted and injectable as theirs.
                    bool up = false, lo = false, decided = false;
                    if (fast) {
                        const Ld dy = static_cast<Ld>(p.y) - cl.cy, slack = Ld(2.0) * circleSlack(cl);
                        if ((dy > slack || dy < -slack) && xKernelShortcut(XK, XFamily::X7) &&
                            xKernelShortcut(XK, XFamily::X7)) {
                            up = dy > Ld(0.0);
                            lo = !up;
                            decided = true;
                        }
                    }
                    if (!decided) {
                        const int side = xEndFromCentre(XCurve::segment(S.a, S.b, S.bulge), end, 1);
                        up = side >= 0;
                        lo = side <= 0;
                    }
                    if (up && lo)
                        q.band = xEndFromCentre(XCurve::segment(S.a, S.b, S.bulge), end, 0) > 0 ? 0 : 2;   // rightmost, or leftmost
                    else
                        q.band = up ? 1 : 3;
                    q.key = q.band == 1 ? -p.x : (q.band == 3 ? p.x : 0.0);
                }
                endKey.emplace_back(q.band, q.key);
                pos.push_back(q);
            }
        }
        if (circle) {
            XPos r;
            r.x = XPoint::extreme(C, 1);
            r.band = 0;
            r.ax = cl.cx + cl.r;
            r.ay = cl.cy;
            pos.push_back(r);
            XPos l;
            l.x = XPoint::extreme(C, -1);
            l.band = 2;
            l.ax = cl.cx - cl.r;
            l.ay = cl.cy;
            pos.push_back(l);
        }
        std::sort(pos.begin(), pos.end(), posLess);
        pos.erase(std::unique(pos.begin(), pos.end(), posSame), pos.end());
        const std::int32_t np = static_cast<std::int32_t>(pos.size());
        const std::int32_t arcs = circle ? np : np - 1;
        auto next = [circle, np](std::int32_t t) { return circle ? (t + 1) % np : t + 1; };
        auto find = [&pos](const std::pair<int, double>& k) {
            XPos probe;
            probe.band = k.first;
            probe.key = k.second;
            probe.endSeg = -1;
            // The first position with (band, key) >= k: equal to k, since k is a position.
            const auto it = std::lower_bound(pos.begin(), pos.end(), probe, [](const XPos& a, const XPos& b) {
                if (a.band != b.band)
                    return a.band < b.band;
                return a.key < b.key;
            });
            return static_cast<std::int32_t>(it - pos.begin());
        };

        // The owner intervals and the arcs they cover.
        cov.assign(static_cast<std::size_t>(std::max(arcs, 0)), 0);
        span.resize(2 * static_cast<std::size_t>(K.segs));
        for (std::int32_t k = 0; k < K.segs; ++k) {
            const XSeg& S = ws.xseg[static_cast<std::size_t>(ws.xclassSeg[static_cast<std::size_t>(K.firstSeg + k)])];
            const std::int32_t ia = find(endKey[2 * static_cast<std::size_t>(k)]);
            const std::int32_t ib = find(endKey[2 * static_cast<std::size_t>(k) + 1]);
            const bool forward = circle ? S.bulge > 0.0 : ia < ib;
            const std::int32_t from = forward ? ia : ib, to = forward ? ib : ia;
            span[2 * static_cast<std::size_t>(k)] = from;
            span[2 * static_cast<std::size_t>(k) + 1] = to;
            for (std::int32_t t = from; t != to; t = next(t))
                ++cov[static_cast<std::size_t>(t)];
        }

        // The pieces: the covered arcs.
        arcPiece.assign(cov.size(), -1);
        std::int32_t owners = static_cast<std::int32_t>(ws.xowner.size());
        for (std::int32_t t = 0; t < arcs; ++t) {
            if (cov[static_cast<std::size_t>(t)] == 0)
                continue;
            const std::int32_t u = next(t);
            XPieceRec P;
            P.cls = static_cast<std::int32_t>(c);
            P.x.curve = C;
            P.x.half = static_cast<std::int8_t>(circle ? (pos[static_cast<std::size_t>(t)].band <= 1 ? 1 : -1) : 0);
            P.x.s = pos[static_cast<std::size_t>(t)].x;
            P.x.e = pos[static_cast<std::size_t>(u)].x;
            P.endSeg[0] = pos[static_cast<std::size_t>(t)].endSeg;
            P.endSeg[1] = pos[static_cast<std::size_t>(u)].endSeg;
            P.firstOwner = owners;
            P.owners = cov[static_cast<std::size_t>(t)];
            owners += P.owners;
            // The box: the ends, and the top or bottom of the circle where it lies between them.
            const XPos& ps = pos[static_cast<std::size_t>(t)];
            const XPos& pe = pos[static_cast<std::size_t>(u)];
            Ld x0 = std::min(ps.ax, pe.ax), x1 = std::max(ps.ax, pe.ax);
            Ld y0 = std::min(ps.ay, pe.ay), y1 = std::max(ps.ay, pe.ay);
            Ld grow = margin;
            if (circle) {
                if (cl.cx >= x0 && cl.cx <= x1) {
                    if (P.x.half > 0)
                        y1 = std::max(y1, cl.cy + cl.r);
                    else
                        y0 = std::min(y0, cl.cy - cl.r);
                }
                grow += circleSlack(cl);
            }
            P.box = boxOf(x0, y0, x1, y1, grow);
            arcPiece[static_cast<std::size_t>(t)] = static_cast<std::int32_t>(ws.xpiece.size());
            ws.xpiece.push_back(P);
        }
        K.pieces = static_cast<std::int32_t>(ws.xpiece.size()) - K.firstPiece;

        // The x-extremes that end a piece, rounded (X2) and welded (class 1), in position order.
        for (std::int32_t i = 0; i < np; ++i) {
            XPos& q = pos[static_cast<std::size_t>(i)];
            if (q.endSeg >= 0 || !circle)
                continue;
            const std::int32_t before = (i - 1 + np) % np;
            const std::int32_t asStart = arcPiece[static_cast<std::size_t>(i)];
            const std::int32_t asEnd = arcPiece[static_cast<std::size_t>(before)];
            if (asStart < 0 && asEnd < 0)
                continue;
            Point r = xRoundPoint(q.x, eps);
            if (!finite(r)) {
                // Never inside the domain (Theorem 14 (b)): a kernel error, counted (node
                // and construct() then fail); a finite point stands in so that the run can end.
                ++ws.stats.kernelErrors;
                r = ws.xseg[static_cast<std::size_t>(ws.xclassSeg[static_cast<std::size_t>(K.firstSeg)])].a;
            }
            q.vertex = weldExact(ws, r, VertexConstructed, -1, nullptr);
            if (asStart >= 0)
                ws.xpiece[static_cast<std::size_t>(asStart)].v0 = q.vertex;
            if (asEnd >= 0)
                ws.xpiece[static_cast<std::size_t>(asEnd)].v1 = q.vertex;
        }

        // The owners of every piece, in the order of the segments.
        ws.xowner.resize(static_cast<std::size_t>(owners));
        fill.resize(static_cast<std::size_t>(K.pieces));
        for (std::int32_t p = 0; p < K.pieces; ++p)
            fill[static_cast<std::size_t>(p)] = ws.xpiece[static_cast<std::size_t>(K.firstPiece + p)].firstOwner;
        for (std::int32_t k = 0; k < K.segs; ++k) {
            const std::int32_t si = ws.xclassSeg[static_cast<std::size_t>(K.firstSeg + k)];
            const XSeg& S = ws.xseg[static_cast<std::size_t>(si)];
            const std::int32_t from = span[2 * static_cast<std::size_t>(k)], to = span[2 * static_cast<std::size_t>(k) + 1];
            const bool forward = circle ? S.bulge > 0.0 : endKey[2 * static_cast<std::size_t>(k)].second < endKey[2 * static_cast<std::size_t>(k) + 1].second;
            for (std::int32_t t = from; t != to; t = next(t)) {
                const std::int32_t p = arcPiece[static_cast<std::size_t>(t)] - K.firstPiece;
                XOwnerRef o;
                o.seg = si;
                o.dir = static_cast<std::int8_t>(forward ? 1 : -1);
                ws.xowner[static_cast<std::size_t>(fill[static_cast<std::size_t>(p)]++)] = o;
            }
        }

        // P*: every position that ends a piece, once (its vertex follows in resolvePieceEnds).
        starred.assign(static_cast<std::size_t>(np), 0);
        for (std::int32_t t = 0; t < arcs; ++t) {
            const std::int32_t p = arcPiece[static_cast<std::size_t>(t)];
            if (p < 0)
                continue;
            const std::int32_t ends[2] = {t, next(t)};
            for (int e = 0; e < 2; ++e) {
                if (starred[static_cast<std::size_t>(ends[e])])
                    continue;
                starred[static_cast<std::size_t>(ends[e])] = 1;
                XStar st;
                st.a = p;
                st.b = -1;
                st.index = static_cast<std::int8_t>(e);
                ws.xstar.push_back(st);
            }
        }
    }
    ws.stats.xClasses = classes;
    ws.stats.xPieces = static_cast<std::int32_t>(ws.xpiece.size());
}

void resolvePieceEnds(Workspace& ws)
{
    for (XPieceRec& P : ws.xpiece) {
        for (int e = 0; e < 2; ++e) {
            const std::int32_t ref = P.endSeg[e];
            if (ref < 0)
                continue;
            const XSeg& s = ws.xseg[static_cast<std::size_t>(ref / 2)];
            (e == 0 ? P.v0 : P.v1) = ref % 2 == 0 ? s.va : s.vb;
        }
    }
    for (XStar& s : ws.xstar) {
        if (s.b >= 0)
            continue;
        const XPieceRec& P = ws.xpiece[static_cast<std::size_t>(s.a)];
        s.vertex = s.index == 0 ? P.v0 : P.v1;
    }
}

} // namespace detail
} // namespace camclip
