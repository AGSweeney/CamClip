// CamClip v1. SPDX-License-Identifier: MIT

#include "contact_oracle.h"

#include <cmath>

namespace camclip {
namespace test {

namespace {

const RealL kPiL = 3.14159265358979323846264338327950288L;

// A decision and whether it is certain: the exact quantity is at least delta from the
// threshold, so that rounding in the kernel cannot turn it.
struct Dec {
    bool v;
    bool sure;
};

Dec le(RealL value, RealL threshold, RealL delta)
{
    Dec d;
    d.v = value <= threshold;
    d.sure = std::fabs(value - threshold) >= delta;
    return d;
}

Dec gt(RealL value, RealL threshold, RealL delta)
{
    Dec d = le(value, threshold, delta);
    d.v = !d.v;
    return d;
}

Dec both(Dec a, Dec b)
{
    Dec d;
    d.v = a.v && b.v;
    d.sure = (a.sure && !a.v) || (b.sure && !b.v) || (a.sure && b.sure);
    return d;
}

Dec either(Dec a, Dec b)
{
    Dec d;
    d.v = a.v || b.v;
    d.sure = (a.sure && a.v) || (b.sure && b.v) || (a.sure && b.sure);
    return d;
}

struct Ctx {
    RealL eps, delta;
    bool  certain = true;
    const char* why = nullptr;
    bool take(Dec d, const char* what)
    {
        if (!d.sure) {
            if (certain)
                why = what;
            certain = false;
        }
        return d.v;
    }
};

RealL hyp(RealL x, RealL y)
{
    return std::sqrt(x * x + y * y);
}

// Rule 4 of the kernel: within eps of an end (onPiece), or within the extent: the
// projection onto the curve is in the range [s0, s1]. Computed points need the extent.
Dec withinExtent(const RefPiece& P, RealL x, RealL y, const Ctx& c)
{
    RealL s = refParam(P.cv, x, y);
    if (P.cv.arc) {
        const RealL period = 2.0L * kPiL * P.cv.r;
        const RealL mid = 0.5L * (P.s0 + P.s1);
        if (s - mid > 0.5L * period)
            s -= period;
        else if (s - mid < -0.5L * period)
            s += period;
    }
    const RealL inside = (s - P.s0) < (P.s1 - s) ? (s - P.s0) : (P.s1 - s);   // > 0 inside
    return le(-inside, 0.0L, c.delta);
}

Dec onPiece(const RefPiece& P, RealL x, RealL y, const Ctx& c)
{
    const RealL d0 = hyp(x - P.p0.x, y - P.p0.y);
    const RealL d1 = hyp(x - P.p1.x, y - P.p1.y);
    const Dec nearEnd = le(d0 < d1 ? d0 : d1, c.eps, c.delta);
    return either(nearEnd, withinExtent(P, x, y, c));
}

RealL wrapParam(const RefPiece& P, RealL s)
{
    if (P.cv.arc) {
        const RealL period = 2.0L * kPiL * P.cv.r;
        const RealL mid = 0.5L * (P.s0 + P.s1);
        if (s - mid > 0.5L * period)
            s -= period;
        else if (s - mid < -0.5L * period)
            s += period;
    }
    if (s < P.s0)
        s = P.s0;
    if (s > P.s1)
        s = P.s1;
    return s;
}

RealL paramOn(const RefPiece& P, RealL x, RealL y)
{
    return wrapParam(P, refParam(P.cv, x, y));
}

struct Known {
    RealL x, y, tA, tB;
    int   endA, endB;
    bool  shared;
};

struct Cand {
    RealL   x, y, gap;
    RealL   cond;       // touches: how the rounding of a centre moves the point (1 + r / D)
    RefKind kind;
};

int lineLine(const RefPiece& A, const RefPiece& B, Ctx& c, Cand* out)
{
    const RefCurve& a = A.cv;
    const RefCurve& b = B.cv;
    const RealL den = a.ux * b.uy - a.uy * b.ux;
    const RealL la = A.s1 - A.s0, lb = B.s1 - B.s0;
    const RealL longer = la > lb ? la : lb;
    if (!c.take(gt(std::fabs(den) * longer, c.eps, c.delta), "parallel lines"))
        return 0;
    const RealL wx = b.ax - a.ax, wy = b.ay - a.ay;
    const RealL s = (wx * b.uy - wy * b.ux) / den;
    out[0].x = a.ax + s * a.ux;
    out[0].y = a.ay + s * a.uy;
    out[0].gap = 0;
    out[0].cond = 0;
    out[0].kind = RefKind::Cross;
    return 1;
}

int lineArc(const RefCurve& line, const RefCurve& arc, Ctx& c, Cand* out)
{
    const RealL nx = -line.uy, ny = line.ux;
    const RealL h = (arc.cx - line.ax) * nx + (arc.cy - line.ay) * ny;
    const RealL ah = std::fabs(h), r = arc.r;
    if (c.take(gt(ah, r + c.eps, c.delta), "line misses circle"))
        return 0;
    if (c.take(le(std::fabs(ah - r), c.eps, c.delta), "line touches circle")) {
        const RealL towards = h >= 0 ? -1.0L : 1.0L;
        const RealL m = 0.5L * (ah + r);
        out[0].x = arc.cx + towards * m * nx;
        out[0].y = arc.cy + towards * m * ny;
        out[0].gap = std::fabs(ah - r);
        out[0].cond = 1;
        out[0].kind = RefKind::Touch;
        return 1;
    }
    const RealL qx = arc.cx - h * nx, qy = arc.cy - h * ny;
    const RealL s = std::sqrt((r - ah) * (r + ah));
    out[0].x = qx - s * line.ux;
    out[0].y = qy - s * line.uy;
    out[1].x = qx + s * line.ux;
    out[1].y = qy + s * line.uy;
    out[0].gap = out[1].gap = 0;
    out[0].cond = out[1].cond = 0;
    out[0].kind = out[1].kind = RefKind::Cross;
    return 2;
}

int arcArc(const RefCurve& a, const RefCurve& b, Ctx& c, Cand* out)
{
    const RealL dx = b.cx - a.cx, dy = b.cy - a.cy;
    const RealL D = hyp(dx, dy);
    const RealL dr = std::fabs(a.r - b.r);
    // One circle: each circle within eps of the other everywhere (the farthest pair of points
    // on a ray from either centre is D + dr apart).
    if (c.take(le(D + dr, c.eps, c.delta), "one circle"))
        return 0;
    if (c.take(either(gt(D, a.r + b.r + c.eps, c.delta), le(D, dr - c.eps, c.delta)), "circles apart"))
        return 0;
    const RealL ux = dx / D, uy = dy / D;                  // from a's centre to b's
    const RealL outer = D - (a.r + b.r);
    if (c.take(le(std::fabs(outer), c.eps, c.delta), "circles touch outside")) {
        // Closest points a.c + ra u and b.c - rb u.
        const RealL m = 0.5L * (a.r + (D - b.r));
        out[0].x = a.cx + m * ux;
        out[0].y = a.cy + m * uy;
        out[0].gap = std::fabs(outer);
        out[0].cond = 1 + (a.r < b.r ? a.r : b.r) / D;
        out[0].kind = RefKind::Touch;
        return 1;
    }
    const RealL inner = D - dr;
    if (c.take(le(std::fabs(inner), c.eps, c.delta), "circles touch inside")) {
        // Closest points on the side of the small circle away from the large centre.
        RealL m;
        if (a.r >= b.r)
            m = 0.5L * (a.r + (D + b.r));                   // a.c + ra u and b.c + rb u
        else
            m = 0.5L * (-a.r + (D - b.r));                  // a.c - ra u and b.c - rb u
        out[0].x = a.cx + m * ux;
        out[0].y = a.cy + m * uy;
        out[0].gap = std::fabs(inner);
        out[0].cond = 1 + (a.r < b.r ? a.r : b.r) / D;
        out[0].kind = RefKind::Touch;
        return 1;
    }
    // From the centre of the smaller circle: from the larger one, (R - along)(R + along)
    // would lose R ulp(R) / h along the curves even in long double (for R = 5e3 and a half
    // chord of 4e-6, some 600 eps of a case of size 1).
    const bool fromA = a.r <= b.r;
    const RealL rs = fromA ? a.r : b.r, rl = fromA ? b.r : a.r;
    const RealL ox = fromA ? a.cx : b.cx, oy = fromA ? a.cy : b.cy;
    const RealL wx = fromA ? ux : -ux, wy = fromA ? uy : -uy;   // towards the other centre
    const RealL along = (D * D + (rs - rl) * (rs + rl)) / (2.0L * D);
    RealL h2 = (rs - along) * (rs + along);
    if (h2 < 0)
        h2 = 0;
    const RealL hh = std::sqrt(h2);
    out[0].x = ox + along * wx + hh * wy;
    out[0].y = oy + along * wy - hh * wx;
    out[1].x = ox + along * wx - hh * wy;
    out[1].y = oy + along * wy + hh * wx;
    out[0].gap = out[1].gap = 0;
    out[0].cond = out[1].cond = 0;
    out[0].kind = out[1].kind = RefKind::Cross;
    return 2;
}

// The parameters on A's curve where the distance from B's curve can have an extreme inside a
// stretch, found from the geometry of the two curves: a line A, the foot of B's centre; a
// circle A, the two points of A on the line through its centre that is parallel to B's
// normal (B a line) or passes through B's centre (B a circle). Brought next to the piece's
// range.
int criticalOn(const RefPiece& A, const RefCurve& b, RealL* s)
{
    const RefCurve& a = A.cv;
    if (!a.arc) {
        if (!b.arc)
            return 0;
        s[0] = (b.cx - a.ax) * a.ux + (b.cy - a.ay) * a.uy;
        return 1;
    }
    RealL wx, wy;
    if (!b.arc) {
        wx = -b.uy;
        wy = b.ux;
    } else {
        wx = b.cx - a.cx;
        wy = b.cy - a.cy;
        if (hyp(wx, wy) == 0)
            return 0;
    }
    const RealL th = std::atan2(wy, wx);
    for (int i = 0; i < 2; ++i) {
        const RealL t = th + (i ? kPiL : 0.0L);
        RealL v = refParam(a, a.cx + a.r * std::cos(t), a.cy + a.r * std::sin(t));
        const RealL period = 2.0L * kPiL * a.r;
        const RealL mid = 0.5L * (A.s0 + A.s1);
        if (v - mid > 0.5L * period)
            v -= period;
        else if (v - mid < -0.5L * period)
            v += period;
        s[i] = v;
    }
    return 2;
}

// The largest distance from b at the middle of the part [t0, t1] of A's curve and at its
// critical points inside it; with the ends, the largest of the whole part.
RealL midCritDist(const RefPiece& A, const RefCurve& b, RealL t0, RealL t1)
{
    if (t1 < t0) {
        const RealL t = t0;
        t0 = t1;
        t1 = t;
    }
    RealL x, y;
    refPointAt(A.cv, 0.5L * (t0 + t1), x, y);
    RealL m = std::fabs(refSd(b, x, y));
    RealL crit[2];
    const int n = criticalOn(A, b, crit);
    for (int k = 0; k < n; ++k) {
        if (!(crit[k] > t0 && crit[k] < t1))
            continue;
        refPointAt(A.cv, crit[k], x, y);
        const RealL d = std::fabs(refSd(b, x, y));
        if (d > m)
            m = d;
    }
    return m;
}

} // namespace

RefCurve refCurveOf(Point a, Point b, double bulge)
{
    RefCurve cv;
    cv.ax = a.x;
    cv.ay = a.y;
    const RealL dx = static_cast<RealL>(b.x) - a.x;
    const RealL dy = static_cast<RealL>(b.y) - a.y;
    const RealL c = hyp(dx, dy);
    if (bulge == 0.0) {
        cv.arc = false;
        cv.ux = dx / c;
        cv.uy = dy / c;
        return cv;
    }
    const RealL bl = bulge;
    cv.arc = true;
    // Centre m + n c (1 - b^2) / (4 b), n the unit left normal of the chord.
    const RealL f = (1.0L - bl * bl) / (4.0L * bl);
    cv.cx = 0.5L * (static_cast<RealL>(a.x) + b.x) - dy * f;
    cv.cy = 0.5L * (static_cast<RealL>(a.y) + b.y) + dx * f;
    cv.r = c * (1.0L + bl * bl) / (4.0L * std::fabs(bl));
    cv.dir = bulge > 0 ? 1 : -1;
    cv.a0 = std::atan2(cv.ay - cv.cy, cv.ax - cv.cx);
    return cv;
}

RealL refSd(const RefCurve& cv, RealL x, RealL y)
{
    if (!cv.arc)
        return -(cv.ux * (y - cv.ay) - cv.uy * (x - cv.ax));
    return cv.dir * (hyp(x - cv.cx, y - cv.cy) - cv.r);
}

RealL refParam(const RefCurve& cv, RealL x, RealL y)
{
    if (!cv.arc)
        return (x - cv.ax) * cv.ux + (y - cv.ay) * cv.uy;
    RealL rel = cv.dir * (std::atan2(y - cv.cy, x - cv.cx) - cv.a0);
    while (rel > kPiL)
        rel -= 2.0L * kPiL;
    while (rel <= -kPiL)
        rel += 2.0L * kPiL;
    return rel * cv.r;
}

void refPointAt(const RefCurve& cv, RealL s, RealL& x, RealL& y)
{
    if (!cv.arc) {
        x = cv.ax + s * cv.ux;
        y = cv.ay + s * cv.uy;
        return;
    }
    const RealL th = cv.a0 + cv.dir * (s / cv.r);
    x = cv.cx + cv.r * std::cos(th);
    y = cv.cy + cv.r * std::sin(th);
}

void refTangent(const RefCurve& cv, RealL x, RealL y, RealL& tx, RealL& ty)
{
    if (!cv.arc) {
        tx = cv.ux;
        ty = cv.uy;
        return;
    }
    const RealL rx = x - cv.cx, ry = y - cv.cy;
    const RealL len = hyp(rx, ry);
    tx = -cv.dir * ry / len;
    ty = cv.dir * rx / len;
}

RealL refSegLength(Point a, Point b, double bulge)
{
    const RealL dx = static_cast<RealL>(b.x) - a.x;
    const RealL dy = static_cast<RealL>(b.y) - a.y;
    const RealL c = hyp(dx, dy);
    if (bulge == 0.0)
        return c;
    const RealL bl = std::fabs(static_cast<RealL>(bulge));
    const RealL r = c * (1.0L + bl * bl) / (4.0L * bl);
    return r * 4.0L * std::atan(bl);
}

// The largest distance from b of the part [t0, t1] of A's curve: at an end, or at a
// critical point inside it.
RealL refStretchDist(const RefPiece& A, const RefCurve& b, RealL t0, RealL t1)
{
    if (t1 < t0) {
        const RealL t = t0;
        t0 = t1;
        t1 = t;
    }
    RealL m = midCritDist(A, b, t0, t1);
    for (RealL t : {t0, t1}) {
        RealL x, y;
        refPointAt(A.cv, t, x, y);
        const RealL d = std::fabs(refSd(b, x, y));
        if (d > m)
            m = d;
    }
    return m;
}

RealL refParamOnPiece(const RefPiece& P, RealL x, RealL y)
{
    return paramOn(P, x, y);
}

RefContacts refContacts(const RefPiece& A, const RefPiece& B, double epsIn, double deltaIn)
{
    RefContacts res;
    Ctx c;
    c.eps = epsIn;
    c.delta = deltaIn;

    Known known[4];
    int nk = 0;
    bool doneA[2] = {false, false}, doneB[2] = {false, false};
    const Point ea[2] = {A.p0, A.p1}, eb[2] = {B.p0, B.p1};
    const RealL sa[2] = {A.s0, A.s1}, sb[2] = {B.s0, B.s1};
    const int va[2] = {A.v0, A.v1}, vb[2] = {B.v0, B.v1};

    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            if (doneA[i] || doneB[j])
                continue;
            const bool shared = va[i] >= 0 && va[i] == vb[j];
            if (!shared && !(ea[i].x == eb[j].x && ea[i].y == eb[j].y))
                continue;
            Known& k = known[nk++];
            k.x = ea[i].x;
            k.y = ea[i].y;
            k.tA = sa[i];
            k.tB = sb[j];
            k.endA = i;
            k.endB = j;
            k.shared = shared;
            doneA[i] = doneB[j] = true;
        }
    }
    for (int i = 0; i < 2; ++i) {
        if (doneA[i])
            continue;
        const RealL x = ea[i].x, y = ea[i].y;
        if (!c.take(both(le(std::fabs(refSd(B.cv, x, y)), c.eps, c.delta), onPiece(B, x, y, c)), "end of A on B"))
            continue;
        Known& k = known[nk++];
        k.x = x;
        k.y = y;
        k.tA = sa[i];
        k.tB = paramOn(B, x, y);
        k.endA = i;
        k.endB = -1;
        k.shared = false;
    }
    for (int j = 0; j < 2; ++j) {
        if (doneB[j])
            continue;
        const RealL x = eb[j].x, y = eb[j].y;
        if (!c.take(both(le(std::fabs(refSd(A.cv, x, y)), c.eps, c.delta), onPiece(A, x, y, c)), "end of B on A"))
            continue;
        Known& k = known[nk++];
        k.x = x;
        k.y = y;
        k.tA = paramOn(A, x, y);
        k.tB = sb[j];
        k.endA = -1;
        k.endB = j;
        k.shared = false;
    }
    for (int i = 1; i < nk; ++i) {
        const Known x = known[i];
        int j = i - 1;
        while (j >= 0 && (x.tA < known[j].tA || (x.tA == known[j].tA && x.tB < known[j].tB))) {
            known[j + 1] = known[j];
            --j;
        }
        known[j + 1] = x;
    }

    // Overlaps.
    int lastEnd = -1;
    for (int i = 0; i + 1 < nk; ++i) {
        const Known& x = known[i];
        const Known& y = known[i + 1];
        const RealL gapT = y.tA - x.tA;
        const RealL dxy = hyp(y.x - x.x, y.y - x.y);
        if (gapT < c.delta && dxy > c.eps + c.delta)
            c.take(Dec{true, false}, "order of two ends");   // the order of the two may turn
        if (!(gapT > 0))
            continue;
        if (!c.take(gt(dxy, c.eps, c.delta), "length of a stretch"))
            continue;
        RealL mx, my;
        refPointAt(A.cv, 0.5L * (x.tA + y.tA), mx, my);
        if (!c.take(both(le(std::fabs(refSd(B.cv, mx, my)), c.eps, c.delta), onPiece(B, mx, my, c)), "middle of a stretch"))
            continue;
        // Every point of the stretch within eps of B: the extremes of the distance inside it
        // are at the critical points of the two curves.
        RealL crit[2];
        const int ncrit = criticalOn(A, B.cv, crit);
        Dec all{true, true};
        for (int k = 0; k < ncrit; ++k) {
            const RealL s = crit[k];
            if (!(s > x.tA - c.delta && s < y.tA + c.delta))
                continue;
            RealL px, py;
            refPointAt(A.cv, s, px, py);
            const Dec near = le(std::fabs(refSd(B.cv, px, py)), c.eps, c.delta);
            if (s > x.tA + c.delta && s < y.tA - c.delta)
                all = both(all, near);
            else if (!(near.v && near.sure))
                all = both(all, Dec{true, false});      // at an end: inside or not may turn
        }
        if (!c.take(all, "critical point of a stretch"))
            continue;
        if (lastEnd == i && res.overlaps > 0) {
            res.o[res.overlaps - 1].tA1 = y.tA;
            res.o[res.overlaps - 1].tB1 = y.tB;
        } else {
            RefOverlap& o = res.o[res.overlaps++];
            o.tA0 = x.tA;
            o.tA1 = y.tA;
            o.tB0 = x.tB;
            o.tB1 = y.tB;
        }
        lastEnd = i + 1;
    }

    // Interior points.
    Cand cand[2];
    int nc;
    if (!A.cv.arc && !B.cv.arc)
        nc = lineLine(A, B, c, cand);
    else if (!A.cv.arc)
        nc = lineArc(A.cv, B.cv, c, cand);
    else if (!B.cv.arc)
        nc = lineArc(B.cv, A.cv, c, cand);
    else
        nc = arcArc(A.cv, B.cv, c, cand);

    RefContact kept[2];
    int nkept = 0;
    for (int i = 0; i < nc; ++i) {
        const Cand& q = cand[i];
        // A computed point is placed along the curves only to within its conditioning
        // (G2): eps / 16 / sin(phi / 2) for a crossing at the angle phi, since the
        // formulas place it within eps / 16 of both curves (the kernel's
        // guarantee K4). A touch is placed from a centre: on the normal through it (a line)
        // or on the line of the two centres, whose direction a rounding of eps / 16 in a
        // centre turns by eps / 16 / D; the point moves by eps / 16 (1 + r / D), r the smaller
        // radius (the kernel's guarantee K4p). The decisions about the point are certain only
        // outside that.
        Ctx cc = c;
        cc.certain = true;
        RealL along;
        if (q.kind == RefKind::Cross) {
            RealL ax, ay, bx, by;
            refTangent(A.cv, q.x, q.y, ax, ay);
            refTangent(B.cv, q.x, q.y, bx, by);
            RealL cosPhi = std::fabs(ax * bx + ay * by);
            if (cosPhi > 1)
                cosPhi = 1;
            const RealL sh = std::sqrt(0.5L * (1 - cosPhi));
            along = sh > 0 ? c.eps / 16 / sh : 1e300L;
        } else {
            along = c.eps / 16 * q.cond;
        }
        if (along > cc.delta)
            cc.delta = along;
        // The places the kernel's point may have: q itself and, for a crossing, the corners of
        // the rhombus of points within eps / 16 of both curves (on the bisectors of the two
        // tangents, eps / 16 / sin(phi / 2) and eps / 16 / cos(phi / 2) from q); for a touch,
        // q moved by its conditioning along the tangent.
        RealL sx[5], sy[5];
        int ns = 0;
        sx[ns] = q.x;
        sy[ns++] = q.y;
        {
            RealL ax, ay, bx, by;
            refTangent(A.cv, q.x, q.y, ax, ay);
            refTangent(B.cv, q.x, q.y, bx, by);
            if (ax * bx + ay * by < 0) {
                bx = -bx;
                by = -by;
            }
            if (q.kind == RefKind::Cross) {
                RealL ux = ax + bx, uy = ay + by;            // the bisector of the acute angle
                RealL vx = ax - bx, vy = ay - by;
                const RealL lu = hyp(ux, uy), lv = hyp(vx, vy);
                const RealL e16 = c.eps / 16;
                // |a + b| = 2 cos(phi / 2), |a - b| = 2 sin(phi / 2).
                const RealL du = lv > 0 ? e16 / (0.5L * lv) : 1e300L;
                const RealL dv = lu > 0 ? e16 / (0.5L * lu) : 1e300L;
                ux /= lu;
                uy /= lu;
                if (lv > 0) {
                    vx /= lv;
                    vy /= lv;
                } else {
                    vx = -uy;
                    vy = ux;
                }
                const RealL dx[4] = {du * ux, -du * ux, dv * vx, -dv * vx};
                const RealL dy[4] = {du * uy, -du * uy, dv * vy, -dv * vy};
                for (int k = 0; k < 4; ++k) {
                    sx[ns] = q.x + dx[k];
                    sy[ns++] = q.y + dy[k];
                }
            } else {
                const RealL d = c.eps / 16 * q.cond;
                sx[ns] = q.x + d * ax;
                sy[ns++] = q.y + d * ay;
                sx[ns] = q.x - d * ax;
                sy[ns++] = q.y - d * ay;
            }
        }
        // The same meeting as a known point: within eps / 2 of it, or joined to it by a part
        // of each piece that stays within eps of the other curve (tested, as the kernel's
        // rule is written, at its middle and its critical points: its ends are within eps).
        // The second is decided on every place the kernel's point may have.
        Dec nearKnown{false, true};
        for (int j = 0; j < nk; ++j) {
            nearKnown = either(nearKnown, le(hyp(q.x - known[j].x, q.y - known[j].y),
                                             0.5L * cc.eps, cc.delta));
            RealL lo = 0, hi = 0, at = 0;
            for (int k = 0; k < ns; ++k) {
                const RealL ma = midCritDist(A, B.cv, known[j].tA, paramOn(A, sx[k], sy[k]));
                const RealL mb = midCritDist(B, A.cv, known[j].tB, paramOn(B, sx[k], sy[k]));
                const RealL m = ma > mb ? ma : mb;
                if (k == 0)
                    lo = hi = at = m;
                lo = m < lo ? m : lo;
                hi = m > hi ? m : hi;
            }
            Dec joined;
            joined.v = at <= c.eps;
            joined.sure = hi <= c.eps - c.delta || lo > c.eps + c.delta;
            nearKnown = either(nearKnown, joined);
        }
        Dec outside = both(withinExtent(A, q.x, q.y, cc), withinExtent(B, q.x, q.y, cc));
        outside.v = !outside.v;
        const bool dropped = cc.take(either(nearKnown, outside), "point near an end contact or outside");
        bool inside = false;
        RealL tA = 0, tB = 0;
        if (!dropped) {
            tA = paramOn(A, q.x, q.y);
            tB = paramOn(B, q.x, q.y);
            Dec inOverlap{false, true};
            for (int j = 0; j < res.overlaps; ++j) {
                const RefOverlap& o = res.o[j];
                const RealL blo = o.tB0 < o.tB1 ? o.tB0 : o.tB1;
                const RealL bhi = o.tB0 < o.tB1 ? o.tB1 : o.tB0;
                const Dec inA = both(le(o.tA0, tA, cc.delta), le(tA, o.tA1, cc.delta));
                const Dec inB = both(le(blo, tB, cc.delta), le(tB, bhi, cc.delta));
                inOverlap = either(inOverlap, either(inA, inB));
            }
            inside = cc.take(inOverlap, "point in an overlap");
        }
        if (!cc.certain) {
            if (c.certain)
                c.why = cc.why;
            c.certain = false;
        }
        if (dropped || inside)
            continue;
        RefContact& k = kept[nkept++];
        k.x = q.x;
        k.y = q.y;
        k.tA = tA;
        k.tB = tB;
        k.gap = q.gap;
        k.cond = q.cond;
        k.kind = q.kind;
        k.endA = k.endB = -1;
    }

    for (int i = 0; i < nk; ++i) {
        if (known[i].shared)
            continue;
        RefContact& k = res.c[res.count++];
        k.x = known[i].x;
        k.y = known[i].y;
        k.tA = known[i].tA;
        k.tB = known[i].tB;
        k.gap = 0;
        k.kind = RefKind::End;
        k.endA = known[i].endA;
        k.endB = known[i].endB;
    }
    for (int i = 0; i < nkept; ++i)
        res.c[res.count++] = kept[i];
    res.certain = c.certain;
    res.why = c.why;
    return res;
}

} // namespace test
} // namespace camclip
