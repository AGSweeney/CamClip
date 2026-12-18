// CamClip v1. SPDX-License-Identifier: MIT
//
// Module kernel: contacts(A, B) with the residual check (C1), against the all-pairs reference
// in long double
// (tests/support/contact_oracle.*), which shares no code with the kernel.
//
//   E1   every pair row as a fixed case, with the structure it must have (ends,
//        crossings, touches, overlaps), in 8 orientations and 21 scales (2^-10 .. 2^10)
//   K1   a crossing is within eps / 8 of both exact curves (C1)
//   K2   a touch of curves g apart is within g / 2 + eps / 8 of both exact curves (C1)
//   K3   the structure equals the reference wherever no decision of the reference is within
//        eps / 64 of its threshold (count of disagreements per case; bound 0)
//   K4   a crossing lies where the exact crossing is: |p - x| sin(phi / 2) <= eps / 16 for
//        curves that cross at the angle phi (a point within d of both curves is within
//        d / sin(phi / 2) of their crossing, and the formulas are within eps / 16, 9.2); K4t: at a touch the curves are at most eps / 8
//        farther apart than at their closest; K4p: a touch is within eps / 16 (1 + r / D) of
//        the exact one (placed from a centre: on the normal from it to a line, or on the line
//        of two centres D apart, r the smaller radius, whose direction a rounding of a centre
//        turns by up to eps / 16 / D)
//   K5   an end contact is within eps + eps / 16 of the other exact curve (the decision at
//        eps, plus the evaluation error of sd allowed by 9.2)
//   K6   the point of a piece at the reported parameter is within eps + eps / 16 of the
//        contact (eps: an end contact is within eps of the curve or of the end it is
//        limited to; eps / 16: evaluation)
//   K7   an overlap: every point of the stretch of A within eps + eps / 16 of B's curve (the
//        kernel tests the stretch at its middle and at the critical points of the two curves
//        inside it, where alone the distance has an extreme other than at the ends; the ends
//        are known points within eps; eps / 16: evaluation)
//   K8   the ends of an overlap where the reference has them (parameters, eps / 8)
//   K9   symmetry: contacts(B, A) is contacts(A, B) with the roles exchanged, bit for bit
//   K10  no point fails the residual check (Report::kernelResiduals stays 0)
//   K11  scaling by 2^k scales every number of the result by 2^k, bit for bit; K11x the same
//        from 2^-960 to 2^1000 on random pairs and the reported pairs
//   K12  the 8 orientations give the oriented result, within eps / 64
//   K13  no interior point is the meeting a known point (end contact or shared vertex)
//        already stands for: it is more than eps / 2 from it, and between the two one of the
//        pieces leaves the eps band of the other exact curve by more than the evaluation
//        error, so the largest distance is at least eps - eps / 16;
//        measured on every pair, certain or not
//   K14  pieces on offset curves (a table with a base): every check above with
//        the reference built from the exact offset
//
// Usage: t_contacts [seed] [count]; count is the number of random cases per family.

#include <cmath>
#include <cstdio>
#include <cstring>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "camclip/options.h"
#include "camclip/types.h"
#include "check.h"
#include "contact_oracle.h"
#include "gen.h"
#include "geom/arcmath.h"
#include "geom/curve.h"
#include "kernel/contacts.h"

using namespace camclip;
using namespace camclip::test;
using camclip::detail::Contact;
using camclip::detail::ContactKind;
using camclip::detail::ContactOverlap;
using camclip::detail::ContactPiece;
using camclip::detail::ContactResult;
using camclip::detail::Curve;

namespace {

const double kPi = 3.14159265358979323846;
const RealL kPiL = 3.14159265358979323846264338327950288L;

Point pt(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

// ---- A piece of the test: a segment (the curve) and the part of it that is the piece.

struct Spec {
    Point  a, b;
    double bulge = 0.0;
    double f0 = 0.0, f1 = 1.0;     // the piece, as fractions of the segment's length
    int    v0 = -1, v1 = -1;
};

struct TP {
    Curve    table[2];         // the curve table of the piece: its curve, and a base if any
    int      index = 0;        // the piece's curve: table[index]
    RefPiece ref;
    Point    p0, p1;
    double   s0 = 0.0, s1 = 0.0;
    int      v0 = -1, v1 = -1, id = 0;
};

TP build(const Spec& s, int id)
{
    TP t;
    t.table[0] = detail::makeCurve(s.a, s.b, s.bulge);
    t.ref.cv = refCurveOf(s.a, s.b, s.bulge);
    t.id = id;
    t.v0 = s.v0;
    t.v1 = s.v1;
    if (s.f0 == 0.0 && s.f1 == 1.0) {
        t.p0 = s.a;
        t.p1 = s.b;
        t.s0 = 0.0;
        t.s1 = detail::segLength(s.a, s.b, s.bulge);
    } else {
        const RealL len = refSegLength(s.a, s.b, s.bulge);
        const RealL l0 = s.f0 * len, l1 = s.f1 * len;
        RealL x, y;
        refPointAt(t.ref.cv, l0, x, y);
        t.p0 = pt(static_cast<double>(x), static_cast<double>(y));
        refPointAt(t.ref.cv, l1, x, y);
        t.p1 = pt(static_cast<double>(x), static_cast<double>(y));
        t.s0 = static_cast<double>(l0);
        t.s1 = static_cast<double>(l1);
        if (s.f0 == 0.0) {
            t.p0 = s.a;
            t.s0 = 0.0;
        }
        if (s.f1 == 1.0) {
            t.p1 = s.b;
            t.s1 = detail::segLength(s.a, s.b, s.bulge);
        }
    }
    t.ref.p0 = t.p0;
    t.ref.p1 = t.p1;
    t.ref.s0 = t.s0;
    t.ref.s1 = t.s1;
    t.ref.v0 = t.v0;
    t.ref.v1 = t.v1;
    t.ref.id = id;
    return t;
}

ContactPiece kp(const TP& t)
{
    ContactPiece p;
    p.curves = t.table;
    p.curve = t.index;
    p.p0 = t.p0;
    p.p1 = t.p1;
    p.s0 = t.s0;
    p.s1 = t.s1;
    p.v0 = t.v0;
    p.v1 = t.v1;
    p.id = t.id;
    return p;
}

Spec transformSpec(const Spec& s, int orient, int exponent)
{
    Spec r = s;
    r.a = orient8(s.a, orient);
    r.b = orient8(s.b, orient);
    if ((orient & 7) >= 4)
        r.bulge = -s.bulge;
    r.a = pt(std::ldexp(r.a.x, exponent), std::ldexp(r.a.y, exponent));
    r.b = pt(std::ldexp(r.b.x, exponent), std::ldexp(r.b.y, exponent));
    return r;
}

// An arc from angle t0 to t1 (radians, |t1 - t0| <= pi) on the circle (c, r): the ends are
// rounded, the bulge is that of the sweep.
Spec arcSpec(Point c, double r, double t0, double t1)
{
    Spec s;
    s.a = pt(c.x + r * std::cos(t0), c.y + r * std::sin(t0));
    s.b = pt(c.x + r * std::cos(t1), c.y + r * std::sin(t1));
    s.bulge = std::tan((t1 - t0) / 4.0);
    return s;
}

Spec lineSpec(Point a, Point b)
{
    Spec s;
    s.a = a;
    s.b = b;
    return s;
}

Box boxOf(const Spec& s, Box b)
{
    detail::extendBoxBySeg(b, s.a, s.b, s.bulge);
    return b;
}

// ---- Checks of one pair.

struct Tally {
    long cases = 0;
    long uncertain = 0;
    std::map<std::string, long> why;    // the first uncertain decision, per family
};
Tally g_tally;

ContactResult exchanged(const ContactResult& r)
{
    ContactResult x = r;
    for (int i = 0; i < x.count; ++i) {
        std::swap(x.c[i].tA, x.c[i].tB);
        std::swap(x.c[i].endA, x.c[i].endB);
    }
    for (int i = 0; i < x.overlaps; ++i) {
        const ContactOverlap o = r.o[i];
        if (o.tB0 < o.tB1) {
            x.o[i].tA0 = o.tB0;
            x.o[i].tA1 = o.tB1;
            x.o[i].tB0 = o.tA0;
            x.o[i].tB1 = o.tA1;
        } else {
            x.o[i].tA0 = o.tB1;
            x.o[i].tA1 = o.tB0;
            x.o[i].tB0 = o.tA1;
            x.o[i].tB1 = o.tA0;
        }
    }
    return x;
}

bool sameBits(double a, double b)
{
    return std::memcmp(&a, &b, sizeof a) == 0;
}

// Number of fields that differ in their bits.
int bitDifferences(const ContactResult& x, const ContactResult& y)
{
    int n = 0;
    if (x.count != y.count || x.overlaps != y.overlaps || x.residualFailures != y.residualFailures)
        return 1000;
    for (int i = 0; i < x.count; ++i) {
        const Contact& a = x.c[i];
        const Contact& b = y.c[i];
        n += !sameBits(a.p.x, b.p.x) + !sameBits(a.p.y, b.p.y) + !sameBits(a.tA, b.tA) +
             !sameBits(a.tB, b.tB) + !sameBits(a.residual, b.residual) + !sameBits(a.gap, b.gap);
        n += (a.kind != b.kind) + (a.endA != b.endA) + (a.endB != b.endB) + (a.failed != b.failed);
    }
    for (int i = 0; i < x.overlaps; ++i) {
        const ContactOverlap& a = x.o[i];
        const ContactOverlap& b = y.o[i];
        n += !sameBits(a.tA0, b.tA0) + !sameBits(a.tA1, b.tA1) + !sameBits(a.tB0, b.tB0) +
             !sameBits(a.tB1, b.tB1);
    }
    return n;
}

RealL dist2(RealL x, RealL y, Point p)
{
    const RealL dx = x - p.x, dy = y - p.y;
    return std::sqrt(dx * dx + dy * dy);
}

RealL absSd(const RefPiece& P, Point p)
{
    return std::fabs(refSd(P.cv, p.x, p.y));
}

// The exact distance of the two curves at a touch (line and circle, or two circles).
RealL touchGap(const RefCurve& a, const RefCurve& b)
{
    if (!a.arc || !b.arc) {
        const RefCurve& line = a.arc ? b : a;
        const RefCurve& arc = a.arc ? a : b;
        const RealL h = (arc.cx - line.ax) * -line.uy + (arc.cy - line.ay) * line.ux;
        return std::fabs(std::fabs(h) - arc.r);
    }
    const RealL dx = b.cx - a.cx, dy = b.cy - a.cy;
    const RealL D = std::sqrt(dx * dx + dy * dy);
    const RealL outer = std::fabs(D - (a.r + b.r));
    const RealL inner = std::fabs(D - std::fabs(a.r - b.r));
    return outer < inner ? outer : inner;
}

// sin of half the acute angle between the curves at (x, y).
RealL sinHalfAngle(const RefCurve& a, const RefCurve& b, RealL x, RealL y)
{
    RealL ax, ay, bx, by;
    refTangent(a, x, y, ax, ay);
    refTangent(b, x, y, bx, by);
    RealL c = std::fabs(ax * bx + ay * by);
    if (c > 1)
        c = 1;
    return std::sqrt(0.5L * (1 - c));
}

struct Counts {
    int ends = 0, cross = 0, touch = 0, overlaps = 0;
};

Counts countsOf(const ContactResult& r)
{
    Counts c;
    for (int i = 0; i < r.count; ++i) {
        if (r.c[i].kind == ContactKind::End)
            ++c.ends;
        else if (r.c[i].kind == ContactKind::Cross)
            ++c.cross;
        else
            ++c.touch;
    }
    c.overlaps = r.overlaps;
    return c;
}

// Everything about one pair, A first in the kernel's order (A.id < B.id). Returns the
// result of contacts(A, B).
ContactResult checkPair(const TP& A, const TP& B, double eps, const char* label, bool requireCertain)
{
    ++g_tally.cases;
    const ContactPiece pa = kp(A), pb = kp(B);
    const ContactResult r = detail::contacts(pa, pb, eps);
    const ContactResult rs = detail::contacts(pb, pa, eps);

    GUARANTEE("K9 symmetry (bits)", bitDifferences(exchanged(rs), r), 0);
    GUARANTEE("K10 residual failures", r.residualFailures, 0);

    const RealL e = eps;
    for (int i = 0; i < r.count; ++i) {
        const Contact& c = r.c[i];
        const RealL dA = absSd(A.ref, c.p), dB = absSd(B.ref, c.p);
        const RealL worst = dA > dB ? dA : dB;
        if (c.kind == ContactKind::Cross) {
            GUARANTEE("K1 crossing residual", static_cast<double>(worst), eps / 8);
        } else if (c.kind == ContactKind::Touch) {
            const RealL g = touchGap(A.ref.cv, B.ref.cv);
            GUARANTEE("K2 touch residual", static_cast<double>(worst),
                      static_cast<double>(g / 2 + e / 8));
            // Where the touch is: the curves are no farther apart there than at their closest
            // by more than eps / 8. (Along the curves a touch is placed only to within
            // sqrt(eps / (4 dk)), dk the difference of the curvatures.)
            GUARANTEE("K4t touch separation", static_cast<double>(dA + dB - g), eps / 8);
        } else {
            // The end lies on its own piece by construction; the other curve is measured.
            const RealL other = c.endA >= 0 && c.endB >= 0 ? 0 : (c.endA >= 0 ? dB : dA);
            GUARANTEE("K5 end contact distance", static_cast<double>(other), eps + eps / 16);
        }
        RealL x, y;
        refPointAt(A.ref.cv, c.tA, x, y);
        const RealL k6a = dist2(x, y, c.p);
        refPointAt(B.ref.cv, c.tB, x, y);
        const RealL k6b = dist2(x, y, c.p);
        if (!GUARANTEE("K6 parameter on the piece", static_cast<double>(k6a > k6b ? k6a : k6b), eps + eps / 16))
            std::printf("  K6 %s: kind %d endA %d endB %d tA %.17g tB %.17g, off %.3g / %.3g\n", label,
                        static_cast<int>(c.kind), c.endA, c.endB, c.tA, c.tB,
                        static_cast<double>(k6a), static_cast<double>(k6b));
        if (c.kind == ContactKind::End) {
            const bool isEnd = (c.endA == 0 && detail::same(c.p, A.p0)) ||
                               (c.endA == 1 && detail::same(c.p, A.p1)) ||
                               (c.endB == 0 && detail::same(c.p, B.p0)) ||
                               (c.endB == 1 && detail::same(c.p, B.p1));
            CHECK_MSG(isEnd, label);
        }
    }
    for (int i = 0; i < r.overlaps; ++i) {
        const ContactOverlap& o = r.o[i];
        RealL worst = 0;
        for (int k = 0; k <= 256; ++k) {
            const RealL s = o.tA0 + (static_cast<RealL>(o.tA1) - o.tA0) * k / 256;
            RealL x, y;
            refPointAt(A.ref.cv, s, x, y);
            const RealL d = std::fabs(refSd(B.ref.cv, x, y));
            if (d > worst)
                worst = d;
        }
        if (!GUARANTEE("K7 overlap deviation", static_cast<double>(worst), eps + eps / 16))
            std::printf("  K7 %s: overlap A [%.17g, %.17g], %.4g eps from B\n", label, o.tA0, o.tA1,
                        static_cast<double>(worst / e));
    }

    // K13: the interior points against the known points: the end contacts and the shared
    // vertices (an end of A whose vertex id is that of an end of B).
    {
        Point knownPts[8];
        int nKnown = 0;
        for (int i = 0; i < r.count; ++i)
            if (r.c[i].kind == ContactKind::End)
                knownPts[nKnown++] = r.c[i].p;
        const int va[2] = {A.v0, A.v1}, vb[2] = {B.v0, B.v1};
        const Point ea[2] = {A.p0, A.p1};
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j)
                if (va[i] >= 0 && va[i] == vb[j] && nKnown < 8)
                    knownPts[nKnown++] = ea[i];
        for (int i = 0; i < r.count; ++i) {
            if (r.c[i].kind == ContactKind::End)
                continue;
            const Point p = r.c[i].p;
            const RealL pa = refParamOnPiece(A.ref, p.x, p.y), pb = refParamOnPiece(B.ref, p.x, p.y);
            for (int j = 0; j < nKnown; ++j) {
                const Point q = knownPts[j];
                const RealL ma = refStretchDist(A.ref, B.ref.cv, refParamOnPiece(A.ref, q.x, q.y), pa);
                const RealL mb = refStretchDist(B.ref, A.ref.cv, refParamOnPiece(B.ref, q.x, q.y), pb);
                const RealL m = dist2(p.x, p.y, q) > e / 2 ? (ma > mb ? ma : mb) : 0;
                if (!GUARANTEE_AT_LEAST("K13 interior point apart from the known points", static_cast<double>(m),
                                        eps - eps / 16))
                    std::printf("  K13 %s: kind %d at %.4g eps from a known point, the pieces within %.4g eps between\n",
                                label, static_cast<int>(r.c[i].kind),
                                static_cast<double>(dist2(p.x, p.y, q) / e), static_cast<double>(m / e));
            }
        }
    }

    // Against the reference.
    const RefContacts ref = refContacts(A.ref, B.ref, eps, eps / 64);
    if (requireCertain)
        CHECK_MSG(ref.certain, std::string(label) + ": a decision of the reference is at its threshold: " +
                                   (ref.why ? ref.why : ""));
    if (!ref.certain) {
        ++g_tally.uncertain;
        ++g_tally.why[ref.why ? ref.why : "?"];
        return r;
    }
    int mismatch = 0;
    Counts kc = countsOf(r);
    Counts rc;
    for (int i = 0; i < ref.count; ++i) {
        if (ref.c[i].kind == RefKind::End)
            ++rc.ends;
        else if (ref.c[i].kind == RefKind::Cross)
            ++rc.cross;
        else
            ++rc.touch;
    }
    rc.overlaps = ref.overlaps;
    if (kc.ends != rc.ends || kc.cross != rc.cross || kc.touch != rc.touch || kc.overlaps != rc.overlaps)
        ++mismatch;
    if (mismatch == 0) {
        // Ends by identity.
        for (int i = 0; i < ref.count; ++i) {
            const RefContact& q = ref.c[i];
            if (q.kind != RefKind::End)
                continue;
            bool found = false;
            for (int j = 0; j < r.count; ++j) {
                if (r.c[j].kind == ContactKind::End && r.c[j].endA == q.endA && r.c[j].endB == q.endB)
                    found = true;
            }
            if (!found)
                ++mismatch;
        }
        // Interior points: the pairing with the smaller largest distance.
        int ki[2], ri[2], nk = 0, nr = 0;
        for (int j = 0; j < r.count; ++j)
            if (r.c[j].kind != ContactKind::End)
                ki[nk++] = j;
        for (int j = 0; j < ref.count; ++j)
            if (ref.c[j].kind != RefKind::End)
                ri[nr++] = j;
        if (nk == 2) {
            const RealL d00 = dist2(ref.c[ri[0]].x, ref.c[ri[0]].y, r.c[ki[0]].p);
            const RealL d11 = dist2(ref.c[ri[1]].x, ref.c[ri[1]].y, r.c[ki[1]].p);
            const RealL d01 = dist2(ref.c[ri[1]].x, ref.c[ri[1]].y, r.c[ki[0]].p);
            const RealL d10 = dist2(ref.c[ri[0]].x, ref.c[ri[0]].y, r.c[ki[1]].p);
            if ((d01 > d10 ? d01 : d10) < (d00 > d11 ? d00 : d11))
                std::swap(ri[0], ri[1]);
        }
        for (int j = 0; j < nk; ++j) {
            const Contact& c = r.c[ki[j]];
            const RefContact& q = ref.c[ri[j]];
            if ((c.kind == ContactKind::Cross) != (q.kind == RefKind::Cross)) {
                ++mismatch;
                continue;
            }
            if (c.kind == ContactKind::Cross) {
                const RealL d = dist2(q.x, q.y, c.p);
                const RealL sh = sinHalfAngle(A.ref.cv, B.ref.cv, q.x, q.y);
                if (!GUARANTEE("K4 crossing position", static_cast<double>(d * sh), eps / 16))
                    std::printf("  K4 %s: kA %.17g kB %.17g sin(phi/2) %.3g, off %.3g eps along, "
                                "residual %.3g eps\n", label, A.table[A.index].k, B.table[B.index].k,
                                static_cast<double>(sh), static_cast<double>(d) / eps, c.residual / eps);
            } else {
                const RealL d = dist2(q.x, q.y, c.p);
                GUARANTEE("K4p touch position", static_cast<double>(d / q.cond), eps / 16);
            }
        }
        for (int j = 0; j < r.overlaps; ++j) {
            const ContactOverlap& o = r.o[j];
            const RefOverlap& q = ref.o[j];
            RealL d = std::fabs(o.tA0 - q.tA0);
            d = std::fmax(d, std::fabs(o.tA1 - q.tA1));
            d = std::fmax(d, std::fabs(o.tB0 - q.tB0));
            d = std::fmax(d, std::fabs(o.tB1 - q.tB1));
            GUARANTEE("K8 overlap ends", static_cast<double>(d), eps / 8);
        }
    }
    if (mismatch > 0 && g_tally.cases < 1000000) {
        static int printed = 0;
        if (printed++ < 10) {
            std::printf("structure differs (%s): kernel %d ends %d cross %d touch %d overlaps, "
                        "reference %d %d %d %d\n", label, kc.ends, kc.cross, kc.touch, kc.overlaps,
                        rc.ends, rc.cross, rc.touch, rc.overlaps);
            std::printf("  A (%.17g, %.17g) (%.17g, %.17g) s %.17g %.17g k %.17g\n", A.p0.x, A.p0.y,
                        A.p1.x, A.p1.y, A.s0, A.s1, A.table[A.index].k);
            std::printf("  B (%.17g, %.17g) (%.17g, %.17g) s %.17g %.17g k %.17g eps %.17g\n", B.p0.x,
                        B.p0.y, B.p1.x, B.p1.y, B.s0, B.s1, B.table[B.index].k, eps);
        }
    }
    GUARANTEE("K3 structure vs reference", mismatch, 0);
    return r;
}

// ---- E1: the pair rows.

struct Fixed {
    const char* name;
    Spec        A, B;
    Counts      expect;
    double      half = 8.0;     // eps is that of the box [-half, half]^2
};

Counts cnt(int ends, int cross, int touch, int overlaps)
{
    Counts c;
    c.ends = ends;
    c.cross = cross;
    c.touch = touch;
    c.overlaps = overlaps;
    return c;
}

Spec withIds(Spec s, int v0, int v1)
{
    s.v0 = v0;
    s.v1 = v1;
    return s;
}

std::vector<Fixed> fixedCases(double E)
{
    std::vector<Fixed> f;
    const double q8 = std::tan(kPi / 8);          // a quarter turn
    const Point o = pt(0, 0);

    // Tangent line and arc, consecutive (fillet into wall): the shared vertex is known.
    {
        const Spec line = lineSpec(pt(-6, 0), pt(0, 0));
        Spec arc;
        arc.a = pt(0, 0);
        arc.b = pt(4, 4);
        arc.bulge = q8;                            // centre (0, 4), tangent (1, 0) at the start
        f.push_back({"tangent line-arc, shared vertex", withIds(line, 0, 1), withIds(arc, 1, 2), cnt(0, 0, 0, 0)});
        f.push_back({"tangent line-arc, same point", line, arc, cnt(1, 0, 0, 0)});
    }
    // Tangent arcs, consecutive (join arc into offset edge), curvature reversed.
    {
        Spec a1, a2;
        a1.a = pt(0, -2);
        a1.b = pt(2, 0);
        a1.bulge = q8;                             // about (0, 0)
        a2.a = pt(2, 0);
        a2.b = pt(4, 2);
        a2.bulge = -q8;                            // about (4, 0), clockwise
        f.push_back({"tangent arcs, shared vertex", withIds(a1, 0, 1), withIds(a2, 1, 2), cnt(0, 0, 0, 0)});
        f.push_back({"tangent arcs, same point", a1, a2, cnt(1, 0, 0, 0)});
    }
    // Non-adjacent tangency: one touch point.
    {
        const Spec line = lineSpec(pt(-6, 0), pt(6, 0));
        Spec arc;
        arc.a = pt(-2, 2);
        arc.b = pt(2, 2);
        arc.bulge = 1.0;                           // the half below (0, 2), through (0, 0)
        f.push_back({"line touches arc", line, arc, cnt(0, 0, 1, 0)});
        Spec up = arc, down = arc;
        up.a.y += E / 2;
        up.b.y += E / 2;
        down.a.y -= E / 2;
        down.b.y -= E / 2;
        f.push_back({"line touches arc, gap eps/2", line, up, cnt(0, 0, 1, 0)});
        f.push_back({"line touches arc, depth eps/2", line, down, cnt(0, 0, 1, 0)});
        Spec far = arc, deep = arc;
        far.a.y += 2 * E;
        far.b.y += 2 * E;
        deep.a.y -= 2 * E;
        deep.b.y -= 2 * E;
        f.push_back({"line misses arc by 2 eps", line, far, cnt(0, 0, 0, 0)});
        f.push_back({"line cuts arc 2 eps deep", line, deep, cnt(0, 2, 0, 0)});
    }
    {
        Spec a1, a2;
        a1.a = pt(0, -2);
        a1.b = pt(0, 2);
        a1.bulge = 1.0;                            // about (0, 0) through (2, 0)
        a2.a = pt(4, 2);
        a2.b = pt(4, -2);
        a2.bulge = 1.0;                            // about (4, 0) through (2, 0)
        f.push_back({"arcs touch from outside", a1, a2, cnt(0, 0, 1, 0)});
        Spec b1, b2;
        b1.a = pt(0, -4);
        b1.b = pt(0, 4);
        b1.bulge = 1.0;                            // about (0, 0), r 4, through (4, 0)
        b2.a = pt(2, -2);
        b2.b = pt(2, 2);
        b2.bulge = 1.0;                            // about (2, 0), r 2, through (4, 0)
        f.push_back({"arcs touch from inside", b1, b2, cnt(0, 0, 1, 0)});
    }
    // Coincident arcs, overlapping collinear lines.
    {
        const Spec a = arcSpec(o, 5, 0, 2 * kPi / 3);
        const Spec b = arcSpec(o, 5, kPi / 3, kPi);
        const Spec br = arcSpec(o, 5, kPi, kPi / 3);
        f.push_back({"coincident arcs", a, b, cnt(2, 0, 0, 1)});
        f.push_back({"coincident arcs, opposite", a, br, cnt(2, 0, 0, 1)});
        f.push_back({"collinear lines", lineSpec(pt(-6, 0), pt(2, 0)), lineSpec(pt(-2, 0), pt(6, 0)), cnt(2, 0, 0, 1)});
        f.push_back({"collinear, contained, opposite", lineSpec(pt(-6, 0), pt(6, 0)), lineSpec(pt(3, 0), pt(-3, 0)), cnt(2, 0, 0, 1)});
        const Spec a3 = arcSpec(o, 5, 0, kPi / 2);
        const Spec b3 = arcSpec(o, 5, -kPi / 4, 3 * kPi / 4);
        f.push_back({"coincident arcs, one contains the other", a3, b3, cnt(2, 0, 0, 1)});
    }
    // Arcs of nearly the same circle: decided by the middle, not by the centres.
    {
        const Spec a = arcSpec(o, 5, 0, 2 * kPi / 3);
        f.push_back({"nearly the same circle, radius + eps/2", a, arcSpec(o, 5 + E / 2, kPi / 3, kPi), cnt(2, 0, 0, 1)});
        f.push_back({"nearly the same circle, centre moved", a, arcSpec(pt(E / 4, -E / 4), 5, kPi / 3, kPi), cnt(2, 0, 0, 1)});
        f.push_back({"nearly the same circle, opposite", a, arcSpec(pt(-E / 4, E / 8), 5 - E / 4, kPi, kPi / 3), cnt(2, 0, 0, 1)});
        // A flat arc (sagitta 0.75 eps, radius under the cap) on its chord line.
        Spec flat;
        flat.a = pt(-0.01, 0);
        flat.b = pt(0.01, 0);
        flat.bulge = 2 * (0.75 * E) / 0.02;
        f.push_back({"flat arc on its chord", lineSpec(pt(-0.01, 0), pt(0.01, 0)), flat, cnt(2, 0, 0, 1)});
        Spec flat2 = flat;
        flat2.a = pt(-0.005, 0);
        flat2.b = pt(0.015, 0);
        f.push_back({"flat arc along a line, shifted", lineSpec(pt(-0.01, 0), pt(0.01, 0)), flat2, cnt(2, 0, 0, 1)});
        // Two flat arcs of nearly one circle with different centres (ill-conditioned).
        const Point c1 = pt(0, -800), c2 = pt(E / 2, -800 - E / 4);
        f.push_back({"flat arcs of nearly one circle", arcSpec(c1, 800, kPi / 2 + 0.004, kPi / 2 - 0.002),
                     arcSpec(c2, 800 + E / 4, kPi / 2 + 0.001, kPi / 2 - 0.006), cnt(2, 0, 0, 1)});
    }
    // Two edges on different curves between the same two vertices.
    {
        const Spec chord = lineSpec(pt(-4, 0), pt(4, 0));
        Spec arc;
        arc.a = pt(-4, 0);
        arc.b = pt(4, 0);
        arc.bulge = 0.4;
        f.push_back({"chord and arc, shared", withIds(chord, 10, 11), withIds(arc, 10, 11), cnt(0, 0, 0, 0)});
        f.push_back({"chord and arc, same points", chord, arc, cnt(2, 0, 0, 0)});
        Spec lower, upper;
        lower.a = pt(-5, 0);
        lower.b = pt(5, 0);
        lower.bulge = 1.0;
        upper.a = pt(5, 0);
        upper.b = pt(-5, 0);
        upper.bulge = 1.0;
        f.push_back({"two halves of a circle, shared", withIds(lower, 3, 4), withIds(upper, 4, 3), cnt(0, 0, 0, 0)});
        f.push_back({"two halves of a circle", lower, upper, cnt(2, 0, 0, 0)});
        Spec l1, l2;
        l1.a = pt(0, -3);
        l1.b = pt(0, 3);
        l1.bulge = 0.5;
        l2.a = pt(0, 3);
        l2.b = pt(0, -3);
        l2.bulge = 0.5;
        f.push_back({"lens of two circles, shared", withIds(l1, 5, 6), withIds(l2, 6, 5), cnt(0, 0, 0, 0)});
        f.push_back({"lens of two circles", l1, l2, cnt(2, 0, 0, 0)});
    }
    // Tiny segments (longer than eps / 2) are ordinary.
    {
        const Spec line = lineSpec(pt(-6, 0), pt(6, 0));
        f.push_back({"tiny segment crossing", line, lineSpec(pt(1, -1.5 * E), pt(1, 1.5 * E)), cnt(0, 1, 0, 0)});
        f.push_back({"tiny segment along a line", line, lineSpec(pt(1, 0), pt(1 + 3 * E, 0)), cnt(2, 0, 0, 1)});
        f.push_back({"segment of 0.75 eps on a line", line, lineSpec(pt(1, 0), pt(1 + 0.75 * E, 0)), cnt(2, 0, 0, 0)});
        Spec tinyArc;
        tinyArc.a = pt(1, -2 * E);
        tinyArc.b = pt(1, 2 * E);
        tinyArc.bulge = 1.0;
        f.push_back({"tiny half circle crossing a line", line, tinyArc, cnt(0, 1, 0, 0)});
    }
    // Full circles: the x-monotone pieces of one circle.
    {
        const Spec q1 = arcSpec(o, 5, 0, kPi / 2), q2 = arcSpec(o, 5, kPi / 2, kPi);
        const Spec q3 = arcSpec(o, 5, kPi, 3 * kPi / 2);
        f.push_back({"adjacent quarters, shared", withIds(q1, 0, 1), withIds(q2, 1, 2), cnt(0, 0, 0, 0)});
        Spec q2b = q2;
        q2b.a = q1.b;
        f.push_back({"adjacent quarters, same point", q1, q2b, cnt(1, 0, 0, 0)});
        f.push_back({"opposite quarters", q1, q3, cnt(0, 0, 0, 0)});
    }
    // Vertical lines and vertical tangents at arc cut points.
    {
        Spec upper;
        upper.a = pt(5, 0);
        upper.b = pt(-5, 0);
        upper.bulge = 1.0;                         // the upper half, from its rightmost point
        f.push_back({"vertical line tangent at a cut point", lineSpec(pt(5, -3), pt(5, 3)), upper, cnt(1, 0, 0, 0)});
        f.push_back({"vertical line crossing an arc", lineSpec(pt(2, -6), pt(2, 6)), upper, cnt(0, 1, 0, 0)});
        f.push_back({"vertical line ending on an arc", lineSpec(pt(3, -6), pt(3, 4)), upper, cnt(1, 0, 0, 0)});
    }
    // Three or more curves through one point, pairwise.
    {
        const double c60 = 0.5, s60 = std::sqrt(3.0) / 2;
        const Spec h = lineSpec(pt(-5, 0), pt(5, 0));
        f.push_back({"pencil: 0 and 60 degrees", h, lineSpec(pt(-5 * c60, -5 * s60), pt(5 * c60, 5 * s60)), cnt(0, 1, 0, 0)});
        f.push_back({"pencil: 60 degrees, moved by eps/4", h,
                     lineSpec(pt(E / 4 - 5 * c60, -5 * s60), pt(E / 4 + 5 * c60, 5 * s60)), cnt(0, 1, 0, 0)});
        // The circle about (1, -3) through the origin; the arc holds the origin, not (2, 0).
        f.push_back({"pencil: arc through the point", h, arcSpec(pt(1, -3), std::sqrt(10.0), kPi / 2, 5 * kPi / 6), cnt(0, 1, 0, 0)});
    }
    // Shallow crossings.
    {
        const Spec h = lineSpec(pt(-6, 0), pt(6, 0));
        f.push_back({"shallow crossing 1e-6", h, lineSpec(pt(-6, -6e-6), pt(6, 6e-6)), cnt(0, 1, 0, 0)});
        f.push_back({"crossing under the parallel limit", h, lineSpec(pt(-6, -E / 16), pt(6, E / 16)), cnt(4, 0, 0, 1)});
        // A circle of radius 2000 whose top is 5e-4 above the line: crossings at x = +-1.414,
        // at an angle of 7e-4.
        f.push_back({"shallow line-arc crossings", h, arcSpec(pt(0, -2000 + 5e-4), 2000, kPi / 2 + 0.002, kPi / 2 - 0.001), cnt(0, 2, 0, 0)});
    }
    // Regions touching at a point.
    {
        f.push_back({"corner on corner", lineSpec(pt(2, 0), pt(2, 2)), lineSpec(pt(2, 2), pt(4, 2)), cnt(1, 0, 0, 0)});
        f.push_back({"corner on an edge", lineSpec(pt(0, 2), pt(4, 2)), lineSpec(pt(2, 2), pt(3, 5)), cnt(1, 0, 0, 0)});
        f.push_back({"corner eps/2 from an edge", lineSpec(pt(0, 2), pt(4, 2)), lineSpec(pt(2, 2 + E / 2), pt(3, 5)), cnt(1, 0, 0, 0)});
        f.push_back({"corner 2 eps from an edge", lineSpec(pt(0, 2), pt(4, 2)), lineSpec(pt(2, 2 + 2 * E), pt(3, 5)), cnt(0, 0, 0, 0)});
        f.push_back({"ends 3/4 eps apart", lineSpec(pt(0, 0), pt(2, 0)), lineSpec(pt(2 + 0.75 * E, 0), pt(2, 3)), cnt(2, 0, 0, 0)});
    }
    // A concave joint that is tangent to within the encoding (kink t), consecutive.
    {
        const Spec line = lineSpec(pt(-6, 0), pt(0, 0));
        for (double kink : {1e-7, -1e-7, E / 16, -E / 16}) {
            const Point c = pt(-2 * std::sin(kink), 2 * std::cos(kink));
            const double t0 = -kPi / 2 + kink;
            Spec arc = arcSpec(c, 2, t0, t0 + kPi / 2);
            arc.a = pt(0, 0);
            f.push_back({"kinked joint, shared vertex", withIds(line, 0, 1), withIds(arc, 1, 2), cnt(0, 0, 0, 0)});
        }
    }
    // A piece that is part of a segment (an arc cut at its extremes).
    {
        Spec big;
        big.a = pt(0, -5);
        big.b = pt(0, 5);
        big.bulge = 1.0;                           // right half about (0, 0)
        Spec part = big;
        part.f0 = 0.25;
        part.f1 = 0.75;                            // from -45 to +45 degrees
        f.push_back({"part of an arc crossing a line twice", part, lineSpec(pt(4, -6), pt(4, 6)), cnt(0, 2, 0, 0)});
        f.push_back({"part of an arc crossing a line", part, lineSpec(pt(4, 0), pt(4, 6)), cnt(0, 1, 0, 0)});
        // The line ends on the circle at 53 degrees, beyond the part (45 degrees).
        f.push_back({"line ends on the circle beyond the part", part, lineSpec(pt(3, 4), pt(3, 6)), cnt(0, 0, 0, 0)});
        f.push_back({"line crosses the circle beyond the part", part, lineSpec(pt(1, 4.9), pt(5, 4.9)), cnt(0, 0, 0, 0)});
    }
    // Reported: a line ending on a nearly parallel line, and a hairpin of two lines at a
    // shared vertex, both at the eps of the box +-2. The two lines meet only at the known
    // point; their crossing computed again from the far anchors landed 31.8 and 341.8 eps
    // from it along the lines, and was reported as a second meeting.
    {
        Fixed a{"line ends on a nearly parallel line",
                lineSpec(pt(0.81694249990849754, 0.8883933493622993), pt(-0.64980799471451212, -0.71406890347647545)),
                lineSpec(pt(0.037125967311384844, 0.036423936563379278), pt(-0.097235070772267118, -0.11036891977613073)),
                cnt(1, 0, 0, 0)};
        a.half = 2.0;
        f.push_back(a);
        const Point v = pt(-0.97540247185247186, -0.61904140833569654);
        Fixed b{"hairpin of two lines at a shared vertex",
                withIds(lineSpec(pt(0.73794378537259009, 0.87746718875547547), v), 0, 1),
                withIds(lineSpec(v, pt(0.0036974358743144808, 0.23614558079668668)), 1, 2), cnt(0, 0, 0, 0)};
        b.half = 2.0;
        f.push_back(b);
        // Two arcs at a shared vertex that cross again 8e4 eps from it at sin(phi / 2) =
        // 3.4e-5 (eps of the box +-4): between the two the curves part by 1.37 eps, a lens
        // wider than eps, so the second crossing is a meeting of its own, although the
        // straight segment from it to the vertex stays within eps of both arcs.
        Spec l1, l2;
        l1.a = pt(0.84538412004605812, 0.95833802521686717);
        l1.b = pt(-1.221629323280248, -1.0622603635793579);
        l1.bulge = 0.3997469962316087;
        l2.a = l1.b;
        l2.b = pt(-1.3175645730314354, -0.2985276310182331);
        l2.bulge = 0.080776807145393675;
        Fixed c{"arcs at a shared vertex, crossing again past a lens of 1.37 eps", withIds(l1, 0, 1),
                withIds(l2, 1, 2), cnt(0, 1, 0, 0)};
        c.half = 4.0;
        f.push_back(c);
    }
    return f;
}

void runFixed()
{
    const Box nominal = {-8.0, -8.0, 8.0, 8.0};
    const std::vector<Fixed> cases = fixedCases(tolerance(nominal));
    long runs = 0;
    for (const Fixed& fc : cases) {
        const Box own = {-fc.half, -fc.half, fc.half, fc.half};
        const double E = tolerance(own);
        ContactResult base[8];
        for (int orient = 0; orient < 8; ++orient) {
            for (int e = -10; e <= 10; ++e) {
                const double eps = std::ldexp(E, e);
                const TP A = build(transformSpec(fc.A, orient, e), 1);
                const TP B = build(transformSpec(fc.B, orient, e), 2);
                char label[160];
                std::snprintf(label, sizeof label, "%s, orientation %d, scale 2^%d", fc.name, orient, e);
                const ContactResult r = checkPair(A, B, eps, label, true);
                ++runs;
                const Counts c = countsOf(r);
                const int bad = (c.ends != fc.expect.ends) + (c.cross != fc.expect.cross) +
                                (c.touch != fc.expect.touch) + (c.overlaps != fc.expect.overlaps);
                if (bad && (orient == 0 && e == 0))
                    std::printf("E1 %s: %d ends %d cross %d touch %d overlaps, expected %d %d %d %d\n",
                                fc.name, c.ends, c.cross, c.touch, c.overlaps, fc.expect.ends,
                                fc.expect.cross, fc.expect.touch, fc.expect.overlaps);
                GUARANTEE("E1 4.5 rows: structure", bad, 0);
                if (e == 0) {
                    base[orient] = r;
                    if (orient > 0 && r.count == base[0].count && r.overlaps == base[0].overlaps) {
                        double worst = 0;
                        for (int i = 0; i < r.count; ++i) {
                            const Point q = orient8(base[0].c[i].p, orient);
                            worst = std::fmax(worst, std::hypot(r.c[i].p.x - q.x, r.c[i].p.y - q.y));
                            worst = std::fmax(worst, std::fabs(r.c[i].tA - base[0].c[i].tA));
                            worst = std::fmax(worst, std::fabs(r.c[i].tB - base[0].c[i].tB));
                        }
                        GUARANTEE("K12 orientation", worst, eps / 64);
                    }
                }
            }
            // K11: every scale against scale 1, bit for bit.
            for (int e = -10; e <= 10; ++e) {
                const TP A = build(transformSpec(fc.A, orient, e), 1);
                const TP B = build(transformSpec(fc.B, orient, e), 2);
                const ContactResult r = detail::contacts(kp(A), kp(B), std::ldexp(E, e));
                ContactResult s = base[orient];
                for (int i = 0; i < s.count; ++i) {
                    Contact& c = s.c[i];
                    c.p = pt(std::ldexp(c.p.x, e), std::ldexp(c.p.y, e));
                    c.tA = std::ldexp(c.tA, e);
                    c.tB = std::ldexp(c.tB, e);
                    c.residual = std::ldexp(c.residual, e);
                    c.gap = std::ldexp(c.gap, e);
                }
                for (int i = 0; i < s.overlaps; ++i) {
                    s.o[i].tA0 = std::ldexp(s.o[i].tA0, e);
                    s.o[i].tA1 = std::ldexp(s.o[i].tA1, e);
                    s.o[i].tB0 = std::ldexp(s.o[i].tB0, e);
                    s.o[i].tB1 = std::ldexp(s.o[i].tB1, e);
                }
                GUARANTEE("K11 scale 2^k (bits)", bitDifferences(r, s), 0);
            }
        }
    }
    std::printf("E1: %zu fixed cases, %ld runs (8 orientations x 21 scales)\n", cases.size(), runs);
}

// ---- Random families.

Point onSpec(const Spec& s, double f, Point* normal)
{
    const RefCurve cv = refCurveOf(s.a, s.b, s.bulge);
    const RealL len = refSegLength(s.a, s.b, s.bulge);
    RealL x, y, tx, ty;
    refPointAt(cv, f * len, x, y);
    refTangent(cv, x, y, tx, ty);
    if (normal)
        *normal = pt(static_cast<double>(-ty), static_cast<double>(tx));
    return pt(static_cast<double>(x), static_cast<double>(y));
}

Spec randomSeg(Rng& rng, double S, double arcProb)
{
    Spec s;
    s.a = pt(rng.uniform(-S, S), rng.uniform(-S, S));
    do {
        s.b = pt(rng.uniform(-S, S), rng.uniform(-S, S));
    } while (std::hypot(s.b.x - s.a.x, s.b.y - s.a.y) < 1e-3 * S);
    if (rng.coin(arcProb))
        s.bulge = rng.uniform(-1.0, 1.0);
    if (std::fabs(s.bulge) < 1e-3)
        s.bulge = 0.0;
    return s;
}

// The circle of an arc spec (centre and radius in doubles) or nothing.
bool circleOf(const Spec& s, Point& c, double& r)
{
    if (s.bulge == 0.0)
        return false;
    const RefCurve cv = refCurveOf(s.a, s.b, s.bulge);
    c = pt(static_cast<double>(cv.cx), static_cast<double>(cv.cy));
    r = static_cast<double>(cv.r);
    return true;
}

double angleOf(Point c, Point p)
{
    return std::atan2(p.y - c.y, p.x - c.x);
}

// One random pair of the given family, in the box [-S, S]^2; eps from that box.
bool randomPair(Rng& rng, int family, double S, double eps, Spec& A, Spec& B)
{
    switch (family) {
    case 0: {                                       // anything
        A = randomSeg(rng, S, 0.5);
        B = randomSeg(rng, S, 0.5);
        return true;
    }
    case 1: {                                       // an end of B near A
        A = randomSeg(rng, S, 0.5);
        Point n;
        const Point p = onSpec(A, rng.coin(0.2) ? (rng.coin() ? 0.0 : 1.0) : rng.uniform(), &n);
        const double off = eps * rng.uniform(-2.0, 2.0);
        B = randomSeg(rng, S, 0.5);
        B.a = pt(p.x + off * n.x, p.y + off * n.y);
        if (rng.coin(0.3)) {
            const Point q = onSpec(A, rng.uniform(), &n);
            const double off2 = eps * rng.uniform(-2.0, 2.0);
            B.b = pt(q.x + off2 * n.x, q.y + off2 * n.y);
        }
        if (std::hypot(B.b.x - B.a.x, B.b.y - B.a.y) < 4 * eps)
            return false;
        if (rng.coin(0.5))
            std::swap(A, B);
        return true;
    }
    case 2: {                                       // B along A's curve, moved by about eps
        A = randomSeg(rng, S, 0.6);
        Point c;
        double r;
        const double u = eps * rng.uniform(-1.5, 1.5);
        if (circleOf(A, c, r)) {
            const double ta = angleOf(c, A.a);
            const double sweep = 4 * std::atan(A.bulge);
            double t0 = ta + sweep * rng.uniform(-0.5, 1.2);
            double t1 = ta + sweep * rng.uniform(-0.2, 1.5);
            if (std::fabs(t1 - t0) > kPi)
                t1 = t0 + (t1 > t0 ? kPi : -kPi) * rng.uniform(0.2, 1.0);
            if (std::fabs(t1 - t0) < 1e-4)
                return false;
            const double phi = rng.uniform(0.0, 2 * kPi);
            const Point cb = pt(c.x + eps * rng.uniform(0.0, 1.5) * std::cos(phi),
                                c.y + eps * rng.uniform(0.0, 1.5) * std::sin(phi));
            B = arcSpec(cb, r + u, t0, t1);
        } else {
            Point n;
            const Point p0 = onSpec(A, rng.uniform(-0.5, 1.2), &n);
            const Point p1 = onSpec(A, rng.uniform(-0.2, 1.5), nullptr);
            const double v = eps * rng.uniform(-1.5, 1.5);
            B = lineSpec(pt(p0.x + u * n.x, p0.y + u * n.y), pt(p1.x + v * n.x, p1.y + v * n.y));
            if (std::hypot(B.b.x - B.a.x, B.b.y - B.a.y) < 1e-4 * S)
                return false;
        }
        if (rng.coin(0.5))
            std::swap(A, B);
        return true;
    }
    case 3: {                                       // B an arc tangent to A, gap of a few eps
        A = randomSeg(rng, S, 0.5);
        Point n;
        const Point p = onSpec(A, rng.uniform(0.05, 0.95), &n);
        const double side = rng.coin() ? 1.0 : -1.0;
        Point c;
        double rA = 0;
        const bool arcA = circleOf(A, c, rA);
        double rho = S * std::exp(rng.uniform(std::log(1e-3), std::log(2.0)));
        const double g = eps * rng.uniform(-3.0, 3.0);
        // n points to the left of A. For an arc, the centre side is the left for a
        // counter-clockwise arc: there B must be the smaller circle.
        const bool towardsCentre = arcA && ((A.bulge > 0) == (side > 0));
        if (towardsCentre && rho >= rA)
            rho = rA * rng.uniform(0.05, 0.9);
        const Point cb = pt(p.x + side * (rho + g) * n.x, p.y + side * (rho + g) * n.y);
        const double tnear = angleOf(cb, p);
        const double t0 = tnear - rng.uniform(0.02, 1.5), t1 = tnear + rng.uniform(0.02, 1.5);
        B = rng.coin() ? arcSpec(cb, rho, t0, t1) : arcSpec(cb, rho, t1, t0);
        if (rng.coin(0.5))
            std::swap(A, B);
        return true;
    }
    case 4: {                                       // shallow crossings
        A = randomSeg(rng, S, 0.3);
        Point n;
        const Point p = onSpec(A, rng.uniform(0.05, 0.95), &n);
        const Point t = pt(n.y, -n.x);
        const double phi = std::exp(rng.uniform(std::log(1e-12), std::log(1e-2))) * (rng.coin() ? 1 : -1);
        const Point d = pt(t.x * std::cos(phi) - t.y * std::sin(phi), t.x * std::sin(phi) + t.y * std::cos(phi));
        const double l0 = S * rng.uniform(0.01, 1.0), l1 = S * rng.uniform(0.01, 1.0);
        B = lineSpec(pt(p.x - l0 * d.x, p.y - l0 * d.y), pt(p.x + l1 * d.x, p.y + l1 * d.y));
        if (rng.coin(0.4)) {
            // An arc instead, of large radius, through p with the same direction there.
            const double r = S * std::exp(rng.uniform(std::log(2.0), std::log(1e4)));
            const double sgn = rng.coin() ? 1.0 : -1.0;
            const Point cb = pt(p.x - sgn * r * d.y, p.y + sgn * r * d.x);
            const double tp = angleOf(cb, p);
            const double w0 = l0 / r, w1 = l1 / r;
            B = sgn > 0 ? arcSpec(cb, r, tp - w0, tp + w1) : arcSpec(cb, r, tp + w0, tp - w1);
        }
        if (rng.coin(0.5))
            std::swap(A, B);
        return true;
    }
    case 5: {                                       // flat arcs up to half the radius cap
        const double Rmax = eps * 17592186044416.0;    // eps 2^44
        const double r = S * std::exp(rng.uniform(std::log(10.0), std::log(Rmax / (2 * S))));
        const double phi = rng.uniform(0.0, 2 * kPi);
        const Point mid = pt(rng.uniform(-S, S) * 0.5, rng.uniform(-S, S) * 0.5);
        const Point c = pt(mid.x - r * std::cos(phi), mid.y - r * std::sin(phi));
        const double w = S * rng.uniform(0.1, 1.0) / r;
        A = rng.coin() ? arcSpec(c, r, phi - w, phi + w) : arcSpec(c, r, phi + w, phi - w);
        if (std::fabs(A.bulge) * std::hypot(A.b.x - A.a.x, A.b.y - A.a.y) < 4 * eps)
            return false;                           // sagitta under eps: a line on entry
        B = randomSeg(rng, S, 0.5);
        if (rng.coin(0.3)) {
            // Another flat arc nearly on the same circle.
            const double w2 = S * rng.uniform(0.1, 1.0) / r;
            B = arcSpec(pt(c.x + eps * rng.uniform(-1, 1), c.y + eps * rng.uniform(-1, 1)),
                        r + eps * rng.uniform(-1, 1), phi - w2 + rng.uniform(-w, w), phi + w2);
        } else if (rng.coin(0.3)) {
            // A line along the arc's chord.
            B = lineSpec(A.a, A.b);
            B.b = pt(B.b.x + eps * rng.uniform(-1, 1), B.b.y + eps * rng.uniform(-1, 1));
        }
        if (rng.coin(0.5))
            std::swap(A, B);
        return true;
    }
    case 6: {                                       // pieces that are parts of segments
        A = randomSeg(rng, S, 0.8);
        B = randomSeg(rng, S, 0.8);
        A.f0 = rng.uniform(0.0, 0.5);
        A.f1 = rng.uniform(0.5, 1.0);
        if (rng.coin()) {
            B.f0 = rng.uniform(0.0, 0.5);
            B.f1 = rng.uniform(0.5, 1.0);
        }
        if (rng.coin(0.5)) {
            // B along the same curve as A.
            B = A;
            B.f0 = rng.uniform(0.0, 0.7);
            B.f1 = rng.uniform(B.f0 + 0.05, 1.0);
        }
        return true;
    }
    case 7: {                                       // consecutive segments: a shared vertex
        A = randomSeg(rng, S, 0.5);
        B = randomSeg(rng, S, 0.5);
        B.a = A.b;
        if (rng.coin(0.6)) {
            // Nearly tangent continuation: B starts in A's end direction, turned by a kink.
            Point n;
            onSpec(A, 1.0, &n);
            const Point t = pt(n.y, -n.x);
            const double kink = std::exp(rng.uniform(std::log(1e-15), std::log(0.1))) * (rng.coin() ? 1 : -1);
            const Point d = pt(t.x * std::cos(kink) - t.y * std::sin(kink), t.x * std::sin(kink) + t.y * std::cos(kink));
            const double l = S * rng.uniform(0.01, 1.0);
            const double sweep = rng.coin(0.6) ? rng.uniform(-kPi, kPi) : 0.0;
            // The chord direction of an arc is its start tangent turned by half the sweep.
            const double h = sweep / 2;
            const Point cd = pt(d.x * std::cos(h) - d.y * std::sin(h), d.x * std::sin(h) + d.y * std::cos(h));
            B.b = pt(B.a.x + l * cd.x, B.a.y + l * cd.y);
            B.bulge = std::tan(sweep / 4);
        }
        if (std::hypot(B.b.x - B.a.x, B.b.y - B.a.y) < 1e-4 * S)
            return false;
        A.v0 = 0;
        A.v1 = 1;
        B.v0 = 1;
        B.v1 = 2;
        if (rng.coin(0.5)) {
            std::swap(A, B);
        }
        return true;
    }
    default:
        return false;
    }
}

const char* familyName(int f)
{
    static const char* names[] = {"any", "end near", "along", "tangent", "shallow", "flat", "part", "consecutive"};
    return names[f];
}

// The piece must be what the kernel takes: at most half a turn, under the radius cap, longer
// than eps / 2, inside the box.
bool admissible(const Spec& s, const Box& nominal, double eps)
{
    const double c = std::hypot(s.b.x - s.a.x, s.b.y - s.a.y);
    if (!(c > 4 * eps) || std::fabs(s.bulge) > 1.0)
        return false;
    if (s.bulge != 0.0 && c * (1 + s.bulge * s.bulge) / (4 * std::fabs(s.bulge)) > eps * 17592186044416.0)
        return false;
    Box b;
    b = boxOf(s, b);
    return !(b.xmin < nominal.xmin || b.xmax > nominal.xmax || b.ymin < nominal.ymin || b.ymax > nominal.ymax);
}

void runRandom(std::uint64_t seed, long count)
{
    Rng master(seed);
    for (int family = 0; family < 8; ++family) {
        Rng rng = master.fork(static_cast<std::uint64_t>(family) + 1);
        const long before = g_tally.uncertain;
        long done = 0, tries = 0;
        while (done < count && tries < 20 * count) {
            ++tries;
            const int e = rng.range(-8, 8);
            const double S = std::ldexp(rng.uniform(0.6, 1.0), e);
            const Box nominal = {-2 * S, -2 * S, 2 * S, 2 * S};
            const double eps = tolerance(nominal);
            Spec A, B;
            if (!randomPair(rng, family, S, eps, A, B))
                continue;
            if (!admissible(A, nominal, eps) || !admissible(B, nominal, eps))
                continue;
            const TP ta = build(A, 1), tb = build(B, 2);
            if (!(ta.s1 - ta.s0 > eps) || !(tb.s1 - tb.s0 > eps))
                continue;
            char label[64];
            std::snprintf(label, sizeof label, "family %s, case %ld", familyName(family), done);
            checkPair(ta, tb, eps, label, false);
            ++done;
        }
        std::printf("family %-12s %ld cases (%ld tries), %ld uncertain at eps / 64\n", familyName(family),
                    done, tries, g_tally.uncertain - before);
        for (const auto& kv : g_tally.why)
            std::printf("    uncertain: %-40s %ld\n", kv.first.c_str(), kv.second);
        g_tally.why.clear();
        CHECK(done == count);
    }
}

// ---- Reported cases that are not certain for the reference (their structure is decided at
// the conditioning of a crossing), checked for the guarantees of checkPair.

void runRegressions()
{
    // Two half circles of nearly one circle: the centres 1.404 eps apart, the radii
    // 0.0064 eps. The stretch between the two end contacts is within eps of B at its ends and
    // its middle but 1.398 eps away at tA = 2.347; it was reported as an overlap, and K7 (then
    // 5/4 eps + eps / 16) missed it on 33 samples. The perturbation of B scaled by 0.95 and
    // 0.97 as well (1.341 and 1.370 eps).
    const Box box = {-2.0, -2.0, 2.0, 2.0};
    const double eps = tolerance(box);
    const double bulge = 0.99409492966406388;
    Spec a, b;
    a.a = pt(0.0059225049579952815, -0.9999824618137173);
    a.b = pt(0.0059225049579952815, 0.9999824618137173);
    a.bulge = bulge;
    b.a = pt(0.0059225040300354978, -0.99998246274123881);
    b.b = pt(0.0059225040300354978, 0.99998246089816734);
    b.bulge = bulge;
    for (double f : {1.0, 0.97, 0.95}) {
        Spec bf = b;
        bf.a = pt(a.a.x + f * (b.a.x - a.a.x), a.a.y + f * (b.a.y - a.a.y));
        bf.b = pt(a.b.x + f * (b.b.x - a.b.x), a.b.y + f * (b.b.y - a.b.y));
        for (int orient = 0; orient < 8; ++orient) {
            char label[96];
            std::snprintf(label, sizeof label, "nearly one circle, B at %.2f, orientation %d", f, orient);
            checkPair(build(transformSpec(a, orient, 0), 1), build(transformSpec(bf, orient, 0), 2), eps, label, false);
        }
    }
}

// ---- K11x: scaling over the range of doubles.

int scaleDifferences(const Spec& A, const Spec& B, double eps, int k)
{
    const TP a0 = build(A, 1), b0 = build(B, 2);
    const ContactResult r0 = detail::contacts(kp(a0), kp(b0), eps);
    // The pieces at scale 2^k are those at scale 1 times 2^k, exactly: a part of a segment (family
    // "part") has its ends and lengths from the long double reference, which over- or underflows
    // at these scales where long double is a double. The library is asked
    // the same question scaled, which is what K11x is about.
    auto scaledTP = [k](const Spec& s, const TP& t0, int id) {
        TP t = build(transformSpec(s, 0, k), id);
        t.p0 = pt(std::ldexp(t0.p0.x, k), std::ldexp(t0.p0.y, k));
        t.p1 = pt(std::ldexp(t0.p1.x, k), std::ldexp(t0.p1.y, k));
        t.s0 = std::ldexp(t0.s0, k);
        t.s1 = std::ldexp(t0.s1, k);
        return t;
    };
    const TP ak = scaledTP(A, a0, 1), bk = scaledTP(B, b0, 2);
    const ContactResult rk = detail::contacts(kp(ak), kp(bk), std::ldexp(eps, k));
    ContactResult s = r0;
    for (int i = 0; i < s.count; ++i) {
        Contact& c = s.c[i];
        c.p = pt(std::ldexp(c.p.x, k), std::ldexp(c.p.y, k));
        c.tA = std::ldexp(c.tA, k);
        c.tB = std::ldexp(c.tB, k);
        c.residual = std::ldexp(c.residual, k);
        c.gap = std::ldexp(c.gap, k);
    }
    for (int i = 0; i < s.overlaps; ++i) {
        s.o[i].tA0 = std::ldexp(s.o[i].tA0, k);
        s.o[i].tA1 = std::ldexp(s.o[i].tA1, k);
        s.o[i].tB0 = std::ldexp(s.o[i].tB0, k);
        s.o[i].tB1 = std::ldexp(s.o[i].tB1, k);
    }
    return bitDifferences(rk, s);
}

void runExtremeScales(std::uint64_t seed, long count)
{
    static const int scales[] = {-960, -900, -700, -520, -500, -200, 200, 500, 512, 520, 700, 900, 960, 1000};
    const Box box = {-2.0, -2.0, 2.0, 2.0};
    const double eps = tolerance(box);
    // The reported pairs: an arc/arc crossing lost from 2^512 (the half chord's square
    // overflowed) and moved from 2^-520 (it underflowed), and a line/arc crossing that no
    // longer scaled bit for bit from 2^500 (k |d|^2 of sd was distributed over the two
    // components there).
    Spec aa, ab, la, lb;
    aa.a = pt(0.11235779824475989, -0.82109361271069092);
    aa.b = pt(-0.55673265201320743, 0.57930393901296728);
    aa.bulge = -0.46012099168103904;
    ab.a = pt(-0.51016784284425365, -0.34021665576331062);
    ab.b = pt(0.6064726443345807, -0.41627067894555503);
    ab.bulge = 0.49798156300998464;
    la.a = pt(-0.085720527176159744, 0.78530327989711135);
    la.b = pt(-0.54052541542910748, -0.12899163926342982);
    la.bulge = 0.58021969561997189;
    lb = lineSpec(pt(-0.62825173848385285, 0.31473243762968206), pt(-0.31343048034744236, -0.83499714078986964));
    {
        const TP x = build(aa, 1), y = build(ab, 2);
        CHECK_MSG(detail::contacts(kp(x), kp(y), eps).count == 1, "K11x the reported arc/arc pair crosses once");
    }
    for (int k : scales) {
        GUARANTEE("K11x scale 2^k, -960 <= k <= 1000 (bits)", scaleDifferences(aa, ab, eps, k), 0);
        GUARANTEE("K11x scale 2^k, -960 <= k <= 1000 (bits)", scaleDifferences(la, lb, eps, k), 0);
    }
    Rng master(seed);
    Rng rng = master.fork(101);
    long done = 0;
    while (done < count) {
        const int family = rng.range(0, 7);
        Spec A, B;
        if (!randomPair(rng, family, 1.0, eps, A, B) || !admissible(A, box, eps) || !admissible(B, box, eps))
            continue;
        const TP ta = build(A, 1), tb = build(B, 2);
        if (!(ta.s1 - ta.s0 > eps) || !(tb.s1 - tb.s0 > eps))
            continue;
        for (int k : scales) {
            const int d = scaleDifferences(A, B, eps, k);
            if (!GUARANTEE("K11x scale 2^k, -960 <= k <= 1000 (bits)", d, 0))
                std::printf("  K11x family %s, case %ld, scale 2^%d: %d fields differ\n", familyName(family), done, k, d);
        }
        ++done;
    }
    std::printf("K11x: %ld random pairs and 2 reported pairs at %zu scales from 2^-960 to 2^1000\n", done,
                sizeof scales / sizeof scales[0]);
}

// ---- K14: pieces on offset curves.

// The piece f0..f1 of the curve at the signed distance D to the right of the segment X: the
// kernel's curve table holds X's curve and its offset (offsetCurve, base 0); the reference
// is the exact offset, made here from X's definition: the same centre and the radius
// r + dir D (an arc), the anchor moved by D to the right (a line).
bool offsetPiece(const Spec& X, double D, double f0, double f1, int id, TP& t)
{
    t = TP();
    t.table[0] = detail::makeCurve(X.a, X.b, X.bulge);
    if (!detail::offsetCurve(t.table[0], 0, D, t.table[1]))
        return false;
    t.index = 1;
    const RefCurve base = refCurveOf(X.a, X.b, X.bulge);
    RefCurve rc = base;
    RealL len = refSegLength(X.a, X.b, X.bulge);
    if (base.arc) {
        rc.r = base.r + base.dir * static_cast<RealL>(D);
        if (!(rc.r > 0))
            return false;
        rc.ax = rc.cx + rc.r * std::cos(rc.a0);
        rc.ay = rc.cy + rc.r * std::sin(rc.a0);
        len = len * (rc.r / base.r);
    } else {
        rc.ax = base.ax + D * base.uy;
        rc.ay = base.ay - D * base.ux;
    }
    const RealL l0 = f0 * len, l1 = f1 * len;
    RealL x, y;
    refPointAt(rc, l0, x, y);
    t.p0 = pt(static_cast<double>(x), static_cast<double>(y));
    refPointAt(rc, l1, x, y);
    t.p1 = pt(static_cast<double>(x), static_cast<double>(y));
    t.s0 = static_cast<double>(l0);
    t.s1 = static_cast<double>(l1);
    t.id = id;
    t.ref.cv = rc;
    t.ref.p0 = t.p0;
    t.ref.p1 = t.p1;
    t.ref.s0 = t.s0;
    t.ref.s1 = t.s1;
    t.ref.id = id;
    return true;
}

// The piece is what the kernel takes: at most half a turn, under the radius cap, longer than
// eps, inside the box (its ends and the bulge of its part of the turn).
bool pieceAdmissible(const TP& t, const Box& nominal, double eps)
{
    if (!(t.s1 - t.s0 > eps))
        return false;
    Spec s;
    s.a = t.p0;
    s.b = t.p1;
    if (t.ref.cv.arc) {
        const RealL sweep = (static_cast<RealL>(t.s1) - t.s0) / t.ref.cv.r;
        if (sweep > kPiL || t.ref.cv.r > eps * 17592186044416.0)
            return false;
        s.bulge = static_cast<double>(t.ref.cv.dir * std::tan(sweep / 4));
    }
    return admissible(s, nominal, eps);
}

void runOffsets(std::uint64_t seed, long count)
{
    Rng master(seed);
    Rng rng = master.fork(202);
    const long before = g_tally.uncertain;
    long done = 0, tries = 0;
    long perKind[4] = {0, 0, 0, 0};
    while (done < count && tries < 50 * count) {
        ++tries;
        const int e = rng.range(-8, 8);
        const double S = std::ldexp(rng.uniform(0.6, 1.0), e);
        const Box nominal = {-2 * S, -2 * S, 2 * S, 2 * S};
        const double eps = tolerance(nominal);
        const int kind = rng.range(0, 3);
        const Spec X = randomSeg(rng, 0.7 * S, 0.6);
        const double fx0 = rng.coin(0.5) ? 0.0 : rng.uniform(0.0, 0.5);
        const double fx1 = rng.coin(0.5) ? 1.0 : rng.uniform(0.5, 1.0);
        TP ta, tb;
        bool ok = true;
        switch (kind) {
        case 0:                                     // A on X's own curve, B its offset by about eps
            ok = offsetPiece(X, 0.0, fx0, fx1, 1, ta) &&
                 offsetPiece(X, eps * rng.uniform(-2.0, 2.0), rng.uniform(-0.2, 0.6), rng.uniform(0.4, 1.2), 2, tb);
            break;
        case 1:                                     // B an offset of X, A anything
            ta = build(randomSeg(rng, S, 0.5), 1);
            ok = offsetPiece(X, 0.3 * S * rng.uniform(-1.0, 1.0), fx0, fx1, 2, tb);
            break;
        case 2: {                                   // both offsets of X (parallel or concentric)
            const double D1 = 0.2 * S * rng.uniform(-1.0, 1.0);
            const double D2 = rng.coin(0.5) ? D1 + eps * rng.uniform(-2.0, 2.0) : 0.2 * S * rng.uniform(-1.0, 1.0);
            ok = offsetPiece(X, D1, fx0, fx1, 1, ta) &&
                 offsetPiece(X, D2, rng.uniform(0.0, 0.6), rng.uniform(0.4, 1.0), 2, tb);
            break;
        }
        default: {                                  // offsets of two curves that cross
            const Spec Y = randomSeg(rng, 0.7 * S, 0.6);
            ok = offsetPiece(X, eps * rng.uniform(-3.0, 3.0), fx0, fx1, 1, ta) &&
                 offsetPiece(Y, 0.1 * S * rng.uniform(-1.0, 1.0), 0.0, 1.0, 2, tb);
            break;
        }
        }
        if (!ok || !pieceAdmissible(ta, nominal, eps) || !pieceAdmissible(tb, nominal, eps))
            continue;
        const long failures = test::state().failures;
        char label[64];
        std::snprintf(label, sizeof label, "offsets, kind %d, case %ld", kind, done);
        checkPair(ta, tb, eps, label, false);
        GUARANTEE("K14 offset pieces: failed checks", static_cast<double>(test::state().failures - failures), 0);
        ++perKind[kind];
        ++done;
    }
    std::printf("K14: %ld pairs on offset curves (%ld tries; kinds %ld %ld %ld %ld), %ld uncertain at eps / 64\n",
                done, tries, perKind[0], perKind[1], perKind[2], perKind[3], g_tally.uncertain - before);
    for (const auto& kv : g_tally.why)
        std::printf("    uncertain: %-40s %ld\n", kv.first.c_str(), kv.second);
    g_tally.why.clear();
    CHECK(done == count);
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 2, 25000);
    runFixed();
    runRandom(args.seed, args.count);
    runRegressions();
    runExtremeScales(args.seed, args.count / 10);
    runOffsets(args.seed, args.count);
    std::printf("%ld pairs, %ld uncertain (structure not compared)\n", g_tally.cases, g_tally.uncertain);
    return finish();
}
