// CamClip v1. SPDX-License-Identifier: MIT

#include "kernel/contacts.h"

#include <cmath>

#include "geom/arcmath.h"
#include "geom/curve.h"

namespace camclip {
namespace detail {

namespace {

const double kPi = 3.14159265358979323846;
const double kTwoPi = 6.28318530717958647692;

// sqrt((x - y)(x + y)) for 0 <= y <~ x without overflow or underflow of the product: both
// factors are scaled by the power of two of x. In the range where the plain product is a
// normal double this is the plain form bit for bit, and it scales by 2^k bit for bit.
double halfChord(double x, double y)
{
    if (!(x > 0.0) || !std::isfinite(x)) {
        const double h2 = (x - y) * (x + y);
        return h2 > 0.0 ? std::sqrt(h2) : 0.0;
    }
    const int e = std::ilogb(x);
    const double u = std::scalbn(x - y, -e), v = std::scalbn(x + y, -e);
    const double h2 = u * v;
    return h2 > 0.0 ? std::scalbn(std::sqrt(h2), e) : 0.0;
}

inline const Curve& curveOf(const ContactPiece& piece)
{
    return piece.curves[piece.curve];
}

inline double sdOn(const ContactPiece& piece, Point p)
{
    return sd(piece.curves, piece.curve, p);
}

// The fixed order of a pair: by id, then by the data, so that the order never depends on
// which piece the caller names first.
bool before(const ContactPiece& x, const ContactPiece& y)
{
    if (x.id != y.id)
        return x.id < y.id;
    const double kx[6] = {x.p0.x, x.p0.y, x.p1.x, x.p1.y, x.s0, x.s1};
    const double ky[6] = {y.p0.x, y.p0.y, y.p1.x, y.p1.y, y.s0, y.s1};
    for (int i = 0; i < 6; ++i) {
        if (kx[i] != ky[i])
            return kx[i] < ky[i];
    }
    return x.curve < y.curve;
}

// A point known from the ends: an end contact or a shared vertex.
struct Known {
    Point       p;
    double      tA, tB;
    double      residual;
    std::int8_t endA, endB;
    bool        shared;
};

struct Candidate {
    Point       p;
    ContactKind kind;
    double      gap;
};

inline Point midPoint(Point a, Point b)
{
    return pt(0.5 * (a.x + b.x), 0.5 * (a.y + b.y));
}

// ---- Interior points of the two curves (4.4 step 3). Every formula works in the canonical
// order of the pair, so that the same bits come out whichever piece the caller names first.

int lineLine(const Curve& ca, double lenA, const Curve& cb, double lenB, double eps,
             Candidate* out)
{
    const double den = cross(ca.t, cb.t);
    const double longer = lenA > lenB ? lenA : lenB;
    // Closer to parallel than eps over the longer piece: wherever they cross inside both,
    // the ends of each lie within eps of the other, so the ends and the overlap test decide.
    if (!(std::fabs(den) * longer > eps))
        return 0;
    const double s = cross(sub(cb.a, ca.a), cb.t) / den;
    out[0].p = pt(ca.a.x + s * ca.t.x, ca.a.y + s * ca.t.y);
    out[0].kind = ContactKind::Cross;
    out[0].gap = 0.0;
    return 1;
}

int lineArcCrossings(const Curve& line, const Curve& arc, double h, Candidate* out);
int arcArcCrossings(const Curve& ca, const Curve& cb, Candidate* out);

// h is the signed distance of the centre from the line (positive on its left), q the foot
// of the normal through the centre.
int lineArc(const Curve& line, const Curve& arc, double eps, Candidate* out)
{
    const Point n = perp(line.t);
    const double h = cross(line.t, sub(arc.c, line.a));
    const double ah = std::fabs(h);
    const double r = arc.r;
    if (ah > r + eps)
        return 0;
    if (std::fabs(ah - r) <= eps) {
        // The middle of the closest pair: q on the line and the point of the circle nearest
        // the line, both on the normal through the centre.
        const double towards = h >= 0.0 ? -1.0 : 1.0;      // from the centre to the line
        const double m = 0.5 * (ah + r);
        out[0].p = pt(arc.c.x + towards * m * n.x, arc.c.y + towards * m * n.y);
        out[0].kind = ContactKind::Touch;
        out[0].gap = std::fabs(ah - r);
        return 1;
    }
    return lineArcCrossings(line, arc, h, out);
}

// The two crossings of a line and a circle that cross (|h| < r), h as in lineArc.
int lineArcCrossings(const Curve& line, const Curve& arc, double h, Candidate* out)
{
    const Point n = perp(line.t);
    const double ah = std::fabs(h);
    const double r = arc.r;
    const Point q = pt(arc.c.x - h * n.x, arc.c.y - h * n.y);
    out[0].kind = out[1].kind = ContactKind::Cross;
    out[0].gap = out[1].gap = 0.0;
    // The crossings themselves from the curvature form. Along the line
    // q0 + s u, f of the arc (curve.h) is the quadratic (k / 2) s^2 + b s + c, whose roots
    // are the crossings. q0 is the foot of the arc's anchor on the line, so |q0 - anchor| is
    // at most the smaller of the work size and the diameter, and every coefficient keeps the
    // digits of the coordinates whatever the radius. From the centre, the half chord
    // sqrt((r - h)(r + h)) would carry an error of ulp(r) r / s along the line.
    const Point u = line.t;
    const Point q0 = add(line.a, mul(u, dot(sub(arc.a, line.a), u)));
    const Point d0 = sub(q0, arc.a);
    const Point na = perp(arc.t);
    const double qa = 0.5 * arc.k;
    const double qb = arc.k * dot(d0, u) - dot(u, na);
    const double qc = 0.5 * kNorm2(arc.k, d0) - dot(d0, na);
    double disc = qb * qb - 4.0 * qa * qc;
    if (disc < 0.0)
        disc = 0.0;
    const double root = std::sqrt(disc);
    const double qq = -0.5 * (qb + (qb < 0.0 ? -root : root));
    if (qq != 0.0) {
        const double sA = qq / qa, sB = qc / qq;
        const double lo = sA < sB ? sA : sB, hi = sA < sB ? sB : sA;
        out[0].p = add(q0, mul(u, lo));
        out[1].p = add(q0, mul(u, hi));
        if (finite(out[0].p) && finite(out[1].p))
            return 2;
    }
    const double s = halfChord(r, ah);
    out[0].p = pt(q.x - s * line.t.x, q.y - s * line.t.y);
    out[1].p = pt(q.x + s * line.t.x, q.y + s * line.t.y);
    return 2;
}

// Points are placed from the centre of the smaller circle: from the
// larger one the half chord would come from a difference of two numbers of the size of the
// larger radius. Equal radii: the lexicographically smaller centre.
int arcArc(const Curve& ca, const Curve& cb, double eps, Candidate* out)
{
    const Point cc = sub(cb.c, ca.c);
    const double D = norm(cc);
    const double r1 = ca.r, r2 = cb.r;
    const double dr = std::fabs(r1 - r2);
    // One circle: every point of each circle is within D + dr of the other, so every
    // stretch between two known points is within eps of B and the ends decide.
    // Circles that are apart by more than eps somewhere have a touch or crossings.
    if (D + dr <= eps)
        return 0;
    if (D > r1 + r2 + eps || D < dr - eps)
        return 0;
    // Here D > 0: D = 0 would need dr > eps, and then D < dr - eps.
    const bool fromA = r1 < r2 || (r1 == r2 && lexLess(ca.c, cb.c));
    const Point o = fromA ? ca.c : cb.c;
    const double rs = fromA ? r1 : r2, rl = fromA ? r2 : r1;
    const Point w = fromA ? pt(cc.x / D, cc.y / D) : pt(-cc.x / D, -cc.y / D);  // to the other centre
    const double outer = D - (r1 + r2);
    if (std::fabs(outer) <= eps) {
        // Outside each other: the closest points are o + rs w and o + (D - rl) w.
        const double m = 0.5 * (rs + (D - rl));
        out[0].p = pt(o.x + m * w.x, o.y + m * w.y);
        out[0].kind = ContactKind::Touch;
        out[0].gap = std::fabs(outer);
        return 1;
    }
    const double inner = D - dr;
    if (std::fabs(inner) <= eps) {
        // The small circle inside the large one, touching on the far side from the large
        // centre: the closest points are o - rs w and o + (D - rl) w.
        const double m = 0.5 * ((D - rl) - rs);
        out[0].p = pt(o.x + m * w.x, o.y + m * w.y);
        out[0].kind = ContactKind::Touch;
        out[0].gap = std::fabs(inner);
        return 1;
    }
    return arcArcCrossings(ca, cb, out);
}

// The two crossings of two circles that cross (|r1 - r2| < D < r1 + r2), placed as in arcArc.
int arcArcCrossings(const Curve& ca, const Curve& cb, Candidate* out)
{
    const Point cc = sub(cb.c, ca.c);
    const double D = norm(cc);
    const double r1 = ca.r, r2 = cb.r;
    const bool fromA = r1 < r2 || (r1 == r2 && lexLess(ca.c, cb.c));
    const Point o = fromA ? ca.c : cb.c;
    const double rs = fromA ? r1 : r2, rl = fromA ? r2 : r1;
    const Point w = fromA ? pt(cc.x / D, cc.y / D) : pt(-cc.x / D, -cc.y / D);  // to the other centre
    const double along = 0.5 * (D + (rs - rl) * ((rs + rl) / D));
    const double h = halfChord(rs, along);        // the product would overflow from 2^512
    const Point v = perp(w);
    out[0].p = pt(o.x + along * w.x - h * v.x, o.y + along * w.y - h * v.y);
    out[1].p = pt(o.x + along * w.x + h * v.x, o.y + along * w.y + h * v.y);
    out[0].kind = out[1].kind = ContactKind::Cross;
    out[0].gap = out[1].gap = 0.0;
    return 2;
}

int interior(const ContactPiece& A, const ContactPiece& B, double eps, Candidate* out)
{
    const Curve& ca = curveOf(A);
    const Curve& cb = curveOf(B);
    const bool lineA = ca.k == 0.0, lineB = cb.k == 0.0;
    if (lineA && lineB)
        return lineLine(ca, A.s1 - A.s0, cb, B.s1 - B.s0, eps, out);
    if (lineA)
        return lineArc(ca, cb, eps, out);
    if (lineB)
        return lineArc(cb, ca, eps, out);
    return arcArc(ca, cb, eps, out);
}

double residualOf(const ContactPiece& A, const ContactPiece& B, Point p)
{
    const double a = std::fabs(sdOn(A, p));
    const double b = std::fabs(sdOn(B, p));
    return a > b ? a : b;
}

// Step 5. Returns false if the point is still above its bound after the correction.
bool residualCheck(const ContactPiece& A, const ContactPiece& B, double eps, Candidate& cand,
                   double& residual)
{
    const double bound = cand.kind == ContactKind::Cross ? 0.125 * eps
                                                         : 0.5 * cand.gap + 0.125 * eps;
    residual = residualOf(A, B, cand.p);
    if (residual <= bound)
        return true;
    const Curve& ca = curveOf(A);
    const Curve& cb = curveOf(B);
    Point p = cand.p;
    for (int round = 0; round < 2; ++round) {
        if (cand.kind == ContactKind::Cross) {
            p = projectOn(ca, p);
            p = projectOn(cb, p);
        } else {
            p = midPoint(projectOn(ca, p), projectOn(cb, p));
        }
    }
    const double again = residualOf(A, B, p);
    if (finite(p) && again < residual) {
        cand.p = p;
        residual = again;
    }
    return residual <= bound;
}

// Arc length of the projection of p, brought next to the piece's range (paramOf gives
// (-pi r, pi r] about the anchor of a circle).
double rawParam(const ContactPiece& piece, Point p)
{
    const Curve& cv = curveOf(piece);
    double s = paramOf(cv, p);
    if (cv.k != 0.0) {
        const double period = kTwoPi / std::fabs(cv.k);
        const double mid = 0.5 * (piece.s0 + piece.s1);
        if (s - mid > 0.5 * period)
            s -= period;
        else if (s - mid < -0.5 * period)
            s += period;
    }
    return s;
}

// Rule 4 without the allowance at the ends: the projection of p onto the curve lies in the
// piece's range. (Not the side of the chord: for a flat arc a point within eps of the circle
// beyond an end can lie on the chord's line.)
bool withinExtent(const ContactPiece& piece, Point p)
{
    const double s = rawParam(piece, p);
    return s >= piece.s0 && s <= piece.s1;
}

bool lessAlong(double ta, double tb, double ua, double ub)
{
    return ta < ua || (ta == ua && tb < ub);
}

// s brought next to the piece's range, as rawParam does.
double nearRange(const ContactPiece& piece, double s)
{
    const Curve& cv = curveOf(piece);
    if (cv.k != 0.0) {
        const double period = kTwoPi / std::fabs(cv.k);
        const double mid = 0.5 * (piece.s0 + piece.s1);
        if (s - mid > 0.5 * period)
            s -= period;
        else if (s - mid < -0.5 * period)
            s += period;
    }
    return s;
}

// The parameters on A's curve where |sd| of B's curve along A can have an extreme other than
// at an end: where the normal of A passes through B's centre (B a circle) or is parallel to
// the normal of B (B a line). Along a line A and a line B, sd is linear: none. Along a line A
// and a circle B, |p - c| is smallest at the foot of c. Along a circle A, sd of a line is
// a + R cos(angle) and sd of a circle a function of the cosine of the angle to the line of the
// centres: both are stationary there and on the opposite side only.
int criticalParams(const ContactPiece& A, const ContactPiece& B, double* s)
{
    const Curve& ca = curveOf(A);
    const Curve& cb = curveOf(B);
    if (ca.k == 0.0) {
        if (cb.k == 0.0)
            return 0;
        s[0] = dot(sub(cb.c, ca.a), ca.t);
        return 1;
    }
    Point w;
    if (cb.k == 0.0) {
        w = perp(cb.t);
    } else {
        const Point cc = sub(cb.c, ca.c);
        const double D = norm(cc);
        if (!(D > 0.0))
            return 0;                              // concentric: sd of B is constant along A
        w = pt(cc.x / D, cc.y / D);
    }
    // The outward normal at the anchor is -n for a counter-clockwise curve, n for a clockwise
    // one; walking s along the curve turns it by k s counter-clockwise.
    const Point n = perp(ca.t);
    const Point ua = ca.k > 0.0 ? pt(-n.x, -n.y) : n;
    const double turn = std::atan2(cross(ua, w), dot(ua, w));
    const double half = kPi / std::fabs(ca.k);
    s[0] = nearRange(A, turn / ca.k);
    s[1] = nearRange(A, turn / ca.k + half);
    return 2;
}

// The stretch [t0, t1] of A is within eps of B's curve at every point, given that its two
// ends are: |sd| of B along it is largest at an end or at a critical point inside it,
// so the middle and those are tested.
bool stretchNear(const ContactPiece& A, const ContactPiece& B, double t0, double t1, double eps)
{
    const Curve& ca = curveOf(A);
    if (!(std::fabs(sdOn(B, pointAtParam(ca, 0.5 * (t0 + t1)))) <= eps))
        return false;
    double s[2];
    const int n = criticalParams(A, B, s);
    for (int i = 0; i < n; ++i) {
        if (!(s[i] > t0 && s[i] < t1))
            continue;
        if (!(std::fabs(sdOn(B, pointAtParam(ca, s[i]))) <= eps))
            return false;
    }
    return true;
}

// Step 2: the stretch (t0, t1) of A between two known points is an overlap: within eps of
// B's curve everywhere, and its middle on B.
bool stretchOnB(const ContactPiece& A, const ContactPiece& B, double t0, double t1, double eps)
{
    return stretchNear(A, B, t0, t1, eps) &&
           onPiece(B, pointAtParam(curveOf(A), 0.5 * (t0 + t1)), eps);
}

// Step 3: a computed point p (at tA, tB) is the meeting that the known point k already stands
// for if it is within eps / 2 of it, or if between the two each piece stays within eps of
// the other curve. Near a shallow meeting the computed point lies
// anywhere within eps / sin(phi) along the curves, not within eps / 2 of the known point;
// where the curves part by more than eps between the two, they are two meetings.
bool sameMeeting(const ContactPiece& A, const ContactPiece& B, Point p, double tA, double tB,
                 const Known& k, double eps)
{
    if (dist(p, k.p) <= 0.5 * eps)
        return true;
    const double a0 = tA < k.tA ? tA : k.tA, a1 = tA < k.tA ? k.tA : tA;
    const double b0 = tB < k.tB ? tB : k.tB, b1 = tB < k.tB ? k.tB : tB;
    return stretchNear(A, B, a0, a1, eps) && stretchNear(B, A, b0, b1, eps);
}

// The pair in canonical order.
ContactResult contactsOrdered(const ContactPiece& A, const ContactPiece& B, double eps)
{
    ContactResult res;
    Known known[4];
    int nk = 0;
    bool doneA[2] = {false, false}, doneB[2] = {false, false};
    const Point endsA[2] = {A.p0, A.p1}, endsB[2] = {B.p0, B.p1};
    const double sA[2] = {A.s0, A.s1}, sB[2] = {B.s0, B.s1};
    const std::int32_t vA[2] = {A.v0, A.v1}, vB[2] = {B.v0, B.v1};

    // Shared vertices, named by the caller, and ends with the same coordinates.
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            if (doneA[i] || doneB[j])
                continue;
            const bool shared = vA[i] >= 0 && vA[i] == vB[j];
            if (!shared && !same(endsA[i], endsB[j]))
                continue;
            Known& k = known[nk++];
            k.p = endsA[i];
            k.tA = sA[i];
            k.tB = sB[j];
            k.residual = residualOf(A, B, endsA[i]);
            k.endA = static_cast<std::int8_t>(i);
            k.endB = static_cast<std::int8_t>(j);
            k.shared = shared;
            doneA[i] = doneB[j] = true;
        }
    }
    // Step 1: each remaining end against the other piece.
    for (int i = 0; i < 2; ++i) {
        if (doneA[i])
            continue;
        const double d = sdOn(B, endsA[i]);
        if (!(std::fabs(d) <= eps) || !onPiece(B, endsA[i], eps))
            continue;
        Known& k = known[nk++];
        k.p = endsA[i];
        k.tA = sA[i];
        k.tB = paramOnPiece(B, endsA[i]);
        k.residual = std::fabs(d);
        k.endA = static_cast<std::int8_t>(i);
        k.endB = -1;
        k.shared = false;
    }
    for (int j = 0; j < 2; ++j) {
        if (doneB[j])
            continue;
        const double d = sdOn(A, endsB[j]);
        if (!(std::fabs(d) <= eps) || !onPiece(A, endsB[j], eps))
            continue;
        Known& k = known[nk++];
        k.p = endsB[j];
        k.tA = paramOnPiece(A, endsB[j]);
        k.tB = sB[j];
        k.residual = std::fabs(d);
        k.endA = -1;
        k.endB = static_cast<std::int8_t>(j);
        k.shared = false;
    }
    // In order along A (insertion sort; at most four).
    for (int i = 1; i < nk; ++i) {
        const Known x = known[i];
        int j = i - 1;
        while (j >= 0 && lessAlong(x.tA, x.tB, known[j].tA, known[j].tB)) {
            known[j + 1] = known[j];
            --j;
        }
        known[j + 1] = x;
    }

    // Step 2: overlaps between consecutive known points.
    int lastEnd = -1;                           // index of the known point that ends the last overlap
    for (int i = 0; i + 1 < nk; ++i) {
        const Known& x = known[i];
        const Known& y = known[i + 1];
        if (!(x.tA < y.tA) || !(dist(x.p, y.p) > eps))
            continue;
        if (!stretchOnB(A, B, x.tA, y.tA, eps))
            continue;
        if (lastEnd == i && res.overlaps > 0) {
            ContactOverlap& o = res.o[res.overlaps - 1];
            o.tA1 = y.tA;
            o.tB1 = y.tB;
        } else {
            ContactOverlap& o = res.o[res.overlaps++];
            o.tA0 = x.tA;
            o.tA1 = y.tA;
            o.tB0 = x.tB;
            o.tB1 = y.tB;
        }
        lastEnd = i + 1;
    }

    // Step 3: interior points.
    Candidate cand[2];
    const int nc = interior(A, B, eps, cand);
    Contact kept[2];
    int nkept = 0;
    for (int i = 0; i < nc; ++i) {
        Candidate& c = cand[i];
        double residual = 0.0;
        const bool ok = residualCheck(A, B, eps, c, residual);
        if (!finite(c.p))
            continue;
        if (!withinExtent(A, c.p) || !withinExtent(B, c.p))
            continue;
        const double tA = paramOnPiece(A, c.p);
        const double tB = paramOnPiece(B, c.p);
        bool nearKnown = false;
        for (int j = 0; j < nk; ++j) {
            if (sameMeeting(A, B, c.p, tA, tB, known[j], eps)) {
                nearKnown = true;
                break;
            }
        }
        if (nearKnown)
            continue;
        bool inOverlap = false;
        for (int j = 0; j < res.overlaps; ++j) {
            const ContactOverlap& o = res.o[j];
            const double blo = o.tB0 < o.tB1 ? o.tB0 : o.tB1;
            const double bhi = o.tB0 < o.tB1 ? o.tB1 : o.tB0;
            if ((tA >= o.tA0 && tA <= o.tA1) || (tB >= blo && tB <= bhi)) {
                inOverlap = true;
                break;
            }
        }
        if (inOverlap)
            continue;
        Contact& k = kept[nkept++];
        k.p = c.p;
        k.tA = tA;
        k.tB = tB;
        k.residual = residual;
        k.gap = c.gap;
        k.kind = c.kind;
        k.endA = k.endB = -1;
        k.failed = !ok;
    }

    // The result: the end contacts that are not shared, then the interior points, in order
    // along A.
    for (int i = 0; i < nk; ++i) {
        if (known[i].shared)
            continue;
        Contact& k = res.c[res.count++];
        k.p = known[i].p;
        k.tA = known[i].tA;
        k.tB = known[i].tB;
        k.residual = known[i].residual;
        k.gap = 0.0;
        k.kind = ContactKind::End;
        k.endA = known[i].endA;
        k.endB = known[i].endB;
        k.failed = false;
    }
    for (int i = 0; i < nkept; ++i) {
        res.c[res.count++] = kept[i];
        if (kept[i].failed)
            ++res.residualFailures;
    }
    for (int i = 1; i < res.count; ++i) {
        const Contact x = res.c[i];
        int j = i - 1;
        while (j >= 0 && lessAlong(x.tA, x.tB, res.c[j].tA, res.c[j].tB)) {
            res.c[j + 1] = res.c[j];
            --j;
        }
        res.c[j + 1] = x;
    }
    return res;
}

void exchangeRoles(ContactResult& res)
{
    for (int i = 0; i < res.count; ++i) {
        Contact& c = res.c[i];
        const double t = c.tA;
        c.tA = c.tB;
        c.tB = t;
        const std::int8_t e = c.endA;
        c.endA = c.endB;
        c.endB = e;
    }
    for (int i = 0; i < res.overlaps; ++i) {
        ContactOverlap& o = res.o[i];
        const ContactOverlap x = o;
        if (x.tB0 < x.tB1) {
            o.tA0 = x.tB0;
            o.tA1 = x.tB1;
            o.tB0 = x.tA0;
            o.tB1 = x.tA1;
        } else {
            o.tA0 = x.tB1;
            o.tA1 = x.tB0;
            o.tB0 = x.tA1;
            o.tB1 = x.tA0;
        }
    }
}

} // namespace

ContactPiece pieceOfSegment(const Curve& curve, Point a, Point b, double length, std::int32_t id)
{
    ContactPiece piece;
    piece.curves = &curve;
    piece.curve = 0;
    piece.p0 = a;
    piece.p1 = b;
    piece.s0 = 0.0;
    piece.s1 = length;
    piece.id = id;
    return piece;
}

bool onPiece(const ContactPiece& piece, Point p, double eps)
{
    if (dist(p, piece.p0) <= eps || dist(p, piece.p1) <= eps)
        return true;
    return withinExtent(piece, p);
}

double paramOnPiece(const ContactPiece& piece, Point p)
{
    double s = rawParam(piece, p);
    if (s < piece.s0)
        s = piece.s0;
    if (s > piece.s1)
        s = piece.s1;
    return s;
}

int curveCrossings(const ContactPiece& A, const ContactPiece& B, double eps, Point* out)
{
    const bool swap = before(B, A);
    const ContactPiece& X = swap ? B : A;
    const ContactPiece& Y = swap ? A : B;
    const Curve& ca = curveOf(X);
    const Curve& cb = curveOf(Y);
    const bool lineA = ca.k == 0.0, lineB = cb.k == 0.0;
    Candidate cand[2];
    int nc = 0;
    if (lineA && lineB) {
        const double den = cross(ca.t, cb.t);
        if (den != 0.0) {
            const double s = cross(sub(cb.a, ca.a), cb.t) / den;
            cand[0].p = pt(ca.a.x + s * ca.t.x, ca.a.y + s * ca.t.y);
            cand[0].kind = ContactKind::Cross;
            cand[0].gap = 0.0;
            nc = 1;
        }
    } else if (lineA || lineB) {
        const Curve& line = lineA ? ca : cb;
        const Curve& arc = lineA ? cb : ca;
        const double h = cross(line.t, sub(arc.c, line.a));
        if (std::fabs(h) < arc.r)
            nc = lineArcCrossings(line, arc, h, cand);
    } else {
        const double D = norm(sub(cb.c, ca.c));
        if (D > 0.0 && std::fabs(ca.r - cb.r) < D && D < ca.r + cb.r)
            nc = arcArcCrossings(ca, cb, cand);
    }
    int n = 0;
    for (int i = 0; i < nc; ++i) {
        // Near a tangency or a parallel the formulas can lose the point altogether: only a
        // point within the bound of step 5 of both curves is a crossing.
        double residual = 0.0;
        if (residualCheck(X, Y, eps, cand[i], residual) && finite(cand[i].p))
            out[n++] = cand[i].p;
    }
    return n;
}

ContactResult contacts(const ContactPiece& A, const ContactPiece& B, double eps)
{
    if (before(B, A)) {
        ContactResult res = contactsOrdered(B, A, eps);
        exchangeRoles(res);
        return res;
    }
    return contactsOrdered(A, B, eps);
}

} // namespace detail
} // namespace camclip
