// CamClip v1. SPDX-License-Identifier: MIT
//
// The two shortcuts of tangent arc chains against the computations they stand for.
//
//   E1 xSharedEndArcsApart (pieces.cpp): two arc pieces with a common stored end `at`, said to
//      meet only there. Against the exact kernel (xCurvesMeet, xOnPiece or the side of the chord,
//      xDistanceCompare): when the shortcut says apart, the pieces have no common point but
//      `at`. The shortcut may abstain where the kernel finds only `at`; it may never say apart
//      where the kernel finds another point. Each pair is also asked with the bound by the second
//      common point off (setSharedEndMeetBoundForTest): the pairs only that bound decides are
//      counted, and it must not take back a decision of the half sweeps. Pairs:
//        S1  whole segments (half 0, as xSegmentsMeetOnlyAtSharedEnd and the output check of
//            extract.cpp build them), random and adversarial: radii 2^-40 to 2^40 (1 pair in 10 at
//            2^+-480 to 2^+-560, outside the domain: the shortcut must abstain or be right), the common end
//            near the circles or far from them, sweeps from 2^-40 to a half turn, tangent and
//            near-tangent (the tangents opposite or equal, off by 0 to 2^-2 rad), on the bound
//            angle = sweep1 / 2 + sweep2 / 2 (lenses, a second end on the other arc), equal
//            radii (tangent circles, the far end moved by up to 3 units in the last place), both
//            orientations at both ends;
//        S2  noding pieces (half +-1) cut from such segments exactly as buildClasses cuts a class
//            of one segment (its ends and x-extremes, counter-clockwise), including radii down
//            to 2^-560 and up to 2^560 (outside the domain: the shortcut must abstain or be right);
//        S3  the pieces node() builds for G1 chains of arcs (the output of fitArcs and of
//            offsets: step150-style) and for the offsets of those chains, every pair of pieces of
//            two classes with a common double end.
//   E2 the whole-part cover query of the run reduction (rawcurve.cpp detourCoveredRuns): on the
//      offsets of the chains of S3 and of random star loops with holes (both sides, several
//      distances and scales, some far from the origin, where eps is at its floor), every part it
//      finds uncovered is also tested by the halving it replaces (setCoverPreQueryCheckForTest):
//      no leaf of those may be covered.
//   E3 xSharedEndApart (pieces.cpp): a line and an arc with a common stored end `at`, said to meet
//      only there, against the exact kernel as in E1, on whole segments and on noding pieces; also
//      with the bound by the arc's sweep off (setSharedEndCornerBoundForTest), which must not decide
//      a pair that is open with it. Lines: in a random direction, along the tangent or near it, at
//      half the sweep from the tangent (the chord to the arc's far end) and within 2^-55 to 2^-2 of
//      that, to the far end and to points of the arc, also moved by up to 3 units in the last place;
//      of lengths 2^-30 to 2^30 of the radius.
//   E4 the answers of the output check without exact arithmetic (extract.cpp meetBadly: segments with
//      the same two ends, segments clearly apart) against the same check with them off
//      (setMeetShortcutsForTest): lines and arcs with no common end, next to each other on two
//      circles that are concentric, tangent, crossing or equal, with gaps and overlaps from 2^-2 down to
//      2^-52 of their size; two segments with both ends in common, their bulges equal, opposite,
//      next to each other or of any size; pairs with one common end.
//
// Arguments: seed, pairs per family of S1, S2, E3 and E4 (scaled down for S3 and E2), and "long" for the
// larger chains of the long variant. An optional file in the format of step150.txt (regions of
// contours of "x y bulge" in hex floats) adds its regions to S3 and E2: `t_shared_end 5 20000
// file <path>`.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "arr/exact.h"
#include "arr/noding.h"
#include "arr/topology.h"
#include "arr/workspace.h"
#include "camclip/boolean.h"
#include "camclip/offset.h"
#include "check.h"
#include "geom/arcmath.h"
#include "gen.h"
#include "offset/offset_impl.h"

using namespace camclip;
using namespace camclip::detail;
using namespace camclip::test;

namespace {

constexpr double kPi = 3.14159265358979323846;

struct Tally {
    long long pairs = 0;          // pairs compared
    long long decided = 0;        //   the shortcut said apart
    long long onlyAt = 0;         //   the kernel found `at` only
    long long disagreements = 0;  //   apart, but the kernel found another common point
    long long byMeetBound = 0;    //   apart only with the bound by the second common point
};

Tally g_s1, g_s2, g_s3, g_e3, g_e3n;

double nowMs()
{
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

// ---- The exact reference.

// X (on the curve of the whole segment, |bulge| <= 1) on its closed arc: on the arc's side of the
// chord, the right of a -> b for bulge > 0 (as onOutSeg of extract.cpp).
bool onWholeArc(const XCurve& c, const XPoint& X)
{
    const int side = xConditionSign(XCurve::segment(c.a, c.b, 0.0), X) * (c.bulge > 0.0 ? 1 : -1);
    return side <= 0;
}

bool onPiece(const XPiece& P, const XPoint& X) { return P.half == 0 ? onWholeArc(P.curve, X) : xOnPiece(P, X); }

const XPoint& otherEnd(const XPiece& P, Point at)
{
    return P.s.kind == XPoint::Kind::Double && same(P.s.p, at) ? P.e : P.s;
}

// Whether the closed pieces P and Q, with the common end at, have a common point other than at.
bool otherCommonPoint(const XPiece& P, const XPiece& Q, Point at)
{
    XPoint X[2];
    const int n = xCurvesMeet(P.curve, Q.curve, X);
    if (n < 0) {
        // One circle: two arcs from at meet again only if one holds the other's far end (they
        // leave at the same way), or both are half turns the opposite ways (the far ends meet).
        return onPiece(P, otherEnd(Q, at)) || onPiece(Q, otherEnd(P, at));
    }
    const XPoint A = XPoint::at(at);
    for (int k = 0; k < n; ++k)
        if (onPiece(P, X[k]) && onPiece(Q, X[k]) && xDistanceCompare(X[k], A, XLen{0, 0}, 1.0) != 0)
            return true;
    return false;
}

void comparePair(const XPiece& P, const XPiece& Q, Tally& t, const char* what)
{
    Point at;
    const bool apart = xSharedEndArcsApart(P, Q, at);
    setSharedEndMeetBoundForTest(false);
    Point at0;
    const bool apartHalves = xSharedEndArcsApart(P, Q, at0);
    setSharedEndMeetBoundForTest(true);
    Point common;
    bool shared = false;
    for (const XPoint* a : {&P.s, &P.e})
        for (const XPoint* b : {&Q.s, &Q.e})
            if (!shared && a->kind == XPoint::Kind::Double && b->kind == XPoint::Kind::Double && same(a->p, b->p)) {
                common = a->p;
                shared = true;
            }
    if (!shared)
        return;
    const bool other = otherCommonPoint(P, Q, apart ? at : common);
    ++t.pairs;
    t.onlyAt += other ? 0 : 1;
    if (apartHalves && !apart)
        CHECK_MSG(false, std::string(what) + ": the bound by the second common point took back a decision of the half sweeps");
    if (apart) {
        ++t.decided;
        if (!apartHalves)
            ++t.byMeetBound;
        if (other) {
            ++t.disagreements;
            char buf[512];
            std::snprintf(buf, sizeof buf,
                          "%s: apart, but another common point: P (%a %a)-(%a %a) bulge %a half %d, Q (%a %a)-(%a %a) "
                          "bulge %a half %d, at (%a %a)",
                          what, P.curve.a.x, P.curve.a.y, P.curve.b.x, P.curve.b.y, P.curve.bulge, P.half,
                          Q.curve.a.x, Q.curve.a.y, Q.curve.b.x, Q.curve.b.y, Q.curve.bulge, Q.half, at.x, at.y);
            CHECK_MSG(false, buf);
        }
    }
}

// ---- Segments.

struct SegD {
    Point a, b;
    double bulge = 0.0;
};

Point rotBy(Point v, double ang) { return pt(v.x * std::cos(ang) - v.y * std::sin(ang), v.x * std::sin(ang) + v.y * std::cos(ang)); }

// The arc that leaves A in the direction tau with the sweep sigma (0 < sigma <= pi), radius r,
// turning left (ccw) or right; A is its start (atStart) or its end (the same arc reversed).
SegD arcFrom(Point A, double tau, double sigma, double r, bool ccw, bool atStart)
{
    const double L = 2.0 * r * std::sin(0.5 * sigma);
    const double chordDir = tau + (ccw ? 0.5 * sigma : -0.5 * sigma);
    const Point B = pt(A.x + L * std::cos(chordDir), A.y + L * std::sin(chordDir));
    double bulge = std::tan(0.25 * sigma);
    if (bulge > 1.0)
        bulge = 1.0;
    if (!ccw)
        bulge = -bulge;
    SegD s;
    if (atStart) {
        s.a = A;
        s.b = B;
        s.bulge = bulge;
    } else {
        s.a = B;
        s.b = A;
        s.bulge = -bulge;
    }
    return s;
}

bool usable(const SegD& s)
{
    return finite(s.a) && finite(s.b) && !same(s.a, s.b) && s.bulge != 0.0 && std::fabs(s.bulge) <= 1.0 &&
           std::isfinite(s.bulge);
}

XPiece wholePiece(const SegD& s)
{
    XPiece P;
    P.curve = XCurve::segment(s.a, s.b, s.bulge);
    P.half = 0;
    P.s = XPoint::at(s.a);
    P.e = XPoint::at(s.b);
    return P;
}

double sweepSample(Rng& rng)
{
    switch (rng.range(0, 4)) {
    case 0: return std::ldexp(1.0, -rng.range(3, 40)) * rng.uniform(1.0, 2.0);   // tiny
    case 1: return rng.uniform(0.01, 3.1);                                         // moderate
    case 2: return kPi - std::ldexp(1.0, -rng.range(2, 45)) * rng.uniform(1.0, 2.0);   // near a half turn
    case 3: return kPi;                                                            // bulge 1
    default: return rng.uniform(0.001, 0.05);                                     // a chain's arcs
    }
}

// A deviation: 0, or +-2^-k for k in 2 .. 55.
double smallAngle(Rng& rng)
{
    if (rng.coin(0.2))
        return 0.0;
    return (rng.coin() ? 1.0 : -1.0) * std::ldexp(1.0, -rng.range(2, 55)) * rng.uniform(1.0, 2.0);
}

// Two segments with the common stored end A (S1 and S2): exponent range of the radius [eLo, eHi].
bool randomPair(Rng& rng, int eLo, int eHi, SegD& s1, SegD& s2)
{
    const int e1 = rng.range(eLo, eHi);
    const double r1 = std::ldexp(rng.uniform(1.0, 2.0), e1);
    const double r2 = rng.coin(0.5) ? r1 * rng.uniform(0.5, 2.0)
                                    : std::ldexp(rng.uniform(1.0, 2.0), std::max(eLo, std::min(eHi, e1 + rng.range(-20, 20))));
    // The common end: near the circles' scale, or far from the origin (small arcs, large centres).
    const double reach = rng.coin(0.7) ? r1 * std::ldexp(1.0, rng.range(-2, 3))
                                       : std::ldexp(1.0, std::max(eLo, std::min(eHi, e1 + rng.range(0, 40))));
    const Point A = pt(reach * rng.uniform(-1.0, 1.0), reach * rng.uniform(-1.0, 1.0));
    const double sig1 = sweepSample(rng), sig2 = sweepSample(rng);
    const bool ccw1 = rng.coin(), ccw2 = rng.coin();
    const bool st1 = rng.coin(), st2 = rng.coin();
    const double tau1 = rng.uniform(0.0, 2.0 * kPi);
    double tau2 = 0.0;
    const int config = rng.range(0, 6);
    switch (config) {
    case 6: {
        // Equal radii, the tangents opposite or equal (exactly tangent circles, or off by a
        // small angle), sweeps of any size; the far end of the second arc moved by up to 3 units
        // in the last place half the time.
        tau2 = tau1 + (rng.coin() ? kPi : 0.0) + (rng.coin() ? 0.0 : smallAngle(rng));
        s1 = arcFrom(A, tau1, sig1, r1, ccw1, true);
        s2 = arcFrom(A, tau2, sig2, r1, ccw2, true);
        if (rng.coin()) {
            const double ulp = std::ldexp(std::fmax(std::fabs(s2.b.x), std::fabs(s2.b.y)), -52);
            s2.b = pt(s2.b.x + ulp * rng.range(-3, 3), s2.b.y + ulp * rng.range(-3, 3));
        }
        if (!st1)
            s1 = SegD{s1.b, s1.a, -s1.bulge};
        if (!st2)
            s2 = SegD{s2.b, s2.a, -s2.bulge};
        return usable(s1) && usable(s2);
    }
    case 0: tau2 = rng.uniform(0.0, 2.0 * kPi); break;               // random
    case 1: tau2 = tau1 + kPi + smallAngle(rng); break;               // a chain: tangents opposite
    case 2: tau2 = tau1 + smallAngle(rng); break;                     // the same tangent
    case 3: {
        // On the bound: the angle between the tangents is sigma1 / 2 + sigma2 / 2 (times 1 + tiny),
        // the arcs turning towards each other.
        const double bound = 0.5 * sig1 + 0.5 * sig2;
        const double ang = bound * (1.0 + smallAngle(rng));
        tau2 = ccw1 ? tau1 + ang : tau1 - ang;
        break;
    }
    case 4: {
        // A lens: both arcs from A to one point B, or to B and a point next to it.
        s1 = arcFrom(A, tau1, sig1, r1, ccw1, true);
        Point B = s1.b;
        if (rng.coin(0.5)) {
            const double ulp = std::ldexp(std::fmax(std::fabs(B.x), std::fabs(B.y)), -52);
            B = pt(B.x + ulp * rng.range(-3, 3), B.y + ulp * rng.range(-3, 3));
        }
        double b2 = std::tan(0.25 * sig2);
        if (b2 > 1.0)
            b2 = 1.0;
        s2.a = A;
        s2.b = B;
        s2.bulge = rng.coin() ? b2 : -b2;
        if (!st1)
            s1 = SegD{s1.b, s1.a, -s1.bulge};
        if (!st2)
            s2 = SegD{s2.b, s2.a, -s2.bulge};
        return usable(s1) && usable(s2);
    }
    default: {
        // The far end of the second arc on (or next to) the first arc.
        s1 = arcFrom(A, tau1, sig1, r1, ccw1, true);
        const double t = rng.uniform(0.0, 1.0);
        Point W = pointOnSeg(s1.a, s1.b, s1.bulge, t, nullptr);
        if (rng.coin(0.3)) {
            const double ulp = std::ldexp(std::fmax(std::fabs(W.x), std::fabs(W.y)), -52);
            W = pt(W.x + ulp * rng.range(-2, 2), W.y + ulp * rng.range(-2, 2));
        }
        double b2 = std::tan(0.25 * sig2);
        if (b2 > 1.0)
            b2 = 1.0;
        s2.a = A;
        s2.b = W;
        s2.bulge = rng.coin() ? b2 : -b2;
        if (!st1)
            s1 = SegD{s1.b, s1.a, -s1.bulge};
        if (!st2)
            s2 = SegD{s2.b, s2.a, -s2.bulge};
        return usable(s1) && usable(s2);
    }
    }
    s1 = arcFrom(A, tau1, sig1, r1, ccw1, st1);
    s2 = arcFrom(A, tau2, sig2, r2, ccw2, st2);
    return usable(s1) && usable(s2);
}

// ---- S2: the pieces of a class of one segment, as buildClasses cuts them.

struct PosT {
    XPoint x;
    int band = 0;
    double key = 0.0;
    int order = 0;   // 0, 1 the segment's ends a, b; 2 an x-extreme
};

std::vector<XPiece> classPieces(const SegD& s)
{
    std::vector<XPiece> out;
    const XCurve C = XCurve::segment(s.a, s.b, s.bulge);
    XPiece upper, lower;
    upper.curve = lower.curve = C;
    upper.half = 1;
    upper.s = XPoint::extreme(C, 1);
    upper.e = XPoint::extreme(C, -1);
    lower.half = -1;
    lower.s = XPoint::extreme(C, -1);
    lower.e = XPoint::extreme(C, 1);
    std::vector<PosT> pos;
    int bandOf[2] = {0, 0};
    double keyOf[2] = {0.0, 0.0};
    for (int end = 0; end < 2; ++end) {
        const Point p = end == 0 ? s.a : s.b;
        PosT q;
        q.x = XPoint::at(p);
        q.order = end;
        const bool up = xOnPiece(upper, q.x), lo = xOnPiece(lower, q.x);
        if (up && lo)
            q.band = xComparePosition(upper, q.x, upper.s) == 0 ? 0 : 2;
        else
            q.band = up ? 1 : 3;
        q.key = q.band == 1 ? -p.x : (q.band == 3 ? p.x : 0.0);
        bandOf[end] = q.band;
        keyOf[end] = q.key;
        pos.push_back(q);
    }
    PosT r;
    r.x = XPoint::extreme(C, 1);
    r.band = 0;
    r.order = 2;
    pos.push_back(r);
    PosT l;
    l.x = XPoint::extreme(C, -1);
    l.band = 2;
    l.order = 2;
    pos.push_back(l);
    std::sort(pos.begin(), pos.end(), [](const PosT& p, const PosT& q) {
        if (p.band != q.band)
            return p.band < q.band;
        if (p.key != q.key)
            return p.key < q.key;
        return p.order < q.order;
    });
    pos.erase(std::unique(pos.begin(), pos.end(), [](const PosT& p, const PosT& q) { return p.band == q.band && p.key == q.key; }),
              pos.end());
    const int np = static_cast<int>(pos.size());
    auto find = [&](int band, double key) {
        for (int i = 0; i < np; ++i)
            if (pos[static_cast<std::size_t>(i)].band == band && pos[static_cast<std::size_t>(i)].key == key)
                return i;
        return -1;
    };
    const int ia = find(bandOf[0], keyOf[0]), ib = find(bandOf[1], keyOf[1]);
    if (ia < 0 || ib < 0 || ia == ib)
        return out;
    const int from = s.bulge > 0.0 ? ia : ib, to = s.bulge > 0.0 ? ib : ia;
    for (int t = from; t != to; t = (t + 1) % np) {
        const int u = (t + 1) % np;
        XPiece P;
        P.curve = C;
        P.half = static_cast<std::int8_t>(pos[static_cast<std::size_t>(t)].band <= 1 ? 1 : -1);
        P.s = pos[static_cast<std::size_t>(t)].x;
        P.e = pos[static_cast<std::size_t>(u)].x;
        out.push_back(P);
    }
    return out;
}

void comparePieces(const std::vector<XPiece>& A, const std::vector<XPiece>& B, Tally& t, const char* what)
{
    for (const XPiece& P : A)
        for (const XPiece& Q : B)
            comparePair(P, Q, t, what);
}

// ---- G1 chains of arcs (fitArcs and offset output: step150-style).

// A closed chain of n arcs through points of the curve r(th) = R0 (1 + w sin(k th + ph)), each
// arc leaving its start along the end tangent of the one before (the last closes with a kink).
Path arcChain(Rng& rng, int n, double R0, Point centre)
{
    const int k = rng.range(2, 7);
    const double w = rng.uniform(0.05, 0.3), ph = rng.uniform(0.0, 2.0 * kPi);
    std::vector<Point> p(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        const double th = 2.0 * kPi * i / n;
        const double rr = R0 * (1.0 + w * std::sin(k * th + ph));
        p[static_cast<std::size_t>(i)] = pt(centre.x + rr * std::cos(th), centre.y + rr * std::sin(th));
    }
    // The start tangent: along the chord from p[n-1] to p[1].
    Point T = sub(p[1], p[static_cast<std::size_t>(n - 1)]);
    const double tl = std::hypot(T.x, T.y);
    T = pt(T.x / tl, T.y / tl);
    Path path;
    path.closed = true;
    for (int i = 0; i < n; ++i) {
        const Point a = p[static_cast<std::size_t>(i)], b = p[static_cast<std::size_t>((i + 1) % n)];
        const Point c = sub(b, a);
        const double ang = std::atan2(T.x * c.y - T.y * c.x, T.x * c.x + T.y * c.y);   // tangent to chord
        double sigma = 2.0 * ang;
        if (sigma > 0.9 * kPi)
            sigma = 0.9 * kPi;
        if (sigma < -0.9 * kPi)
            sigma = -0.9 * kPi;
        const double bulge = i == n - 1 ? 0.0 : std::tan(0.25 * sigma);
        camclip::Vertex v;
        v.p = a;
        v.bulge = bulge;
        path.v.push_back(v);
        T = rotBy(T, sigma);
    }
    return path;
}

// Every pair of adjacent arcs of the paths, as whole segments (S1's form; extract.cpp's check).
void adjacentPairs(const Paths& paths, Tally& t)
{
    for (const Path& p : paths) {
        const std::size_t n = p.segmentCount(), m = p.v.size();
        if (n < 2)
            continue;
        const std::size_t pairs = p.closed ? n : n - 1;
        for (std::size_t i = 0; i < pairs; ++i) {
            const std::size_t j = (i + 1) % m, k = (i + 2) % m;
            const SegD s1{p.v[i].p, p.v[j].p, p.v[i].bulge};
            const SegD s2{p.v[j].p, p.v[k].p, p.v[j].bulge};
            if (usable(s1) && usable(s2))
                comparePair(wholePiece(s1), wholePiece(s2), t, "S1 chain");
        }
    }
}

// S3: node() the paths and compare every pair of arc pieces of two classes with a common double end.
void nodedPairs(const Paths& paths, Tally& t)
{
    std::vector<NodingPath> in(paths.size());
    for (std::size_t i = 0; i < paths.size(); ++i) {
        in[i].path = &paths[i];
        in[i].channel = 0;
        in[i].role = Boundary;
    }
    Workspace& ws = threadWorkspace();
    NodingOptions opt;
    if (node(in.data(), in.size(), opt, ws) != Status::Ok)
        return;
    // The pieces by their double ends.
    struct End {
        double x, y;
        std::int32_t piece;
    };
    std::vector<End> ends;
    for (std::size_t i = 0; i < ws.xpiece.size(); ++i) {
        const XPiece& P = ws.xpiece[i].x;
        if (P.curve.kind != XCurve::Kind::Segment || P.curve.bulge == 0.0)
            continue;
        for (const XPoint* e : {&P.s, &P.e})
            if (e->kind == XPoint::Kind::Double)
                ends.push_back(End{e->p.x, e->p.y, static_cast<std::int32_t>(i)});
    }
    std::sort(ends.begin(), ends.end(), [](const End& a, const End& b) {
        if (a.x != b.x) return a.x < b.x;
        if (a.y != b.y) return a.y < b.y;
        return a.piece < b.piece;
    });
    for (std::size_t i = 0; i < ends.size();) {
        std::size_t j = i + 1;
        while (j < ends.size() && ends[j].x == ends[i].x && ends[j].y == ends[i].y)
            ++j;
        for (std::size_t p = i; p < j; ++p)
            for (std::size_t q = p + 1; q < j; ++q) {
                const XPieceRec& P = ws.xpiece[static_cast<std::size_t>(ends[p].piece)];
                const XPieceRec& Q = ws.xpiece[static_cast<std::size_t>(ends[q].piece)];
                if (P.cls != Q.cls && ends[p].piece != ends[q].piece)
                    comparePair(P.x, Q.x, t, "S3 node");
            }
        i = j;
    }
}

// ---- E2.

CoverPreQueryCounts g_e2;
long long g_offsets = 0, g_floorOffsets = 0;
double g_minEpsUlp = HUGE_VAL;   // the smallest eps of an offset in units in the last place of its coordinates

void offsetsWithCheck(const Region& region, const std::vector<double>& deltas, Tally& s1, Tally& s3, bool nodeThem)
{
    for (const double d : deltas) {
        setCoverPreQueryCheckForTest(true);
        Report rep;
        const Region out = offset(region, d, OffsetOptions(), &rep);
        {
            const Box b = region.bounds();
            const double X = std::fmax(std::fmax(std::fabs(b.xmin), std::fabs(b.xmax)), std::fmax(std::fabs(b.ymin), std::fabs(b.ymax))) +
                             std::fabs(d);
            const double ulpX = std::ldexp(1.0, std::ilogb(X) - 52);
            if (rep.eps > 0.0)
                g_minEpsUlp = std::fmin(g_minEpsUlp, rep.eps / ulpX);
            if (rep.eps > 0.0 && rep.eps <= 32.0 * ulpX)
                ++g_floorOffsets;
        }
        const CoverPreQueryCounts c = coverPreQueryCountsForTest();
        setCoverPreQueryCheckForTest(false);
        ++g_offsets;
        g_e2.eligible += c.eligible;
        g_e2.decided += c.decided;
        g_e2.leaves += c.leaves;
        g_e2.disagreements += c.disagreements;
        CHECK_MSG(c.disagreements == 0, "E2: the whole-part cover query found a part uncovered that the halving covers");
        if (out.empty())
            continue;
        const Paths ps = out.paths();
        adjacentPairs(ps, s1);
        if (nodeThem)
            nodedPairs(ps, s3);
    }
}

// ---- E3.

// X, on the line of the segment, on the closed segment: in the disc on it as diameter.
bool onLineSegment(const SegD& s, const XPoint& X) { return xConditionSign(XCurve::segment(s.a, s.b, 1.0), X) <= 0; }

void compareCorner(const SegD& line, const XPiece& C, Point at, Tally& t, const char* what)
{
    XPiece L;
    L.curve = XCurve::segment(line.a, line.b, 0.0);
    L.s = XPoint::at(line.a);
    L.e = XPoint::at(line.b);
    const bool ends = (C.s.kind == XPoint::Kind::Double && same(C.s.p, at)) || (C.e.kind == XPoint::Kind::Double && same(C.e.p, at));
    if (!ends)
        return;                             // the piece at the other end of the arc
    Point got, got0;
    const bool apart = xSharedEndApart(L, C, got), swapped = xSharedEndApart(C, L, got0);
    CHECK_MSG(apart == swapped, std::string(what) + ": another answer for the pair in the other order");
    setSharedEndCornerBoundForTest(false);
    const bool opposite = xSharedEndApart(L, C, got0);
    setSharedEndCornerBoundForTest(true);
    CHECK_MSG(apart || !opposite, std::string(what) + ": the bound by the sweep took back a decision");
    XPoint X[2];
    const int n = xCurvesMeet(L.curve, C.curve, X);
    const XPoint A = XPoint::at(at);
    bool other = false;
    for (int k = 0; k < n; ++k)
        other = other || (onLineSegment(line, X[k]) && onPiece(C, X[k]) && xDistanceCompare(X[k], A, XLen{0, 0}, 1.0) != 0);
    ++t.pairs;
    t.onlyAt += other ? 0 : 1;
    if (!apart)
        return;
    ++t.decided;
    t.byMeetBound += opposite ? 0 : 1;
    if (other || !same(got, at)) {
        ++t.disagreements;
        char buf[400];
        std::snprintf(buf, sizeof buf, "%s: apart, but another common point: line (%a %a)-(%a %a), arc (%a %a)-(%a %a) bulge %a half %d",
                      what, line.a.x, line.a.y, line.b.x, line.b.y, C.curve.a.x, C.curve.a.y, C.curve.b.x, C.curve.b.y,
                      C.curve.bulge, C.half);
        CHECK_MSG(false, buf);
    }
}

void corner(Rng& rng, int eLo, int eHi)
{
    const int e = rng.range(eLo, eHi);
    const double r = std::ldexp(rng.uniform(1.0, 2.0), e);
    const double reach = rng.coin(0.7) ? std::ldexp(r, rng.range(-2, 3)) : std::ldexp(1.0, std::max(eLo, std::min(eHi, e + rng.range(0, 40))));
    const Point A = pt(reach * rng.uniform(-1.0, 1.0), reach * rng.uniform(-1.0, 1.0));
    const double sigma = sweepSample(rng), tau = rng.uniform(0.0, 2.0 * kPi);
    const bool ccw = rng.coin();
    SegD arc = arcFrom(A, tau, sigma, r, ccw, true);
    if (!usable(arc))
        return;
    const double turn = ccw ? 1.0 : -1.0;
    Point B;
    const int config = rng.range(0, 5);
    if (config <= 2) {
        const double dir = config == 0   ? rng.uniform(0.0, 2.0 * kPi)
                           : config == 1 ? tau + (rng.coin(0.2) ? kPi : 0.0) + smallAngle(rng)
                                         : tau + turn * 0.5 * sigma * (1.0 + smallAngle(rng));
        const double len = rng.coin() ? r * rng.uniform(0.1, 3.0) : std::ldexp(r, rng.range(-30, 30));
        B = pt(A.x + len * std::cos(dir), A.y + len * std::sin(dir));
    } else {
        B = config == 3 ? arc.b : pointOnSeg(arc.a, arc.b, arc.bulge, rng.uniform(0.0, 1.0), nullptr);
        if (config == 5 || rng.coin()) {
            const double ulp = std::ldexp(std::fmax(std::fabs(B.x), std::fabs(B.y)), -52);
            B = pt(B.x + ulp * rng.range(-3, 3), B.y + ulp * rng.range(-3, 3));
        }
    }
    if (!finite(B) || same(A, B))
        return;
    if (rng.coin())
        arc = SegD{arc.b, arc.a, -arc.bulge};
    const SegD line = rng.coin() ? SegD{A, B, 0.0} : SegD{B, A, 0.0};
    compareCorner(line, wholePiece(arc), A, g_e3, "E3");
    for (const XPiece& C : classPieces(arc))
        compareCorner(line, C, A, g_e3n, "E3 noding piece");
}

// The regions of a file in the format of step150.txt.
std::vector<Region> readRegions(const char* path)
{
    std::vector<Region> out;
    FILE* f = std::fopen(path, "r");
    if (!f)
        return out;
    char word[64], name[64];
    while (std::fscanf(f, "%63s", word) == 1) {
        if (std::strcmp(word, "region") != 0)
            continue;
        std::size_t n = 0;
        if (std::fscanf(f, "%63s %zu", name, &n) != 2)
            break;
        Paths ps;
        for (std::size_t c = 0; c < n; ++c) {
            std::size_t m = 0;
            if (std::fscanf(f, "%63s %zu", word, &m) != 2)
                break;
            Path p;
            p.closed = true;
            for (std::size_t k = 0; k < m; ++k) {
                double x = 0, y = 0, b = 0;
                if (std::fscanf(f, "%la %la %la", &x, &y, &b) != 3)
                    break;
                camclip::Vertex v;
                v.p = pt(x, y);
                v.bulge = b;
                p.v.push_back(v);
            }
            ps.push_back(p);
        }
        out.push_back(makeRegion(ps));
    }
    std::fclose(f);
    return out;
}

// ---- E4.

struct MeetTally {
    long long pairs = 0, bad = 0, badBothEnds = 0, badApart = 0, differ = 0;
};
MeetTally g_e4;

void compareMeet(const SegD& s, const SegD& t)
{
    double size = 0.0;
    for (const Point p : {s.a, s.b, t.a, t.b})
        size = std::fmax(size, std::fmax(std::fabs(p.x), std::fabs(p.y)));
    const double eps = std::ldexp(size, -40);
    const bool on = storedSegmentsMeetBadly(s.a, s.b, s.bulge, t.a, t.b, t.bulge, eps);
    setMeetShortcutsForTest(false);
    const bool off = storedSegmentsMeetBadly(s.a, s.b, s.bulge, t.a, t.b, t.bulge, eps);
    setMeetShortcutsForTest(true);
    const int ends = (same(s.a, t.a) || same(s.a, t.b) ? 1 : 0) + (same(s.b, t.a) || same(s.b, t.b) ? 1 : 0);
    ++g_e4.pairs;
    g_e4.bad += off ? 1 : 0;
    g_e4.badBothEnds += off && ends == 2 ? 1 : 0;
    g_e4.badApart += off && ends == 0 ? 1 : 0;
    if (on != off) {
        ++g_e4.differ;
        char buf[400];
        std::snprintf(buf, sizeof buf, "E4: (%a %a)-(%a %a) bulge %a and (%a %a)-(%a %a) bulge %a: %d with the shortcuts, %d without", s.a.x, s.a.y,
                      s.b.x, s.b.y, s.bulge, t.a.x, t.a.y, t.b.x, t.b.y, t.bulge, on ? 1 : 0, off ? 1 : 0);
        CHECK_MSG(false, buf);
    }
}

void meetPair(Rng& rng)
{
    const double R = std::ldexp(rng.uniform(1.0, 2.0), rng.range(-40, 40));
    const double away = rng.coin(0.6) ? 0.0 : std::ldexp(R, rng.range(0, 20));
    const Point A = pt(away * rng.uniform(-1.0, 1.0), away * rng.uniform(-1.0, 1.0));
    const double tau = rng.uniform(0.0, 2.0 * kPi), sweep = sweepSample(rng);
    const bool ccw = rng.coin();
    SegD s = arcFrom(A, tau, sweep, R, ccw, true), t;
    if (rng.coin(0.15))
        s.bulge = 0.0;
    const auto reversed = [](SegD x) { return SegD{x.b, x.a, -x.bulge}; };
    const double tiny = (rng.coin() ? 1.0 : -1.0) * std::ldexp(rng.uniform(1.0, 2.0), -rng.range(2, 52));
    switch (rng.range(0, 5)) {
    case 0: {   // the same two ends
        t = s;
        const int kind = rng.range(0, 4);
        t.bulge = kind == 0 ? s.bulge : kind == 1 ? -s.bulge : kind == 2 ? std::nextafter(s.bulge, 2.0) : kind == 3 ? 0.0 : rng.uniform(-1.0, 1.0);
        if (std::fabs(t.bulge) > 1.0)
            t.bulge = 1.0;
        break;
    }
    case 1: {   // on along the same curve, after a gap or an overlap, also on a circle of another radius there
        const double dir = tau + (ccw ? sweep : -sweep), gap = tiny * R;
        const Point B = pt(s.b.x + gap * std::cos(dir), s.b.y + gap * std::sin(dir));
        t = arcFrom(B, dir + (ccw ? 1.0 : -1.0) * tiny, sweepSample(rng), R * (rng.coin() ? 1.0 : rng.uniform(0.2, 3.0)), rng.coin(0.8) ? ccw : !ccw, true);
        break;
    }
    case 2: {   // beside it: the concentric arc, farther out or in by a gap, shifted along
        const double side = tau + (ccw ? 0.5 * kPi : -0.5 * kPi);
        const Point c = pt(A.x + R * std::cos(side), A.y + R * std::sin(side));
        const double r2 = R * (1.0 + tiny), turn = rng.uniform(-1.0, 1.0) * sweep, from = side + kPi + turn;
        t = arcFrom(pt(c.x + r2 * std::cos(from), c.y + r2 * std::sin(from)), tau + turn, sweepSample(rng), r2, ccw, true);
        break;
    }
    case 3: {   // touching from the other side, or almost
        const double f = rng.uniform(0.0, 1.0);
        const Point m = pointOnSeg(s.a, s.b, s.bulge, f, nullptr);
        const double dir = tau + (ccw ? f * sweep : -f * sweep), off = tiny * R;
        const SegD h = arcFrom(pt(m.x + (ccw ? off : -off) * std::sin(dir), m.y - (ccw ? off : -off) * std::cos(dir)), dir, 0.5 * sweepSample(rng),
                               R * rng.uniform(0.1, 4.0), rng.coin(0.8) ? !ccw : ccw, true);
        t = h;
        if (rng.coin(0.3))
            t.bulge = 0.0;
        break;
    }
    case 4: {   // anywhere near
        const double r2 = R * std::ldexp(1.0, rng.range(-4, 4));
        t = arcFrom(pt(A.x + 2.0 * R * rng.uniform(-1.0, 1.0), A.y + 2.0 * R * rng.uniform(-1.0, 1.0)), rng.uniform(0.0, 2.0 * kPi), sweepSample(rng), r2,
                    rng.coin(), true);
        if (rng.coin(0.3))
            t.bulge = 0.0;
        break;
    }
    default:    // one common end
        t = arcFrom(s.b, rng.uniform(0.0, 2.0 * kPi), sweepSample(rng), R * rng.uniform(0.1, 4.0), rng.coin(), true);
    }
    if (rng.coin())
        t = reversed(t);
    if (!finite(s.a) || !finite(s.b) || !finite(t.a) || !finite(t.b) || same(s.a, s.b) || same(t.a, t.b) || !(std::fabs(s.bulge) <= 1.0) ||
        !(std::fabs(t.bulge) <= 1.0))
        return;
    if (rng.coin())
        compareMeet(s, t);
    else
        compareMeet(t, s);
}

void printTally(const char* name, const Tally& t)
{
    std::printf("%s: %lld pairs, %lld decided apart by the shortcut (%lld only by the bound of the second common point), %lld "
                "with no common point but the shared end (exact), %lld disagreements\n",
                name, t.pairs, t.decided, t.byMeetBound, t.onlyAt, t.disagreements);
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc > 3 ? 3 : argc, argv, 5, 20000);
    bool longRun = false;
    const char* file = nullptr;
    for (int i = 3; i < argc; ++i) {
        if (std::strcmp(argv[i], "long") == 0)
            longRun = true;
        else if (std::strcmp(argv[i], "file") == 0 && i + 1 < argc)
            file = argv[++i];
    }
    const double t0 = nowMs();
    Rng root(args.seed);

    // S1: whole segments.
    {
        Rng rng = root.fork(1);
        for (long k = 0; k < args.count; ++k) {
            SegD s1, s2;
            const int band = rng.range(0, 19);
            const bool ok = band == 0   ? randomPair(rng, -560, -480, s1, s2)
                            : band == 1 ? randomPair(rng, 480, 560, s1, s2)
                                        : randomPair(rng, -40, 40, s1, s2);
            if (ok)
                comparePair(wholePiece(s1), wholePiece(s2), g_s1, "S1");
        }
    }
    const double t1 = nowMs();

    // S2: noding pieces of the same pairs, radii 2^-40 .. 2^40, and outside the domain.
    {
        Rng rng = root.fork(2);
        for (long k = 0; k < args.count; ++k) {
            SegD s1, s2;
            const int band = rng.range(0, 19);
            const bool ok = band == 0   ? randomPair(rng, -560, -480, s1, s2)
                            : band == 1 ? randomPair(rng, 480, 560, s1, s2)
                                        : randomPair(rng, -40, 40, s1, s2);
            if (ok)
                comparePieces(classPieces(s1), classPieces(s2), g_s2, "S2");
        }
    }
    // E3: lines and arcs.
    {
        Rng rng = root.fork(4);
        for (long k = 0; k < args.count; ++k) {
            const int band = rng.range(0, 19);
            corner(rng, band == 0 ? -560 : band == 1 ? 480 : -40, band == 0 ? -480 : band == 1 ? 560 : 40);
        }
    }
    // E4: pairs of output segments.
    {
        Rng rng = root.fork(5);
        for (long k = 0; k < 4 * args.count; ++k)
            meetPair(rng);
        std::printf("E4: %lld pairs, %lld meet badly (%lld with both ends in common, %lld with none), %lld answers differ\n", g_e4.pairs, g_e4.bad,
                    g_e4.badBothEnds, g_e4.badApart, g_e4.differ);
        GUARANTEE("E4 output check with and without its shortcuts: answers that differ", static_cast<double>(g_e4.differ), 0.0);
        CHECK_MSG(g_e4.badBothEnds > args.count / 100 && g_e4.badApart > args.count / 100, "E4 reaches pairs that meet badly of both kinds");
    }
    const double t2 = nowMs();

    // S3 and E2: chains, their offsets, node().
    {
        Rng rng = root.fork(3);
        const long chains = std::max(1L, args.count / 2000);
        for (long k = 0; k < chains; ++k) {
            const int e = rng.range(-20, 20);
            const double R0 = std::ldexp(rng.uniform(1.0, 2.0), e);
            // About the origin, near it, or far from it (eps then at its floor of 32 units in the last
            // place of the coordinates, where the margins are smallest).
            const int where = rng.range(0, 9);
            const double far = std::ldexp(R0, rng.range(10, 30));
            const Point centre = where <= 4   ? pt(0.0, 0.0)
                                 : where <= 6 ? pt(R0 * rng.uniform(-50.0, 50.0), R0 * rng.uniform(-50.0, 50.0))
                                              : pt(far * rng.uniform(0.5, 1.0), -far * rng.uniform(0.5, 1.0));
            const int n = rng.range(40, longRun ? 400 : 180);
            const Path chain = arcChain(rng, n, R0, centre);
            const Region region = makeRegion(chain);
            if (region.status() != Status::Ok || region.empty())
                continue;
            nodedPairs(region.paths(), g_s3);
            adjacentPairs(region.paths(), g_s1);
            std::vector<double> deltas;
            for (const double f : {0.01, 0.05, 0.2})
                deltas.push_back((rng.coin() ? 1.0 : -1.0) * f * R0 * rng.uniform(0.5, 1.5));
            offsetsWithCheck(region, deltas, g_s1, g_s3, k % 2 == 0);
            // A star loop of lines and arcs (corners: joins, trims and connectors of every kind).
            const Region star = makeRegion(randomLoopWithHoles(rng, rng.range(8, 40), centre, 0.5 * R0, R0, 0.5, 2));
            if (star.status() == Status::Ok && !star.empty()) {
                std::vector<double> sd;
                for (const double f : {0.003, 0.03, 0.1})
                    sd.push_back((rng.coin() ? 1.0 : -1.0) * f * R0 * rng.uniform(0.5, 1.5));
                offsetsWithCheck(star, sd, g_s1, g_s3, false);
            }
        }
        if (file) {
            const std::vector<Region> regions = readRegions(file);
            std::printf("%s: %zu regions\n", file, regions.size());
            for (const Region& region : regions) {
                if (region.empty())
                    continue;
                nodedPairs(region.paths(), g_s3);
                adjacentPairs(region.paths(), g_s1);
                const Box b = region.bounds();
                const double size = std::fmax(b.xmax - b.xmin, b.ymax - b.ymin);
                std::vector<double> deltas;
                for (const double f : {0.005, 0.01, 0.02, 0.05, 0.1})
                    for (const double s : {1.0, -1.0})
                        deltas.push_back(s * f * size);
                offsetsWithCheck(region, deltas, g_s1, g_s3, true);
            }
        }
    }
    const double t3 = nowMs();

    printTally("E1 S1 whole segments", g_s1);
    printTally("E1 S2 noding pieces of one-segment classes", g_s2);
    printTally("E1 S3 pieces of node() on chains and their offsets", g_s3);
    for (const Tally* t : {&g_e3, &g_e3n})
        std::printf("E3 %s: %lld pairs, %lld decided (%lld only by the sweep), %lld with no other common point (exact), %lld "
                    "disagreements\n",
                    t == &g_e3 ? "whole segments" : "noding pieces", t->pairs, t->decided, t->byMeetBound, t->onlyAt, t->disagreements);
    std::printf("E2: %lld offsets, %lld parts given the whole-part query, %lld found uncovered by it (%lld leaves of "
                "the halving checked), %lld disagreements\n",
                g_offsets, g_e2.eligible, g_e2.decided, g_e2.leaves, g_e2.disagreements);
    std::printf("E2: %lld offsets with eps at its floor of 32 units in the last place (smallest eps %.0f units)\n",
                g_floorOffsets, g_minEpsUlp);
    std::printf("time: S1 %.0f ms, S2 and E3 %.0f ms, S3 and E2 %.0f ms\n", t1 - t0, t2 - t1, t3 - t2);
    CHECK(g_s1.disagreements == 0 && g_s2.disagreements == 0 && g_s3.disagreements == 0);
    CHECK_MSG(g_s1.decided > 0 && g_s2.decided > 0 && g_s3.decided > 0, "the shortcut decided no pair of some family");
    CHECK(g_e3.disagreements == 0 && g_e3n.disagreements == 0);
    CHECK_MSG(g_e3.byMeetBound > 0 && g_e3n.byMeetBound > 0, "the bound by the sweep decided no corner");
    CHECK_MSG(g_e3.onlyAt < g_e3.pairs && g_e3n.onlyAt < g_e3n.pairs, "no corner with another common point");
    CHECK_MSG(g_e2.decided > 0, "the whole-part query decided no part");
    return finish();
}
