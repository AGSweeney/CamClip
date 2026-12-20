// CamClip v1. SPDX-License-Identifier: MIT
//
// The decisions the exact kernel takes from distances and intervals in long double before its
// stages (exact.cpp: clearMeetCount, clearAxisSign, clearOnPiece, clearDistanceSign,
// clearAngleOrder, insideByDistance, roundCoordinates), and xEndFromCentre, against the exact
// stage alone.
//
// Scenes: an arc or a line S of the size 2^-6 to 2^10, eps 2^-40 to 2^-10 of it, at the origin or
// up to 2^20 away, on a grid (quarter and half arcs with axis-parallel tangents among them) or
// random; vertices at the ends of S, next to them and beside S by up to a few eps; copies of S with
// the ends moved by units in the last place up to 2 eps, shortened, lengthened and with another
// bulge; discs, bisectors, lines and arcs through or next to the vertices. From each scene the
// points are the common points of its curves, the x-extremes, the feet and the stored ends.
//
//   D1  xRoundPoint = {xRound, xRound} of the exact stage, bit for bit.
//   D2  xCurvesMeet and xPieceMeets: the count and the points.
//   D3  xOnPiece, xComparePosition (with and without the direction), xPieceDirection.
//   D4  xDistanceCompare, xConditionSign, xAngleCompare.
//   D5  xInside of arcs, lines, parts and spokes in N(S, R), R from eps / 4 to 4 eps; both answers
//       are frequent.
//       Also for a short arc and a part on the far side of its circle, and D2 for bisectors that
//       large weights move by some eps (farSideAndWeights).
//       And one arc that bulges out of N(S, R) at every scale (bulgeAtEveryScale).
//   D6  xEndFromCentre against the order of the end and the centre's axis by the extremes.
//   D8  pathBoundsExact of one arc (exactbox.cpp, one exact sign for an extreme beside a double):
//       each side is the least double at or beyond every point of the arc, by the exact stage.
//   D7  the share of the calls that still reach the exact stage (a bound, so that a shortcut that
//       stops deciding is noticed), for the scenes at scale 1.
//   D9  with the x87 precision control at 53 bits every one of these calls is counted in
//       xKernelLowPrecision, also where its points are in the table; at 64 bits none is.
//
// Every fourth scene is scaled by a power of two: to the ends of the domain (2^-240 to 2^-200,
// 2^190 to 2^229) or beyond it (2^-540 to 2^-300, 2^300 to 2^500), where squares of a double
// overflow and underflow and the limits of the shortcuts hold them back.
//
// Arguments: seed, scenes.

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>

#include "arr/exact.h"
#include "arr/longdouble.h"
#include "check.h"
#include "core/fpenv.h"
#include "geom/arcmath.h"

using namespace camclip;
using namespace camclip::detail;
using namespace camclip::test;

namespace {

std::mt19937_64 rng;
double uni(double a, double b) { return std::uniform_real_distribution<double>(a, b)(rng); }
int    irand(int a, int b) { return std::uniform_int_distribution<int>(a, b)(rng); }
bool   coin(double p) { return uni(0.0, 1.0) < p; }

Point P2(double x, double y) { return Point{x, y}; }
double ulps(double x, int k)
{
    for (; k > 0; --k)
        x = std::nextafter(x, HUGE_VAL);
    for (; k < 0; ++k)
        x = std::nextafter(x, -HUGE_VAL);
    return x;
}

int  gScale = 0;         // the scenes are scaled by 2^gScale
bool gShares = true;     // whether the calls count for D7: at scale 1, only those of sceneChecks
double scaled(double x) { return std::ldexp(x, gScale); }

struct Count {
    const char* name;
    long long   calls = 0, wrong = 0, exact = 0, calls1 = 0;      // exact, calls1: for D7
    void add(bool reached)
    {
        ++calls;
        calls1 += gScale == 0 && gShares ? 1 : 0;
        exact += gScale == 0 && gShares && reached ? 1 : 0;
    }
};
Count gRound{"D1 rounding"}, gMeet{"D2 meets"}, gPiece{"D3 pieces"}, gSign{"D4 signs"}, gIn{"D5 inside"}, gEnd{"D6 ends"}, gBox{"D8 boxes"};
long long gInside[2] = {0, 0};

long long exactDecisions()
{
    long long n = 0;
    for (int i = 0; i < static_cast<int>(XFamily::Count); ++i)
        n += xKernelStats()[i].exact;
    return n;
}

// f with all stages, then with the exact stage alone; the same answer.
template <class F> auto both(Count& c, F f, const char* what)
{
    const long long e0 = exactDecisions();
    const auto r = f();
    c.add(exactDecisions() > e0);
    xKernelSetStage(XStage::Exact);
    const auto want = f();
    xKernelSetStage(XStage::All);
    xKernelUndecided();
    if (!(r == want)) {
        ++c.wrong;
        if (c.wrong <= 5)
            std::printf("WRONG %s: %s, scale 2^%d\n", c.name, what, gScale);
    }
    return want;
}

struct Bits {
    std::uint64_t x, y;
    bool operator==(const Bits& o) const { return x == o.x && y == o.y; }
};
Bits bitsOfPoint(Point p)
{
    Bits b;
    std::memcpy(&b.x, &p.x, 8);
    std::memcpy(&b.y, &p.y, 8);
    return b;
}

struct Meets {
    int n;
    std::vector<int> index;
    bool operator==(const Meets& o) const { return n == o.n && index == o.index; }
};

struct Scene {
    double eps, size;
    Point  o;
    XCurve S;
    std::vector<XCurve> curves;     // S first, then its near copies and the others
    std::vector<Point>  vertices;
};

Point move(const Scene& s, Point p)
{
    switch (irand(0, 4)) {
    case 0: return p;
    case 1: return P2(ulps(p.x, irand(-3, 3)), ulps(p.y, irand(-3, 3)));
    case 2: return P2(p.x + s.eps * uni(-0.5, 0.5), p.y + s.eps * uni(-0.5, 0.5));
    case 3: return P2(p.x + s.eps * uni(-2.0, 2.0), p.y + s.eps * uni(-2.0, 2.0));
    default: return P2(p.x + s.eps * 0.125 * irand(-12, 12), p.y + s.eps * 0.125 * irand(-12, 12));
    }
}

Scene sceneOf()
{
    Scene s;
    s.size = scaled(std::ldexp(1.0, irand(-6, 10)));
    s.eps = std::ldexp(s.size, -irand(10, 40));
    s.o = coin(0.4) ? P2(0.0, 0.0) : P2(std::ldexp(uni(-1, 1), irand(0, 20)), std::ldexp(uni(-1, 1), irand(0, 20)));
    const bool grid = coin(0.5);
    if (grid)
        s.o = P2(std::round(s.o.x), std::round(s.o.y));
    s.o = P2(scaled(s.o.x), scaled(s.o.y));
    const double g = s.size / 8.0;
    Point a, b;
    double bulge = 0.0;
    do {
        if (grid) {
            const int r = irand(1, 8);
            a = P2(s.o.x + g * irand(-8, 8), s.o.y + g * irand(-8, 8));
            const int q = irand(0, 3);
            const double sx = (q & 1) ? 1.0 : -1.0, sy = (q & 2) ? 1.0 : -1.0;
            if (coin(0.6)) {
                b = P2(a.x + sx * g * r, a.y + sy * g * r);        // a quarter arc between axis tangents
                bulge = (coin(0.5) ? 1.0 : -1.0) * (std::sqrt(2.0) - 1.0);
                if (coin(0.3))
                    bulge = ulps(bulge, irand(-2, 2));
            } else {
                b = coin(0.5) ? P2(a.x + sx * g * r, a.y) : P2(a.x, a.y + sy * g * r);
                bulge = coin(0.5) ? 1.0 : -1.0;                     // a half turn
            }
        } else {
            a = P2(s.o.x + s.size * uni(-1, 1), s.o.y + s.size * uni(-1, 1));
            b = P2(s.o.x + s.size * uni(-1, 1), s.o.y + s.size * uni(-1, 1));
            bulge = coin(0.3) ? std::ldexp(uni(-1, 1), -irand(0, 30)) : uni(-1.0, 1.0);
        }
        if (coin(0.2))
            bulge = 0.0;
    } while (a.x == b.x && a.y == b.y);
    s.S = XCurve::segment(a, b, bulge);
    s.curves.push_back(s.S);
    s.vertices = {a, b, move(s, a), move(s, b)};
    auto add = [&s](Point p, Point q, double h) {
        if (p.x != q.x || p.y != q.y)
            s.curves.push_back(XCurve::segment(p, q, std::max(-1.0, std::min(1.0, h))));
    };
    for (int i = 0; i < 2; ++i) {
        // Near copies, reversed, with the bulge moved by what moves the apex by some eps.
        const double c = std::hypot(b.x - a.x, b.y - a.y);
        const double h = bulge + (coin(0.5) ? 0.0 : s.eps * uni(-3.0, 3.0) / c);
        const Point p = move(s, a), q = move(s, b);
        if (coin(0.5))
            add(p, q, h);
        else
            add(q, p, -h);
    }
    // A line along the tangent at a, a chord, and an arc from b.
    const double t = 4.0 * std::atan(bulge) / 2.0, d = std::atan2(b.y - a.y, b.x - a.x) - t;
    const double L = s.size * std::ldexp(1.0, -irand(0, 6));
    if (coin(0.5))
        add(a, std::fabs(std::cos(d)) < 1e-9 ? P2(a.x, a.y + L) : (std::fabs(std::sin(d)) < 1e-9 ? P2(a.x + L, a.y) : P2(a.x + L * std::cos(d), a.y + L * std::sin(d))), 0.0);
    add(coin(0.5) ? b : move(s, b), P2(s.o.x + s.size * uni(-1, 1), s.o.y + s.size * uni(-1, 1)), coin(0.5) ? 0.0 : uni(-1, 1));
    return s;
}

// The pieces of a Segment curve: a line whole, a circle its two halves and the halves cut at the
// ends of the segment.
std::vector<XPiece> piecesOf(const XCurve& c)
{
    std::vector<XPiece> out;
    XPiece p;
    p.curve = c;
    if (c.bulge == 0.0) {
        p.s = XPoint::at(c.a);
        p.e = XPoint::at(c.b);
        out.push_back(p);
        return out;
    }
    for (int half = 1; half >= -1; half -= 2) {
        p.half = static_cast<std::int8_t>(half);
        p.s = XPoint::extreme(c, half);
        p.e = XPoint::extreme(c, -half);
        out.push_back(p);
        for (int end = 0; end < 2; ++end) {
            if (xEndFromCentre(c, end, 1) * half <= 0)
                continue;
            XPiece q = p;
            (coin(0.5) ? q.s : q.e) = XPoint::at(end == 0 ? c.a : c.b);
            out.push_back(q);
        }
    }
    return out;
}

// The sides of the box of the arc or line c in x, by the exact stage.
void boxChecks(const XCurve& c)
{
    Path p;
    p.closed = false;
    p.v.resize(2);
    p.v[0].p = c.a;
    p.v[0].bulge = c.bulge;
    p.v[1].p = c.b;
    const Box box = pathBoundsExact(p);
    xKernelSetStage(XStage::Exact);
    XPiece axis;
    axis.curve = XCurve::segment(P2(0.0, 0.0), P2(scaled(1.0), 0.0), 0.0);
    axis.s = XPoint::at(P2(0.0, 0.0));
    axis.e = XPoint::at(P2(scaled(1.0), 0.0));
    for (int side = -1; side <= 1; side += 2) {
        const double t = side > 0 ? box.xmax : box.xmin, in = std::nextafter(t, side > 0 ? -HUGE_VAL : HUGE_VAL);
        // Beyond or at every candidate, and the next double inward is not.
        std::vector<XPoint> far = {XPoint::at(c.a), XPoint::at(c.b)};
        if (c.bulge != 0.0) {
            const XPoint E = XPoint::extreme(c, side);
            if (xConditionSign(XCurve::segment(c.a, c.b, 0.0), E) * (c.bulge > 0.0 ? 1 : -1) <= 0)
                far.push_back(E);
        }
        bool holds = true, tight = false;
        for (const XPoint& X : far) {
            holds = holds && xComparePosition(axis, X, XPoint::at(P2(t, 0.0))) * side <= 0;
            tight = tight || xComparePosition(axis, X, XPoint::at(P2(in, 0.0))) * side > 0;
        }
        ++gBox.calls;
        gBox.wrong += holds && tight ? 0 : 1;
    }
    xKernelSetStage(XStage::All);
}

void sceneChecks()
{
    const Scene s = sceneOf();
    const XLen rho{11, -4};
    // The points: meets of every pair (D2), extremes, feet, ends.
    std::vector<XPoint> pts;
    std::vector<XCurve> conds;
    for (const Point v : s.vertices)
        conds.push_back(XCurve::disc(v, rho, s.eps));
    for (int i = 0; i < 2; ++i) {
        const Point v = s.vertices[static_cast<std::size_t>(irand(0, 3))], u = P2(v.x + s.eps * uni(-1.4, 1.4), v.y + s.eps * uni(-1.4, 1.4));
        if (v.x != u.x || v.y != u.y)
            conds.push_back(XCurve::bisector(v, irand(-1000, 1000), u, irand(-1000, 1000) * (std::int64_t(1) << irand(0, 35)), s.eps));
    }
    for (std::size_t i = 0; i < s.curves.size(); ++i) {
        for (std::size_t j = i + 1; j < s.curves.size() + conds.size(); ++j) {
            const XCurve& c = s.curves[i];
            const XCurve& d = j < s.curves.size() ? s.curves[j] : conds[j - s.curves.size()];
            XPoint m[2];
            const Meets r = both(gMeet, [&] {
                Meets q;
                q.n = xCurvesMeet(c, d, m);
                for (int k = 0; k < q.n; ++k)
                    q.index.push_back(m[k].index);
                return q;
            }, "xCurvesMeet");
            for (int k = 0; k < r.n; ++k)
                pts.push_back(m[k]);
        }
        if (s.curves[i].bulge != 0.0) {
            pts.push_back(XPoint::extreme(s.curves[i], 1));
            pts.push_back(XPoint::extreme(s.curves[i], -1));
            const Point v = s.vertices[static_cast<std::size_t>(irand(0, 3))];
            pts.push_back(XPoint::foot(s.curves[i], v, 1));
        }
        pts.push_back(XPoint::at(s.curves[i].a));
        pts.push_back(XPoint::at(s.curves[i].b));
    }
    for (const XPoint& X : pts) {
        xKernelSetStage(XStage::Exact);
        const Bits slow = bitsOfPoint(P2(xRound(X, 0, s.eps), xRound(X, 1, s.eps)));
        xKernelSetStage(XStage::All);
        const long long e0 = exactDecisions();
        const Bits fast = bitsOfPoint(xRoundPoint(X, s.eps));
        gRound.add(exactDecisions() > e0);
        if (!(fast == slow) && ++gRound.wrong <= 5)
            std::printf("WRONG %s: scale 2^%d, eps %a\n", gRound.name, gScale, s.eps);
    }
    // D4.
    for (int k = 0; k < 40; ++k) {
        const XPoint& X = pts[static_cast<std::size_t>(irand(0, static_cast<int>(pts.size()) - 1))];
        const XPoint& Y = pts[static_cast<std::size_t>(irand(0, static_cast<int>(pts.size()) - 1))];
        const XLen r{irand(1, 40), -irand(0, 5)};
        both(gSign, [&] { return xDistanceCompare(X, Y, r, s.eps); }, "xDistanceCompare");
        const XCurve& c = conds[static_cast<std::size_t>(irand(0, static_cast<int>(conds.size()) - 1))];
        both(gSign, [&] { return xConditionSign(c, X); }, "xConditionSign");
        const Point v = s.vertices[static_cast<std::size_t>(irand(0, 3))];
        xKernelSetStage(XStage::Exact);
        const bool apart = xDistanceCompare(X, XPoint::at(v), XLen{1, -30}, s.eps) > 0 && xDistanceCompare(Y, XPoint::at(v), XLen{1, -30}, s.eps) > 0;
        xKernelSetStage(XStage::All);
        if (apart)
            both(gSign, [&] { return xAngleCompare(v, X, Y); }, "xAngleCompare");
    }
    // D3 and the parts for D5.
    std::vector<XPrim> prims;
    for (std::size_t i = 0; i < s.curves.size(); ++i) {
        const XCurve& c = s.curves[i];
        boxChecks(c);
        // The sides in y: the curve with x and y exchanged.
        boxChecks(XCurve::segment(P2(c.a.y, c.a.x), P2(c.b.y, c.b.x), -c.bulge));
        if (c.bulge != 0.0)
            for (int end = 0; end < 2; ++end)
                for (int axis = 0; axis < 2; ++axis) {
                    const int d = both(gEnd, [&] { return xEndFromCentre(c, end, axis); }, "xEndFromCentre");
                    if (axis == 1) {
                        // On the closed upper half exactly where y >= cy.
                        XPiece up;
                        up.curve = c;
                        up.half = 1;
                        up.s = XPoint::extreme(c, 1);
                        up.e = XPoint::extreme(c, -1);
                        xKernelSetStage(XStage::Exact);
                        const bool on = xOnPiece(up, XPoint::at(end == 0 ? c.a : c.b));
                        xKernelSetStage(XStage::All);
                        ++gEnd.calls;
                        gEnd.wrong += on == (d >= 0) ? 0 : 1;
                    }
                }
        for (const XPiece& p : piecesOf(c)) {
            const int dir = both(gPiece, [&] { return xPieceDirection(p); }, "xPieceDirection");
            if (c.bulge != 0.0) {
                ++gPiece.calls;
                gPiece.wrong += dir == -p.half ? 0 : 1;      // cells.cpp pieceDirection
            }
            std::vector<XPoint> on;
            for (const XCurve& d : conds) {
                XPoint m[2];
                const Meets r = both(gMeet, [&] {
                    Meets q;
                    q.n = xPieceMeets(p, d, m);
                    for (int k = 0; k < q.n; ++k)
                        q.index.push_back(m[k].index);
                    return q;
                }, "xPieceMeets");
                for (int k = 0; k < r.n; ++k)
                    on.push_back(m[k]);
            }
            for (std::size_t j = 0; j < s.curves.size(); ++j) {
                XPoint m[2];
                const int n = j == i ? 0 : xCurvesMeet(c, s.curves[j], m);
                for (int k = 0; k < n; ++k)
                    if (both(gPiece, [&] { return xOnPiece(p, m[k]); }, "xOnPiece"))
                        on.push_back(m[k]);
            }
            on.push_back(p.s);
            on.push_back(p.e);
            for (int k = 0; k < 12; ++k) {
                const XPoint& A = on[static_cast<std::size_t>(irand(0, static_cast<int>(on.size()) - 1))];
                const XPoint& B = on[static_cast<std::size_t>(irand(0, static_cast<int>(on.size()) - 1))];
                const int o = both(gPiece, [&] { return xComparePosition(p, A, B); }, "xComparePosition");
                both(gPiece, [&] { return xComparePosition(p, A, B, dir); }, "xComparePosition with the direction");
                if (o != 0 && k < 4) {
                    XPiece part = p;
                    part.s = o < 0 ? A : B;
                    part.e = o < 0 ? B : A;
                    prims.push_back(XPrim::part(part));
                }
            }
        }
        prims.push_back(XPrim::arcOf(c));
    }
    for (int k = 0; k < 8; ++k)
        prims.push_back(XPrim::spoke(s.vertices[static_cast<std::size_t>(irand(0, 3))], pts[static_cast<std::size_t>(irand(0, static_cast<int>(pts.size()) - 1))]));
    // D5.
    for (const XPrim& q : prims) {
        const XCurve& T = s.curves[coin(0.7) ? 0 : static_cast<std::size_t>(irand(0, static_cast<int>(s.curves.size()) - 1))];
        const XLen R = coin(0.4) ? XLen{3, -1} : XLen{irand(1, 16), -2};
        const bool in = both(gIn, [&] { return xInside(q, T, R, s.eps); }, "xInside");
        ++gInside[in ? 1 : 0];
    }
}

// Two cases the scenes do not reach. An arc S of about eps on a circle of radius r, and a part of
// the same length on the far side of that circle: as near the circle as S, and in line with it
// through the centre, but 2 r away; also with both a few units of long double long. And bisectors
// of two vertices 2^-34 to 2^-26 eps apart, whose weights (up to 2^62 quanta) move the line by up
// to a few eps, against a disc and an arc.
void farSideAndWeights()
{
    const double r = scaled(std::ldexp(uni(0.5, 1.0), irand(-3, 6))), eps = std::ldexp(r, -irand(8, 30));
    const double t = uni(0.0, 6.283185307179586), w = eps * uni(0.05, 2.0) / r, w2 = eps * uni(0.05, 2.0) / r;
    const Point c = P2(uni(-4, 4) * r, uni(-4, 4) * r);
    auto on = [c, r](double a) { return P2(c.x + r * std::cos(a), c.y + r * std::sin(a)); };
    const XCurve S = XCurve::segment(on(t), on(t + w), std::tan(w / 4.0));
    const double u = t + 3.141592653589793 + eps / r * uni(-1.0, 1.0);
    const XCurve T = XCurve::segment(on(u), on(u + w2), std::tan(w2 / 4.0));
    const XLen R{irand(2, 12), -2};
    if ((S.a.x != S.b.x || S.a.y != S.b.y) && (T.a.x != T.b.x || T.a.y != T.b.y)) {
        both(gIn, [&] { return xInside(XPrim::arcOf(T), S, R, eps); }, "xInside on the far side");
        both(gIn, [&] { return xInside(XPrim::arcOf(XCurve::segment(T.a, T.b, 0.0)), S, R, eps); }, "xInside on the far side");
    }
    // The same with both so short that the rays to the ends of S are one within the error.
    {
        const double h = std::ldexp(1.0, -irand(57, 62));
        const XCurve tiny = XCurve::segment(P2(0.0, 0.0), P2(r * h, 0.0), h / 4.0);      // centre (0, r)
        const XCurve far = XCurve::segment(P2(0.0, 2.0 * r), P2(r * h * uni(-1.0, 1.0), 2.0 * r), 0.0);
        both(gIn, [&] { return xInside(XPrim::arcOf(far), tiny, R, eps); }, "xInside on the far side, tiny");
    }
    const Point v = P2(0.0, 0.0);
    const double d = std::ldexp(eps, -irand(26, 34));
    const Point q = P2(d * uni(-1, 1), d * uni(-1, 1));
    if (q.x == 0.0 && q.y == 0.0)
        return;
    const std::int64_t j = std::int64_t(1) << irand(56, 61);
    const XCurve B = XCurve::bisector(v, coin(0.5) ? j : -j, q, coin(0.5) ? 0 : irand(-1000, 1000), eps);
    const XCurve D = XCurve::disc(P2(eps * uni(-1, 1), eps * uni(-1, 1)), XLen{11, -4}, eps);
    const XCurve A = XCurve::segment(P2(eps * uni(-2, 2), eps * uni(-2, 2)), P2(eps * uni(-2, 2), eps * uni(-2, 2)), uni(-1, 1));
    for (const XCurve& K : {D, A})
        both(gMeet, [&] {
            XPoint m[2];
            return xCurvesMeet(K, B, m);
        }, "xCurvesMeet with a weighted bisector");
}

// Where the squares and products of the sizes are near the smallest doubles: rays at v that differ
// by a few units of their products, two points at about the distance R, and a disc that nearly
// touches a line or a disc. The vertices and the ends are doubles, the other points meets.
void smallProducts()
{
    const double u = std::ldexp(1.0, -irand(500, 530)), eps = u * 0x1p-4;
    auto at = [u](double a, double b) { return P2(u * a, u * b); };
    const double x = uni(-1, 1), y = uni(-1, 1), f = uni(0.5, 2.0), off = std::ldexp(uni(-1, 1), -irand(10, 45));
    const Point p = at(x, y), q = at(x * f - y * off, y * f + x * off), v = P2(0.0, 0.0);
    // The point given as the meet of the axis-parallel lines through it.
    auto meetAt = [u](Point m) {
        return XPoint::meet(XCurve::segment(P2(m.x, m.y - u), P2(m.x, m.y + u), 0.0), XCurve::segment(P2(m.x - u, m.y), P2(m.x + u, m.y), 0.0), 0);
    };
    both(gSign, [&] { return xAngleCompare(v, meetAt(p), meetAt(q)); }, "xAngleCompare, small products");
    const double t = uni(0.0, 6.283185307179586), R = 1.5 * eps * (1.0 + off);
    const Point w = P2(p.x + R * std::cos(t), p.y + R * std::sin(t));
    both(gSign, [&] { return xDistanceCompare(meetAt(p), meetAt(w), XLen{3, -1}, eps); }, "xDistanceCompare, small products");
    both(gSign, [&] { return xDistanceCompare(XPoint::at(p), XPoint::at(w), XLen{3, -1}, eps); }, "xDistanceCompare, small products");
    const XCurve D = XCurve::disc(p, XLen{3, -1}, eps);
    const Point d = P2(-std::sin(t) * u, std::cos(t) * u);
    const XCurve line = XCurve::segment(P2(w.x - d.x, w.y - d.y), P2(w.x + d.x, w.y + d.y), 0.0);
    const XCurve E = XCurve::disc(P2(p.x + 2.0 * (w.x - p.x), p.y + 2.0 * (w.y - p.y)), XLen{3, -1}, eps);
    for (const XCurve& K : {line, E})
        both(gMeet, [&] {
            XPoint m[2];
            return xCurvesMeet(K, D, m);
        }, "xCurvesMeet, small products");
}

// An arc whose middle is 1.0423 R from T and whose ends are 0.30 R and 0.38 R from it, at every scale
// down to 2^-560: outside, also where the product of three lengths is below the smallest double.
void bulgeAtEveryScale()
{
    int wrong = 0;
    for (int k = 200; k >= -560; --k) {
        auto at = [k](double x, double y) { return P2(std::ldexp(x, k), std::ldexp(y, k)); };
        const XCurve T = XCurve::segment(at(-0x1.fa8p-1, -0x1.8d8p-1), at(-0x1.014p+0, -0x1.858p-1), -0x1.a827999fcef34p-2);
        const XCurve Q = XCurve::segment(at(-0x1.fa7ffffffff95p-1, -0x1.8d7ffffffff9p-1), at(-0x1.013ffffffffap+0, -0x1.858000000002p-1),
                                         -0x1.a827999fbed2dp-2);
        wrong += xInside(XPrim::arcOf(Q), T, XLen{2, 0}, std::ldexp(1.0, k - 45)) ? 1 : 0;
    }
    CHECK(wrong == 0);
}

#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__)) && __LDBL_MANT_DIG__ == 64
// D9. Each call is made once at 64 bits, so that its points are in the table, then at 53 bits.
void lowPrecisionIsCounted()
{
    const XCurve S = XCurve::segment(P2(0.0, 0.0), P2(3.0, 1.0), 0.4), L = XCurve::segment(P2(1.0, -3.0), P2(1.5, 4.0), 0.0);
    const double eps = 0x1p-20;
    const XLen rho{11, -4};
    const XCurve D = XCurve::disc(P2(0.0, 0.0), rho, eps);
    XPiece low;
    low.curve = S;
    low.half = -1;
    low.s = XPoint::extreme(S, -1);
    low.e = XPoint::extreme(S, 1);
    XPoint m[2], out[2];
    CHECK(xCurvesMeet(S, L, m) == 2);
    const XPoint X = m[0], Y = m[1];
    int missed = 0, spurious = 0, calls = 0;
    auto counted = [&](const char* what, auto f) {
        const long long n0 = xKernelLowPrecision();
        f();
        const long long n1 = xKernelLowPrecision();
        unsigned short cw = 0;
        __asm__ __volatile__("fnstcw %0" : "=m"(cw));
        const unsigned short reduced = static_cast<unsigned short>((cw & ~0x0300u) | 0x0200u);
        __asm__ __volatile__("fldcw %0" : : "m"(reduced));
        f();
        __asm__ __volatile__("fldcw %0" : : "m"(cw));
        ++calls;
        spurious += n1 != n0 ? 1 : 0;
        if (xKernelLowPrecision() == n1) {
            ++missed;
            std::printf("not counted: %s\n", what);
        }
    };
    counted("xRound", [&] { (void)xRound(X, 0, eps); });
    counted("xRoundPoint", [&] { (void)xRoundPoint(X, eps); });
    counted("xCurvesMeet", [&] { (void)xCurvesMeet(S, L, out); });
    counted("xPieceMeets", [&] { (void)xPieceMeets(low, L, out); });
    counted("xOnPiece", [&] { (void)xOnPiece(low, X); });
    counted("xPieceDirection", [&] { (void)xPieceDirection(low); });
    counted("xComparePosition", [&] { (void)xComparePosition(low, X, low.s); });
    counted("xDistanceCompare", [&] { (void)xDistanceCompare(X, Y, rho, eps); });
    counted("xDistanceCompare of doubles", [&] { (void)xDistanceCompare(XPoint::at(S.a), XPoint::at(S.b), rho, eps); });
    counted("xConditionSign", [&] { (void)xConditionSign(D, X); });
    counted("xAngleCompare", [&] { (void)xAngleCompare(P2(0.5, 0.25), X, Y); });
    counted("xInside", [&] { (void)xInside(XPrim::arcOf(S), S, rho, eps); });
    GUARANTEE("D9 calls at 53 bits that are not counted", static_cast<double>(missed), 0.0);
    GUARANTEE("D9 calls at 64 bits that are counted", static_cast<double>(spurious), 0.0);
    CHECK(calls == 12);
}
#else
void lowPrecisionIsCounted() {}      // no x87 unit, or long double is not its format
#endif

} // namespace

int main(int argc, char** argv)
{
    const ExtendedPrecision precision;
    const unsigned long long seed = argc > 1 ? std::strtoull(argv[1], nullptr, 10) : 7;
    const int scenes = argc > 2 ? std::atoi(argv[2]) : 4000;
    rng.seed(seed);
    const long long err0 = xKernelErrors();
    lowPrecisionIsCounted();
    bulgeAtEveryScale();
    for (int i = 0; i < scenes; ++i) {
        gScale = 0;
        if (i % 4 == 3) {
            const int band = irand(0, 3);
            gScale = band == 0 ? irand(-240, -200) : band == 1 ? irand(190, 229) : band == 2 ? irand(-540, -300) : irand(300, 500);
        }
        gShares = true;
        sceneChecks();
        gShares = false;
        for (int k = 0; k < 10; ++k)
            farSideAndWeights();
        for (int k = 0; k < 10; ++k)
            smallProducts();
    }
    for (const Count* c : {&gRound, &gMeet, &gPiece, &gSign, &gIn, &gEnd, &gBox}) {
        std::printf("%s: %lld calls, %lld wrong, %.3f %% reach the exact stage\n", c->name, c->calls, c->wrong,
                    100.0 * static_cast<double>(c->exact) / static_cast<double>(c->calls1 > 0 ? c->calls1 : 1));
        GUARANTEE((std::string(c->name) + ": answers that differ from the exact stage").c_str(), static_cast<double>(c->wrong), 0.0);
    }
    // D7, where long double has more digits than a double (else more calls are too close to tell).
    const struct {
        const Count* c;
        double most;
    } shares[] = {{&gRound, 0.25}, {&gMeet, 0.02}, {&gPiece, 0.08}, {&gSign, 0.15}, {&gIn, 0.25}, {&gEnd, 0.05}};
    for (const auto& b : shares) {
        const double share = static_cast<double>(b.c->exact) / static_cast<double>(b.c->calls1);
        GUARANTEE((std::string("D7 ") + b.c->name + ": share of the calls that reach the exact stage").c_str(), share,
                  kLdDigits >= 57 ? b.most : 1.0);
    }
    std::printf("inside %lld, not inside %lld\n", gInside[1], gInside[0]);
    CHECK(gInside[0] > scenes && gInside[1] > scenes);
    CHECK(xKernelErrors() == err0);
    return finish();
}
