// CamClip v1. SPDX-License-Identifier: MIT
//
// The cases of the noding gates: the catalogue with
// the pair rows, the pencils and the slot family, and the random sets F0 to F9 (P6). Shared by
// t_noding and t_construct (gate G2), so that both
// gates run on one corpus.
#pragma once

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

#include "arr/noding.h"
#include "camclip/options.h"
#include "core/pathops.h"
#include "gen.h"
#include "geom/arcmath.h"
#include "oracle.h"

namespace corpus {

using namespace camclip;
using namespace camclip::test;
using camclip::detail::NodingPath;

inline Point pt(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

struct Case {
    std::string name;
    Paths ch0, ch1;          // closed loops (or open paths, see open0/open1), Boundary role
    Paths open0, open1;      // open paths, role Open, in channel 0 or 1
    double eps = 0.0;        // NodingOptions::eps of the case (0: automatic)
};

inline std::vector<NodingPath> inputsOf(const Case& c)
{
    std::vector<NodingPath> in;
    auto add = [&](const Paths& ps, std::uint8_t ch, detail::Role role) {
        for (const Path& p : ps) {
            NodingPath n;
            n.path = &p;
            n.channel = ch;
            n.role = role;
            in.push_back(n);
        }
    };
    add(c.ch0, 0, detail::Boundary);
    add(c.ch1, 1, detail::Boundary);
    add(c.open0, 0, detail::Open);
    add(c.open1, 1, detail::Open);
    return in;
}

inline Case transformedCase(const Case& c, int orient, int scaleExp)
{
    Case t;
    t.name = c.name;
    auto tr = [&](const Paths& ps) { return scalePow2(orient8(ps, orient), scaleExp); };
    t.ch0 = tr(c.ch0);
    t.ch1 = tr(c.ch1);
    t.open0 = tr(c.open0);
    t.open1 = tr(c.open1);
    t.eps = std::ldexp(c.eps, scaleExp);
    return t;
}

inline bool caseInDomain(const Case& c)
{
    return inDomain(c.ch0) && inDomain(c.ch1) && inDomain(c.open0) && inDomain(c.open1);
}

inline Path gridLoop(Rng& rng, int n, double unit, Point origin)
{
    static const double bulges[] = {0.0, 0.0, 0.0, 0.41421356237309503, -0.41421356237309503, 1.0, -1.0, 0.2};
    Path p;
    p.closed = true;
    for (int i = 0; i < n; ++i) {
        camclip::Vertex v;
        v.p.x = origin.x + unit * rng.range(0, 4);
        v.p.y = origin.y + unit * rng.range(0, 4);
        v.bulge = rng.coin(0.35) ? bulges[rng.range(0, 7)] : 0.0;
        v.tag.path = 0;
        v.tag.seg = i;
        p.v.push_back(v);
    }
    return p;
}

inline Path withTags(Path p, int pathId)
{
    for (std::size_t i = 0; i < p.v.size(); ++i) {
        p.v[i].tag.path = pathId;
        p.v[i].tag.seg = static_cast<std::int32_t>(i);
    }
    return p;
}

inline Path shiftedBy(const Path& p, double dx, double dy)
{
    Path q = p;
    for (camclip::Vertex& v : q.v) {
        v.p.x += dx;
        v.p.y += dy;
    }
    return q;
}

// The lines of a pencil (open paths a_i b_i, in order of angle) as one closed polygon
// a_0 b_0 b_1 a_1 a_2 b_2 ...: the lines are run in turn in both directions and joined by short
// chords between neighbouring ends on the rim, so every long edge is a line of the pencil (and
// the closing edge, which passes the centre too).
inline Path closedPencil(const Paths& lines)
{
    std::vector<Point> pts;
    for (std::size_t i = 0; i < lines.size(); ++i) {
        const Point a = lines[i].v.front().p, b = lines[i].v.back().p;
        if (i % 2 == 0) {
            pts.push_back(a);
            pts.push_back(b);
        } else {
            pts.push_back(b);
            pts.push_back(a);
        }
    }
    return genPolygon(pts);
}

// A loop through points on the segments of `base`, each moved off it by off * eps.
inline Path loopOnEdges(Rng& rng, const Path& base, double eps, int n)
{
    static const double offs[] = {0.0, 0.0, 0.3, -0.3, 0.7, -0.7, 1.2, -1.2, 0.5, -0.5};
    Path p;
    p.closed = true;
    const std::size_t segs = refSegmentCount(base);
    for (int i = 0; i < n; ++i) {
        const std::size_t s = static_cast<std::size_t>(rng.range(0, static_cast<int>(segs) - 1));
        const double t = rng.coin(0.2) ? 0.0 : rng.uniform();
        const Point q = refPointOn(base, s, t);
        const Point q2 = refPointOn(base, s, std::min(1.0, t + 1e-6));
        double nx = -(q2.y - q.y), ny = q2.x - q.x;
        const double len = std::sqrt(nx * nx + ny * ny);
        if (len > 0) {
            nx /= len;
            ny /= len;
        }
        const double off = offs[rng.range(0, 9)] * eps;
        camclip::Vertex v;
        v.p.x = q.x + off * nx;
        v.p.y = q.y + off * ny;
        v.bulge = rng.coin(0.2) ? rng.uniform(-0.5, 0.5) : 0.0;
        p.v.push_back(v);
    }
    return p;
}

inline Case randomCase(std::uint64_t seed, long index)
{
    Rng rng = Rng(seed).fork(static_cast<std::uint64_t>(index));
    Case c;
    const int family = static_cast<int>(index % 10);
    char name[32];
    std::snprintf(name, sizeof name, "random F%d", family);
    c.name = name;
    Box box;
    box.xmin = -10;
    box.ymin = -10;
    box.xmax = 10;
    box.ymax = 10;
    const double eps = tolerance(box);
    Box unit;
    unit.xmin = -1;
    unit.ymin = -1;
    unit.xmax = 1;
    unit.ymax = 1;
    switch (family) {
    case 8: {
        // Many shifted copies: a loop and 2 to 5 copies of it, each moved
        // by (i eps / 8, j eps / 8), i and j in -8 .. 8, maybe reversed, maybe starting at
        // another vertex, in either channel. Near-coincident copies of an arc put the extremes
        // of one copy on the end models of another's edges (defects 1 and 2).
        const double e1 = tolerance(unit);
        const Path a = rng.coin() ? randomCrossingLoop(rng, rng.range(3, 6), unit, 0.5)
                                  : randomStarLoop(rng, rng.range(3, 7), pt(0, 0), 0.3, 0.9, 0.6);
        c.ch0.push_back(withTags(a, 0));
        const int n = rng.range(2, 5);
        for (int i = 0; i < n; ++i) {
            Path b = shifted(a, rng.range(-8, 8) * e1 / 8, rng.range(-8, 8) * e1 / 8);
            if (rng.coin())
                b = reversedCopy(b);
            if (rng.coin())
                b = rotatedStart(b, static_cast<std::size_t>(rng.range(0, static_cast<int>(b.v.size()) - 1)));
            (rng.coin() ? c.ch0 : c.ch1).push_back(withTags(b, 1 + i));
        }
        return c;
    }
    case 9: {
        // A big caller eps: NodingOptions::eps of 0.002 to 0.07 on random
        // crossing loops in [-1, 1]^2, so that arcs of a few eps and edges of one or two eps
        // are common.
        static const double callerEps[] = {0.002, 0.01, 0.03, 0.07};
        c.eps = callerEps[rng.range(0, 3)];
        c.ch0.push_back(withTags(randomCrossingLoop(rng, rng.range(3, 12), unit, 0.5, 1.0), 0));
        c.ch1.push_back(withTags(randomCrossingLoop(rng, rng.range(3, 12), unit, 0.5, 1.0), 1));
        if (rng.coin())
            c.ch0.push_back(withTags(randomCrossingLoop(rng, rng.range(3, 8), unit, 0.5, 1.0), 2));
        return c;
    }
    default:
        break;
    }
    switch (family) {
    case 0: {
        c.ch0.push_back(withTags(randomCrossingLoop(rng, rng.range(3, 7), box, 0.4), 0));
        c.ch1.push_back(withTags(randomCrossingLoop(rng, rng.range(3, 7), box, 0.4), 1));
        break;
    }
    case 1: {
        const Paths h = randomLoopWithHoles(rng, rng.range(4, 9), pt(0, 0), 4, 9, 0.4, 2);
        for (std::size_t i = 0; i < h.size(); ++i)
            c.ch0.push_back(withTags(h[i], static_cast<int>(i)));
        c.ch1.push_back(withTags(randomStarLoop(rng, rng.range(3, 8), pt(rng.uniform(-4, 4), rng.uniform(-4, 4)), 2, 7, 0.4), 9));
        break;
    }
    case 2: {
        // A loop and a copy of it moved by a fraction of eps, maybe reversed, maybe in the
        // same channel.
        static const double shifts[] = {0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0};
        const Path a = rng.coin() ? randomCrossingLoop(rng, rng.range(3, 6), box, 0.4)
                                  : randomStarLoop(rng, rng.range(3, 7), pt(0, 0), 3, 9, 0.5);
        const double ang = rng.uniform(0, 6.283185307179586);
        const double s = shifts[rng.range(0, 7)] * eps;
        Path b = shiftedBy(a, s * std::cos(ang), s * std::sin(ang));
        if (rng.coin())
            b = reversedCopy(b);
        c.ch0.push_back(withTags(a, 0));
        if (rng.coin())
            c.ch1.push_back(withTags(b, 1));
        else
            c.ch0.push_back(withTags(b, 1));
        break;
    }
    case 3: {
        // Loops on a 4 x 4 grid: shared edges, vertices on edges, collinear overlaps,
        // coincident and concentric arcs.
        const double unit = rng.coin() ? 1.0 : 0.37;
        const int loops = rng.range(2, 3);
        for (int i = 0; i < loops; ++i) {
            Path p = withTags(gridLoop(rng, rng.range(3, 6), unit, pt(0, 0)), i);
            if (rng.coin())
                c.ch0.push_back(p);
            else
                c.ch1.push_back(p);
        }
        break;
    }
    case 4: {
        const Path a = randomStarLoop(rng, rng.range(3, 7), pt(0, 0), 3, 9, 0.5);
        c.ch0.push_back(withTags(a, 0));
        c.ch1.push_back(withTags(loopOnEdges(rng, a, eps, rng.range(3, 6)), 1));
        break;
    }
    case 5: {
        c.ch0.push_back(withTags(randomStarLoop(rng, rng.range(3, 8), pt(0, 0), 3, 9, 0.4), 0));
        const int n = rng.range(1, 3);
        for (int i = 0; i < n; ++i)
            c.open1.push_back(withTags(randomOpenPath(rng, rng.range(2, 5), box, 0.4), 1 + i));
        break;
    }
    case 6: {
        // Scale and place: 10^-3 to 10^4, away from the origin.
        const double s = std::pow(10.0, rng.uniform(-3, 4));
        const double ox = rng.uniform(-1e3, 1e3) * s, oy = rng.uniform(-1e3, 1e3) * s;
        Box b2;
        b2.xmin = ox - 10 * s;
        b2.ymin = oy - 10 * s;
        b2.xmax = ox + 10 * s;
        b2.ymax = oy + 10 * s;
        c.ch0.push_back(withTags(randomCrossingLoop(rng, rng.range(3, 7), b2, 0.4), 0));
        c.ch1.push_back(withTags(randomCrossingLoop(rng, rng.range(3, 7), b2, 0.4), 1));
        break;
    }
    default: {
        // Circles: tangent from outside and inside, concentric, through one point.
        const int n = rng.range(2, 4);
        Point centre = pt(rng.uniform(-2, 2), rng.uniform(-2, 2));
        double r = rng.uniform(0.5, 4);
        for (int i = 0; i < n; ++i) {
            Path p = withTags(genCircle(centre, r), i);
            if (rng.coin(0.3))
                p = reversedCopy(p);
            (rng.coin() ? c.ch0 : c.ch1).push_back(p);
            const int how = rng.range(0, 3);
            const double r2 = rng.uniform(0.3, 4);
            if (how == 0) {
                centre = pt(centre.x + r + r2, centre.y);              // outside, touching
            } else if (how == 1 && r2 < r) {
                centre = pt(centre.x + (r - r2), centre.y);            // inside, touching
            } else if (how == 2) {
                // concentric
            } else {
                centre = pt(centre.x + rng.uniform(-3, 3), centre.y + rng.uniform(-3, 3));
            }
            r = r2;
        }
        break;
    }
    }
    return c;
}

inline Paths single(const Path& p)
{
    return Paths{p};
}

inline std::vector<Case> catalogue(bool large)
{
    std::vector<Case> out;
    auto add = [&](const char* name, Paths a, Paths b = Paths(), Paths o0 = Paths(), Paths o1 = Paths()) {
        Case c;
        c.name = name;
        for (std::size_t i = 0; i < a.size(); ++i)
            c.ch0.push_back(withTags(a[i], static_cast<int>(i)));
        for (std::size_t i = 0; i < b.size(); ++i)
            c.ch1.push_back(withTags(b[i], 100 + static_cast<int>(i)));
        for (std::size_t i = 0; i < o0.size(); ++i)
            c.open0.push_back(withTags(o0[i], 200 + static_cast<int>(i)));
        for (std::size_t i = 0; i < o1.size(); ++i)
            c.open1.push_back(withTags(o1[i], 300 + static_cast<int>(i)));
        out.push_back(c);
    };
    Box b8;
    b8.xmin = -8;
    b8.ymin = -8;
    b8.xmax = 8;
    b8.ymax = 8;
    const double eps8 = tolerance(b8);

    // The pair rows.
    add("line tangent to circle", single(genCircle(pt(0, 0), 3)), Paths(), Paths(),
        single(genOpen({pt(-5, 3), pt(5, 3)})));
    add("kissing circles", genKissingCircles(pt(0, 0), 2, 3));
    add("tangent circles inside", genTangentCircles(4, pt(0, 0), 1, 2));
    add("tangent circles ratio 1e6", genTangentCircles(7, pt(-4, 0), 1e-6 * 8, 10));
    add("three kissing circles", genThreeKissingCircles(1, 2, 1.5));
    add("coincident circles", single(genCircle(pt(0, 0), 3)), single(genCircle(pt(0, 0), 3)));
    add("coincident circles reversed", Paths{genCircle(pt(0, 0), 3), reversedCopy(genCircle(pt(0, 0), 3))});
    add("nearly the same circle", single(genCircle(pt(0, 0), 3)),
        single(genCircle(pt(0.4 * eps8, 0.2 * eps8), 3 + 0.3 * eps8)));
    {
        // The verifier's hard cases. eps3 is the eps of the circles' own box.
        Box b3;
        b3.xmin = -3;
        b3.ymin = -3;
        b3.xmax = 3;
        b3.ymax = 3;
        const double eps3 = tolerance(b3);
        // The copy 3 eps / 4 to the left: both merged lower halves end at the copy's vertices;
        // on the first circle's curve the merged edge ran through that circle's own leftmost
        // vertex (N5.23).
        add("circle and its copy 3 eps/4 left", single(genCircle(pt(0, 0), 3)),
            single(genCircle(pt(-0.75 * eps3, 0), 3)));
        // The copy eps to the left: the merged lower halves end at one vertex of each circle
        // (N5.22).
        add("circle and its copy eps left", single(genCircle(pt(0, 0), 3)),
            single(genCircle(pt(-eps3, 0), 3)));
        // Concentric, 3 eps / 4 larger: the merged edge ends at one vertex of each circle, so
        // no owner's curve runs through both ends (N5.22).
        add("circle and its concentric copy 3 eps/4 larger", single(genCircle(pt(0, 0), 3)),
            single(genCircle(pt(0, 0), 3 + 0.75 * eps3)));
        // An open path across a square, in the square's channel and in the other one: its
        // edges carry no winding delta (N5.9, N5.10).
        add("open path across a square", single(genRect(0, 0, 4, 4)), Paths(),
            single(genOpen({pt(-1, 1), pt(5, 2)})));
        add("open path across a square, other channel", single(genRect(0, 0, 4, 4)), Paths(), Paths(),
            single(genOpen({pt(-1, 1), pt(5, 2)})));
    }
    add("overlapping half circles", single(genCircle(pt(0, 0), 3)),
        single(rotatedStart(genCircle(pt(0, 0), 3), 1)));
    add("touching squares, edge", genTouchingSquares(2, 0));
    add("touching squares, part", genTouchingSquares(2, 1));
    add("touching squares, vertex", genTouchingSquares(2, 2));
    add("touching squares, two channels", single(genTouchingSquares(2, 0.5)[0]),
        single(genTouchingSquares(2, 0.5)[1]));
    add("identical squares", single(genRect(0, 0, 3, 2)), single(genRect(0, 0, 3, 2)));
    add("square and its reverse", Paths{genRect(0, 0, 3, 2), reversedCopy(genRect(0, 0, 3, 2))});
    add("square split differently", single(genRect(0, 0, 4, 4)),
        single(genPolygon({pt(0, 0), pt(1, 0), pt(4, 0), pt(4, 3), pt(4, 4), pt(2, 4), pt(0, 4)})));
    add("D shape", single(genDShape(pt(0, 0), 3, 1)));
    add("D shape and circle", single(genDShape(pt(0, 0), 3, 1)), single(genCircle(pt(0, 0), 3)));
    add("lens", single(genLens(pt(0, 0), 3, 2)));
    add("thin lens", single(genLens(pt(0, 0), 3, 1e-7)));
    add("circle", single(genCircle(pt(0, 0), 3)));
    add("plate with touching hole", genPlateWithTouchingHole(5, 2));
    add("concentric circles", genConcentricCircles(5, pt(0, 0), 1, 0.7));
    add("concentric circles eps apart", genConcentricCircles(4, pt(0, 0), 3, 0.75 * eps8));
    add("slot", single(genSlot(pt(0, 0), 6, 2)));
    add("slot and its copy eps/4 up", single(genSlot(pt(0, 0), 6, 2)),
        single(shiftedBy(genSlot(pt(0, 0), 6, 2), 0, 0.25 * eps8)));
    add("rounded rectangle", single(genRoundedRect(pt(0, 0), 4, 2, 1)));
    add("rounded rectangle and rectangle", single(genRoundedRect(pt(0, 0), 4, 2, 1)),
        single(genRect(-4, -2, 4, 2)));
    add("stadium", single(genRoundedRect(pt(0, 0), 4, 2, 2)));
    add("shallow crossing", Paths(), Paths(),
        Paths{genOpen({pt(-7, 0), pt(7, 1e-9)}), genOpen({pt(-7, 1e-9), pt(7, 0)})});
    add("vertical lines", Paths{genRect(-1, -3, 1, 3), genRect(1, -1, 2, 1)});
    {
        // The verifier's long chord edge (N5.25): an arc of radius 3 that starts
        // 0.4 eps past its leftmost point, and a rectangle whose left side is eps / 2 left of
        // that point. The side is a chord edge 2^31 eps long, which passes 2.4e-7 eps from a
        // vertex just outside its x range.
        const double r = 3.0, d = 0.4 * eps8;
        const double t0 = 3.141592653589793 - d / r, t1 = t0 + 1.5;
        Path q;
        q.closed = true;
        camclip::Vertex v;
        v.p = pt(r * std::cos(t0), r * std::sin(t0));
        v.bulge = std::tan((t1 - t0) / 4);
        q.v.push_back(v);
        v.p = pt(r * std::cos(t1), r * std::sin(t1));
        v.bulge = 0;
        q.v.push_back(v);
        add("long chord edge by an arc's leftmost point", single(orient8(q, 4)),
            single(genRect(-r - 0.5 * eps8, -4, -r + 1, 4)));
    }
    add("tiny segments", single(genPolygon({pt(0, 0), pt(3 * eps8, 0), pt(6 * eps8, eps8), pt(4, 0.5),
                                            pt(4, 4), pt(0, 4)})));
    add("repeated points", single(genPolygon({pt(0, 0), pt(0, 0), pt(4, 0), pt(4, 0.1 * eps8), pt(4, 4),
                                              pt(0, 4), pt(0, 0)})));
    add("vertex on edge eps/2 off", single(genRect(0, 0, 4, 4)),
        single(genPolygon({pt(2, -0.5 * eps8), pt(6, -2), pt(6, 2)})));
    add("vertex on edge eps off", single(genRect(0, 0, 4, 4)),
        single(genPolygon({pt(2, -eps8), pt(6, -2), pt(6, 2)})));
    add("vertex on edge 1.01 eps off", single(genRect(0, 0, 4, 4)),
        single(genPolygon({pt(2, -1.01 * eps8), pt(6, -2), pt(6, 2)})));
    add("corner on corner eps/3 off", single(genRect(0, 0, 4, 4)),
        single(genRect(4 + eps8 / 3, 4 - eps8 / 3, 7, 7)));
    add("kinked fillet, tangent", single(genKinkedFillet(6, 2, 1, 0)));
    add("kinked fillet, 1e-9", single(genKinkedFillet(6, 2, 1, 1e-9)));
    add("kinked fillet, 1e-5", single(genKinkedFillet(6, 2, 1, 1e-5)));
    {
        // The kink family of P15: the kink swept over the band eps / (16 d) to
        // 16 sqrt(2 eps / d) for d = 1, eps that of the case's own box, both ends of the band
        // included and every factor of 4 between them, both signs at the ends.
        const Path tangent = genKinkedFillet(6, 2, 1, 0);
        Box kb;
        for (const camclip::Vertex& v : tangent.v) {
            if (kb.empty()) {
                kb.xmin = kb.xmax = v.p.x;
                kb.ymin = kb.ymax = v.p.y;
            } else {
                kb.xmin = std::min(kb.xmin, v.p.x);
                kb.xmax = std::max(kb.xmax, v.p.x);
                kb.ymin = std::min(kb.ymin, v.p.y);
                kb.ymax = std::max(kb.ymax, v.p.y);
            }
        }
        const double ek = tolerance(kb);
        const double lo = ek / 16, hi = 16 * std::sqrt(2 * ek);
        std::vector<double> kinks;
        for (double k = lo; k < hi; k *= 4)
            kinks.push_back(k);
        kinks.push_back(hi);
        kinks.push_back(-lo);
        kinks.push_back(-hi);
        for (const double k : kinks) {
            char name[96];
            std::snprintf(name, sizeof name, "kink family of P15, kink %.3g", k);
            add(name, single(genKinkedFillet(6, 2, 1, k)));
        }
    }
    add("plate with square hole", genPlateWithSquareHole(5, 2));
    add("issue 873", single(genIssue873Like()));
    add("sliver 1e-4 x 10", single(genRect(-5, 0, 5, 1e-4)));
    add("450-gon", single(genRegularPolygon(450, pt(0, 0), 7)));
    add("flat arc 1e4 / 1e-3 and its chord", Paths(), Paths(),
        Paths{genFlatArc(1e4, 1e-3), genOpen({pt(0, 0), pt(2 * std::sqrt(2 * 1e4 * 1e-3), 0)})});
    {
        // Radii at Rmax / 2, Rmax and 2 Rmax: the arc of radius R through two points 8 apart,
        // and a line crossing it. Rmax is that of the case's own eps (its box is [-4, 4] x
        // [-1, 1] in every orientation), and the arc "at Rmax" has the largest bulge whose
        // radius, as the library computes it, does not exceed Rmax: kept, not chorded.
        Box ab;
        ab.xmin = -4;
        ab.ymin = -1;
        ab.xmax = 4;
        ab.ymax = 1;
        const double Rmax = detail::radiusCap(tolerance(ab));
        const double radii[3] = {0.5 * Rmax, Rmax, 2 * Rmax};
        const char* names[3] = {"arc at Rmax/2", "arc at Rmax", "arc at 2 Rmax (chorded)"};
        for (int i = 0; i < 3; ++i) {
            const double R = radii[i];
            const double h = 4.0;
            const double sag = h * h / (R + std::sqrt(R * R - h * h));
            double bulge = 2 * sag / 8.0;
            if (i == 1) {
                while (detail::arcRadius(pt(-4, 0), pt(4, 0), bulge) > Rmax)
                    bulge = std::nextafter(bulge, 1.0);
                while (detail::arcRadius(pt(-4, 0), pt(4, 0), std::nextafter(bulge, 0.0)) <= Rmax)
                    bulge = std::nextafter(bulge, 0.0);
            }
            Path arc;
            arc.closed = false;
            camclip::Vertex v0, v1;
            v0.p = pt(-4, 0);
            v0.bulge = bulge;
            v1.p = pt(4, 0);
            arc.v = {v0, v1};
            add(names[i], Paths(), Paths(), Paths{arc, genOpen({pt(-3, -1), pt(3, 1)})});
        }
    }
    {
        // The 6-decimal encoding of a rounded rectangle and a slot, through the centre form.
        add("rounded rectangle, 6 decimals", single(fromCentreForm(roundedDecimals(toCentreForm(genRoundedRect(pt(0.1234567, 0.7654321), 4, 2, 1)), 6))),
            single(genRoundedRect(pt(0.1234567, 0.7654321), 4, 2, 1)));
        add("slot, 6 decimals", single(fromCentreForm(roundedDecimals(toCentreForm(genSlot(pt(0.3333333, 0.1111111), 5, 1.7)), 6))));
    }
    // Pencils.
    const int pencilSizes[3] = {3, 10, 100};
    for (int n : pencilSizes) {
        Box pb;
        pb.xmin = -7;
        pb.ymin = -7;
        pb.xmax = 7;
        pb.ymax = 7;
        const double e = tolerance(pb);
        const double gaps[4] = {0.0, 0.25 * e, e, 4 * e};
        const char* gname[4] = {"0", "eps/4", "eps", "4 eps"};
        for (int g = 0; g < 4; ++g) {
            static std::vector<std::string> names;
            names.push_back("pencil " + std::to_string(n) + " gap " + gname[g]);
            add(names.back().c_str(), Paths(), Paths(), genPencil(n, pt(0, 0), 7, gaps[g]));
            // The same lines as one closed boundary, so that the balance of N5.9 runs on a
            // pencil.
            names.push_back("closed pencil " + std::to_string(n) + " gap " + gname[g]);
            add(names.back().c_str(), single(closedPencil(genPencil(n, pt(0, 0), 7, gaps[g]))));
        }
    }
    {
        // The slot family of P14 as noding sees it: a slot of width w = 2t + d (t = 1) and
        // its two walls offset inwards by t, d apart, as open lines and as a closed band.
        Box sb;
        sb.xmin = -4;
        sb.ymin = -2;
        sb.xmax = 4;
        sb.ymax = 2;
        const double e = tolerance(sb);
        const double ds[9] = {0.0, e, -e, 100 * e, -100 * e, 8 * e, 9 * e, 1e-6, -1e-6};
        const char* dn[9] = {"0", "eps", "-eps", "100 eps", "-100 eps", "8 eps", "9 eps", "1e-6", "-1e-6"};
        for (int i = 0; i < 9; ++i) {
            static std::vector<std::string> names;
            const double w = 2.0 + ds[i];
            const double h = 0.5 * ds[i];
            names.push_back(std::string("slot family, d = ") + dn[i]);
            add(names.back().c_str(), single(genSlot(pt(0, 0), 6, w)), Paths(), Paths(),
                Paths{genOpen({pt(-2, h), pt(2, h)}), genOpen({pt(2, -h), pt(-2, -h)})});
            names.push_back(std::string("slot family, closed walls, d = ") + dn[i]);
            add(names.back().c_str(), single(genSlot(pt(0, 0), 6, w)),
                single(genPolygon({pt(-2, -h), pt(2, -h), pt(2, h), pt(-2, h)})));
        }
    }
    if (large) {
        Box pb;
        pb.xmin = -7;
        pb.ymin = -7;
        pb.xmax = 7;
        pb.ymax = 7;
        const double e = tolerance(pb);
        add("pencil 1000 gap 0", Paths(), Paths(), genPencil(1000, pt(0, 0), 7, 0.0));
        add("pencil 1000 gap eps/4", Paths(), Paths(), genPencil(1000, pt(0, 0), 7, 0.25 * e));
        add("pencil 1000 gap eps", Paths(), Paths(), genPencil(1000, pt(0, 0), 7, e));
        add("pencil 1000 gap 4 eps", Paths(), Paths(), genPencil(1000, pt(0, 0), 7, 4 * e));
        add("closed pencil 1000 gap eps", single(closedPencil(genPencil(1000, pt(0, 0), 7, e))));
        add("1000 diagonal lines", Paths(), Paths(), genDiagonalLines(1000, 10, 0.01));
        add("tangent circle family 50", genTangentCircles(50, pt(-4, 0), 0.01, 1.1));
        add("concentric circle family 100", genConcentricCircles(100, pt(0, 0), 0.05, 0.07));
    }
    return out;
}

} // namespace corpus
