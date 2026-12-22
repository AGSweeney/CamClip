// CamClip v1. SPDX-License-Identifier: MIT
//
// EXPERIMENTAL: the faces of a loose sketch (camclip/experimental/sketch.h).
//
//   SK1 fixed sketches: four lines that cross at the corners of a rectangle, two overlapping rectangles, a grid, a T,
//       a dangling stroke, a bridge, outlines nested three deep, six lines through one point in a box, a circle and its diameter, a circle tangent to a line,
//       arcs that cross; the number of faces, the area and the loops of each, and the free ends
//   SK2 gaps: an outline open by 10 eps has no face and two free ends; one that misses by eps / 8 is closed, and a T
//       that stops eps / 4 short of the side splits its square
//   SK3 faceAt: the centre of every cell of a grid is in its own face; a point on a stroke, or outside, in none
//   SK4 random star polygons, drawn as their sides in random order and direction, some reversed: every face Ok; the
//       faces do not overlap (the sum of their areas is the area of their union) and their union is the union of the
//       polygons with its holes filled (the area of the difference both ways under 4 eps times the length of the outlines)
//   SK5 a power of two scales the faces: the same number, each area 4^k times
//   SK6 outcomes: empty input, a single stroke, Options outside the domain
//   SK8 the faces extracted from their own darts are those of a selection over the whole arrangement, bit for bit (the
//       fixed sketches, the grid, SK4 and SK7)
//   SK9 snap: corners that stop short, a T short of its side, a polyline nearly closed, an end short of its own stroke,
//       a short line alone, a snap outside the domain
//   SK10 random star polygons whose sides stop g short of each corner, with snap 3 g: no free end, and the union of the
//        faces that of the polygons within 2 g times the length of the outlines
//   SK11 trim: a plus, a line between two, a circle by a line, a loop with no cut, an arc at a line, overlaps, a stroke
//        that crosses itself, the overshoots of a rectangle trimmed away (then one face and no free end)
//   SK12 extend: a line to a line, from its start, nothing met, maxLength, an arc round its circle (centre and radius
//        kept), to its own stroke, along a line to its end, a closed stroke, the domain
//   SK13 random sketches of lines and arcs: a trim shortens, its new ends lie on other strokes, the picked point is gone; an
//        extension keeps an arc's circle, ends on a stroke and passes none before
//   SK7 random star polygons with whiskers out of their vertices and strokes floating inside: one face, its area, the
//       free ends
// Time budget: under 1 minute on the slowest host.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "arr/topology.h"
#include "camclip/camclip.h"
#include "camclip/experimental/sketch.h"
#include "check.h"
#include "gen.h"

using namespace camclip;
using namespace camclip::test;
using namespace camclip::experimental;

namespace {

constexpr double kPi = 3.14159265358979323846;

Path line(Point a, Point b)
{
    Path p;
    p.v.push_back(Vertex{a, 0.0, Tag()});
    p.v.push_back(Vertex{b, 0.0, Tag()});
    return p;
}

Path arc(Point a, Point b, double bulge)
{
    Path p;
    p.v.push_back(Vertex{a, bulge, Tag()});
    p.v.push_back(Vertex{b, 0.0, Tag()});
    return p;
}

// SK8: the faces extracted from their own darts are those of a selection over the whole arrangement, bit for bit.
bool sameFaces(const SketchFaces& a, const SketchFaces& b)
{
    if (a.status != b.status || a.faces.size() != b.faces.size() || a.freeEnds.size() != b.freeEnds.size())
        return false;
    for (std::size_t i = 0; i < a.faces.size(); ++i) {
        const Paths p = a.faces[i].paths(), q = b.faces[i].paths();
        if (p.size() != q.size())
            return false;
        for (std::size_t k = 0; k < p.size(); ++k) {
            if (p[k].v.size() != q[k].v.size())
                return false;
            for (std::size_t j = 0; j < p[k].v.size(); ++j)
                if (!(p[k].v[j].p.x == q[k].v[j].p.x && p[k].v[j].p.y == q[k].v[j].p.y && p[k].v[j].bulge == q[k].v[j].bulge))
                    return false;
        }
    }
    return true;
}

long g_wholeCompared = 0;

SketchFaces facesChecked(const Paths& sketch, const SketchOptions& opt = SketchOptions())
{
    const SketchFaces s = sketchFaces(sketch, opt);
    detail::setSketchWholeExtractionForTest(true);
    const SketchFaces w = sketchFaces(sketch, opt);
    detail::setSketchWholeExtractionForTest(false);
    CHECK_MSG(sameFaces(s, w), "the faces differ from those of the whole extraction");
    ++g_wholeCompared;
    return s;
}

std::vector<double> areas(const SketchFaces& s)
{
    std::vector<double> a;
    for (const Region& r : s.faces)
        a.push_back(r.area());
    std::sort(a.begin(), a.end());
    return a;
}

void expectFaces(const char* name, const Paths& sketch, std::vector<double> want, std::size_t looseEnds,
                 double tol = 1e-9)
{
    setContext(name);
    const SketchFaces s = facesChecked(sketch);
    CHECK(s.status == Status::Ok);
    std::sort(want.begin(), want.end());
    const std::vector<double> got = areas(s);
    CHECK_MSG(got.size() == want.size(), std::to_string(got.size()) + " faces, want " + std::to_string(want.size()));
    for (std::size_t i = 0; i < std::min(got.size(), want.size()); ++i)
        CHECK_NEAR(got[i], want[i], tol * std::max(1.0, want[i]));
    CHECK_MSG(s.freeEnds.size() == looseEnds, std::to_string(s.freeEnds.size()) + " free ends, want " + std::to_string(looseEnds));
    for (const Region& r : s.faces) {
        CHECK(r.status() == Status::Ok);
        CHECK(r.outerContours().size() == 1);
    }
    setContext("");
}

void tFixed()
{
    // Four lines past the corners of a 4 x 3 rectangle.
    expectFaces("four lines", {line({-1, 0}, {5, 0}), line({4, -1}, {4, 4}), line({5, 3}, {-1, 3}), line({0, 4}, {0, -1})},
                {12.0}, 8);
    // Two overlapping rectangles: their two parts and the overlap.
    expectFaces("two rectangles", {genRect(0, 0, 4, 2), genRect(2, 1, 6, 3)}, {4.0 * 2 - 2, 4.0 * 2 - 2, 2.0}, 0);
    // A grid of 5 by 4 lines, each past the outer ones: 4 by 3 cells of 1.
    {
        Paths g;
        for (int i = 0; i < 5; ++i)
            g.push_back(line({static_cast<double>(i), -0.5}, {static_cast<double>(i), 3.5}));
        for (int j = 0; j < 4; ++j)
            g.push_back(line({4.5, static_cast<double>(j)}, {-0.5, static_cast<double>(j)}));
        expectFaces("grid", g, std::vector<double>(12, 1.0), 18);
    }
    // A square cut by a line from side to side (a T at each end), and one with a stroke that stops inside.
    expectFaces("square and a T", {genRect(0, 0, 2, 2), line({1, 0}, {1, 2})}, {2.0, 2.0}, 0);
    expectFaces("dangling stroke", {genRect(0, 0, 2, 2), line({1, 0}, {1, 1.5}), line({0.5, 0.5}, {1.5, 1.2})}, {4.0}, 3);
    // Two squares joined by a line: the line bounds nothing.
    expectFaces("bridge", {genRect(0, 0, 1, 1), genRect(3, 0, 4, 1), line({1, 0.5}, {3, 0.5})}, {1.0, 1.0}, 0);
    // Squares nested three deep, some reversed: rings and the island, each its own face.
    {
        Path mid = genRect(1, 1, 5, 5);
        std::reverse(mid.v.begin(), mid.v.end());
        expectFaces("nested", {genRect(0, 0, 6, 6), mid, genRect(2, 2, 4, 4)}, {36.0 - 16, 16.0 - 4, 4.0}, 0);
        setContext("nested holes");
        const SketchFaces s = sketchFaces({genRect(0, 0, 6, 6), mid, genRect(2, 2, 4, 4)});
        std::size_t withHole = 0;
        for (const Region& r : s.faces)
            withHole += r.size() == 2 ? 1 : 0;
        CHECK(withHole == 2);
        setContext("");
    }
    // Six lines through one point inside a box: twelve faces that fill it.
    {
        Paths g{genRect(-2, -2, 2, 2)};
        for (int i = 0; i < 6; ++i) {
            const double t = kPi * i / 6 + 0.1;
            g.push_back(line({-4 * std::cos(t), -4 * std::sin(t)}, {4 * std::cos(t), 4 * std::sin(t)}));
        }
        setContext("pencil in a box");
        const SketchFaces s = sketchFaces(g);
        CHECK(s.status == Status::Ok);
        CHECK(s.faces.size() == 12);
        double sum = 0;
        for (const Region& r : s.faces)
            sum += r.area();
        CHECK_NEAR(sum, 16.0, 1e-9);
        CHECK(s.freeEnds.size() == 12);
        setContext("");
    }
    // A circle and a diameter past it; a circle that a line touches; two arcs that cross a chord.
    expectFaces("circle and diameter", {genCircle({0, 0}, 2), line({-3, 0}, {3, 0})}, {2 * kPi, 2 * kPi}, 2, 1e-12);
    expectFaces("tangent line", {genCircle({0, 0}, 1), line({-2, 1}, {2, 1})}, {kPi}, 2, 1e-12);
    // A lens: two arcs between the same ends (half turns of radius 1 each way) and the chord.
    expectFaces("lens", {arc({-1, 0}, {1, 0}, 1.0), arc({-1, 0}, {1, 0}, -1.0), line({-2, 0}, {2, 0})},
                {kPi / 2, kPi / 2}, 2, 1e-12);
}

void tGaps()
{
    const SketchFaces s0 = sketchFaces({genRect(0, 0, 4, 4)});
    const double eps = s0.eps;
    setContext("gap of 10 eps");
    {
        Path p;
        p.v = {Vertex{{0, 0}, 0, Tag()}, Vertex{{4, 0}, 0, Tag()}, Vertex{{4, 4}, 0, Tag()}, Vertex{{0, 4}, 0, Tag()},
               Vertex{{0, 10 * eps}, 0, Tag()}};
        const SketchFaces s = sketchFaces({p}, SketchOptions{eps, 0.0});
        CHECK(s.status == Status::Ok);
        CHECK(s.faces.empty());
        CHECK(s.freeEnds.size() == 2);
    }
    setContext("miss of eps / 8");
    {
        Path p;
        p.v = {Vertex{{0, 0}, 0, Tag()}, Vertex{{4, 0}, 0, Tag()}, Vertex{{4, 4}, 0, Tag()}, Vertex{{0, 4}, 0, Tag()},
               Vertex{{eps / 8, eps / 8}, 0, Tag()}};
        const SketchFaces s = sketchFaces({p}, SketchOptions{eps, 0.0});
        CHECK(s.status == Status::Ok);
        CHECK(s.faces.size() == 1);
        CHECK(s.freeEnds.size() == 0);
        if (s.faces.size() == 1)
            CHECK_NEAR(s.faces[0].area(), 16.0, 1e-6);
    }
    setContext("T short by eps / 4");
    {
        const SketchFaces s = sketchFaces({genRect(0, 0, 4, 4), line({2, eps / 4}, {2, 4})}, SketchOptions{eps, 0.0});
        CHECK(s.status == Status::Ok);
        CHECK(s.faces.size() == 2);
        CHECK(s.freeEnds.size() == 0);
    }
    setContext("");
}

void tFaceAt()
{
    setContext("faceAt");
    Paths g;
    for (int i = 0; i < 5; ++i)
        g.push_back(line({static_cast<double>(i), -0.5}, {static_cast<double>(i), 3.5}));
    for (int j = 0; j < 4; ++j)
        g.push_back(line({-0.5, static_cast<double>(j)}, {4.5, static_cast<double>(j)}));
    const SketchFaces s = facesChecked(g);
    std::vector<int> seen;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 3; ++j) {
            const int f = faceAt(s, {i + 0.5, j + 0.5});
            CHECK(f >= 0);
            seen.push_back(f);
        }
    std::sort(seen.begin(), seen.end());
    CHECK(std::unique(seen.begin(), seen.end()) == seen.end());
    CHECK(faceAt(s, {1.0, 1.5}) == -1);    // on a stroke
    CHECK(faceAt(s, {-0.25, 1.5}) == -1);  // outside
    CHECK(faceAt(s, {9.0, 9.0}) == -1);
    setContext("");
}

// A star polygon about c: n >= 4 vertices at increasing angles, each gap under a half turn, and random radii (simple,
// counter-clockwise, c in its kernel).
Path star(Rng& r, Point c, double rmax, int n)
{
    std::vector<double> a;
    for (int i = 0; i < n; ++i)
        a.push_back(2 * kPi * (i + r.uniform(0, 0.8)) / n);
    Path p;
    p.closed = true;
    for (double t : a) {
        const double rad = r.uniform(0.3, 1.0) * rmax;
        p.v.push_back(Vertex{{c.x + rad * std::cos(t), c.y + rad * std::sin(t)}, 0, Tag()});
    }
    return p;
}

double outlineLength(const Paths& ps)
{
    double L = 0;
    for (const Path& p : ps)
        for (std::size_t i = 0; i < p.v.size(); ++i) {
            const Point a = p.v[i].p, b = p.v[(i + 1) % p.v.size()].p;
            L += std::hypot(b.x - a.x, b.y - a.y);
        }
    return L;
}

void tRandom(std::uint64_t seed, long count)
{
    Rng root(seed);
    long faces = 0;
    double worstOverlap = 0, worstDiff = 0;
    for (long k = 0; k < count; ++k) {
        Rng r = root.fork(static_cast<std::uint64_t>(k));
        setContext("random " + std::to_string(k));
        Paths polys;
        const int np = r.range(1, 4);
        for (int i = 0; i < np; ++i)
            polys.push_back(star(r, {r.uniform(-3, 3), r.uniform(-3, 3)}, r.uniform(1, 4), r.range(4, 12)));
        // The strokes: each side on its own, in random order, some reversed.
        Paths strokes;
        for (const Path& p : polys)
            for (std::size_t i = 0; i < p.v.size(); ++i) {
                Point a = p.v[i].p, b = p.v[(i + 1) % p.v.size()].p;
                if (r.coin())
                    std::swap(a, b);
                strokes.push_back(line(a, b));
            }
        for (std::size_t i = strokes.size(); i > 1; --i)
            std::swap(strokes[i - 1], strokes[static_cast<std::size_t>(r.range(0, static_cast<int>(i) - 1))]);
        const SketchFaces s = facesChecked(strokes);
        CHECK(s.status == Status::Ok);
        CHECK(s.freeEnds.size() == 0);
        faces += static_cast<long>(s.faces.size());
        Region all;
        double sum = 0;
        for (const Region& f : s.faces) {
            CHECK(f.status() == Status::Ok);
            sum += f.area();
            all = unite(all, f);
        }
        const double L = outlineLength(polys), eps = s.eps;
        const double overlap = std::fabs(sum - all.area()) / (eps * L);
        // The polygons are counter-clockwise, so NonZero is their union; an area that they ring without covering is a
        // face too, so the union is taken with its holes filled (its outer loops alone).
        const Region joined = makeRegion(polys, FillRule::NonZero);
        const Paths loops = joined.paths();
        Paths outer;
        for (const int i : joined.outerContours())
            outer.push_back(loops[static_cast<std::size_t>(i)]);
        const Region want = makeRegion(outer, FillRule::NonZero);
        const double diff = (subtract(all, want).area() + subtract(want, all).area()) / (eps * L);
        worstOverlap = std::max(worstOverlap, overlap);
        worstDiff = std::max(worstDiff, diff);
        GUARANTEE("SK4 overlap of faces, eps * length", overlap, 4.0);
        GUARANTEE("SK4 union against the polygons, eps * length", diff, 4.0);
    }
    setContext("");
    std::printf("SK4: %ld sketches, %ld faces; worst overlap %.3g, worst difference %.3g (eps * length)\n", count, faces,
                worstOverlap, worstDiff);
}

// SK7: one star polygon drawn as strokes, with whiskers out of some vertices (along the ray from its centre, which
// leaves the polygon there) and strokes that float near its centre (inside the polygon, touching nothing): one face,
// the polygon's area, a free end for each whisker and two for each floating stroke, and the centre in the face.
void tWhiskers(std::uint64_t seed, long count)
{
    Rng root(seed ^ 0x5157u);
    for (long k = 0; k < count; ++k) {
        Rng r = root.fork(static_cast<std::uint64_t>(k));
        setContext("whiskers " + std::to_string(k));
        const Point c{r.uniform(-3, 3), r.uniform(-3, 3)};
        const double rmax = r.uniform(1, 4);
        const Path poly = star(r, c, rmax, r.range(4, 12));
        Paths strokes;
        std::size_t ends = 0;
        for (std::size_t i = 0; i < poly.v.size(); ++i) {
            const Point a = poly.v[i].p, b = poly.v[(i + 1) % poly.v.size()].p;
            strokes.push_back(r.coin() ? line(a, b) : line(b, a));
            if (r.coin(0.4)) {
                const double t = r.uniform(0.05, 0.5);
                strokes.push_back(line(a, {a.x + t * (a.x - c.x), a.y + t * (a.y - c.y)}));
                ++ends;
            }
        }
        // Inside the disc of radius 0.04 rmax about c, which the polygon holds (each gap under 0.9 pi, each radius
        // at least 0.3 rmax).
        const int floating = r.range(0, 2);   // three that cross in pairs would enclose a triangle
        for (int i = 0; i < floating; ++i) {
            const double t0 = r.uniform(0, 2 * kPi), t1 = r.uniform(0, 2 * kPi), q = 0.04 * rmax;
            strokes.push_back(line({c.x + q * r.uniform(0.2, 1) * std::cos(t0), c.y + q * r.uniform(0.2, 1) * std::sin(t0)},
                                   {c.x + q * r.uniform(0.2, 1) * std::cos(t1), c.y + q * r.uniform(0.2, 1) * std::sin(t1)}));
        }
        const SketchFaces s = facesChecked(strokes);
        CHECK(s.status == Status::Ok);
        CHECK_MSG(s.faces.size() == 1, std::to_string(s.faces.size()) + " faces");
        if (s.faces.size() == 1) {
            const double want = makeRegion(Paths{poly}, FillRule::NonZero).area();
            CHECK_NEAR(s.faces[0].area(), want, 1e-9 * want);
            CHECK(s.faces[0].size() == 1);
        }
        CHECK_MSG(s.freeEnds.size() == ends + 2 * static_cast<std::size_t>(floating),
                  std::to_string(s.freeEnds.size()) + " free ends, want " + std::to_string(ends + 2 * static_cast<std::size_t>(floating)));
        setContext("");
    }
}

void tScale()
{
    setContext("scale");
    Paths g;
    for (int i = 0; i < 4; ++i)
        g.push_back(line({0.3 * i, -1.0}, {0.7 * i + 0.1, 4.0}));
    for (int j = 0; j < 3; ++j)
        g.push_back(line({-1.0, 1.1 * j}, {4.0, 1.3 * j + 0.2}));
    g.push_back(genCircle({1.2, 1.5}, 0.9));
    const SketchFaces a = sketchFaces(g);
    for (int k : {-3, 5}) {
        const double f = std::ldexp(1.0, k);
        Paths h = g;
        for (Path& p : h)
            for (Vertex& v : p.v)
                v.p = {v.p.x * f, v.p.y * f};
        const SketchFaces b = sketchFaces(h);
        CHECK(a.faces.size() == b.faces.size());
        CHECK(a.freeEnds.size() == b.freeEnds.size());
        const std::vector<double> x = areas(a), y = areas(b);
        for (std::size_t i = 0; i < std::min(x.size(), y.size()); ++i)
            CHECK(x[i] * f * f == y[i]);
    }
    const SketchFaces again = sketchFaces(g);
    CHECK(areas(again) == areas(a));
    setContext("");
}

void tOutcomes()
{
    setContext("outcomes");
    {
        const SketchFaces s = sketchFaces({});
        CHECK(s.status == Status::Ok && s.faces.empty() && s.freeEnds.size() == 0);
    }
    {
        const SketchFaces s = sketchFaces({line({0, 0}, {1, 1})});
        CHECK(s.status == Status::Ok && s.faces.empty() && s.freeEnds.size() == 2);
    }
    {
        SketchOptions o;
        o.eps = -1;
        Report rep;
        const SketchFaces s = sketchFaces({genRect(0, 0, 1, 1)}, o, &rep);
        CHECK(s.status == Status::InvalidInput && rep.status == Status::InvalidInput && s.faces.empty());
    }
    {
        Path p = line({0, 0}, {1, 0});
        p.v[1].p.x = std::nan("");
        const SketchFaces s = sketchFaces({p});
        CHECK(s.status == Status::InvalidInput);
    }
    setContext("");
}

// SK9: snap. Gaps up to the snap distance are closed by lines from the free ends: pairs of ends first, then an end to
// the nearest point of a stroke (its own too, except the segment it ends).
void tSnap()
{
    // A rectangle of four lines that stop 0.05 short of each corner.
    const Paths box{line({0.05, 0}, {3.95, 0}), line({4, 0.05}, {4, 2.95}), line({3.95, 3}, {0.05, 3}),
                    line({0, 2.95}, {0, 0.05})};
    setContext("snap: corners, below the gaps");
    {
        const SketchFaces s = facesChecked(box, SketchOptions{0.0, 0.05});
        CHECK(s.faces.empty() && s.freeEnds.size() == 8 && s.closures.empty());
    }
    setContext("snap: corners");
    {
        const SketchFaces s = facesChecked(box, SketchOptions{0.0, 0.1});
        CHECK(s.status == Status::Ok);
        CHECK(s.faces.size() == 1 && s.freeEnds.empty() && s.closures.size() == 4);
        if (s.faces.size() == 1)
            CHECK_NEAR(s.faces[0].area(), 12.0 - 4 * 0.05 * 0.05 / 2, 1e-12);
    }
    setContext("snap: a T short of its side");
    {
        const SketchFaces s = facesChecked({genRect(0, 0, 2, 2), line({1, 0.03}, {1, 2})}, SketchOptions{0.0, 0.05});
        CHECK(s.faces.size() == 2 && s.freeEnds.empty() && s.closures.size() == 1);
    }
    setContext("snap: a polyline nearly closed");
    {
        Path p;
        p.v = {Vertex{{0, 0}, 0, Tag()}, Vertex{{4, 0}, 0, Tag()}, Vertex{{4, 4}, 0, Tag()}, Vertex{{0, 4}, 0, Tag()},
               Vertex{{0, 0.02}, 0, Tag()}};
        const SketchFaces s = facesChecked({p}, SketchOptions{0.0, 0.05});
        CHECK(s.faces.size() == 1 && s.freeEnds.empty() && s.closures.size() == 1);
    }
    setContext("snap: an end short of its own stroke");
    {
        Path p;
        p.v = {Vertex{{-1, 0}, 0, Tag()}, Vertex{{4, 0}, 0, Tag()}, Vertex{{4, 4}, 0, Tag()}, Vertex{{0, 4}, 0, Tag()},
               Vertex{{0, 0.1}, 0, Tag()}};
        const SketchFaces s = facesChecked({p}, SketchOptions{0.0, 0.2});
        CHECK(s.faces.size() == 1 && s.freeEnds.size() == 1 && s.closures.size() == 1);
        if (s.faces.size() == 1)
            CHECK_NEAR(s.faces[0].area(), 16.0, 1e-12);
        if (s.freeEnds.size() == 1)
            CHECK(s.freeEnds[0].x == -1.0 && s.freeEnds[0].y == 0.0);
    }
    setContext("snap: a short line alone");
    {
        const SketchFaces s = facesChecked({line({0, 0}, {0.01, 0})}, SketchOptions{0.0, 0.05});
        CHECK(s.faces.empty() && s.freeEnds.size() == 2 && s.closures.empty());
    }
    setContext("snap: outside the domain");
    {
        CHECK(sketchFaces(box, SketchOptions{0.0, -1.0}).status == Status::InvalidInput);
        CHECK(sketchFaces(box, SketchOptions{0.0, std::nan("")}).status == Status::InvalidInput);
    }
    setContext("");
}

// SK10: random star polygons whose sides each stop g short of both corners, with snap 3 g: no free end is left, and the
// union of the faces is that of the polygons with holes filled, within 2 g times the length of the outlines.
void tSnapRandom(std::uint64_t seed, long count)
{
    Rng root(seed ^ 0x51a9u);
    double worst = 0;
    for (long k = 0; k < count; ++k) {
        Rng r = root.fork(static_cast<std::uint64_t>(k));
        setContext("snap random " + std::to_string(k));
        Paths polys;
        const int np = r.range(1, 3);
        for (int i = 0; i < np; ++i)
            polys.push_back(star(r, {r.uniform(-3, 3), r.uniform(-3, 3)}, r.uniform(1, 4), r.range(4, 10)));
        const double g = 1e-3;
        Paths strokes;
        for (const Path& p : polys)
            for (std::size_t i = 0; i < p.v.size(); ++i) {
                const Point a = p.v[i].p, b = p.v[(i + 1) % p.v.size()].p;
                const double L = std::hypot(b.x - a.x, b.y - a.y), u = g / L;
                strokes.push_back(line({a.x + u * (b.x - a.x), a.y + u * (b.y - a.y)}, {b.x - u * (b.x - a.x), b.y - u * (b.y - a.y)}));
            }
        const SketchFaces s = facesChecked(strokes, SketchOptions{0.0, 3 * g});
        CHECK(s.status == Status::Ok);
        CHECK_MSG(s.freeEnds.empty(), std::to_string(s.freeEnds.size()) + " free ends");
        Region all;
        for (const Region& f : s.faces)
            all = unite(all, f);
        const Region joined = makeRegion(polys, FillRule::NonZero);
        const Paths loops = joined.paths();
        Paths outer;
        for (const int i : joined.outerContours())
            outer.push_back(loops[static_cast<std::size_t>(i)]);
        const Region want = makeRegion(outer, FillRule::NonZero);
        const double diff = (subtract(all, want).area() + subtract(want, all).area()) / (g * outlineLength(polys));
        worst = std::max(worst, diff);
        GUARANTEE("SK10 snapped union against the polygons, g * length", diff, 2.0);
    }
    setContext("");
    std::printf("SK10: %ld sketches, worst difference %.3g (g * length)\n", count, worst);
}

bool near2(Point a, Point b, double tol) { return std::hypot(a.x - b.x, a.y - b.y) <= tol; }

// SK11: trim.
void tTrim()
{
    const double tol = 1e-9;
    setContext("trim: plus");
    {
        const SketchEdit e = trimStroke({line({-2, 0}, {2, 0}), line({0, -2}, {0, 2})}, {1, 0.01});
        CHECK(e.done && e.path == 0 && e.sketch.size() == 2);
        if (e.sketch.size() == 2) {
            CHECK_NEAR(length(e.sketch[0]), 2.0, tol);
            CHECK(near2(e.sketch[0].v.front().p, {-2, 0}, tol) && near2(e.sketch[0].v.back().p, {0, 0}, tol));
        }
    }
    setContext("trim: between two lines");
    {
        const SketchEdit e = trimStroke({line({-3, 0}, {3, 0}), line({-1, -1}, {-1, 1}), line({1, -1}, {1, 1})}, {0, 0.01});
        CHECK(e.done && e.sketch.size() == 4);
        if (e.sketch.size() == 4) {
            CHECK_NEAR(length(e.sketch[0]), 2.0, tol);
            CHECK_NEAR(length(e.sketch[1]), 2.0, tol);
            CHECK(near2(e.sketch[0].v.back().p, {-1, 0}, tol) && near2(e.sketch[1].v.front().p, {1, 0}, tol));
        }
    }
    setContext("trim: half a circle");
    {
        const SketchEdit e = trimStroke({genCircle({0, 0}, 2), line({-3, 0}, {3, 0})}, {0.1, 2.05});
        CHECK(e.done && e.sketch.size() == 2);
        if (e.sketch.size() == 2) {
            CHECK(!e.sketch[0].closed);
            CHECK_NEAR(length(e.sketch[0]), 2 * kPi, 1e-9);
            CHECK(pointAt(e.sketch[0], kPi).y < -1.9);
        }
    }
    setContext("trim: a loop with no cut");
    {
        const SketchEdit e = trimStroke({genRect(0, 0, 1, 1), line({3, 0}, {4, 0})}, {0.5, -0.01});
        CHECK(e.done && e.sketch.size() == 1);
    }
    setContext("trim: an arc at a line");
    {
        const SketchEdit e = trimStroke({arc({-2, 0}, {2, 0}, 1.0), line({0, -3}, {0, 1})}, {1.45, -1.45});
        CHECK(e.done && e.sketch.size() == 2);
        if (e.sketch.size() == 2) {
            CHECK_NEAR(length(e.sketch[0]), kPi, 1e-9);
            CHECK(near2(e.sketch[0].v.back().p, {0, -2}, 1e-9));
        }
    }
    setContext("trim: overlap");
    {
        const Paths two{line({0, 0}, {4, 0}), line({2, 0}, {6, 0})};
        const SketchEdit a = trimStroke(two, {1, 0.01});
        CHECK(a.done && a.sketch.size() == 2 && near2(a.sketch[0].v.front().p, {2, 0}, tol) &&
              near2(a.sketch[0].v.back().p, {4, 0}, tol));
        const SketchEdit b = trimStroke(two, {3, -0.01});
        CHECK(b.done && b.sketch.size() == 2);
    }
    setContext("trim: a stroke that crosses itself");
    {
        Path p;
        p.v = {Vertex{{0, 0}, 0, Tag()}, Vertex{{4, 0}, 0, Tag()}, Vertex{{4, 2}, 0, Tag()}, Vertex{{2, 2}, 0, Tag()},
               Vertex{{2, -2}, 0, Tag()}};
        const SketchEdit e = trimStroke({p}, {3, 0.01});
        CHECK(e.done && e.sketch.size() == 2);
        if (e.sketch.size() == 2) {
            CHECK(near2(e.sketch[0].v.back().p, {2, 0}, tol) && e.sketch[0].v.size() == 2);
            CHECK(near2(e.sketch[1].v.front().p, {2, 0}, tol) && near2(e.sketch[1].v.back().p, {2, -2}, tol));
        }
    }
    setContext("trim: the overshoots of four lines");
    {
        Paths s{line({-1, 0}, {5, 0}), line({4, -1}, {4, 4}), line({5, 3}, {-1, 3}), line({0, 4}, {0, -1})};
        for (const Point pick : {Point{-0.5, 0}, Point{4.5, 0}, Point{4, -0.5}, Point{4, 3.5}, Point{4.5, 3},
                                 Point{-0.5, 3}, Point{0, 3.5}, Point{0, -0.5}}) {
            const SketchEdit e = trimStroke(s, pick);
            CHECK(e.done);
            s = e.sketch;
        }
        const SketchFaces f = facesChecked(s);
        CHECK(f.faces.size() == 1 && f.freeEnds.empty());
        if (f.faces.size() == 1)
            CHECK_NEAR(f.faces[0].area(), 12.0, 1e-9);
    }
    setContext("trim: outside the domain");
    {
        CHECK(trimStroke({line({0, 0}, {1, 0})}, {std::nan(""), 0}).status == Status::InvalidInput);
        CHECK(!trimStroke({}, {0, 0}).done);
    }
    setContext("");
}

// SK12: extend.
void tExtend()
{
    const double tol = 1e-9;
    setContext("extend: a line to a line");
    {
        const SketchEdit e = extendStroke({line({0, 0}, {1, 0}), line({3, -1}, {3, 1})}, {0.9, 0});
        CHECK(e.done && e.path == 0 && near2(e.sketch[0].v.back().p, {3, 0}, tol) && near2(e.point, {3, 0}, tol));
        CHECK(e.sketch[0].v.front().p.x == 0.0 && e.sketch[0].v.front().p.y == 0.0);
    }
    setContext("extend: the start");
    {
        const SketchEdit e = extendStroke({line({0, 0}, {1, 0}), line({-2, -1}, {-2, 1})}, {0.1, 0});
        CHECK(e.done && near2(e.sketch[0].v.front().p, {-2, 0}, tol));
    }
    setContext("extend: nothing met, and the length");
    {
        CHECK(!extendStroke({line({0, 0}, {1, 0}), line({3, 1}, {3, 2})}, {0.9, 0}).done);
        const Paths s{line({0, 0}, {1, 0}), line({3, -1}, {3, 1})};
        CHECK(!extendStroke(s, {0.9, 0}, 1.5).done);
        CHECK(extendStroke(s, {0.9, 0}, 2.5).done);
    }
    setContext("extend: an arc round its circle");
    {
        const double b = std::tan(kPi / 8);
        const SketchEdit e = extendStroke({arc({2, 0}, {0, 2}, b), line({-1, 0}, {-1, 3})}, {0.3, 2.0});
        CHECK(e.done);
        if (e.done) {
            const Path& p = e.sketch[0];
            CHECK(near2(p.v[1].p, {-1, std::sqrt(3.0)}, 1e-9));
            CHECK_NEAR(p.v[0].bulge, std::tan(kPi / 6), 1e-9);
            const Point m = pointAt(p, 0.5 * length(p));
            CHECK_NEAR(std::hypot(m.x, m.y), 2.0, 1e-9);
        }
    }
    setContext("extend: an arc alone");
    {
        // Round its circle it would come back to its own start: it stops short of that, and meets nothing.
        for (const double eps : {0.0, 1e-6, 1e-3}) {
            SketchOptions o;
            o.eps = eps;
            CHECK(!extendStroke({arc({2, 0}, {0, 2}, std::tan(kPi / 8))}, {0.3, 2.0}, 0.0, o).done);
        }
    }
    setContext("extend: an arc alone in pieces");
    {
        // An arc of more than half a turn, alone, as one segment and as pieces of its circle (split in the middle, in
        // three, and with a line before it): round its circle it would come back to its own start, and meets nothing.
        const Path one = arc({-20, 20}, {-15, 10}, -9.18578691);
        const double L = length(one);
        const std::vector<Path> halves = splitAt(one, 0.5 * L);
        Path two = halves[0];
        two.v.back().bulge = halves[1].v[0].bulge;
        two.v.push_back(halves[1].v.back());
        const std::vector<Path> h3 = splitAt(two, 0.8 * L);
        Path three = h3[0];
        three.v.back().bulge = h3[1].v[0].bulge;
        three.v.push_back(h3[1].v.back());
        Path lead;
        lead.v = {Vertex{{-30, 20}, 0.0, Tag()}};
        for (const Vertex& v : two.v)
            lead.v.push_back(v);
        for (const Path& p : {one, two, three}) {
            CHECK(p.v.size() >= 2);
            CHECK(!extendStroke({p}, p.v.back().p).done);
            CHECK(!extendStroke({p}, p.v.front().p).done);
        }
        CHECK(!extendStroke({lead}, lead.v.back().p).done);
        // A line across the gap of the circle, through the middle of the chord, is still met from either end.
        const Path cut = line({-19.5, 14}, {-15.5, 16});
        CHECK(extendStroke({two, cut}, two.v.back().p).done);
        CHECK(extendStroke({two, cut}, two.v.front().p).done);
        CHECK(extendStroke({three, cut}, three.v.front().p).done);
    }
    setContext("extend: an arc does not leave the drawing");
    {
        // A flat arc whose circle (radius about 4,000) would come back round to the line just past its far end.
        const Paths sk{arc({-2.5030734588869419, 0.12978061541289865}, {3.5908397786408859, -3.0331655203648387},
                           -0.00039524478146102382),
                       line({3.9386033353542294, -4}, {3.9386033353542294, -2})};
        const SketchEdit e = extendStroke(sk, {-2.4, 0.1});
        CHECK(!e.done);
        const SketchEdit f = extendStroke(sk, {3.5, -3.0});
        CHECK(f.done && f.point.x == 3.9386033353542294);
    }
    setContext("extend: to its own stroke");
    {
        Path p;
        p.v = {Vertex{{0, 0}, 0, Tag()}, Vertex{{4, 0}, 0, Tag()}, Vertex{{4, 3}, 0, Tag()}, Vertex{{1, 3}, 0, Tag()},
               Vertex{{1, 1}, 0, Tag()}};
        const SketchEdit e = extendStroke({p}, {1, 1.2});
        CHECK(e.done && near2(e.sketch[0].v.back().p, {1, 0}, tol));
    }
    setContext("extend: along a line to its end");
    {
        const SketchEdit e = extendStroke({line({0, 0}, {1, 0}), line({3, 0}, {5, 0})}, {0.9, 0});
        CHECK(e.done && near2(e.sketch[0].v.back().p, {3, 0}, tol));
    }
    setContext("extend: closed, and outside the domain");
    {
        CHECK(!extendStroke({genRect(0, 0, 1, 1), line({3, -1}, {3, 1})}, {1, 0.5}).done);
        CHECK(extendStroke({line({0, 0}, {1, 0})}, {0.9, 0}, -1.0).status == Status::InvalidInput);
    }
    setContext("extend then faces: a square whose bottom stops short");
    {
        const Paths s{line({0, 0}, {3.5, 0}), line({4, 0}, {4, 4}), line({4, 4}, {0, 4}), line({0, 4}, {0, 0})};
        CHECK(facesChecked(s).faces.empty());
        const SketchEdit e = extendStroke(s, {3.4, 0});
        CHECK(e.done && near2(e.point, {4, 0}, tol));
        const SketchFaces g = facesChecked(e.sketch);
        CHECK(g.faces.size() == 1 && g.freeEnds.empty());
    }
    setContext("");
}

// The part of the open path p from arc length s0 to s1.
Path partOf(const Path& p, double s0, double s1)
{
    Path q = p;
    if (s1 < length(q))
        q = splitAt(q, s1)[0];
    if (s0 > 0.0)
        q = splitAt(q, s0)[1];
    return q;
}

// SK13: random sketches of lines and arcs. Trim: the strokes lose length, every new end lies within 2 eps of another
// stroke, and the parts left are more than eps from the point of the stroke nearest the pick. Extend: an arc keeps its
// centre and radius; the new end lies within 2 eps of a stroke; the part added comes no nearer than eps to any other
// stroke away from its two ends (2 eps from where it starts, 2 eps / sin of the angle from the stroke it stops at).
void tEditRandom(std::uint64_t seed, long count)
{
    Rng root(seed ^ 0x7e11u);
    long trims = 0, extends = 0, arcExtends = 0;
    for (long k = 0; k < count; ++k) {
        Rng r = root.fork(static_cast<std::uint64_t>(k));
        setContext("edit random " + std::to_string(k));
        Paths s;
        const int n = r.range(3, 10);
        for (int i = 0; i < n; ++i) {
            const Point a{r.uniform(-5, 5), r.uniform(-5, 5)}, b{r.uniform(-5, 5), r.uniform(-5, 5)};
            s.push_back(r.uniform(0, 1) < 0.5 ? line(a, b) : arc(a, b, r.uniform(-1.5, 1.5)));
        }
        const Point pick{r.uniform(-5, 5), r.uniform(-5, 5)};
        auto others = [&s](std::size_t skip) {
            Paths o;
            for (std::size_t i = 0; i < s.size(); ++i)
                if (i != skip)
                    o.push_back(s[i]);
            return o;
        };
        auto distTo = [](const Paths& ps, Point p) {
            double d = 1e300;
            for (const Path& q : ps)
                d = std::min(d, distance(q, p));
            return d;
        };
        {
            const SketchEdit e = trimStroke(s, pick);
            CHECK(e.status == Status::Ok && e.done);
            if (e.done) {
                ++trims;
                double before = 0, after = 0;
                for (const Path& q : s)
                    before += length(q);
                for (const Path& q : e.sketch)
                    after += length(q);
                CHECK(after < before);
                const std::size_t i = static_cast<std::size_t>(e.path);
                const Path& old = s[i];
                const Paths rest = others(i);
                const std::size_t parts = e.sketch.size() + 1 - s.size();
                for (std::size_t j = i; j < i + parts; ++j) {
                    for (const Point q : {e.sketch[j].v.front().p, e.sketch[j].v.back().p}) {
                        const bool oldEnd = (q.x == old.v.front().p.x && q.y == old.v.front().p.y) ||
                                            (q.x == old.v.back().p.x && q.y == old.v.back().p.y);
                        if (!oldEnd)
                            CHECK_MSG(distTo(rest, q) <= 2 * e.eps, "a new end off the other strokes");
                    }
                    CHECK(distance(e.sketch[j], e.point) > e.eps);
                    CHECK_MSG(distance(old, pointAt(e.sketch[j], 0.5 * length(e.sketch[j]))) <= 2 * e.eps,
                              "a part off its stroke");
                }
            }
        }
        {
            const SketchEdit e = extendStroke(s, pick);
            CHECK(e.status == Status::Ok);
            if (e.done) {
                ++extends;
                const std::size_t i = static_cast<std::size_t>(e.path);
                const Path& old = s[i];
                const Path& now = e.sketch[i];
                const bool isArc = old.v[0].bulge != 0.0;
                arcExtends += isArc ? 1 : 0;
                const bool atEnd = !(now.v.back().p.x == old.v.back().p.x && now.v.back().p.y == old.v.back().p.y);
                const Point to = e.point;
                CHECK(distTo(s, to) <= 2 * e.eps);
                CHECK(near2(atEnd ? now.v.back().p : now.v.front().p, to, 0.0));
                if (isArc) {
                    Point c0, c1;
                    double r0 = 0, r1 = 0;
                    // The centre and radius from three points of each.
                    auto circ = [](Point a, Point b, Point c, Point& o, double& rr) {
                        const double d = 2 * (a.x * (b.y - c.y) + b.x * (c.y - a.y) + c.x * (a.y - b.y));
                        const double a2 = a.x * a.x + a.y * a.y, b2 = b.x * b.x + b.y * b.y, c2 = c.x * c.x + c.y * c.y;
                        o = Point{(a2 * (b.y - c.y) + b2 * (c.y - a.y) + c2 * (a.y - b.y)) / d,
                                  (a2 * (c.x - b.x) + b2 * (a.x - c.x) + c2 * (b.x - a.x)) / d};
                        rr = std::hypot(a.x - o.x, a.y - o.y);
                    };
                    circ(old.v[0].p, pointAt(old, 0.5 * length(old)), old.v[1].p, c0, r0);
                    circ(now.v[0].p, pointAt(now, 0.5 * length(now)), now.v[1].p, c1, r1);
                    CHECK_MSG(std::fabs(r1 - r0) <= 1e-9 * (1 + r0) && near2(c0, c1, 1e-9 * (1 + r0)), "the arc moved off its circle");
                }
                const double L = length(now) - length(old);
                CHECK(L > 0.0);
                const Path added = atEnd ? partOf(now, length(old), length(now)) : partOf(now, 0.0, L);
                // The part added, from the old end towards the new one.
                auto at = [&](double u) { return pointAt(added, atEnd ? u : L - u); };
                for (const Path& q : others(i)) {
                    double cut = 2 * e.eps;
                    if (distance(q, to) <= 2 * e.eps) {
                        const double h = std::min(1e-4, 0.5 * L);
                        const double sn = distance(q, at(L - h)) / h;
                        if (!(sn > 0.02))
                            continue;
                        cut = 2 * e.eps / sn;
                    }
                    if (!(L > 2 * e.eps + cut))
                        continue;
                    const Path mid = atEnd ? partOf(added, 2 * e.eps, L - cut) : partOf(added, cut, L - 2 * e.eps);
                    CHECK_MSG(distance(mid, q) > e.eps, "the extension passes a stroke before its end");
                }
            }
        }
    }
    setContext("");
    std::printf("SK13: %ld trims, %ld extends (%ld of arcs)\n", trims, extends, arcExtends);
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 20261222, 300);
    tFixed();
    tGaps();
    tFaceAt();
    tRandom(args.seed, args.count);
    tWhiskers(args.seed, args.count);
    tScale();
    tOutcomes();
    tSnap();
    tSnapRandom(args.seed, args.count / 3);
    tTrim();
    tExtend();
    tEditRandom(args.seed, args.count);
    std::printf("SK8: %ld sketches extracted both ways\n", g_wholeCompared);
    CHECK(g_wholeCompared > 0);
    return finish();
}
