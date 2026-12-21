// CamClip v1. SPDX-License-Identifier: MIT
//
// EXPERIMENTAL: curves to lines and arcs (camclip/experimental/curves.h).
//
//   CV1 the path starts and ends at the curve's ends, and is closed where they are the same point
//   CV2 every point of the curve is within tol of the path, by a dense sample of the curve (its own evaluator here,
//       de Boor's, not the library's knot insertion)
//   CV3 every point of the path is within tol of the curve, by a dense sample of the path: the nearest piece of a fine
//       polyline of the curve, then the nearest point of the curve itself about it (a scan, then golden section)
//   CV4 tangent continuous: the turn at each vertex of the path is a rounding error where the curve is smooth there
//   CV5 exact shapes: a rational circle gives arcs of its circle, a straight curve one line
//   CV6 powers of two scale the result bit for bit; a repeated call gives the same
//   CV7 the outcomes without a path
//   CV9 splineThrough: the spline passes through every fit point and leaves and arrives along the tangents given; with
//       each spacing, with and without tangents, the fit holds CV1 to CV4
//   CV10 smooth = false: the random curves and those through fit points again, CV1 to CV3, and in all fewer segments
//        than smooth; a polyline of 1001 points along an arc is one arc
//   CV8 random B-splines (degree 1 to 5, clamped or not, rational or not), Bezier curves with loops and cusps,
//       quadratic outlines, ellipses
// Time budget: under 1 minute on the slowest host.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "camclip/camclip.h"
#include "camclip/experimental/curves.h"
#include "check.h"
#include "gen.h"

using namespace camclip;
using namespace camclip::test;
using namespace camclip::experimental;

namespace {

constexpr double kPi = 3.14159265358979323846;

template <class T>
constexpr std::size_t ix(T i)                  // an index into a vector
{
    return static_cast<std::size_t>(i);
}

struct Worst {
    double curveToPath = 0.0, pathToCurve = 0.0, turn = 0.0;
    long   curves = 0, segments = 0;
    long   freeCurves = 0, freeSegments = 0, smoothSegments = 0;   // CV10: smooth = false, and the same curves smooth
} g;
bool g_smooth = true;

// de Boor at u in [knots[p], knots[n]].
Point evalSpline(const Spline& s, double u)
{
    const int p = s.degree, n = static_cast<int>(s.points.size());
    std::vector<double> U = s.knots;
    if (U.empty()) {
        U.assign(ix(p + 1), 0.0);
        U.insert(U.end(), ix(p + 1), 1.0);
    }
    int k = p;
    while (k < n - 1 && !(u < U[ix(k + 1)]))
        ++k;
    std::vector<double> x(ix(p + 1)), y(ix(p + 1)), w(ix(p + 1));
    for (int j = 0; j <= p; ++j) {
        const int    i = k - p + j;
        const double wt = s.weights.empty() ? 1.0 : s.weights[ix(i)];
        x[ix(j)] = s.points[ix(i)].x * wt;
        y[ix(j)] = s.points[ix(i)].y * wt;
        w[ix(j)] = wt;
    }
    for (int r = 1; r <= p; ++r)
        for (int j = p; j >= r; --j) {
            const int    i = k - p + j;
            const double den = U[ix(i + p - r + 1)] - U[ix(i)];
            const double a = den > 0.0 ? (u - U[ix(i)]) / den : 0.0;
            x[ix(j)] = (1 - a) * x[ix(j - 1)] + a * x[ix(j)];
            y[ix(j)] = (1 - a) * y[ix(j - 1)] + a * y[ix(j)];
            w[ix(j)] = (1 - a) * w[ix(j - 1)] + a * w[ix(j)];
        }
    return {x[ix(p)] / w[ix(p)], y[ix(p)] / w[ix(p)]};
}

// The fine polyline of a curve in a grid of cells, for the nearest piece to a point.
struct Grid {
    std::vector<Point>            pts;
    double                        x0 = 0, y0 = 0, cell = 1;
    int                           nx = 1, ny = 1;
    std::vector<std::vector<int>> cells;
    void build()
    {
        double x1 = pts[0].x, y1 = pts[0].y;
        x0 = x1;
        y0 = y1;
        for (const Point& q : pts) {
            x0 = std::min(x0, q.x);
            y0 = std::min(y0, q.y);
            x1 = std::max(x1, q.x);
            y1 = std::max(y1, q.y);
        }
        cell = std::max({(x1 - x0) / 200, (y1 - y0) / 200, 1e-300});
        nx = static_cast<int>((x1 - x0) / cell) + 1;
        ny = static_cast<int>((y1 - y0) / cell) + 1;
        cells.assign(ix(nx) * ix(ny), {});
        for (int j = 0; j + 1 < static_cast<int>(pts.size()); ++j) {
            const int ax = cx(std::min(pts[ix(j)].x, pts[ix(j + 1)].x)), bx = cx(std::max(pts[ix(j)].x, pts[ix(j + 1)].x));
            const int ay = cy(std::min(pts[ix(j)].y, pts[ix(j + 1)].y)), by = cy(std::max(pts[ix(j)].y, pts[ix(j + 1)].y));
            for (int x = ax; x <= bx; ++x)
                for (int y = ay; y <= by; ++y)
                    cells[ix(y * nx + x)].push_back(j);
        }
    }
    int cx(double x) const { return std::clamp(static_cast<int>((x - x0) / cell), 0, nx - 1); }
    int cy(double y) const { return std::clamp(static_cast<int>((y - y0) / cell), 0, ny - 1); }
};

double segDistance(Point p, Point a, Point b);

// The index of the nearest piece of the polyline to q.
int nearestPiece(const Grid& grid, Point q)
{
    const int qx = grid.cx(q.x), qy = grid.cy(q.y);
    double    best = 1e300;
    int       at = 0;
    for (int ring = 0; ring <= std::max(grid.nx, grid.ny); ++ring) {
        for (int x = qx - ring; x <= qx + ring; ++x)
            for (int y = qy - ring; y <= qy + ring; ++y) {
                if (x < 0 || y < 0 || x >= grid.nx || y >= grid.ny || (std::abs(x - qx) != ring && std::abs(y - qy) != ring))
                    continue;
                for (const int j : grid.cells[ix(y * grid.nx + x)]) {
                    const double d = segDistance(q, grid.pts[ix(j)], grid.pts[ix(j + 1)]);
                    if (d < best) {
                        best = d;
                        at = j;
                    }
                }
            }
        if (best <= ring * grid.cell)
            break;
    }
    return at;
}

double segDistance(Point p, Point a, Point b)
{
    const double vx = b.x - a.x, vy = b.y - a.y, l2 = vx * vx + vy * vy;
    double       t = l2 > 0.0 ? ((p.x - a.x) * vx + (p.y - a.y) * vy) / l2 : 0.0;
    t = std::clamp(t, 0.0, 1.0);
    return std::hypot(p.x - a.x - t * vx, p.y - a.y - t * vy);
}

// A point along segment k of the path at the share t in [0, 1] of its sweep, and the unit tangent there. From the chord
// and the bulge, not the centre, so that a flat arc stays exact.
Point onSegment(const Path& path, std::size_t k, double t, Point* tangent = nullptr)
{
    const Point  a = path.start(k), b = path.end(k);
    const double l = std::hypot(b.x - a.x, b.y - a.y), th = 4.0 * std::atan(path.v[k].bulge);
    const Point  d = {(b.x - a.x) / l, (b.y - a.y) / l};
    const auto   rot = [&](double ang) { return Point{d.x * std::cos(ang) - d.y * std::sin(ang), d.x * std::sin(ang) + d.y * std::cos(ang)}; };
    if (tangent)
        *tangent = rot((t - 0.5) * th);
    const double len = th == 0.0 ? t * l : l * std::sin(0.5 * t * th) / std::sin(0.5 * th);
    const Point  u = rot(0.5 * (t - 1.0) * th);
    return {a.x + len * u.x, a.y + len * u.y};
}

// The checks of one curve. smoothAt: the curve is smooth at every point but these (the parameters of corners).
CurveFit examine(const Spline& s, double tol, const std::vector<Point>& corners = {})
{
    CurveOptions o;
    o.tol = tol;
    o.smooth = g_smooth;
    const CurveFit f = fitCurve(s, o);
    if (!CHECK(f.status == Status::Ok && !f.path.empty()))
        return f;
    const std::size_t segs = f.path.segmentCount();
    CHECK(f.lines + f.arcs == static_cast<long>(segs));
    if (g_smooth) {
        ++g.curves;
        g.segments += static_cast<long>(segs);
    } else {
        ++g.freeCurves;
        g.freeSegments += static_cast<long>(segs);
        o.smooth = true;
        g.smoothSegments += static_cast<long>(fitCurve(s, o).path.segmentCount());
    }
    std::vector<double> U = s.knots;
    const int           p = s.degree, n = static_cast<int>(s.points.size());
    const double        a = U.empty() ? 0.0 : U[ix(p)], b = U.empty() ? 1.0 : U[ix(n)];

    // CV1
    const Point c0 = evalSpline(s, a), c1 = evalSpline(s, b);
    CHECK(std::hypot(f.path.v.front().p.x - c0.x, f.path.v.front().p.y - c0.y) <= 1e-9 * (1.0 + std::fabs(c0.x) + std::fabs(c0.y)));
    const Point last = f.path.closed ? f.path.v.front().p : f.path.v.back().p;
    CHECK(std::hypot(last.x - c1.x, last.y - c1.y) <= 1e-9 * (1.0 + std::fabs(c1.x) + std::fabs(c1.y)));
    CHECK(f.path.closed == (c0.x == c1.x && c0.y == c1.y) || std::hypot(c0.x - c1.x, c0.y - c1.y) > 0.0);

    // A fine polyline of the curve, its pieces short against tol.
    std::vector<Point> fine;
    const int          m = 20000;
    for (int i = 0; i <= m; ++i)
        fine.push_back(evalSpline(s, a + (b - a) * i / m));

    // CV2: curve to path.
    double        worst = 0.0;
    const Locator loc(Paths{f.path});
    for (const Point& q : fine)
        worst = std::max(worst, loc.nearest(q).distance);
    g.curveToPath = std::max(g.curveToPath, worst / tol);
    CHECK_MSG(worst <= tol * (1.0 + 1e-9), "curve to path " + std::to_string(worst / tol) + " tol");

    // CV3: path to curve. The nearest piece of the polyline, then the nearest point of the curve over the two pieces
    // about it (golden section).
    Grid grid;
    grid.pts = fine;
    grid.build();
    double back = 0.0;
    for (std::size_t k = 0; k < segs; ++k)
        for (int i = 0; i <= 16; ++i) {
            const Point q = onSegment(f.path, k, i / 16.0);
            const int   j = nearestPiece(grid, q);
            double      lo = a + (b - a) * std::max(0, j - 1) / m, hi = a + (b - a) * std::min(m, j + 2) / m;
            const auto  dist = [&](double u) { const Point c = evalSpline(s, u); return std::hypot(c.x - q.x, c.y - q.y); };
            {                                       // the distance need not have one minimum there: scan first
                const double l0 = lo, step = (hi - lo) / 64;
                double       best = 1e300;
                for (int z = 0; z <= 64; ++z)
                    if (const double dz = dist(l0 + step * z); dz < best) {
                        best = dz;
                        lo = std::max(l0, l0 + step * (z - 1));
                        hi = std::min(l0 + step * 64, l0 + step * (z + 1));
                    }
            }
            const double gr = 0.5 * (std::sqrt(5.0) - 1.0);
            double       u1 = hi - gr * (hi - lo), u2 = lo + gr * (hi - lo), d1 = dist(u1), d2 = dist(u2);
            for (int it = 0; it < 60; ++it) {
                if (d1 < d2) {
                    hi = u2; u2 = u1; d2 = d1; u1 = hi - gr * (hi - lo); d1 = dist(u1);
                } else {
                    lo = u1; u1 = u2; d1 = d2; u2 = lo + gr * (hi - lo); d2 = dist(u2);
                }
            }
            const double d = std::min({d1, d2, segDistance(q, fine[ix(j)], fine[ix(j + 1)])});
            back = std::max(back, d);
        }
    g.pathToCurve = std::max(g.pathToCurve, back / tol);
    CHECK_MSG(back <= tol * (1.0 + 1e-9), "path to curve " + std::to_string(back / tol) + " tol");

    // CV4
    for (std::size_t k = 0; g_smooth && k + 1 < segs + (f.path.closed ? 1 : 0); ++k) {
        const std::size_t next = (k + 1) % segs;
        Point             tin, tout;
        onSegment(f.path, k, 1.0, &tin);
        onSegment(f.path, next, 0.0, &tout);
        const Point at = f.path.start(next);
        bool        corner = false;
        for (const Point& c : corners)
            corner |= std::hypot(c.x - at.x, c.y - at.y) <= 1e-9 * (1.0 + std::fabs(c.x) + std::fabs(c.y));
        if (corner)
            continue;
        const double turn = std::fabs(std::atan2(tin.x * tout.y - tin.y * tout.x, tin.x * tout.x + tin.y * tout.y));
        g.turn = std::max(g.turn, turn);
        CHECK_MSG(turn <= 1e-6, "turn " + std::to_string(turn));
    }
    return f;
}

Spline bezier(std::vector<Point> pts)
{
    Spline s;
    s.degree = static_cast<int>(pts.size()) - 1;
    s.points = std::move(pts);
    return s;
}

void tFixed()
{
    setContext("fixed");
    // S curve, loop, cusp, nearly straight, straight.
    examine(bezier({{0, 0}, {40, 60}, {60, -60}, {100, 0}}), 0.01);
    examine(bezier({{0, 0}, {120, 80}, {-20, 80}, {100, 0}}), 0.01);
    examine(bezier({{0, 0}, {100, 50}, {0, 50}, {100, 0}}), 0.01, {{50, 37.5}});   // a cusp
    examine(bezier({{0, 0}, {30, 0.001}, {60, -0.001}, {100, 0}}), 0.01);
    const CurveFit line = examine(bezier({{0, 0}, {30, 30}, {60, 60}, {100, 100}}), 0.001);
    CHECK(line.lines == 1 && line.arcs == 0);                        // CV5
    // A quadratic outline (a font's 'o', two quadratic pieces each way).
    examine(bezier({{0, 0}, {50, 80}, {100, 0}}), 0.005);
    // The exact circle: rational quadratic quarter arcs give arcs of radius 10 about the origin.
    Spline c = ellipseArc({0, 0}, {10, 0}, 1.0, 0.0, 2.0 * kPi);
    const CurveFit circ = examine(c, 1e-6);
    CHECK(circ.path.closed && circ.lines == 0);
    for (std::size_t k = 0; k < circ.path.segmentCount(); ++k) {
        ArcInfo arc;
        if (CHECK(arcOf(circ.path, k, arc)))
            CHECK(std::fabs(arc.radius - 10.0) <= 1e-9 && std::hypot(arc.centre.x, arc.centre.y) <= 1e-9);
    }
    // Ellipses: flat to round, partial and whole, at an angle.
    for (const double ratio : {0.01, 0.1, 0.5, 0.9})
        for (const double tol : {1e-2, 1e-4}) {
            examine(ellipseArc({5, -3}, {30, 12}, ratio, 0.3, 2.0), tol);
            examine(ellipseArc({5, -3}, {30, 12}, ratio, 0.0, 2.0 * kPi), tol);
        }
    // A corner: a clamped cubic B-spline with a triple interior knot.
    Spline k;
    k.degree = 3;
    k.points = {{0, 0}, {10, 20}, {20, 20}, {30, 0}, {40, 20}, {50, 20}, {60, 0}};
    k.knots = {0, 0, 0, 0, 1, 1, 1, 2, 2, 2, 2};
    examine(k, 0.01, {{30, 0}});
    setContext("");
}

void tScaleRepeat()
{
    setContext("scale");
    const Spline s = bezier({{0, 0}, {40, 60}, {60, -60}, {100, 0}});
    CurveOptions o;
    o.tol = 0.01;
    const CurveFit f = fitCurve(s, o), again = fitCurve(s, o);
    for (const int e : {-20, 7, 40}) {
        Spline t = s;
        for (Point& p : t.points)
            p = {std::ldexp(p.x, e), std::ldexp(p.y, e)};
        CurveOptions oe = o;
        oe.tol = std::ldexp(o.tol, e);
        const CurveFit h = fitCurve(t, oe);
        bool same = h.path.v.size() == f.path.v.size();
        for (std::size_t i = 0; same && i < f.path.v.size(); ++i)
            same = h.path.v[i].p.x == std::ldexp(f.path.v[i].p.x, e) && h.path.v[i].p.y == std::ldexp(f.path.v[i].p.y, e) &&
                   h.path.v[i].bulge == f.path.v[i].bulge;
        CHECK_MSG(same, "scale 2^" + std::to_string(e));
    }
    bool same = again.path.v.size() == f.path.v.size();
    for (std::size_t i = 0; same && i < f.path.v.size(); ++i)
        same = again.path.v[i].p.x == f.path.v[i].p.x && again.path.v[i].p.y == f.path.v[i].p.y &&
               again.path.v[i].bulge == f.path.v[i].bulge;
    CHECK(same);
    setContext("");
}

void tOutcomes()
{
    setContext("outcomes");
    const Spline good = bezier({{0, 0}, {1, 1}, {2, 0}});
    const auto   reason = [](Spline s, double tol) {
        CurveOptions o;
        o.tol = tol;
        const CurveFit f = fitCurve(s, o);
        CHECK((f.status == Status::Ok) == (f.reason == CurveReason::None));
        CHECK(f.status == Status::Ok || f.path.empty());
        return f.reason;
    };
    CHECK(reason(good, 0.0) == CurveReason::OutsideDomain);
    CHECK(reason(good, std::nan("")) == CurveReason::OutsideDomain);
    Spline s = good;
    s.points[1].x = std::nan("");
    CHECK(reason(s, 0.1) == CurveReason::OutsideDomain);
    s = good;
    s.points[1].x = 1e300;
    CHECK(reason(s, 0.1) == CurveReason::OutsideDomain);
    s = good;
    s.weights = {1, -1, 1};
    CHECK(reason(s, 0.1) == CurveReason::OutsideDomain);
    s = good;
    s.weights = {1, 1};
    CHECK(reason(s, 0.1) == CurveReason::BadSpline);
    s = good;
    s.degree = 0;
    CHECK(reason(s, 0.1) == CurveReason::BadSpline);
    s = good;
    s.degree = 3;
    CHECK(reason(s, 0.1) == CurveReason::BadSpline);
    s = good;
    s.knots = {0, 0, 0, 1, 1};
    CHECK(reason(s, 0.1) == CurveReason::BadSpline);
    s.knots = {0, 0, 1, 0, 1, 1};
    CHECK(reason(s, 0.1) == CurveReason::BadSpline);
    s.knots = {0, 0, 0, 0, 0, 0};
    CHECK(reason(s, 0.1) == CurveReason::BadSpline);
    s = bezier({{0, 0}, {1, 1}, {2, 0}, {3, 1}, {4, 0}, {5, 1}});
    s.degree = 2;
    s.knots = {0, 0, 0, 1, 1, 1, 2, 2, 2};                 // an inner knot three times on degree 2: a jump
    CHECK(reason(s, 0.1) == CurveReason::BadSpline);
    CurveOptions o;
    o.tol = 1e-9;
    o.maxSegments = 3;
    CHECK(fitCurve(bezier({{0, 0}, {40, 60}, {60, -60}, {100, 0}}), o).reason == CurveReason::WorkLimit);
    CHECK(std::string(reasonText(CurveReason::WorkLimit)).size() > 0);
    // Degenerate: an ellipse without an axis or of ratio 0, a spline of one point.
    CHECK(reason(ellipseArc({1, 1}, {0, 0}, 0.5, 0, 1), 0.1) == CurveReason::BadSpline);
    CHECK(reason(ellipseArc({1, 1}, {3, 0}, 0.0, 0, 1), 0.1) == CurveReason::BadSpline);
    CHECK(reason(ellipseArc({1, 1}, {3, 0}, -1.0, 0, 1), 0.1) == CurveReason::BadSpline);
    CHECK(reason(bezier({{2, 3}, {2, 3}, {2, 3}, {2, 3}}), 0.1) == CurveReason::BadSpline);
    CHECK(splineThrough({{1, 1}}).points.empty() && splineThrough({{1, 1}, {1, 1}}).points.empty());
    CHECK(splineThrough({{1, 1}, {std::nan(""), 2}}).points.empty());
    setContext("");
}

// CV9
void tThrough(Rng& rng)
{
    for (int c = 0; c < 40; ++c) {
        setContext("through " + std::to_string(c));
        std::vector<Point> pts;
        const int          n = 2 + c % 12;
        double             x = 0.0;
        for (int i = 0; i < n; ++i) {
            x += rng.uniform(2.0, 20.0);
            pts.push_back({x, rng.uniform(-15.0, 15.0)});
        }
        const FitKnots spacing = c % 3 == 0 ? FitKnots::Chord : c % 3 == 1 ? FitKnots::SqrtChord : FitKnots::Uniform;
        Point          t0, t1;
        if (c % 2) {
            const double a = rng.uniform(-1.2, 1.2), b = rng.uniform(-1.2, 1.2);
            t0 = {std::cos(a), std::sin(a)};
            t1 = {std::cos(b), std::sin(b)};
        }
        const Spline s = splineThrough(pts, t0, t1, spacing);
        if (!CHECK(s.degree == 3 && s.points.size() == pts.size() + 2 && s.knots.size() == pts.size() + 6))
            continue;
        for (std::size_t k = 0; k < pts.size(); ++k) {
            const Point q = evalSpline(s, s.knots[k + 3]);
            CHECK(std::hypot(q.x - pts[k].x, q.y - pts[k].y) <= 1e-9 * (1.0 + std::fabs(pts[k].x) + std::fabs(pts[k].y)));
        }
        if (c % 2) {                                    // the first and last legs of the control polygon lie along the tangents
            const Point  a = {s.points[1].x - s.points[0].x, s.points[1].y - s.points[0].y};
            const Point  b = {s.points[s.points.size() - 1].x - s.points[s.points.size() - 2].x,
                              s.points[s.points.size() - 1].y - s.points[s.points.size() - 2].y};
            CHECK(std::fabs(a.x * t0.y - a.y * t0.x) <= 1e-9 * std::hypot(a.x, a.y) && a.x * t0.x + a.y * t0.y > 0.0);
            CHECK(std::fabs(b.x * t1.y - b.y * t1.x) <= 1e-9 * std::hypot(b.x, b.y) && b.x * t1.x + b.y * t1.y > 0.0);
        }
        examine(s, 0.01);
    }
    setContext("");
}

void tRandom(std::uint64_t seed, long count)
{
    Rng rng(seed);
    for (long c = 0; c < count; ++c) {
        setContext("random " + std::to_string(c));
        Spline s;
        s.degree = 1 + static_cast<int>(rng.uniform(0.0, 5.0));
        s.degree = std::min(s.degree, 5);
        const int n = s.degree + 1 + static_cast<int>(rng.uniform(0.0, 8.0));
        for (int i = 0; i < n; ++i)
            s.points.push_back({rng.uniform(-50.0, 50.0), rng.uniform(-50.0, 50.0)});
        if (rng.uniform(0.0, 1.0) < 0.5)
            for (int i = 0; i < n; ++i)
                s.weights.push_back(std::exp(rng.uniform(-1.5, 1.5)));
        const bool clamped = rng.uniform(0.0, 1.0) < 0.6;
        double     u = 0.0;
        for (int i = 0; i < n + s.degree + 1; ++i) {
            if (clamped && (i <= s.degree || i >= n))
                s.knots.push_back(i <= s.degree ? 0.0 : u + 1.0);
            else {
                const bool repeat = rng.uniform(0.0, 1.0) < 0.15 && !s.knots.empty() &&
                                    std::count(s.knots.begin(), s.knots.end(), u) < s.degree;
                u += repeat ? 0.0 : rng.uniform(0.2, 1.5);
                s.knots.push_back(u);
            }
            u = s.knots.back();
        }
        if (!(s.knots[ix(s.degree)] < s.knots[ix(n)]))
            continue;
        // Corners where an interior knot reaches the degree: skip the tangent check at those points.
        std::vector<Point> corners;
        for (int i = s.degree + 1; i < n; ++i)
            if (std::count(s.knots.begin(), s.knots.end(), s.knots[ix(i)]) >= s.degree)
                corners.push_back(evalSpline(s, s.knots[ix(i)]));
        if (s.degree == 1)
            for (int i = s.degree; i <= n; ++i)
                corners.push_back(evalSpline(s, s.knots[ix(i)]));
        examine(s, std::pow(10.0, rng.uniform(-4.0, -1.0)), corners);
    }
    setContext("");
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 20261221, 150);
    tFixed();
    tScaleRepeat();
    tOutcomes();
    Rng through(20261223);
    tThrough(through);
    tRandom(args.seed, args.count);
    std::printf("%ld curves, %ld segments\n", g.curves, g.segments);
    // CV10
    g_smooth = false;
    {
        setContext("polyline along an arc");
        Spline s;
        s.degree = 1;
        for (int i = 0; i <= 1000; ++i)
            s.points.push_back({50.0 * std::cos(1.2 * i / 1000), 50.0 * std::sin(1.2 * i / 1000)});
        for (int i = 0; i <= 1002; ++i)
            s.knots.push_back(std::clamp(i - 1, 0, 1000));
        const CurveFit f = examine(s, 0.01);
        CHECK_MSG(f.arcs == 1 && f.lines == 0, std::to_string(f.lines) + " lines, " + std::to_string(f.arcs) + " arcs");
        setContext("");
    }
    Rng again(20261223);
    tThrough(again);
    tRandom(args.seed, args.count);
    std::printf("smooth = false: %ld curves, %ld segments, against %ld smooth (%.1f %%)\n", g.freeCurves, g.freeSegments,
                g.smoothSegments, 100.0 * static_cast<double>(g.freeSegments) / static_cast<double>(g.smoothSegments));
    CHECK(g.freeSegments < g.smoothSegments);
    GUARANTEE("CV2 curve to path, tolerances", g.curveToPath, 1.0);
    GUARANTEE("CV3 path to curve, tolerances", g.pathToCurve, 1.0);
    GUARANTEE("CV4 turn at a smooth vertex, radians", g.turn, 1e-6);
    return finish();
}
