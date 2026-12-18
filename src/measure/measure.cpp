// CamClip v1. SPDX-License-Identifier: MIT
//
// Measures of a path: area, length, bounds, shape tests, positions by
// arc length. All are linear scans over the segments, except isConvex, which sorts the points
// for their hull (O(n log n)).

#include "camclip/measure.h"

#include <algorithm>
#include <cmath>
#include <vector>

#include "camclip/options.h"
#include "core/pathops.h"
#include "geom/arcmath.h"
#include "geom/curve.h"
#include "core/fpenv.h"

namespace camclip {

using detail::Seg;
using detail::segOf;

// Every entry point refuses input outside the domain (options.h) with
// the result of the empty path.

double area(const Path& closedPath)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!inDomain(closedPath))
        return 0.0;
    return detail::pathArea(closedPath);
}

double length(const Path& path)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!inDomain(path))
        return 0.0;
    return detail::pathLength(path);
}

Box bounds(const Path& path)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!inDomain(path))
        return Box();
    return detail::pathBoundsExact(path);
}

Box bounds(const Paths& paths)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    Box box;
    if (!inDomain(paths))
        return box;
    for (const Path& p : paths)
        detail::extendBox(box, detail::pathBoundsExact(p));
    return box;
}

namespace {

// The shape tests below are invariant under scaling by a power of two (which is exact, and
// scales the automatic tolerance with the path). For a path whose largest coordinate is
// outside 2^+-400 they are made on a copy scaled to a largest coordinate near 1, so that
// the squares in areas, distances and sagittas neither overflow nor underflow. The exponent
// of the scale is returned, 0 when the path is used as it is.
int unitExponent(const Path& path)
{
    double m = 0.0;
    for (const Vertex& vx : path.v)
        m = std::fmax(m, std::fmax(std::fabs(vx.p.x), std::fabs(vx.p.y)));
    if (!(m > 0.0) || !std::isfinite(m))
        return 0;
    const int e = std::ilogb(m);
    return (e > 400 || e < -400) ? e : 0;
}

Path scaledBy(const Path& path, int e)
{
    Path out = path;
    for (Vertex& vx : out.v)
        vx.p = detail::pt(std::scalbn(vx.p.x, e), std::scalbn(vx.p.y, e));
    return out;
}


bool isCircleAtUnit(const Path& closedPath, Point* centre, double* radius);
bool isConvexAtUnit(const Path& closedPath);

} // namespace

bool isCounterClockwise(const Path& closedPath)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!inDomain(closedPath))
        return false;
    return detail::pathOrientation(closedPath) > 0;
}

Path orientedCounterClockwise(const Path& closedPath)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!inDomain(closedPath))
        return Path();
    return detail::pathOrientation(closedPath) < 0 ? detail::reversedPath(closedPath) : closedPath;
}

bool isCircle(const Path& closedPath, Point* centre, double* radius)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!inDomain(closedPath))
        return false;
    const int e = unitExponent(closedPath);
    if (e == 0)
        return isCircleAtUnit(closedPath, centre, radius);
    Point c;
    double r = 0.0;
    if (!isCircleAtUnit(scaledBy(closedPath, -e), &c, &r))
        return false;
    if (centre)
        *centre = detail::pt(std::scalbn(c.x, e), std::scalbn(c.y, e));
    if (radius)
        *radius = std::scalbn(r, e);
    return true;
}

bool isConvex(const Path& closedPath)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!inDomain(closedPath))
        return false;
    const int e = unitExponent(closedPath);
    return isConvexAtUnit(e == 0 ? closedPath : scaledBy(closedPath, -e));
}

namespace {

// A circle is a closed path of arcs that all turn the same way, lie on one circle and make
// one turn. "On one circle" is a distance: every vertex and every arc middle is within the
// automatic tolerance of the circle of the segment with the largest sagitta. A closed path
// of such arcs turns a whole number of times, so "one turn" needs no fine comparison.
bool isCircleAtUnit(const Path& closedPath, Point* centre, double* radius)
{
    const std::size_t n = closedPath.v.size();
    if (!closedPath.closed || n < 2)
        return false;
    std::size_t ref = 0;
    double refSagitta = -1.0;
    double turn = 0.0;
    const double sign = closedPath.v[0].bulge;
    for (std::size_t i = 0; i < n; ++i) {
        const Seg s = segOf(closedPath, i);
        if (s.bulge == 0.0 || !std::isfinite(s.bulge) || (s.bulge > 0.0) != (sign > 0.0) ||
            detail::same(s.a, s.b))
            return false;
        turn += std::fabs(detail::sweepOfBulge(s.bulge));
        const double sagitta = detail::arcSagitta(s.a, s.b, std::fabs(s.bulge) > 1.0 ? 1.0 : s.bulge);
        if (sagitta > refSagitta) {
            refSagitta = sagitta;
            ref = i;
        }
    }
    if (!(turn < 9.0))                           // 2 pi, not 4 pi or more
        return false;
    const Seg r = segOf(closedPath, ref);
    const detail::Curve cv = detail::makeCurve(r.a, r.b, r.bulge);
    const double eps = tolerance(detail::pathBounds(closedPath));
    for (std::size_t i = 0; i < n; ++i) {
        const Seg s = segOf(closedPath, i);
        if (std::fabs(detail::sd(cv, s.a)) > eps ||
            std::fabs(detail::sd(cv, detail::arcApex(s.a, s.b, s.bulge))) > eps)
            return false;
    }
    if (centre)
        *centre = cv.c;
    if (radius)
        *radius = cv.r;
    return true;
}

// The sign of the turn a -> b -> c: +1 left, -1 right, 0 on one line. Exact for every finite
// a, b, c. The products are formed in doubles and their difference decides where it is larger
// than its rounding (the bound of Shewchuk's orient2d, (3 + 16 u) u of |l| + |r|, taken as
// 2^-50, and 2^-1000 for the products that land under the normal doubles, each off by at most
// 2^-1075; the coordinates here are under 2^401, so nothing overflows). Elsewhere the sign is
// that of the exact area of the triangle (pathOrientation, an exact integer sum).
int turnSign(Point a, Point b, Point c)
{
    const double l = (a.x - c.x) * (b.y - c.y);
    const double r = (a.y - c.y) * (b.x - c.x);
    const double det = l - r;
    const double bound = 0x1p-50 * (std::fabs(l) + std::fabs(r)) + 0x1p-1000;
    if (det > bound)
        return 1;
    if (det < -bound)
        return -1;
    Path t;
    t.closed = true;
    t.v.resize(3);
    t.v[0].p = a;
    t.v[1].p = b;
    t.v[2].p = c;
    return detail::pathOrientation(t);
}

// The corners of the convex hull of the points, counter-clockwise, without points on its
// edges (Andrew's monotone chain on the exact turnSign). One point for points all equal, two
// for points all on one line.
std::vector<Point> hullCorners(std::vector<Point> pts)
{
    std::sort(pts.begin(), pts.end(), detail::lexLess);
    pts.erase(std::unique(pts.begin(), pts.end(), detail::same), pts.end());
    if (pts.size() < 3)
        return pts;
    std::vector<Point> h(2 * pts.size());
    std::size_t k = 0;
    for (std::size_t i = 0; i < pts.size(); ++i) {
        while (k >= 2 && turnSign(h[k - 2], h[k - 1], pts[i]) <= 0)
            --k;
        h[k++] = pts[i];
    }
    for (std::size_t i = pts.size() - 1, lower = k + 1; i-- > 0;) {
        while (k >= lower && turnSign(h[k - 2], h[k - 1], pts[i]) <= 0)
            --k;
        h[k++] = pts[i];
    }
    h.resize(k - 1);                             // the first point closes the chain
    return h;
}

// Whether points in order stay within delta of the segment u -> v in that order, that is,
// whether the polygonal path u, p_1, ..., p_m, v is within Frechet distance delta of the
// segment. The positions along the segment within delta of a point form an interval; a
// monotone choice of positions exists exactly when choosing in each interval the smallest
// position not below the previous choice never leaves the interval (and between two points
// so placed the distance stays within delta, as it is convex along the two pieces).
class EdgeFollow {
public:
    EdgeFollow(Point u, Point v, double delta) : m_u(u), m_delta(delta)
    {
        const Point d = detail::sub(v, u);
        const int e = std::ilogb(std::fmax(std::fabs(d.x), std::fabs(d.y)));
        const Point ds = detail::pt(std::scalbn(d.x, -e), std::scalbn(d.y, -e));   // exact
        m_dir = detail::mul(ds, 1.0 / detail::norm(ds));
        m_len = detail::norm(d);
    }
    bool add(Point p)
    {
        const Point w = detail::sub(p, m_u);
        const double off = std::fabs(detail::cross(m_dir, w));
        if (!(off <= m_delta))
            return false;
        const double along = detail::dot(m_dir, w);
        const double half = std::sqrt((m_delta - off) * (m_delta + off));
        const double lo = std::fmax(along - half, 0.0), hi = std::fmin(along + half, m_len);
        m_at = std::fmax(m_at, lo);
        return m_at <= hi;
    }

private:
    Point  m_u, m_dir;
    double m_delta, m_len = 0.0, m_at = 0.0;
};

// The polygon that stands for the loop in the hull test. A line is itself. An arc whose
// sagitta is under eps is its chord (within eps of it). Any other arc bulges outwards (the
// caller refused the others) and is cut into k <= 4 pieces of at most a quarter turn each;
// a piece P -> R stands as the two tangents at its ends, P -> T -> R, T where they meet,
// (c / 2) tan(sigma / 2) from the chord middle on the side of the arc. The polygon turns where
// the loop turns, by the same amounts (a corner as it is, the sweep of a piece at its T), so
// the loop is convex exactly when this polygon is.
std::vector<Point> hullPolygon(const Path& loop, double s, double eps)
{
    std::vector<Point> q;
    auto put = [&q](Point p) {
        if (q.empty() || !detail::same(q.back(), p))
            q.push_back(p);
    };
    const std::size_t n = loop.v.size();
    for (std::size_t i = 0; i < n; ++i) {
        const Seg g = segOf(loop, i);
        if (detail::same(g.a, g.b))
            continue;
        put(g.a);
        if (g.bulge == 0.0 || !(g.bulge * s > 0.0) || detail::arcSagitta(g.a, g.b, g.bulge) < eps)
            continue;
        const double ab = std::fabs(g.bulge);
        const int k = ab <= 0.41421356237309503 ? 1 : ab <= 1.0 ? 2 : ab <= 2.414213562373095 ? 3 : 4;
        const double pb = k == 1 ? g.bulge : detail::partBulge(g.bulge, 1.0 / k);
        Point from = g.a;
        for (int j = 1; j <= k; ++j) {
            const Point to = j == k ? g.b : detail::pointOnSeg(g.a, g.b, g.bulge, static_cast<double>(j) / k);
            const Point m = detail::pt(0.5 * (from.x + to.x), 0.5 * (from.y + to.y));
            const Point apex = detail::arcApex(from, to, pb);
            const double f = 2.0 / ((1.0 - pb) * (1.0 + pb));
            put(detail::add(m, detail::mul(detail::sub(apex, m), f)));
            if (j < k)
                put(to);
            from = to;
        }
    }
    while (q.size() > 1 && detail::same(q.front(), q.back()))
        q.pop_back();
    return q;
}

// Whether the points stay within delta of the segment u -> v in order (EdgeFollow).
bool followsEdge(Point u, Point v, const std::vector<Point>& pts, double delta)
{
    EdgeFollow edge(u, v, delta);
    for (const Point& p : pts)
        if (!edge.add(p))
            return false;
    return true;
}

// One walk round q from the first time it meets hull corner r (h in the order of the loop).
// The corners where a stretch of q ends, the anchors, are corners of the hull met in their
// order round it, starting and ending at r; a corner met behind the last anchor, or a point
// that is no corner, belongs to the stretch, and a corner met ahead of it ends the stretch
// (corners passed over are left out of the target). Every stretch must stay within delta of
// the edge between its two anchors, in order. The anchors are corners of a convex polygon in
// order round it, so they make a convex polygon C' (two anchors: a segment there and back),
// and q is then within Frechet distance delta of C' traversed once.
template <class CornerOf>
bool walkFrom(const std::vector<Point>& q, const std::vector<Point>& h, std::size_t r, CornerOf cornerOf,
              double delta)
{
    const std::size_t m = q.size(), k = h.size();
    std::size_t start = m;
    for (std::size_t i = 0; i < m && start == m; ++i)
        if (cornerOf(q[i]) == r)
            start = i;
    if (start == m)
        return false;
    std::size_t at = 0;                          // the last anchor, counted from r
    std::vector<Point> stretch;
    for (std::size_t step = 1; step < m; ++step) {
        const Point p = q[(start + step) % m];
        const std::size_t c = cornerOf(p);
        const std::size_t rel = c == k ? 0 : (c + k - r) % k;
        if (rel > at) {
            if (!followsEdge(h[(r + at) % k], p, stretch, delta))
                return false;
            at = rel;
            stretch.clear();
        } else {
            stretch.push_back(p);
        }
    }
    return at > 0 && followsEdge(h[(r + at) % k], h[r], stretch, delta);
}

// The loop follows the boundary of a convex polygon once round, the way s, within eps: the
// polygon of hullPolygon is within Frechet distance eps of a convex polygon whose corners
// are corners of its hull, in their order (walkFrom). Corners of the hull closer together
// than the rounding of the input may be met in either order (a fillet whose chord is a few
// units of the last place, turned), so a corner passed over is not a refusal, and the walk
// is tried from each corner within 2 eps of the one farthest from its neighbours.
bool followsHull(const Path& loop, double s, double eps)
{
    const std::vector<Point> q = hullPolygon(loop, s, eps);
    std::vector<Point> h = hullCorners(q);
    const std::size_t k = h.size();
    if (k < 2)
        return false;
    if (s < 0.0)
        std::reverse(h.begin(), h.end());
    // The hull corner each point of q is, or k.
    std::vector<Point> sorted = h;
    std::sort(sorted.begin(), sorted.end(), detail::lexLess);
    std::vector<std::size_t> rank(k);
    for (std::size_t j = 0; j < k; ++j)
        rank[static_cast<std::size_t>(std::lower_bound(sorted.begin(), sorted.end(), h[j], detail::lexLess)
                                      - sorted.begin())] = j;
    auto cornerOf = [&](Point p) {
        const auto it = std::lower_bound(sorted.begin(), sorted.end(), p, detail::lexLess);
        return it != sorted.end() && detail::same(*it, p) ? rank[static_cast<std::size_t>(it - sorted.begin())] : k;
    };
    std::size_t r0 = 0;
    double best = -1.0;
    for (std::size_t j = 0; j < k; ++j) {
        const double gap = std::fmin(detail::dist(h[j], h[(j + k - 1) % k]), detail::dist(h[j], h[(j + 1) % k]));
        if (gap > best) {
            best = gap;
            r0 = j;
        }
    }
    if (walkFrom(q, h, r0, cornerOf, eps))
        return true;
    for (std::size_t d = 1; d < k && detail::dist(h[r0], h[(r0 + d) % k]) <= 2.0 * eps; ++d)
        if (walkFrom(q, h, (r0 + d) % k, cornerOf, eps))
            return true;
    for (std::size_t d = 1; d < k && detail::dist(h[r0], h[(r0 + k - d) % k]) <= 2.0 * eps; ++d)
        if (walkFrom(q, h, (r0 + k - d) % k, cornerOf, eps))
            return true;
    return false;
}

// Convex, as a distance: no arc bulges inwards by
// the automatic tolerance eps or more, and the loop is within eps of a convex loop traversed
// once its own way (followsHull). The corners are not judged one at a time: a reflex corner
// cut into corners joined by sides under eps, or a figure-8 with one long thin fold, passes
// every test of one corner and of the whole turn read from the corners, and is far from
// convex.
bool isConvexAtUnit(const Path& closedPath)
{
    const std::size_t n = closedPath.v.size();
    if (!closedPath.closed || n < 2)
        return false;
    // The sign of the exact area, also where the area itself is below the doubles (a loop
    // 1e-30 by 1e-300).
    const int orientation = detail::pathOrientation(closedPath);
    if (orientation == 0)
        return false;
    const double s = orientation > 0 ? 1.0 : -1.0;
    const double eps = tolerance(detail::pathBounds(closedPath));
    for (std::size_t i = 0; i < n; ++i) {
        const Seg g = segOf(closedPath, i);
        if (!detail::same(g.a, g.b) && g.bulge * s < 0.0 && detail::arcSagitta(g.a, g.b, g.bulge) >= eps)
            return false;
    }
    return followsHull(closedPath, s, eps);
}

} // namespace

namespace {

// The segment that holds the given arc length and the fraction along it. The arc length is
// taken into [0, length of the path].
bool locate(const Path& path, double arcLength, std::size_t& seg, double& t)
{
    const std::size_t count = detail::segCount(path);
    if (count == 0)
        return false;
    double before = 0.0;
    for (std::size_t i = 0; i < count; ++i) {
        const Seg s = segOf(path, i);
        const double len = detail::segLength(s.a, s.b, s.bulge);
        if (arcLength <= before + len || i + 1 == count) {
            seg = i;
            t = len > 0.0 ? (arcLength - before) / len : 0.0;
            if (!(t > 0.0)) t = 0.0;
            if (t > 1.0) t = 1.0;
            return true;
        }
        before += len;
    }
    return false;
}

Vertex withBulge(const Vertex& vx, double bulge)
{
    Vertex out = vx;
    out.bulge = bulge;
    return out;
}

Vertex vertexAt(Point p, double bulge, const Tag& tag)
{
    Vertex out;
    out.p = p;
    out.bulge = bulge;
    out.tag = tag;
    return out;
}

// The bulge of the piece from..to of the arc s, the fraction frac of it, with from and to the
// stored points of the piece (one of them the point placed by pointOnSeg). The piece must lie
// on the circle of s, so its bulge is taken from its own chord c and the radius r of s where
// that is well conditioned: with x = c / (2 r) = sin(sigma / 2), sigma the sweep of the piece,
//
//   sigma under a quarter turn        tan(sigma / 4)   = x / (1 + sqrt(1 - x^2))
//   sigma over three quarters         tan(sigma / 4)   = (1 + sqrt(1 - x^2)) / x
//
// (in the second the gap 2 pi - sigma has sin(gap / 2) = x). A bulge from the fraction alone
// ignores where the placed point actually is: for a piece near a full turn its chord is small
// and the rounding of the point is a large part of it, which turned the circle of the piece
// by up to 1e-8 of its radius. Between a quarter and three quarters of a turn asin is the
// ill-conditioned one and the fraction gives the bulge (partBulge), to the last places.
double pieceBulge(const Seg& s, Point from, Point to, double frac)
{
    const double part = detail::partBulge(s.bulge, frac);
    const double sigma = frac * std::fabs(detail::sweepOfBulge(s.bulge));
    const bool small = sigma < 1.5707963267948966;
    const bool nearFull = sigma > 4.71238898038469;
    if (!small && !nearFull)
        return part;
    const double r = detail::arcRadius(s.a, s.b, s.bulge);
    const double x = 0.5 * (detail::dist(from, to) / r);
    if (!(x > 0.0) || !(x < 1.0) || !std::isfinite(r))
        return part;
    const double w = 1.0 + std::sqrt((1.0 - x) * (1.0 + x));
    const double b = small ? x / w : w / x;
    return s.bulge > 0.0 ? b : -b;
}

} // namespace

Point pointAt(const Path& path, double arcLength, Point* tangent)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    std::size_t seg = 0;
    double t = 0.0;
    if (!std::isfinite(arcLength) || !inDomain(path)) {
        if (tangent)
            *tangent = Point();
        return Point();
    }
    if (!locate(path, arcLength, seg, t)) {
        if (tangent)
            *tangent = Point();
        return path.v.empty() ? Point() : path.v[0].p;
    }
    const Seg s = segOf(path, seg);
    return detail::pointOnSeg(s.a, s.b, s.bulge, t, tangent);
}

std::size_t longestSegment(const Path& path, bool preferLines)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!inDomain(path))
        return 0;
    const std::size_t count = detail::segCount(path);
    std::size_t best = 0, bestLine = 0;
    double bestLen = -1.0, bestLineLen = 0.0;
    for (std::size_t i = 0; i < count; ++i) {
        const Seg s = segOf(path, i);
        const double len = detail::segLength(s.a, s.b, s.bulge);
        if (len > bestLen) {
            bestLen = len;
            best = i;
        }
        if (s.bulge == 0.0 && len > bestLineLen) {
            bestLineLen = len;
            bestLine = i;
        }
    }
    return preferLines && bestLineLen > 0.0 ? bestLine : best;
}

Path rotateStart(const Path& closedPath, std::size_t seg, double t)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!std::isfinite(t) || !inDomain(closedPath))
        return Path();
    const std::size_t n = closedPath.v.size();
    if (!closedPath.closed || n == 0 || seg >= n)
        return closedPath;
    const Seg s = segOf(closedPath, seg);
    if (!(t > 0.0) || detail::same(s.a, s.b))
        return detail::rotatedToVertex(closedPath, seg);
    if (t >= 1.0)
        return detail::rotatedToVertex(closedPath, (seg + 1) % n);
    const Vertex& cut = closedPath.v[seg];
    Path out;
    out.closed = true;
    out.v.reserve(n + 1);
    const Point p = detail::pointOnSeg(s.a, s.b, s.bulge, t);
    out.v.push_back(vertexAt(p, pieceBulge(s, p, s.b, 1.0 - t), cut.tag));
    for (std::size_t i = 1; i < n; ++i)
        out.v.push_back(closedPath.v[(seg + i) % n]);
    out.v.push_back(withBulge(cut, pieceBulge(s, s.a, p, t)));
    return out;
}

std::vector<Path> splitAt(const Path& path, double arcLength)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    std::vector<Path> out(2);
    if (!std::isfinite(arcLength) || !inDomain(path))
        return out;
    const std::size_t n = path.v.size();
    std::size_t seg = 0;
    double t = 0.0;
    if (!locate(path, arcLength, seg, t)) {
        out[1] = path;
        out[1].closed = false;
        return out;
    }
    const Seg s = segOf(path, seg);
    if (t >= 1.0 || (t > 0.0 && detail::same(s.a, s.b))) {
        ++seg;                                   // the end of a segment is the start of the next
        t = 0.0;
    }
    const bool atVertex = !(t > 0.0);
    Path& first = out[0];
    Path& second = out[1];
    if (path.closed) {
        // The path opened at the point: it starts and ends there.
        const std::size_t at = seg % n;
        if (atVertex) {
            for (std::size_t i = 0; i < n; ++i)
                second.v.push_back(path.v[(at + i) % n]);
            second.v.push_back(vertexAt(path.v[at].p, 0.0, Tag()));
        } else {
            const Vertex& cut = path.v[at];
            const Point p = detail::pointOnSeg(s.a, s.b, s.bulge, t);
            second.v.push_back(vertexAt(p, pieceBulge(s, p, s.b, 1.0 - t), cut.tag));
            for (std::size_t i = 1; i < n; ++i)
                second.v.push_back(path.v[(at + i) % n]);
            second.v.push_back(withBulge(cut, pieceBulge(s, s.a, p, t)));
            second.v.push_back(vertexAt(p, 0.0, Tag()));
        }
        return out;
    }
    if (atVertex) {
        // seg is a vertex index here, 0 .. n - 1.
        for (std::size_t i = 0; i < seg; ++i)
            first.v.push_back(path.v[i]);
        first.v.push_back(vertexAt(path.v[seg].p, 0.0, Tag()));
        for (std::size_t i = seg; i < n; ++i)
            second.v.push_back(path.v[i]);
        second.v.back().bulge = 0.0;
        return out;
    }
    const Vertex& cut = path.v[seg];
    const Point p = detail::pointOnSeg(s.a, s.b, s.bulge, t);
    for (std::size_t i = 0; i < seg; ++i)
        first.v.push_back(path.v[i]);
    first.v.push_back(withBulge(cut, pieceBulge(s, s.a, p, t)));
    first.v.push_back(vertexAt(p, 0.0, Tag()));
    second.v.push_back(vertexAt(p, pieceBulge(s, p, s.b, 1.0 - t), cut.tag));
    for (std::size_t i = seg + 1; i < n; ++i)
        second.v.push_back(path.v[i]);
    second.v.back().bulge = 0.0;
    return out;
}

} // namespace camclip
