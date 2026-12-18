// CamClip v1. SPDX-License-Identifier: MIT
//
// Point location: locate, windingNumber, and the segment decisions of
// locator_impl.h that every point query shares.

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstdlib>

#include "core/exactsign.h"
#include "core/pathops.h"
#include "geom/curve.h"
#include "geom/primdist.h"
#include "query/locator_impl.h"
#include "core/fpenv.h"

namespace camclip {
namespace detail {

namespace {

// ---- Exact orientation.

// x * y = hi + lo exactly (Dekker and Veltkamp; no fused multiply-add, -ffp-contract=off).
void twoProduct(double x, double y, double& hi, double& lo)
{
    hi = x * y;
    const double split = 134217729.0;            // 2^27 + 1
    const double cx = split * x, xh = cx - (cx - x), xl = x - xh;
    const double cy = split * y, yh = cy - (cy - y), yl = y - yh;
    const double err1 = hi - xh * yh;            // each step exact, in this order
    const double err2 = err1 - xl * yh;
    const double err3 = err2 - xh * yl;
    lo = xl * yl - err3;
}

// a + b = s + e exactly (Knuth).
void twoSum(double a, double b, double& s, double& e)
{
    s = a + b;
    const double bv = s - a;
    const double av = s - bv;
    e = (a - av) + (b - bv);
}

// An expansion of non-overlapping doubles in increasing magnitude, without zeros: the sign of
// the exact sum is the sign of its largest component.
struct Expansion {
    double e[16];
    int    n = 0;
    void add(double q)
    {
        int out = 0;
        for (int i = 0; i < n; ++i) {
            double s, err;
            twoSum(q, e[i], s, err);
            if (err != 0.0)
                e[out++] = err;
            q = s;
        }
        if (q != 0.0)
            e[out++] = q;
        n = out;
    }
    int sign() const
    {
        for (int i = n; i-- > 0;)
            if (e[i] != 0.0)
                return e[i] > 0.0 ? 1 : -1;
        return 0;
    }
};

void addProduct(Expansion& x, double a, double b, bool negate)
{
    double hi, lo;
    twoProduct(a, b, hi, lo);
    if (negate) {
        hi = -hi;
        lo = -lo;
    }
    x.add(lo);
    x.add(hi);
}

// The expansion is exact while no product, and no part of one, overflows or underflows: for
// coordinates of magnitude 0 or within [2^-480, 2^480] every product and every partial product
// of Dekker's split is a multiple of 2^-1064 below 2^962, and the split itself stays below
// 2^508.
bool expansionSafe(double v)
{
    const double m = std::fabs(v);
    return m == 0.0 || (m >= 0x1p-480 && m <= 0x1p+480);
}

// The orientation of (a, b, p + (delta, epsilon)), epsilon << delta << every coordinate
// difference: the exact orientation where it is not 0, then the first order terms.
int orientPerturbed(Point a, Point b, Point p)
{
    const int o = orientExact(a, b, p);
    if (o != 0)
        return o;
    // orient(a, b, p + (delta, epsilon)) = (b - a).x epsilon - (b - a).y delta.
    if (b.y != a.y)
        return b.y > a.y ? -1 : 1;
    if (b.x != a.x)
        return b.x > a.x ? 1 : -1;
    return 0;
}

// ---- Sizes beyond the doubles (as in geom/primdist.cpp).
//
// The coordinates are finite, but a chord can exceed DBL_MAX, and so can the radius of an arc
// of finite bulge over half a turn (about chord * |bulge| / 4; its middle is then not a
// double). The work is then scaled by the exponent of its size, formed from halved
// differences and from the exponents of chord and bulge, before any difference is taken.

constexpr int kNoExponent = -100000;     // the exponent of 0

Point scaledBy(Point q, int e)
{
    return pt(std::scalbn(q.x, e), std::scalbn(q.y, e));
}

// The exponent of the larger component of b - a, or kNoExponent for a == b.
// The whole difference is used where it is finite: halving first rounds a one-unit
// subnormal difference (2^-1074) to 0, and a == b was then reported for a != b.
int diffExponent(Point a, Point b)
{
    const double d = std::fmax(std::fabs(b.x - a.x), std::fabs(b.y - a.y));
    if (std::isfinite(d))
        return d > 0.0 ? std::ilogb(d) : kNoExponent;
    const double h = std::fmax(std::fabs(0.5 * b.x - 0.5 * a.x), std::fabs(0.5 * b.y - 0.5 * a.y));
    return std::ilogb(h) + 1;
}

// Everything below works in the turned frame, on the ray from p along +x.
Point turned(Point q)
{
    return pt(q.y, -q.x);
}

int lineWinding(Point a, Point b, Point p)
{
    const bool aBelow = a.y <= p.y, bBelow = b.y <= p.y;
    if (aBelow == bBelow)
        return 0;
    const int o = orientPerturbed(a, b, p);
    if (aBelow)
        return o > 0 ? 1 : 0;      // upwards: crossed right of p if p is on its left
    return o < 0 ? -1 : 0;         // downwards: crossed right of p if p is on its right
}

// Is p, given on the bulge side of the chord, in the lens of the arc of at most half a turn
// from a to b (a != b, bulge != 0)?
bool inLens(Point a, Point b, double bulge, Point p)
{
    // An arc of at most half a turn lies in the disc on its chord as diameter, and that disc
    // in the square of half side L about the middle of the chord, L the larger component of
    // the chord: a point outside the square is outside the lens. Inside it every quantity
    // below is of the size of L, and the work is done in units of L (a power of two, exact),
    // so that no product of two of them overflows or underflows at any coordinate scale.
    Point d = sub(b, a);
    const double L = std::fmax(std::fabs(d.x), std::fabs(d.y));
    const Point mid = pt(0.5 * a.x + 0.5 * b.x, 0.5 * a.y + 0.5 * b.y);
    if (!(std::fabs(p.x - mid.x) <= L && std::fabs(p.y - mid.y) <= L))
        return false;
    Point wa = sub(p, a), wb = sub(p, b);
    if (!(L < HUGE_VAL)) {
        // The chord is beyond the doubles: scale the points, then take the differences.
        const int e = diffExponent(a, b);
        const Point sa = scaledBy(a, -e), sb = scaledBy(b, -e), sp = scaledBy(p, -e);
        d = sub(sb, sa);
        wa = sub(sp, sa);
        wb = sub(sp, sb);
    } else if (!(L >= 0x1p-200 && L <= 0x1p+200)) {
        const int e = std::ilogb(L);
        d = pt(std::scalbn(d.x, -e), std::scalbn(d.y, -e));
        wa = pt(std::scalbn(wa.x, -e), std::scalbn(wa.y, -e));
        wb = pt(std::scalbn(wb.x, -e), std::scalbn(wb.y, -e));
    }
    if (!(dot(wa, d) > 0.0 && dot(wb, d) < 0.0))
        return false;              // outside the slab: outside the lens
    // The curve in the frame of a: sd looks only at p - a, which is wa.
    const Curve cv = makeCurve(pt(0.0, 0.0), d, bulge);
    // A curvature that underflows to 0 (a bulge of a few units of 2^-1074): the arc is its
    // chord to far below the doubles of the frame, and the sign of k below no longer tells the
    // side of its interior, so the lens is taken as empty (the chord decides). Without this
    // every point on the bulge side was counted in the lens.
    if (cv.k == 0.0)
        return false;
    const double s = sd(cv, wa);
    // sd is positive on the right of the curve: outside a counter-clockwise circle.
    return cv.k > 0.0 ? s < 0.0 : s > 0.0;
}

// A counter-clockwise arc bulges to the right of its chord: is the side of p (orientPerturbed
// or orientExact) the bulge side?
bool onBulgeSide(int side, double bulge)
{
    return bulge > 0.0 ? side < 0 : side > 0;
}

// An arc of at most half a turn, a != b, bulge != 0: its chord plus its lens.
int arcWinding(Point a, Point b, double bulge, Point p)
{
    int w = lineWinding(a, b, p);
    if (onBulgeSide(orientPerturbed(a, b, p), bulge) && inLens(a, b, bulge, p))
        w += bulge > 0.0 ? 1 : -1;
    return w;
}

// An arc over half a turn: its chord, exactly as a line, plus sign(bulge) if p is in the region
// between the chord and the arc. That region is the triangle of a, the middle m of the arc and
// b, and the lenses of the two halves on its sides a m and m b. Only the side of the chord a b
// must agree with the chord's own decision, and it is the same perturbed orientation. The rest
// is decided in the frame of a, where m is exact to the last place of the size of the arc: m
// in the coordinates would be rounded to their last place, which far from the origin is far
// above eps, and a point near m would be put on the wrong side of the arc. The inner chords
// a m and m b are each decided once, by one exact orientation of the same local doubles, for
// the lens and the triangle alike, so no point is counted twice or missed; the lens tests
// have the margin of the distance from the arc. Each lens is tested from its end of the arc
// (the half m b as b m, the same lens): from m, two radii away, p - m would be rounded to the
// last place of the radius, far above the distance of a point next to b when the arc is a
// near full circle of a large radius. inBox: p is in the box of the arc, which holds the
// region.
int majorArcWinding(Point a, Point b, double bulge, Point p, bool inBox)
{
    int w = lineWinding(a, b, p);
    if (!inBox)
        return w;
    const bool bulgeSide = onBulgeSide(orientPerturbed(a, b, p), bulge);
    const Point o = pt(0.0, 0.0);
    Point d = sub(b, a), q = sub(p, a);
    const double ab = std::fabs(bulge);
    const double chord = std::fmax(std::fabs(d.x), std::fabs(d.y));
    const double size = std::fmax(chord * (ab < 0x1p+100 ? ab : 0x1p+100), std::fmax(std::fabs(q.x), std::fabs(q.y)));
    if (!(size < HUGE_VAL) || !(chord * ab <= 0x1p+1000)) {
        // The chord, the distance of p or the radius is beyond the doubles (or so near them that
        // the middle of the arc, two radii from the chord, would be): scale by the exponent of
        // the size from its parts, then take the differences.
        const int c = diffExponent(a, b);
        const int e = std::max(c + std::ilogb(ab), diffExponent(a, p));
        d = sub(scaledBy(b, -e), scaledBy(a, -e));
        q = sub(scaledBy(p, -e), scaledBy(a, -e));
    } else if (!(size >= 0x1p-200 && size <= 0x1p+200) && size > 0.0) {
        const int e = std::ilogb(size);
        d = pt(std::scalbn(d.x, -e), std::scalbn(d.y, -e));
        q = pt(std::scalbn(q.x, -e), std::scalbn(q.y, -e));
    }
    const Point m = arcApex(o, d, bulge);
    const double half = halfBulge(bulge);
    const bool side1 = onBulgeSide(orientExact(o, m, q), half);
    const bool side2 = onBulgeSide(orientExact(m, d, q), half);
    const bool in = (side1 && inLens(o, m, half, q)) || (side2 && inLens(d, m, -half, q)) ||
                    (bulgeSide && !side1 && !side2);
    if (in)
        w += bulge > 0.0 ? 1 : -1;
    return w;
}

bool spans(const Box& box, double x)
{
    return box.xmin <= x && x <= box.xmax;
}

} // namespace

int orientExact(Point a, Point b, Point p)
{
    const double detLeft = (a.x - p.x) * (b.y - p.y);
    const double detRight = (a.y - p.y) * (b.x - p.x);
    const double det = detLeft - detRight;
    // Shewchuk's first error bound for this form, (3 + 16 u) u with u = 2^-53, which covers
    // relative rounding. A product that underflows is off by up to 2^-1075 absolutely instead
    // (a difference that underflows is exact), hence the absolute term. A product that
    // overflows makes det or bound infinite or NaN and the filter fails.
    const double bound = 3.3306690738754716e-16 * (std::fabs(detLeft) + std::fabs(detRight)) +
                         0x1p-1060;
    if (det > bound && det < HUGE_VAL)
        return 1;
    if (-det > bound && -det < HUGE_VAL)
        return -1;
    // ax by - ax py - px by - ay bx + ay px + py bx, every product exact.
    if (!(expansionSafe(a.x) && expansionSafe(a.y) && expansionSafe(b.x) && expansionSafe(b.y) &&
          expansionSafe(p.x) && expansionSafe(p.y))) {
        const double xs[6] = {a.x, a.x, p.x, a.y, a.y, p.y};
        const double ys[6] = {b.y, p.y, b.y, b.x, p.x, b.x};
        const int ss[6] = {1, -1, -1, -1, 1, 1};
        const int sh[6] = {0, 0, 0, 0, 0, 0};
        return productSumSign(xs, ys, ss, sh, 6);    // in integers (core/exactsign.h)
    }
    Expansion x;
    addProduct(x, a.x, b.y, false);
    addProduct(x, a.x, p.y, true);
    addProduct(x, p.x, b.y, true);
    addProduct(x, a.y, b.x, true);
    addProduct(x, a.y, p.x, false);
    addProduct(x, p.y, b.x, false);
    return x.sign();
}

int windingOf(const QuerySeg& s, const Box& box, Point p)
{
    if (!spans(box, p.x) || same(s.a, s.b))
        return 0;
    const Point a = turned(s.a), b = turned(s.b), q = turned(p);
    if (s.bulge == 0.0)
        return lineWinding(a, b, q);
    if (std::fabs(s.bulge) <= 1.0)
        return arcWinding(a, b, s.bulge, q);
    // Over half a turn. The box is that of the arc (widened), in the frame before the turn.
    return majorArcWinding(a, b, s.bulge, q, box.ymin <= p.y && p.y <= box.ymax);
}

void collectSegments(const Path& path, std::int32_t pathIndex, std::vector<QuerySeg>& out)
{
    const std::size_t n = segCount(path);
    if (n == 0 && path.v.size() == 1) {
        QuerySeg s;
        s.a = s.b = path.v[0].p;
        s.path = pathIndex;
        s.seg = 0;
        s.closed = false;
        out.push_back(s);
        return;
    }
    for (std::size_t i = 0; i < n; ++i) {
        const Seg g = segOf(path, i);
        QuerySeg s;
        s.a = g.a;
        s.b = g.b;
        s.bulge = g.bulge;
        s.path = pathIndex;
        s.seg = static_cast<std::int32_t>(i);
        s.closed = path.closed;
        out.push_back(s);
    }
}

void collectSegments(const Paths& paths, std::vector<QuerySeg>& out)
{
    for (std::size_t i = 0; i < paths.size(); ++i)
        collectSegments(paths[i], static_cast<std::int32_t>(i), out);
}

Box queryBox(const QuerySeg& s)
{
    Box b;
    if (s.bulge != 0.0 && !same(s.a, s.b)) {
        b = segBounds(s.a, s.b, s.bulge);
    } else {
        b.xmin = s.a.x < s.b.x ? s.a.x : s.b.x;
        b.xmax = s.a.x < s.b.x ? s.b.x : s.a.x;
        b.ymin = s.a.y < s.b.y ? s.a.y : s.b.y;
        b.ymax = s.a.y < s.b.y ? s.b.y : s.a.y;
    }
    // An arc whose radius is beyond the doubles has an infinite box. Every query point and
    // query box is finite, so the box is cut to the finite plane: the tree needs finite boxes,
    // and the distance from a finite point to the cut box is still never above its distance
    // to the segment (clamping a point of the box to the plane, a convex set holding the
    // query point, brings it no farther; boxtree.h).
    auto finite = [](double v) { return std::fmax(-DBL_MAX, std::fmin(DBL_MAX, v)); };
    b.xmin = finite(b.xmin);
    b.ymin = finite(b.ymin);
    b.xmax = finite(b.xmax);
    b.ymax = finite(b.ymax);
    double m = std::fabs(b.xmin);
    if (std::fabs(b.xmax) > m) m = std::fabs(b.xmax);
    if (std::fabs(b.ymin) > m) m = std::fabs(b.ymin);
    if (std::fabs(b.ymax) > m) m = std::fabs(b.ymax);
    const double w = m * 0x1p-40;
    b.xmin = finite(b.xmin - w);
    b.ymin = finite(b.ymin - w);
    b.xmax = finite(b.xmax + w);
    b.ymax = finite(b.ymax + w);
    return b;
}

Box nearBox(Point p, double tol)
{
    const double t = tol > 0.0 ? tol : 0.0;
    const double g = t + 0x1p-40 * (std::fabs(p.x) + std::fabs(p.y) + t);
    Box b;
    b.xmin = p.x - g;
    b.xmax = p.x + g;
    b.ymin = p.y - g;
    b.ymax = p.y + g;
    return b;
}

Nearest nearestOn(const QuerySeg& s, Point p)
{
    const Closest c = closestOnSeg(s.a, s.b, s.bulge, p);
    Nearest n;
    n.point = c.p;
    n.distance = c.dist;
    n.path = s.path;
    n.seg = s.seg;
    n.t = c.t;
    return n;
}

double distanceTo(const QuerySeg& s, Point p)
{
    return distPointSeg(s.a, s.b, s.bulge, p);
}

} // namespace detail

namespace {

// OnBoundary, or the winding number of the loops about p.
struct Probe {
    bool onBoundary = false;
    int  winding = 0;
};

void probePath(const Path& path, Point p, double tol, const Box& near, Probe& out)
{
    std::vector<detail::QuerySeg> segs;
    detail::collectSegments(path, 0, segs);
    for (const detail::QuerySeg& s : segs) {
        const Box box = detail::queryBox(s);
        if (detail::BoxTree::meet(box, near) && detail::distanceTo(s, p) <= tol) {
            out.onBoundary = true;
            return;
        }
        if (s.closed)
            out.winding += detail::windingOf(s, box, p);
    }
}

} // namespace

// The entry points refuse input outside the domain (options.h) with the answer for no
// geometry: Outside, winding number 0. tol is a distance in [0, 2^250].
Location locate(const Region& region, Point p, double tol)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!detail::distanceInDomain(tol) || !inDomain(p) || !inDomain(region))
        return Location::Outside;
    const Box near = detail::nearBox(p, tol);
    Probe probe;
    for (const Contour& c : region.contours()) {
        probePath(c.path, p, tol, near, probe);
        if (probe.onBoundary)
            return Location::OnBoundary;
    }
    return probe.winding == 1 ? Location::Inside : Location::Outside;
}

Location locate(const Contour& contour, Point p, double tol)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!detail::distanceInDomain(tol) || !inDomain(p) || !inDomain(contour.path))
        return Location::Outside;
    return detail::locateLoop(contour.path, p, tol);
}

namespace detail {

Location locateLoop(const Path& loop, Point p, double tol)
{
    const Box near = detail::nearBox(p, tol);
    Probe probe;
    probePath(loop, p, tol, near, probe);
    if (probe.onBoundary)
        return Location::OnBoundary;
    return probe.winding != 0 ? Location::Inside : Location::Outside;
}

} // namespace detail

int windingNumber(const Paths& closedPaths, Point p)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    int w = 0;
    if (!inDomain(p) || !inDomain(closedPaths))
        return w;
    std::vector<detail::QuerySeg> segs;
    for (const Path& path : closedPaths) {
        if (!path.closed)
            continue;
        segs.clear();
        detail::collectSegments(path, 0, segs);
        for (const detail::QuerySeg& s : segs)
            w += detail::windingOf(s, detail::queryBox(s), p);
    }
    return w;
}

} // namespace camclip
