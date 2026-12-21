// CamClip v1. SPDX-License-Identifier: MIT
//
// fitCurve (camclip/experimental/curves.h): a rational B-spline to biarcs, each proved within the tolerance.
//
// The spline is cut into rational Bezier pieces by knot insertion. Each piece is covered from its start by the longest
// stretches, found by search, on which one line or one biarc holds:
//  - a line, where the control points lie within the tolerance of the chord and between its ends (the curve lies in
//    their convex hull, the weights being positive);
//  - a biarc, the two arcs that leave the start with the curve's tangent, meet with a common tangent at a joint J, and
//    arrive with the curve's tangent. The stretch is split where the curve crosses the common normal at J, on which both
//    centres lie, so that each half begins and ends on the radii through the ends of its arc. An arc of centre c and
//    radius r then holds when, on its half of the stretch,
//      (r - t)^2 W^2 <= |P - c W|^2 <= (r + t)^2 W^2   (the distance to c, in the homogeneous coordinates P, W),
//      (P - c W) x (P - c W)' has the sign of the sweep (the angle about c is monotone),
//      the control points lie in the open half plane beyond c towards the middle of the arc (the angle stays within half
//      a turn, so it cannot wrap round),
//    which bound every point of the curve to the arc and, by the monotone angle, every point of the arc to the curve. The
//    polynomials are in Bernstein form; where their coefficients do not decide, they are halved, up to kDepth times.
#include "camclip/experimental/curves.h"

#include <algorithm>
#include <cmath>
#include <vector>

namespace camclip {
namespace experimental {

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kLimit = 0x1p250;     // the domain (options.h)
constexpr int    kMaxDegree = 25;
constexpr int    kDepth = 10;          // halvings of a polynomial whose coefficients do not decide its sign
constexpr double kMargin = 1e-6;       // of the tolerance, for the rounding of the bounds
constexpr double kFlat = 1e8;          // an arc of radius over this many tolerances is proved as a line, or not at all
constexpr double kRatios[] = {1.0, 0.6, 1.0 / 0.6, 0.35, 1.0 / 0.35};   // of the tangent lengths of a biarc, in the order tried
constexpr double kAlong = 1e-9;        // a line is taken only where the curve's tangents at its ends lie along it

struct H {                             // a homogeneous point: (x / w, y / w)
    double x = 0.0, y = 0.0, w = 1.0;
};
using Bez = std::vector<H>;            // a rational Bezier over [0, 1]
using Poly = std::vector<double>;      // a polynomial over [0, 1] in Bernstein form
using Stretch = std::vector<Bez>;      // consecutive pieces of the curve: the stretch t in [0, size()]

template <class T>
constexpr std::size_t ix(T i)                  // an index into a vector
{
    return static_cast<std::size_t>(i);
}

H lerp(const H& a, const H& b, double t)
{
    return {a.x + t * (b.x - a.x), a.y + t * (b.y - a.y), a.w + t * (b.w - a.w)};
}

Point euclid(const H& h) { return {h.x / h.w, h.y / h.w}; }
Point sub(Point a, Point b) { return {a.x - b.x, a.y - b.y}; }
double dot(Point a, Point b) { return a.x * b.x + a.y * b.y; }
double cross(Point a, Point b) { return a.x * b.y - a.y * b.x; }
double norm(Point a) { return std::hypot(a.x, a.y); }

// de Casteljau: the parts over [0, t] and [t, 1].
template <class T, class L>
void split(const std::vector<T>& p, double t, std::vector<T>& left, std::vector<T>& right, L mix)
{
    std::vector<T> w = p;
    const std::size_t n = p.size();
    left.resize(n);
    right.resize(n);
    for (std::size_t k = 0; k < n; ++k) {
        left[k] = w[0];
        right[n - 1 - k] = w[n - 1 - k];
        for (std::size_t i = 0; i + 1 < n - k; ++i)
            w[i] = mix(w[i], w[i + 1], t);
    }
}

void splitBez(const Bez& b, double t, Bez& l, Bez& r) { split(b, t, l, r, lerp); }
void splitPoly(const Poly& p, double t, Poly& l, Poly& r)
{
    split(p, t, l, r, [](double a, double b, double s) { return a + s * (b - a); });
}

H at(const Bez& b, double t)
{
    Bez w = b;
    for (std::size_t k = w.size(); k > 1; --k)
        for (std::size_t i = 0; i + 1 < k; ++i)
            w[i] = lerp(w[i], w[i + 1], t);
    return w[0];
}

// The piece over [s, e].
Bez part(const Bez& b, double s, double e)
{
    Bez l, r, x, y;
    if (e < 1.0)
        splitBez(b, e, l, r);
    else
        l = b;
    if (s <= 0.0)
        return l;
    splitBez(l, s / e, x, y);
    return y;
}

double binom(int n, int k)
{
    double r = 1.0;
    for (int i = 1; i <= k; ++i)
        r = r * (n - k + i) / i;
    return r;
}

Poly mul(const Poly& a, const Poly& b)
{
    const int m = static_cast<int>(a.size()) - 1, n = static_cast<int>(b.size()) - 1;
    Poly      c(static_cast<std::size_t>(m + n + 1), 0.0);
    for (int i = 0; i <= m; ++i)
        for (int j = 0; j <= n; ++j)
            c[ix(i + j)] += binom(m, i) * binom(n, j) * a[ix(i)] * b[ix(j)];
    for (int k = 0; k <= m + n; ++k)
        c[ix(k)] /= binom(m + n, k);
    return c;
}

Poly derivative(const Poly& p)
{
    const int n = static_cast<int>(p.size()) - 1;
    if (n == 0)
        return {0.0};
    Poly d(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i)
        d[ix(i)] = n * (p[ix(i + 1)] - p[ix(i)]);
    return d;
}

// p <= 0 over [0, 1], proved by the coefficients.
bool nonPositive(const Poly& p, int depth)
{
    if (*std::max_element(p.begin(), p.end()) <= 0.0)
        return true;
    if (p.front() > 0.0 || p.back() > 0.0 || depth == 0)
        return false;
    Poly l, r;
    splitPoly(p, 0.5, l, r);
    return nonPositive(l, depth - 1) && nonPositive(r, depth - 1);
}

// The unit tangent leaving the start of b (the first control point apart from it), or arriving at its end.
bool tangentAt(const Bez& b, bool atEnd, Point& t)
{
    const std::size_t n = b.size();
    const Point       o = euclid(atEnd ? b[n - 1] : b[0]);
    for (std::size_t k = 1; k < n; ++k) {
        const Point d = atEnd ? sub(o, euclid(b[n - 1 - k])) : sub(euclid(b[k]), o);
        const double l = norm(d);
        if (l > 0.0 && std::isfinite(l)) {
            t = {d.x / l, d.y / l};
            return true;
        }
    }
    return false;
}

// The line from a to z holds for b: every control point within `near` of the line and between the ends, give or take
// `beyond`.
bool lineHolds(const Stretch& st, Point a, Point z, double near, double beyond)
{
    const Point  v = sub(z, a);
    const double l = norm(v);
    if (!(l > 0.0))
        return false;
    const Point d = {v.x / l, v.y / l};
    for (const Bez& b : st)
        for (const H& h : b) {
            const Point q = sub(euclid(h), a);
            const double s = dot(q, d);
            if (std::fabs(cross(d, q)) > near || s < -beyond || s > l + beyond)
                return false;
        }
    return true;
}

// The arc holds for the piece b: see the head of the file. `near` is the radial tolerance.
bool arcHoldsOn(const Bez& b, const ArcInfo& arc, double near)
{
    const double r = arc.radius, mid = arc.startAngle + 0.5 * arc.sweep;
    const Point  c = arc.centre, m = {std::cos(mid), std::sin(mid)};
    if (std::fabs(arc.sweep) >= 0.9 * kPi)
        return false;
    for (const H& h : b)
        if (!(dot(sub(euclid(h), c), m) > 0.0))
            return false;
    const std::size_t n = b.size();
    Poly              ax(n), ay(n), w(n);
    for (std::size_t i = 0; i < n; ++i) {
        ax[i] = b[i].x - c.x * b[i].w;
        ay[i] = b[i].y - c.y * b[i].w;
        w[i] = b[i].w;
    }
    const Poly g = [&] {
        Poly s = mul(ax, ax);
        const Poly t = mul(ay, ay);
        for (std::size_t i = 0; i < s.size(); ++i)
            s[i] += t[i];
        return s;
    }();
    const Poly   ww = mul(w, w);
    const double hi = (r + near) * (r + near), lo = r > near ? (r - near) * (r - near) : 0.0;
    Poly         over(g.size()), under(g.size());
    for (std::size_t i = 0; i < g.size(); ++i) {
        over[i] = g[i] - hi * ww[i];
        under[i] = lo * ww[i] - g[i];
    }
    if (!nonPositive(over, kDepth) || (lo > 0.0 && !nonPositive(under, kDepth)))
        return false;
    Poly       turn = mul(ax, derivative(ay));
    const Poly t2 = mul(ay, derivative(ax));
    const double sign = arc.sweep > 0.0 ? -1.0 : 1.0;
    for (std::size_t i = 0; i < turn.size(); ++i)
        turn[i] = sign * (turn[i] - t2[i]);
    return nonPositive(turn, kDepth);
}

// Each condition holds at every point of every piece, so for the stretch; the angle, monotone on each piece and continuous,
// is monotone on the whole.
bool arcHolds(const Stretch& st, const ArcInfo& arc, double near)
{
    for (const Bez& b : st)
        if (!arcHoldsOn(b, arc, near))
            return false;
    return true;
}

double angleBetween(Point from, Point to) { return std::atan2(cross(from, to), dot(from, to)); }

H at(const Stretch& st, double t)
{
    const std::size_t i = std::min(st.size() - 1, static_cast<std::size_t>(std::max(0.0, t)));
    return at(st[i], std::min(1.0, t - static_cast<double>(i)));
}

// The stretch split at t.
void splitStretch(const Stretch& st, double t, Stretch& l, Stretch& r)
{
    const std::size_t i = std::min(st.size() - 1, static_cast<std::size_t>(std::max(0.0, t)));
    const double      f = t - static_cast<double>(i);
    l.assign(st.begin(), st.begin() + static_cast<std::ptrdiff_t>(i));
    r.clear();
    Bez a, b;
    if (f <= 0.0)
        r.push_back(st[i]);
    else if (f >= 1.0)
        l.push_back(st[i]);
    else {
        splitBez(st[i], f, a, b);
        l.push_back(a);
        r.push_back(b);
    }
    r.insert(r.end(), st.begin() + static_cast<std::ptrdiff_t>(i) + 1, st.end());
}

struct Fit {
    bool   line = false, single = false;
    Point  joint, end;
    double b1 = 0.0, b2 = 0.0;
};

// One half of a biarc: the arc (or line) from a with bulge `bulge` to z, against the curve piece h.
bool halfHolds(const Stretch& h, Point a, Point z, double bulge, double near, double beyond, double tol)
{
    Path p;
    p.moveTo(a).bulgeTo(z, bulge);
    ArcInfo arc;
    if (bulge == 0.0 || !arcOf(p, 0, arc))
        return lineHolds(h, a, z, near, beyond);
    if (arc.radius > kFlat * tol) {                 // the chord, less the height of the arc over it
        const double sag = arc.radius * (1.0 - std::cos(0.25 * arc.sweep));
        return sag < near && lineHolds(h, a, z, near - sag, beyond);
    }
    return arcHolds(h, arc, near);
}

// The biarc from a, leaving along ta, to z, arriving along tz, whose tangent lengths d1 (from a) and d2 (to z) are in the
// ratio d1 = k d2: the joint J is where the two tangent segments meet, |J - (a + d1 ta)| = d1 and |J - (z - d2 tz)| = d2,
// so that d2 solves k (2 - 2 ta.tz) d2^2 + 2 (v.u) d2 - v.v = 0 with v = z - a and u = k ta + tz.
bool biarcHolds(const Stretch& q, Point a, Point z, Point ta, Point tz, double k, double near, double tol, Fit& out)
{
    const Point  v = sub(z, a), u = {k * ta.x + tz.x, k * ta.y + tz.y};
    const double vv = dot(v, v), vu = dot(v, u), den = k * 2.0 * (1.0 - dot(ta, tz));
    if (!(vv > 0.0))
        return false;
    double d2;
    if (den < 1e-12) {
        if (!(vu > 1e-12 * std::sqrt(vv)))
            return false;
        d2 = vv / (2.0 * vu);
    } else
        d2 = (-vu + std::sqrt(vu * vu + den * vv)) / den;
    const double d1 = k * d2;
    if (!(d2 > 0.0) || !std::isfinite(d2))
        return false;
    const double sum = d1 + d2;
    const Point  j = {(d2 * (a.x + d1 * ta.x) + d1 * (z.x - d2 * tz.x)) / sum,
                      (d2 * (a.y + d1 * ta.y) + d1 * (z.y - d2 * tz.y)) / sum};
    const Point ja = sub(j, a), zj = sub(z, j);
    if (!(norm(ja) > 0.0) || !(norm(zj) > 0.0))
        return false;
    const double phi1 = angleBetween(ta, ja);
    const Point  tj = {std::cos(2.0 * phi1) * ta.x - std::sin(2.0 * phi1) * ta.y,
                       std::sin(2.0 * phi1) * ta.x + std::cos(2.0 * phi1) * ta.y};
    const double phi2 = angleBetween(tj, zj);
    if (std::fabs(phi1) >= 0.45 * kPi || std::fabs(phi2) >= 0.45 * kPi)
        return false;
    // Where the curve crosses the common normal at the joint.
    const auto f = [&](double t) { return dot(tj, sub(euclid(at(q, t)), j)); };
    double lo = 0.0, hi = static_cast<double>(q.size());
    if (!(f(lo) < 0.0) || !(f(hi) > 0.0))
        return false;
    for (int i = 0; i < 64 && hi - lo > 0.0; ++i) {
        const double t = 0.5 * (lo + hi);
        (f(t) < 0.0 ? lo : hi) = t;
    }
    const double t = 0.5 * (lo + hi), residual = std::fabs(f(t));
    const double halfNear = near - 2.0 * residual, beyond = tol - halfNear;
    if (!(halfNear > 0.0) || !(t > 0.0 && t < hi))
        return false;
    Stretch q1, q2;
    splitStretch(q, t, q1, q2);
    if (q1.empty() || q2.empty())
        return false;
    double b1 = std::tan(0.5 * phi1), b2 = std::tan(0.5 * phi2);
    if (std::fabs(b1) <= kAlong)                    // a line: it turns from the arc's tangents by at most 2 kAlong
        b1 = 0.0;
    if (std::fabs(b2) <= kAlong)
        b2 = 0.0;
    if (!halfHolds(q1, a, j, b1, halfNear, beyond, tol) || !halfHolds(q2, j, z, b2, halfNear, beyond, tol))
        return false;
    out.line = false;
    out.joint = j;
    out.b1 = b1;
    out.b2 = b2;
    return true;
}

// One arc (or line) from a to z for the curve q, not held to its tangents: the bulge with the least largest distance to
// points along the curve (golden section between the least and the greatest bulge through them), then the one through the
// point at the middle of the stretch.
bool singleHolds(const Stretch& q, Point a, Point z, double near, double tol, Fit& out)
{
    const Point  v = sub(z, a);
    const double l = norm(v);
    if (!(l > 0.0))
        return false;
    const auto through = [&](Point p, double& b) {   // the bulge of the arc from a to z through p
        const Point  pa = sub(a, p), pz = sub(z, p);
        const double angle = std::fabs(angleBetween(pa, pz)), h = cross(v, sub(p, a));   // h < 0: p right of a to z
        if (!(angle > 0.0))
            return false;
        b = (h < 0.0 ? 1.0 : -1.0) / std::tan(0.5 * angle);
        return std::isfinite(b);
    };
    const double       hi = static_cast<double>(q.size());
    double             mid = 0.0, lo = 1e300, top = -1e300;
    const int          n = 32;
    std::vector<Point> pts;
    for (int i = 1; i < n; ++i) {
        const Point p = euclid(at(q, hi * i / n));
        pts.push_back(p);
        double b;
        if (!through(p, b))
            continue;
        if (i == n / 2)
            mid = b;
        lo = std::min(lo, b);
        top = std::max(top, b);
    }
    if (!(lo <= top))
        return false;
    // The largest distance of the points to the arc of bulge b: to its circle, the chord's perpendicular bisector being
    // where the centre lies (the points lie over the arc, the curve leaving a and reaching z).
    const Point  m = {0.5 * (a.x + z.x), 0.5 * (a.y + z.y)}, nr = {v.y / l, -v.x / l};
    const auto   worst = [&](double b) {
        if (std::fabs(b) < 1e-12) {
            double w = 0.0;
            for (const Point& p : pts)
                w = std::max(w, std::fabs(cross(v, sub(p, a))) / l);
            return w;
        }
        const double r = 0.25 * l * (b + 1.0 / b), off = 0.5 * l * (b - 1.0 / b) * 0.5;   // signed: centre = m + off nr
        const Point  c = {m.x + off * nr.x, m.y + off * nr.y};
        double       w = 0.0;
        for (const Point& p : pts)
            w = std::max(w, std::fabs(norm(sub(p, c)) - std::fabs(r)));
        return w;
    };
    double best = mid;
    {
        const double gr = 0.5 * (std::sqrt(5.0) - 1.0);
        double       x0 = lo, x1 = top, u1 = x1 - gr * (x1 - x0), u2 = x0 + gr * (x1 - x0), w1 = worst(u1), w2 = worst(u2);
        for (int it = 0; it < 40 && x1 - x0 > 1e-12 * (1.0 + std::fabs(x0)); ++it) {
            if (w1 < w2) {
                x1 = u2; u2 = u1; w2 = w1; u1 = x1 - gr * (x1 - x0); w1 = worst(u1);
            } else {
                x0 = u1; u1 = u2; w1 = w2; u2 = x0 + gr * (x1 - x0); w2 = worst(u2);
            }
        }
        best = w1 < w2 ? u1 : u2;
    }
    const double cap = std::tan(0.225 * kPi);         // a sweep under 0.9 pi
    for (double b : {best, mid}) {
        if (std::fabs(b) <= kAlong)
            b = 0.0;
        if (std::fabs(b) >= cap)
            continue;
        if (halfHolds(q, a, z, b, near, 0.0, tol)) {
            out.line = b == 0.0;
            out.single = true;
            out.b1 = b;
            return true;
        }
    }
    return false;
}

// A line or a biarc for the curve over [s, e] (piece i is [i, i + 1]), proved within tol; or, not smooth, also one line
// or arc that leaves the curve's tangents.
bool fitPiece(const std::vector<Bez>& pieces, double s, double e, double tol, bool smooth, Fit& out)
{
    Stretch q;
    for (std::size_t i = static_cast<std::size_t>(s); i < pieces.size() && static_cast<double>(i) < e; ++i) {
        const double lo = std::max(0.0, s - static_cast<double>(i)), hi = std::min(1.0, e - static_cast<double>(i));
        if (hi > lo)
            q.push_back(part(pieces[i], lo, hi));
    }
    if (q.empty())
        return false;
    const Point a = euclid(q.front().front()), z = euclid(q.back().back());
    const double near = tol * (1.0 - kMargin);
    out.end = z;
    Point ta, tz;
    if (!tangentAt(q.front(), false, ta) || !tangentAt(q.back(), true, tz))
        return false;
    out.single = false;
    {
        const Point  v = sub(z, a);
        const double l = norm(v);
        if (l > 0.0 && (!smooth || (std::fabs(angleBetween(ta, v)) <= kAlong && std::fabs(angleBetween(v, tz)) <= kAlong)) &&
            lineHolds(q, a, z, near, 0.0)) {
            out.line = true;
            return true;
        }
    }
    if (!smooth && singleHolds(q, a, z, near, tol, out))
        return true;
    for (const double k : kRatios)
        if (biarcHolds(q, a, z, ta, tz, k, near, tol, out))
            return true;
    return false;
}

bool finite(Point p) { return std::isfinite(p.x) && std::isfinite(p.y) && std::fabs(p.x) <= kLimit && std::fabs(p.y) <= kLimit; }

// Inserts u into the knots of the homogeneous B-spline of degree p (Boehm).
void insertKnot(std::vector<double>& U, std::vector<H>& P, int p, double u)
{
    const int n = static_cast<int>(P.size());
    int       k = -1;
    for (int i = p; i <= n - 1; ++i)
        if (U[ix(i)] <= u && u < U[ix(i + 1)]) {
            k = i;
            break;
        }
    if (k < 0)
        for (int i = n - 1; i >= p; --i)
            if (U[ix(i)] < U[ix(i + 1)] && U[ix(i)] <= u && u <= U[ix(i + 1)]) {
                k = i;
                break;
            }
    std::vector<H> Q(static_cast<std::size_t>(n + 1));
    for (int i = 0; i <= k - p; ++i)
        Q[ix(i)] = P[ix(i)];
    for (int i = k + 1; i <= n; ++i)
        Q[ix(i)] = P[ix(i - 1)];
    for (int i = k - p + 1; i <= k; ++i) {
        const double a = (u - U[ix(i)]) / (U[ix(i + p)] - U[ix(i)]);
        Q[ix(i)] = lerp(P[ix(i - 1)], P[ix(i)], a);
    }
    U.insert(U.begin() + k + 1, u);
    P.swap(Q);
}

CurveFit failed(CurveReason why)
{
    CurveFit f;
    f.status = Status::InvalidInput;
    f.reason = why;
    return f;
}

} // namespace

const char* reasonText(CurveReason reason)
{
    switch (reason) {
    case CurveReason::None: return "none";
    case CurveReason::OutsideDomain: return "a coordinate, weight or tolerance outside its range";
    case CurveReason::BadSpline: return "the degree, the counts or the order of the knots";
    case CurveReason::WorkLimit: return "the work limit, or a piece too short to fit";
    }
    return "?";
}

Spline ellipseArc(Point centre, Point majorAxis, double ratio, double start, double end)
{
    if (!(ratio > 0.0) || !std::isfinite(ratio) || !finite(centre) || !finite(majorAxis) || !std::isfinite(start) ||
        !std::isfinite(end) || !(std::hypot(majorAxis.x, majorAxis.y) > 0.0))
        return Spline();
    double sweep = end - start;
    if (!(sweep > 0.0))
        sweep += 2.0 * kPi;
    const bool whole = !(sweep < 2.0 * kPi);
    if (whole)
        sweep = 2.0 * kPi;
    const int    k = std::max(1, static_cast<int>(std::ceil(sweep / (0.5 * kPi) - 1e-9)));
    const double h = sweep / k, w = std::cos(0.5 * h);
    const Point  minor = {-ratio * majorAxis.y, ratio * majorAxis.x};
    const auto   map = [&](double c, double s) {
        return Point{centre.x + majorAxis.x * c + minor.x * s, centre.y + majorAxis.y * c + minor.y * s};
    };
    Spline sp;
    sp.degree = 2;
    for (int i = 0; i <= k; ++i) {
        const double a = start + i * h;
        sp.points.push_back(i == k && whole ? sp.points.front() : map(std::cos(a), std::sin(a)));
        sp.weights.push_back(1.0);
        if (i < k) {
            const Point m = map(std::cos(a + 0.5 * h) / w, std::sin(a + 0.5 * h) / w);
            sp.points.push_back(m);
            sp.weights.push_back(w);
        }
    }
    sp.knots = {0.0, 0.0, 0.0};
    for (int j = 1; j < k; ++j) {
        sp.knots.push_back(j);
        sp.knots.push_back(j);
    }
    sp.knots.insert(sp.knots.end(), {double(k), double(k), double(k)});
    return sp;
}

Spline splineThrough(const std::vector<Point>& given, Point startTangent, Point endTangent, FitKnots spacing)
{
    std::vector<Point> q;
    for (const Point& p : given) {
        if (!finite(p))
            return Spline();
        if (q.empty() || p.x != q.back().x || p.y != q.back().y)
            q.push_back(p);
    }
    if (q.size() < 2 || !finite(startTangent) || !finite(endTangent))
        return Spline();
    const std::size_t n = q.size() - 1;                // points q[0] .. q[n]
    // The parameters, 0 .. 1.
    std::vector<double> u(n + 1, 0.0);
    double              total = 0.0;
    for (std::size_t k = 1; k <= n; ++k) {
        const double d = norm(sub(q[k], q[k - 1]));
        total += spacing == FitKnots::Chord ? d : spacing == FitKnots::SqrtChord ? std::sqrt(d) : 1.0;
        u[k] = total;
    }
    for (std::size_t k = 1; k < n; ++k)
        u[k] /= total;
    u[n] = 1.0;
    // End derivatives: along the tangent given, at the speed of the chord beside the end; else the parabola's (Bessel).
    const auto endDerivative = [&](bool atEnd, Point t) {
        const std::size_t a = atEnd ? n : 0, b = atEnd ? n - 1 : 1;
        const double      du = std::fabs(u[a] - u[b]);
        const Point       chord = atEnd ? sub(q[a], q[b]) : sub(q[b], q[a]);
        const double      tl = norm(t);
        if (tl > 0.0) {
            const double speed = norm(chord) / du;
            return Point{t.x / tl * speed, t.y / tl * speed};
        }
        if (n < 2)
            return Point{chord.x / du, chord.y / du};
        // The parabola through three points at the end, its derivative there.
        const std::size_t c = atEnd ? n - 2 : 2;
        const double      u0 = u[a], u1 = u[b], u2 = u[c];
        const double      l0 = (2.0 * u0 - u1 - u2) / ((u0 - u1) * (u0 - u2)), l1 = (u0 - u2) / ((u1 - u0) * (u1 - u2)),
                     l2 = (u0 - u1) / ((u2 - u0) * (u2 - u1));
        return Point{l0 * q[a].x + l1 * q[b].x + l2 * q[c].x, l0 * q[a].y + l1 * q[b].y + l2 * q[c].y};
    };
    const Point d0 = endDerivative(false, startTangent), dn = endDerivative(true, endTangent);
    Spline      s;
    s.degree = 3;
    s.knots = {0.0, 0.0, 0.0, 0.0};
    for (std::size_t k = 1; k < n; ++k)
        s.knots.push_back(u[k]);
    s.knots.insert(s.knots.end(), {1.0, 1.0, 1.0, 1.0});
    // n + 3 control points: P0 = q0, P1 from d0, P(n+1) from dn, P(n+2) = qn, and P2 .. Pn from C(u_k) = q_k, k = 1 .. n - 1.
    const std::vector<double>& U = s.knots;
    std::vector<Point>         P(n + 3);
    P[0] = q[0];
    P[1] = {q[0].x + U[4] / 3.0 * d0.x, q[0].y + U[4] / 3.0 * d0.y};
    P[n + 2] = q[n];
    P[n + 1] = {q[n].x - (1.0 - U[n + 2]) / 3.0 * dn.x, q[n].y - (1.0 - U[n + 2]) / 3.0 * dn.y};
    if (n >= 2) {
        // At u_k (a knot of the span k + 2), the basis functions k + 1 .. k + 3 hold: one row of a tridiagonal system in
        // P(k + 1); a B-spline collocation matrix needs no pivoting.
        const std::size_t   m = n - 1;
        std::vector<double> lo(m), mid(m), up(m);
        std::vector<Point>  rhs(m);
        for (std::size_t r = 0; r < m; ++r) {
            const std::size_t k = r + 1, span = k + 3;   // U[span] = u_k
            double            N[4] = {1.0, 0.0, 0.0, 0.0}, left[4], right[4];
            const double      x = u[k];
            for (std::size_t j = 1; j <= 3; ++j) {       // Cox-de Boor, the functions span - 3 .. span
                left[j] = x - U[span + 1 - j];
                right[j] = U[span + j] - x;
                double saved = 0.0;
                for (std::size_t t = 0; t < j; ++t) {
                    const double tmp = N[t] / (right[t + 1] + left[j - t]);
                    N[t] = saved + right[t + 1] * tmp;
                    saved = left[j - t] * tmp;
                }
                N[j] = saved;
            }
            // N[0..3] belong to P(span - 3) .. P(span) = P(k) .. P(k + 3); at a knot N[3] = 0.
            lo[r] = N[0];
            mid[r] = N[1];
            up[r] = N[2];
            rhs[r] = q[k];
            if (r == 0)
                rhs[r] = {rhs[r].x - N[0] * P[1].x, rhs[r].y - N[0] * P[1].y};
            if (r == m - 1)
                rhs[r] = {rhs[r].x - N[2] * P[n + 1].x, rhs[r].y - N[2] * P[n + 1].y};
        }
        for (std::size_t r = 1; r < m; ++r) {              // Thomas
            const double f = lo[r] / mid[r - 1];
            mid[r] -= f * up[r - 1];
            rhs[r] = {rhs[r].x - f * rhs[r - 1].x, rhs[r].y - f * rhs[r - 1].y};
        }
        for (std::size_t r = m; r-- > 0;) {
            Point v = rhs[r];
            if (r + 1 < m)
                v = {v.x - up[r] * P[r + 3].x, v.y - up[r] * P[r + 3].y};
            P[r + 2] = {v.x / mid[r], v.y / mid[r]};
        }
    }
    for (const Point& p : P)
        if (!finite(p))
            return Spline();
    s.points = std::move(P);
    return s;
}

CurveFit fitCurve(const Spline& curve, const CurveOptions& options)
{
    const int         p = curve.degree;
    const std::size_t n = curve.points.size();
    const double      tol = options.tol;
    if (!(tol > 0.0) || !(tol <= kLimit))
        return failed(CurveReason::OutsideDomain);
    if (p < 1 || p > kMaxDegree || n < static_cast<std::size_t>(p) + 1 || options.maxSegments < 1)
        return failed(CurveReason::BadSpline);
    if (!curve.weights.empty() && curve.weights.size() != n)
        return failed(CurveReason::BadSpline);
    for (std::size_t i = 0; i < n; ++i) {
        if (!finite(curve.points[i]))
            return failed(CurveReason::OutsideDomain);
        if (!curve.weights.empty() && !(curve.weights[i] > 0.0 && curve.weights[i] <= kLimit))
            return failed(CurveReason::OutsideDomain);
    }
    std::vector<double> U = curve.knots;
    if (U.empty()) {
        if (n != static_cast<std::size_t>(p) + 1)
            return failed(CurveReason::BadSpline);
        U.assign(static_cast<std::size_t>(p) + 1, 0.0);
        U.insert(U.end(), static_cast<std::size_t>(p) + 1, 1.0);
    }
    if (U.size() != n + ix(p) + 1)
        return failed(CurveReason::BadSpline);
    for (std::size_t i = 0; i < U.size(); ++i)
        if (!std::isfinite(U[i]) || (i > 0 && U[i] < U[i - 1]))
            return failed(CurveReason::BadSpline);
    if (!(U[ix(p)] < U[ix(n)]))
        return failed(CurveReason::BadSpline);
    for (std::size_t i = 0; i < U.size(); ++i)          // an inner knot of multiplicity over p: the curve jumps
        if (U[ix(i)] > U[ix(p)] && U[ix(i)] < U[ix(n)] && std::count(U.begin(), U.end(), U[ix(i)]) > p)
            return failed(CurveReason::BadSpline);

    {
        bool same = true;                              // a curve of no length
        for (std::size_t i = 1; i < n && same; ++i)
            same = curve.points[i].x == curve.points[0].x && curve.points[i].y == curve.points[0].y;
        if (same)
            return failed(CurveReason::BadSpline);
    }
    // Homogeneous control points, the weights scaled to at most 1.
    double top = 1.0;
    if (!curve.weights.empty())
        top = *std::max_element(curve.weights.begin(), curve.weights.end());
    std::vector<H> P(n);
    for (std::size_t i = 0; i < n; ++i) {
        const double w = curve.weights.empty() ? 1.0 : curve.weights[i] / top;
        if (!(w > 0.0))
            return failed(CurveReason::OutsideDomain);
        P[i] = {curve.points[i].x * w, curve.points[i].y * w, w};
    }

    // Every knot of the domain to multiplicity p: then the spans are Bezier pieces.
    const double        from = U[ix(p)], to = U[ix(n)];
    std::vector<double> values;
    for (const double u : U)
        if (u >= from && u <= to && (values.empty() || values.back() != u))
            values.push_back(u);
    for (const double v : values)
        while (std::count(U.begin(), U.end(), v) < p)
            insertKnot(U, P, p, v);
    std::vector<Bez> pieces;
    for (int s = p; s + 1 < static_cast<int>(U.size()) - p && s <= static_cast<int>(P.size()) - 1; ++s)
        if (U[ix(s)] < U[ix(s + 1)] && U[ix(s)] >= from && U[ix(s + 1)] <= to)
            pieces.emplace_back(P.begin() + (s - p), P.begin() + s + 1);

    CurveFit out;
    out.path.moveTo(euclid(pieces.front().front()));
    long segments = 0;
    {
        const double total = static_cast<double>(pieces.size());
        double       s = 0.0, step = 1.0;
        while (s < total) {
            Fit    best, f;
            double good = -1.0, bad = total + 1.0, e = std::min(total, s + step);
            for (int it = 0; it < 200; ++it) {
                if (std::fabs(e - std::round(e)) < 1e-6 && std::round(e) > s)
                    e = std::round(e);                  // no sliver of a piece: its tangent would be inexact
                if (fitPiece(pieces, s, e, tol, options.smooth, f)) {
                    best = f;
                    good = e;
                    if (e >= total || (bad <= total && bad - good < 0.02 * (good - s)))
                        break;
                    e = bad <= total ? 0.5 * (good + bad) : std::min(total, s + 2.0 * (e - s));
                } else {
                    bad = e;
                    if (good >= 0.0 && bad - good < 0.02 * (good - s))
                        break;
                    e = good >= 0.0 ? 0.5 * (good + bad) : s + 0.5 * (e - s);
                }
                if (!(e > s))
                    break;
            }
            if (good < 0.0)
                return failed(CurveReason::WorkLimit);
            if (best.line) {
                out.path.lineTo(best.end);
                ++out.lines;
                ++segments;
            } else if (best.single) {
                out.path.bulgeTo(best.end, best.b1);
                ++out.arcs;
                ++segments;
            } else {
                out.path.bulgeTo(best.joint, best.b1).bulgeTo(best.end, best.b2);
                out.arcs += 2;
                segments += 2;
            }
            if (segments > options.maxSegments)
                return failed(CurveReason::WorkLimit);
            step = good - s;
            s = good;
        }
    }
    const Point first = out.path.v.front().p, last = out.path.v.back().p;
    if (out.path.v.size() > 2 && first.x == last.x && first.y == last.y)
        out.path.close();
    return out;
}

} // namespace experimental
} // namespace camclip
