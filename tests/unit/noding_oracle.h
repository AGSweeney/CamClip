// CamClip v1. SPDX-License-Identifier: MIT
//
// The exact oracle of the noding gates G2 and G3: segments,
// their curves and common points, the oracle's value of the kernel's points, a grid of vertices,
// and the input as the oracle reads it. Built on namespace xo of planarity_oracle.h (rationals and
// Q(sqrt r1, ..., sqrt rk) with exact signs); it shares no code with the kernel (arr/exact.cpp).
// Moved unchanged from t_construct when t_cells came to use it too; the strut rules
// of N2.7 likewise, when t_cells came to check the struts it builds P* from.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <map>
#include <utility>
#include <vector>

#include "arr/workspace.h"
#include "planarity_oracle.h"

namespace noracle {

using namespace camclip;
using namespace camclip::detail;
using xo::QS;
using xo::Rat;

// ---- Oracle numbers.

inline Rat ro(double x) { return xo::ratOf(x); }
inline Rat ri(long long v) { return xo::ratOf(static_cast<std::int64_t>(v)); }
inline QS qr(const Rat& r) { return xo::qs(r); }
inline QS qd(double x) { return xo::qs(x); }
inline QS sq(const QS& a) { return a * a; }
inline int sg(const QS& a) { return xo::sign(a); }
inline int sg(const Rat& a) { return xo::sgn(a); }

struct OP {
    QS x, y;
};

inline OP op(Point p) { return OP{qd(p.x), qd(p.y)}; }
inline OP opR(const Rat& x, const Rat& y) { return OP{qr(x), qr(y)}; }
inline bool equalOP(const OP& a, const OP& b) { return sg(a.x - b.x) == 0 && sg(a.y - b.y) == 0; }
inline long double ax(const OP& p) { return xo::approx(p.x); }
inline long double ay(const OP& p) { return xo::approx(p.y); }

// ---- Oracle segments: a line through P with direction T (P = a, T = b - a), or a circle (C, r2),
// with the segment's ends and the sign of its bulge.

struct OSeg {
    Point a, b;
    double bulge = 0.0;
    bool circle = false;
    Rat Px, Py, Tx, Ty;
    Rat Cx, Cy, r2;
    long double x0 = 0, y0 = 0, x1 = 0, y1 = 0;     // a box that holds it
};

inline OSeg oseg(Point a, Point b, double bulge, double eps)
{
    OSeg o;
    o.a = a;
    o.b = b;
    o.bulge = bulge;
    const Rat ax_ = ro(a.x), ay_ = ro(a.y), bx = ro(b.x), by = ro(b.y);
    const Rat dx = bx - ax_, dy = by - ay_;
    o.Px = ax_;
    o.Py = ay_;
    o.Tx = dx;
    o.Ty = dy;
    if (bulge != 0.0) {
        const Rat be = ro(bulge), one = ri(1);
        const Rat k = (one - be * be) / (ri(4) * be);
        o.circle = true;
        o.Cx = (ax_ + bx) * ro(0.5) - k * dy;
        o.Cy = (ay_ + by) * ro(0.5) + k * dx;
        const Rat opb = one + be * be;
        o.r2 = (dx * dx + dy * dy) * opb * opb / (ri(16) * be * be);
        xo::reduce(o.Cx);
        xo::reduce(o.Cy);
        xo::reduce(o.r2);
    }
    const long double ldx = static_cast<long double>(b.x) - a.x, ldy = static_cast<long double>(b.y) - a.y;
    const long double g = std::fabs(static_cast<long double>(bulge)) * std::sqrt(ldx * ldx + ldy * ldy) * 0.5L * (1.0L + 1e-9L) + eps;
    o.x0 = std::min<long double>(a.x, b.x) - g;
    o.x1 = std::max<long double>(a.x, b.x) + g;
    o.y0 = std::min<long double>(a.y, b.y) - g;
    o.y1 = std::max<long double>(a.y, b.y) + g;
    return o;
}

inline bool boxesMeet(const OSeg& s, const OSeg& t)
{
    return s.x0 <= t.x1 && t.x0 <= s.x1 && s.y0 <= t.y1 && t.y0 <= s.y1;
}

// X on the curve of s: on the closed segment (strict: inside it, ends excluded).
inline bool onSeg(const OSeg& s, const OP& X, bool strict = false)
{
    if (s.circle) {
        const int c = sg(qr(s.Tx) * (X.y - qr(s.Py)) - qr(s.Ty) * (X.x - qr(s.Px)));
        const int v = c * (s.bulge > 0.0 ? 1 : -1);
        return strict ? v < 0 : v <= 0;
    }
    const bool vertical = s.a.x == s.b.x;
    const QS& k = vertical ? X.y : X.x;
    const int u = sg(k - qd(vertical ? s.a.y : s.a.x)) * sg(k - qd(vertical ? s.b.y : s.b.x));
    return strict ? u < 0 : u <= 0;
}

inline bool sameCurveO(const OSeg& s, const OSeg& t)
{
    if (s.circle != t.circle)
        return false;
    if (s.circle)
        return sg(s.Cx - t.Cx) == 0 && sg(s.Cy - t.Cy) == 0 && sg(s.r2 - t.r2) == 0;
    auto side = [&s](Point p) { return sg(s.Tx * (ro(p.y) - s.Py) - s.Ty * (ro(p.x) - s.Px)); };
    return side(t.a) == 0 && side(t.b) == 0;
}

// The common points of the curves of two segments: -1 for one curve, else their number, in the
// order of XPoint::Meet (along the line; for two circles along their radical axis directed to the
// right of the line from the first centre to the second).
inline int oMeet(const OSeg& a, const OSeg& b, std::vector<OP>& pts)
{
    pts.clear();
    if (!a.circle && !b.circle) {
        const Rat cr = a.Tx * b.Ty - a.Ty * b.Tx;
        if (sg(cr) == 0) {
            const Rat w = (b.Px - a.Px) * a.Ty - (b.Py - a.Py) * a.Tx;
            return sg(w) == 0 ? -1 : 0;
        }
        const Rat t = ((b.Px - a.Px) * b.Ty - (b.Py - a.Py) * b.Tx) / cr;
        pts.push_back(opR(a.Px + t * a.Tx, a.Py + t * a.Ty));
        return 1;
    }
    if (!a.circle || !b.circle) {
        const OSeg& L = a.circle ? b : a;
        const OSeg& C = a.circle ? a : b;
        const Rat ex = L.Px - C.Cx, ey = L.Py - C.Cy;
        const Rat al = L.Tx * L.Tx + L.Ty * L.Ty;
        const Rat be = L.Tx * ex + L.Ty * ey;
        const Rat ga = ex * ex + ey * ey - C.r2;
        Rat disc = be * be - al * ga;
        xo::reduce(disc);
        const int sd = sg(disc);
        if (sd < 0)
            return 0;
        const Rat ia = xo::inv(al);
        if (sd == 0) {
            const Rat t = (ri(0) - be) * ia;
            pts.push_back(opR(L.Px + t * L.Tx, L.Py + t * L.Ty));
            return 1;
        }
        const QS rt = xo::qsRoot(disc);
        for (int k = 0; k < 2; ++k) {
            const QS t = (qr(ri(0) - be) + (k == 0 ? -rt : rt)) * ia;
            pts.push_back(OP{qr(L.Px) + t * L.Tx, qr(L.Py) + t * L.Ty});
        }
        return 2;
    }
    const Rat dx = b.Cx - a.Cx, dy = b.Cy - a.Cy;
    const Rat L = dx * dx + dy * dy;
    if (sg(L) == 0)
        return sg(a.r2 - b.r2) == 0 ? -1 : 0;
    const Rat al = (a.r2 - b.r2 + L) / (ri(2) * L);
    Rat h2 = a.r2 / L - al * al;
    xo::reduce(h2);
    const int sh = sg(h2);
    if (sh < 0)
        return 0;
    const Rat x0 = a.Cx + al * dx, y0 = a.Cy + al * dy;
    if (sh == 0) {
        pts.push_back(opR(x0, y0));
        return 1;
    }
    const QS h = xo::qsRoot(h2);
    pts.push_back(OP{qr(x0) - h * dy, qr(y0) + h * dx});
    pts.push_back(OP{qr(x0) + h * dy, qr(y0) - h * dx});
    return 2;
}

// The oracle's value of a point of the kernel's P* (Double, Meet of two segment curves, Extreme).
inline bool oPoint(const XPoint& X, double eps, OP& out)
{
    switch (X.kind) {
    case XPoint::Kind::Double:
        out = op(X.p);
        return true;
    case XPoint::Kind::Meet: {
        std::vector<OP> pts;
        const int n = oMeet(oseg(X.c1.a, X.c1.b, X.c1.bulge, eps), oseg(X.c2.a, X.c2.b, X.c2.bulge, eps), pts);
        if (X.index < 0 || n <= X.index)
            return false;
        out = pts[static_cast<std::size_t>(X.index)];
        return true;
    }
    case XPoint::Kind::Extreme: {
        const OSeg c = oseg(X.c1.a, X.c1.b, X.c1.bulge, eps);
        if (!c.circle)
            return false;
        const QS r = xo::qsRoot(c.r2);
        out = OP{X.index < 0 ? qr(c.Cx) - r : qr(c.Cx) + r, qr(c.Cy)};
        return true;
    }
    default:
        return false;
    }
}

// ---- Vertices: a grid of cells of eps, for the nearest vertices of a point.

struct VertexGrid {
    double eps = 0.0;
    std::map<std::pair<long long, long long>, std::vector<std::int32_t>> cell;
    const std::vector<detail::Vertex>* v = nullptr;

    static long long key(long double x, double e) { return static_cast<long long>(std::floor(x / e)); }

    void build(const std::vector<detail::Vertex>& vx, double e)
    {
        v = &vx;
        eps = e;
        cell.clear();
        for (std::size_t i = 0; i < vx.size(); ++i)
            cell[{key(vx[i].p.x, e), key(vx[i].p.y, e)}].push_back(static_cast<std::int32_t>(i));
    }

    // The vertices in the 3 x 3 cells about (x, y), with their distances in eps (long double).
    void near(long double x, long double y, std::vector<std::pair<long double, std::int32_t>>& out) const
    {
        out.clear();
        const long long cx = key(x, eps), cy = key(y, eps);
        for (long long i = cx - 1; i <= cx + 1; ++i)
            for (long long j = cy - 1; j <= cy + 1; ++j) {
                const auto it = cell.find({i, j});
                if (it == cell.end())
                    continue;
                for (const std::int32_t k : it->second) {
                    const Point p = (*v)[static_cast<std::size_t>(k)].p;
                    const long double dx = (p.x - x) / eps, dy = (p.y - y) / eps;
                    out.emplace_back(std::sqrt(dx * dx + dy * dy), k);
                }
            }
        std::sort(out.begin(), out.end());
    }
};


inline std::vector<std::pair<std::int32_t, std::int32_t>> candidatePairs(const std::vector<OSeg>& s)
{
    std::vector<std::pair<std::int32_t, std::int32_t>> out;
    const std::size_t n = s.size();
    if (n < 400) {
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = i + 1; j < n; ++j)
                out.emplace_back(static_cast<std::int32_t>(i), static_cast<std::int32_t>(j));
        return out;
    }
    // Sorted by x0: every pair whose boxes meet.
    std::vector<std::int32_t> order(n);
    for (std::size_t i = 0; i < n; ++i)
        order[i] = static_cast<std::int32_t>(i);
    std::sort(order.begin(), order.end(), [&s](std::int32_t a, std::int32_t b) {
        return s[static_cast<std::size_t>(a)].x0 < s[static_cast<std::size_t>(b)].x0;
    });
    for (std::size_t i = 0; i < n; ++i) {
        const OSeg& A = s[static_cast<std::size_t>(order[i])];
        for (std::size_t j = i + 1; j < n; ++j) {
            const OSeg& B = s[static_cast<std::size_t>(order[j])];
            if (B.x0 > A.x1)
                break;
            if (boxesMeet(A, B))
                out.emplace_back(std::min(order[i], order[j]), std::max(order[i], order[j]));
        }
    }
    std::sort(out.begin(), out.end());
    return out;
}

// The input segments and points as the oracle reads them from the normalised input.
inline void oracleInput(const Workspace& ws, std::vector<Point>& points, std::vector<XSeg>& segs)
{
    points.clear();
    segs.clear();
    for (std::size_t i = 0; i < ws.normalized.size(); ++i) {
        const Path& path = ws.normalized[i];
        const std::size_t n = path.v.size();
        const std::size_t segsN = path.closed ? n : (n == 0 ? 0 : n - 1);
        for (std::size_t j = 0; j < n; ++j)
            points.push_back(Point{path.v[j].p.x - ws.arr.origin.x, path.v[j].p.y - ws.arr.origin.y});
        for (std::size_t j = 0; j < segsN && n >= 2; ++j) {
            XSeg s;
            const camclip::Vertex& u = path.v[j];
            const camclip::Vertex& w = path.v[j + 1 < n ? j + 1 : 0];
            s.a = Point{u.p.x - ws.arr.origin.x, u.p.y - ws.arr.origin.y};
            s.b = Point{w.p.x - ws.arr.origin.x, w.p.y - ws.arr.origin.y};
            s.bulge = u.bulge;
            s.path = static_cast<std::int32_t>(i);
            s.seg = static_cast<std::int32_t>(j);
            if (s.a.x == s.b.x && s.a.y == s.b.y)
                continue;
            segs.push_back(s);
        }
    }
    std::sort(points.begin(), points.end(), [](Point p, Point q) { return p.x < q.x || (p.x == q.x && p.y < q.y); });
    points.erase(std::unique(points.begin(), points.end(), [](Point p, Point q) { return p.x == q.x && p.y == q.y; }), points.end());
}

// ---- The struts by brute force (moved from t_construct N2.7 when t_cells came to build P* from
// the input and the struts without the code's segment list).

// The rules S-a and S-b by brute force over the oracle's input points pts
// and input segments in (in the order of the code's input segments, whose indices are the
// targets of crossing struts), against the struts of ws: the number of differences (a point the
// code does not know, a pair or crossing missing or extra, a pair made twice).
inline long strutRuleDifferences(const Workspace& ws, double eps, const std::vector<Point>& pts, const std::vector<OSeg>& in)
{
    const Rat eps2 = ro(eps) * ro(eps);
    const Rat reach2 = ri(9) / ri(4) * eps2;
    // The code's index of each oracle point (by its coordinates).
    std::map<std::pair<double, double>, std::int32_t> idx;
    for (std::size_t i = 0; i < ws.xpoint.size(); ++i)
        idx[{ws.xpoint[i].p.x, ws.xpoint[i].p.y}] = static_cast<std::int32_t>(i);
    auto code = [&idx](Point p) {
        const auto it = idx.find({p.x, p.y});
        return it == idx.end() ? -1 : it->second;
    };
    long diff = 0;
    for (const Point& p : pts)
        if (code(p) < 0)
            ++diff;
    std::vector<std::pair<std::int32_t, std::int32_t>> expPairs, expCross, gotPairs, gotCross;
    // S-a.
    for (std::size_t i = 0; i < pts.size(); ++i)
        for (std::size_t j = i + 1; j < pts.size(); ++j) {
            if (static_cast<long double>(pts[j].x) - pts[i].x > 2.0L * eps)
                break;                                      // sorted by x
            if (std::fabs(static_cast<long double>(pts[j].y) - pts[i].y) > 2.0L * eps)
                continue;
            const Rat dx = ro(pts[j].x) - ro(pts[i].x), dy = ro(pts[j].y) - ro(pts[i].y);
            if (sg(dx * dx + dy * dy - reach2) <= 0) {
                const std::int32_t a = code(pts[i]), b = code(pts[j]);
                expPairs.emplace_back(std::min(a, b), std::max(a, b));
            }
        }
    // S-b.
    for (const Point& p : pts) {
        for (std::size_t s = 0; s < in.size(); ++s) {
            const OSeg& S = in[s];
            if (p.x < S.x0 - eps || p.x > S.x1 + eps || p.y < S.y0 - eps || p.y > S.y1 + eps)
                continue;                                   // farther than eps beyond a box that holds S
            auto d2 = [&](Point q) {
                const Rat dx = ro(q.x) - ro(p.x), dy = ro(q.y) - ro(p.y);
                return dx * dx + dy * dy;
            };
            if (sg(d2(S.a) - reach2) <= 0 || sg(d2(S.b) - reach2) <= 0)
                continue;
            OP f;
            if (S.circle) {
                const Rat wx = ro(p.x) - S.Cx, wy = ro(p.y) - S.Cy;
                const Rat L = wx * wx + wy * wy;
                if (sg(L) == 0)
                    continue;
                Rat rad = S.r2 / L;
                xo::reduce(rad);
                const QS k = xo::qsRoot(rad);
                f = OP{qr(S.Cx) + k * wx, qr(S.Cy) + k * wy};
                if (!onSeg(S, f, true))
                    continue;                               // foot not inside S
                if (sg(L - S.r2) == 0)
                    continue;                               // on S
                const QS dd = xo::qsRoot(L) - xo::qsRoot(S.r2);
                if (sg(sq(dd) - qr(reach2)) > 0)
                    continue;
            } else {
                const Rat ex = ro(p.x) - S.Px, ey = ro(p.y) - S.Py;
                const Rat t = ex * S.Tx + ey * S.Ty, dd = S.Tx * S.Tx + S.Ty * S.Ty;
                if (sg(t) <= 0 || sg(t - dd) >= 0)
                    continue;
                const Rat cr = S.Tx * ey - S.Ty * ex;
                if (sg(cr) == 0)
                    continue;
                if (sg(cr * cr - reach2 * dd) > 0)
                    continue;
                const Rat u = t / dd;
                f = opR(S.Px + u * S.Tx, S.Py + u * S.Ty);
            }
            auto fd2 = [&f](Point q) { return sq(f.x - qd(q.x)) + sq(f.y - qd(q.y)); };
            const bool nearA = sg(fd2(S.a) - qr(eps2)) <= 0, nearB = sg(fd2(S.b) - qr(eps2)) <= 0;
            const std::int32_t a = code(p);
            if (nearA || nearB) {
                bool toA = nearA;
                if (nearA && nearB)
                    toA = sg(fd2(S.a) - fd2(S.b)) <= 0;
                const std::int32_t b = code(toA ? S.a : S.b);
                expPairs.emplace_back(std::min(a, b), std::max(a, b));
            } else {
                expCross.emplace_back(a, static_cast<std::int32_t>(s));
            }
        }
    }
    for (const XStrut& t : ws.xstrut) {
        if (t.rule == StrutCross)
            gotCross.emplace_back(t.from, t.target);
        else
            gotPairs.emplace_back(std::min(t.from, t.to), std::max(t.from, t.to));
    }
    auto norm = [](std::vector<std::pair<std::int32_t, std::int32_t>>& v, bool dedupe) {
        std::sort(v.begin(), v.end());
        if (dedupe)
            v.erase(std::unique(v.begin(), v.end()), v.end());
    };
    norm(expPairs, true);
    norm(expCross, false);
    norm(gotCross, false);
    const std::size_t gotN = gotPairs.size();
    norm(gotPairs, true);
    diff += static_cast<long>(gotN - gotPairs.size());   // a pair made twice
    if (gotPairs != expPairs || gotCross != expCross) {
        std::vector<std::pair<std::int32_t, std::int32_t>> d1, d2;
        std::set_symmetric_difference(gotPairs.begin(), gotPairs.end(), expPairs.begin(), expPairs.end(), std::back_inserter(d1));
        std::set_symmetric_difference(gotCross.begin(), gotCross.end(), expCross.begin(), expCross.end(), std::back_inserter(d2));
        diff += static_cast<long>(d1.size() + d2.size());
    }
    return diff;
}

// The ends of the struts of ws against the oracle's input (pts sorted as oracleInput sorts them,
// in as in strutRuleDifferences): a strut that does not start at its input point, a pair strut
// that does not end at its other input point, a crossing strut [p, E] whose ends are not strictly
// on opposite sides of the curve of its target or that does not meet the target's segment exactly
// once (inside it). The number of such struts.
inline long strutEndDefects(const Workspace& ws, double eps, const std::vector<Point>& pts, const std::vector<OSeg>& in)
{
    auto known = [&pts](Point p) {
        const auto it = std::lower_bound(pts.begin(), pts.end(), p,
                                         [](Point a, Point b) { return a.x < b.x || (a.x == b.x && a.y < b.y); });
        return it != pts.end() && it->x == p.x && it->y == p.y;
    };
    auto samePoint = [](Point a, Point b) { return a.x == b.x && a.y == b.y; };
    long bad = 0;
    std::vector<OP> mp;
    for (const XStrut& t : ws.xstrut) {
        if (t.from < 0 || static_cast<std::size_t>(t.from) >= ws.xpoint.size() || !samePoint(t.p, ws.xpoint[static_cast<std::size_t>(t.from)].p) ||
            !known(t.p)) {
            ++bad;
            continue;
        }
        if (t.rule != StrutCross) {
            if (t.to < 0 || static_cast<std::size_t>(t.to) >= ws.xpoint.size() || !samePoint(t.q, ws.xpoint[static_cast<std::size_t>(t.to)].p) ||
                !known(t.q))
                ++bad;
            continue;
        }
        if (t.target < 0 || static_cast<std::size_t>(t.target) >= in.size()) {
            ++bad;
            continue;
        }
        const OSeg T = oseg(t.p, t.q, 0.0, eps);
        const OSeg& S = in[static_cast<std::size_t>(t.target)];
        const int n = oMeet(T, S, mp);
        int on = 0;
        const OP* X = nullptr;
        for (const OP& m : mp)
            if (onSeg(T, m)) {
                ++on;
                X = &m;
            }
        if (n < 0 || on != 1 || !onSeg(S, *X)) {
            ++bad;
            continue;
        }
        auto side = [&S](Point p) {
            const OP P = op(p);
            if (S.circle)
                return sg(sq(P.x - qr(S.Cx)) + sq(P.y - qr(S.Cy)) - qr(S.r2));
            return sg(qr(S.Tx) * (P.y - qr(S.Py)) - qr(S.Ty) * (P.x - qr(S.Px)));
        };
        const int s1 = side(t.p), s2 = side(t.q);
        if (s1 == 0 || s1 != -s2)
            ++bad;
    }
    return bad;
}

} // namespace noracle
