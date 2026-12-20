// CamClip v1. SPDX-License-Identifier: MIT
//
// The difference in a window. See windowcut.h.

#include "boolean/windowcut.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <utility>

#include "arr/exact.h"
#include "arr/topology.h"
#include "core/pathops.h"
#include "core/region_access.h"
#include "core/threadstate.h"
#include "geom/arcmath.h"
#include "index/boxtree.h"

namespace camclip {
namespace detail {

namespace {

// Under this many segments staying out, the window is not worth its work.
constexpr std::size_t kLeastKept = 24;
constexpr int kRounds = 24;

struct WindowTestState {
    bool disabled = false;
    WindowCutCounts counts;
};

WindowTestState& testState()
{
    return perThread<WindowTestState>();
}

bool refuse(int reason)
{
    testState().counts.reason = reason;
    return false;
}

// A box that holds the segment: its chord's box grown by |h| (|dx| + |dy|) / 2, at least its
// sagitta, and a margin for the rounding.
Box roughBox(Point a, Point b, double h)
{
    Box r;
    r.xmin = a.x < b.x ? a.x : b.x;
    r.xmax = a.x < b.x ? b.x : a.x;
    r.ymin = a.y < b.y ? a.y : b.y;
    r.ymax = a.y < b.y ? b.y : a.y;
    if (h != 0.0) {
        const double g = 0.5000001 * std::fabs(h) * ((r.xmax - r.xmin) + (r.ymax - r.ymin));
        r.xmin -= g;
        r.xmax += g;
        r.ymin -= g;
        r.ymax += g;
    }
    return r;
}

bool holdsBox(const Box& outer, const Box& b)
{
    return b.xmin >= outer.xmin && b.xmax <= outer.xmax && b.ymin >= outer.ymin && b.ymax <= outer.ymax;
}

bool holdsPoint(const Box& b, Point p)
{
    return p.x >= b.xmin && p.x <= b.xmax && p.y >= b.ymin && p.y <= b.ymax;
}

// A segment as a rational quadratic in s in [0, 1]: with A half its sweep and c = cos A,
//   P(s) = (a (1-s)^2 + 2 s (1-s) W + b s^2) / ((1-s)^2 + 2 s (1-s) c + s^2),
// W = c (a + b) / 2 + sin A |b - a| / 2 n, n the normal on the side of the arc. It is well
// conditioned for an arc of any radius, and the half sweep from a to P(s) is
// atan2(s sin A, 1 - s + s cos A).
struct ArcCurve {
    Point  a, b;
    double h, c, sn;
    Point  W;        // for coordinates relative to a

    ArcCurve(Point a_, Point b_, double h_) : a(a_), b(b_), h(h_)
    {
        const double k = 1.0 + h * h;
        c = (1.0 - h * h) / k;
        sn = 2.0 * std::fabs(h) / k;
        const double dx = b.x - a.x, dy = b.y - a.y, f = h > 0.0 ? 0.5 * sn : -0.5 * sn;
        W = Point{0.5 * c * dx + f * dy, 0.5 * c * dy - f * dx};
    }
    Point at(double s) const
    {
        if (h == 0.0)
            return Point{a.x + s * (b.x - a.x), a.y + s * (b.y - a.y)};
        const double t = 1.0 - s, w = t * t + 2.0 * s * t * c + s * s;
        return Point{a.x + (2.0 * s * t * W.x + s * s * (b.x - a.x)) / w,
                     a.y + (2.0 * s * t * W.y + s * s * (b.y - a.y)) / w};
    }
    double halfSweep(double s) const { return std::atan2(s * sn, (1.0 - s) + s * c); }
    // The bulge of the part from s0 to s1.
    double part(double s0, double s1) const
    {
        if (h == 0.0)
            return 0.0;
        const double q = std::tan(0.5 * (halfSweep(s1) - halfSweep(s0)));
        return h > 0.0 ? q : -q;
    }
    // Where it meets the line coordinate = v (axis 0: x): the parameters in [0, 1].
    int meets(int axis, double v, double out[2]) const
    {
        // Relative to v: the ends u and z, the middle term m = W - c v.
        const double u = (axis == 0 ? a.x : a.y) - v, z = (axis == 0 ? b.x : b.y) - v;
        int n = 0;
        auto add = [&](double s) {
            if (s >= 0.0 && s <= 1.0)
                out[n++] = s;
        };
        if (h == 0.0) {
            if (u != z)
                add(u / (u - z));
            return n;
        }
        const double m = (axis == 0 ? W.x : W.y) + c * u;
        const double A = u + z - 2.0 * m, B = 2.0 * (m - u), D = B * B - 4.0 * A * u;
        if (!(D >= 0.0))
            return 0;
        const double q = -0.5 * (B + (B >= 0.0 ? std::sqrt(D) : -std::sqrt(D)));
        if (q != 0.0)
            add(u / q);
        if (A != 0.0)
            add(q / A);
        return n;
    }
};

struct Crossing {
    double s;
    Point  p;
    double at;
};

// The places where the segment crosses the sides of R, along it: -1 where one is within m of a
// corner, or there are more than two.
int crossingsOf(const ArcCurve& c, const Box& R, double m, Crossing out[2])
{
    int n = 0;
    for (int side = 0; side < 4; ++side) {
        const int axis = side == 0 || side == 2 ? 1 : 0;
        const double v = side == 0 ? R.ymin : side == 1 ? R.xmax : side == 2 ? R.ymax : R.xmin;
        const double lo = axis == 0 ? R.ymin : R.xmin, hi = axis == 0 ? R.ymax : R.xmax;
        double s[2];
        const int k = c.meets(axis, v, s);
        for (int i = 0; i < k; ++i) {
            Point p = c.at(s[i]);
            (axis == 0 ? p.x : p.y) = v;
            const double w = axis == 0 ? p.y : p.x;
            if (!(w >= lo - m && w <= hi + m))
                continue;
            if (!(w > lo + m && w < hi - m) || n == 2)
                return -1;
            const double f = (w - lo) / (hi - lo);
            out[n].s = s[i];
            out[n].p = p;
            out[n].at = side + (side < 2 ? f : 1.0 - f);
            ++n;
        }
    }
    if (n == 2 && out[0].s > out[1].s)
        std::swap(out[0], out[1]);
    return n;
}

camclip::Vertex vertexAt(Point p, double bulge, const Tag& tag)
{
    camclip::Vertex v;
    v.p = p;
    v.bulge = bulge;
    v.tag = tag;
    return v;
}

Point cornerOf(const Box& R, int k)
{
    switch (k & 3) {
    case 0: return Point{R.xmin, R.ymin};
    case 1: return Point{R.xmax, R.ymin};
    case 2: return Point{R.xmax, R.ymax};
    default: return Point{R.xmin, R.ymax};
    }
}

int sideOf(const WindowPort& p) { return static_cast<int>(std::floor(p.at)); }

// Whether the loop `inner` lies inside the loop `outer`, two loops that do not cross: by the first
// vertex of `inner` that is not on `outer`.
bool loopInside(const Path& inner, const Path& outer, const Box& outerBox)
{
    for (const camclip::Vertex& v : inner.v) {
        if (!holdsPoint(outerBox, v.p))
            return false;
        const Location l = locateLoop(outer, v.p, 0.0);
        if (l != Location::OnBoundary)
            return l == Location::Inside;
    }
    return false;
}

struct Side {
    Point  a, b;
    double h;
};

Side segAt(const std::vector<camclip::Vertex>& v, std::size_t j)
{
    return Side{v[j].p, v[j + 1 < v.size() ? j + 1 : 0].p, v[j].bulge};
}

std::uint64_t mixedBits(double x)
{
    std::uint64_t u = 0;
    x += 0.0;                                      // -0 is 0
    std::memcpy(&u, &x, sizeof u);
    u ^= u >> 32;
    u *= 0x9E3779B97F4A7C15u;
    return u ^ (u >> 29);
}

// Whether loops that touch make a ring of an outer loop and holes of it: then the region between
// them is in pieces that hang together by points alone. parent[i] < 0 at the top; hole[i] tells the
// holes. One loop passes no point twice.
bool touchingRing(const std::vector<Contour>& c, const std::vector<int>& parent, const std::vector<std::uint8_t>& hole)
{
    std::size_t total = 0;
    bool holes = false;
    for (std::size_t i = 0; i < c.size(); ++i) {
        total += c[i].path.v.size();
        holes = holes || hole[i];
    }
    if (!holes)
        return false;
    struct Entry {
        const Point* p = nullptr;
        std::int32_t loop = -1;
    };
    std::size_t size = 16;
    while (size < 2 * total)
        size *= 2;
    std::vector<Entry> table(size);
    std::vector<std::int32_t> set(c.size());
    for (std::size_t i = 0; i < set.size(); ++i)
        set[i] = static_cast<std::int32_t>(i);
    auto root = [&](std::int32_t i) {
        while (set[static_cast<std::size_t>(i)] != i)
            i = set[static_cast<std::size_t>(i)] = set[static_cast<std::size_t>(set[static_cast<std::size_t>(i)])];
        return i;
    };
    auto outer = [&](std::int32_t i) { return hole[static_cast<std::size_t>(i)] ? parent[static_cast<std::size_t>(i)] : i; };
    for (std::size_t i = 0; i < c.size(); ++i) {
        const std::int32_t me = static_cast<std::int32_t>(i);
        for (const camclip::Vertex& v : c[i].path.v) {
            std::size_t k = static_cast<std::size_t>(mixedBits(v.p.x) * 3 + mixedBits(v.p.y)) & (size - 1);
            while (table[k].p && !(same(*table[k].p, v.p) && outer(table[k].loop) == outer(me)))
                k = (k + 1) & (size - 1);
            if (!table[k].p) {
                table[k].p = &v.p;
                table[k].loop = me;
                continue;
            }
            const std::int32_t x = root(me), y = root(table[k].loop);
            if (x == y)
                return true;
            set[static_cast<std::size_t>(x)] = y;
        }
    }
    return false;
}

// Whether the line from p to q, one of them an end of S, is a part of S: within 3/2 eps of it. An arc
// is never cut beside a side of R (planWindowCut).
bool partOf(const Side& S, Point p, Point q, double eps)
{
    return S.h == 0.0 && xInside(XPrim::arcOf(XCurve::segment(p, q, 0.0)), XCurve::segment(S.a, S.b, 0.0), XLen{3, -1}, eps);
}

// A closed walk cut into loops that pass no point twice. `at` lists the vertices that may be at a
// point of another. The walk does not cross itself, so neither do the loops.
void splitAtRepeats(std::vector<camclip::Vertex>& w, std::vector<std::size_t>& at, std::vector<Path>& loops)
{
    std::sort(at.begin(), at.end(), [&](std::size_t i, std::size_t j) {
        return lexLess(w[i].p, w[j].p) || (same(w[i].p, w[j].p) && i < j);
    });
    std::vector<std::int32_t> point(w.size(), -1);       // the number of a repeated point
    std::int32_t points = 0;
    for (std::size_t k = 0; k + 1 < at.size(); ++k)
        if (same(w[at[k]].p, w[at[k + 1]].p)) {
            if (point[at[k]] < 0)
                point[at[k]] = points++;
            point[at[k + 1]] = point[at[k]];
        }
    Path rest;
    rest.closed = true;
    if (points == 0) {
        rest.v.swap(w);
        loops.push_back(std::move(rest));
        return;
    }
    std::vector<std::ptrdiff_t> open(static_cast<std::size_t>(points), -1);     // its place in rest.v
    std::vector<std::int32_t> ids;                                             // of the vertices of rest.v
    for (std::size_t i = 0; i < w.size(); ++i) {
        const std::int32_t q = point[i];
        if (q >= 0 && open[static_cast<std::size_t>(q)] >= 0) {
            const std::ptrdiff_t from = open[static_cast<std::size_t>(q)];
            Path loop;
            loop.closed = true;
            loop.v.assign(rest.v.begin() + from, rest.v.end());
            loops.push_back(std::move(loop));
            for (std::size_t k = static_cast<std::size_t>(from); k < ids.size(); ++k)
                if (ids[k] >= 0)
                    open[static_cast<std::size_t>(ids[k])] = -1;
            rest.v.resize(static_cast<std::size_t>(from));
            ids.resize(static_cast<std::size_t>(from));
        }
        if (q >= 0)
            open[static_cast<std::size_t>(q)] = static_cast<std::ptrdiff_t>(rest.v.size());
        rest.v.push_back(w[i]);
        ids.push_back(q);
    }
    loops.push_back(std::move(rest));
}

} // namespace

void setWindowCutForTest(bool enabled) { testState().disabled = !enabled; }
bool windowCutEnabled() { return !testState().disabled; }
WindowCutCounts& windowCutCounts() { return testState().counts; }

bool planWindowCut(const Region& subject, const Box& K, double eps, WindowCut& plan)
{
    plan = WindowCut();
    const std::vector<Contour>& c = subject.contours();
    const std::size_t n = c.size();
    std::size_t total = 0;
    for (const Contour& x : c)
        total += x.path.v.size();
    if (K.empty() || total < kLeastKept + 8)
        return false;
    const double m = 32.0 * eps, size = std::max(K.xmax - K.xmin, K.ymax - K.ymin);
    // Four unequal margins, so that the sides do not fall on the lines of a drawing's grid.
    Box R;
    R.xmin = K.xmin - (2.0 * m + 0.0311 * size);
    R.xmax = K.xmax + (2.0 * m + 0.0373 * size);
    R.ymin = K.ymin - (2.0 * m + 0.0337 * size);
    R.ymax = K.ymax + (2.0 * m + 0.0293 * size);
    // An arc or a sloping line that comes near K goes in whole: trimmed, it would be a curve some
    // roundings away from itself, which beside a tangency moves its meets by their square root.
    const Box near = BoxTree::grown(K, m);
    for (const Contour& x : c) {
        if (!BoxTree::meet(x.bounds, near))
            continue;
        const std::vector<camclip::Vertex>& v = x.path.v;
        for (std::size_t j = 0; j < v.size(); ++j) {
            const Side t = segAt(v, j);
            if ((t.h == 0.0 && (t.a.x == t.b.x || t.a.y == t.b.y)) || !BoxTree::meet(roughBox(t.a, t.b, t.h), near))
                continue;
            Crossing x2[2];
            if (holdsPoint(near, t.a) || holdsPoint(near, t.b) || crossingsOf(ArcCurve(t.a, t.b, t.h), near, 0.0, x2) != 0)
                extendBox(R, BoxTree::grown(segBounds(t.a, t.b, t.h), 8.0 * m));
        }
    }
    plan.kind.assign(n, WindowCut::Outside);

    bool good = false;
    for (int round = 0; round < kRounds && !good; ++round) {
        if (!std::isfinite(R.xmin) || !std::isfinite(R.xmax) || !std::isfinite(R.ymin) || !std::isfinite(R.ymax))
            return false;
        const Box wide = BoxTree::grown(R, m), narrow = BoxTree::grown(R, -m);
        auto inside = [&](Point p) { return holdsPoint(narrow, p); };
        auto outside = [&](Point p) { return !holdsPoint(wide, p); };
        Box more;                                  // what R is to hold as well
        plan.ports.clear();
        plan.kept = 0;
        plan.keptLoops = 0;
        for (std::size_t i = 0; i < n && more.empty(); ++i) {
            const std::vector<camclip::Vertex>& v = c[i].path.v;
            if (!BoxTree::meet(c[i].bounds, wide)) {
                plan.kind[i] = WindowCut::Outside;
                plan.kept += v.size();
                ++plan.keptLoops;
                continue;
            }
            if (holdsBox(narrow, c[i].bounds)) {
                plan.kind[i] = WindowCut::Inside;
                continue;
            }
            std::size_t in = 0;
            const std::size_t firstPort = plan.ports.size();
            for (std::size_t j = 0; j < v.size(); ++j) {
                const Point a = v[j].p, b = v[j + 1 < v.size() ? j + 1 : 0].p;
                const double h = v[j].bulge;
                const Box box = roughBox(a, b, h);
                if (!BoxTree::meet(box, wide))
                    continue;
                if (holdsBox(narrow, box)) {
                    ++in;
                    continue;
                }
                if (!(std::fabs(h) <= 1.0))
                    return false;
                const bool ia = inside(a), ib = inside(b);
                if ((!ia && !outside(a)) || (!ib && !outside(b))) {
                    // An end beside a side of R: the side goes past it.
                    for (const Point p : {a, b})
                        if (!inside(p) && !outside(p))
                            extendBox(more, BoxTree::grown(Box{p.x, p.y, p.x, p.y}, 8.0 * m + 0.0071 * size));
                    break;
                }
                const ArcCurve q(a, b, h);
                Crossing x[2];
                if (!ia && !ib && crossingsOf(q, wide, 0.0, x) == 0)
                    continue;                      // beside R, a corner of its box in it
                const int k = crossingsOf(q, R, m, x), want = (ia ? 0 : 1) + (ib ? 0 : 1);
                if (k != want) {
                    if (!(ia && ib) && round < 8)
                        more = BoxTree::grown(R, 8.0 * m + 0.0053 * (round + 1) * size);
                    else
                        extendBox(more, BoxTree::grown(segBounds(a, b, h), 8.0 * m));
                    break;
                }
                if (k == 0) {                      // inside, though its rough box is not
                    const Box exact = segBounds(a, b, h);
                    if (!holdsBox(narrow, exact)) {
                        extendBox(more, BoxTree::grown(exact, 8.0 * m));
                        break;
                    }
                    ++in;
                    continue;
                }
                for (int e = 0; e < k; ++e) {
                    WindowPort p;
                    p.p = x[e].p;
                    p.at = x[e].at;
                    p.loop = static_cast<std::int32_t>(i);
                    p.seg = static_cast<std::int32_t>(j);
                    p.out = !ib && (ia || e == 1);
                    plan.ports.push_back(p);
                }
            }
            if (!more.empty())
                break;
            const std::size_t np = plan.ports.size() - firstPort;
            if (np == 0 && in > 0)                 // a loop has no way in but through a side
                return false;
            plan.kind[i] = np > 0 ? WindowCut::Crossing : WindowCut::Outside;
            plan.kept += v.size() - in;
            if (np == 0)
                ++plan.keptLoops;
            for (std::size_t k = 0; k < np; ++k) {
                WindowPort& p = plan.ports[firstPort + k];
                p.nextInLoop = static_cast<std::int32_t>(firstPort + (k + 1) % np);
                if (np < 2 || p.out == plan.ports[static_cast<std::size_t>(p.nextInLoop)].out)
                    return false;
            }
        }
        if (more.empty())
            good = true;
        else
            extendBox(R, more);
    }
    // A segment that crosses counts as kept, and costs as much as one that enters.
    if (!good || plan.kept < kLeastKept + plan.ports.size())
        return false;
    plan.R = R;

    const std::size_t np = plan.ports.size();
    std::vector<std::int32_t> order(np);
    for (std::size_t k = 0; k < np; ++k)
        order[k] = static_cast<std::int32_t>(k);
    std::sort(order.begin(), order.end(), [&](std::int32_t a, std::int32_t b) {
        return plan.ports[static_cast<std::size_t>(a)].at < plan.ports[static_cast<std::size_t>(b)].at;
    });
    for (std::size_t k = 0; k < np; ++k) {
        WindowPort& p = plan.ports[static_cast<std::size_t>(order[k])];
        const WindowPort& q = plan.ports[static_cast<std::size_t>(order[(k + 1) % np])];
        p.nextOnR = order[(k + 1) % np];
        p.corners = sideOf(q) - sideOf(p) + (k + 1 == np ? 4 : 0);
        // With the material on its left the boundary goes out and comes back in turn round R.
        if (p.out == q.out)
            return false;
        if (p.corners == 0 && !(std::fabs(q.p.x - p.p.x) + std::fabs(q.p.y - p.p.y) > m))
            return false;
    }

    if (np == 0) {
        // No boundary of a loop outside R is in it: it lies in the material or beside it.
        const Point p = cornerOf(R, 0);
        int depth = -1;
        for (std::size_t i = 0; i < n; ++i)
            if (plan.kind[i] == WindowCut::Outside && c[i].depth > depth && holdsPoint(c[i].bounds, p) &&
                locateLoop(c[i].path, p, 0.0) == Location::Inside)
                depth = c[i].depth;
        plan.whole = depth >= 0 && depth % 2 == 0;
        if (plan.whole) {
            Path f;
            f.closed = true;
            for (int k = 0; k < 4; ++k)
                f.v.push_back(vertexAt(cornerOf(R, k), 0.0, Tag()));
            plan.paths.push_back(std::move(f));
        }
        return true;
    }

    // The loops of A' with a side of R.
    std::vector<std::uint8_t> done(np, 0);
    for (std::size_t k0 = 0; k0 < np; ++k0) {
        if (plan.ports[k0].out || done[k0])
            continue;
        Path f;
        f.closed = true;
        std::size_t k = k0;
        do {
            done[k] = 1;
            const WindowPort& in = plan.ports[k];
            const WindowPort& ot = plan.ports[static_cast<std::size_t>(in.nextInLoop)];
            const std::vector<camclip::Vertex>& v = c[static_cast<std::size_t>(in.loop)].path.v;
            const std::size_t nv = v.size(), i = static_cast<std::size_t>(in.seg), o = static_cast<std::size_t>(ot.seg);
            Crossing x[2];
            const Side si = segAt(v, i), so = segAt(v, o);
            const ArcCurve ci(si.a, si.b, si.h), co(so.a, so.b, so.h);
            const int ki = crossingsOf(ci, R, m, x);
            if (i == o && ki == 2) {
                f.v.push_back(vertexAt(in.p, ci.part(x[0].s, x[1].s), v[i].tag));
            } else {
                f.v.push_back(vertexAt(in.p, ci.part(x[0].s, 1.0), v[i].tag));
                for (std::size_t j = i + 1 < nv ? i + 1 : 0; j != o; j = j + 1 < nv ? j + 1 : 0)
                    f.v.push_back(v[j]);
                crossingsOf(co, R, m, x);
                f.v.push_back(vertexAt(v[o].p, co.part(0.0, x[0].s), v[o].tag));
            }
            f.v.push_back(vertexAt(ot.p, 0.0, Tag()));
            for (int q = 0; q < ot.corners; ++q)
                f.v.push_back(vertexAt(cornerOf(R, sideOf(ot) + 1 + q), 0.0, Tag()));
            k = static_cast<std::size_t>(ot.nextOnR);
        } while (k != k0 && !done[k]);
        if (k != k0)
            return false;
        plan.paths.push_back(std::move(f));
    }
    return true;
}

bool assembleWindowCut(const Region& arrangement, const Region& subject, const WindowCut& plan, double eps,
                       Region& out)
{
    const std::vector<Contour>& c = subject.contours();
    const std::vector<Contour>& r = arrangement.contours();
    const std::vector<WindowPort>& ports = plan.ports;
    const std::size_t np = ports.size();
    const long long kernelErrors0 = xKernelErrors();
    const Box reach = BoxTree::grown(plan.R, 8.0 * eps);

    std::vector<Side> inner;                        // of the result inside R, but the crossing ones
    std::vector<Contour> res;
    enum Origin : std::uint8_t { FromR, Joined, Kept };
    std::vector<std::uint8_t> from, hole;          // per loop of res

    // Item 1. The loops of the arrangement: the sides of R taken out, the stretches between ports.
    std::vector<std::int32_t> byPlace(np);
    for (std::size_t k = 0; k < np; ++k)
        byPlace[k] = static_cast<std::int32_t>(k);
    auto portPoint = [&](std::int32_t k) { return ports[static_cast<std::size_t>(k)].p; };
    std::sort(byPlace.begin(), byPlace.end(),
              [&](std::int32_t a, std::int32_t b) { return lexLess(portPoint(a), portPoint(b)); });
    auto portAt = [&](Point p) {
        const auto it = std::lower_bound(byPlace.begin(), byPlace.end(), p,
                                         [&](std::int32_t k, Point q) { return lexLess(portPoint(k), q); });
        return it != byPlace.end() && same(portPoint(*it), p) ? *it : -1;
    };
    struct Stretch {
        std::int32_t loop = -1;                    // of the arrangement
        std::size_t  first = 0, count = 0;         // its vertices, the two ports included
        std::int32_t end = -1;                     // the port it ends at
        bool         used = false;
    };
    std::vector<Stretch> stretch(np);              // by the port where it begins
    std::vector<std::int32_t> place(r.size(), -1);
    bool frameSeen = false;
    std::size_t stretches = 0;
    for (std::size_t i = 0; i < r.size(); ++i) {
        const std::vector<camclip::Vertex>& v = r[i].path.v;
        const std::size_t nv = v.size();
        if (plan.whole && !frameSeen && r[i].depth == 0 && nv == 4) {
            bool frame = true;
            for (int k = 0; k < 4; ++k)
                frame = frame && v[static_cast<std::size_t>(k)].bulge == 0.0 &&
                        same(v[static_cast<std::size_t>(k)].p, cornerOf(plan.R, k));
            if (frame) {
                frameSeen = true;
                continue;
            }
        }
        std::size_t start = nv;
        for (std::size_t j = 0; j < nv && start == nv && np > 0; ++j) {
            const std::int32_t k = portAt(v[j].p);
            if (k >= 0 && !ports[static_cast<std::size_t>(k)].out)
                start = j;
        }
        if (start == nv) {
            if (!holdsBox(reach, r[i].bounds))
                return refuse(1);
            for (std::size_t j = 0; j < nv; ++j)
                inner.push_back(segAt(v, j));
            place[i] = static_cast<std::int32_t>(res.size());
            res.push_back(r[i]);
            from.push_back(FromR);
            hole.push_back(r[i].isHole() ? 1 : 0);
            continue;
        }
        std::size_t j = 0;
        while (j < nv) {
            const std::int32_t k = portAt(v[(start + j) % nv].p);
            if (k < 0 || ports[static_cast<std::size_t>(k)].out || stretch[static_cast<std::size_t>(k)].loop >= 0)
                return refuse(2);
            Stretch& s = stretch[static_cast<std::size_t>(k)];
            ++stretches;
            s.loop = static_cast<std::int32_t>(i);
            s.first = (start + j) % nv;
            std::int32_t e = -1;
            for (s.count = 1; e < 0; ++s.count) {
                if (j + s.count >= nv)
                    return refuse(3);
                const Point p = v[(start + j + s.count) % nv].p;
                e = portAt(p);
                if (e < 0 && !holdsPoint(reach, p))
                    return refuse(4);
            }
            const WindowPort& E = ports[static_cast<std::size_t>(e)];
            if (!E.out)
                return refuse(5);
            s.end = e;
            j += s.count;                          // past the port
            if (v[(start + j - 1) % nv].bulge != 0.0)
                return refuse(6);
            for (int q = 0; q < E.corners; ++q, ++j) {
                const camclip::Vertex& w = v[(start + j) % nv];
                if (j >= nv || w.bulge != 0.0 || !same(w.p, cornerOf(plan.R, sideOf(E) + 1 + q)))
                    return refuse(7);
            }
            if (j > nv || !same(v[(start + j) % nv].p, portPoint(E.nextOnR)))
                return refuse(8);
        }
    }
    if (plan.whole && !frameSeen)
        return refuse(9);
    if (2 * stretches != np)
        return refuse(10);

    // The joined loops. Item 2.
    struct Cross {
        Side  s;
        bool cut;
    };
    std::vector<Cross> crossing;
    for (std::size_t k0 = 0; k0 < np; ++k0) {
        if (ports[k0].out || stretch[k0].used)
            continue;
        // A loop of the subject passes no point twice, so a point can repeat inside R only, unless
        // stretches of several loops are joined.
        std::vector<camclip::Vertex> w;
        std::vector<std::size_t> nearR;
        bool several = false;
        std::size_t k = k0;
        do {
            Stretch& s = stretch[k];
            if (s.used || s.loop < 0)
                return refuse(11);
            s.used = true;
            const std::vector<camclip::Vertex>& v = r[static_cast<std::size_t>(s.loop)].path.v;
            auto at = [&](std::size_t q) -> const camclip::Vertex& { return v[(s.first + q) % v.size()]; };
            const WindowPort &I = ports[k], &O = ports[static_cast<std::size_t>(s.end)];
            several = several || I.loop != ports[k0].loop || O.loop != I.loop;
            const std::vector<camclip::Vertex>& u = c[static_cast<std::size_t>(I.loop)].path.v;
            const std::vector<camclip::Vertex>& z = c[static_cast<std::size_t>(O.loop)].path.v;
            const std::size_t iSeg = static_cast<std::size_t>(I.seg), oSeg = static_cast<std::size_t>(O.seg);
            const Side SI = segAt(u, iSeg), SO = segAt(z, oSeg);
            // The whole segment, or its part from p to q.
            auto put = [&](const Side& S, const camclip::Vertex& source, bool whole, Point p, Point q) {
                camclip::Vertex x = source;
                bool good = true;
                if (!whole) {
                    x.p = p;
                    good = partOf(S, p, q, eps);
                }
                w.push_back(x);
                crossing.push_back(Cross{whole ? S : Side{p, q, x.bulge}, !whole});
                return good;
            };
            if (s.count == 2) {                    // straight from port to port
                if (I.loop != O.loop || I.seg != O.seg)
                    return refuse(12);
                put(SI, u[iSeg], true, SI.a, SI.b);
            } else {
                const Point first = at(1).p, last = at(s.count - 2).p;
                if (!put(SI, u[iSeg], same(first, SI.b), SI.a, first))
                    return refuse(13);
                for (std::size_t q = 1; q + 2 < s.count; ++q) {
                    nearR.push_back(w.size());
                    w.push_back(at(q));
                    inner.push_back(Side{at(q).p, at(q + 1).p, at(q).bulge});
                }
                nearR.push_back(w.size());
                if (!put(SO, z[oSeg], same(last, SO.a), last, SO.b))
                    return refuse(14);
            }
            // The subject outside R, up to where it comes back.
            const std::size_t nextIn = static_cast<std::size_t>(O.nextInLoop);
            const std::size_t stop = static_cast<std::size_t>(ports[nextIn].seg);
            for (std::size_t j = oSeg + 1 < z.size() ? oSeg + 1 : 0; j != stop; j = j + 1 < z.size() ? j + 1 : 0)
                w.push_back(z[j]);
            k = nextIn;
        } while (k != k0);
        if (several) {
            nearR.resize(w.size());
            for (std::size_t j = 0; j < w.size(); ++j)
                nearR[j] = j;
        }
        std::vector<Path> loops;
        splitAtRepeats(w, nearR, loops);
        for (Path& loop : loops) {
            Contour N;
            N.path = std::move(loop);
            if (N.path.v.size() < 2)
                return refuse(15);
            N.bounds = pathBoundsExact(N.path);
            N.area = pathArea(N.path);
            // Item 5, first with a bound of the length that holds for any loop of so many segments.
            const double diag = (N.bounds.xmax - N.bounds.xmin) + (N.bounds.ymax - N.bounds.ymin);
            if (!(std::fabs(N.area) > 2.0 * eps * diag * static_cast<double>(N.path.v.size())) &&
                !(std::fabs(N.area) > eps * pathLength(N.path) * (1.0 + 0x1p-30)))
                return refuse(15);
            hole.push_back(N.area < 0.0 ? 1 : 0);
            from.push_back(Joined);
            res.push_back(std::move(N));
        }
    }

    // Item 3. The crossing segments.
    std::vector<Box> crossBox;
    Box cutBox;
    for (const Cross& x : crossing) {
        crossBox.push_back(storedSegmentBox(x.s.a, x.s.b, x.s.h));
        if (x.cut)
            extendBox(cutBox, crossBox.back());
    }
    auto bad = [&](const Side& s, const Side& t) {
        return storedSegmentsMeetBadly(s.a, s.b, s.h, t.a, t.b, t.h, eps);
    };
    for (const Side& t : inner) {
        const Box b = storedSegmentBox(t.a, t.b, t.h);
        for (std::size_t i = 0; i < crossing.size(); ++i)
            if (BoxTree::meet(b, crossBox[i]) && bad(crossing[i].s, t))
                return refuse(16);
    }
    for (std::size_t i = 0; i < crossing.size(); ++i)
        for (std::size_t j = i + 1; j < crossing.size(); ++j)
            if ((crossing[i].cut || crossing[j].cut) && BoxTree::meet(crossBox[i], crossBox[j]) &&
                bad(crossing[i].s, crossing[j].s))
                return refuse(17);
    if (!cutBox.empty()) {
        auto clear = [&](const Side& t) {           // a segment outside R, against the cut ones
            if (!BoxTree::meet(roughBox(t.a, t.b, t.h), cutBox))
                return true;
            const Box b = storedSegmentBox(t.a, t.b, t.h);
            for (std::size_t q = 0; q < crossing.size(); ++q)
                if (crossing[q].cut && BoxTree::meet(b, crossBox[q]) && bad(crossing[q].s, t))
                    return false;
            return true;
        };
        for (std::size_t i = 0; i < c.size(); ++i)
            if (plan.kind[i] == WindowCut::Outside && BoxTree::meet(c[i].bounds, cutBox))
                for (std::size_t j = 0; j < c[i].path.v.size(); ++j)
                    if (!clear(segAt(c[i].path.v, j)))
                        return refuse(18);
        for (const WindowPort& O : ports) {
            if (!O.out)
                continue;
            const std::vector<camclip::Vertex>& v = c[static_cast<std::size_t>(O.loop)].path.v;
            const std::size_t stop = static_cast<std::size_t>(ports[static_cast<std::size_t>(O.nextInLoop)].seg);
            for (std::size_t j = (static_cast<std::size_t>(O.seg) + 1) % v.size(); j != stop; j = j + 1 < v.size() ? j + 1 : 0)
                if (!clear(segAt(v, j)))
                    return refuse(19);
        }
    }
    if (xKernelErrors() != kernelErrors0)
        return refuse(20);

    // Item 4. The subject's loops outside R, then every parent.
    const std::size_t made = res.size();
    std::vector<std::int32_t> keptAt(c.size(), -1);
    for (std::size_t i = 0; i < c.size(); ++i)
        if (plan.kind[i] == WindowCut::Outside) {
            keptAt[i] = static_cast<std::int32_t>(res.size());
            res.push_back(c[i]);
            from.push_back(Kept);
            hole.push_back(c[i].isHole() ? 1 : 0);
        }
    std::vector<int> parent(res.size(), -1);
    // Where one loop of the subject crosses R and one loop was joined from it, the two are the same
    // outside R, and so is what they hold there: they differ by a cycle in R. Each has the place of
    // the other among the loops that stayed out.
    int onlyOld = -1, onlyNew = -1, oldCount = 0, newCount = 0;
    for (std::size_t i = 0; i < c.size(); ++i)
        if (plan.kind[i] == WindowCut::Crossing) {
            onlyOld = static_cast<int>(i);
            ++oldCount;
        }
    for (std::size_t q = 0; q < made; ++q)
        if (from[q] == Joined) {
            onlyNew = static_cast<int>(q);
            ++newCount;
        }
    const bool alike = oldCount == 1 && newCount == 1;
    if (alike)
        keptAt[static_cast<std::size_t>(onlyOld)] = onlyNew;
    auto above = [&](std::size_t i) {              // the nearest loop round the subject's loop i that is still there
        int p = c[i].parent;
        while (p >= 0 && keptAt[static_cast<std::size_t>(p)] < 0)
            p = c[static_cast<std::size_t>(p)].parent;
        return p < 0 ? -1 : keptAt[static_cast<std::size_t>(p)];
    };
    auto size = [&](int q) { return std::fabs(res[static_cast<std::size_t>(q)].area); };
    // The smallest joined loop, or kept loop if `keptToo`, that holds the loop i.
    auto innermost = [&](std::size_t i, bool keptToo) {
        int best = -1;
        for (std::size_t q = 0; q < (keptToo ? res.size() : made); ++q) {
            if (q == i || from[q] == FromR || !holdsBox(res[q].bounds, res[i].bounds) ||
                (best >= 0 && !(size(static_cast<int>(q)) < size(best))))
                continue;
            if (loopInside(res[i].path, res[q].path, res[q].bounds))
                best = static_cast<int>(q);
        }
        return best;
    };
    if (res.size() > 1) {
        for (std::size_t i = 0; i < r.size(); ++i) {
            if (place[i] < 0)
                continue;
            const std::size_t q = static_cast<std::size_t>(place[i]);
            const int p = r[i].parent;
            parent[q] = p >= 0 && place[static_cast<std::size_t>(p)] >= 0 ? place[static_cast<std::size_t>(p)] : innermost(q, true);
        }
        for (std::size_t q = 0; q < made; ++q)
            if (from[q] == Joined)
                parent[q] = alike ? above(static_cast<std::size_t>(onlyOld)) : innermost(q, true);
        for (std::size_t i = 0; i < c.size(); ++i) {
            if (plan.kind[i] != WindowCut::Outside)
                continue;
            const std::size_t q = static_cast<std::size_t>(keptAt[i]);
            const int g = above(i), j = np > 0 && !alike ? innermost(q, false) : -1;
            parent[q] = j < 0 ? g : (g < 0 || size(j) < size(g) ? j : g);
        }
    }
    for (std::size_t i = 0; i < res.size(); ++i) {
        std::size_t depth = 0;
        for (int p = parent[i]; p >= 0; p = parent[static_cast<std::size_t>(p)])
            if (++depth > res.size())
                return refuse(21);
        if ((depth & 1) != hole[i])
            return refuse(22);
        res[i].parent = parent[i];
    }
    if (touchingRing(res, parent, hole))
        return refuse(24);
    out = Region();
    std::vector<std::uint8_t> known(res.size());
    for (std::size_t i = 0; i < res.size(); ++i)
        known[i] = res[i].path.v.size() == 2 ? RegionAccess::Nothing
                                             : (from[i] == Joined ? RegionAccess::Measured : RegionAccess::AsItIs);
    RegionAccess::contours(out).swap(res);
    RegionAccess::finish(out, &known);
    return out.status() != Status::InvalidInput || refuse(23);
}

} // namespace detail
} // namespace camclip
