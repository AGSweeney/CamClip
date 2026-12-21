// CamClip v1. SPDX-License-Identifier: MIT
//
// The medial axis of a region of lines and arcs (docs/medial-axis.md section 4).
//
// ---- The tangent disk. For a point q of the boundary with the normal n into the region, the disks that touch the
// boundary at q have their centres at q + r n and grow with r, each inside the next. So for each other
// site there is one radius at which the disk first touches it, and the smallest of them gives the
// maximal disk at q: its centre is on the axis. With k = 1 / r (the curvature that site j allows at q) the
// largest k over the sites is wanted. Each is a closed form:
//   point c, d = c - q                      k = 2 n.d / |d|^2
//   line with the normal m, w = (q - a).m   k = (1 -+ n.m) / |w|          (1 -+ n.m = |n -+ m|^2 / 2)
//   circle o, R, w = q - o                  k = 2 (w.n + g R) / (R^2 - |w|^2)     g = -1 from outside, 1 from inside
// Near a corner that two segments share w and R^2 - |w|^2 are differences of almost equal numbers. There the same
// closed form is taken from the corner (atJoin).
// where the foot on the line or circle must lie on the segment, else the ends count. A disk inside an arc is
// also at most as large as the arc's circle.
//
// ---- The sites, in order along each loop: its segments, and a vertex where the boundary turns into the
// region, whose normal turns over an angle. Along each site the site that limits the disk changes at
// breakpoints; between two of them the centres run along one edge. Such a piece is a "dart" (site, limiting
// site, range). Each edge has two darts, one from each side.
//
// ---- Completeness. Take two points of a site whose disks are limited by the same site j. The part of the region
// between the two disks, the site and j is bounded by them alone, so no part of a loop that also lies
// outside enters it: only a whole hole can lie in it. The sites of such a hole have darts towards the site or
// towards j without a counterpart there. So the search takes a range whose ends agree as one dart, and then
// looks for the counterpart of every dart; where it is missing, the site is evaluated at the contact and the
// range is split. When every dart has its counterpart nothing is left out.
//
// ---- Nodes. From the end of a dart the next dart of the loop begins at the same centre; its counterpart ends
// there; and so on around. The cycles of "counterpart of the next" are the nodes. No node is made by comparing
// positions. Checks come after: the node is equally far from every site that meets there, the darts end at it, every part
// of the boundary without a dart lies on the disk of its node, the graph is connected, and E - V + 1 is the number of holes.
#include "camclip/experimental/medial.h"

#include <algorithm>
#include <cmath>
#include <utility>

#include "core/fpenv.h"
#include "geom/arcmath.h"
#include "geom/primdist.h"
#include "medial/axis_impl.h"

namespace camclip {
namespace experimental {

namespace {

using detail::cross;
using detail::dist;
using detail::dot;
using detail::norm;
using detail::pt;
using detail::sub;

constexpr double kPi = 3.14159265358979323846;
constexpr int    kOwn = -2;            // limited by the arc's own circle
// Curvatures that differ by less are taken as equal. Where a contact moves from inside a segment to its end the
// two curvatures differ by the square of the distance from it, so there the place of the foot decides.
constexpr double kTie = 1.0 - 0x1p-40;

enum class Kind { Line, Arc, Vertex };

struct Site {
    Kind   kind = Kind::Line;
    int    contour = 0, seg = 0;
    int    prev = 0, next = 0;         // along the loop
    Point  a, b;
    Point  n;                          // Line: the normal into the region
    double len = 0.0;                  // Line
    Point  o;                          // Arc
    double radius = 0.0, bulge = 0.0;
    double angle = 0.0, sweep = 0.0;   // Arc: of a seen from o, signed; Vertex: of the normal
    bool   smoothEnd = false;          // Line, Arc: no corner between this segment and the next
    int    segNext = -1, segPrev = -1; // Line, Arc: the neighbours that are segments
    double turnEnd = 0.0, turnStart = 0.0;     // Line, Arc: the turn of the direction to the next, from the one before
    int    startVertex = -1, endVertex = -1;   // the vertex sites at the ends
    Box    box;                        // Line, Arc
};

struct Foot {
    Point  q, n;
    double t = 0.0;
};

struct Touch {
    int    site = -1;                  // the limiting site, kOwn, or -1 for none
    double k = 0.0;                    // 1 / radius
    int    end = 0;                    // -1: at the start of the segment, 1: at its end, 0: inside
};

struct At {
    double t = 0.0;
    int    site = -1;
    Point  q, c;
    double r = 0.0;
};

struct Dart {
    int site = 0, other = 0;
    At  from, to;
    int twin = -1;
    int nodeEnd = -1;                  // the node at `to`
};

Foot footAt(const Site& s, double t)
{
    Foot f;
    f.t = t;
    if (s.kind == Kind::Line) {
        f.q = t <= 0.0 ? s.a : t >= 1.0 ? s.b : pt(s.a.x + t * (s.b.x - s.a.x), s.a.y + t * (s.b.y - s.a.y));
        f.n = s.n;
        return f;
    }
    const double w = s.angle + t * s.sweep;
    const Point  u = pt(std::cos(w), std::sin(w));
    if (s.kind == Kind::Vertex) {
        f.q = s.a;
        f.n = u;
        return f;
    }
    f.q = t <= 0.0 ? s.a : t >= 1.0 ? s.b : pt(s.o.x + s.radius * u.x, s.o.y + s.radius * u.y);
    f.n = s.sweep > 0.0 ? pt(-u.x, -u.y) : u;
    return f;
}

// The fraction of the sweep at which the direction d lies, in [0, 1], or the nearer end beyond it.
double sweepPart(double angle, double sweep, Point d, bool* inside = nullptr)
{
    double w = std::atan2(d.y, d.x) - angle;
    if (sweep < 0.0)
        w = -w;
    const double total = std::fabs(sweep);
    w -= 2.0 * kPi * std::floor(w / (2.0 * kPi));
    if (inside != nullptr)
        *inside = w <= total;
    if (w <= total)
        return w / total;
    return w - total < 2.0 * kPi - w ? 1.0 : 0.0;
}

// Whether the direction d from the centre lies in the sweep of the arc.
bool inSweep(const Site& s, Point d)
{
    const Point  u = sub(s.a, s.o), v = sub(s.b, s.o);
    const double way = s.sweep > 0.0 ? 1.0 : -1.0;
    const bool   left = way * cross(u, d) >= 0.0, right = way * cross(d, v) >= 0.0;
    if (std::fabs(s.sweep) <= kPi)
        return left && right && (dot(u, d) >= 0.0 || dot(v, d) >= 0.0 || way * cross(u, v) >= 0.0);
    return left || right;
}

double pointK(Point c, const Foot& f, double tiny)
{
    const Point  d = sub(c, f.q);
    const double p = dot(f.n, d);
    if (!(p > 0.0) || norm(d) <= tiny)
        return 0.0;
    return 2.0 * p / detail::norm2(d);
}

class Builder {
public:
    Builder(const Region& region, MedialComponent& out, bool indexed = true, bool everyBend = false)
        : m_region(region), m_out(out), m_indexed(indexed), m_everyBend(everyBend)
    {
    }
    void   run();
    bool   prepare();
    Touch  allowed(int j, const Foot& f, int from) const;
    Touch  atJoin(int j, const Foot& f, int from, bool end) const;
    bool   prepareTwo(const MedialSite& a, const MedialSite& b);
    MedialSample sampleAt(int a, int b, double t) const;
    double contactOn(int j, Point c) const;
    const std::vector<Site>& sites() const { return m_site; }

private:
    static std::size_t idx(int i) { return static_cast<std::size_t>(i); }
    bool fail(MedialReason why, Point where);
    void measure();
    void buildTree(std::size_t node, std::size_t lo, std::size_t hi);
    template <class F> void visit(std::size_t node, std::size_t lo, std::size_t hi, F&& look, const bool& bounded,
                                  const Box& reach) const;
    bool segSite(int contour, int k, Site& s) const;
    static double vertexSite(const Site& s, const Site& e, Site& v);
    bool addLoop(int contour);
    int  named(const Touch& t) const;
    At   evaluate(int i, double t, const int* only = nullptr, int onlyCount = 0, int hintA = -1, int hintB = -1) const;
    At   among(int i, double t, int a, int b) const;
    double gapOf(int i, double t, int a, int b) const;
    At   labelled(int i, double t, int site, int a, int b) const;
    bool split(int i, const At& lo, const At& hi, int depth, std::vector<At>& out) const;
    bool insertAt(int i, const At& seen);
    // Segment j goes on from segment i without a convex corner.
    bool goesOn(int i, int j) const
    {
        const Site& s = m_site[idx(i)];
        return s.segNext == j && (s.smoothEnd || s.endVertex >= 0);
    }
    void dartsOf(int i);
    // What a step of 1 in the parameter moves: the contact, or the centre around a vertex.
    double lengthOf(int i, double r) const
    {
        const Site& s = m_site[idx(i)];
        return s.kind == Kind::Line ? s.len : std::fabs(s.sweep) * (s.kind == Kind::Arc ? s.radius : r);
    }
    double distanceTo(int i, Point c) const
    {
        const Site& s = m_site[idx(i)];
        return s.kind == Kind::Vertex ? dist(s.a, c) : detail::distPointSeg(s.a, s.b, s.bulge, c);
    }
    void extremaOf(const Dart& d, MedialEdge& g) const;
    bool match();
    bool nodes();
    double uncovered(const MedialNode& n, int site, double from, double to) const;

    const Region&                 m_region;
    MedialComponent&              m_out;
    std::vector<Site>             m_site;
    std::vector<std::vector<At>>  m_at;          // per site: evaluated points, two at each breakpoint
    std::vector<Dart>             m_dart;
    struct Place {
        int    site;
        double t;
    };
    std::vector<Place>            m_inNode;      // ranges that the other side has as part of a node
    std::vector<std::vector<int>> m_of;          // per site: its darts in order
    double                        m_eps = 0.0;   // the tolerance of the box
    double                        m_size = 0.0;
    double                        m_small = 0.0; // a smaller turn is a smooth join
    int                           m_holes = 0;
    bool                          m_indexed = true;
    bool                          m_everyBend = false;
    std::vector<int>              m_leaf;        // the segments, in order along the loops
    std::vector<Box>              m_tree;        // boxes over ranges of them; the children of k are 2 k + 1 and 2 k + 2
};

bool Builder::fail(MedialReason why, Point where)
{
    m_out.status = Status::Fallback;
    m_out.reason = why;
    m_out.where = where;
    m_out.nodes.clear();
    m_out.edges.clear();
    m_out.cycles = 0;
    return false;
}

// The site of a segment; false when it has no length.
bool Builder::segSite(int contour, int k, Site& s) const
{
    const detail::Seg g = detail::segOf(m_region[idx(contour)].path, idx(k));
    if (detail::same(g.a, g.b))
        return false;
    s.contour = contour;
    s.seg = k;
    s.a = g.a;
    s.b = g.b;
    s.bulge = g.bulge;
    if (g.bulge != 0.0) {
        s.kind = Kind::Arc;
        detail::arcCentre(g.a, g.b, g.bulge, s.o, s.radius);
        s.angle = std::atan2(g.a.y - s.o.y, g.a.x - s.o.x);
        s.sweep = detail::sweepOfBulge(g.bulge);
    } else {
        const Point d = sub(g.b, g.a);
        s.len = norm(d);
        s.n = pt(-d.y / s.len, d.x / s.len);
    }
    s.box = detail::segBounds(g.a, g.b, g.bulge);
    return true;
}

// The turn of the normal from the end of s to the start of e, and the vertex site there.
double Builder::vertexSite(const Site& s, const Site& e, Site& v)
{
    const Point  n0 = footAt(s, 1.0).n, n1 = footAt(e, 0.0).n;
    const double turn = std::atan2(cross(n0, n1), dot(n0, n1));
    v.kind = Kind::Vertex;
    v.contour = e.contour;
    v.seg = e.seg;
    v.a = v.b = s.b;
    v.angle = std::atan2(n0.y, n0.x);
    v.sweep = turn;
    return turn;
}

// Two sites alone, 0 and 1: enough to walk along an edge.
bool Builder::prepareTwo(const MedialSite& a, const MedialSite& b)
{
    measure();
    for (const MedialSite& x : {a, b}) {
        Site s;
        if (!segSite(x.contour, x.seg, s))
            return false;
        if (x.vertex) {
            const int n = static_cast<int>(m_region[idx(x.contour)].path.segmentCount());
            Site before, v;
            int  k = x.seg;
            do
                k = (k + n - 1) % n;
            while (k != x.seg && !segSite(x.contour, k, before));
            vertexSite(before, s, v);
            s = v;
        }
        m_site.push_back(s);
    }
    // Neighbours along the loop.
    for (const int i : {0, 1}) {
        Site &s = m_site[idx(i)], &e = m_site[idx(1 - i)], v;
        if (s.kind != Kind::Vertex && e.kind != Kind::Vertex && s.contour == e.contour && detail::same(s.b, e.a)) {
            s.segNext = 1 - i;
            e.segPrev = i;
            s.turnEnd = e.turnStart = vertexSite(s, e, v);
        }
    }
    return true;
}

// The segments of a loop and the vertices where it turns into the region. A turn so small that the disk which
// the corner cuts off is within eps / 16 of the one without it counts as none: r angle^2 / 8 <= eps / 16 for r = size.
bool Builder::addLoop(int contour)
{
    const Path& path = m_region[idx(contour)].path;
    const int   n = static_cast<int>(path.segmentCount());
    const int   base = static_cast<int>(m_site.size());
    std::vector<Site> segs;
    for (int k = 0; k < n; ++k) {
        Site s;
        if (!segSite(contour, k, s))
            continue;
        if (s.kind == Kind::Arc && !(s.radius <= 0x1p+10 * m_size))
            return fail(MedialReason::Unsupported, s.a);
        segs.push_back(s);
    }
    const int m = static_cast<int>(segs.size());
    std::vector<int>  at;
    std::vector<Site> vertexAfter(idx(m));
    std::vector<char> hasVertex(idx(m), 0);
    int position = base;
    for (int k = 0; k < m; ++k) {
        Site&       s = segs[idx(k)];
        const Site& e = segs[idx((k + 1) % m)];
        at.push_back(position++);
        const double turn = vertexSite(s, e, vertexAfter[idx(k)]);
        s.smoothEnd = std::fabs(turn) <= m_small;
        s.turnEnd = turn;
        segs[idx((k + 1) % m)].turnStart = turn;
        if (turn < -m_small) {
            hasVertex[idx(k)] = 1;
            ++position;
        }
    }
    const int count = position - base;
    for (int k = 0; k < m; ++k) {
        Site      s = segs[idx(k)];
        const int before = (k + m - 1) % m;
        s.segNext = at[idx((k + 1) % m)];
        s.segPrev = at[idx(before)];
        s.endVertex = hasVertex[idx(k)] != 0 ? at[idx(k)] + 1 : -1;
        s.startVertex = hasVertex[idx(before)] != 0 ? at[idx(before)] + 1 : -1;
        m_site.push_back(s);
        if (hasVertex[idx(k)] != 0)
            m_site.push_back(vertexAfter[idx(k)]);
    }
    for (int i = 0; i < count; ++i) {
        m_site[idx(base + i)].next = base + (i + 1) % count;
        m_site[idx(base + i)].prev = base + (i + count - 1) % count;
    }
    return true;
}

// The same for the line or circle of a neighbour j, from the corner that both share: at the end of site `from`, or at its
// start. With the turn D at the corner, the foot at the distance l from it, the turn T of the direction from the foot to the
// corner, and the curvature K of j (positive where the region lies on the side of its centre):
//   k = 2 (2 sin^2((T + D) / 2) - K l sin(T / 2)) / (2 l sin(T / 2 + D) - K l^2)
// Nothing cancels in it for small angles.
Touch Builder::atJoin(int j, const Foot& f, int from, bool end) const
{
    const Site&  own = m_site[idx(from)];
    const Site&  s = m_site[idx(j)];
    const double part = end ? 1.0 - f.t : f.t, turn = end ? own.turnEnd : own.turnStart;
    const double theta = own.kind == Kind::Arc ? part * own.sweep : 0.0;
    const double l = own.kind == Kind::Arc ? 2.0 * own.radius * std::sin(0.5 * std::fabs(theta)) : part * own.len;
    const double bend = s.kind == Kind::Arc ? (s.sweep > 0.0 ? 1.0 : -1.0) / s.radius : 0.0;
    const double half = std::sin(0.5 * (theta + turn));
    const double k = 2.0 * (2.0 * half * half - bend * l * std::sin(0.5 * theta)) /
                     (2.0 * l * std::sin(0.5 * theta + turn) - bend * l * l);
    Touch none, t;
    if (!(k > 0.0) || !std::isfinite(k) || (bend > 0.0 && k < bend))
        return none;
    // The centre seen from the corner: along j, and square to it into the region.
    const double along = std::sin(theta + turn) / k - l * std::cos(0.5 * theta + turn);
    const double in = std::cos(theta + turn) / k + l * std::sin(0.5 * theta + turn);
    if (s.kind == Kind::Line) {
        if (!(along >= 0.0 && along <= s.len))
            return none;
    } else {
        const double x = std::fabs(bend) * along, y = 1.0 - bend * in;
        double       w = std::atan2(x, y);
        if (w < 0.0)
            w += 2.0 * kPi;
        if (std::hypot(x, y) * s.radius > 0x1p-6 * m_eps && !(w <= std::fabs(s.sweep)))
            return none;
    }
    t.site = j;
    t.k = k;
    return t;
}

// The curvature that segment j allows at the foot f of site `from`.
Touch Builder::allowed(int j, const Foot& f, int from) const
{
    const Site& s = m_site[idx(j)];
    Touch best;
    best.site = j;
    const double tiny = 0x1p-12 * m_eps;
    // The site's own end points lie on its line or circle and limit nothing; close to them the quotient is rounding.
    const Site& own = m_site[idx(from)];
    const auto  mine = [&](Point p) { return detail::same(p, own.a) || detail::same(p, own.b); };
    const double ka = mine(s.a) ? 0.0 : pointK(s.a, f, tiny), kb = mine(s.b) ? 0.0 : pointK(s.b, f, tiny);
    if (ka > best.k) {
        best.k = ka;
        best.end = -1;
    }
    if (kb > best.k) {
        best.k = kb;
        best.end = 1;
    }
    const double near = 0x1p-6 * m_eps;
    if (own.kind == Kind::Arc && s.kind == Kind::Arc && dist(own.o, s.o) <= near && std::fabs(own.radius - s.radius) <= near)
        return best;                             // one circle: the arc's own limit covers it
    if (own.segNext == j || own.segPrev == j) {
        const Touch x = atJoin(j, f, from, own.segNext == j && (own.segPrev != j || f.t >= 0.5));
        return x.k > 0.0 && x.k >= best.k * kTie ? x : best;
    }
    if (s.kind == Kind::Line) {
        const double w = dot(sub(f.q, s.a), s.n);
        if (w == 0.0)
            return best;
        const Point  g = w > 0.0 ? sub(f.n, s.n) : pt(f.n.x + s.n.x, f.n.y + s.n.y);
        const double k = 0.5 * detail::norm2(g) / std::fabs(w);
        if (!(k > 0.0) || !std::isfinite(k))
            return best;
        const Point  u = pt(s.n.y, -s.n.x);
        const double x = dot(sub(f.q, s.a), u) + dot(f.n, u) / k;
        if (x >= 0.0 && x <= s.len) {
            best.k = k;
            best.end = 0;
        }
        return best;
    }
    const Point  w = sub(f.q, s.o);
    const double away = norm(w);
    const double gap = (s.radius - away) * (s.radius + away);
    double inner = 0.0;                          // the largest with its foot inside the arc
    for (const double g : {-1.0, 1.0}) {
        const double k = 2.0 * (dot(w, f.n) + g * s.radius) / gap;
        if (!(k > inner) || !std::isfinite(k))
            continue;
        if (g > 0.0 && k * s.radius < 1.0)
            continue;                            // a disk inside is at most the circle
        Point d = pt(w.x + f.n.x / k, w.y + f.n.y / k);
        if (norm(d) <= near)
            d = sub(s.a, s.o);                   // the centre of the circle: every point is a foot
        if (g < 0.0 && norm(d) < s.radius)
            continue;                            // the root of the other kind of contact
        if (inSweep(s, d))
            inner = k;
    }
    if (inner > 0.0 && inner >= best.k * kTie) {
        best.k = inner;
        best.end = 0;
    }
    return best;
}

int Builder::named(const Touch& t) const
{
    if (t.site < 0)
        return t.site;
    const Site& s = m_site[idx(t.site)];
    if (t.end < 0 && s.startVertex >= 0)
        return s.startVertex;
    if (t.end > 0 && s.endVertex >= 0)
        return s.endVertex;
    return t.site;
}

bool apart(const Box& a, const Box& b)
{
    return a.xmin > b.xmax || a.xmax < b.xmin || a.ymin > b.ymax || a.ymax < b.ymin;
}

// Every segment that can touch the disk found so far; `reach` is its box and shrinks on the way.
template <class F>
void Builder::visit(std::size_t node, std::size_t lo, std::size_t hi, F&& look, const bool& bounded, const Box& reach) const
{
    if (bounded && apart(m_tree[node], reach))
        return;
    if (hi - lo == 1) {
        look(m_leaf[lo]);
        return;
    }
    const std::size_t mid = lo + (hi - lo) / 2;
    visit(2 * node + 1, lo, mid, look, bounded, reach);
    visit(2 * node + 2, mid, hi, look, bounded, reach);
}

// The maximal disk at t: over all segments, or over the given ones. The hints are sites to look at first; they change
// the work and not the result.
At Builder::evaluate(int i, double t, const int* only, int onlyCount, int hintA, int hintB) const
{
    const Site& s = m_site[idx(i)];
    const Foot  f = footAt(s, t);
    At at;
    at.t = t;
    at.q = f.q;
    // A convex corner: the disk is the corner itself.
    if (s.kind != Kind::Vertex) {
        const bool atEnd = t >= 1.0 && !s.smoothEnd && s.endVertex < 0;
        const bool atStart = t <= 0.0 && s.startVertex < 0 && !m_site[idx(s.segPrev)].smoothEnd;
        if (atEnd || atStart) {
            at.site = atEnd ? s.segNext : s.segPrev;
            at.c = f.q;
            return at;
        }
    }
    Touch     best, late[2];
    int       lates = 0;
    const double same = 0x1p-30 * m_size;
    Box  reach;                                  // of the disk found so far
    bool bounded = false;
    const auto look = [&](int j) {
        const Site& g = m_site[idx(j)];
        if (j == i || g.kind == Kind::Vertex)
            return;
        if (bounded && apart(g.box, reach))
            return;
        if (s.kind == Kind::Vertex && (g.endVertex == i || g.startVertex == i))
            return;                              // a vertex against its own segments
        const Touch x = allowed(j, f, i);
        if (s.kind != Kind::Vertex && (goesOn(i, j) || goesOn(j, i))) {
            if (lates < 2 && (lates == 0 || late[0].site != j))
                late[lates++] = x;
            return;
        }
        // Of equal ones a contact inside its segment, then the first in order.
        if (x.k > best.k / kTie ||
            (x.k > best.k * kTie && ((x.end == 0) != (best.end == 0) ? x.end == 0 : x.site < best.site))) {
            best = x;
            const double r = 1.0 / x.k;
            const Point  c = pt(f.q.x + f.n.x * r, f.q.y + f.n.y * r);
            if (r <= 4.0 * m_size) {
                reach = Box{c.x - r - same, c.y - r - same, c.x + r + same, c.y + r + same};
                bounded = true;
            }
        }
    };
    if (only != nullptr) {
        for (int l = 0; l < onlyCount; ++l)
            look(only[l]);
    } else {
        for (const int h : {hintA, hintB})
            if (h >= 0)
                look(m_site[idx(h)].kind == Kind::Vertex ? m_site[idx(h)].prev : h);
        if (m_indexed)
            visit(0, 0, m_leaf.size(), look, bounded, reach);
        else
            for (const int j : m_leaf)
                look(j);
    }
    const double own = s.kind == Kind::Arc && s.sweep > 0.0 ? 1.0 / s.radius : 0.0;
    if (own > 0.0 && (best.k <= own || 1.0 / best.k >= s.radius - 0x1p-4 * m_eps)) {
        best = Touch();
        best.site = kOwn;
        best.k = own;
    }
    // A segment that goes on without a convex corner limits the disk only where it cuts into it by more than the rounding.
    for (int l = 0; l < lates; ++l) {
        if (!(late[l].k > best.k))
            continue;
        if (best.k > 0.0) {
            const Site& j = m_site[idx(late[l].site)];
            const Point c = pt(f.q.x + f.n.x / best.k, f.q.y + f.n.y / best.k);
            if (detail::distPointSeg(j.a, j.b, j.bulge, c) >= 1.0 / best.k - 0x1p-4 * m_eps)
                continue;
        }
        best = late[l];
    }
    if (!(best.k > 0.0))
        return at;
    at.site = named(best);
    at.r = 1.0 / best.k;
    at.c = best.site == kOwn ? s.o : pt(f.q.x + f.n.x * at.r, f.q.y + f.n.y * at.r);
    return at;
}

// The same when only the segments that the sites a and b belong to are looked at.
At Builder::among(int i, double t, int a, int b) const
{
    int list[4], n = 0;
    const auto add = [&](int j) {
        int at = 0;
        while (at < n && list[at] < j)
            ++at;
        if (n == 4 || (at < n && list[at] == j))
            return;
        for (int x = n++; x > at; --x)
            list[x] = list[x - 1];
        list[at] = j;
    };
    for (const int x : {a, b}) {
        if (x < 0)
            continue;
        const Site& g = m_site[idx(x)];
        add(g.kind == Kind::Vertex ? g.prev : x);
        if (g.kind == Kind::Vertex)
            add(g.next);
    }
    return evaluate(i, t, list, n);
}

// The disk at t, beside a breakpoint between a and b where `site` (one of them) holds: it keeps that name when the
// disk of all sites is the same one.
At Builder::labelled(int i, double t, int site, int a, int b) const
{
    At at = evaluate(i, t, nullptr, 0, a, b);
    if (at.site != site) {
        const At few = among(i, t, a, b);
        if (few.site == site && dist(few.c, at.c) <= 0.25 * m_eps)
            at.site = site;
    }
    return at;
}

// How much more curvature site a allows at t than site b.
double Builder::gapOf(int i, double t, int a, int b) const
{
    const Foot f = footAt(m_site[idx(i)], t);
    const auto k = [&](int j) {
        if (j < 0)
            return 1.0 / m_site[idx(i)].radius;
        const Site& s = m_site[idx(j)];
        return s.kind == Kind::Vertex ? pointK(s.a, f, 0.0) : allowed(j, f, i).k;
    };
    return k(a) - k(b);
}

// The breakpoints strictly between two evaluated points: out receives the points on both sides of each, in order.
bool Builder::split(int i, const At& lo, const At& hi, int depth, std::vector<At>& out) const
{
    if (lo.site == hi.site)
        return true;
    if (depth > 100)
        return false;
    double a = lo.t, b = hi.t;
    // The two curvatures are equal at the breakpoint: the secant tells where, and two points close to it on both sides
    // leave a short interval. Only the sites decide which end a point replaces, so a bad guess costs time alone.
    double ha = gapOf(i, a, lo.site, hi.site), hb = gapOf(i, b, lo.site, hi.site);
    for (int step = 0; b - a > 0x1p-50; ++step) {
        double m = 0.5 * (a + b);
        if (step % 3 != 2 && ha > 0.0 && hb < 0.0) {
            const double s = a + (b - a) * (ha / (ha - hb)), w = 0x1p-12 * (b - a);
            const double x = step % 3 == 0 ? s - w : s + w;
            if (x > a && x < b)
                m = x;
        }
        if (!(m > a && m < b))
            break;
        const int x = among(i, m, lo.site, hi.site).site;
        if (x == lo.site) {
            a = m;
            ha = gapOf(i, a, lo.site, hi.site);
            continue;
        }
        if (x == hi.site) {
            b = m;
            hb = gapOf(i, b, lo.site, hi.site);
            continue;
        }
        const At mid = evaluate(i, m, nullptr, 0, lo.site, hi.site);
        if (mid.site == lo.site) {
            a = m;
        } else if (mid.site == hi.site) {
            b = m;
        } else {
            if (!split(i, lo, mid, depth + 1, out))
                return false;
            out.push_back(mid);
            return split(i, mid, hi, depth + 1, out);
        }
    }
    const At left = a > lo.t ? labelled(i, a, lo.site, lo.site, hi.site) : lo;
    const At right = b < hi.t ? labelled(i, b, hi.site, lo.site, hi.site) : hi;
    if (a > lo.t) {
        if (!split(i, lo, left, depth + 1, out))
            return false;
        out.push_back(left);
    }
    if (b < hi.t) {
        out.push_back(right);
        return split(i, right, hi, depth + 1, out);
    }
    return true;
}

// One more evaluated point of site i, with the breakpoints on both sides of it.
bool Builder::insertAt(int i, const At& seen)
{
    std::vector<At>& p = m_at[idx(i)];
    const auto at = std::lower_bound(p.begin(), p.end(), seen.t, [](const At& x, double t) { return x.t < t; });
    if (at == p.begin() || at == p.end())
        return false;
    const At lo = *(at - 1), hi = *at;
    if (lo.site == seen.site || hi.site == seen.site)
        return false;
    std::vector<At> add;
    if (!split(i, lo, seen, 0, add))
        return false;
    add.push_back(seen);
    if (!split(i, seen, hi, 0, add))
        return false;
    p.insert(at, add.begin(), add.end());
    return true;
}

// The darts of a site from its evaluated points. A range over which the centre moves less than the tolerance is
// part of a node.
void Builder::dartsOf(int i)
{
    const std::vector<At>& p = m_at[idx(i)];
    std::vector<int>&      mine = m_of[idx(i)];
    for (std::size_t k = 0; k < p.size();) {
        std::size_t e = k;
        while (e + 1 < p.size() && p[e + 1].site == p[k].site)
            ++e;
        const int other = p[k].site;
        double moved = 0.0;
        for (std::size_t x = k; x <= e; ++x)
            moved = std::fmax(moved, dist(p[k].c, p[x].c));
        if (other >= 0 && moved <= 4.0 * m_eps && p[e].t - p[k].t > 0x1p-20)
            moved = std::fmax(moved, dist(p[k].c, evaluate(i, 0.5 * (p[k].t + p[e].t)).c));
        for (const Place& x : m_inNode)
            if (x.site == i && x.t >= p[k].t && x.t <= p[e].t)
                moved = 0.0;
        if (other >= 0 && moved > 4.0 * m_eps) {
            if (!mine.empty() && m_dart[idx(mine.back())].other == other) {
                m_dart[idx(mine.back())].to = p[e];      // the same edge on both sides of a dropped range
            } else {
                Dart d;
                d.site = i;
                d.other = other;
                d.from = p[k];
                d.to = p[e];
                mine.push_back(static_cast<int>(m_dart.size()));
                m_dart.push_back(d);
            }
        }
        k = e + 1;
    }
}

double Builder::contactOn(int j, Point c) const
{
    const Site& s = m_site[idx(j)];
    if (s.kind == Kind::Line)
        return std::fmin(std::fmax(dot(sub(c, s.a), sub(s.b, s.a)) / (s.len * s.len), 0.0), 1.0);
    return sweepPart(s.angle, s.sweep, sub(c, s.kind == Kind::Vertex ? s.a : s.o));
}

// Every dart gets its counterpart; a site that shows none at the contact is evaluated there.
bool Builder::match()
{
    const int count = static_cast<int>(m_site.size());
    for (int round = 0; round < 4 * count + 64; ++round) {
        m_dart.clear();
        m_of.assign(idx(count), std::vector<int>());
        for (int i = 0; i < count; ++i)
            dartsOf(i);
        // A round repairs all that it can. What it cannot is tried again after the repairs of the others.
        bool  changed = false, stuck = false;
        Point where;
        for (std::size_t h = 0; h < m_dart.size(); ++h) {
            Dart&    d = m_dart[h];
            const At mid = evaluate(d.site, 0.5 * (d.from.t + d.to.t), nullptr, 0, d.other);
            if (mid.site != d.other) {           // something lies in the range after all
                if (insertAt(d.site, mid)) {
                    changed = true;
                } else {
                    stuck = true;
                    where = mid.c;
                }
                continue;
            }
            const double s = contactOn(d.other, mid.c);
            d.twin = -1;
            // The nearest of the other site's darts towards this one, if the contact is on it but for the rounding.
            double nearest = 64.0 * m_eps / lengthOf(d.other, mid.r);
            for (const int x : m_of[idx(d.other)]) {
                const Dart&  e = m_dart[idx(x)];
                const double off = std::fmax(std::fmax(e.from.t - s, s - e.to.t), 0.0);
                if (e.other == d.site && off <= nearest) {
                    nearest = off;
                    d.twin = x;
                }
            }
            if (d.twin >= 0)
                continue;
            const At seen = evaluate(d.other, s, nullptr, 0, d.site);
            if (seen.site == d.site && insertAt(d.other, seen)) {
                changed = true;
                continue;
            }
            // The other side sees this one, over a range too short for a dart: then this one is part of the node too.
            // So is one that the other side gives to a third site, with the same disk.
            if (dist(seen.c, mid.c) > 64.0 * m_eps || dist(d.from.c, mid.c) > 64.0 * m_eps ||
                dist(d.to.c, mid.c) > 64.0 * m_eps) {
                stuck = true;
                where = mid.c;
                continue;
            }
            m_inNode.push_back({d.site, 0.5 * (d.from.t + d.to.t)});
            changed = true;
        }
        if (changed)
            continue;
        if (stuck)
            return fail(MedialReason::Unresolved, where);
        for (std::size_t h = 0; h < m_dart.size(); ++h)
            if (m_dart[idx(m_dart[h].twin)].twin != static_cast<int>(h))
                return fail(MedialReason::Unresolved, m_dart[h].from.c);
        return true;
    }
    return fail(MedialReason::Unresolved, m_site[0].a);
}

// The point of the edge between the sites a and b whose contact on a is at t.
MedialSample Builder::sampleAt(int a, int b, double t) const
{
    const Site&  sb = m_site[idx(b)];
    const Foot   f = footAt(m_site[idx(a)], t);
    const double k = sb.kind == Kind::Vertex ? pointK(sb.a, f, 0.0) : allowed(b, f, a).k;
    MedialSample m;
    m.radius = k > 0.0 ? 1.0 / k : 0.0;
    m.centre = pt(f.q.x + f.n.x * m.radius, f.q.y + f.n.y * m.radius);
    m.onA = f.q;
    m.onB = footAt(sb, contactOn(b, m.centre)).q;
    return m;
}

// The radius turns where the contacts are opposite each other, so on the line through the two centres, or through the
// centre or vertex of one and square to the other.
void Builder::extremaOf(const Dart& dart, MedialEdge& g) const
{
    const int   a = dart.site, b = dart.other;
    const Site& sa = m_site[idx(a)];
    const Site& sb = m_site[idx(b)];
    double t[2];
    int    n = 0;
    const Point from = sa.kind == Kind::Vertex ? sa.a : sa.o;
    const Point to = sb.kind == Kind::Vertex ? sb.a : sb.o;
    if (sa.kind == Kind::Line) {
        if (sb.kind == Kind::Line)
            return;
        t[n++] = dot(sub(to, sa.a), sub(sa.b, sa.a)) / (sa.len * sa.len);
    } else {
        const Point d = sb.kind == Kind::Line ? sb.n : sub(to, from);
        if (norm(d) <= m_eps && sb.kind != Kind::Line)
            return;                              // concentric: the clearance is constant
        for (const double way : {-1.0, 1.0}) {
            bool         inside = false;
            const double x = sweepPart(sa.angle, sa.sweep, pt(way * d.x, way * d.y), &inside);
            if (inside)
                t[n++] = x;
        }
    }
    if (n == 2 && t[0] > t[1])
        std::swap(t[0], t[1]);
    for (int i = 0; i < n; ++i) {
        if (!(t[i] > g.a0 && t[i] < g.a1))
            continue;
        MedialExtremum x;
        x.a = t[i];
        x.at = sampleAt(a, b, t[i]);
        if (!(x.at.radius > m_eps) || dist(x.at.onA, x.at.onB) < 2.0 * x.at.radius - m_eps ||
            dist(x.at.centre, dart.from.c) <= 4.0 * m_eps || dist(x.at.centre, dart.to.c) <= 4.0 * m_eps)
            continue;                            // not such a place, or a node
        // Between two such places the clearance only grows or only shrinks.
        const double left = sampleAt(a, b, 0.5 * (t[i] + (i > 0 ? std::fmax(t[i - 1], g.a0) : g.a0))).radius;
        const double right = sampleAt(a, b, 0.5 * (t[i] + (i + 1 < n ? std::fmin(t[i + 1], g.a1) : g.a1))).radius;
        x.maximum = x.at.radius > 0.5 * (left + right);
        g.extrema.push_back(x);
    }
}

// The part of a site between two darts has no edge: its disks are the one of the node there. How far its feet are from that
// disk at most.
double Builder::uncovered(const MedialNode& n, int site, double from, double to) const
{
    const Site& s = m_site[idx(site)];
    double      off = 0.0;
    for (const double t : {from, 0.5 * (from + to), to})
        off = std::fmax(off, std::fabs(dist(footAt(s, t).q, n.centre) - n.radius));
    return off;
}

bool Builder::nodes()
{
    if (m_dart.empty()) {
        // A disk: every point is limited by its own circle.
        for (const std::vector<At>& p : m_at)
            for (const At& a : p)
                if (a.site != kOwn)
                    return fail(MedialReason::CheckFailed, a.c);
        MedialNode n;
        n.centre = m_at[0][0].c;
        n.radius = m_at[0][0].r;
        n.kind = MedialNodeKind::Isolated;
        m_out.nodes.push_back(n);
        return m_holes == 0 || fail(MedialReason::CheckFailed, n.centre);
    }
    // The dart that follows each along its loop, over the sites that have none.
    const auto after = [&](int h) {
        const Dart&             d = m_dart[idx(h)];
        const std::vector<int>& mine = m_of[idx(d.site)];
        const auto              at = std::find(mine.begin(), mine.end(), h);
        if (at + 1 != mine.end())
            return *(at + 1);
        int s = m_site[idx(d.site)].next;
        while (m_of[idx(s)].empty())
            s = m_site[idx(s)].next;
        return m_of[idx(s)].front();
    };
    const auto name = [&](int s) {
        MedialSite x;
        x.contour = m_site[idx(s)].contour;
        x.seg = m_site[idx(s)].seg;
        x.vertex = m_site[idx(s)].kind == Kind::Vertex;
        return x;
    };
    std::vector<int> edgeOf(m_dart.size(), -1);
    std::vector<int> firstDart;                  // per edge: the dart that runs from -> to
    for (std::size_t h = 0; h < m_dart.size(); ++h) {
        if (edgeOf[h] >= 0)
            continue;
        const Dart& d = m_dart[h];
        const Dart& e = m_dart[idx(d.twin)];
        edgeOf[h] = edgeOf[idx(d.twin)] = static_cast<int>(m_out.edges.size());
        firstDart.push_back(static_cast<int>(h));
        MedialEdge g;
        g.a = name(d.site);
        g.b = name(e.site);
        g.a0 = d.from.t;
        g.a1 = d.to.t;
        g.b0 = e.to.t;
        g.b1 = e.from.t;
        extremaOf(d, g);
        m_out.edges.push_back(g);
    }
    for (std::size_t h = 0; h < m_dart.size(); ++h) {
        if (m_dart[h].nodeEnd >= 0)
            continue;
        MedialNode n;
        n.centre = m_dart[h].to.c;
        n.radius = m_dart[h].to.r;
        const int id = static_cast<int>(m_out.nodes.size());
        std::vector<const At*> ends;
        std::vector<int>       sites, endSite;
        std::vector<std::pair<int, int>> between;    // the darts on both sides of each gap along a loop
        int x = static_cast<int>(h);
        do {
            Dart& d = m_dart[idx(x)];
            d.nodeEnd = id;
            n.edges.push_back(edgeOf[idx(x)]);
            const Dart& f = m_dart[idx(after(x))];
            between.push_back({x, after(x)});
            ends.push_back(&d.to);
            ends.push_back(&f.from);
            endSite.push_back(d.site);
            endSite.push_back(f.site);
            for (const int y : {d.site, d.other, f.other})
                if (std::find(sites.begin(), sites.end(), y) == sites.end())
                    sites.push_back(y);
            x = f.twin;
        } while (x != static_cast<int>(h) && n.edges.size() <= m_dart.size());
        // The ends differ by the rounding of their closed forms, which is large where two sites meet at a small angle.
        // The node is the end that is nearest to the same distance from every site that meets here.
        double miss = HUGE_VAL;
        std::vector<double> missOf;
        for (const At* a : ends) {
            double m = 0.0;
            for (const int y : sites)
                m = std::fmax(m, std::fabs(distanceTo(y, a->c) - a->r));
            missOf.push_back(m);
            if (m < miss) {
                miss = m;
                n.centre = a->c;
                n.radius = a->r;
            }
        }
        // Every end must belong here. Where two sites meet at a small angle the radius of an end is badly conditioned, its
        // foot and normal are not: they must look at the node. Where a contact moves smoothly from a segment to its end the
        // place of the change is badly conditioned, the distances are not: the end is as far from every site as the node is.
        double aside = 0.0;
        for (std::size_t k = 0; k < ends.size(); ++k) {
            const Foot f = footAt(m_site[idx(endSite[k])], ends[k]->t);
            if (missOf[k] > 8.0 * m_eps)
                aside = std::fmax(aside, std::fabs(cross(sub(n.centre, f.q), f.n)));
            n.error = std::fmax(n.error, std::fmax(dist(n.centre, ends[k]->c), std::fabs(n.radius - ends[k]->r)));
        }
        // The feet without an edge belong to the disk of the node, such as a whole arc to the one at its centre.
        double open = 0.0;
        for (const auto& g : between) {
            const Dart &d = m_dart[idx(g.first)], &f = m_dart[idx(g.second)];
            if (d.site == f.site && d.to.t <= f.from.t) {
                open = std::fmax(open, uncovered(n, d.site, d.to.t, f.from.t));
                continue;
            }
            open = std::fmax(open, uncovered(n, d.site, d.to.t, 1.0));
            for (int y = m_site[idx(d.site)].next; y != f.site; y = m_site[idx(y)].next)
                open = std::fmax(open, uncovered(n, y, 0.0, 1.0));
            open = std::fmax(open, uncovered(n, f.site, 0.0, f.from.t));
        }
        const std::size_t degree = n.edges.size();
        n.kind = degree >= 3         ? MedialNodeKind::Junction
                 : degree == 2       ? MedialNodeKind::SiteChange
                 : n.radius <= m_eps ? MedialNodeKind::Corner
                                     : MedialNodeKind::ArcCentre;
        if (x != static_cast<int>(h) || !(miss <= 8.0 * m_eps) ||
            !(aside <= 64.0 * m_eps) || !(open <= 8.0 * m_eps))
            return fail(MedialReason::CheckFailed, n.centre);
        m_out.nodes.push_back(n);
    }
    // Connected, and as many independent closed curves as holes.
    std::vector<int> root(m_out.nodes.size());
    for (std::size_t i = 0; i < root.size(); ++i)
        root[i] = static_cast<int>(i);
    const auto find = [&](int v) {
        while (root[idx(v)] != v)
            v = root[idx(v)] = root[idx(root[idx(v)])];
        return v;
    };
    int parts = static_cast<int>(root.size());
    for (std::size_t i = 0; i < m_out.edges.size(); ++i) {
        MedialEdge& g = m_out.edges[i];
        const Dart& d = m_dart[idx(firstDart[i])];
        g.to = d.nodeEnd;
        g.from = m_dart[idx(d.twin)].nodeEnd;
        const int a = find(g.from), b = find(g.to);
        if (a != b) {
            root[idx(a)] = b;
            --parts;
        }
    }
    m_out.cycles = static_cast<int>(m_out.edges.size()) - static_cast<int>(m_out.nodes.size()) + parts;
    if (parts != 1 || m_out.cycles != m_holes)
        return fail(MedialReason::CheckFailed, m_out.nodes[0].centre);
    return true;
}

void Builder::measure()
{
    const Box& b = m_region[idx(m_out.outer)].bounds;
    m_eps = tolerance(b);
    m_size = std::fmax(b.xmax - b.xmin, b.ymax - b.ymin);
    // Seen from the corner a bend moves the disk by r angle^2 / 8, seen along the disk by r angle.
    m_small = m_everyBend ? 0x1p-4 * m_eps / m_size : std::sqrt(0.5 * m_eps / m_size);
}

bool Builder::prepare()
{
    measure();
    if (!addLoop(m_out.outer))
        return false;
    for (const int hole : m_region.children(m_out.outer)) {
        ++m_holes;
        if (!addLoop(hole))
            return false;
    }
    return true;
}

void Builder::buildTree(std::size_t node, std::size_t lo, std::size_t hi)
{
    if (m_tree.size() <= node)
        m_tree.resize(node + 1);
    if (hi - lo == 1) {
        m_tree[node] = m_site[idx(m_leaf[lo])].box;
        return;
    }
    const std::size_t mid = lo + (hi - lo) / 2;
    buildTree(2 * node + 1, lo, mid);
    buildTree(2 * node + 2, mid, hi);
    Box b = m_tree[2 * node + 1];
    detail::extendBox(b, m_tree[2 * node + 2]);
    m_tree[node] = b;
}

void Builder::run()
{
    if (!prepare())
        return;
    const int count = static_cast<int>(m_site.size());
    for (int i = 0; i < count; ++i)
        if (m_site[idx(i)].kind != Kind::Vertex)
            m_leaf.push_back(i);
    buildTree(0, 0, m_leaf.size());
    m_at.resize(idx(count));
    int hint = -1;
    for (int i = 0; i < count; ++i) {
        const At lo = evaluate(i, 0.0, nullptr, 0, hint), hi = evaluate(i, 1.0, nullptr, 0, lo.site, hint);
        hint = hi.site;
        for (const At* a : {&lo, &hi})
            if (a->site == -1 || !(a->r <= 2.0 * m_size)) {
                fail(MedialReason::Unsupported, a->q);
                return;
            }
        std::vector<At>& p = m_at[idx(i)];
        p.push_back(lo);
        if (!split(i, lo, hi, 0, p)) {
            fail(MedialReason::Unresolved, lo.c);
            return;
        }
        p.push_back(hi);
    }
    if (match())
        nodes();
}

} // namespace

MedialResult medialAxis(const Region& region) { return medialAxisBy(region, true); }

MedialResult medialAxisBy(const Region& region, bool indexed)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    MedialResult out;
    if (region.status() == Status::InvalidInput || region.status() == Status::Fallback) {
        out.status = region.status();
        out.reason = MedialReason::Upstream;
        return out;
    }
    if (!inDomain(region)) {
        out.status = Status::InvalidInput;
        out.reason = MedialReason::OutsideDomain;
        return out;
    }
    if (region.status() == Status::Repaired) {
        out.status = Status::Repaired;
        out.reason = MedialReason::Upstream;
    }
    for (const int outer : region.outerContours()) {
        MedialComponent c;
        c.outer = outer;
        Builder(region, c, indexed).run();
        if (c.reason == MedialReason::Unresolved || c.reason == MedialReason::CheckFailed) {
            // Joins that are smooth but for the digits of a drawing: the two sides of such a join can disagree
            // about the disk by much more than the tolerance. Then every bend counts as the corner it is.
            MedialComponent bends;
            bends.outer = outer;
            Builder(region, bends, indexed, true).run();
            if (bends.status != Status::Fallback)
                c = std::move(bends);
        }
        if (c.status == Status::Fallback) {
            out.status = c.status;
            out.reason = c.reason;
        }
        out.components.push_back(std::move(c));
    }
    return out;
}

double placeOfRadius(const Region& region, const MedialComponent& component, int edge, double a0, double a1, double radius,
                     bool falling)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    const MedialEdge& g = component.edges[static_cast<std::size_t>(edge)];
    MedialComponent scratch;
    scratch.outer = component.outer;
    Builder build(region, scratch);
    if (!build.prepareTwo(g.a, g.b))
        return falling ? a0 : a1;
    for (int i = 0; i < 60; ++i) {
        const double m = 0.5 * (a0 + a1);
        if (!(m > a0 && m < a1))
            break;
        ((build.sampleAt(0, 1, m).radius >= radius) == falling ? a0 : a1) = m;
    }
    return falling ? a0 : a1;
}

std::vector<MedialSample> sampleEdge(const Region& region, const MedialComponent& component, int edge, double tol)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    std::vector<MedialSample> out;
    if (component.status == Status::Fallback || edge < 0 || static_cast<std::size_t>(edge) >= component.edges.size() ||
        !(tol > 0.0))
        return out;
    tol = std::fmax(tol, 4.0 * tolerance(region[static_cast<std::size_t>(component.outer)].bounds));
    const MedialEdge& g = component.edges[static_cast<std::size_t>(edge)];
    MedialComponent scratch;
    scratch.outer = component.outer;
    Builder build(region, scratch);
    if (!build.prepareTwo(g.a, g.b))
        return out;
    const int a = 0, b = 1;
    const Site& sa = build.sites()[static_cast<std::size_t>(a)];
    const Site& sb = build.sites()[static_cast<std::size_t>(b)];
    const auto end = [&](double ta, double tb, int node) {
        const MedialNode& n = component.nodes[static_cast<std::size_t>(node)];
        MedialSample m;
        m.centre = n.centre;
        m.radius = n.radius;
        m.onA = footAt(sa, ta).q;
        m.onB = footAt(sb, tb).q;
        return m;
    };
    if (sa.kind == Kind::Line && sb.kind == Kind::Line)
        return {end(g.a0, g.b0, g.from), end(g.a1, g.b1, g.to)};   // a straight line, with a linear clearance
    struct Span {
        double       t0, t1;
        MedialSample s0, s1;
        int          depth;
    };
    const MedialSample first = end(g.a0, g.b0, g.from), last = end(g.a1, g.b1, g.to);
    std::vector<Span> todo;                      // the last one is next
    double       t1 = g.a1;
    MedialSample s1 = last;
    for (std::size_t i = g.extrema.size(); i-- > 0;) {
        todo.push_back({g.extrema[i].a, t1, g.extrema[i].at, s1, 0});
        t1 = g.extrema[i].a;
        s1 = g.extrema[i].at;
    }
    todo.push_back({g.a0, t1, first, s1, 0});
    out.push_back(first);
    // The centre and the radius along an edge, as a curve in three coordinates, are a conic in a plane: the radius is a
    // linear function of the centre, or the centres lie on a line. So over a span without an extremum the distance from the
    // chord rises to one greatest value and falls again, for the centre and for the radius at the same place: where the
    // tangent is parallel to the chord. That place is found by bisection.
    while (!todo.empty()) {
        const Span s = todo.back();
        todo.pop_back();
        const Point  d = sub(s.s1.centre, s.s0.centre);
        const double l2 = detail::norm2(d), dr = s.s1.radius - s.s0.radius;
        const auto   off = [&](const MedialSample& m) {
            const Point  w = sub(m.centre, s.s0.centre);
            const double u = l2 > 0.0 ? std::fmin(std::fmax(dot(w, d) / l2, 0.0), 1.0) : 0.0;
            return std::fmax(norm(pt(w.x - u * d.x, w.y - u * d.y)), std::fabs(m.radius - (s.s0.radius + u * dr)));
        };
        const auto at = [&](double part) { return build.sampleAt(a, b, s.t0 + part * (s.t1 - s.t0)); };
        double       part = 0.5;
        MedialSample mid = at(part);
        bool         fine = off(mid) <= tol;
        if (fine && l2 > 0.0) {
            // The rates at which the centre and the radius leave the chord.
            const auto rates = [&](const MedialSample& m, double rate[2]) {
                const double k = m.radius > 0.0 ? 1.0 / m.radius : 0.0;
                const Point  na = pt(k * (m.centre.x - m.onA.x), k * (m.centre.y - m.onA.y));
                const Point  nb = pt(k * (m.centre.x - m.onB.x), k * (m.centre.y - m.onB.y));
                const Point  left = sub(na, nb), along = pt(left.y, -left.x);
                rate[0] = dot(d, left);
                rate[1] = (dot(along, na) * l2 - dr * dot(along, d)) / std::sqrt(l2);
            };
            double lo = 0x1p-12, hi = 1.0 - 0x1p-12, first2[2], last2[2], now[2];
            rates(at(lo), first2);
            rates(at(hi), last2);
            const auto turns = [&](int q) {
                return (first2[q] < 0.0) != (last2[q] < 0.0) ? std::fmin(std::fabs(first2[q]), std::fabs(last2[q])) : 0.0;
            };
            const int q = turns(0) >= turns(1) ? 0 : 1;
            if (turns(q) > 0.0) {
                for (int step = 0; step < 10; ++step) {
                    part = 0.5 * (lo + hi);
                    mid = at(part);
                    rates(mid, now);
                    ((now[q] < 0.0) == (first2[q] < 0.0) ? lo : hi) = part;
                }
                fine = off(mid) <= tol;
            }
        }
        if (fine || s.depth >= 40) {
            out.push_back(s.s1);
            continue;
        }
        const double tm = s.t0 + part * (s.t1 - s.t0);
        todo.push_back({tm, s.t1, mid, s.s1, s.depth + 1});
        todo.push_back({s.t0, tm, s.s0, mid, s.depth + 1});
    }
    return out;
}

} // namespace experimental
} // namespace camclip
