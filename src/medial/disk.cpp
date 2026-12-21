// CamClip v1. SPDX-License-Identifier: MIT
//
// The largest inscribed circle of a region: best-first branch and bound on boxes ("cells"),
// docs/medial-axis.md section 3.
//
// ---- The error of a distance. With E = tolerance(box of the component) / 16, a computed distance
// from a point of that box to a segment is within E of the exact one, and beyond E of the boundary
// the winding answer is exact (guarantee G10). Every bound below is widened by E for each distance
// it rests on. The other roundings (sums and products of a few numbers of the size of the box, a
// centre of an arc of radius up to 2^10 boxes) are under 2^-40 of the box, E is at least 2^-36.
//
// ---- The lower bound. A centre that is inside by its winding number at a distance over E: the disk
// of radius distance - E lies in the region.
//
// ---- The upper bound over a cell with centre c and half diagonal h, the smaller of
//
//   1. the signed distance is 1-Lipschitz: sd(c) + h, with +distance where the sign is not decided;
//   2. the clearance is the least distance to any site, so it is at most every weighted mean
//      sum w_i d_i(p) of distances to sites, and at most sum w_i m_i(p) for majorants m_i >= d_i.
//      With convex m_i the mean is convex and its largest value over the cell is at a corner.
//
// In a slot the mean of the two walls is the half width at every point, so (2) is sharp on a cell
// of any length; with three walls it is sharp at the centre of the circle that touches them. The
// best weights are the solution of a matrix game (4 corners against the majorants), solved by
// the simplex method in doubles. The bound is then formed from the weights themselves, whatever they
// are: an inexact solution costs work and not correctness. The other player's solution is a weighted mean
// of the corners, the point where the linearised clearance is largest; it is tried as a centre.
//
// The majorants of a segment, each convex on the cell:
//   line    the distance to it (a convex set);
//   point   the distance to one point of it, the one nearest to c;
//   chord   for an arc: the distance to its chord plus its sagitta (each point of the chord
//           has a point of the arc within the sagitta);
//   radial  for a half of an arc whose wedge holds the cell, so that every foot is on it: the distance is
//           the larger of |p - o| - R and R - |p - o|. The first is convex, the second at most
//           R - u.(p - o) for every |u| <= 1; u is the direction of c, and 0 for a cell about o.
#include "camclip/experimental/medial.h"

#include <algorithm>
#include <cmath>
#include <queue>

#include "core/fpenv.h"
#include "geom/arcmath.h"
#include "geom/primdist.h"
#include "medial/disk_impl.h"
#include "query/locator_impl.h"

namespace camclip {
namespace experimental {

namespace {

using detail::QuerySeg;
using detail::dist;
using detail::dot;
using detail::pt;
using detail::sub;

constexpr int kSectors = 8;
constexpr int kMaxColumns = 64;

struct Component {
    int              outer = -1;
    detail::SegTable table;
    Box              box;
    double           err = 0.0;      // E
    double           size = 0.0;     // the larger side of the box
};

struct Cell {
    double bound = 0.0;
    long   id = 0;                   // order of creation: the tie rule
    int    comp = 0;
    Point  c;
    double hx = 0.0, hy = 0.0;       // half sides
};

struct Later {
    bool operator()(const Cell& a, const Cell& b) const
    {
        return a.bound < b.bound || (a.bound == b.bound && a.id > b.id);
    }
};

// min over weights of the largest corner mean. a[r][j]: majorant j at corner r, scaled to about 1, all
// positive. The program max sum y, a y <= 1, y >= 0 starts feasible at y = 0; the value of the
// game is 1 / sum y, the weights are y / sum y and the mixture of the corners is the dual solution.
// Bland's rule; the pivots are capped, since any weights give a valid bound.
bool solveGame(double a[4][kMaxColumns], int n, double* w, double* mix)
{
    double t[5][kMaxColumns + 5];
    int basis[4];
    const int cols = n + 4;
    for (int r = 0; r < 4; ++r) {
        for (int j = 0; j < n; ++j)
            t[r][j] = a[r][j];
        for (int j = 0; j < 4; ++j)
            t[r][n + j] = r == j ? 1.0 : 0.0;
        t[r][cols] = 1.0;
        basis[r] = n + r;
    }
    for (int j = 0; j <= cols; ++j)
        t[4][j] = j < n ? -1.0 : 0.0;
    for (int it = 0; it < 64; ++it) {
        int in = -1;
        for (int j = 0; j < cols && in < 0; ++j)
            if (t[4][j] < -1e-12)
                in = j;
        if (in < 0)
            break;
        int out = -1;
        double best = 0.0;
        for (int r = 0; r < 4; ++r) {
            if (!(t[r][in] > 1e-12))
                continue;
            const double q = t[r][cols] / t[r][in];
            if (out < 0 || q < best || (q == best && basis[r] < basis[out])) {
                out = r;
                best = q;
            }
        }
        if (out < 0)
            return false;
        const double pivot = t[out][in];
        for (int j = 0; j <= cols; ++j)
            t[out][j] /= pivot;
        for (int r = 0; r < 5; ++r) {
            if (r == out)
                continue;
            const double f = t[r][in];
            if (f == 0.0)
                continue;
            for (int j = 0; j <= cols; ++j)
                t[r][j] -= f * t[out][j];
        }
        basis[out] = in;
    }
    for (int j = 0; j < n; ++j)
        w[j] = 0.0;
    double sum = 0.0, mixSum = 0.0;
    for (int r = 0; r < 4; ++r)
        if (basis[r] < n)
            w[basis[r]] = std::fmax(t[r][cols], 0.0);
    for (int j = 0; j < n; ++j)
        sum += w[j];
    for (int r = 0; r < 4; ++r) {
        mix[r] = std::fmax(t[4][n + r], 0.0);
        mixSum += mix[r];
    }
    if (!(sum > 0.0) || !(mixSum > 0.0) || !std::isfinite(sum) || !std::isfinite(mixSum))
        return false;
    for (int j = 0; j < n; ++j)
        w[j] /= sum;
    for (int r = 0; r < 4; ++r)
        mix[r] /= mixSum;
    return true;
}

class Search {
public:
    Search(const Region& region, const MedialOptions& opt, DiskResult& out)
        : m_region(region), m_opt(opt), m_out(out) {}

    void run();
    double meanBound(int outer, Point c, double hx, double hy);

private:
    void   addComponent(int outer);
    double signedDistance(const Component& k, Point p, bool& decided);
    void   tryCentre(int comp, Point p, double d);
    double gameBound(int comp, const Cell& cell, double d, Point& best, bool& haveBest);
    void   addMajorants(const Component& k, const QuerySeg& s, const Cell& cell, double h, const Point corner[4]);
    bool   addColumn(const double v[4]);
    void   push(int comp, Point c, double hx, double hy, double cap);
    double target(double upper) const
    {
        return m_opt.radiusTol > 0.0 ? m_opt.radiusTol : 0.005 * upper;
    }
    void fail(MedialReason reason);
    void contacts();

    const Region&          m_region;
    const MedialOptions&   m_opt;
    DiskResult&            m_out;
    std::vector<Component> m_comp;
    std::priority_queue<Cell, std::vector<Cell>, Later> m_heap;
    long                   m_nextId = 0;
    int                    m_bestComp = -1;       // index into m_comp
    double                 m_lower = 0.0;
    double                 m_col[4][kMaxColumns];
    int                    m_cols = 0;
};

void Search::addComponent(int outer)
{
    Component k;
    k.outer = outer;
    const std::vector<Contour>& c = m_region.contours();
    detail::collectSegments(c[static_cast<std::size_t>(outer)].path, outer, k.table.seg);
    for (int hole : m_region.children(outer))
        detail::collectSegments(c[static_cast<std::size_t>(hole)].path, hole, k.table.seg);
    k.table.box.reserve(k.table.seg.size());
    for (const QuerySeg& s : k.table.seg)
        k.table.box.push_back(detail::queryBox(s));
    k.table.tree.build(k.table.box);
    k.box = c[static_cast<std::size_t>(outer)].bounds;
    k.err = tolerance(k.box) / 16.0;
    k.size = std::fmax(k.box.xmax - k.box.xmin, k.box.ymax - k.box.ymin);
    m_comp.push_back(std::move(k));
}

// The computed distance to the boundary, positive inside and negative outside. Where the distance is at
// most E the sign is not decided: +distance, the larger of the two readings.
double Search::signedDistance(const Component& k, Point p, bool& decided)
{
    ++m_out.queries;
    const detail::SegTable& t = k.table;
    const detail::BoxTree::Hit hit = t.tree.nearest(p, -1.0, [&](std::int32_t item) {
        return detail::distanceTo(t.seg[static_cast<std::size_t>(item)], p);
    });
    decided = hit.distance > k.err;
    if (!decided)
        return hit.distance;
    int winding = 0;
    t.tree.column(p.x, [&](std::int32_t item) {
        const std::size_t i = static_cast<std::size_t>(item);
        winding += detail::windingOf(t.seg[i], t.box[i], p);
    });
    return winding == 1 ? hit.distance : -hit.distance;
}

void Search::tryCentre(int comp, Point p, double d)
{
    const double lower = d - m_comp[static_cast<std::size_t>(comp)].err;
    if (lower > m_lower) {
        m_lower = lower;
        m_bestComp = comp;
        m_out.centre = p;
    }
}

bool Search::addColumn(const double v[4])
{
    if (m_cols == kMaxColumns)
        return false;
    for (int r = 0; r < 4; ++r)
        m_col[r][m_cols] = v[r];
    ++m_cols;
    return true;
}

void Search::addMajorants(const Component& k, const QuerySeg& s, const Cell& cell, double h, const Point corner[4])
{
    double v[4];
    const bool arc = s.bulge != 0.0 && !detail::same(s.a, s.b);
    const double sag = arc ? detail::arcSagitta(s.a, s.b, s.bulge) : 0.0;
    for (int r = 0; r < 4; ++r)
        v[r] = detail::distPointSeg(s.a, s.b, 0.0, corner[r]) + sag;
    addColumn(v);
    if (!arc)
        return;
    const Point foot = detail::closestOnSeg(s.a, s.b, s.bulge, cell.c).p;
    for (int r = 0; r < 4; ++r)
        v[r] = dist(foot, corner[r]);
    addColumn(v);

    Point o;
    double radius = 0.0;
    detail::arcCentre(s.a, s.b, s.bulge, o, radius);
    if (!(radius <= 0x1p+10 * k.size))
        return;
    const Point mid = detail::arcApex(s.a, s.b, s.bulge);
    const Point from = sub(cell.c, o);
    const double away = detail::norm(from);
    for (int half = 0; half < 2; ++half) {
        Point a = half == 0 ? s.a : mid, b = half == 0 ? mid : s.b;
        if (s.bulge < 0.0)
            std::swap(a, b);
        const Point oa = sub(a, o), ob = sub(b, o);
        bool inWedge = true;
        for (int r = 0; r < 4; ++r) {
            const Point q = sub(corner[r], o);
            inWedge = inWedge && detail::cross(oa, q) >= 0.0 && detail::cross(q, ob) >= 0.0;
        }
        if (!inWedge)
            continue;
        const Point u = away > 0.0 ? pt(from.x / away, from.y / away) : Point();
        for (int r = 0; r < 4; ++r) {
            const Point q = sub(corner[r], o);
            v[r] = std::fmax(detail::norm(q) - radius, radius - dot(u, q));
        }
        addColumn(v);
        if (away <= h) {
            for (int r = 0; r < 4; ++r)
                v[r] = std::fmax(dist(corner[r], o) - radius, radius);
            addColumn(v);
        }
        return;
    }
}

double Search::gameBound(int comp, const Cell& cell, double d, Point& best, bool& haveBest)
{
    const Component& k = m_comp[static_cast<std::size_t>(comp)];
    const double h = detail::norm(pt(cell.hx, cell.hy));
    haveBest = false;
    // Only a site within d(c) + 2 h of c can be the nearest one somewhere in the cell. Of those the nearest
    // in each of eight directions is taken: opposite walls are what makes the bound sharp.
    const double reach = d + 2.0 * h + 2.0 * k.err;
    struct Near {
        double d = HUGE_VAL;
        std::int32_t item = -1;
    } near[kSectors];
    k.table.tree.overlaps(detail::nearBox(cell.c, reach), [&](std::int32_t item) {
        const QuerySeg& s = k.table.seg[static_cast<std::size_t>(item)];
        const detail::Closest q = detail::closestOnSeg(s.a, s.b, s.bulge, cell.c);
        if (!(q.dist <= reach))
            return;
        const Point g = sub(q.p, cell.c);
        const int sector = (g.x < 0.0 ? 1 : 0) + (g.y < 0.0 ? 2 : 0) + (std::fabs(g.x) < std::fabs(g.y) ? 4 : 0);
        Near& n = near[sector];
        if (q.dist < n.d || (q.dist == n.d && item < n.item)) {
            n.d = q.dist;
            n.item = item;
        }
    });
    const Point corner[4] = {pt(cell.c.x - cell.hx, cell.c.y - cell.hy), pt(cell.c.x + cell.hx, cell.c.y - cell.hy),
                             pt(cell.c.x - cell.hx, cell.c.y + cell.hy), pt(cell.c.x + cell.hx, cell.c.y + cell.hy)};
    m_cols = 0;
    for (const Near& n : near)
        if (n.item >= 0)
            addMajorants(k, k.table.seg[static_cast<std::size_t>(n.item)], cell, h, corner);
    if (m_cols == 0)
        return HUGE_VAL;
    double scaled[4][kMaxColumns];
    for (int r = 0; r < 4; ++r)
        for (int j = 0; j < m_cols; ++j)
            scaled[r][j] = std::fmax(m_col[r][j] / k.size, 0.0) + 1.0;     // 1 added to all: the same game
    double w[kMaxColumns], mix[4];
    if (!solveGame(scaled, m_cols, w, mix))
        return HUGE_VAL;
    double bound = -HUGE_VAL;
    for (int r = 0; r < 4; ++r) {
        double mean = 0.0;
        for (int j = 0; j < m_cols; ++j)
            mean += w[j] * m_col[r][j];
        bound = std::fmax(bound, mean);
    }
    best = pt(cell.c.x + cell.hx * (mix[1] + mix[3] - mix[0] - mix[2]),
              cell.c.y + cell.hy * (mix[2] + mix[3] - mix[0] - mix[1]));
    haveBest = true;
    return bound + 2.0 * k.err;
}

void Search::push(int comp, Point c, double hx, double hy, double cap)
{
    ++m_out.cells;
    const Component& k = m_comp[static_cast<std::size_t>(comp)];
    Cell cell;
    cell.comp = comp;
    cell.c = c;
    cell.hx = hx;
    cell.hy = hy;
    const double h = detail::norm(pt(hx, hy));
    bool decided = false;
    const double d = signedDistance(k, c, decided);
    if (decided && d > 0.0)
        tryCentre(comp, c, d);
    cell.bound = std::fmin(cap, d + h + 2.0 * k.err);
    if (cell.bound <= m_lower)
        return;
    Point best;
    bool haveBest = false;
    cell.bound = std::fmin(cell.bound, gameBound(comp, cell, std::fabs(d), best, haveBest));
    if (cell.bound <= m_lower)
        return;
    if (haveBest) {
        const double there = signedDistance(k, best, decided);
        if (decided && there > 0.0)
            tryCentre(comp, best, there);
    }
    if (cell.bound <= m_lower)
        return;
    cell.id = m_nextId++;
    m_heap.push(cell);
}

double Search::meanBound(int outer, Point c, double hx, double hy)
{
    addComponent(outer);
    Cell cell;
    cell.c = c;
    cell.hx = hx;
    cell.hy = hy;
    bool decided = false, haveBest = false;
    Point best;
    return gameBound(0, cell, std::fabs(signedDistance(m_comp[0], c, decided)), best, haveBest);
}

void Search::fail(MedialReason reason)
{
    m_out.status = Status::Fallback;
    m_out.reason = reason;
    m_out.centre = Point();
}

void Search::run()
{
    for (int outer : m_region.outerContours())
        addComponent(outer);
    for (std::size_t i = 0; i < m_comp.size(); ++i) {
        const Box& b = m_comp[i].box;
        // Grown by the rounding of the centre and the half sides.
        const double grow = m_comp[i].err;
        push(static_cast<int>(i), pt(0.5 * b.xmin + 0.5 * b.xmax, 0.5 * b.ymin + 0.5 * b.ymax),
             0.5 * (b.xmax - b.xmin) + grow, 0.5 * (b.ymax - b.ymin) + grow, HUGE_VAL);
    }
    double upper = m_lower;
    while (!m_heap.empty()) {
        const Cell top = m_heap.top();
        upper = std::fmax(top.bound, m_lower);
        if (m_lower > 0.0 && upper - m_lower <= target(upper))
            break;
        const Component& k = m_comp[static_cast<std::size_t>(top.comp)];
        // The margins alone keep the bounds 3 E apart, and a cell of size E is decided as well as it
        // ever will be.
        if (target(upper) < 3.0 * k.err || std::fmax(top.hx, top.hy) <= k.err)
            return fail(MedialReason::ToleranceFloor);
        if (m_out.cells + 2 > m_opt.maxCells)
            return fail(MedialReason::WorkLimit);
        m_heap.pop();
        if (top.hx >= top.hy) {
            const double q = 0.5 * top.hx;
            push(top.comp, pt(top.c.x - q, top.c.y), q, top.hy, top.bound);
            push(top.comp, pt(top.c.x + q, top.c.y), q, top.hy, top.bound);
        } else {
            const double q = 0.5 * top.hy;
            push(top.comp, pt(top.c.x, top.c.y - q), top.hx, q, top.bound);
            push(top.comp, pt(top.c.x, top.c.y + q), top.hx, q, top.bound);
        }
        upper = m_lower;
    }
    if (m_bestComp < 0)
        return fail(MedialReason::ToleranceFloor);
    m_out.found = true;
    m_out.component = m_comp[static_cast<std::size_t>(m_bestComp)].outer;
    m_out.radius = m_lower;
    m_out.radiusUpper = upper;
    contacts();
}

void Search::contacts()
{
    const Component& k = m_comp[static_cast<std::size_t>(m_bestComp)];
    const Point c = m_out.centre;
    const double reach = m_out.radiusUpper + k.err;
    for (const QuerySeg& s : k.table.seg) {
        const Nearest n = detail::nearestOn(s, c);
        if (!(n.distance <= reach))
            continue;
        Contact q;
        q.contour = s.path;
        q.seg = s.seg;
        q.tag = m_region[static_cast<std::size_t>(s.path)].path.tag(static_cast<std::size_t>(s.seg));
        q.t = n.t;
        q.point = n.point;
        q.distance = n.distance;
        q.kind = n.t <= 0.0 ? ContactKind::Start : n.t >= 1.0 ? ContactKind::End : ContactKind::Interior;
        if (s.bulge != 0.0) {
            Point o;
            double radius = 0.0;
            detail::arcCentre(s.a, s.b, s.bulge, o, radius);
            if (dist(o, c) + radius <= reach)
                q.kind = ContactKind::WholeArc;
        }
        // Two segments that meet at the contact give it once; a whole arc is always kept.
        bool again = false;
        if (q.kind != ContactKind::WholeArc)
            for (const Contact& e : m_out.contacts)
                again = again || (e.kind != ContactKind::WholeArc && dist(e.point, q.point) <= 2.0 * k.err);
        if (!again)
            m_out.contacts.push_back(q);
    }
}

} // namespace

double cellMeanBound(const Region& region, int outer, Point centre, double hx, double hy)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    const MedialOptions opt;
    DiskResult unused;
    return Search(region, opt, unused).meanBound(outer, centre, hx, hy);
}

const char* reasonText(MedialReason reason)
{
    switch (reason) {
    case MedialReason::None: return "none";
    case MedialReason::Upstream: return "the status of the region";
    case MedialReason::OutsideDomain: return "outside the input domain";
    case MedialReason::BadOption: return "an option is not valid";
    case MedialReason::ToleranceFloor: return "finer than the arithmetic can decide";
    case MedialReason::WorkLimit: return "the work limit was reached";
    case MedialReason::Unsupported: return "touching loops or a nearly straight arc";
    case MedialReason::Unresolved: return "an edge without its counterpart";
    case MedialReason::CheckFailed: return "a check of the graph failed";
    }
    return "unknown";
}

DiskResult largestInscribedCircle(const Region& region, const MedialOptions& opt)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    DiskResult out;
    const auto refuse = [&](Status status, MedialReason reason) {
        out.status = status;
        out.reason = reason;
        return out;
    };
    if (!(opt.radiusTol >= 0.0 && opt.radiusTol <= kDomainLimit) || opt.maxCells < 1)
        return refuse(Status::InvalidInput, MedialReason::BadOption);
    if (region.status() == Status::InvalidInput || region.status() == Status::Fallback)
        return refuse(region.status(), MedialReason::Upstream);
    if (!inDomain(region))
        return refuse(Status::InvalidInput, MedialReason::OutsideDomain);
    if (region.status() == Status::Repaired) {
        out.status = Status::Repaired;
        out.reason = MedialReason::Upstream;
    }
    if (region.empty())
        return out;
    Search(region, opt, out).run();
    return out;
}

} // namespace experimental
} // namespace camclip
