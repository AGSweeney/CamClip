// CamClip v1. SPDX-License-Identifier: MIT
//
// EXPERIMENTAL: the medial axis (camclip/experimental/medial.h).
//
//   MA1 the graph: nodes and edges name each other, the kind of a node is its degree, the closed curves are the
//       holes, the edges stand in order around a node
//   MA2 nodes and samples lie on the axis: their clearance by the reference functions of the tests (not by the
//       library) is the stated radius, and they are inside
//   MA3 contacts: they lie on the sites the edge names, at the stated radius, a on the right and b on the left
//   MA4 nothing is missing: from a random interior point the disk at its nearest boundary point grows, by the
//       reference functions alone, until something else stops it; its centre lies on an edge
//   MA5 between two samples the axis and the clearance are within the tolerance asked for
//   MA6 the clearance along an edge stays between those of its ends and extrema, and the largest of all is the one of
//       largestInscribedCircle
//   MA7 known shapes: nodes, edges, positions, radii
//   MA8 moves, turns, reflections, scales by powers of two (bit for bit), split walls and arcs, the order and the
//       start of the loops, repeated calls (bit for bit)
//   MA9 the outcomes without a graph are distinct, and give none; a bad component leaves the others
//   MA10 the letters of tests/data/letters, and a line of them
//   MA11 the index changes the work and not the result (bit for bit)
//   MA12 events: as many loops as holes, one neck less than maxima; and for a radius away from every event, the parts of
//       the axis are as many as the pieces of the region shrunk by that radius, with as many closed curves as holes
//   MA13 the contacts of the edges fill the boundary, but for parts on the disk of a node, and do not overlap
//   MA14 corners: one entry for each, its bend, and no point that the branch covers is farther from the disk at its end
//       than stated, with one that far; two walls that meet give r (1 / cos(bend / 2) - 1)
//
// Time budget: the default run under 1 minute on the slowest host.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "camclip/camclip.h"
#include "camclip/experimental/medial.h"
#include "ccl.h"
#include "check.h"
#include "gen.h"
#include "medial/axis_impl.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;
using namespace camclip::experimental;

namespace {

const double kPi = std::acos(-1.0);

struct Tally {
    long rangeEnds = 0, maxima = 0, offsets = 0, offsetFallbacks = 0, extrema = 0, regions = 0, components = 0, nodes = 0, edges = 0, samples = 0, walks = 0, illWalks = 0;
    double spread = 0.0;
} g;

double sizeOf(const Region& r)
{
    const Box b = r.bounds();
    return std::max(b.xmax - b.xmin, b.ymax - b.ymin);
}

double away(Point a, Point b) { return std::hypot(a.x - b.x, a.y - b.y); }

double toSegment(Point p, Point a, Point b)
{
    const double dx = b.x - a.x, dy = b.y - a.y, l2 = dx * dx + dy * dy;
    const double u = l2 > 0.0 ? std::min(std::max(((p.x - a.x) * dx + (p.y - a.y) * dy) / l2, 0.0), 1.0) : 0.0;
    return away(p, {a.x + u * dx, a.y + u * dy});
}

struct Wanted {
    int corner = -1, centre = -1, change = -1, junction = -1, isolated = -1, edges = -1;
};

// The distance of c from the piece of boundary a site names.
double toSite(const Region& r, const MedialSite& s, Point c)
{
    const Path& p = r[static_cast<std::size_t>(s.contour)].path;
    const std::size_t k = static_cast<std::size_t>(s.seg);
    if (s.vertex)
        return away(p.v[k].p, c);
    Path one;
    one.moveTo(p.v[k].p).bulgeTo(p.v[(k + 1) % p.v.size()].p, p.v[k].bulge);
    return static_cast<double>(refDistance(Paths{one}, c));
}

std::vector<std::vector<MedialSample>> examine(const Region& r, const MedialComponent& c, double tol)
{
    std::vector<std::vector<MedialSample>> lines;
    const Paths  loops = r.component(c.outer).paths();
    const double eps = tolerance(r[static_cast<std::size_t>(c.outer)].bounds);
    const int    nodes = static_cast<int>(c.nodes.size()), edges = static_cast<int>(c.edges.size());
    g.nodes += nodes;
    g.edges += edges;
    int holes = 0;
    for (const int h : r.children(c.outer)) {
        (void)h;
        ++holes;
    }
    CHECK(c.cycles == holes && c.reason == MedialReason::None);
    CHECK(nodes > 0 && edges - nodes + 1 == holes);
    std::vector<int> uses(c.edges.size(), 0);
    for (int i = 0; i < nodes; ++i) {
        const MedialNode& n = c.nodes[static_cast<std::size_t>(i)];
        const std::size_t degree = n.edges.size();
        CHECK(degree == 0   ? n.kind == MedialNodeKind::Isolated
              : degree == 1 ? n.kind == MedialNodeKind::Corner || n.kind == MedialNodeKind::ArcCentre
              : degree == 2 ? n.kind == MedialNodeKind::SiteChange
                            : n.kind == MedialNodeKind::Junction);
        for (const int e : n.edges) {
            if (!CHECK(e >= 0 && e < edges))
                return lines;
            ++uses[static_cast<std::size_t>(e)];
            CHECK(c.edges[static_cast<std::size_t>(e)].from == i || c.edges[static_cast<std::size_t>(e)].to == i);
        }
        GUARANTEE("MA2.node", std::fabs(static_cast<double>(refDistance(loops, n.centre)) - n.radius) / eps, 9.0);
        CHECK(n.radius <= eps || refWinding(loops, n.centre) == 1);
        g.spread = std::max(g.spread, n.error / sizeOf(r));
    }
    for (int i = 0; i < edges; ++i) {
        const MedialEdge& e = c.edges[static_cast<std::size_t>(i)];
        CHECK(uses[static_cast<std::size_t>(i)] == 2);
        if (!CHECK(e.from >= 0 && e.from < nodes && e.to >= 0 && e.to < nodes))
            return lines;
        lines.push_back(sampleEdge(r, c, i, tol));
        const std::vector<MedialSample>& s = lines.back();
        if (!CHECK(s.size() >= 2))
            return lines;
        g.samples += static_cast<long>(s.size());
        CHECK(away(s.front().centre, c.nodes[static_cast<std::size_t>(e.from)].centre) == 0.0);
        CHECK(away(s.back().centre, c.nodes[static_cast<std::size_t>(e.to)].centre) == 0.0);
        double last = e.a0, lowest = std::min(s.front().radius, s.back().radius);
        double highest = std::max(s.front().radius, s.back().radius);
        const auto foot = [&](const MedialSite& w, double t) {
            const Path& p = r[static_cast<std::size_t>(w.contour)].path;
            const std::size_t k = static_cast<std::size_t>(w.seg);
            return w.vertex ? p.v[k].p : refPointOn(p, k, t);
        };
        for (const bool end : {false, true}) {
            const MedialSample& m = end ? s.back() : s.front();
            const Point qa = foot(e.a, end ? e.a1 : e.a0), qb = foot(e.b, end ? e.b1 : e.b0);
            GUARANTEE("MA3.end", std::max(away(qa, m.onA), away(qb, m.onB)) / eps, 1.0);
            GUARANTEE("MA3.end", std::max(std::fabs(away(qa, m.centre) - m.radius), std::fabs(away(qb, m.centre) - m.radius)) / eps, 8.0);
        }
        for (const MedialExtremum& x : e.extrema) {
            CHECK(x.a > last && x.a < e.a1);
            long found = 0;
            for (const MedialSample& m : s)
                found += m.centre.x == x.at.centre.x && m.centre.y == x.at.centre.y && m.radius == x.at.radius ? 1 : 0;
            CHECK(found == 1);
            last = x.a;
            ++g.extrema;
            GUARANTEE("MA6.extremum", std::fabs(static_cast<double>(refDistance(loops, x.at.centre)) - x.at.radius) / eps, 2.0);
            lowest = std::min(lowest, x.at.radius);
            highest = std::max(highest, x.at.radius);
        }
        for (const MedialSample& m : s) {
            GUARANTEE("MA6.range", std::max(lowest - m.radius, m.radius - highest) / eps, 8.0);
        }
        double length = 0.0;
        for (std::size_t k = 1; k < s.size(); ++k)
            length += away(s[k - 1].centre, s[k].centre);
        for (std::size_t k = 1; k + 1 < s.size(); ++k) {
            const MedialSample& m = s[k];
            GUARANTEE("MA2.sample", std::fabs(static_cast<double>(refDistance(loops, m.centre)) - m.radius) / eps, 2.0);
            CHECK(refWinding(loops, m.centre) == 1);
            GUARANTEE("MA3.distance", std::fabs(away(m.centre, m.onA) - m.radius) / eps, 2.0);
            GUARANTEE("MA3.distance", std::fabs(away(m.centre, m.onB) - m.radius) / eps, 2.0);
            GUARANTEE("MA3.site", toSite(r, e.a, m.onA) / eps, 1.0);
            GUARANTEE("MA3.site", toSite(r, e.b, m.onB) / eps, 1.0);
            const double dx = s[k + 1].centre.x - s[k - 1].centre.x, dy = s[k + 1].centre.y - s[k - 1].centre.y;
            if (length > 1e-4 * sizeOf(r) && away(m.onA, m.onB) > 1e-3 * m.radius) {
                const double a = dx * (m.onA.y - m.centre.y) - dy * (m.onA.x - m.centre.x);
                const double b = dx * (m.onB.y - m.centre.y) - dy * (m.onB.x - m.centre.x);
                CHECK(a < b);
            }
        }
    }
    return lines;
}

// From p away from its nearest boundary point: the centre at which another part of the boundary stops the disk.
bool walk(const Paths& loops, Point p, Point foot, double size, double slack, Point& centre)
{
    const double d = away(p, foot);
    const Point  u{(p.x - foot.x) / d, (p.y - foot.y) / d};
    double lo = d, hi = size;
    for (int i = 0; i < 60; ++i) {
        const double m = 0.5 * (lo + hi);
        const Point  c{foot.x + m * u.x, foot.y + m * u.y};
        if (refWinding(loops, c) == 1 && static_cast<double>(refDistance(loops, c)) >= m - slack)
            lo = m;
        else
            hi = m;
    }
    centre = {foot.x + lo * u.x, foot.y + lo * u.y};
    return true;
}

// The contacts of all edges fill every segment, but for the parts that lie on the disk of a node.
void feetCovered(const Region& r, const MedialComponent& c)
{
    const double eps = tolerance(r[static_cast<std::size_t>(c.outer)].bounds);
    std::vector<int> loops = r.children(c.outer);
    loops.push_back(c.outer);
    struct Span {
        double from, to;
    };
    for (const int l : loops) {
        const Path& p = r[static_cast<std::size_t>(l)].path;
        std::vector<std::vector<Span>> feet(p.segmentCount());
        for (const MedialEdge& e : c.edges) {
            if (e.a.contour == l && !e.a.vertex)
                feet[static_cast<std::size_t>(e.a.seg)].push_back({e.a0, e.a1});
            if (e.b.contour == l && !e.b.vertex)
                feet[static_cast<std::size_t>(e.b.seg)].push_back({e.b1, e.b0});
        }
        for (std::size_t k = 0; k < feet.size(); ++k) {
            std::vector<Span>& f = feet[k];
            std::sort(f.begin(), f.end(), [](const Span& x, const Span& y) { return x.from < y.from; });
            f.push_back({1.0, 1.0});
            double at = 0.0;
            for (const Span& x : f) {
                GUARANTEE("MA13.overlap", (at - x.from) / 1e-9, 1.0);
                if (x.from > at)
                    for (const double t : {at, 0.5 * (at + x.from), x.from}) {
                        const Point q = refPointOn(p, k, t);
                        double      off = HUGE_VAL;
                        for (const MedialNode& n : c.nodes)
                            off = std::min(off, std::fabs(away(q, n.centre) - n.radius));
                        GUARANTEE("MA13.gap", off / eps, 9.0);
                    }
                at = std::max(at, x.to);
            }
        }
    }
}

void corners(const Region& r, const MedialComponent& c, const std::vector<std::vector<MedialSample>>& lines)
{
    const double eps = tolerance(r[static_cast<std::size_t>(c.outer)].bounds);
    const std::vector<MedialCorner> all = cornerBranches(r, c);
    std::size_t tips = 0;
    for (const MedialNode& n : c.nodes)
        tips += n.kind == MedialNodeKind::Corner ? 1 : 0;
    CHECK(all.size() == tips);
    std::vector<double> sizes;
    for (const MedialCorner& k : all) {
        const MedialNode& tip = c.nodes[static_cast<std::size_t>(k.node)];
        const MedialNode& end = c.nodes[static_cast<std::size_t>(k.end)];
        CHECK(tip.kind == MedialNodeKind::Corner && end.edges.size() != 2 && !k.edges.empty());
        CHECK(k.bend > 0.0 && k.bend <= kPi && k.uncovered >= 0.0);
        const Path& p = r[static_cast<std::size_t>(k.at.contour)].path;
        GUARANTEE("MA14.place", away(p.v[static_cast<std::size_t>(k.at.seg)].p, tip.centre) / eps, 64.0);
        if (!std::isfinite(k.uncovered)) {
            CHECK(end.kind == MedialNodeKind::Corner && k.edges.size() == c.edges.size());
            continue;
        }
        sizes.push_back(k.uncovered);
        double far = away(tip.centre, end.centre) - end.radius;
        for (const int e : k.edges)
            for (const MedialSample& m : lines[static_cast<std::size_t>(e)]) {
                for (const Point q : {m.onA, m.onB})
                    far = std::max(far, away(q, end.centre) - end.radius);
                GUARANTEE("MA14.disks", (away(m.centre, end.centre) + m.radius - end.radius - k.uncovered) / eps, 16.0);
            }
        // The boundary itself: what the edges touch, and all that the disk of a node on the way touches.
        const auto touch = [&](const MedialSite& site, double t0, double t1) {
            for (int j = 0; j <= 32 && !site.vertex; ++j)
                far = std::max(far, away(refPointOn(r[static_cast<std::size_t>(site.contour)].path, static_cast<std::size_t>(site.seg),
                                                    t0 + (t1 - t0) * j / 32.0), end.centre) - end.radius);
        };
        for (std::size_t j = 0; j < k.edges.size(); ++j) {
            const MedialEdge& e = c.edges[static_cast<std::size_t>(k.edges[j])];
            touch(e.a, e.a0, e.a1);
            touch(e.b, e.b0, e.b1);
            if (j == 0)
                continue;
            const MedialEdge& last = c.edges[static_cast<std::size_t>(k.edges[j - 1])];
            const int         on = e.from == last.from || e.from == last.to ? e.from : e.to;
            const MedialNode& n = c.nodes[static_cast<std::size_t>(on)];
            for (std::size_t q = 0; q < p.segmentCount(); ++q)
                for (int h = 0; h <= 32; ++h) {
                    const Point z = refPointOn(p, q, h / 32.0);
                    if (std::fabs(away(z, n.centre) - n.radius) <= 16.0 * eps)
                        far = std::max(far, away(z, end.centre) - end.radius);
                }
        }
        GUARANTEE("MA14.most", (far - k.uncovered) / eps, 16.0);
        GUARANTEE("MA14.reached", (k.uncovered - far) / (16.0 * eps + 1e-3 * sizeOf(r)), 1.0);
        const MedialEdge& e = c.edges[static_cast<std::size_t>(k.edges[0])];
        const auto line = [&](const MedialSite& s) {
            return !s.vertex && r[static_cast<std::size_t>(s.contour)].path.v[static_cast<std::size_t>(s.seg)].bulge == 0.0;
        };
        if (k.edges.size() == 1 && line(e.a) && line(e.b)) {
            const double half = 0.5 * k.bend;
            GUARANTEE("MA14.walls", std::fabs(k.uncovered - 2.0 * end.radius * std::pow(std::sin(0.5 * half), 2) / std::cos(half)) /
                      (eps * (64.0 + 1.0 / std::cos(half))), 1.0);
        }
    }
    const double limit = sizes.empty() ? 1.0 : sizes[sizes.size() / 2];
    const std::vector<bool> keep = edgesWithout(c, all, limit);
    std::vector<bool>       want(c.edges.size(), true);
    for (const MedialCorner& k : all)
        for (const int e : k.edges)
            if (k.uncovered < limit)
                want[static_cast<std::size_t>(e)] = false;
    CHECK(keep == want);
    const std::vector<bool> none = edgesWithout(c, all, 0.0);
    CHECK(std::count(none.begin(), none.end(), false) == 0);
}

void nothingMissing(const Region& r, const MedialComponent& c, const std::vector<std::vector<MedialSample>>& lines,
                    double tol, Rng& rng, int count)
{
    const Paths   loops = r.component(c.outer).paths();
    const Box     b = r[static_cast<std::size_t>(c.outer)].bounds;
    const double  size = std::max(b.xmax - b.xmin, b.ymax - b.ymin);
    const Locator near(r);
    for (int i = 0; i < count; ++i) {
        const Point p{rng.uniform(b.xmin, b.xmax), rng.uniform(b.ymin, b.ymax)};
        if (refWinding(loops, p) != 1)
            continue;
        const auto hit = near.nearest(p);
        if (hit.distance < 1e-3 * size)
            continue;
        Point a, z;
        walk(loops, p, hit.point, size, 1e-12 * size, a);
        walk(loops, p, hit.point, size, 1e-10 * size, z);
        if (away(a, z) > 1e-5 * size) {          // nearly the same foot: the stop is not decided in doubles
            ++g.illWalks;
            continue;
        }
        ++g.walks;
        double best = HUGE_VAL;
        for (const MedialNode& n : c.nodes)
            best = std::min(best, away(a, n.centre));
        for (const auto& s : lines)
            for (std::size_t k = 1; k < s.size(); ++k)
                best = std::min(best, toSegment(a, s[k - 1].centre, s[k].centre));
        GUARANTEE("MA4", best / (4.0 * tol + 4e-5 * size), 1.0);
    }
}

void betweenSamples(const Region& r, const MedialComponent& c, const std::vector<std::vector<MedialSample>>& lines,
                    double tol)
{
    // A finer sampling against the straight pieces of the coarse one.
    for (std::size_t i = 0; i < lines.size(); ++i)
        for (const MedialSample& m : sampleEdge(r, c, static_cast<int>(i), 0.02 * tol)) {
            double best = HUGE_VAL;               // the centre and the clearance against one piece
            for (std::size_t k = 1; k < lines[i].size(); ++k) {
                const MedialSample &p = lines[i][k - 1], &q = lines[i][k];
                const double dx = q.centre.x - p.centre.x, dy = q.centre.y - p.centre.y, l2 = dx * dx + dy * dy;
                const double u = l2 > 0.0 ? std::min(std::max(((m.centre.x - p.centre.x) * dx +
                                                               (m.centre.y - p.centre.y) * dy) / l2, 0.0), 1.0) : 0.0;
                best = std::min(best, std::max(away(m.centre, {p.centre.x + u * dx, p.centre.y + u * dy}),
                                               std::fabs(m.radius - (p.radius + u * (q.radius - p.radius)))));
            }
            GUARANTEE("MA5", best / tol, 1.05);
        }
}

void events(const Region& r, const MedialResult& m, Rng& rng, int radii)
{
    const double size = sizeOf(r);
    std::vector<double> at;
    double largest = 0.0;
    for (const MedialComponent& c : m.components) {
        const std::vector<ClearanceEvent> e = clearanceEvents(r, c);
        long maxima = 0, necks = 0, loops = 0;
        for (std::size_t i = 0; i < e.size(); ++i) {
            CHECK(i == 0 || e[i].radius <= e[i - 1].radius);
            CHECK((e[i].node >= 0) != (e[i].edge >= 0 && e[i].extremum >= 0));
            at.push_back(e[i].radius);
            largest = std::max(largest, e[i].radius);
            if (e[i].kind == ClearanceEventKind::Maximum) {
                ++maxima;
                continue;
            }
            const auto isMaximum = [&](int k) {
                return k >= 0 && k < static_cast<int>(e.size()) && e[static_cast<std::size_t>(k)].kind == ClearanceEventKind::Maximum;
            };
            if (e[i].kind == ClearanceEventKind::Neck) {
                ++necks;
                CHECK(isMaximum(e[i].maximum) && isMaximum(e[i].other) && e[i].maximum != e[i].other);
            } else {
                ++loops;
                CHECK(isMaximum(e[i].maximum));
            }
        }
        g.maxima += maxima;
        CHECK_MSG(maxima == necks + 1, std::to_string(maxima) + " " + std::to_string(necks));
        CHECK_MSG(loops == c.cycles, std::to_string(loops));
    }
    const double margin = 1e-5 * size;
    for (int k = 0; k < radii; ++k) {
        // just beside an event, or anywhere
        double radius = rng.uniform(0.02, 1.0) * largest;
        if (k % 3 != 0 && !at.empty())
            radius = at[static_cast<std::size_t>(rng.range(0, static_cast<int>(at.size()) - 1))] + (k % 3 == 1 ? 2.0 : -2.0) * margin;
        bool close = radius < margin;
        for (const double x : at)
            close = close || std::fabs(x - radius) < margin;
        if (close)
            continue;
        Report rep;
        const Region in = offset(r, -radius, OffsetOptions(), &rep);
        if (rep.status == Status::Fallback || rep.status == Status::InvalidInput) {
            ++g.offsetFallbacks;
            continue;
        }
        ++g.offsets;
        long parts = 0, loops = 0;
        for (const MedialComponent& c : m.components) {
            const ClearanceParts p = clearanceParts(r, c, radius);
            CHECK(!p.ambiguous);
            parts += static_cast<long>(p.parts.size());
            // The places of every edge with enough clearance lie in a range, the others in none.
            for (std::size_t n = 0; n < c.edges.size(); ++n) {
                const MedialEdge& e = c.edges[n];
                const auto inside = [&](double a) {
                    for (const ClearancePart& q : p.parts)
                        for (const MedialRange& x : q.ranges)
                            if (x.edge == static_cast<int>(n) && a >= x.a0 && a <= x.a1)
                                return true;
                    return false;
                };
                CHECK(inside(e.a0) == (c.nodes[static_cast<std::size_t>(e.from)].radius >= radius));
                CHECK(inside(e.a1) == (c.nodes[static_cast<std::size_t>(e.to)].radius >= radius));
                for (const MedialExtremum& x : e.extrema)
                    CHECK(inside(x.a) == (x.at.radius >= radius));
            }
            const Paths loopsOf = r.component(c.outer).paths();
            for (const ClearancePart& q : p.parts) {
                loops += q.loops;
                CHECK(q.radius >= radius && (!q.ranges.empty() || !q.nodes.empty()));
                for (const MedialRange& x : q.ranges) {
                    const MedialEdge& e = c.edges[static_cast<std::size_t>(x.edge)];
                    CHECK(x.a0 >= e.a0 && x.a1 <= e.a1 && x.a0 <= x.a1);
                    const Path& wall = r[static_cast<std::size_t>(e.a.contour)].path;
                    const std::size_t seg = static_cast<std::size_t>(e.a.seg);
                    if (e.a.vertex || wall.v[seg].bulge != 0.0)
                        continue;
                    // On a straight wall: the disk of this radius that touches it at the end of the range.
                    const Point u = wall.v[seg].p, v = wall.v[(seg + 1) % wall.v.size()].p;
                    const double l = away(u, v);
                    for (const double a : {x.a0, x.a1}) {
                        if (a == e.a0 || a == e.a1)
                            continue;
                        const Point f{u.x + a * (v.x - u.x), u.y + a * (v.y - u.y)};
                        const Point z{f.x - radius * (v.y - u.y) / l, f.y + radius * (v.x - u.x) / l};
                        GUARANTEE("MA12.range", std::fabs(static_cast<double>(refDistance(loopsOf, z)) - radius) / r.tolerance(), 64.0);
                        ++g.rangeEnds;
                    }
                }
            }
        }
        const long outers = static_cast<long>(in.outerContours().size());
        CHECK_MSG(parts == outers, std::to_string(parts) + " parts, offset " + std::to_string(outers) + " at " + std::to_string(radius));
        CHECK_MSG(loops == static_cast<long>(in.size()) - outers, std::to_string(loops) + " loops at " + std::to_string(radius));
    }
}

bool sameBits(const MedialResult& a, const MedialResult& b, int shift);
Path splitWalls(const Path& p, int n);

MedialResult study(const Region& r, Rng& rng, int walks)
{
    const MedialResult m = medialAxis(r);
    ++g.regions;
    CHECK_MSG(m.status == Status::Ok && m.reason == MedialReason::None, reasonText(m.reason));
    CHECK(m.components.size() == r.outerContours().size());
    CHECK(sameBits(m, medialAxisBy(r, false), 0));
    events(r, m, rng, walks > 0 ? 12 : 3);
    double widest = 0.0;
    const double tol = 1e-4 * sizeOf(r);
    for (const MedialComponent& c : m.components) {
        ++g.components;
        if (!CHECK_MSG(c.status == Status::Ok, reasonText(c.reason))) {
            std::printf("  outer %d at %.17g %.17g\n", c.outer, c.where.x, c.where.y);
            continue;
        }
        const auto lines = examine(r, c, tol);
        nothingMissing(r, c, lines, tol, rng, walks);
        feetCovered(r, c);
        corners(r, c, lines);
        betweenSamples(r, c, lines, tol);
        for (const MedialNode& n : c.nodes)
            widest = std::max(widest, n.radius);
        for (const MedialEdge& e : c.edges)
            for (const MedialExtremum& x : e.extrema)
                widest = std::max(widest, x.at.radius);
    }
    MedialOptions o;
    o.radiusTol = 1e-6 * sizeOf(r);
    const DiskResult d = largestInscribedCircle(r, o);
    if (CHECK(d.found)) {
        GUARANTEE("MA6.above", (widest - d.radiusUpper) / tolerance(r.bounds()), 2.0);
        GUARANTEE("MA6.below", (d.radius - widest) / tolerance(r.bounds()), 2.0);
    }
    return m;
}

MedialComponent known(const char* name, const Region& r, const Wanted& w, Rng& rng)
{
    setContext(name);
    const MedialResult m = study(r, rng, 40);
    int kinds[5] = {}, edges = 0;
    for (const MedialComponent& c : m.components) {
        edges += static_cast<int>(c.edges.size());
        for (const MedialNode& n : c.nodes)
            ++kinds[static_cast<int>(n.kind)];
    }
    std::printf("AXIS %-20s components %zu edges %d corner %d centre %d change %d junction %d isolated %d\n", name,
                m.components.size(), edges, kinds[0], kinds[1], kinds[2], kinds[3], kinds[4]);
    const auto is = [](int wanted, int got) { CHECK_MSG(wanted < 0 || wanted == got, std::to_string(got)); };
    is(w.corner, kinds[0]);
    is(w.centre, kinds[1]);
    is(w.change, kinds[2]);
    is(w.junction, kinds[3]);
    is(w.isolated, kinds[4]);
    is(w.edges, edges);
    return m.components.empty() ? MedialComponent() : m.components[0];
}

void hasNode(const MedialComponent& c, Point p, double radius, std::size_t degree, double eps)
{
    int hits = 0;
    for (const MedialNode& n : c.nodes)
        if (away(n.centre, p) <= eps && std::fabs(n.radius - radius) <= eps) {
            ++hits;
            CHECK_MSG(n.edges.size() == degree, std::to_string(n.edges.size()));
        }
    CHECK_MSG(hits == 1, std::to_string(hits));
}

Path hole(Path p) { return reversed(p); }

Region chambers()
{
    return makeRegion(Paths{rect(0, 0, 40, 40), rect(70, 0, 110, 40), rect(39, 16, 71, 24)}, FillRule::NonZero);
}

Region curvedSlot(double rc, double w, double sweep)
{
    const double ro = rc + 0.5 * w, ri = rc - 0.5 * w, c = std::cos(sweep), s = std::sin(sweep);
    Path p;
    p.moveTo({ro, 0}).bulgeTo({ro * c, ro * s}, std::tan(sweep / 4)).bulgeTo({ri * c, ri * s}, 1.0);
    p.bulgeTo({ri, 0}, -std::tan(sweep / 4)).bulgeTo({ro, 0}, 1.0).close();
    return makeRegion(p);
}

void tKnown(std::uint64_t seed)
{
    Rng rng(seed);
    const double e = 1e-8;
    Wanted w;
    w = Wanted{4, 0, 0, 1, 0, 4};
    MedialComponent c = known("square", makeRegion(rect(0, 0, 20, 20)), w, rng);
    hasNode(c, {10, 10}, 10, 4, e);
    w = Wanted{4, 0, 0, 2, 0, 5};
    c = known("rectangle", makeRegion(rect(0, 0, 100, 20)), w, rng);
    hasNode(c, {10, 10}, 10, 3, e);
    hasNode(c, {90, 10}, 10, 3, e);
    w = Wanted{3, 0, 0, 1, 0, 3};
    c = known("triangle", makeRegion(polyline({{0, 0}, {6, 0}, {0, 8}}, true)), w, rng);
    hasNode(c, {2, 2}, 2, 3, e);
    w = Wanted{0, 0, 0, 0, 1, 0};
    c = known("disk", makeRegion(circle({0, 0}, 25)), w, rng);
    hasNode(c, {0, 0}, 25, 0, e);
    for (const Region& r : {makeRegion(Paths{circle({0, 0}, 20), hole(circle({0, 0}, 10))}),
                            makeRegion(Paths{circle({0, 0}, 20), hole(transformed(circle({0, 0}, 10), Transform::rotate(0.7)))})}) {
        w = Wanted{0, 0, -1, 0, 0, -1};
        c = known("annulus", r, w, rng);
        for (const MedialNode& n : c.nodes) {
            CHECK_NEAR(away(n.centre, {0, 0}), 15.0, e);
            CHECK_NEAR(n.radius, 5.0, e);
        }
        for (int i = 0; i < static_cast<int>(c.edges.size()); ++i)
            for (const MedialSample& s : sampleEdge(r, c, i, 1e-3)) {
                CHECK_NEAR(away(s.centre, {0, 0}), 15.0, e);
                CHECK_NEAR(s.radius, 5.0, e);
            }
    }
    known("eccentric ring", makeRegion(Paths{circle({0, 0}, 20), hole(circle({8, 0}, 5))}), Wanted{0, 0, -1, 0, 0, -1}, rng);
    known("near concentric", makeRegion(Paths{circle({0, 0}, 20), hole(circle({1e-6, 0}, 5))}), Wanted{0, 0, -1, 0, 0, -1},
          rng);
    const Region capsule = makeRegion(genSlot({0, 0}, 60, 10));
    c = known("capsule", capsule, Wanted{0, 2, 0, 0, 0, 1}, rng);
    if (CHECK(c.nodes.size() == 2)) {
        CHECK_NEAR(away(c.nodes[0].centre, c.nodes[1].centre), 60.0, e);
        CHECK_NEAR(c.nodes[0].radius, 5.0, e);
        CHECK_NEAR(c.nodes[1].radius, 5.0, e);
    }
    known("rounded rectangle", makeRegion(roundedRect({5, 5}, 40, 12, 6)), Wanted{0, 4, 0, 2, 0, 5}, rng);
    known("L pocket", makeRegion(polyline({{0, 0}, {30, 0}, {30, 10}, {10, 10}, {10, 40}, {0, 40}}, true)),
          Wanted{5, 0, 2, 3, 0, 9}, rng);
    c = known("chambers", chambers(), Wanted{8, 0, -1, -1, 0, -1}, rng);
    double neck = HUGE_VAL;
    for (int i = 0; i < static_cast<int>(c.edges.size()); ++i)
        for (const MedialSample& s : sampleEdge(chambers(), c, i, 1e-3))
            if (std::fabs(s.centre.x - 55.0) < 15.1 && std::fabs(s.centre.y - 20.0) < 1.0)
                neck = std::min(neck, s.radius);
    CHECK_NEAR(neck, 4.0, e);
    known("square hole", makeRegion(Paths{rect(0, 0, 40, 40), hole(rect(10, 10, 30, 30))}), Wanted{4, 0, 8, 4, 0, 16}, rng);
    known("two disks", makeRegion(Paths{circle({0, 0}, 8), circle({40, 3}, 12)}), Wanted{0, 0, 0, 0, 2, 0}, rng);
    known("island in annulus", makeRegion(Paths{circle({0, 0}, 30), hole(circle({0, 0}, 20)), circle({0, 0}, 8)}),
          Wanted{0, 0, -1, 0, 1, -1}, rng);
    // two disks of radius 33 at (+-30, 0): one edge between their centres, clearance sqrt(189) in the middle
    const Region lobes = makeRegion(Paths{circle({-30, 0}, 33), circle({30, 0}, 33)});
    c = known("two lobes", lobes, Wanted{0, 2, 0, 0, 0, 1}, rng);
    hasNode(c, {-30, 0}, 33, 1, e);
    hasNode(c, {30, 0}, 33, 1, e);
    if (CHECK(c.edges.size() == 1 && c.edges[0].extrema.size() == 1)) {
        const MedialExtremum& x = c.edges[0].extrema[0];
        CHECK(!x.maximum);
        CHECK_NEAR(x.at.radius, std::sqrt(189.0), e);
        CHECK_NEAR(away(x.at.centre, {0, 0}), 0.0, e);
        CHECK_NEAR(away(x.at.onA, x.at.onB), 2 * std::sqrt(189.0), e);
    }
    c = known("curved slot", curvedSlot(50, 16, 72 * kPi / 180), Wanted{0, 2, 0, 0, 0, 1}, rng);
    for (const MedialSample& s : sampleEdge(curvedSlot(50, 16, 72 * kPi / 180), c, 0, 1e-3)) {
        CHECK_NEAR(s.radius, 8.0, e);
        CHECK_NEAR(away(s.centre, {0, 0}), 50.0, e);
    }
    known("major arc", makeRegion(Path().moveTo({-2, 0}).bulgeTo({2, 0}, 4.0).close()), Wanted{2, 0, -1, 0, 0, -1}, rng);
    // rounded rectangular channel, 4 wide: one closed curve at clearance 2
    known("channel", makeRegion(Paths{roundedRect({0, 0}, 30, 20, 8), hole(roundedRect({0, 0}, 26, 16, 4))}),
          Wanted{0, 0, -1, 0, 0, -1}, rng);
    // seven upright and five level grooves, 4 wide, around 24 lands
    Paths grid;
    for (int i = 0; i < 7; ++i)
        grid.push_back(rect(20.0 * i - 2, -2, 20.0 * i + 2, 82));
    for (int i = 0; i < 5; ++i)
        grid.push_back(rect(-2, 20.0 * i - 2, 122, 20.0 * i + 2));
    c = known("groove grid", makeRegion(grid), Wanted{-1, 0, -1, -1, 0, -1}, rng);
    CHECK(c.cycles == 24);
    hasNode(c, {20, 20}, 2 * std::sqrt(2.0), 4, e);
    // a channel that winds through five ribs: one edge after another, and no way through a rib
    Paths winding;
    for (int i = 0; i < 6; ++i)
        winding.push_back(rect(12.0 * i, 0, 12.0 * i + 8, 60));
    for (int i = 0; i < 5; ++i)
        winding.push_back(i % 2 == 0 ? rect(12.0 * i, 52, 12.0 * i + 20, 60) : rect(12.0 * i, 0, 12.0 * i + 20, 8));
    c = known("winding channel", makeRegion(winding), Wanted{-1, 0, -1, -1, 0, -1}, rng);
    CHECK(c.cycles == 0);
    CHECK(clearanceParts(makeRegion(winding), c, 3.9).parts.size() == 1);
    // four stations: rooms with relieved corners, apart from each other
    Paths stations;
    for (int i = 0; i < 4; ++i) {
        const double x = 50.0 * (i % 2), y = 40.0 * (i / 2);
        stations.push_back(rect(x, y, x + 30, y + 20));
        for (const Point q : {Point{x, y}, Point{x + 30, y}, Point{x + 30, y + 20}, Point{x, y + 20}})
            stations.push_back(circle(q, 2));
    }
    const Region relieved = makeRegion(stations);
    known("four stations", relieved, Wanted{-1, -1, -1, -1, 0, -1}, rng);
    for (const MedialComponent& one : medialAxis(relieved).components) {
        CHECK(one.nodes.size() == medialAxis(relieved).components[0].nodes.size());
        long reliefs = 0;                                     // a branch into each corner
        for (const ClearanceEvent& x : clearanceEvents(relieved, one))
            reliefs += x.kind == ClearanceEventKind::Maximum && x.radius < 2.5 ? 1 : 0;
        CHECK_MSG(reliefs == 4, std::to_string(reliefs));
    }
    // a nest with two slots, turned both ways: the same graph
    const Paths nest{rect(0, 0, 40, 24), rect(-9, 9, 1, 15), rect(39, 9, 49, 15), circle({-9, 12}, 3), circle({49, 12}, 3)};
    const MedialResult level = medialAxis(makeRegion(nest));
    for (const double turn : {27.0, -27.0}) {
        const MedialResult m = medialAxis(transformed(makeRegion(nest), Transform::rotate(turn * kPi / 180)));
        if (!CHECK(m.status == Status::Ok && m.components.size() == 1 && level.components.size() == 1))
            continue;
        CHECK(m.components[0].nodes.size() == level.components[0].nodes.size());
        for (std::size_t i = 0; i < m.components[0].edges.size() && i < level.components[0].edges.size(); ++i) {
            const MedialEdge &x = m.components[0].edges[i], &y = level.components[0].edges[i];
            CHECK(x.a.contour == y.a.contour && x.b.contour == y.b.contour && x.a.vertex == y.a.vertex);
        }
    }
    // a hole that only the search for counterparts finds: both walls see each other at their ends
    for (const double radius : {1.0, 0.05, 1e-3})
        known("hole between walls", makeRegion(Paths{rect(0, 0, 100, 20), hole(circle({50.3, 11}, radius))}),
              Wanted{4, 0, -1, -1, 0, -1}, rng);
    known("hole off the middle", makeRegion(Paths{rect(0, 0, 100, 20), hole(circle({23.7, 11}, 1e-3))}),
          Wanted{4, 0, -1, -1, 0, -1}, rng);
    Paths many{rect(0, 0, 100, 20)};
    for (int i = 0; i < 30; ++i)
        many.push_back(hole(circle({5.0 + 3.1 * i, 4.0 + (7 * i) % 13}, 0.2 + 0.02 * i)));
    c = known("holes", makeRegion(many), Wanted{4, 0, -1, -1, 0, -1}, rng);
    CHECK(c.cycles == 30);
    setContext("empty");
    const MedialResult none = medialAxis(Region());
    CHECK(none.status == Status::Ok && none.components.empty());
}

bool sameBits(const MedialResult& a, const MedialResult& b, int shift)
{
    if (a.status != b.status || a.components.size() != b.components.size())
        return false;
    for (std::size_t i = 0; i < a.components.size(); ++i) {
        const MedialComponent &x = a.components[i], &y = b.components[i];
        if (x.nodes.size() != y.nodes.size() || x.edges.size() != y.edges.size())
            return false;
        for (std::size_t k = 0; k < x.nodes.size(); ++k)
            if (std::ldexp(x.nodes[k].centre.x, shift) != y.nodes[k].centre.x ||
                std::ldexp(x.nodes[k].centre.y, shift) != y.nodes[k].centre.y ||
                std::ldexp(x.nodes[k].radius, shift) != y.nodes[k].radius || x.nodes[k].edges != y.nodes[k].edges)
                return false;
        for (std::size_t k = 0; k < x.edges.size(); ++k)
            if (x.edges[k].a0 != y.edges[k].a0 || x.edges[k].b1 != y.edges[k].b1 || x.edges[k].to != y.edges[k].to)
                return false;
    }
    return true;
}

// The nodes other than site changes are the same ones. A node with another within `apart` is left out.
void samePlaces(const MedialResult& a, const MedialResult& b, const Transform& t, double slack, double apart)
{
    const auto list = [&](const MedialResult& m, bool move) {
        std::vector<MedialNode> out;
        for (const MedialComponent& c : m.components)
            for (MedialNode n : c.nodes)
                if (n.kind != MedialNodeKind::SiteChange) {
                    if (move)
                        n.centre = transformed(Path().moveTo(n.centre).lineTo({0, 0}), t).v[0].p;
                    out.push_back(n);
                }
        return out;
    };
    const std::vector<MedialNode> x = list(a, true), y = list(b, false);
    const auto compare = [&](const std::vector<MedialNode>& p, const std::vector<MedialNode>& q) {
        for (const MedialNode& n : p) {
            int close = 0;
            for (const MedialNode& o : p)
                close += away(n.centre, o.centre) <= apart ? 1 : 0;
            if (close > 1)
                continue;
            const MedialNode* best = nullptr;
            for (const MedialNode& o : q)
                if (best == nullptr || away(n.centre, o.centre) < away(n.centre, best->centre))
                    best = &o;
            if (!CHECK(best != nullptr))
                return;
            GUARANTEE("MA8.place", away(n.centre, best->centre) / slack, 1.0);
            GUARANTEE("MA8.radius", std::fabs(n.radius - best->radius) / slack, 1.0);
            CHECK_MSG(n.edges.size() == best->edges.size(), std::to_string(n.edges.size()));
        }
    };
    compare(x, y);
    compare(y, x);
}

Path splitWalls(const Path& p, int n)
{
    Path q;
    q.closed = true;
    for (std::size_t i = 0; i < p.segmentCount(); ++i) {
        const double b = p.v[i].bulge;
        for (int k = 0; k < n; ++k) {
            Vertex v;
            v.p = k == 0 ? p.v[i].p : refPointOn(p, i, static_cast<double>(k) / n);
            v.bulge = b == 0.0 ? 0.0 : std::tan(std::atan(b) / n);
            q.v.push_back(v);
        }
    }
    return q;
}

void invariants(const Region& r, const MedialResult& m, Rng& rng)
{
    CHECK(sameBits(m, medialAxis(r), 0));
    for (const int e : {-30, 17})
        CHECK(sameBits(m, medialAxis(transformed(r, Transform::scale(std::ldexp(1.0, e)))), e));
    const double size = sizeOf(r), slack = 2e-5 * size, apart = 1e-3 * size;
    const Transform moves[] = {Transform::rotate(0.7, {3, 1}), Transform::mirrorX(),
                               Transform::translate(3000.0 * size, -700.0 * size)};
    for (const Transform& t : moves) {
        const Region s = transformed(r, t);
        samePlaces(m, study(s, rng, 0), t, slack, apart);
    }
    Paths other;
    for (const Contour& c : r.contours())
        other.insert(other.begin(), rotatedStart(splitWalls(c.path, 5), 2));
    samePlaces(m, study(makeRegion(other), rng, 0), Transform(), slack, apart);
}

void tInvariants(std::uint64_t seed)
{
    Rng rng(seed);
    const Region shapes[] = {chambers(), makeRegion(Paths{circle({0, 0}, 20), hole(circle({8, 0}, 5))}),
                             curvedSlot(50, 16, 1.2), makeRegion(circle({1, 2}, 7)),
                             makeRegion(roundedRect({5, 5}, 40, 12, 6))};
    int i = 0;
    for (const Region& r : shapes) {
        setContext("invariants " + std::to_string(i++));
        invariants(r, study(r, rng, 0), rng);
    }
}

void tRandom(std::uint64_t seed, long count)
{
    Rng base(seed);
    for (long i = 0; i < count; ++i) {
        Rng rng = base.fork(static_cast<std::uint64_t>(i));
        setContext("random seed " + std::to_string(seed) + " case " + std::to_string(i));
        const double arcs = i % 3 == 0 ? 0.0 : 0.6;
        const Region r = makeRegion(randomLoopWithHoles(rng, rng.range(3, 40), {rng.uniform(-50, 50), 7}, 5, 40, arcs, 4));
        const MedialResult m = study(r, rng, 24);
        if (i % 10 == 0)
            invariants(r, m, rng);
    }
}

void tCorners()
{
    setContext("corners");
    const auto of = [](const Region& r) { return cornerBranches(r, medialAxis(r).components.at(0)); };
    const auto closedPath = [](const std::vector<Point>& points) {
        Path p;
        p.closed = true;
        for (const Point q : points) {
            Vertex v;
            v.p = q;
            p.v.push_back(v);
        }
        return p;
    };
    const std::vector<MedialCorner> box = of(makeRegion(rect(0, 0, 40, 10)));
    CHECK(box.size() == 4);
    for (const MedialCorner& k : box) {
        CHECK_NEAR(k.bend, 0.5 * kPi, 1e-12);
        CHECK_NEAR(k.uncovered, 5.0 * (std::sqrt(2.0) - 1.0), 1e-7);
    }
    // A wall with a bend of one degree: a tiny uncovered distance beside the four real corners.
    const double b = kPi / 180.0;
    const Region bent = makeRegion(closedPath({{0, 0}, {30, -30 * std::tan(0.5 * b)}, {60, 0}, {60, 10}, {0, 10}}));
    const MedialComponent c = medialAxis(bent).components.at(0);
    const std::vector<MedialCorner> k = cornerBranches(bent, c);
    CHECK(k.size() == 5);
    long small = 0;
    for (const MedialCorner& x : k)
        if (x.bend < 0.1) {
            ++small;
            CHECK(x.at.seg >= 0);
            CHECK_NEAR(x.bend, b, 1e-9);
            const double r = c.nodes[static_cast<std::size_t>(x.end)].radius;
            CHECK_NEAR(x.uncovered, r * (1.0 / std::cos(0.5 * b) - 1.0), 1e-6);
            CHECK(x.uncovered > 1e-4 && x.uncovered < 3e-4);
        }
    CHECK(small == 1);
    const std::vector<bool> keep = edgesWithout(c, k, 1e-3);
    CHECK(std::count(keep.begin(), keep.end(), false) == 1);
    // One line between two corners: nothing would be left.
    Path lens = closedPath({{0, 0}, {10, 0}});
    lens.v[0].bulge = lens.v[1].bulge = 0.3;
    const std::vector<MedialCorner> two = of(makeRegion(lens));
    CHECK(two.size() == 2);
    for (const MedialCorner& x : two)
        CHECK(std::isinf(x.uncovered));
    CHECK(cornerBranches(makeRegion(circle({0, 0}, 5)), medialAxis(makeRegion(circle({0, 0}, 5))).components.at(0)).empty());
}

void tEvents()
{
    setContext("events");
    const auto of = [](const Region& r) { return clearanceEvents(r, medialAxis(r).components.at(0)); };
    const auto is = [](const ClearanceEvent& e, ClearanceEventKind kind, double radius, double eps) {
        CHECK(e.kind == kind);
        CHECK_NEAR(e.radius, radius, eps);
    };
    const auto Max = ClearanceEventKind::Maximum, Neck = ClearanceEventKind::Neck, Loop = ClearanceEventKind::Loop;
    const double e = 1e-8;
    const Region two = chambers();
    std::vector<ClearanceEvent> x = of(two);
    if (CHECK_MSG(x.size() == 3, std::to_string(x.size()))) {
        is(x[0], Max, 20, e);
        is(x[1], Max, 20, e);
        is(x[2], Neck, 4, e);
        CHECK(std::min(x[2].maximum, x[2].other) == 0 && std::max(x[2].maximum, x[2].other) == 1);
        CHECK(std::fabs(x[2].centre.y - 20) < e && x[2].centre.x > 39.9 && x[2].centre.x < 70.1);
    }
    for (const double turn : {0.3, 1.1, 2.0}) {            // constant clearance, but for the rounding
        CHECK(of(transformed(two, Transform::rotate(turn, {3, 1}))).size() == 3);
        CHECK(of(transformed(makeRegion(genSlot({0, 0}, 60, 10)), Transform::rotate(turn))).size() == 1);
        CHECK(of(transformed(makeRegion(rect(0, 0, 100, 20)), Transform::rotate(turn, {-40, 7}))).size() == 1);
        CHECK(of(makeRegion(splitWalls(transformed(rect(0, 0, 100, 20), Transform::rotate(turn, {-40, 7})), 23))).size() == 1);
        CHECK(of(makeRegion(splitWalls(transformed(genSlot({0, 0}, 60, 10), Transform::rotate(turn)), 7))).size() == 1);
    }
    const MedialComponent c = medialAxis(two).components.at(0);
    CHECK(clearanceParts(two, c, 3.999).parts.size() == 1 && !clearanceParts(two, c, 3.999).ambiguous);
    CHECK(clearanceParts(two, c, 4.001).parts.size() == 2 && !clearanceParts(two, c, 4.001).ambiguous);
    CHECK(clearanceParts(two, c, 4.0).ambiguous && clearanceParts(two, c, 20.0).ambiguous);
    CHECK(clearanceParts(two, c, 20.1).parts.empty() && !clearanceParts(two, c, 20.1).ambiguous);
    CHECK(clearanceParts(two, c, std::nan("")).ambiguous);
    x = of(makeRegion(Paths{circle({-30, 0}, 33), circle({30, 0}, 33)}));
    if (CHECK(x.size() == 3)) {
        is(x[0], Max, 33, e);
        is(x[1], Max, 33, e);
        is(x[2], Neck, std::sqrt(189.0), e);
    }
    x = of(makeRegion(Paths{circle({0, 0}, 20), hole(circle({0, 0}, 10))}));
    if (CHECK(x.size() == 2)) {
        is(x[0], Max, 5, e);
        is(x[1], Loop, 5, e);
    }
    x = of(makeRegion(Paths{circle({0, 0}, 20), hole(circle({8, 0}, 5))}));
    if (CHECK(x.size() == 2)) {
        is(x[0], Max, 11.5, e);
        is(x[1], Loop, 3.5, e);
        CHECK(x[1].maximum == 0);
    }
    // four corners, joined by three of the four walls' middles, and the fourth closes the curve
    x = of(makeRegion(Paths{rect(0, 0, 40, 40), hole(rect(10, 10, 30, 30))}));
    CHECK(x.size() == 8);
    x = of(makeRegion(circle({0, 0}, 25)));
    if (CHECK(x.size() == 1))
        is(x[0], Max, 25, e);
}

void tOutcomes()
{
    setContext("outcomes");
    const auto expect = [](const MedialResult& m, Status s, MedialReason why) {
        CHECK_MSG(m.status == s && m.reason == why, reasonText(m.reason));
        for (const MedialComponent& c : m.components)
            CHECK(c.status != Status::Fallback || (c.nodes.empty() && c.edges.empty() && c.cycles == 0));
    };
    Path bad = rect(0, 0, 1, 1);
    bad.v[1].p.x = std::nan("");
    expect(medialAxis(makeRegion(bad)), Status::InvalidInput, MedialReason::Upstream);
    // An arc of a radius of 2^12 times the region, beside a square: one component without a graph, the other with it.
    Path flat;
    flat.moveTo({100, 0}).lineTo({110, 0}).lineTo({110, 10}).bulgeTo({100, 10}, 3e-5).close();
    const Region two = makeRegion(Paths{rect(0, 0, 20, 20), flat});
    const MedialResult m = medialAxis(two);
    expect(m, Status::Fallback, MedialReason::Unsupported);
    if (CHECK(m.components.size() == 2)) {
        CHECK(m.components[0].status == Status::Ok && m.components[0].nodes.size() == 5);
        CHECK(m.components[1].status == Status::Fallback);
        CHECK(sampleEdge(two, m.components[1], 0, 1e-3).empty());
        CHECK(sampleEdge(two, m.components[0], 4, 1e-3).empty());
        CHECK(sampleEdge(two, m.components[0], -1, 1e-3).empty());
        CHECK(sampleEdge(two, m.components[0], 0, 0.0).empty());
    }
    // A hole that touches the wall: no graph, or one that passes every check; never a wrong one.
    for (const Region& r : {makeRegion(Paths{rect(0, 0, 20, 20), hole(polyline({{5, 5}, {10, 0}, {15, 5}}, true))}),
                            makeRegion(Paths{circle({0, 0}, 10), hole(circle({5, 0}, 5))})}) {
        const MedialResult t = medialAxis(r);
        std::printf("TOUCHING contours %zu status %d, %s\n", r.size(), static_cast<int>(t.status), reasonText(t.reason));
        if (t.status == Status::Ok)
            for (const MedialComponent& c : t.components)
                examine(r, c, 1e-3);
    }
}

void tLetters(std::uint64_t seed)
{
    Rng rng(seed);
    const std::string dir = std::string(sourceDir()) + "/tests/data/letters/dejavu_";
    Paths line;
    double x = 0.0;
    int letters = 0;
    for (const char* code : {"036", "037", "038", "046", "056", "064", "066", "082", "083", "097", "103", "105", "109",
                             "111", "115", "123", "125"}) {
        setContext(std::string("letter ") + code);
        CclCase c;
        std::string error;
        if (!CHECK_MSG(readCclFile(dir + code + ".ccl", c, &error), error))
            continue;
        ++letters;
        double radius = 0.0;
        for (const auto& e : c.expect)
            if (e.first == "radius")
                CHECK(cclParseNumber(e.second, radius));
        const Region r = makeRegion(c.operand(0));
        double widest = 0.0;
        for (const MedialComponent& m : study(r, rng, 60).components) {
            for (const MedialNode& n : m.nodes)
                widest = std::max(widest, n.radius);
            for (const MedialEdge& e : m.edges)
                for (const MedialExtremum& q : e.extrema)
                    widest = std::max(widest, q.at.radius);
        }
        CHECK_NEAR(widest, radius, 1.1e-6);
        const Box b = r.bounds();
        for (const Path& p : r.paths())
            line.push_back(translated(p, x - b.xmin, 0.0));
        x += b.xmax - b.xmin + 1.0;
    }
    CHECK(letters == 17);
    setContext("line of letters");
    study(makeRegion(line), rng, 0);
}

} // namespace

// Rounded corners whose numbers were then rounded to a few decimals, as in a drawing file: the joins bend by a tiny angle.
void tDrawings(std::uint64_t seed, long count)
{
    Rng base(seed + 1);
    for (long i = 0; i < count; ++i) {
        Rng rng = base.fork(static_cast<std::uint64_t>(i));
        const int    decimals = 2 + static_cast<int>(i % 10);
        const double unit = std::pow(10.0, decimals), radius = rng.uniform(0.3, 2.5);
        setContext("drawing seed " + std::to_string(seed) + " case " + std::to_string(i));
        const Region raw = makeRegion(randomLoopWithHoles(rng, rng.range(3, 20), {rng.uniform(-50, 50), 7}, 10, 40, i % 2 ? 0.0 : 0.5, 3));
        Paths drawn;
        const Region rounded = offset(offset(offset(raw, radius), -2.0 * radius), radius);
        for (const Contour& c : rounded.contours()) {
            Path q = c.path;
            for (Vertex& v : q.v) {
                v.p = {std::round(v.p.x * unit) / unit, std::round(v.p.y * unit) / unit};
                v.bulge = std::round(v.bulge * unit) / unit;
            }
            drawn.push_back(q);
        }
        const Region r = makeRegion(drawn, FillRule::EvenOdd);
        if (r.status() == Status::Ok && !r.empty())
            study(r, rng, 12);
    }
}

// Smooth curves, flattened and fitted with lines and arcs, as the outlines of letters are: nearly tangent joins from the fit.
void tFitted(std::uint64_t seed, long count)
{
    const double fits[] = {0.05, 0.02, 0.005, 0.002, 0.0005};
    Rng  base(seed + 2);
    long joins = 0, bends = 0;
    for (long i = 0; i < count; ++i) {
        Rng rng = base.fork(static_cast<std::uint64_t>(i));
        setContext("fitted seed " + std::to_string(seed) + " case " + std::to_string(i));
        const double fit = fits[i % 5];
        const auto   blob = [&](Point o, double radius, double wave) {
            double size[4], turn[4];
            for (int k = 0; k < 4; ++k) {
                size[k] = rng.uniform(0.0, wave / (k + 1));
                turn[k] = rng.uniform(0.0, 2.0 * kPi);
            }
            std::vector<Point> line;
            const int n = static_cast<int>(std::ceil(2.0 * kPi * std::sqrt(radius / fit))) + 64;
            for (int j = 0; j < n; ++j) {
                const double w = 2.0 * kPi * j / n;
                double       r = 1.0;
                for (int k = 0; k < 4; ++k)
                    r += size[k] * std::cos((k + 2) * w + turn[k]);
                line.push_back({o.x + radius * r * std::cos(w), o.y + radius * r * std::sin(w)});
            }
            return fitArcs(line, true, fit);
        };
        const double radius = rng.uniform(3.0, 30.0);
        Paths drawn{blob({rng.uniform(-50, 50), 7}, radius, 0.25)};
        const Box    b = makeRegion(drawn).bounds();
        const Point  mid{0.5 * (b.xmin + b.xmax), 0.5 * (b.ymin + b.ymax)};
        const int    holes = static_cast<int>(i % 3);
        for (int h = 0; h < holes; ++h)
            drawn.push_back(reversed(blob({mid.x + (h == 0 ? -0.22 : 0.22) * radius, mid.y}, 0.1 * radius, 0.2)));
        const Region r = makeRegion(drawn);
        if (!CHECK(r.status() == Status::Ok && !r.empty()))
            continue;
        for (const Contour& c : r.contours())
            for (std::size_t k = 0; k < c.path.segmentCount(); ++k) {
                const std::size_t n = c.path.v.size();
                const Point p = c.path.v[k].p, q = c.path.v[(k + 1) % n].p, e = c.path.v[(k + 2) % n].p;
                const double out = std::atan2(q.y - p.y, q.x - p.x) + 2.0 * std::atan(c.path.v[k].bulge);
                const double in = std::atan2(e.y - q.y, e.x - q.x) - 2.0 * std::atan(c.path.v[(k + 1) % n].bulge);
                const double turn = std::remainder(in - out, 2.0 * kPi);
                ++joins;
                bends += turn > 1e-9 && turn < 0.17 ? 1 : 0;
            }
        study(r, rng, 12);
    }
    std::printf("FITTED joins %ld, with a small convex bend %ld\n", joins, bends);
    CHECK(bends * 4 > joins);
}

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 20261219, 60);
    tKnown(args.seed);
    tInvariants(args.seed);
    tCorners();
    tEvents();
    tOutcomes();
    tLetters(args.seed);
    tRandom(args.seed, args.count);
    tDrawings(args.seed, (args.count + 1) / 2);
    tFitted(args.seed, (args.count + 3) / 4);
    setContext("");
    std::printf("AXES regions %ld components %ld nodes %ld edges %ld extrema %ld samples %ld walks %ld undecided %ld, largest spread of "
                "the ends at a node %.2g of the size\n",
                g.regions, g.components, g.nodes, g.edges, g.extrema, g.samples, g.walks, g.illWalks, g.spread);
    std::printf("EVENTS maxima %ld, compared with offsets %ld, offset fallbacks %ld\n", g.maxima, g.offsets, g.offsetFallbacks);
    CHECK(g.rangeEnds > 100);
    CHECK(g.illWalks * 5 < g.walks && g.offsetFallbacks * 20 < g.offsets);
    return finish();
}
