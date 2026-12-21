// CamClip v1. SPDX-License-Identifier: MIT
//
// What falls apart where when a tool grows: the events of the clearance along a medial axis, and the parts of the axis with
// at least a given clearance (docs/medial-axis.md section 5).
//
// The edges are cut at their extrema, so along each piece the clearance only grows or only shrinks, and all that happens
// to the set of points with a clearance of at least r happens at the ends of the pieces. The ends are added from the
// largest clearance down: one without a higher neighbour starts a part, one that meets two parts joins them, one that
// meets a part twice closes a curve around a hole. Of two parts that join, the one with the smaller largest clearance ends.
// Parts that end within the uncertainty of where they began are rounding on a place of constant clearance.
#include "camclip/experimental/medial.h"

#include <algorithm>
#include <cmath>
#include <utility>

#include "medial/axis_impl.h"

namespace camclip {
namespace experimental {

namespace {

std::size_t idx(int i) { return static_cast<std::size_t>(i); }

struct Place {
    Point  centre;
    double radius = 0.0;
    int    node = -1, edge = -1, extremum = -1;
};

struct Piece {
    int    from = 0, to = 0;           // places
    int    edge = 0;
    double a0 = 0.0, a1 = 0.0;
};

struct Pieces {
    std::vector<Place> places;         // the nodes, then the extrema
    std::vector<Piece> pieces;

    explicit Pieces(const MedialComponent& c)
    {
        for (std::size_t i = 0; i < c.nodes.size(); ++i) {
            Place p;
            p.centre = c.nodes[i].centre;
            p.radius = c.nodes[i].radius;
            p.node = static_cast<int>(i);
            places.push_back(p);
        }
        for (std::size_t e = 0; e < c.edges.size(); ++e) {
            const MedialEdge& g = c.edges[e];
            int    last = g.from;
            double a = g.a0;
            for (std::size_t x = 0; x < g.extrema.size(); ++x) {
                Place p;
                p.centre = g.extrema[x].at.centre;
                p.radius = g.extrema[x].at.radius;
                p.edge = static_cast<int>(e);
                p.extremum = static_cast<int>(x);
                pieces.push_back({last, static_cast<int>(places.size()), static_cast<int>(e), a, g.extrema[x].a});
                last = static_cast<int>(places.size());
                a = g.extrema[x].a;
                places.push_back(p);
            }
            pieces.push_back({last, g.to, static_cast<int>(e), a, g.a1});
        }
    }
};

struct Parts {
    std::vector<int> root;

    explicit Parts(std::size_t n)
    {
        for (std::size_t i = 0; i < n; ++i)
            root.push_back(static_cast<int>(i));
    }
    int find(int v)
    {
        while (root[idx(v)] != v)
            v = root[idx(v)] = root[idx(root[idx(v)])];
        return v;
    }
};

double uncertaintyOf(const Region& region, const MedialComponent& c)
{
    return 16.0 * tolerance(region[idx(c.outer)].bounds);
}

bool usable(const Region& region, const MedialComponent& c)
{
    return c.status != Status::Fallback && c.outer >= 0 && idx(c.outer) < region.size() && !c.nodes.empty();
}

} // namespace

std::vector<ClearanceEvent> clearanceEvents(const Region& region, const MedialComponent& component)
{
    std::vector<ClearanceEvent> out;
    if (!usable(region, component))
        return out;
    const double unsure = uncertaintyOf(region, component);
    const Pieces g(component);
    const int    count = static_cast<int>(g.places.size());
    std::vector<int> order;
    for (int i = 0; i < count; ++i)
        order.push_back(i);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        const double ra = g.places[idx(a)].radius, rb = g.places[idx(b)].radius;
        return ra != rb ? ra > rb : a < b;
    });
    std::vector<int> rank(idx(count));
    for (int i = 0; i < count; ++i)
        rank[idx(order[idx(i)])] = i;
    std::vector<std::vector<int>> higher(idx(count));          // per place: the neighbours that come before it
    for (const Piece& p : g.pieces) {
        const bool up = rank[idx(p.from)] <= rank[idx(p.to)];  // a piece from a place to itself closes a curve there
        higher[idx(up ? p.to : p.from)].push_back(up ? p.from : p.to);
    }
    struct Join {
        ClearanceEventKind kind;
        int                place, older, younger;
    };
    std::vector<Join> joins;
    std::vector<char> lasts(idx(count), 0);                    // the starts of parts that last
    Parts             parts(idx(count));                       // the root of a part is its place of largest clearance
    for (const int v : order)
        for (const int u : higher[idx(v)]) {
            int a = parts.find(u), b = parts.find(v);
            if (a == b) {
                joins.push_back({ClearanceEventKind::Loop, v, a, a});
                continue;
            }
            if (rank[idx(a)] > rank[idx(b)])
                std::swap(a, b);
            parts.root[idx(b)] = a;
            if (g.places[idx(b)].radius - g.places[idx(v)].radius > unsure) {
                lasts[idx(b)] = 1;
                joins.push_back({ClearanceEventKind::Neck, v, a, b});
            }
        }
    for (int i = 0; i < count; ++i)
        if (parts.find(i) == i)
            lasts[idx(i)] = 1;
    const auto event = [&](ClearanceEventKind kind, int place) {
        const Place&   p = g.places[idx(place)];
        ClearanceEvent e;
        e.kind = kind;
        e.centre = p.centre;
        e.radius = p.radius;
        e.uncertainty = unsure;
        e.node = p.node;
        e.edge = p.edge;
        e.extremum = p.extremum;
        return e;
    };
    // By descending radius; a place that starts a part comes before what happens there.
    std::vector<int> maximum(idx(count), -1);
    std::size_t      next = 0;
    std::vector<std::pair<Join, std::size_t>> placed;
    for (const int v : order) {
        if (lasts[idx(v)] != 0) {
            maximum[idx(v)] = static_cast<int>(out.size());
            out.push_back(event(ClearanceEventKind::Maximum, v));
        }
        for (; next < joins.size() && joins[next].place == v; ++next) {
            placed.push_back({joins[next], out.size()});
            out.push_back(event(joins[next].kind, v));
        }
    }
    for (const auto& j : placed) {
        // A part that started on a place of constant clearance is named by the part it belongs to there.
        ClearanceEvent& e = out[j.second];
        e.maximum = maximum[idx(j.first.older)];
        e.other = j.first.kind == ClearanceEventKind::Neck ? maximum[idx(j.first.younger)] : -1;
    }
    return out;
}

ClearanceParts clearanceParts(const Region& region, const MedialComponent& component, double radius)
{
    ClearanceParts out;
    if (!usable(region, component) || !std::isfinite(radius)) {
        out.ambiguous = true;
        return out;
    }
    for (const ClearanceEvent& e : clearanceEvents(region, component))
        out.ambiguous = out.ambiguous || std::fabs(e.radius - radius) <= e.uncertainty;
    const Pieces g(component);
    Parts        parts(g.places.size());
    const auto   in = [&](int v) { return g.places[idx(v)].radius >= radius; };
    for (const Piece& p : g.pieces)
        if (in(p.from) && in(p.to)) {
            const int a = parts.find(p.from), b = parts.find(p.to);
            if (a != b)
                parts.root[idx(std::max(a, b))] = std::min(a, b);
        }
    std::vector<int> partOf(g.places.size(), -1);
    for (int i = 0; i < static_cast<int>(g.places.size()); ++i) {
        if (!in(i))
            continue;
        const int r = parts.find(i);
        if (partOf[idx(r)] < 0) {
            partOf[idx(r)] = static_cast<int>(out.parts.size());
            out.parts.emplace_back();
            out.parts.back().loops = 1;                        // edges - places + 1
        }
        ClearancePart& part = out.parts[idx(partOf[idx(r)])];
        const Place&   p = g.places[idx(i)];
        --part.loops;
        if (p.radius > part.radius) {
            part.radius = p.radius;
            part.centre = p.centre;
        }
        if (p.node >= 0)
            part.nodes.push_back(p.node);
    }
    for (const Piece& p : g.pieces) {
        if (!in(p.from) && !in(p.to))
            continue;
        ClearancePart& part = out.parts[idx(partOf[idx(parts.find(in(p.from) ? p.from : p.to))])];
        MedialRange    x;
        x.edge = p.edge;
        x.a0 = p.a0;
        x.a1 = p.a1;
        if (in(p.from) && in(p.to)) {
            ++part.loops;
            if (!part.ranges.empty() && part.ranges.back().edge == p.edge && part.ranges.back().a1 == p.a0) {
                part.ranges.back().a1 = p.a1;
                continue;
            }
        } else {
            const double a = placeOfRadius(region, component, p.edge, p.a0, p.a1, radius, in(p.from));
            (in(p.from) ? x.a1 : x.a0) = a;
            if (in(p.from) && !part.ranges.empty() && part.ranges.back().edge == p.edge && part.ranges.back().a1 == p.a0) {
                part.ranges.back().a1 = a;
                continue;
            }
        }
        part.ranges.push_back(x);
    }
    return out;
}

} // namespace experimental
} // namespace camclip
