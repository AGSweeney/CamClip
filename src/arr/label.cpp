// CamClip v1. SPDX-License-Identifier: MIT
//
// Faces and labels (Theorems 3 and
// 4): the boundary cycles traced on the exact rotation system, the components,
// check C4, the labels by propagation from one ray sum per component (checks C2, C3), the second
// labeller by one ray sum per vertex, and the comparison of the two. No decision here reads a
// rounded coordinate: the fans are X8, the ray sums X7 and X9 on the exact primitives.

#include <algorithm>
#include <limits>
#include <cstdint>
#include <vector>

#include "arr/topology.h"
#include "geom/arcmath.h"

#include "core/threadstate.h"

namespace camclip {
namespace detail {

void Topology::clear()
{
    fanPos.clear();
    next.clear();
    cycleOf.clear();
    cycleDart.clear();
    cycleComp.clear();
    vertexComp.clear();
    edgeComp.clear();
    compVertex.clear();
    compCount.clear();
    label.clear();
    labelled.clear();
    queue.clear();
    edgeBox.clear();
    jointX.clear();
    partNonEmpty.clear();
    tree.clear();
    column.clear();
    uf.clear();
    stats = TopologyStats();
}

std::size_t Topology::bytes() const
{
    auto b = [](const auto& v) { return v.capacity() * sizeof(v[0]); };
    return b(fanPos) + b(next) + b(cycleOf) + b(cycleDart) + b(cycleComp) + b(vertexComp) + b(edgeComp) + b(compVertex) +
           b(compCount) + b(label) + b(labelled) + b(queue) + b(edgeBox) + b(jointX) + b(partNonEmpty) + b(column) + b(uf) + tree.size() * 2 * sizeof(Box);
}

void Topology::release()
{
    *this = Topology();
}

Topology& threadTopology()
{
    return perThread<Topology>();
}

namespace {

std::int32_t findRoot(std::vector<std::int32_t>& uf, std::int32_t a)
{
    while (uf[static_cast<std::size_t>(a)] != a) {
        uf[static_cast<std::size_t>(a)] = uf[static_cast<std::size_t>(uf[static_cast<std::size_t>(a)])];
        a = uf[static_cast<std::size_t>(a)];
    }
    return a;
}

bool live(const Edge& e) { return (e.flags & EdgeRemoved) == 0; }

} // namespace

void edgeInfo(const Workspace& ws, Topology& t, std::int32_t e)
{
    const std::size_t i = static_cast<std::size_t>(e);
    if (t.partNonEmpty[i] != 0)
        return;
    const Arrangement& arr = ws.arr;
    const XPoint b = edgeJoint(ws, e, 0), a = edgeJoint(ws, e, 1);
    const double bx = xRound(b, 0, arr.eps), ax = xRound(a, 0, arr.eps);
    t.jointX[2 * i] = bx;
    t.jointX[2 * i + 1] = ax;
    // The part is empty when b = a (X7 on the piece). Different roundings of a coordinate mean
    // different points; equal ones are decided exactly.
    bool differ = bx != ax;
    if (!differ)
        differ = xRound(b, 1, arr.eps) != xRound(a, 1, arr.eps);
    if (!differ)
        differ = xComparePosition(ws.xpiece[static_cast<std::size_t>(arr.edge[i].piece)].x, b, a) != 0;
    t.partNonEmpty[i] = differ ? 2 : 1;
}

int topoPrims(const Workspace& ws, Topology& t, std::int32_t e, XPrim out[3])
{
    edgeInfo(ws, t, e);
    // edgePrims, with the emptiness of the curve part (X7: b = a) decided once in buildFaces.
    const Edge& E = ws.arr.edge[static_cast<std::size_t>(e)];
    const XPieceRec& P = ws.xpiece[static_cast<std::size_t>(E.piece)];
    const XPoint b = edgeJoint(ws, e, 0), a = edgeJoint(ws, e, 1);
    int n = 0;
    out[n++] = XPrim::spoke(ws.arr.vertex[static_cast<std::size_t>(E.v0)].p, b);
    if (t.partNonEmpty[static_cast<std::size_t>(e)] == 2) {
        XPiece part = P.x;
        part.s = b;
        part.e = a;
        out[n++] = XPrim::part(part);
    }
    out[n++] = XPrim::spoke(ws.arr.vertex[static_cast<std::size_t>(E.v1)].p, a);
    return n;
}

namespace {

// The ray sums of one point y in one pass over the column of the edge boxes at y.x:
//   own[c]:   the edges of component comp (all of them if comp < 0), below y, without the spokes
//             at vertex skipVertex;
//   below[c], above[c]: the edges of the other components, below and above y (only when
//             comp >= 0).
// Returns false if a counted primitive passes through y.
bool rayPass(const Workspace& ws, Topology& t, Point y, std::int32_t skipVertex, std::int32_t comp, bool others,
             long long own[2], long long below[2], long long above[2])
{
    const Arrangement& arr = ws.arr;
    own[0] = own[1] = below[0] = below[1] = above[0] = above[1] = 0;
    ++t.stats.raySums;
    t.column.clear();
    if (!t.tree.empty())
        t.tree.column(y.x, [&t](std::int32_t e) { t.column.push_back(e); });
    bool ok = true;
    for (const std::int32_t e : t.column) {
        const Edge& E = arr.edge[static_cast<std::size_t>(e)];
        if (!live(E) || (E.dw[0] == 0 && E.dw[1] == 0))
            continue;
        const bool mine = comp < 0 || t.edgeComp[static_cast<std::size_t>(e)] == comp;
        if (!mine && !others)
            continue;
        const Box& bx = t.edgeBox[static_cast<std::size_t>(e)];
        const bool wantAbove = !mine;
        if (!wantAbove && bx.ymin > y.y)
            continue;                    // the whole drawing is above y
        XPrim pr[3];
        const int n = topoPrims(ws, t, e, pr);
        for (int i = 0; i < n; ++i) {
            if (mine && ((i == 0 && E.v0 == skipVertex) || (i == n - 1 && E.v1 == skipVertex)))
                continue;                // a spoke at the vertex itself
            // The stored ends of the primitive: spoke 0 (v0, b), the part (b, a), the last spoke
            // (v1, a); their x rounded (the vertices are doubles).
            const double hb = t.jointX[2 * static_cast<std::size_t>(e)], ha = t.jointX[2 * static_cast<std::size_t>(e) + 1];
            const double vx0 = arr.vertex[static_cast<std::size_t>(E.v0)].p.x, vx1 = arr.vertex[static_cast<std::size_t>(E.v1)].p.x;
            double h0, h1;
            if (i == 0) {
                h0 = vx0;
                h1 = hb;
            } else if (i == n - 1) {
                h0 = vx1;
                h1 = ha;
            } else {
                h0 = hb;
                h1 = ha;
            }
            int side = 0;
            const int dir = primRayCrossHint(pr[i], i == n - 1, y, h0, h1, &side);
            if (dir == 0)
                continue;
            ++t.stats.rayPrimitives;
            if (side == 2) {
                ++t.stats.rayOn;
                ok = false;
                continue;
            }
            for (int c = 0; c < 2; ++c) {
                const long long w = static_cast<long long>(dir) * E.dw[c];
                if (mine) {
                    if (side > 0)
                        own[c] += w;
                } else if (side > 0) {
                    below[c] += w;
                } else {
                    above[c] += w;
                }
            }
        }
    }
    return ok;
}

// Propagation from the cycles already labelled, breadth first over the edges: crossing edge e
// from its right side (dart 2e + 1) to its left side (dart 2e) adds dw(e).
void propagate(const Workspace& ws, Topology& t)
{
    std::size_t head = 0;
    while (head < t.queue.size()) {
        const std::int32_t c = t.queue[head++];
        const std::int32_t start = t.cycleDart[static_cast<std::size_t>(c)];
        std::int32_t d = start;
        do {
            const std::int32_t other = t.cycleOf[static_cast<std::size_t>(d ^ 1)];
            if (!t.labelled[static_cast<std::size_t>(other)]) {
                const Edge& E = ws.arr.edge[static_cast<std::size_t>(d / 2)];
                const int sgnDw = (d & 1) == 0 ? -1 : 1;   // from the left side to the right: - dw
                for (int ch = 0; ch < 2; ++ch)
                    t.label[2 * static_cast<std::size_t>(other) + static_cast<std::size_t>(ch)] =
                        t.label[2 * static_cast<std::size_t>(c) + static_cast<std::size_t>(ch)] + sgnDw * E.dw[ch];
                t.labelled[static_cast<std::size_t>(other)] = 1;
                t.queue.push_back(other);
            }
            d = t.next[static_cast<std::size_t>(d)];
        } while (d != start);
    }
}

// C2 over every live edge: label(left) = label(right) + dw.
int checkEdges(const Workspace& ws, const Topology& t)
{
    int bad = 0;
    for (std::size_t e = 0; e < ws.arr.edge.size(); ++e) {
        const Edge& E = ws.arr.edge[e];
        if (!live(E))
            continue;
        const std::size_t l = static_cast<std::size_t>(t.cycleOf[2 * e]), r = static_cast<std::size_t>(t.cycleOf[2 * e + 1]);
        for (int ch = 0; ch < 2; ++ch)
            if (t.label[2 * l + static_cast<std::size_t>(ch)] != t.label[2 * r + static_cast<std::size_t>(ch)] + E.dw[ch]) {
                ++bad;
                break;
            }
    }
    return bad;
}

} // namespace

bool buildFaces(Workspace& ws, Topology& t)
{
    t.clear();
    computeRotation(ws);
    const Arrangement& arr = ws.arr;
    const std::size_t ne = arr.edge.size(), nv = arr.vertex.size();
    t.fanPos.assign(2 * ne, -1);
    for (std::size_t i = 0; i < arr.fan.size(); ++i)
        t.fanPos[static_cast<std::size_t>(arr.fan[i])] = static_cast<std::int32_t>(i);
    t.next.assign(2 * ne, -1);
    t.cycleOf.assign(2 * ne, -1);
    // Tracing: next(d) = fan[cw(pos(d ^ 1))] at the head of d.
    for (std::size_t e = 0; e < ne; ++e) {
        if (!live(arr.edge[e]))
            continue;
        for (std::size_t s = 0; s < 2; ++s) {
            const std::int32_t d0 = static_cast<std::int32_t>(2 * e + s);
            if (t.cycleOf[static_cast<std::size_t>(d0)] >= 0)
                continue;
            const std::int32_t c = static_cast<std::int32_t>(t.cycleDart.size());
            t.cycleDart.push_back(d0);
            std::int32_t d = d0;
            std::size_t steps = 0;
            do {
                t.cycleOf[static_cast<std::size_t>(d)] = c;
                const Edge& E = arr.edge[static_cast<std::size_t>(d / 2)];
                const std::int32_t head = (d & 1) == 0 ? E.v1 : E.v0;
                const std::int32_t pos = t.fanPos[static_cast<std::size_t>(d ^ 1)];
                const std::int32_t f0 = arr.fanStart[static_cast<std::size_t>(head)];
                const std::int32_t f1 = arr.fanStart[static_cast<std::size_t>(head) + 1];
                const std::int32_t cw = pos == f0 ? f1 - 1 : pos - 1;
                const std::int32_t nd = arr.fan[static_cast<std::size_t>(cw)];
                t.next[static_cast<std::size_t>(d)] = nd;
                d = nd;
            } while (d != d0 && ++steps <= 2 * ne);
        }
    }
    const std::size_t nc = t.cycleDart.size();
    t.stats.cycles = static_cast<std::int32_t>(nc);

    // Components: a union-find over the vertices along the live edges.
    t.uf.resize(nv);
    for (std::size_t v = 0; v < nv; ++v)
        t.uf[v] = static_cast<std::int32_t>(v);
    for (std::size_t e = 0; e < ne; ++e) {
        const Edge& E = arr.edge[e];
        if (!live(E))
            continue;
        const std::int32_t a = findRoot(t.uf, E.v0), b = findRoot(t.uf, E.v1);
        if (a != b)
            t.uf[static_cast<std::size_t>(std::max(a, b))] = std::min(a, b);
    }
    t.vertexComp.assign(nv, -1);
    std::vector<std::int32_t>& rootComp = t.queue;   // scratch: per root, its component
    rootComp.assign(nv, -1);
    for (std::size_t v = 0; v < nv; ++v) {
        if (arr.fanStart[v + 1] == arr.fanStart[v])
            continue;
        const std::int32_t r = findRoot(t.uf, static_cast<std::int32_t>(v));
        if (rootComp[static_cast<std::size_t>(r)] < 0) {
            rootComp[static_cast<std::size_t>(r)] = static_cast<std::int32_t>(t.compVertex.size());
            t.compVertex.push_back(static_cast<std::int32_t>(v));
            t.compCount.insert(t.compCount.end(), {0, 0, 0});
        }
        const std::int32_t k = rootComp[static_cast<std::size_t>(r)];
        t.vertexComp[v] = k;
        ++t.compCount[3 * static_cast<std::size_t>(k)];
        const Point p = arr.vertex[v].p, q = arr.vertex[static_cast<std::size_t>(t.compVertex[static_cast<std::size_t>(k)])].p;
        if (lexLess(p, q))
            t.compVertex[static_cast<std::size_t>(k)] = static_cast<std::int32_t>(v);
    }
    t.queue.clear();
    t.edgeComp.assign(ne, -1);
    for (std::size_t e = 0; e < ne; ++e) {
        const Edge& E = arr.edge[e];
        if (!live(E))
            continue;
        const std::int32_t k = t.vertexComp[static_cast<std::size_t>(E.v0)];
        t.edgeComp[e] = k;
        ++t.compCount[3 * static_cast<std::size_t>(k) + 1];
    }
    t.cycleComp.resize(nc);
    for (std::size_t c = 0; c < nc; ++c) {
        const std::int32_t k = t.edgeComp[static_cast<std::size_t>(t.cycleDart[c] / 2)];
        t.cycleComp[c] = k;
        ++t.compCount[3 * static_cast<std::size_t>(k) + 2];
    }
    t.stats.components = static_cast<std::int32_t>(t.compVertex.size());
    // C4 (Theorem 3).
    for (std::size_t k = 0; k < t.compVertex.size(); ++k)
        if (t.compCount[3 * k] - t.compCount[3 * k + 1] + t.compCount[3 * k + 2] != 2)
            ++t.stats.c4;

    // The boxes of the drawings for the ray sums: the box of the piece (it holds the piece, and
    // so both joints and the curve part) with the two end vertices (the spokes lie in the hull).
    t.edgeBox.resize(ne);
    for (std::size_t e = 0; e < ne; ++e) {
        const Edge& E = arr.edge[e];
        Box b = ws.xpiece[static_cast<std::size_t>(E.piece)].box;
        extendBox(b, arr.vertex[static_cast<std::size_t>(E.v0)].p);
        extendBox(b, arr.vertex[static_cast<std::size_t>(E.v1)].p);
        t.edgeBox[e] = b;
    }
    if (ne > 0)
        t.tree.build(t.edgeBox);
    // The rounded joints and the emptiness of the curve parts, on demand (edgeInfo).
    t.jointX.assign(2 * ne, std::numeric_limits<double>::quiet_NaN());
    t.partNonEmpty.assign(ne, 0);
    return t.stats.c4 == 0;
}

bool raySum(const Workspace& ws, Topology& t, Point y, std::int32_t skipVertex, long long winding[2])
{
    long long below[2], above[2];
    return rayPass(ws, t, y, skipVertex, -1, false, winding, below, above);
}

bool labelPropagate(Workspace& ws, Topology& t)
{
    const Arrangement& arr = ws.arr;
    const std::size_t nc = t.cycleDart.size();
    t.label.assign(2 * nc, 0);
    t.labelled.assign(nc, 0);
    t.queue.clear();
    bool ok = true;
    for (std::size_t k = 0; k < t.compVertex.size(); ++k) {
        const std::int32_t v = t.compVertex[k];
        const std::int32_t entry = downWedgeEntry(ws, v);
        const std::int32_t c0 = t.cycleOf[static_cast<std::size_t>(arr.fan[static_cast<std::size_t>(entry)])];
        long long own[2], below[2], above[2];
        if (!rayPass(ws, t, arr.vertex[static_cast<std::size_t>(v)].p, v, static_cast<std::int32_t>(k), true, own, below, above)) {
            ++t.stats.c3;
            ok = false;
        }
        // C3: v_K is off every drawing of the other components (K6); their cycle's winding number
        // there is the sum below and minus the sum above.
        if (below[0] + above[0] != 0 || below[1] + above[1] != 0) {
            ++t.stats.c3;
            ok = false;
        }
        for (int ch = 0; ch < 2; ++ch)
            t.label[2 * static_cast<std::size_t>(c0) + static_cast<std::size_t>(ch)] =
                static_cast<std::int32_t>(own[ch] + below[ch]);
        t.labelled[static_cast<std::size_t>(c0)] = 1;
        t.queue.push_back(c0);
        propagate(ws, t);
        t.queue.clear();
    }
    for (std::size_t c = 0; c < nc; ++c)
        if (!t.labelled[c]) {
            ++t.stats.c2;                   // a cycle no component reached (never)
            ok = false;
        }
    const int bad = checkEdges(ws, t);
    t.stats.c2 += bad;
    return ok && bad == 0;
}

bool labelRaySums(Workspace& ws, Topology& t)
{
    const Arrangement& arr = ws.arr;
    const std::size_t nc = t.cycleDart.size();
    t.label.assign(2 * nc, 0);
    t.labelled.assign(nc, 0);
    t.queue.clear();
    bool ok = true;
    for (std::size_t v = 0; v < arr.vertex.size(); ++v) {
        if (t.vertexComp[v] < 0)
            continue;
        const std::int32_t entry = downWedgeEntry(ws, static_cast<std::int32_t>(v));
        const std::int32_t c = t.cycleOf[static_cast<std::size_t>(arr.fan[static_cast<std::size_t>(entry)])];
        long long own[2], below[2], above[2];
        if (!rayPass(ws, t, arr.vertex[v].p, static_cast<std::int32_t>(v), -1, false, own, below, above))
            ok = false;
        if (t.labelled[static_cast<std::size_t>(c)]) {
            for (int ch = 0; ch < 2; ++ch)
                if (t.label[2 * static_cast<std::size_t>(c) + static_cast<std::size_t>(ch)] != own[ch]) {
                    ++t.stats.c2;
                    ok = false;
                    break;
                }
            continue;
        }
        for (int ch = 0; ch < 2; ++ch)
            t.label[2 * static_cast<std::size_t>(c) + static_cast<std::size_t>(ch)] = static_cast<std::int32_t>(own[ch]);
        t.labelled[static_cast<std::size_t>(c)] = 1;
        t.queue.push_back(c);
    }
    propagate(ws, t);
    t.queue.clear();
    for (std::size_t c = 0; c < nc; ++c)
        if (!t.labelled[c]) {
            ++t.stats.c2;
            ok = false;
        }
    const int bad = checkEdges(ws, t);
    t.stats.c2 += bad;
    return ok && bad == 0;
}

long long checkSecondLabeller(Workspace& ws, Topology& t)
{
    const Arrangement& arr = ws.arr;
    long long diffs = 0;
    for (std::size_t v = 0; v < arr.vertex.size(); ++v) {
        if (t.vertexComp[v] < 0)
            continue;
        const std::int32_t entry = downWedgeEntry(ws, static_cast<std::int32_t>(v));
        const std::size_t c = static_cast<std::size_t>(t.cycleOf[static_cast<std::size_t>(arr.fan[static_cast<std::size_t>(entry)])]);
        long long own[2], below[2], above[2];
        const bool ok = rayPass(ws, t, arr.vertex[v].p, static_cast<std::int32_t>(v), -1, false, own, below, above);
        ++t.stats.secondChecked;
        if (!ok || own[0] != t.label[2 * c] || own[1] != t.label[2 * c + 1])
            ++diffs;
    }
    t.stats.secondDiffs += diffs;
    return diffs;
}

void storeFaces(Workspace& ws, const Topology& t)
{
    Arrangement& arr = ws.arr;
    const std::size_t ne = arr.edge.size(), nc = t.cycleDart.size();
    arr.face.assign(2 * ne, -1);
    for (std::size_t e = 0; e < ne; ++e) {
        if (!live(arr.edge[e]))
            continue;
        arr.face[2 * e + SideLeft] = t.cycleOf[2 * e];
        arr.face[2 * e + SideRight] = t.cycleOf[2 * e + 1];
    }
    arr.wind.assign(2 * nc, 0);
    for (std::size_t i = 0; i < 2 * nc && i < t.label.size(); ++i)
        arr.wind[i] = static_cast<std::int16_t>(std::max(-32768, std::min(32767, t.label[i])));
    arr.mark.assign(nc, 0);
}

} // namespace detail
} // namespace camclip
