// CamClip v1. SPDX-License-Identifier: MIT
//
// The merge of near-coincident inputs by owner moves: steps 12
// and 13 of noding, Theorems 9 to 11. A move takes a
// set of owners off a walk sigma and puts them on another walk tau between the same two vertices.
// It changes no drawing and adds no edge, so planarity (K1 to K6, K8) is inherited (Lemma M (d)),
// the balance K7 is kept (Lemma M (a)), and when sigma and tau lie in the region T_o = N(S_o, R),
// R = 4 eps, of every moving owner o, no label farther than R from the input changes (Lemma M (c)
// with Lemma N).
//
// Phase M1 (step 12). Each input segment o, in increasing rank, once: sigma is the walk of o (the
// edges of its pieces, a chain from v_s, the owner of its start point, to v_e, that of its end
// point); H_o is the set of edges whose drawing lies in T_o (X10, every primitive) and whose key is
// below the rank of o. If H_o holds a walk from v_s to v_e, o moves onto the one whose largest key
// is least, then with fewest edges, then with the least sequence of edge indices (a bottleneck
// search, then a breadth-first search with ascending adjacency). A closed walk (v_s = v_e) moves
// onto the empty walk, which is the best one: o leaves the arrangement; its walk lies in
// N(S_o, rho), inside T_o, so by Corollary N' no label beyond T_o changes. No input meets that
// case (Lemma C and the normalisation of arcs exclude it); it is counted
// in NodingStats::moveDefects if met.
//
// Phase M2 (step 13). Each edge e with an owner other than a strut, in decreasing key and then
// decreasing index, once: T_e is the intersection of T_o over its owners o that are not struts;
// H_e the edges other than e inside T_e with a key below key(e); if H_e holds a walk between the
// ends of the chain of e (chosen as in M1), every owner of e, struts included, moves from the
// chain onto it. The chain is e when an end of e has an owned edge other
// than e, or carries owners that e does not; else it goes on through that end. Its inner vertices
// have two owned edges, both on it, with the records of e, so moving the owners of e off it is a
// move of Lemma M from a walk on which they all ride, and it empties every edge of the chain. It
// is needed where the moves of other owners leave such vertices behind: at a crossing of two
// segments of one path the crossings of their copies make a lens of the two originals, each cut
// by a vertex of two edges, and no single edge of the lens has a walk of lower keys between its
// ends (the verifier's case c23: a thin face 2.35 units from every corner of the copy).
//
// Why the order and the tests make the theorems hold: owners move only onto edges
// of smaller key, so an edge that gains an owner keeps its key (the owner's rank or key is at least
// the key it moves onto) and an edge that loses one can only gain key; keys never decrease, H_e only
// loses edges after the turn of e, and the post-condition of M2 (Theorem 10) holds at the end. The
// search runs inside the tested region, so the walk it finds passes the test it was searched under.
//
// The search grows only through edges that pass both tests. An edge with an end vertex outside the
// box that holds S_o grown by 4.25 eps has that vertex, a point of its drawing, farther than 4 eps
// from S_o, so it is not in T_o: that rejection is a proof, never an answer of X10 changed, and the
// result does not depend on it.

#include <algorithm>
#include <climits>
#include <cmath>
#include <vector>

#include "arr/noding.h"
#include "geom/arcmath.h"
#include "geom/primdist.h"
#include "index/boxtree.h"

namespace camclip {
namespace detail {

namespace {

const XLen kMoveRadius{1, 2};      // R = 4 eps
const XLen kTwoR{1, 3};            // 2 R = 8 eps

thread_local bool t_movesEnabled = true;
thread_local bool t_moveCheck = false;
thread_local int t_moveDefect = 0;   // setNodingMoveDefectForTest

inline std::size_t uz(std::int32_t i) { return static_cast<std::size_t>(i); }

// The box of S grown so that a point outside it is farther than R = 4 eps from S: the box that
// holds S (xSegmentBox), grown by 4.25 eps; the outward rounding of the doubles moves it by far
// less than eps / 4.
Box regionBox(const XSeg& S, double eps)
{
    return xSegmentBox(S.a, S.b, S.bulge, 4.25 * eps);
}

inline bool inBox(const Box& b, Point p)
{
    return p.x >= b.xmin && p.x <= b.xmax && p.y >= b.ymin && p.y <= b.ymax;
}

// The key of edge e from its owners: the least rank of its non-strut owners and the
// least key of its strut owners, which is the least of Workspace::xrank over its owners.
std::int32_t keyOf(const Workspace& ws, const Edge& E)
{
    std::int32_t key = INT32_MAX;
    for (std::int32_t r = E.owner; r >= 0; r = ws.arr.owner[uz(r)].next)
        key = std::min(key, ws.xrank[uz(ws.xownerSeg[uz(r)])]);
    return key;
}

bool countsInDw(const Owner& o) { return o.role != Open && o.role != Strut && o.channel < 2; }

// Takes every record of segment `seg` (seg < 0: every record) off edge e; dw and key follow.
void takeOff(Workspace& ws, std::int32_t e, std::int32_t seg)
{
    Arrangement& arr = ws.arr;
    Edge& E = arr.edge[uz(e)];
    std::int32_t prev = -1;
    for (std::int32_t r = E.owner; r >= 0;) {
        Owner& o = arr.owner[uz(r)];
        const std::int32_t next = o.next;
        if (seg < 0 || ws.xownerSeg[uz(r)] == seg) {
            if (countsInDw(o))
                E.dw[o.channel] = static_cast<std::int16_t>(E.dw[o.channel] - o.dir);
            if (prev < 0)
                E.owner = next;
            else
                arr.owner[uz(prev)].next = next;
            o.next = -1;
        } else {
            prev = r;
        }
        r = next;
    }
    E.key = keyOf(ws, E);
}

// The last record of edge e's owner list (-1: none).
std::int32_t lastRecord(const Workspace& ws, std::int32_t e)
{
    std::int32_t r = ws.arr.edge[uz(e)].owner;
    if (r < 0)
        return -1;
    while (ws.arr.owner[uz(r)].next >= 0)
        r = ws.arr.owner[uz(r)].next;
    return r;
}

// Puts a record of segment seg with direction dir (along v0 -> v1) on edge e, after record
// `last` (the end of its list, -1 when it is empty), and makes it the new `last`. False if a dw
// leaves the range of int16.
bool putOnAfter(Workspace& ws, std::int32_t e, std::int32_t seg, std::int8_t dir, std::int32_t& last)
{
    Arrangement& arr = ws.arr;
    const XSeg& S = ws.xseg[uz(seg)];
    Owner o;
    o.tag = S.tag;
    o.next = -1;
    o.channel = S.channel;
    o.dir = dir;
    o.role = S.role;
    o.nearAbove = 0;
    Edge& E = arr.edge[uz(e)];
    if (countsInDw(o)) {
        const int d = E.dw[o.channel] + dir;
        if (d > 32767 || d < -32767) {
            ++ws.stats.windingOverflow;
            return false;
        }
        E.dw[o.channel] = static_cast<std::int16_t>(d);
    }
    const std::int32_t id = static_cast<std::int32_t>(arr.owner.size());
    arr.owner.push_back(o);
    ws.xownerSeg.push_back(seg);
    if (last < 0)
        E.owner = id;
    else
        arr.owner[uz(last)].next = id;
    last = id;
    E.key = std::min(E.key, ws.xrank[uz(seg)]);
    return true;
}

// A sufficient condition, in doubles with a proven margin, for the drawing of an edge whose piece
// is a line to lie in N(S, 4 eps) for a line segment S. The drawing is the spoke [v0, b], the
// line part [b, a] and the spoke [a, v1], with |b - v0| <= rho and |a - v1| <= rho (K10), so it
// lies in the convex hull of D(v0, rho) and D(v1, rho). The distance to S is convex and
// 1-Lipschitz, so on that hull it is at most max(d(v0, S), d(v1, S)) + rho. d(v, S) is bounded
// above by |v - p| for the computed point p = a + t (b - a), t clamped to [0, 1]: p lies within a
// few rounding units of |a| + |b| of the exact point of S at that t, and |v - p| is computed
// within a few units of |v| + |p|. The margin, 32 u (|a| + |b| + |v|) in the max norm times 2,
// is far above the sum of those errors, and the bound 4 - rho = 53/16 is shrunk by 4 u. When the
// condition fails, X10 decides. (G6.1 checks every answer of the search
// against the brute force, which uses X10 alone.)
bool lineEdgeInsideLine(Point v0, Point v1, const XCurve& S, double eps)
{
    const double u = 0x1p-53;
    const double dx = S.b.x - S.a.x, dy = S.b.y - S.a.y;
    const double L2 = dx * dx + dy * dy;
    const double limit = 3.3125 * eps * (1.0 - 4.0 * u);
    for (const Point v : {v0, v1}) {
        double t = L2 > 0.0 ? ((v.x - S.a.x) * dx + (v.y - S.a.y) * dy) / L2 : 0.0;
        if (!(t > 0.0))
            t = 0.0;
        if (t > 1.0)
            t = 1.0;
        const double px = S.a.x + t * dx, py = S.a.y + t * dy;
        const double d = std::hypot(v.x - px, v.y - py);
        const double mag = std::fabs(S.a.x) + std::fabs(S.a.y) + std::fabs(S.b.x) + std::fabs(S.b.y) + std::fabs(v.x) +
                           std::fabs(v.y);
        if (!(d + 64.0 * u * mag <= limit))
            return false;
    }
    return true;
}

// A rejection for X10: true only if v0 or v1 is farther than R = 4 eps from
// the segment S (line or arc), proven in doubles. distPointSeg (geom/primdist.h) is exact to the
// last places of the coordinates of the work, whatever the radius; the local frame's coordinates
// are at most M = 2^32 eps, so its error is below 2^-16 eps with the 64 u mag of
// lineEdgeInsideLine as the allowance, and the bound 4 eps is raised by eps / 64 on top. A vertex
// is a point of every drawing that ends at it (the spokes start there, K2), so a vertex outside
// N(S, R) puts the edge outside T_o: X10 would answer false.
bool vertexOutsideRegion(Point v0, Point v1, const XCurve& S, double eps)
{
    const double u = 0x1p-53;
    const double limit = 4.0 * eps + eps / 64.0;
    for (const Point v : {v0, v1}) {
        const double d = distPointSeg(S.a, S.b, S.bulge, v);
        const double mag = std::fabs(S.a.x) + std::fabs(S.a.y) + std::fabs(S.b.x) + std::fabs(S.b.y) + std::fabs(v.x) +
                           std::fabs(v.y);
        if (std::isfinite(d) && d - 64.0 * u * mag > limit)
            return true;
    }
    return false;
}

// The regions T_o of the owners tested, with their boxes (XMoveScratch::regions, regionBoxes).
struct Regions {
    Workspace& ws;
    double eps;

    // Whether edge e lies in every region: the box rejection (a proof), then X10 on every
    // primitive of its drawing against every region. The answer of X10 for an edge and a point
    // set N(S, R) does not change during the moves (edges keep their drawings), so it is kept in
    // two slots per edge, by region id: coincident copies ask the same question.
    bool inside(std::int32_t e)
    {
        XMoveScratch& m = ws.xmv;
        const Edge& E = ws.arr.edge[uz(e)];
        const Point p0 = ws.arr.vertex[uz(E.v0)].p, p1 = ws.arr.vertex[uz(E.v1)].p;
        for (const Box& b : m.regionBoxes)
            if (!inBox(b, p0) || !inBox(b, p1)) {
                ++ws.stats.moveBoxRejects;
                return false;
            }
        int n = -1;
        std::int32_t first = -1;
        for (std::size_t j = 0; j < m.regions.size(); ++j) {
            const std::int32_t rid = m.regionIds[j];
            const std::size_t c = 2 * uz(e);
            int answer = -1;
            if (m.cacheTag[c] == rid)
                answer = m.cacheVal[c];
            else if (m.cacheTag[c + 1] == rid)
                answer = m.cacheVal[c + 1];
            if (answer < 0 && m.regions[j].bulge == 0.0 && ws.xpiece[uz(E.piece)].x.curve.bulge == 0.0 &&
                lineEdgeInsideLine(p0, p1, m.regions[j], eps)) {
                ++ws.stats.moveFastAccepts;
                answer = 1;
            }
            if (answer < 0) {
                // An edge on a piece of a segment with the point set of S_o lies in T_o: its
                // curve part is on that piece, so on S_o, and each spoke is within rho of its
                // joint on the piece (K10), so within rho < R of S_o.
                const XPieceRec& P = ws.xpiece[uz(E.piece)];
                for (std::int32_t k = 0; k < P.owners && answer < 0; ++k) {
                    const std::int32_t s = ws.xowner[uz(P.firstOwner + k)].seg;
                    if (uz(s) < m.segRegion.size() && m.segRegion[uz(s)] == rid) {
                        ++ws.stats.moveFastAccepts;
                        answer = 1;
                    }
                }
            }
            if (answer < 0 && vertexOutsideRegion(p0, p1, m.regions[j], eps)) {
                // A proof that the edge leaves T_o: one of its end vertices, a point of its
                // drawing, is farther than R from S_o. Not cached: the
                // answer is as cheap as the cache.
                ++ws.stats.moveBoxRejects;
                return false;
            }
            if (answer < 0) {
                if (n < 0) {
                    // The edge's primitives, made at its first test.
                    if (m.primAt[uz(e)] < 0) {
                        XPrim prim[3];
                        const int k = edgePrims(ws, e, prim);
                        m.primAt[uz(e)] = static_cast<std::int32_t>(m.prims.size());
                        m.primN[uz(e)] = static_cast<std::int8_t>(k);
                        for (int i = 0; i < k; ++i)
                            m.prims.push_back(prim[i]);
                    }
                    first = m.primAt[uz(e)];
                    n = m.primN[uz(e)];
                }
                ++ws.stats.moveInsideTests;
                answer = 1;
                for (int i = 0; i < n && answer; ++i)
                    if (!xInside(m.prims[uz(first + i)], m.regions[j], kMoveRadius, eps))
                        answer = 0;
                m.cacheTag[c + 1] = m.cacheTag[c];
                m.cacheVal[c + 1] = m.cacheVal[c];
                m.cacheTag[c] = rid;
                m.cacheVal[c] = static_cast<std::int8_t>(answer);
            }
            if (!answer)
                return false;
        }
        return true;
    }
};

// Lemma N: R^2 \ T_o is connected when S_o is a line segment, an arc of at most half a turn
// (|bulge| <= 1, which normalisation ensures), or an arc whose chord is longer than 2 R. Else
// T_o is treated as empty and o does not move.
bool regionUsable(const XSeg& S, double eps)
{
    if (S.bulge == 0.0 || std::fabs(S.bulge) <= 1.0)
        return true;
    return xDistanceCompare(XPoint::at(S.a), XPoint::at(S.b), kTwoR, eps) > 0;
}

// The search of the moves: a walk from s to t of edges with key below keyLimit, other than
// `skip`, inside the regions; least largest key, then fewest edges, then least sequence of edge
// indices. Writes it to xmv.path / pathDir and returns true, or returns false if there is none.
// The per-search arrays are stamped with `id`.
bool findWalk(Workspace& ws, Regions& reg, std::int32_t s, std::int32_t t, std::int32_t keyLimit, std::int32_t skip,
              std::int32_t id)
{
    XMoveScratch& m = ws.xmv;
    const Arrangement& arr = ws.arr;
    m.path.clear();
    m.pathDir.clear();
    if (s == t)
        return true;
    auto allowed = [&](std::int32_t f) -> bool {
        if (f == skip)
            return false;
        const Edge& F = arr.edge[uz(f)];
        if ((F.flags & EdgeRemoved) || F.key >= keyLimit)
            return false;
        if (m.eStamp[uz(f)] != id) {
            m.eStamp[uz(f)] = id;
            ++ws.stats.moveEdgesSeen;
            m.eInside[uz(f)] = reg.inside(f) ? 1 : 0;
        }
        return m.eInside[uz(f)] != 0;
    };
    // The bottleneck: the least largest key of a walk from s to t (Dijkstra on the largest key).
    auto greater = [](const std::pair<std::int32_t, std::int32_t>& a, const std::pair<std::int32_t, std::int32_t>& b) {
        return a > b;
    };
    m.heap.clear();
    m.vStamp[uz(s)] = id;
    m.vBest[uz(s)] = INT32_MIN;
    m.heap.emplace_back(INT32_MIN, s);
    bool reached = false;
    std::int32_t bottleneck = INT32_MIN;
    while (!m.heap.empty()) {
        std::pop_heap(m.heap.begin(), m.heap.end(), greater);
        const std::pair<std::int32_t, std::int32_t> top = m.heap.back();
        m.heap.pop_back();
        const std::int32_t v = top.second;
        if (top.first > m.vBest[uz(v)])
            continue;
        if (v == t) {
            reached = true;
            bottleneck = top.first;
            break;
        }
        for (std::int32_t k = m.adjStart[uz(v)]; k < m.adjStart[uz(v) + 1]; ++k) {
            const std::int32_t f = m.adj[uz(k)];
            if (!allowed(f))
                continue;
            const Edge& F = arr.edge[uz(f)];
            const std::int32_t w = F.v0 == v ? F.v1 : F.v0;
            const std::int32_t nb = std::max(top.first, F.key);
            if (m.vStamp[uz(w)] != id || nb < m.vBest[uz(w)]) {
                m.vStamp[uz(w)] = id;
                m.vBest[uz(w)] = nb;
                m.heap.emplace_back(nb, w);
                std::push_heap(m.heap.begin(), m.heap.end(), greater);
            }
        }
    }
    m.heap.clear();
    if (!reached)
        return false;
    // Fewest edges, then the least sequence of edge indices, among the walks whose keys are at
    // most the bottleneck: breadth first from s with ascending adjacency; the first time a vertex
    // is reached is by the least sequence (the queue is in the order of those sequences). vDist
    // holds the stamp of the second pass (-id), vPar the edge it was reached by.
    m.queue.clear();
    m.queue.push_back(s);
    m.vDist[uz(s)] = -id;
    m.vPar[uz(s)] = -1;
    bool found = false;
    for (std::size_t head = 0; head < m.queue.size() && !found; ++head) {
        const std::int32_t v = m.queue[head];
        for (std::int32_t k = m.adjStart[uz(v)]; k < m.adjStart[uz(v) + 1]; ++k) {
            const std::int32_t f = m.adj[uz(k)];
            if (!allowed(f) || arr.edge[uz(f)].key > bottleneck)
                continue;
            const Edge& F = arr.edge[uz(f)];
            const std::int32_t w = F.v0 == v ? F.v1 : F.v0;
            if (m.vDist[uz(w)] == -id)
                continue;
            m.vDist[uz(w)] = -id;
            m.vPar[uz(w)] = f;
            m.queue.push_back(w);
            if (w == t) {
                found = true;
                break;
            }
        }
    }
    if (!found)
        return false;   // cannot happen: the bottleneck search reached t
    for (std::int32_t w = t; w != s;) {
        const std::int32_t f = m.vPar[uz(w)];
        const Edge& F = arr.edge[uz(f)];
        const std::int32_t from = F.v0 == w ? F.v1 : F.v0;
        m.path.push_back(f);
        m.pathDir.push_back(static_cast<std::int8_t>(F.v0 == from ? 1 : -1));
        w = from;
    }
    std::reverse(m.path.begin(), m.path.end());
    std::reverse(m.pathDir.begin(), m.pathDir.end());
    return true;
}

// ---- The checks of Theorem 10 (test switch only): brute force over every edge.

struct UnionFind {
    std::vector<std::int32_t> p;
    explicit UnionFind(std::size_t n) : p(n)
    {
        for (std::size_t i = 0; i < n; ++i)
            p[i] = static_cast<std::int32_t>(i);
    }
    std::int32_t find(std::int32_t x)
    {
        while (p[uz(x)] != x) {
            p[uz(x)] = p[uz(p[uz(x)])];
            x = p[uz(x)];
        }
        return x;
    }
    void join(std::int32_t a, std::int32_t b) { p[uz(find(a))] = find(b); }
};

// H by scanning every edge (the regions set in ws.xmv): the edges other than skip, not removed,
// with key below keyLimit, inside every region (X10 on every primitive, no box).
void bruteH(Workspace& ws, std::int32_t keyLimit, std::int32_t skip, std::vector<std::int32_t>& out)
{
    out.clear();
    const double eps = ws.stats.eps;
    for (std::size_t f = 0; f < ws.arr.edge.size(); ++f) {
        const Edge& F = ws.arr.edge[f];
        if (static_cast<std::int32_t>(f) == skip || (F.flags & EdgeRemoved) || F.key >= keyLimit)
            continue;
        XPrim prim[3];
        const int n = edgePrims(ws, static_cast<std::int32_t>(f), prim);
        bool in = true;
        for (const XCurve& S : ws.xmv.regions)
            for (int i = 0; i < n && in; ++i)
                in = xInside(prim[i], S, kMoveRadius, eps);
        if (in)
            out.push_back(static_cast<std::int32_t>(f));
    }
}

// The least largest key of a walk from s to t in H (Kruskal order), or INT32_MAX if none; and the
// least number of edges of a walk whose keys are at most that.
void bruteWalk(const Workspace& ws, const std::vector<std::int32_t>& H, std::int32_t s, std::int32_t t, std::int32_t& bottleneck,
               long& length)
{
    bottleneck = INT32_MAX;
    length = -1;
    if (s == t) {
        bottleneck = INT32_MIN;
        length = 0;
        return;
    }
    std::vector<std::int32_t> byKey = H;
    std::sort(byKey.begin(), byKey.end(), [&ws](std::int32_t a, std::int32_t b) {
        return ws.arr.edge[uz(a)].key < ws.arr.edge[uz(b)].key;
    });
    UnionFind uf(ws.arr.vertex.size());
    for (const std::int32_t f : byKey) {
        const Edge& F = ws.arr.edge[uz(f)];
        uf.join(F.v0, F.v1);
        if (uf.find(s) == uf.find(t)) {
            bottleneck = F.key;
            break;
        }
    }
    if (bottleneck == INT32_MAX)
        return;
    // Breadth first over the edges of H with key at most the bottleneck.
    std::vector<std::vector<std::int32_t>> adj(ws.arr.vertex.size());
    for (const std::int32_t f : H) {
        const Edge& F = ws.arr.edge[uz(f)];
        if (F.key > bottleneck)
            continue;
        adj[uz(F.v0)].push_back(F.v1);
        adj[uz(F.v1)].push_back(F.v0);
    }
    std::vector<long> dist(ws.arr.vertex.size(), -1);
    std::vector<std::int32_t> q{s};
    dist[uz(s)] = 0;
    for (std::size_t h = 0; h < q.size(); ++h)
        for (const std::int32_t w : adj[uz(q[h])])
            if (dist[uz(w)] < 0) {
                dist[uz(w)] = dist[uz(q[h])] + 1;
                q.push_back(w);
            }
    length = dist[uz(t)];
}

// Checks a search's answer for s, t against the brute force (M1 at the owner's turn, and the
// chains of M2 at their turn); counts into checked and diffs.
void checkSearch(Workspace& ws, bool found, std::int32_t s, std::int32_t t, std::int32_t keyLimit, std::int32_t skip,
                 long long& checked, long long& diffs)
{
    ++checked;
    std::vector<std::int32_t> H;
    bruteH(ws, keyLimit, skip, H);
    std::int32_t bottleneck;
    long length;
    bruteWalk(ws, H, s, t, bottleneck, length);
    if (found != (bottleneck != INT32_MAX)) {
        ++diffs;
        return;
    }
    if (!found)
        return;
    // The walk found: consecutive, from s to t, its edges in H, its largest key the bottleneck,
    // its length the least.
    std::int32_t at = s, largest = INT32_MIN;
    for (std::size_t i = 0; i < ws.xmv.path.size(); ++i) {
        const std::int32_t f = ws.xmv.path[i];
        const Edge& F = ws.arr.edge[uz(f)];
        const std::int32_t from = ws.xmv.pathDir[i] > 0 ? F.v0 : F.v1, to = ws.xmv.pathDir[i] > 0 ? F.v1 : F.v0;
        if (from != at || !std::binary_search(H.begin(), H.end(), f)) {
            ++diffs;
            return;
        }
        largest = std::max(largest, F.key);
        at = to;
    }
    if (at != t || largest != bottleneck || static_cast<long>(ws.xmv.path.size()) != length)
        ++diffs;
}

// The live edges at vertex v that carry an owner (an edge emptied by a move is still live until
// step 14 but carries none, and no search uses it: its key is INT32_MAX).
int ownedDegree(const Workspace& ws, std::int32_t v, std::int32_t& a, std::int32_t& b)
{
    const XMoveScratch& m = ws.xmv;
    int n = 0;
    a = b = -1;
    for (std::int32_t k = m.adjStart[uz(v)]; k < m.adjStart[uz(v) + 1]; ++k) {
        const std::int32_t f = m.adj[uz(k)];
        const Edge& F = ws.arr.edge[uz(f)];
        if ((F.flags & EdgeRemoved) || F.owner < 0)
            continue;
        (n == 0 ? a : b) = f;
        ++n;
    }
    return n;
}

// The owner records of edge f as (segment, direction along the walk that runs f with
// orientation `orient`, +1 from v0 to v1), sorted.
void recordsAlong(const Workspace& ws, std::int32_t f, int orient, std::vector<std::pair<std::int32_t, int>>& out)
{
    out.clear();
    for (std::int32_t r = ws.arr.edge[uz(f)].owner; r >= 0; r = ws.arr.owner[uz(r)].next)
        out.emplace_back(ws.xownerSeg[uz(r)], ws.arr.owner[uz(r)].dir * orient);
    std::sort(out.begin(), out.end());
}

// The chain of edge e: the longest walk through e whose inner vertices
// have exactly two live edges with owners, both on the walk, and whose edges all carry the owner
// records of e (the same segments with the same directions along the walk). Its inner vertices
// are then points of no other drawing with an owner, so the walk is one edge of the drawing of
// the owners, cut by vertices that the moves of other owners left behind. Written to xmv.chain
// and chainDir (+1: run from v0 to v1) from its first vertex *u to its last *w; e is run from v0
// to v1. A walk that would close (come back to its first vertex) is not extended.
void chainOf(Workspace& ws, std::int32_t e, std::int32_t& u, std::int32_t& w)
{
    XMoveScratch& m = ws.xmv;
    const Edge& E = ws.arr.edge[uz(e)];
    std::vector<std::pair<std::int32_t, int>>& want = m.recWant;
    std::vector<std::pair<std::int32_t, int>>& have = m.recHave;
    recordsAlong(ws, e, 1, want);
    // Forward from v1, then backward from v0 (reversed into place at the end).
    m.chain.assign(1, e);
    m.chainDir.assign(1, 1);
    u = E.v0;
    w = E.v1;
    for (int side = 0; side < 2; ++side) {
        std::vector<std::int32_t>& ext = m.chainExt;
        std::vector<std::int8_t>& extDir = m.chainExtDir;
        ext.clear();
        extDir.clear();
        std::int32_t at = side == 0 ? w : u, last = e;
        for (;;) {
            std::int32_t a, b;
            if (ownedDegree(ws, at, a, b) != 2 || (a != last && b != last))
                break;
            const std::int32_t f = a == last ? b : a;
            const Edge& F = ws.arr.edge[uz(f)];
            // Along the chain: forward, f is run from `at`; backward, f is run into `at`.
            const int orient = (side == 0) == (F.v0 == at) ? 1 : -1;
            recordsAlong(ws, f, orient, have);
            if (have != want)
                break;
            const std::int32_t next = F.v0 == at ? F.v1 : F.v0;
            if (next == (side == 0 ? u : w) || f == e)
                break;
            ext.push_back(f);
            extDir.push_back(static_cast<std::int8_t>(orient));
            last = f;
            at = next;
        }
        if (side == 0) {
            m.chain.insert(m.chain.end(), ext.begin(), ext.end());
            m.chainDir.insert(m.chainDir.end(), extDir.begin(), extDir.end());
            w = at;
        } else {
            m.chain.insert(m.chain.begin(), ext.rbegin(), ext.rend());
            m.chainDir.insert(m.chainDir.begin(), extDir.rbegin(), extDir.rend());
            u = at;
        }
    }
}

// Sets the regions of the non-strut owners of edge e (and their segments in xmv.segs); false if
// it has none or one of them is not usable (Lemma N).
bool edgeRegions(Workspace& ws, std::int32_t e, bool& usable)
{
    XMoveScratch& m = ws.xmv;
    m.regions.clear();
    m.regionBoxes.clear();
    m.regionIds.clear();
    usable = true;
    bool any = false;
    for (std::int32_t r = ws.arr.edge[uz(e)].owner; r >= 0; r = ws.arr.owner[uz(r)].next) {
        const std::int32_t seg = ws.xownerSeg[uz(r)];
        const XSeg& S = ws.xseg[uz(seg)];
        if (S.role == Strut)
            continue;
        any = true;
        if (!regionUsable(S, ws.stats.eps))
            usable = false;
        // N(S, R) is the same set for S and S reversed: one region for each point set
        // (coincident copies give one, however many they are).
        const std::int32_t rid = m.segRegion[uz(seg)];
        if (std::find(m.regionIds.begin(), m.regionIds.end(), rid) != m.regionIds.end())
            continue;
        m.regions.push_back(XCurve::segment(S.a, S.b, S.bulge));
        m.regionBoxes.push_back(regionBox(S, ws.stats.eps));
        m.regionIds.push_back(rid);
    }
    return any;
}

} // namespace

void setNodingMovesForTest(bool enabled) { t_movesEnabled = enabled; }
void setNodingMoveCheckForTest(bool enabled) { t_moveCheck = enabled; }
void setNodingMoveDefectForTest(int which) { t_moveDefect = which; }
bool nodingMoveHooksOn() { return !t_movesEnabled || t_moveDefect != 0; }

bool edgeInRegion(const Workspace& ws, std::int32_t e, std::int32_t seg)
{
    const XSeg& S = ws.xseg[uz(seg)];
    const XCurve C = XCurve::segment(S.a, S.b, S.bulge);
    XPrim prim[3];
    const int n = edgePrims(ws, e, prim);
    for (int i = 0; i < n; ++i)
        if (!xInside(prim[i], C, kMoveRadius, ws.stats.eps))
            return false;
    return true;
}

bool moveOwners(Workspace& ws)
{
    Arrangement& arr = ws.arr;
    XMoveScratch& m = ws.xmv;
    const double eps = ws.stats.eps;
    const std::size_t nv = arr.vertex.size(), ne = arr.edge.size();
    const std::size_t nseg = ws.xseg.size(), nin = static_cast<std::size_t>(ws.xinputSegs);
    ws.xmove.assign(nseg, MoveNone);
    if (!t_movesEnabled || ne == 0)
        return true;
    // The test switches, read once: each read of a thread_local takes a lock with MinGW's
    // emulated TLS. t_moveDefect is still cleared when it is used.
    const bool moveCheck = t_moveCheck;
    int moveDefect = t_moveDefect;

    // Region ids: segments with the same point set N(S, R) (the same ends and bulge, either
    // way round) share the least index among them.
    {
        auto canon = [&ws](std::int32_t i, Point& a, Point& b, double& bulge) {
            const XSeg& S = ws.xseg[uz(i)];
            const bool swap = S.b.x < S.a.x || (S.b.x == S.a.x && S.b.y < S.a.y);
            a = swap ? S.b : S.a;
            b = swap ? S.a : S.b;
            bulge = swap ? -S.bulge : S.bulge;
        };
        auto less = [&canon](std::int32_t i, std::int32_t j) {
            Point a0, b0, a1, b1;
            double c0, c1;
            canon(i, a0, b0, c0);
            canon(j, a1, b1, c1);
            if (a0.x != a1.x) return a0.x < a1.x;
            if (a0.y != a1.y) return a0.y < a1.y;
            if (b0.x != b1.x) return b0.x < b1.x;
            if (b0.y != b1.y) return b0.y < b1.y;
            if (c0 != c1) return c0 < c1;
            return i < j;
        };
        // buildClasses made these ids for the same segments (its copies): taken as they are.
        const bool made = ws.xcopyOf.size() == nseg;
        if (made)
            m.segRegion.assign(ws.xcopyOf.begin(), ws.xcopyOf.end());
        m.recs.resize(made ? 0 : nseg);
        for (std::size_t i = 0; i < m.recs.size(); ++i)
            m.recs[i] = static_cast<std::int32_t>(i);
        std::sort(m.recs.begin(), m.recs.end(), less);
        if (!made)
            m.segRegion.assign(nseg, -1);
        for (std::size_t k = 0; k < m.recs.size(); ++k) {
            const std::int32_t i = m.recs[k];
            if (k > 0) {
                const std::int32_t j = m.recs[k - 1];
                Point a0, b0, a1, b1;
                double c0, c1;
                canon(i, a0, b0, c0);
                canon(j, a1, b1, c1);
                if (a0.x == a1.x && a0.y == a1.y && b0.x == b1.x && b0.y == b1.y && c0 == c1) {
                    m.segRegion[uz(i)] = m.segRegion[uz(j)];
                    continue;
                }
            }
            m.segRegion[uz(i)] = i;
        }
        m.cacheTag.assign(2 * ne, -1);
        m.cacheVal.assign(2 * ne, 0);
        m.primAt.assign(ne, -1);
        m.primN.assign(ne, 0);
        m.prims.clear();
    }

    // Adjacency: per vertex its edges in ascending order.
    m.adjStart.assign(nv + 1, 0);
    for (const Edge& E : arr.edge) {
        if (E.flags & EdgeRemoved)
            continue;
        ++m.adjStart[uz(E.v0) + 1];
        ++m.adjStart[uz(E.v1) + 1];
    }
    for (std::size_t v = 0; v < nv; ++v)
        m.adjStart[v + 1] += m.adjStart[v];
    m.adj.resize(uz(m.adjStart[nv]));
    m.queue.assign(m.adjStart.begin(), m.adjStart.end() - 1);
    for (std::size_t e = 0; e < ne; ++e) {
        const Edge& E = arr.edge[e];
        if (E.flags & EdgeRemoved)
            continue;
        m.adj[uz(m.queue[uz(E.v0)]++)] = static_cast<std::int32_t>(e);
        m.adj[uz(m.queue[uz(E.v1)]++)] = static_cast<std::int32_t>(e);
    }
    // The walk of every input segment: its records on the edges made by buildSubEdges.
    m.segEdgeStart.assign(nin + 1, 0);
    for (std::size_t e = 0; e < ne; ++e)
        for (std::int32_t r = arr.edge[e].owner; r >= 0; r = arr.owner[uz(r)].next) {
            const std::int32_t seg = ws.xownerSeg[uz(r)];
            if (uz(seg) < nin)
                ++m.segEdgeStart[uz(seg) + 1];
        }
    for (std::size_t s = 0; s < nin; ++s)
        m.segEdgeStart[s + 1] += m.segEdgeStart[s];
    m.segEdge.resize(uz(m.segEdgeStart[nin]));
    m.segEdgeDir.resize(uz(m.segEdgeStart[nin]));
    m.queue.assign(m.segEdgeStart.begin(), m.segEdgeStart.end() - 1);
    for (std::size_t e = 0; e < ne; ++e)
        for (std::int32_t r = arr.edge[e].owner; r >= 0; r = arr.owner[uz(r)].next) {
            const std::int32_t seg = ws.xownerSeg[uz(r)];
            if (uz(seg) >= nin)
                continue;
            const std::int32_t at = m.queue[uz(seg)]++;
            m.segEdge[uz(at)] = static_cast<std::int32_t>(e);
            m.segEdgeDir[uz(at)] = arr.owner[uz(r)].dir;
        }
    m.vStamp.assign(nv, 0);
    m.vBest.assign(nv, 0);
    m.vPar.assign(nv, -1);
    m.vDist.assign(nv, 0);
    m.eStamp.assign(ne, 0);
    m.eInside.assign(ne, 0);
    std::int32_t id = 0;
    Regions reg{ws, eps};

    // ---- Phase M1: the input segments in increasing rank (xrank is a permutation of them).
    m.order.resize(nin);
    for (std::size_t s = 0; s < nin; ++s)
        m.order[uz(ws.xrank[s])] = static_cast<std::int32_t>(s);
    for (std::size_t k = 0; k < nin; ++k) {
        const std::int32_t o = m.order[k];
        const XSeg& S = ws.xseg[uz(o)];
        const std::int32_t w0 = m.segEdgeStart[uz(o)], w1 = m.segEdgeStart[uz(o) + 1];
        ++ws.stats.m1Owners;
        if (w0 == w1 || !regionUsable(S, eps)) {
            ws.xmove[uz(o)] = MoveSkipped;
            ++ws.stats.m1Skipped;
            continue;
        }
        // v_s and v_e: the walk is a chain, so every vertex but its two ends is balanced.
        std::int32_t vs = -1, ve = -1;
        bool chain = true;
        {
            // Every edge of the walk adds +1 at the vertex it leaves and -1 at the one it enters
            // (in the direction of o); sorted by vertex and summed.
            m.heap.clear();
            for (std::int32_t i = w0; i < w1; ++i) {
                const Edge& E = arr.edge[uz(m.segEdge[uz(i)])];
                const bool fwd = m.segEdgeDir[uz(i)] > 0;
                m.heap.emplace_back(fwd ? E.v0 : E.v1, 1);
                m.heap.emplace_back(fwd ? E.v1 : E.v0, -1);
            }
            std::sort(m.heap.begin(), m.heap.end());
            for (std::size_t i = 0; i < m.heap.size();) {
                const std::int32_t v = m.heap[i].first;
                int bal = 0;
                for (; i < m.heap.size() && m.heap[i].first == v; ++i)
                    bal += m.heap[i].second;
                if (bal == 1) {
                    chain = chain && vs < 0;
                    vs = v;
                } else if (bal == -1) {
                    chain = chain && ve < 0;
                    ve = v;
                } else if (bal != 0) {
                    chain = false;
                }
            }
            m.heap.clear();
            if ((vs < 0) != (ve < 0))
                chain = false;
        }
        if (moveDefect == 1) {
            chain = false;      // the test of the defect path (once)
            moveDefect = 0;
            t_moveDefect = 0;
        }
        if (!chain) {
            ++ws.stats.moveDefects;
            ws.xmove[uz(o)] = MoveSkipped;
            ++ws.stats.m1Skipped;
            continue;
        }
        m.regions.assign(1, XCurve::segment(S.a, S.b, S.bulge));
        m.regionBoxes.assign(1, regionBox(S, eps));
        m.regionIds.assign(1, m.segRegion[uz(o)]);
        const std::int32_t rank = ws.xrank[uz(o)];
        bool found;
        if (vs < 0) {
            // A closed walk: the empty walk at its vertex. It is never
            // met: a closed walk that is not empty has o(a) = o(b) = V
            // with a and b interior to the convex cell C(V) (Lemma C); a line o then lies in
            // C(V) and visits V alone, and an arc o with a usable T_o has |bulge| <= 1 and a
            // chord below 2 * 0.523 eps, so a sagitta below eps, and the normalisation made it a
            // line. Reaching it is counted as a defect; the move made is still the one the
            // method prescribes.
            ++ws.stats.moveDefects;
            found = true;
            m.path.clear();
            m.pathDir.clear();
        } else {
            found = findWalk(ws, reg, vs, ve, rank, -1, ++id);
        }
        if (moveCheck) {
            if (vs >= 0) {
                checkSearch(ws, found, vs, ve, rank, -1, ws.stats.m1Checked, ws.stats.m1CheckDiffs);
            } else if (S.va < 0 || S.va != S.vb) {
                // A closed walk whose ends are not the one owner of both ends of o (K11).
                ++ws.stats.m1Checked;
                ++ws.stats.m1CheckDiffs;
            } else {
                // Item 25: the brute force from that vertex to itself chooses the empty walk.
                checkSearch(ws, found, S.va, S.va, rank, -1, ws.stats.m1Checked, ws.stats.m1CheckDiffs);
            }
        }
        if (!found) {
            ws.xmove[uz(o)] = MoveNoWalk;
            ++ws.stats.m1NoWalk;
            continue;
        }
        // Move {o}: off sigma, onto tau. When tau has the edges and directions of sigma the move
        // changes nothing (the same owners, dw and keys on every edge) and is not made: the
        // records keep their places (many coincident copies would otherwise cost the square of
        // their number).
        m.recs.clear();
        m.segs.clear();
        for (std::int32_t i = w0; i < w1; ++i)
            m.recs.push_back(2 * m.segEdge[uz(i)] + (m.segEdgeDir[uz(i)] > 0 ? 1 : 0));
        for (std::size_t i = 0; i < m.path.size(); ++i)
            m.segs.push_back(2 * m.path[i] + (m.pathDir[i] > 0 ? 1 : 0));
        std::sort(m.recs.begin(), m.recs.end());
        std::sort(m.segs.begin(), m.segs.end());
        if (m.recs != m.segs) {
            for (std::int32_t i = w0; i < w1; ++i)
                takeOff(ws, m.segEdge[uz(i)], o);
            for (std::size_t i = 0; i < m.path.size(); ++i) {
                std::int32_t last = lastRecord(ws, m.path[i]);
                if (!putOnAfter(ws, m.path[i], o, m.pathDir[i], last))
                    return false;
            }
        } else {
            ++ws.stats.m1Same;
        }
        ws.stats.maxMoveWalk = std::max(ws.stats.maxMoveWalk, static_cast<int>(m.path.size()));
        if (vs < 0) {
            ws.xmove[uz(o)] = MoveRemoved;
            ++ws.stats.m1Removed;
        } else {
            ws.xmove[uz(o)] = MoveMoved;
        }
        ++ws.stats.m1Moved;
    }

    // ---- Phase M2: the edges with an owner other than a strut, in decreasing key, then index.
    // Keys do not change during the phase but for the edge that moves (an edge gains only owners
    // whose rank or key is at least the key of the edge they come from, which is larger), so the
    // order is fixed at its start. It holds every live edge with an owner: an edge with struts
    // alone at the start can gain an owner other than a strut from an edge of larger key, before
    // its turn, and is then taken at its turn.
    m.order.clear();
    for (std::size_t e = 0; e < ne; ++e) {
        const Edge& E = arr.edge[e];
        if (!(E.flags & EdgeRemoved) && E.owner >= 0)
            m.order.push_back(static_cast<std::int32_t>(e));
    }
    std::sort(m.order.begin(), m.order.end(), [&arr](std::int32_t a, std::int32_t b) {
        const std::int32_t ka = arr.edge[uz(a)].key, kb = arr.edge[uz(b)].key;
        return ka != kb ? ka > kb : a > b;
    });
    for (const std::int32_t e : m.order) {
        bool usable;
        if (!edgeRegions(ws, e, usable) || !usable)
            continue;
        ++ws.stats.m2Edges;
        // sigma, the chain of e (e alone when its ends are not inner vertices of a chain), from u
        // to w. Every edge of it carries the owners of e, so it lies in T_e (Theorem 9; checked,
        // a defect otherwise).
        std::int32_t u, w;
        chainOf(ws, e, u, w);
        bool sigmaInside = true;
        for (const std::int32_t f : m.chain)
            sigmaInside = sigmaInside && reg.inside(f);
        if (moveDefect == 2) {
            sigmaInside = false;   // the test of the defect path (once)
            moveDefect = 0;
            t_moveDefect = 0;
        }
        if (!sigmaInside) {
            ++ws.stats.moveDefects;
            continue;
        }
        const Edge& E = arr.edge[uz(e)];
        const std::size_t chainLength = m.chain.size();
        if (chainLength > 1)
            ++ws.stats.m2Chains;
        // Every edge of the chain has the key of e (the same owners), so the limit leaves them out.
        const bool found = findWalk(ws, reg, u, w, E.key, e, ++id);
        if (moveCheck && chainLength > 1)
            checkSearch(ws, found, u, w, E.key, e, ws.stats.m2ChainChecked, ws.stats.m2ChainCheckDiffs);
        if (!found)
            continue;
        // Move every owner of e, struts included, from the chain onto the walk: their directions
        // along the chain are their directions on e (run from v0 to v1).
        m.recs.clear();
        m.segs.clear();
        m.dirs.clear();
        for (std::int32_t r = E.owner; r >= 0; r = arr.owner[uz(r)].next) {
            m.segs.push_back(ws.xownerSeg[uz(r)]);
            m.dirs.push_back(arr.owner[uz(r)].dir);
        }
        for (std::size_t i = 0; i < chainLength; ++i)
            takeOff(ws, m.chain[i], -1);
        for (std::size_t i = 0; i < m.path.size(); ++i) {
            std::int32_t last = lastRecord(ws, m.path[i]);
            for (std::size_t k = 0; k < m.segs.size(); ++k)
                if (!putOnAfter(ws, m.path[i], m.segs[k], static_cast<std::int8_t>(m.dirs[k] * m.pathDir[i]), last))
                    return false;
        }
        ws.stats.maxMoveWalk = std::max(ws.stats.maxMoveWalk, static_cast<int>(m.path.size()));
        ++ws.stats.m2Moved;
        if (chainLength > 1)
            ++ws.stats.m2ChainMoved;
    }

    // ---- The post-condition of M2 (Theorem 10), by brute force, under the test switch.
    if (moveCheck) {
        std::vector<std::int32_t> H;
        for (std::size_t e = 0; e < ne; ++e) {
            bool usable;
            if ((arr.edge[e].flags & EdgeRemoved) || !edgeRegions(ws, static_cast<std::int32_t>(e), usable) || !usable)
                continue;
            ++ws.stats.m2Checked;
            const Edge& E = arr.edge[e];
            bruteH(ws, E.key, static_cast<std::int32_t>(e), H);
            std::int32_t bottleneck;
            long length;
            bruteWalk(ws, H, E.v0, E.v1, bottleneck, length);
            if (bottleneck != INT32_MAX)
                ++ws.stats.m2CheckViolations;
        }
    }
    m.regions.clear();
    m.regionBoxes.clear();
    m.regionIds.clear();
    return true;
}

} // namespace detail
} // namespace camclip
