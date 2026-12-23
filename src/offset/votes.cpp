// CamClip v1. SPDX-License-Identifier: MIT
//
// Steps 3 to 6 of the offset (offset_impl.h): the raw curve goes through noding in one
// channel (role OffsetPiece for every element, so that no edge of the raw curve is cleaned away),
// the faces are traced and labelled (arr/topology.h), every boundary cycle collects the votes of
// the sides of its edges, a cycle is clear when it has a clear vote, no covered vote (C6) and the
// expected winding number (C7), the boundary edges of the selection are measured against the
// source (C8), and the region is extracted with the attempts of the driver.
//
// Votes. Each owner of an edge is a raw element (Tag::path): a connector
// closer than the limit of C8 to the source covers both sides; an offset piece or a join covers the side its source lies on (the left of
// its own direction for a grow, the right for a shrink; Owner::dir gives its direction along the
// edge). A side no owner covers is a far side: unless its cycle already holds a covered vote, the
// middle m of the edge's curve part is tested with anyCloser(m, limit of C8) against the source,
// hinted with the owner's source segment: a hit is a covered vote, none a clear vote.
//
// C8 is made on the boundary edges of the selection, before extraction: the
// curve part of each, from joint to joint on its piece, is measured against the source (Exact:
// the closed-form distance to every source segment within reach; Samples: anyCloser at points at
// most d / 2 apart inside it, the middle having been tested by the vote). The output segment of
// an edge lies within 3/2 eps of that curve part, which is what the budget of 9.2
// measures. An edge closer than d - 5/2 eps with safeSide, d - 3/2 eps without, makes
// the clear one of its two cycles covered; the
// boundary edges that this exposes are checked in turn, so faces only become covered and the
// loop ends. (The check is made on the arrangement's edges rather than on the extracted
// loops, so that a rejected edge names its face without a second search.)
//
// Contacts. An edge's drawing is the curve of its representative owner; an
// owner moved onto it may lie up to the move radius (4 eps) from it. Where a join
// touches the offset of an arc (a vertex on the arc's circle: two tangent discs), the border
// piece is merged onto the join over a stretch where the join is a few eps inside the covered
// ground. So every owner votes by its own curve: a connector covers both sides where its own
// curve part is closer than the limit, and a far side is clear where one of the offset pieces and
// joins it is the far side of is valid at the middle of its own part, covered where none is. A
// boundary edge whose drawing fails C8 by less than the output's own error (3/2 eps) is decided
// on the output itself after extraction: the output segments within reach of it must keep the
// bound of the guarantee (G4 with safeSide, G6 without), measured exactly. Only a decisive clear
// vote (no source point within d - eps / 4) makes a face doubtful.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <vector>

#include "arr/noding.h"
#include "arr/topology.h"
#include "camclip/query.h"
#include "core/pathops.h"
#include "core/region_access.h"
#include "geom/arcmath.h"
#include "geom/primdist.h"
#include "offset/offset_impl.h"

#include "core/threadstate.h"

namespace camclip {
namespace detail {

namespace {

struct OffsetTestState {
    int failChecks = -1;
    bool chains = true;
    OffsetStats last;
};

OffsetTestState& testState()
{
    return perThread<OffsetTestState>();
}

double secondsSince(std::chrono::steady_clock::time_point t0)
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

bool liveEdge(const Edge& e) { return (e.flags & EdgeRemoved) == 0; }

// The selection handed to extractRegion: extraction passes &label[2 c] for cycle c.
struct CycleSelect {
    const std::int32_t*       base = nullptr;
    const std::uint8_t*       sel = nullptr;
};

bool selectCycle(const std::int32_t* w, const void* ctx)
{
    const CycleSelect& s = *static_cast<const CycleSelect*>(ctx);
    return s.sel[static_cast<std::size_t>((w - s.base) / 2)] != 0;
}

// The part of the segment from a to b with this bulge (local frame) between the feet of the
// points jb and ja (local frame) on it, in the coordinates of the source.
Seg curvePart(Point a, Point b, double bulge, Point jb, Point ja, Point origin)
{
    const double tb = closestOnSeg(a, b, bulge, jb).t;
    const double ta = closestOnSeg(a, b, bulge, ja).t;
    const double lo = std::fmin(tb, ta), hi = std::fmax(tb, ta);
    Seg s;
    s.a = add(pointOnSeg(a, b, bulge, lo), origin);
    s.b = add(pointOnSeg(a, b, bulge, hi), origin);
    s.bulge = (bulge == 0.0 || hi <= lo) ? 0.0 : partBulge(bulge, hi - lo);
    if (same(s.a, s.b))
        s.bulge = 0.0;
    return s;
}

// The curve part of live edge e (from the foot of v0 to the foot of v1, on its piece), in
// the coordinates of the source: a segment of the curve of a segment that runs over the piece.
Seg edgeCurvePart(const Workspace& ws, std::int32_t e, bool* lineSupport = nullptr)
{
    const Arrangement& arr = ws.arr;
    const Edge& E = arr.edge[static_cast<std::size_t>(e)];
    const XPieceRec& P = ws.xpiece[static_cast<std::size_t>(E.piece)];
    const XSeg& xs = ws.xseg[static_cast<std::size_t>(ws.xowner[static_cast<std::size_t>(P.firstOwner)].seg)];
    if (lineSupport)
        *lineSupport = xs.bulge == 0.0;
    // The feet of the two end vertices on the curve stand for the joints (each joint is within
    // rho = 11/16 eps of its vertex, K10, so the foot is within rho of the joint along the curve);
    // rounding the exact joints (edgeJointApprox) costs an exact construction per edge.
    return curvePart(xs.a, xs.b, xs.bulge, arr.vertex[static_cast<std::size_t>(E.v0)].p,
                     arr.vertex[static_cast<std::size_t>(E.v1)].p, arr.origin);
}

// The raw element whose curve live edge e is drawn on (the representative of its piece).
std::int32_t edgeCarrier(const Workspace& ws, std::int32_t e)
{
    const Edge& E = ws.arr.edge[static_cast<std::size_t>(e)];
    const XPieceRec& P = ws.xpiece[static_cast<std::size_t>(E.piece)];
    return ws.xseg[static_cast<std::size_t>(ws.xowner[static_cast<std::size_t>(P.firstOwner)].seg)].tag.path;
}

// The part of an owner's own segment `own` (source coordinates) that live edge e stands for: from
// the foot of v0 to the foot of v1 on it. An owner that is not the edge's representative may lie
// up to the move radius from the drawing (Theorem 9); its own part is where
// its own validity is decided.
Seg ownerCurvePart(const Workspace& ws, std::int32_t e, const Seg& own)
{
    const Arrangement& arr = ws.arr;
    const Edge& E = arr.edge[static_cast<std::size_t>(e)];
    const Point jb = add(arr.vertex[static_cast<std::size_t>(E.v0)].p, arr.origin);
    const Point ja = add(arr.vertex[static_cast<std::size_t>(E.v1)].p, arr.origin);
    const double tb = closestOnSeg(own.a, own.b, own.bulge, jb).t;
    const double ta = closestOnSeg(own.a, own.b, own.bulge, ja).t;
    const double lo = std::fmin(tb, ta), hi = std::fmax(tb, ta);
    Seg s;
    s.a = pointOnSeg(own.a, own.b, own.bulge, lo);
    s.b = pointOnSeg(own.a, own.b, own.bulge, hi);
    s.bulge = (own.bulge == 0.0 || hi <= lo) ? 0.0 : partBulge(own.bulge, hi - lo);
    if (same(s.a, s.b))
        s.bulge = 0.0;
    return s;
}

// The fallback of a grow: the bounding box of the source grown by d, with round
// corners, tagged Generated.
Region growFallback(const Box& b, double d, double eps)
{
    const double k = 0.41421356237309503;   // tan(pi / 8): a quarter turn
    Tag tag;
    tag.kind = SegKind::Generated;
    std::vector<Point> p;
    std::vector<double> bu;
    auto put = [&](double x, double y, double bulge) {
        p.push_back(pt(x, y));
        bu.push_back(bulge);
    };
    // Counter-clockwise from the bottom left: each corner arc follows the side before it.
    put(b.xmin, b.ymin - d, 0.0);
    put(b.xmax, b.ymin - d, k);
    put(b.xmax + d, b.ymin, 0.0);
    put(b.xmax + d, b.ymax, k);
    put(b.xmax, b.ymax + d, 0.0);
    put(b.xmin, b.ymax + d, k);
    put(b.xmin - d, b.ymax, 0.0);
    put(b.xmin - d, b.ymin, k);
    Path loop;
    loop.closed = true;
    for (std::size_t i = 0; i < p.size(); ++i) {
        // A side of no length (a box of no width or height) is left out: its two ends are one.
        const std::size_t next = (i + 1) % p.size();
        if (same(p[i], p[next]))
            continue;
        camclip::Vertex v;
        v.p = p[i];
        v.bulge = bu[i];
        v.tag = tag;
        loop.v.push_back(v);
    }
    Paths loops(1, loop);
    std::vector<int> parent(1, -1);
    return RegionAccess::assemble(loops, parent, eps, Status::Fallback);
}

// The exact distance from p to the nearest source segment within reach of it; +inf if none is.
double sourcePointDistance(const OffsetSource& src, Point p, double reach)
{
    double best = INFINITY;
    if (src.tree.empty())
        return best;
    const Box q{p.x - reach, p.y - reach, p.x + reach, p.y + reach};
    src.tree.overlaps(q, [&](std::int32_t i) {
        const Seg& s = src.seg[static_cast<std::size_t>(i)];
        const double g = distPointSeg(s.a, s.b, s.bulge, p);
        if (g < best)
            best = g;
    });
    return best;
}

// The raw curve of the calling thread, kept with its capacity.
RawCurve& threadRaw()
{
    return perThread<RawCurve>();
}

// An owner of an edge that is a raw element: its element, its direction along the edge, and
// whether it is matched with another that runs the other way (the votes).
struct OwnerVote {
    std::int32_t k;
    std::int8_t  dir;
    std::uint8_t matched;
};

// A clear vote: its cycle and its point (C6, the side of the region at it).
struct ClearVote {
    std::int32_t cycle;
    Point        m;
};

struct VoteScratch {
    std::vector<std::uint8_t> covered, clearVote, clear, sel, checked;
    std::vector<std::uint8_t> vertexPassed;   // Samples: the vertices that passed C8
    std::vector<std::int32_t> pending;        // edges of C8 decided on the output
    std::vector<OwnerVote>    own;
    std::vector<ClearVote>    clearVotes;
    std::vector<std::uint8_t> edgeCover;     // per edge: bit 0 left covered by an owner, bit 1 right
    std::vector<std::uint8_t> edgeStrong;    // per edge: an offset piece or join votes on it
    std::vector<std::int32_t> edgeHint;
    std::vector<Point>        clearAt;       // per cycle: the point of its first clear vote
    std::vector<std::int32_t> farFirst;      // per edge: its unmatched offset pieces and joins,
    std::vector<std::int32_t> farOwner;      //   farOwner[farFirst[e] .. farFirst[e + 1])
    std::vector<Seg>          rawSeg;        // per raw element: its own segment
    std::vector<std::int32_t> edgeChain;     // with chords: per edge, the chain whose chord it is, -1
    std::vector<std::int32_t> chainEdge;     //   and per chain, its edge
    std::vector<Point>        middles;       // scratch: the middles of a chain's parts
    std::vector<Point>        split;         // with chords: per inner element, its x-extreme vertex
    std::vector<std::uint8_t> splitMade;     //   (local frame), once made
};

VoteScratch& voteScratch()
{
    return perThread<VoteScratch>();
}

// ---- Chains.
//
// Most of a dense raw curve is clean: stretches of offset pieces and joins with nothing else near
// them. Noding such a stretch gives one edge per element (two where an arc passes its leftmost or
// rightmost point) between vertices that are the elements' own points, and every later step reads
// those edges one by one. A chain is such a stretch e_0 .. e_m (m >= 3): its inner elements
// e_1 .. e_{m-1} go into noding as one chord from the start of e_1 to the end of e_{m-1}, and e_0
// and e_m as themselves. The steps after noding do on the chord what they would do on the edges of
// the inner elements, from the elements' own curve parts: the votes, C8, and extraction, which
// writes the elements themselves (ChordChains). The arrangement is otherwise the one without
// chords:
//
//   - within 8 eps of the box of the inner elements there is no segment but the chain's
//     (every reach of noding is below that: welding eps / 2, cells 11/16 eps, struts 3/2 eps,
//     moves 4 eps), and no other chain's chord; the chord and the region between it and the
//     inner elements lie in that box;
//   - each element of the chain is at least 16 eps long, a line or an arc of at most a quarter
//     turn (at most a sweep of pi / 4) that normalisation keeps as it is or makes a line (a flat
//     arc), and no connector; the turn at each joint is at most 10 degrees and that of the inner
//     elements together at most pi / 4. So the inner elements lie in a cone of half-angle pi / 4
//     at each end of the chord, and e_0 and e_m in cones of half-angle pi / 8 pointing away:
//     they meet the chord only at its ends, and leave them apart;
//   - an inner arc has its leftmost or rightmost point, where noding splits it, at least 2 eps
//     from both of its ends, or not on it;
//   - the inner elements lie strictly inside the box of the raw curve, so the box of noding, its
//     eps and its origin are those without chords; the elements and pieces keep their order
//     (a class is of segments whose boxes meet, so an element's class holds only its
//     neighbours), and with them the vertices, the edges outside the chains and their order.
//
// Some outcomes of the steps after noding depend on the order of the edges, which the chords
// change: which far sides vote before a face is covered, the order of C8's rejections, and the
// repairs of extraction. The offset with chords is kept only where none of these arise (every
// face covered by an owner before the far sides vote, or not covered; no doubtful face; no edge
// failing C8; an extraction with no weld, sliver, repair or cut loop), and is otherwise made again
// without chords: the result is the one without chords either way, bit for bit. None arises on the
// sample drawings.

constexpr double kChainPi = 3.14159265358979323846;
constexpr double kChainMargin = 4.0;              // eps: boxes grown by it each, so 8 eps apart
constexpr double kChainMinLength = 16.0;          // eps: the chord of every element of a chain
constexpr double kChainTurn = kChainPi / 4.0;     // the sweep of an element; the turn of the inner ones
constexpr double kChainJoint = kChainPi / 18.0;   // the turn at a joint
constexpr std::int32_t kChainMaxInner = 32;

struct ChainElem {
    Point        a, b;           // its ends (the raw curve's own points)
    double       bulge = 0.0;    // as normalisation leaves it (a flat arc is a line)
    std::int32_t k = -1;         // its raw element
    std::int8_t  extreme = 0;    // an arc: its x-extreme strictly inside it (+1 rightmost, -1 leftmost)
};

struct ChainSeg {
    std::int32_t loop = 0, index = 0;
    double       bulge = 0.0;    // as normalisation leaves it
    double       t0 = 0.0, t1 = 0.0;   // its directions at its start and end
    double       sweep = 0.0;    // |sweep|
    std::int8_t  extreme = 0;
    std::uint8_t member = 0;     // may be an element of a chain
    std::uint8_t inner = 0;      // may be an inner element
};

struct ChainSpan {
    std::int32_t loop, j1, j2;   // the inner elements j1 .. j2 of the loop
    Box          reach, chord;   // the box of the inner elements and that of the chord, grown
};

struct ChainPlan {
    Paths                     loops;   // the raw loops, each chain's inner elements as its chord
    std::vector<ChainElem>    elem;    // the inner elements, chain by chain (ChordChains::first)
    ChordChains               chords;
    std::vector<ChainSeg>     seg;     // scratch of planChains
    std::vector<std::int32_t> segFirst;
    std::vector<Box>          box, sbox, reach;
    std::vector<std::uint8_t> touched, dead;
    std::vector<ChainSpan>    span;
    std::vector<Box>          prefix;  // scratch: the grown boxes of the prefixes of a stretch
    std::vector<std::int32_t> hits;
    BoxTree                   tree, reachTree;
};

ChainPlan& chainPlan()
{
    return perThread<ChainPlan>();
}

double chainWrap(double a)
{
    while (a > kChainPi)
        a -= 2.0 * kChainPi;
    while (a <= -kChainPi)
        a += 2.0 * kChainPi;
    return a;
}

// The chains of the raw curve at the eps eps0 of the call; false if there are none.
bool planChains(const RawCurve& raw, double eps0, ChainPlan& P)
{
    P.elem.clear();
    P.chords.firstTag = static_cast<std::int32_t>(raw.elem.size());
    P.chords.first.assign(1, 0);
    P.chords.seg.clear();
    P.span.clear();
    if (!(eps0 > 0.0))
        return false;
    // The box of noding and its eps (prepareInput: the caller's eps, raised to the floor of the box).
    Box G;
    P.segFirst.assign(1, 0);
    for (const Path& L : raw.loops) {
        if (!L.v.empty())
            extendBox(G, pathBounds(L));
        P.segFirst.push_back(P.segFirst.back() + static_cast<std::int32_t>(segCount(L)));
    }
    if (G.empty() || (G.xmin == G.xmax && G.ymin == G.ymax))
        return false;
    double eps = eps0;
    const double floorEps = minTolerance(G);
    if (!(eps >= floorEps))
        eps = floorEps;
    const std::size_t n = static_cast<std::size_t>(P.segFirst.back());
    if (n < 4)
        return false;
    const double margin = kChainMargin * eps;
    const double flatTurn = std::tan(kChainTurn / 4.0);   // the bulge of the largest sweep
    P.seg.resize(n);
    P.box.resize(n);
    P.sbox.resize(n);
    for (std::size_t l = 0; l < raw.loops.size(); ++l) {
        const Path& L = raw.loops[l];
        const std::size_t m = segCount(L);
        const bool closed = L.closed && m == L.v.size();
        for (std::size_t j = 0; j < m; ++j) {
            const std::size_t s = static_cast<std::size_t>(P.segFirst[l]) + j;
            ChainSeg& c = P.seg[s];
            c = ChainSeg();
            c.loop = static_cast<std::int32_t>(l);
            c.index = static_cast<std::int32_t>(j);
            const camclip::Vertex& v = L.v[j];
            const Point a = v.p, b = L.v[(j + 1) % L.v.size()].p;
            P.sbox[s] = segBounds(a, b, v.bulge);
            P.box[s] = BoxTree::grown(P.sbox[s], margin);
            const std::int32_t k = v.tag.path;
            if (!closed || k < 0 || static_cast<std::size_t>(k) >= raw.elem.size() ||
                raw.elem[static_cast<std::size_t>(k)].kind == RawConnector)
                continue;
            if (!(std::fabs(v.bulge) <= 1.0) || !(dist(a, b) >= kChainMinLength * eps))
                continue;
            // Normalisation: an arc of sagitta below eps is a line, and one above the radius cap
            // (made chords there) is not an element.
            double bu = v.bulge;
            if (bu != 0.0 && arcSagitta(a, b, bu) < eps)
                bu = 0.0;
            std::size_t parts = 0;
            if (bu != 0.0 && aboveRadiusCap(a, b, bu, eps, 0.5 * eps, parts))
                continue;
            if (!(std::fabs(bu) <= flatTurn))
                continue;
            const double th = sweepOfBulge(bu);
            const double phi = std::atan2(b.y - a.y, b.x - a.x);
            c.bulge = bu;
            c.t0 = phi - 0.5 * th;
            c.t1 = phi + 0.5 * th;
            c.sweep = std::fabs(th);
            c.member = 1;
            c.inner = 1;
            // An arc whose directions at both ends point clearly right or clearly left
            // (|cos| >= 1/8, the same sign) has no x-extreme within 2 eps of it: its
            // radius is at least 16 / (2 sin(pi / 8)) > 20 eps, and the extremes are at least
            // asin(1/8) round the circle from its ends.
            const double c0 = std::cos(c.t0), c1 = std::cos(c.t1);
            if (bu != 0.0 && !((c0 >= 0.125 && c1 >= 0.125) || (c0 <= -0.125 && c1 <= -0.125))) {
                Point cc;
                double r = 0.0;
                arcCentre(a, b, bu, cc, r);
                const double a0 = std::atan2(a.y - cc.y, a.x - cc.x);
                for (const int side : {1, -1}) {
                    const Point E = pt(cc.x + side * r, cc.y);
                    if (!(std::fmin(dist(E, a), dist(E, b)) >= 2.0 * eps)) {
                        c.inner = 0;
                        break;
                    }
                    double pos = (side > 0 ? 0.0 : kChainPi) - a0;
                    if (th < 0.0)
                        pos = -pos;
                    pos = std::fmod(pos, 2.0 * kChainPi);
                    if (pos < 0.0)
                        pos += 2.0 * kChainPi;
                    if (pos < std::fabs(th))
                        c.extreme = static_cast<std::int8_t>(side);
                }
            }
        }
    }
    // Clean: no box but its neighbours' within 8 eps of it.
    P.touched.assign(n, 0);
    P.tree.build(P.box);
    P.tree.selfJoin(0.0, [&P](std::int32_t x, std::int32_t y) {
        const ChainSeg& p = P.seg[static_cast<std::size_t>(x)];
        const ChainSeg& q = P.seg[static_cast<std::size_t>(y)];
        if (p.loop == q.loop) {
            const std::int32_t m = P.segFirst[static_cast<std::size_t>(p.loop) + 1] - P.segFirst[static_cast<std::size_t>(p.loop)];
            const std::int32_t d = std::abs(p.index - q.index);
            if (d == 1 || d == m - 1)
                return true;
        }
        P.touched[static_cast<std::size_t>(x)] = P.touched[static_cast<std::size_t>(y)] = 1;
        return true;
    });
    // The chains: in each run of elements whose joints turn little, greedily from its start, each
    // chain's last element the next one's first. A loop is not followed round its start.
    for (std::size_t l = 0; l < raw.loops.size(); ++l) {
        const Path& L = raw.loops[l];
        const std::int32_t f = P.segFirst[l], m = P.segFirst[l + 1] - f;
        auto S = [&P, f](std::int32_t i) -> const ChainSeg& { return P.seg[static_cast<std::size_t>(f + i)]; };
        auto ok = [&P, &S, f](std::int32_t i) { return S(i).member && !P.touched[static_cast<std::size_t>(f + i)]; };
        std::int32_t j = 0;
        while (j < m) {
            if (!ok(j)) {
                ++j;
                continue;
            }
            std::int32_t e = j;
            while (e + 1 < m && ok(e + 1) && std::fabs(chainWrap(S(e + 1).t0 - S(e).t1)) <= kChainJoint)
                ++e;
            std::int32_t g = j;
            while (g + 3 <= e) {
                // The longest stretch of inner elements g + 1 .. i (i + 1 <= e) that keeps the turn,
                // each an inner element, inside the box of the raw curve; then the segments whose
                // boxes meet its box grown, in one query; then the longest prefix g + 1 .. i, at
                // least two elements, whose grown box no segment meets but the elements g .. i + 1.
                P.prefix.clear();
                Box inner;
                double turn = 0.0;
                for (std::int32_t i = g + 1; i + 1 <= e && i - g <= kChainMaxInner; ++i) {
                    if (!S(i).inner)
                        break;
                    turn += S(i).sweep + (i > g + 1 ? std::fabs(chainWrap(S(i).t0 - S(i - 1).t1)) : 0.0);
                    if (!(turn <= kChainTurn))
                        break;
                    extendBox(inner, P.sbox[static_cast<std::size_t>(f + i)]);
                    if (!(inner.xmin > G.xmin && inner.ymin > G.ymin && inner.xmax < G.xmax && inner.ymax < G.ymax))
                        break;
                    P.prefix.push_back(BoxTree::grown(inner, margin));
                }
                std::int32_t last = -1;
                Box kept;
                if (P.prefix.size() >= 2) {
                    P.hits.clear();
                    P.tree.overlaps(P.prefix.back(), [&P](std::int32_t x) {
                        P.hits.push_back(x);
                        return true;
                    });
                    for (std::size_t q = 0; q < P.prefix.size(); ++q) {
                        const std::int32_t i = g + 1 + static_cast<std::int32_t>(q);
                        bool clean = true;
                        for (const std::int32_t x : P.hits) {
                            const ChainSeg& o = P.seg[static_cast<std::size_t>(x)];
                            if (o.loop == static_cast<std::int32_t>(l) && o.index >= g && o.index <= i + 1)
                                continue;
                            if (BoxTree::meet(P.box[static_cast<std::size_t>(x)], P.prefix[q])) {
                                clean = false;
                                break;
                            }
                        }
                        if (!clean)
                            break;
                        if (q >= 1) {
                            last = i;
                            kept = P.prefix[q];
                        }
                    }
                }
                if (last < 0) {
                    ++g;
                    continue;
                }
                ChainSpan sp;
                sp.loop = static_cast<std::int32_t>(l);
                sp.j1 = g + 1;
                sp.j2 = last;
                sp.reach = kept;
                sp.chord = BoxTree::grown(segBounds(L.v[static_cast<std::size_t>(g) + 1].p, L.v[static_cast<std::size_t>(last) + 1].p, 0.0), margin);
                P.span.push_back(sp);
                g = last + 1;
            }
            j = e + 1;
        }
    }
    if (P.span.empty())
        return false;
    // No chord within 8 eps of another chain's box: the later chain is dropped.
    P.reach.resize(P.span.size());
    for (std::size_t i = 0; i < P.span.size(); ++i)
        P.reach[i] = P.span[i].reach;
    P.dead.assign(P.span.size(), 0);
    P.reachTree.build(P.reach);
    for (std::size_t i = 0; i < P.span.size(); ++i)
        P.reachTree.overlaps(P.span[i].chord, [&P, i](std::int32_t x) {
            if (static_cast<std::size_t>(x) != i)
                P.dead[std::max(i, static_cast<std::size_t>(x))] = 1;
            return true;
        });
    // The loops with chords, and the chains.
    P.loops.resize(raw.loops.size());
    std::size_t at = 0;
    for (std::size_t l = 0; l < raw.loops.size(); ++l) {
        const Path& L = raw.loops[l];
        Path& Q = P.loops[l];
        Q.closed = L.closed;
        Q.v.clear();
        for (std::size_t j = 0; j < L.v.size(); ++j) {
            while (at < P.span.size() && (P.dead[at] || (static_cast<std::size_t>(P.span[at].loop) == l &&
                                                         static_cast<std::size_t>(P.span[at].j2) < j)))
                ++at;
            const bool here = at < P.span.size() && static_cast<std::size_t>(P.span[at].loop) == l;
            if (here && j > static_cast<std::size_t>(P.span[at].j1) && j <= static_cast<std::size_t>(P.span[at].j2))
                continue;
            camclip::Vertex v = L.v[j];
            if (here && j == static_cast<std::size_t>(P.span[at].j1)) {
                const ChainSpan& sp = P.span[at];
                for (std::int32_t i = sp.j1; i <= sp.j2; ++i) {
                    const ChainSeg& c = P.seg[static_cast<std::size_t>(P.segFirst[l] + i)];
                    const camclip::Vertex& w = L.v[static_cast<std::size_t>(i)];
                    ChainElem g;
                    g.a = w.p;
                    g.b = L.v[static_cast<std::size_t>(i) + 1].p;
                    g.bulge = c.bulge;
                    g.k = w.tag.path;
                    g.extreme = c.extreme;
                    P.elem.push_back(g);
                    camclip::Vertex s = w;
                    s.bulge = c.bulge;
                    P.chords.seg.push_back(s);
                }
                v.bulge = 0.0;
                v.tag.path = P.chords.firstTag + static_cast<std::int32_t>(P.chords.first.size()) - 1;
                P.chords.first.push_back(static_cast<std::int32_t>(P.elem.size()));
            }
            Q.v.push_back(v);
        }
    }
    if (P.elem.empty())
        return false;
    // The box of noding is unchanged (each chain was made so).
    Box H;
    for (const Path& Q : P.loops)
        if (!Q.v.empty())
            extendBox(H, pathBounds(Q));
    return H.xmin == G.xmin && H.ymin == G.ymin && H.xmax == G.xmax && H.ymax == G.ymax;
}

// Whether the offset may be noded with chords: not while a test switch that changes or counts
// what noding, the topology or the kernel do is on.
bool chainsAllowed(const OffsetTestState& T)
{
    return T.chains && T.failChecks <= 0 && !xKernelTestHooksOn() && !nodingTestHooksOn() && !topologyTestHooksOn();
}

} // namespace

void setOffsetCheckFailForTest(int count) { testState().failChecks = count; }
void setOffsetChainsForTest(bool on) { testState().chains = on; }
const OffsetStats& lastOffsetStats() { return testState().last; }

Region roundOffset(const Region& region, const OffsetSource& src, double delta, double eps,
                   double bias, bool safeSide, OffsetCheck check, Report& rep)
{
    OffsetTestState& T = testState();
    OffsetStats S;
    const int side = delta > 0.0 ? 1 : -1;
    const bool grow = side > 0;
    const double d = std::fabs(delta) + bias;
    // The slack of C8 and of the cover of a connector, in eps: an
    // output segment lies within 3/2 eps of its curve part (9.2), so a curve part at d - 5/2 eps
    // keeps the output at |delta| with safeSide (G4, d = |delta| + 4 eps), and one at d - 3/2 eps
    // keeps it at |delta| - 3 eps without (G6, d = |delta|). An edge on a line is written as the
    // line between its end vertices, each within 11/16 eps of the line (9.2), so the output lies
    // within 11/16 eps of the curve part, and the slack is 13/16 eps more.
    // Without safeSide and with a bias (d = |delta| + eps), the band below d is the bias
    // and 3 eps.
    const double arcSlack = safeSide ? 2.5 : 1.5 + bias / eps;
    const double lineSlack = arcSlack + 13.0 / 16.0;
    auto slackOf = [&](bool lineSupport) { return lineSupport ? lineSlack : arcSlack; };
    auto clock0 = std::chrono::steady_clock::now();
    RawCurve& raw = threadRaw();
    buildRawCurve(src, d, side, eps, true, raw);
    S.raw = raw.stats;
    VoteScratch& V = voteScratch();
    V.rawSeg.resize(raw.elem.size());
    for (std::size_t l = 0; l + 1 < raw.loopFirst.size(); ++l) {
        const std::vector<camclip::Vertex>& L = raw.loops[l].v;
        for (std::size_t i = 0; i < L.size(); ++i)
            V.rawSeg[static_cast<std::size_t>(raw.loopFirst[l]) + i] =
                Seg{L[i].p, L[(i + 1) % L.size()].p, L[i].bulge};
    }
    // The chains (planChains): the first attempt is made with them, and kept where nothing in it
    // depends on the order of the edges; else the offset is made again without them.
    ChainPlan& plan = chainPlan();
    const auto clockPlan = std::chrono::steady_clock::now();
    bool chainPass = chainsAllowed(T) && planChains(raw, eps, plan);
    S.chainSeconds = secondsSince(clockPlan);
    if (chainPass) {
        S.chains = static_cast<int>(plan.chords.first.size()) - 1;
        S.chainElements = static_cast<int>(plan.elem.size());
    }
    const std::int32_t rawCount = static_cast<std::int32_t>(raw.elem.size());
    S.seconds[0] = secondsSince(clock0);

    auto nodingPaths = [](const Paths& loops) {
        std::vector<NodingPath> np(loops.size());
        for (std::size_t i = 0; i < loops.size(); ++i) {
            np[i].path = &loops[i];
            np[i].channel = 0;
            np[i].role = OffsetPiece;
            // The raw curve lies within d of the source, inside the box of the region grown by d,
            // which offset() found inside the domain (grownInDomain), and its eps is the operation's
            // (offsetEps, at least the floor of that box). A raw loop on its own may be smaller than
            // the floor of the domain (a hole that closes, a circle shrunk nearly to nothing), as a
            // loop of a region may: the per-path check of prepareInput is not made.
            np[i].loopOfRegion = true;
        }
        return np;
    };
    const std::vector<NodingPath> np = nodingPaths(raw.loops);
    const std::vector<NodingPath> npChains = chainPass ? nodingPaths(plan.loops) : std::vector<NodingPath>();

    Workspace& ws = threadWorkspace();
    Topology& t = threadTopology();
    struct ChordsOff {
        Workspace& ws;
        ~ChordsOff() { ws.chords = nullptr; }
    } chordsOff{ws};
    rep = Report();
    rep.bias = bias;
    double eps0 = eps;
    Region result;
    bool done = false;
    bool fallback = false;
    int doubtful = 0, rejected = 0;
    for (int attempt = 0; attempt < 4 && !done && !fallback; ++attempt) {
        if (chainPass && attempt > 0) {
            // The attempt with chords gave no result, or one that might not be the result without
            // them: the offset without chords, from its first attempt.
            chainPass = false;
            attempt = 0;
            rep = Report();
            rep.bias = bias;
            eps0 = eps;
            result = Region();
            doubtful = 0;
            rejected = 0;
        }
        bool trouble = false;   // with chords: an outcome that depends on the order of the edges
        clock0 = std::chrono::steady_clock::now();
        if (attempt == 0 || attempt == 2) {
            NodingOptions opt;
            opt.eps = eps0;
            opt.epsScale = attempt == 0 ? 1.0 : 16.0;
            const Status st = node(chainPass ? npChains.data() : np.data(), np.size(), opt, ws);
            if (chainPass && (st != Status::Ok || ws.arr.vertex.empty()))
                continue;
            if (attempt == 0)
                eps0 = ws.stats.eps;
            Report r;
            addToReport(ws.stats, r);
            rep.maxWeld = r.maxWeld;
            rep.chordedArcs = r.chordedArcs;
            rep.droppedSlivers = r.droppedSlivers;
            rep.eps = r.eps;
            if (st == Status::InvalidInput && (ws.stats.kernelErrors > 0 || ws.stats.moveDefects > 0)) {
                ++attempt;
                continue;
            }
            if (st == Status::InvalidInput) {
                rep.status = Status::InvalidInput;
                T.last = S;
                endCall(ws);
                return RegionAccess::adopt(std::vector<Contour>(), ws.stats.eps, Status::InvalidInput);
            }
            if (ws.arr.vertex.empty()) {
                // The whole raw curve is below eps: a shrink leaves nothing. A grow always has a
                // raw curve of length at least 2 pi d > 8 eps; should it not, the fallback.
                T.last = S;
                endCall(ws);
                if (grow) {
                    rep.status = Status::Fallback;
                    return growFallback(src.bounds, d, rep.eps);
                }
                rep.status = Status::Ok;
                return RegionAccess::adopt(std::vector<Contour>(), rep.eps, Status::Ok);
            }
        }
        const double opEps = ws.stats.eps;
        const long long kernelErrors0 = xKernelErrors();
        // With chords: the parts of the inner elements of chain c as the edges of their own pieces
        // have them (edgeCurvePart), two where an arc is split at its x-extreme (the vertex that
        // buildClasses makes there), in order; f(part, lineSupport, end, end, element) returns
        // false to stop. False if it was stopped.
        if (chainPass) {
            V.split.resize(plan.elem.size());
            V.splitMade.assign(plan.elem.size(), 0);
        }
        auto forChainParts = [&](std::int32_t c, auto&& f) {
            const Point o = ws.arr.origin;
            for (std::int32_t i = plan.chords.first[static_cast<std::size_t>(c)];
                 i < plan.chords.first[static_cast<std::size_t>(c) + 1]; ++i) {
                const std::size_t ui = static_cast<std::size_t>(i);
                const ChainElem& g = plan.elem[ui];
                const Point a = sub(g.a, o), b = sub(g.b, o);
                Point v[3];
                int nv = 0;
                v[nv++] = a;
                if (g.extreme != 0) {
                    if (!V.splitMade[ui]) {
                        V.split[ui] = xRoundPoint(XPoint::extreme(XCurve::segment(a, b, g.bulge), g.extreme), opEps);
                        V.splitMade[ui] = 1;
                    }
                    v[nv++] = V.split[ui];
                }
                v[nv++] = b;
                for (int q = 0; q + 1 < nv; ++q)
                    if (!f(curvePart(a, b, g.bulge, v[q], v[q + 1], o), g.bulge == 0.0, add(v[q], o), add(v[q + 1], o), g.k))
                        return false;
            }
            return true;
        };
        bool ok = buildFaces(ws, t);
        if (ok)
            ok = (attempt % 2 == 0) ? labelPropagate(ws, t) : labelRaySums(ws, t);
#ifdef CAMCLIP_PARANOID
        if (ok && attempt % 2 == 0)
            ok = checkSecondLabeller(ws, t) == 0;
#endif
        if (ok && T.failChecks > 0) {
            --T.failChecks;
            ok = false;
        }
        S.seconds[1] += secondsSince(clock0);
        clock0 = std::chrono::steady_clock::now();
        const Arrangement& arr = ws.arr;
        const std::size_t ne = arr.edge.size();
        const std::size_t nc = t.cycleDart.size();
        // The bound of the guarantee itself on the output (G4 with safeSide: |delta|; G6 without:
        // |delta| - 3 eps), raised by the error of one evaluation of a distance.
        const double outputLimit = (safeSide ? d - bias : d - bias - 3.0 * opEps) + opEps / 16.0;
        // C8 on the boundary edges of the selection not checked yet; repeated until no face
        // changes. An edge whose curve part fails the limit but whose output can still keep the
        // bound (its curve part within 3/2 eps, the output's distance from it, of the bound) is
        // put on the pending list and decided on the output itself after extraction;
        // any other failing edge is rejected at once.
        auto coverClearSide = [&](std::size_t e) {
            const std::size_t cl = static_cast<std::size_t>(t.cycleOf[2 * e]);
            const std::size_t cr = static_cast<std::size_t>(t.cycleOf[2 * e + 1]);
            const std::size_t c = grow ? (V.sel[cl] ? cr : cl) : (V.sel[cl] ? cl : cr);
            V.clear[c] = 0;
            V.sel[c] = grow ? 1 : 0;
        };
        // Whether the clear face of edge e may be left out as a sliver: its
        // cycle is the outer boundary of a bounded face, and over the box of that cycle grown by
        // the output's error (3/2 eps) the distance q from the source stays at or below the bound
        // T of G6 (|delta| + 6 eps with safeSide, |delta| + 3 eps without), so that the result
        // need hold no point of it; for a shrink one eps more is allowed, a loop of
        // shrink(R, |delta| + hi eps) left out then holding no point farther than eps from its
        // boundary (a sliver of G12). q is bounded on a grid of cells of side eps / 4: q is
        // 1-Lipschitz, so over a cell q <= q(centre) + eps / (4 sqrt 2), each q(centre) taken
        // exactly over the source segments within reach; no cell may hold a source point. A face
        // whose box needs more than 4,096 cells is not a sliver here.
        auto sliverFace = [&](std::size_t e) {
            const std::size_t cl = static_cast<std::size_t>(t.cycleOf[2 * e]);
            const std::size_t cr = static_cast<std::size_t>(t.cycleOf[2 * e + 1]);
            const std::size_t c = grow ? (V.sel[cl] ? cr : cl) : (V.sel[cl] ? cl : cr);
            const std::int32_t d0 = t.cycleDart[c];
            Box b;
            double area2 = 0.0;
            std::int32_t dart = d0;
            int steps = 0;
            do {
                const std::size_t ed = static_cast<std::size_t>(dart / 2);
                const Edge& E = arr.edge[ed];
                const Point p = add(arr.vertex[static_cast<std::size_t>(dart % 2 == 0 ? E.v0 : E.v1)].p, arr.origin);
                const Point q = add(arr.vertex[static_cast<std::size_t>(dart % 2 == 0 ? E.v1 : E.v0)].p, arr.origin);
                const Seg part = edgeCurvePart(ws, static_cast<std::int32_t>(ed));
                const Box pb = segBounds(part.a, part.b, part.bulge);
                if (b.empty())
                    b = pb;
                b.xmin = std::fmin(b.xmin, std::fmin(pb.xmin, std::fmin(p.x, q.x)));
                b.ymin = std::fmin(b.ymin, std::fmin(pb.ymin, std::fmin(p.y, q.y)));
                b.xmax = std::fmax(b.xmax, std::fmax(pb.xmax, std::fmax(p.x, q.x)));
                b.ymax = std::fmax(b.ymax, std::fmax(pb.ymax, std::fmax(p.y, q.y)));
                // Twice the signed area of the cycle: the chord and the circular segment of the
                // part, taken in the direction of the dart (local coordinates: about the first
                // vertex, in the frame of the arrangement).
                const Point o = arr.vertex[static_cast<std::size_t>(arr.edge[static_cast<std::size_t>(d0 / 2)].v0)].p;
                const Point pl = sub(arr.vertex[static_cast<std::size_t>(dart % 2 == 0 ? E.v0 : E.v1)].p, o);
                const Point ql = sub(arr.vertex[static_cast<std::size_t>(dart % 2 == 0 ? E.v1 : E.v0)].p, o);
                area2 += pl.x * ql.y - ql.x * pl.y;
                if (part.bulge != 0.0) {
                    const double ga = std::hypot(part.a.x - p.x, part.a.y - p.y);
                    const double gb = std::hypot(part.a.x - q.x, part.a.y - q.y);
                    const double bu = ga <= gb ? part.bulge : -part.bulge;
                    const double th = 4.0 * std::atan(std::fabs(bu));
                    const double chord = std::hypot(part.b.x - part.a.x, part.b.y - part.a.y);
                    const double r = chord / (2.0 * std::sin(th / 2.0));
                    area2 += (bu > 0.0 ? 1.0 : -1.0) * r * r * (th - std::sin(th));
                }
                dart = t.next[static_cast<std::size_t>(dart)];
            } while (dart != d0 && ++steps < (1 << 20));
            if (dart != d0 || !(area2 > 0.0) || b.empty())
                return false;
            const double h = opEps / 4.0;
            b = BoxTree::grown(b, 1.5 * opEps);
            const double nx = std::ceil((b.xmax - b.xmin) / h), ny = std::ceil((b.ymax - b.ymin) / h);
            if (!(nx * ny <= 4096.0))
                return false;
            const double T = (d - bias) + (safeSide ? 6.0 : 3.0) * opEps + (grow ? 0.0 : opEps);
            const double slack = h * 0.70710678118654757 + opEps / 16.0;
            const int ix = static_cast<int>(std::fmax(nx, 1.0)), iy = static_cast<int>(std::fmax(ny, 1.0));
            for (int i = 0; i < ix; ++i)
                for (int j = 0; j < iy; ++j) {
                    const Point m = pt(b.xmin + (i + 0.5) * h, b.ymin + (j + 0.5) * h);
                    ++S.checkQueries;
                    // At most T, and no source point in the box (a loop of the shrunk set left
                    // out then has no hole, for the measure of G12).
                    const double q = sourcePointDistance(src, m, T + opEps);
                    if (!(q + slack <= T) || !(q > slack))
                        return false;
                }
            return true;
        };
        // Leaves out the clear face of edge e that fails C8 where it is a sliver (sliverFace);
        // else the edge is rejected.
        auto failEdge = [&](std::size_t e) {
            if (sliverFace(e))
                ++S.sliverFaces;
            else
                ++rejected;
            coverClearSide(e);
        };
        auto runC8 = [&]() {
            auto checkLimitOf = [&](bool lineSupport) { return d - slackOf(lineSupport) * opEps; };
            bool changed = true;
            while (changed) {
                changed = false;
                for (std::size_t e = 0; e < ne; ++e) {
                    if (!liveEdge(arr.edge[e]) || V.checked[e])
                        continue;
                    const std::size_t cl = static_cast<std::size_t>(t.cycleOf[2 * e]);
                    const std::size_t cr = static_cast<std::size_t>(t.cycleOf[2 * e + 1]);
                    if (V.sel[cl] == V.sel[cr])
                        continue;
                    V.checked[e] = 1;
                    if (chainPass && V.edgeChain[e] >= 0) {
                        // A chord: C8 on the parts of its inner elements, as on their own edges
                        // (each with its own hint, as the edge's is its only owner's; a vertex
                        // once: the answer does not depend on the hint). The chord's ends are
                        // vertices of the arrangement, the others the chain's own.
                        bool first = true;
                        const bool passes = forChainParts(V.edgeChain[e], [&](const Seg& part, bool line, Point v0, Point v1,
                                                                              std::int32_t k) {
                            const std::int32_t hint = raw.elem[static_cast<std::size_t>(k)].item;
                            if (check == OffsetCheck::Exact) {
                                ++S.checkQueries;
                                return !(sourceDistance(src, part, d) < checkLimitOf(line));
                            }
                            for (const Point p : {v0, v1}) {
                                if (!first && p.x == v0.x && p.y == v0.y)
                                    continue;      // the end of the part before
                                ++S.checkQueries;
                                if (sourceCloser(src, p, checkLimitOf(true), hint))
                                    return false;
                            }
                            first = false;
                            const double len = segLength(part.a, part.b, part.bulge);
                            const double k2 = std::ceil(len / (d / 2.0));
                            const int steps = k2 > 1.0 ? static_cast<int>(std::fmin(k2, 1e6)) : 1;
                            for (int j = 1; j < steps; ++j) {
                                ++S.checkQueries;
                                if (sourceCloser(src, pointOnSeg(part.a, part.b, part.bulge, static_cast<double>(j) / steps),
                                                 checkLimitOf(line), hint))
                                    return false;
                            }
                            return true;
                        });
                        if (!passes)
                            trouble = true;
                        continue;
                    }
                    bool lineSupport = false;
                    const Seg part = edgeCurvePart(ws, static_cast<std::int32_t>(e), &lineSupport);
                    const double checkLimit = checkLimitOf(lineSupport);
                    bool fails = false;
                    double exact = -1.0;
                    if (check == OffsetCheck::Exact) {
                        ++S.checkQueries;
                        exact = sourceDistance(src, part, d);
                        fails = exact < checkLimit;
                    } else {
                        // The two end vertices, each once (they are the result's vertices
                        // themselves, written without the error of a curve part, so the
                        // limit of an edge on a line holds them to G4 and G6: 9.2), and points
                        // at most d / 2 apart between them; the middle was tested by the vote.
                        for (const std::int32_t v : {arr.edge[e].v0, arr.edge[e].v1}) {
                            if (fails || V.vertexPassed[static_cast<std::size_t>(v)])
                                continue;
                            ++S.checkQueries;
                            fails = sourceCloser(src, add(arr.vertex[static_cast<std::size_t>(v)].p, arr.origin),
                                                 checkLimitOf(true), V.edgeHint[e]);
                            if (!fails)
                                V.vertexPassed[static_cast<std::size_t>(v)] = 1;
                        }
                        const double len = segLength(part.a, part.b, part.bulge);
                        const double k = std::ceil(len / (d / 2.0));
                        const int steps = k > 1.0 ? static_cast<int>(std::fmin(k, 1e6)) : 1;
                        for (int j = 1; j < steps && !fails; ++j) {
                            const Point p = pointOnSeg(part.a, part.b, part.bulge,
                                                       static_cast<double>(j) / steps);
                            ++S.checkQueries;
                            fails = sourceCloser(src, p, checkLimit, V.edgeHint[e]);
                        }
                        if (fails) {
                            // Only the comparison below is made of it.
                            ++S.checkQueries;
                            exact = sourceSegCloser(src, part, d, outputLimit - 1.5 * opEps, V.edgeHint[e])
                                        ? -1.0
                                        : INFINITY;
                        }
                    }
                    if (!fails)
                        continue;
                    if (chainPass) {
                        trouble = true;
                        continue;
                    }
                    if (exact >= outputLimit - 1.5 * opEps) {
                        V.pending.push_back(static_cast<std::int32_t>(e));
                        continue;
                    }
                    failEdge(e);
                    changed = true;
                }
            }
        };
        // The pending edges measured on the output: every output segment within reach of the
        // edge's curve part (the output lies within 3/2 eps of it) must keep outputLimit from the
        // source, exactly. Returns whether an edge was rejected.
        auto measurePending = [&](const Region& out) {
            bool any = false;
            for (const std::int32_t e : V.pending) {
                const std::size_t ue = static_cast<std::size_t>(e);
                const std::size_t cl = static_cast<std::size_t>(t.cycleOf[2 * ue]);
                const std::size_t cr = static_cast<std::size_t>(t.cycleOf[2 * ue + 1]);
                if (!liveEdge(arr.edge[ue]) || V.sel[cl] == V.sel[cr])
                    continue;
                const Seg part = edgeCurvePart(ws, e);
                const Box reach = BoxTree::grown(segBounds(part.a, part.b, part.bulge), 4.0 * opEps);
                bool fails = false;
                for (const Contour& c : out.contours()) {
                    const std::size_t n = segCount(c.path);
                    for (std::size_t i = 0; i < n && !fails; ++i) {
                        const Seg s = segOf(c.path, i);
                        const Box b = segBounds(s.a, s.b, s.bulge);
                        if (b.xmin > reach.xmax || b.xmax < reach.xmin || b.ymin > reach.ymax || b.ymax < reach.ymin)
                            continue;
                        ++S.outputMeasures;
                        fails = sourceSegCloser(src, s, d, outputLimit, -1);
                    }
                    if (fails)
                        break;
                }
                if (!fails)
                    continue;
                failEdge(ue);
                any = true;
            }
            return any;
        };
        doubtful = 0;
        rejected = 0;
        if (ok) {
            // Step 4: the votes.
            V.covered.assign(nc, 0);
            V.clearVote.assign(nc, 0);
            V.edgeCover.assign(ne, 0);
            V.edgeStrong.assign(ne, 0);
            V.edgeHint.assign(ne, -1);
            V.clearAt.assign(nc, Point());
            V.clearVotes.clear();
            V.farFirst.assign(ne + 1, 0);
            V.farOwner.clear();
            if (chainPass) {
                V.edgeChain.assign(ne, -1);
                V.chainEdge.assign(plan.chords.first.size() - 1, -1);
            }
            int edges = 0;
            // The part of raw element k that edge e stands for: the drawing where k is the
            // edge's representative, else k's own curve part.
            auto ownPart = [&](std::size_t e, std::int32_t k, bool* lineSupport) {
                if (edgeCarrier(ws, static_cast<std::int32_t>(e)) == k)
                    return edgeCurvePart(ws, static_cast<std::int32_t>(e), lineSupport);
                *lineSupport = V.rawSeg[static_cast<std::size_t>(k)].bulge == 0.0;
                return ownerCurvePart(ws, static_cast<std::int32_t>(e), V.rawSeg[static_cast<std::size_t>(k)]);
            };
            auto middleOf = [](const Seg& part) {
                return part.bulge == 0.0 ? mul(add(part.a, part.b), 0.5) : arcApex(part.a, part.b, part.bulge);
            };
            // Whether offset piece or join k of edge e is valid there: the middle of its own part
            // keeps the limit of C8 from the source.
            Point lastMiddle;
            auto ownValid = [&](std::size_t e, std::int32_t k) {
                bool lineSupport = false;
                const Seg part = ownPart(e, k, &lineSupport);
                lastMiddle = middleOf(part);
                return !sourceCloser(src, lastMiddle, d - slackOf(lineSupport) * ws.stats.eps,
                                     raw.elem[static_cast<std::size_t>(k)].item);
            };
            for (std::size_t e = 0; e < ne; ++e) {
                const Edge& E = arr.edge[e];
                V.farFirst[e] = static_cast<std::int32_t>(V.farOwner.size());
                if (!liveEdge(E))
                    continue;
                ++edges;
                std::uint8_t cover = 0;
                if (chainPass) {
                    // A chord: its one owner stands for the inner elements of its chain, which run
                    // along it as it does. Each covers the side its source lies on, unmatched; the
                    // far side is voted on below from their own parts.
                    std::int32_t chain = -1, owners = 0;
                    for (std::int32_t o = E.owner; o >= 0; o = arr.owner[static_cast<std::size_t>(o)].next) {
                        ++owners;
                        const std::int32_t c = plan.chords.chainOf(arr.owner[static_cast<std::size_t>(o)].tag);
                        if (c >= 0)
                            chain = c;
                    }
                    if (chain >= 0) {
                        if (owners != 1 || V.chainEdge[static_cast<std::size_t>(chain)] >= 0) {
                            trouble = true;
                            continue;
                        }
                        V.chainEdge[static_cast<std::size_t>(chain)] = static_cast<std::int32_t>(e);
                        V.edgeChain[e] = chain;
                        const bool nearLeft = (arr.owner[static_cast<std::size_t>(E.owner)].dir > 0) == grow;
                        cover = nearLeft ? 1 : 2;
                        const std::int32_t first = plan.elem[static_cast<std::size_t>(plan.chords.first[static_cast<std::size_t>(chain)])].k;
                        V.edgeHint[e] = raw.elem[static_cast<std::size_t>(first)].item;
                        V.edgeStrong[e] = 1;
                        V.farOwner.push_back(rawCount + chain);
                        V.edgeCover[e] = cover;
                        V.covered[static_cast<std::size_t>(t.cycleOf[2 * e + (cover == 1 ? 0 : 1)])] = 1;
                        continue;
                    }
                }
                // The owners that are raw elements, with whether each is matched: the drawing of
                // the raw curve that runs along the edge and back, one element both ways or two
                // neighbouring elements one each way (a hair of the noding at the end of an
                // element or at the joint of two: the drawing goes out to a vertex within rho and
                // back). Neighbours include two elements with at most eps of drawing between them
                // in the loop (a join of no length between two offset pieces;
                // matched only side by side, such a hair would take a whole hole of a band with it). Such a pair adds nothing to the winding number across the edge, and
                // neither element is the offset of its source along the edge: the pair votes for
                // neither side (for one element, for two).
                V.own.clear();
                for (std::int32_t o = E.owner; o >= 0; o = arr.owner[static_cast<std::size_t>(o)].next) {
                    const Owner& O = arr.owner[static_cast<std::size_t>(o)];
                    if (O.role == Strut)
                        continue;
                    const std::int32_t k = O.tag.path;
                    if (k < 0 || static_cast<std::size_t>(k) >= raw.elem.size()) {
                        cover = 3;          // not a raw element (never): covered both ways
                        continue;
                    }
                    if (V.edgeHint[e] < 0)
                        V.edgeHint[e] = raw.elem[static_cast<std::size_t>(k)].item;
                    V.own.push_back(OwnerVote{k, O.dir, 0});
                }
                for (std::size_t i = 0; i < V.own.size(); ++i) {
                    if (V.own[i].matched)
                        continue;
                    // One element both ways first, then a neighbour.
                    std::size_t best = V.own.size();
                    for (std::size_t j = 0; j < V.own.size(); ++j) {
                        if (j == i || V.own[j].matched || V.own[j].dir != -V.own[i].dir)
                            continue;
                        if (V.own[j].k == V.own[i].k) {
                            best = j;
                            break;
                        }
                        if (best == V.own.size() && rawNeighbours(raw, V.own[i].k, V.own[j].k, ws.stats.eps))
                            best = j;
                    }
                    if (best < V.own.size()) {
                        V.own[i].matched = 1;
                        V.own[best].matched = 1;
                    }
                }
                bool connectorCovers = false;
                for (const OwnerVote& w : V.own) {
                    const RawElem& R = raw.elem[static_cast<std::size_t>(w.k)];
                    if (R.kind == RawConnector) {
                        // A connector covers both of its sides where its curve part comes closer
                        // to the source than the limit of C8 (where C8 would reject it as a boundary
                        // edge); one that keeps the limit from the source (its chord within
                        // eps of the circle of radius d, as at a concave joint whose two pieces
                        // merge in the noding: a d of a few eps, or a small turn) votes for
                        // neither side, and its sides are judged by the other owners or as far
                        // sides. This vote measures the edge itself, so a
                        // connector that is matched makes it too.
                        if (cover == 3 || connectorCovers)
                            continue;
                        bool lineSupport = false;
                        const Seg part = ownPart(e, w.k, &lineSupport);
                        ++S.voteQueries;
                        if (sourceSegCloser(src, part, d, d - slackOf(lineSupport) * ws.stats.eps,
                                            raw.elem[static_cast<std::size_t>(w.k)].item))
                            connectorCovers = true;
                        continue;
                    }
                    if (w.matched)
                        continue;
                    const bool nearLeft = (w.dir > 0) == grow;
                    cover = static_cast<std::uint8_t>(cover | (nearLeft ? 1 : 2));
                    V.edgeStrong[e] = 1;
                    V.farOwner.push_back(w.k);
                }
                if (connectorCovers && cover != 3) {
                    // A covering connector covers each side of the edge that is not the far side
                    // of a valid offset piece or join on it. Where a valid owner's far side is
                    // that side, the connector's own curve lies within the move radius of that
                    // owner's (both are within it of the drawing), so it is closer
                    // than the limit by no more than the noise of the noding: the two disagree
                    // inside the noise, and the side is left to the far-side votes, which test
                    // the owners themselves. Covered both ways it took a whole clear face with
                    // it: a loop of radius 3.5e5 eps lost with Status::Ok at a contact of two
                    // tangent discs.
                    for (const std::uint8_t b : {std::uint8_t(1), std::uint8_t(2)}) {
                        if (cover & b)
                            continue;
                        bool validFar = false;
                        for (const OwnerVote& w : V.own) {
                            if (w.matched || raw.elem[static_cast<std::size_t>(w.k)].kind == RawConnector)
                                continue;
                            const bool nearLeft = (w.dir > 0) == grow;
                            if ((nearLeft ? 2 : 1) != b)
                                continue;
                            ++S.voteQueries;
                            if (ownValid(e, w.k)) {
                                validFar = true;
                                break;
                            }
                        }
                        if (!validFar)
                            cover = static_cast<std::uint8_t>(cover | b);
                    }
                }
                V.edgeCover[e] = cover;
                if (cover & 1)
                    V.covered[static_cast<std::size_t>(t.cycleOf[2 * e])] = 1;
                if (cover & 2)
                    V.covered[static_cast<std::size_t>(t.cycleOf[2 * e + 1])] = 1;
            }
            V.farFirst[ne] = static_cast<std::int32_t>(V.farOwner.size());
            if (chainPass)
                for (const std::int32_t e : V.chainEdge)
                    trouble = trouble || e < 0;     // a chord that is not one live edge
            S.edges = edges;
            S.cycles = static_cast<int>(nc);
            // C8 at the limit of the guarantee (slackOf above), per edge.
            auto checkLimitOf = [&](bool lineSupport) { return d - slackOf(lineSupport) * opEps; };
            for (std::size_t e = 0; e < ne; ++e) {
                if (!liveEdge(arr.edge[e]) || V.edgeCover[e] == 3)
                    continue;
                for (int s = 0; s < 2; ++s) {
                    if (V.edgeCover[e] & (s == 0 ? 1 : 2))
                        continue;
                    const std::size_t c = static_cast<std::size_t>(t.cycleOf[2 * e + static_cast<std::size_t>(s)]);
                    if (V.covered[c])
                        continue;
                    // The far side of the edge is that of each of its unmatched offset pieces and
                    // joins (fact 3): it is clear where one of them is valid, the middle of its
                    // own curve part keeping the limit of C8 from the source, and covered where
                    // none is. Each owner is measured on its own curve, not on the drawing: the
                    // drawing is the representative's curve, and a contributor that is not the
                    // representative lies up to the move radius from it, so at a
                    // contact the border piece can be merged onto a join that is covered there by
                    // more than the limit.
                    // At the limit of C8, not d - eps: an edge on the true boundary can come
                    // closer than d by the noding's error (a sliver at a nearly flat concave
                    // joint, collapsed onto one edge: 1.003 eps on a dense sample drawing at 1/16 in),
                    // and a clear face is one whose boundary keeps the
                    // limit of the guarantee, which C8 then checks along every boundary edge.
                    const std::int32_t f0 = V.farFirst[e], f1 = V.farFirst[e + 1];
                    if (f0 == f1) {
                        // No offset piece or join on the edge (connectors that do not cover it, or
                        // the hairs of rule 1): such an edge is not on the border of a clear face
                        // beyond the size of eps, whose border lies on offset pieces and joins
                        // (fact 1); it casts no clear vote, and a covered
                        // one where the drawing is closer than the limit.
                        bool lineSupport = false;
                        const Seg part = edgeCurvePart(ws, static_cast<std::int32_t>(e), &lineSupport);
                        ++S.voteQueries;
                        if (sourceCloser(src, middleOf(part), checkLimitOf(lineSupport), V.edgeHint[e])) {
                            V.covered[c] = 1;
                            trouble = trouble || chainPass;
                        }
                        continue;
                    }
                    if (V.farOwner[static_cast<std::size_t>(f0)] >= rawCount) {
                        // A chord: the far side of each part of its inner elements, as their own
                        // edges vote (ownValid, each the representative of its edge).
                        const std::int32_t chain = V.farOwner[static_cast<std::size_t>(f0)] - rawCount;
                        V.middles.clear();
                        const bool valid = forChainParts(chain, [&](const Seg& part, bool line, Point, Point, std::int32_t k) {
                            ++S.voteQueries;
                            const Point mid = middleOf(part);
                            if (sourceCloser(src, mid, d - slackOf(line) * ws.stats.eps, raw.elem[static_cast<std::size_t>(k)].item))
                                return false;
                            V.middles.push_back(mid);
                            return true;
                        });
                        if (!valid) {
                            V.covered[c] = 1;
                            trouble = true;
                            continue;
                        }
                        for (const Point mid : V.middles) {
                            if (!V.clearVote[c])
                                V.clearAt[c] = mid;
                            V.clearVote[c] = 1;
                            V.clearVotes.push_back(ClearVote{static_cast<std::int32_t>(c), mid});
                        }
                        continue;
                    }
                    bool clearHere = false;
                    Point m;
                    for (std::int32_t f = f0; f < f1 && !clearHere; ++f) {
                        ++S.voteQueries;
                        clearHere = ownValid(e, V.farOwner[static_cast<std::size_t>(f)]);
                        m = lastMiddle;
                    }
                    if (!clearHere) {
                        V.covered[c] = 1;
                        trouble = trouble || chainPass;
                        continue;
                    }
                    if (!V.clearVote[c])
                        V.clearAt[c] = m;
                    V.clearVote[c] = 1;
                    V.clearVotes.push_back(ClearVote{static_cast<std::int32_t>(c), m});
                }
            }
            // C6 and C7: the clear cycles.
            const std::int32_t expected = grow ? 0 : 1;
            V.clear.assign(nc, 0);
            V.sel.assign(nc, 0);
            for (std::size_t c = 0; c < nc; ++c) {
                const bool clearVote = V.clearVote[c] != 0, coveredVote = V.covered[c] != 0;
                const bool windingOk = t.label[2 * c] == expected;
                // Only a decisive clear vote, at a point no closer to the source than d - eps / 4
                // (an owner valid there: its own curve is at d from its own source to the error of
                // its construction, eps / 16, and no closer to the rest), can contradict a covered
                // vote or the winding number. A clear vote between the limit of C8 and d - eps / 4
                // is inside the noise of the noding (two offsets that pass each other by a few eps,
                // as a slot shrunk by half its width and an eps); with it
                // the face is covered without doubt.
                auto decisive = [&](Point m) { return !sourceCloser(src, m, d - opEps / 4.0, -1); };
                // The side of the source at a vote point: an open source (openoffset) has winding
                // number 0 everywhere, so a point off it is outside.
                auto sourceSide = [&](Point m) { return src.open ? Location::Outside : locate(region, m, opEps); };
                if (clearVote && coveredVote) {
                    // A clear point is outside the region for a grow and inside it for a shrink,
                    // and farther than d from its boundary; a point on the other side
                    // is covered at any distance. The query of a far side measures the distance
                    // only, and a far side can lie on the other side of the region where the
                    // region is thinner than the slack of C8 (a hole that touches the outer loop:
                    // the far side of the hole's offset beyond the point of contact). Where every
                    // clear vote of the cycle is on the other side, the votes agree: the cycle is
                    // covered. It is doubtful where a decisive clear vote on the expected side
                    // meets a covered vote.
                    // A point on the boundary within opEps counts as on the expected side.
                    const Location other = grow ? Location::Inside : Location::Outside;
                    bool expectedSide = false;
                    for (const ClearVote& cv : V.clearVotes) {
                        if (cv.cycle == static_cast<std::int32_t>(c) && sourceSide(cv.m) != other &&
                            decisive(cv.m)) {
                            expectedSide = true;
                            break;
                        }
                    }
                    if (expectedSide)
                        ++doubtful;
                } else if (clearVote && !windingOk) {
                    // A clear face (no source point within the limit of C8 at its vote point m)
                    // whose winding number is not the expected one is consistent where the
                    // source itself has that winding number at m: a point at least the limit
                    // from the source on the side of the region the label says (a source
                    // thinner than the slack of C8). The face is covered
                    // either way; it is doubtful only where a decisive vote disagrees.
                    bool disagrees = false;
                    for (const ClearVote& cv : V.clearVotes) {
                        if (cv.cycle != static_cast<std::int32_t>(c))
                            continue;
                        const Location loc = sourceSide(cv.m);
                        const bool agrees = loc != Location::OnBoundary &&
                                            t.label[2 * c] == (loc == Location::Inside ? 1 : 0);
                        if (!agrees && decisive(cv.m)) {
                            disagrees = true;
                            break;
                        }
                    }
                    if (disagrees)
                        ++doubtful;
                }
                V.clear[c] = clearVote && !coveredVote && windingOk ? 1 : 0;
                V.sel[c] = static_cast<std::uint8_t>(grow ? !V.clear[c] : V.clear[c]);
                if (V.clear[c])
                    ++S.clearFaces;
                else
                    ++S.coveredFaces;
            }
            // Step 6, C8, on the boundary edges of the selection.
            V.pending.clear();
            if (check != OffsetCheck::None) {
                V.checked.assign(ne, 0);
                V.vertexPassed.assign(arr.vertex.size(), 0);
                runC8();
            }
            if (chainPass && (trouble || doubtful > 0))
                ok = false;
        }
        S.seconds[2] += secondsSince(clock0);
        clock0 = std::chrono::steady_clock::now();
        if (ok) {
            storeFaces(ws, t);
            CycleSelect cs;
            cs.base = t.label.data();
            cs.sel = V.sel.data();
            const TopologyStats t0 = t.stats;
            if (chainPass)
                ws.chords = &plan.chords;
            for (;;) {
                const Status st = (attempt == 0 && doubtful == 0 && rejected == 0) ? Status::Ok : Status::Repaired;
                ok = extractRegion(ws, t, selectCycle, &cs, st, result);
                if (!ok || V.pending.empty() || !measurePending(result))
                    break;
                runC8();
            }
            ws.chords = nullptr;
            if (chainPass && ok &&
                (t.stats.outputWelds != t0.outputWelds || t.stats.droppedSlivers != t0.droppedSlivers ||
                 t.stats.i1Rounds != t0.i1Rounds || t.stats.i1LoopSplits != t0.i1LoopSplits ||
                 t.stats.cutLoops != t0.cutLoops || t.stats.c5 != t0.c5)) {
                // A weld, a sliver, a repair or a loop cut: their order is that of the loops.
                ok = false;
                result = Region();
            }
            if (!ok && rejected > 0 && grow && !chainPass) {
                // A grow whose unbounded face had to be covered: no safe
                // side inside the arrangement.
                fallback = true;
            }
        }
        // A grow of a region that is not empty is never empty (P10): an empty result means a
        // covered vote reached the unbounded face, and the attempt fails.
        if (ok && grow && result.empty() && !src.seg.empty()) {
            ok = false;
            ++S.emptyGrows;
        }
        if (ok && xKernelErrors() != kernelErrors0) {
            ok = false;
            result = Region();
        }
        S.seconds[3] += secondsSince(clock0);
        if (ok) {
            done = true;
            S.chainsKept = chainPass;
            rep.attempt = attempt;
            rep.fanTies = ws.stats.fanTies;
            rep.droppedSlivers += t.stats.droppedSlivers + S.sliverFaces;
            rep.doubtfulFaces = doubtful;
            rep.rejectedEdges = rejected;
            rep.status = (attempt == 0 && doubtful == 0 && rejected == 0) ? Status::Ok : Status::Repaired;
            rep.eps = opEps;
        }
    }
    S.doubtfulFaces = doubtful;
    S.rejectedEdges = rejected;
    S.attempt = rep.attempt;
    if (!done) {
        rep.status = Status::Fallback;
        rep.attempt = 3;
        rep.eps = eps0;
        S.attempt = 3;
        T.last = S;
        if (t.bytes() > workspaceLimit)
            t.release();
        endCall(ws);
        if (grow)
            return growFallback(src.bounds, d, eps0);
        return RegionAccess::adopt(std::vector<Contour>(), eps0, Status::Fallback);
    }
    // The tags of the raw elements back to the source's (kind Offset or Join).
    for (Contour& c : RegionAccess::contours(result))
        for (camclip::Vertex& v : c.path.v) {
            const std::int32_t k = v.tag.path;
            if (k < 0 || static_cast<std::size_t>(k) >= raw.elem.size())
                continue;
            const RawElem& R = raw.elem[static_cast<std::size_t>(k)];
            Tag tag = R.item >= 0 ? src.tag[static_cast<std::size_t>(R.item)] : Tag();
            const bool cap = R.kind == RawJoin && R.item >= 0 && !src.capEnd.empty() &&
                             src.capEnd[static_cast<std::size_t>(R.item)] != 0;
            tag.kind = cap ? SegKind::Cap
                           : R.kind == RawJoin ? SegKind::Join : R.kind == RawOffset ? SegKind::Offset : SegKind::Generated;
            tag.flags = v.tag.flags;
            v.tag = tag;
        }
    // The two halves of a full circle came from two raw elements, so extraction saw two tags and
    // kept the circle's two vertices; with the source's tags back the halves may carry one tag,
    // and the form of 3.4 splits such a circle at its leftmost and rightmost points. Without
    // this the stored loops were not the ones any later assemble of them gives (G14 in O10 of
    // t_offset).
    {
        bool unsplit = false;
        for (const Contour& c : RegionAccess::contours(result))
            unsplit = unsplit || isUnsplitCircle(c.path);
        if (unsplit)
            RegionAccess::finish(result);
    }
    RegionAccess::setTolerance(result, rep.eps);
    RegionAccess::setStatus(result, rep.status);
    T.last = S;
    if (t.bytes() > workspaceLimit)
        t.release();
    endCall(ws);
    return result;
}

} // namespace detail
} // namespace camclip
