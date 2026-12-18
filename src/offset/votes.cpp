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
#include <vector>

#include "arr/topology.h"
#include "camclip/query.h"
#include "core/pathops.h"
#include "core/region_access.h"
#include "geom/primdist.h"
#include "offset/offset_impl.h"

#include "core/threadstate.h"

namespace camclip {
namespace detail {

namespace {

struct OffsetTestState {
    int failChecks = -1;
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
    const Point jb = arr.vertex[static_cast<std::size_t>(E.v0)].p;
    const Point ja = arr.vertex[static_cast<std::size_t>(E.v1)].p;
    const double tb = closestOnSeg(xs.a, xs.b, xs.bulge, jb).t;
    const double ta = closestOnSeg(xs.a, xs.b, xs.bulge, ja).t;
    const double lo = std::fmin(tb, ta), hi = std::fmax(tb, ta);
    Seg s;
    s.a = add(pointOnSeg(xs.a, xs.b, xs.bulge, lo), arr.origin);
    s.b = add(pointOnSeg(xs.a, xs.b, xs.bulge, hi), arr.origin);
    s.bulge = (xs.bulge == 0.0 || hi <= lo) ? 0.0 : partBulge(xs.bulge, hi - lo);
    if (same(s.a, s.b))
        s.bulge = 0.0;
    return s;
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
};

VoteScratch& voteScratch()
{
    return perThread<VoteScratch>();
}

} // namespace

void setOffsetCheckFailForTest(int count) { testState().failChecks = count; }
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
    S.seconds[0] = secondsSince(clock0);

    std::vector<NodingPath> np(raw.loops.size());
    for (std::size_t i = 0; i < raw.loops.size(); ++i) {
        np[i].path = &raw.loops[i];
        np[i].channel = 0;
        np[i].role = OffsetPiece;
        // The raw curve lies within d of the source, inside the box of the region grown by d,
        // which offset() found inside the domain (grownInDomain), and its eps is the operation's
        // (offsetEps, at least the floor of that box). A raw loop on its own may be smaller than
        // the floor of the domain (a hole that closes, a circle shrunk nearly to nothing), as a
        // loop of a region may: the per-path check of prepareInput is not made.
        np[i].loopOfRegion = true;
    }

    Workspace& ws = threadWorkspace();
    Topology& t = threadTopology();
    rep = Report();
    rep.bias = bias;
    double eps0 = eps;
    Region result;
    bool done = false;
    bool fallback = false;
    int doubtful = 0, rejected = 0;
    for (int attempt = 0; attempt < 4 && !done && !fallback; ++attempt) {
        clock0 = std::chrono::steady_clock::now();
        if (attempt == 0 || attempt == 2) {
            NodingOptions opt;
            opt.eps = eps0;
            opt.epsScale = attempt == 0 ? 1.0 : 16.0;
            const Status st = node(np.data(), np.size(), opt, ws);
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
                        if (sourceCloser(src, middleOf(part), checkLimitOf(lineSupport), V.edgeHint[e]))
                            V.covered[c] = 1;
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
        }
        S.seconds[2] += secondsSince(clock0);
        clock0 = std::chrono::steady_clock::now();
        if (ok) {
            storeFaces(ws, t);
            CycleSelect cs;
            cs.base = t.label.data();
            cs.sel = V.sel.data();
            for (;;) {
                const Status st = (attempt == 0 && doubtful == 0 && rejected == 0) ? Status::Ok : Status::Repaired;
                ok = extractRegion(ws, t, selectCycle, &cs, st, result);
                if (!ok || V.pending.empty() || !measurePending(result))
                    break;
                runC8();
            }
            if (!ok && rejected > 0 && grow) {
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
