// CamClip v1. SPDX-License-Identifier: MIT
//
// Gate G4 of the noding method: node (arr/noding.h, steps 1 to 15; the moves delete and change no
// drawing, so every check of G4 holds after them) against the contract K1 to K12, decided by the
// exact drawing oracle (drawing_oracle.h, on namespace xo of planarity_oracle.h; it shares no code
// with the kernel). G4.1 to G4.7 check the planarity of the exact drawings, without a blind
// zone.
//
// Every guarantee has a numbered check that prints its worst case:
//
//   G4.1   (K1) primitives of two different live edges with a common point other than a common
//          end vertex (two spokes at one vertex: on one ray), drawings that are not simple paths,
//          joints of two edges at one point. All pairs where a run has fewer than 2,000
//          primitives; else the pairs whose certain boxes meet (a box holds its primitive for
//          certain, an arc part's box its extreme in y): 0
//   G4.2   (K2, K3) v0 = v1, a joint off its piece or b after a, a piece off one half of its
//          circle, the oracle's number of primitives not the code's (edgePrims): 0
//   G4.3   (K4) joints where the spoke and the curve part leave on one ray: 0
//   G4.4   (K5) two ends of one fan on one ray (the oracle's order; and NodingStats::fanTies of
//          computeRotation): 0;  G4.4b fans whose order differs from computeRotation's: 0
//   G4.5   (Theorem 3) components of the live edges with V - E + F != 2 (faces traced on the
//          rotation): 0
//   G4.6   (K6) a vertex closer than 1/4 - 2^-48 eps to a drawing that does not end at it
//          (exact): 0; G4.6b the least such distance measured, in eps   >= 1/4 - 2^-48
//   G4.7   (K10, N5.3a) an end vertex from its joint, which lies on the edge's piece, in eps
//          <= rho = 11/16 (exact), with the largest measured
//   G4.8   (K7) dw out of balance at a vertex, per channel: 0
//   G4.9   (R1) two vertices at most eps / 2 apart (exact): 0;  G4.9b the least distance of two
//          vertices, in eps   >= 1/2;  G4.9c Report::maxWeld in eps   <= 1/2
//   G4.10  (K7, K10, K11 after the moves) every input segment's records, on edges live or removed,
//          form a walk from the owner of its start point to the owner of its end point (owners
//          decided by the oracle: least power within rho); a record whose role, channel or tag is
//          not its segment's (Workspace::xownerSeg); a record on an edge that is not of its own
//          walk (a piece it owns, in the piece's direction) and lies outside T_o = N(S_o, 4 eps)
//          (X10, Theorem 9); an edge with an Open owner removed; dw not the sum of the
//          directions of the owners that are neither Open nor Strut; an edge removed or kept
//          against the rule of step 14: 0
//   G4.11  (K12) the tree against all pairs, a second run in a used workspace, and the input
//          scaled by 2^k inside the domain (the scales of the case): differences in the vertices
//          (scaled exactly), weights, walks, edges, joints, keys and owners: 0
//   G4.12  status other than Ok on an input inside the domain (there is no Fallback), other than
//          InvalidInput outside it: 0
//   G4.13  heap allocations of a warm run of node(): 0
//   G4.14  dw beyond int16 stored instead of refused: 0
//   G4.15  the oracle's distance from a point to a short or flat arc (G4.6) against 20,000 exact
//          samples of the arc: |difference| in eps <= 2^-12; its exact decision against the
//          samples where they are clear of the threshold: 0 disagreements
//   G4.16  a tangency is one vertex: vertices within 1,000 eps of the touch point of
//          a line and a circle, and of the fifty tangent circles, other than one   0
//   G4.17  (K9 after the moves, Theorems 8 and 9) labels at sample points (16 per run, 64
//          on the named cases) on no drawing and farther than 4 eps from every input segment:
//          the winding number of the live edges weighted by dw against the input's, per channel,
//          by exact ray crossings (drawing_oracle.h): differences   0
//
// The cases (the gate, with the long part): the hard cases below and the catalogue
// (noding_corpus.h) in 8 orientations, compared with the tree, all pairs, a used workspace and the
// scales 2^-10, 2^10, 2^-250, 2^250 (where they stay in the domain); the open pencils of 150, 300
// and 400 lines in 8 orientations; the 1,000-line pencils at gaps eps / 4, eps and 4 eps in 8
// orientations at 2^-10, 1 and 2^10, and in orientation 1 at every scale 2^k, k in {-250, -200,
// ..., 250}; the other large cases in 8 orientations; F8 seed 31337 #29278 and the arc copies F8
// seed 77 #429518 in 8 orientations at every scale and moved to |x| near 2^249 and by 2^(k + 40);
// 40,000 F8 cases of each seed in every orientation; and the random sets of every
// family. The default suite runs a part of it (the modes below); the long part (ctest -C Long -L
// long) the rest, split into tests that ctest -j runs side by side (CMakeLists.txt).
//
// Hard cases, each with the check that catches it:
//   (a) a genuine out-and-back on an Open path where a caller's corner equals the apex of an arc
//       over half a turn (bulge 1.5 on (0, 0) -> (1, 0), apex (0.5, -0.75)): kept, G4.10;
//   (b) a spur across the junction of two consecutive chords of a chorded arc: G4.10;
//   (c) distances to short or flat arcs, and (d) "on the arc" for short arcs: G4.15 and G4.6
//       (exact decision);
//   (e) the open pencils of 300 and 400 lines in all eight orientations.
// The long cases, the named F8 and the random cases are in the label long, so that the default
// suite stays well under its timeout under load.
//
// Arguments: [seed] [count] [mode] [first]. Modes:
//   short      the default suite: the hard cases in all eight orientations, but the copies of
//              arcs at their extremes in the orientations 0, 1 and 7 and the hard random sets in
//              orientation 1; the catalogue without its large cases and without the pencils of
//              100 lines in orientation 0; the open
//              pencil of 150 lines in all eight; the comparisons of G4.11 in orientation 0 (the
//              named F8 cases and the random cases run in `catalogue`, so that
//              the default suite stays well under its timeout under load);
//   catalogue  the hard cases, the catalogue and the open pencils in every orientation with every
//              comparison; the named F8 cases of G4 in the orientations 0, 1 and 7 compared at
//              2^-10 and 2^10; F8 case 0 of each seed in orientations 0 and 1 and 5 random cases
//              of every family of each seed;
//   pencils    the three 1,000-line pencils of G4 (`first` > 0: only that one, 1 to 3; a fifth
//              argument r: only orientation r, so that the orientations can run side by side);
//   large      the other large catalogue cases, the named F8 cases at every scale and moved far
//              (`first` > 0: only that part of them, 1 to 8, so that they can run side by side; a
//              fifth argument r: the large catalogue cases in orientation r only);
//   f8         `count` F8 cases of the seed `seed` from the F8 case number `first` on, every
//              orientation (the long part runs 40,000 of each seed in chunks of 5,000).
// T_NODING_TRACE in the environment prints the time of every run.

#include <algorithm>
#include <array>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <initializer_list>
#include <limits>
#include <map>
#include <new>
#include <string>
#include <utility>
#include <vector>

#include "arr/noding.h"
#include "arr/workspace.h"
#include "camclip/options.h"
#include "check.h"
#include "core/pathops.h"
#include "drawing_oracle.h"
#include "gen.h"
#include "noding_corpus.h"
#include "noding_oracle.h"

// G4.13: every allocation of the program is counted while g_countAllocations is set. malloc and
// free are called through pointers, so that the compiler does not pair an inlined operator delete
// with the operator new it can see (a false -Wmismatched-new-delete).
namespace {
long g_allocations = 0;
bool g_countAllocations = false;
void* (*volatile g_malloc)(std::size_t) = std::malloc;
void (*volatile g_free)(void*) = std::free;
// F8 seed 31337 #29278 and the arc copies F8 seed 77 #429518 (seed, case), a named array (no
// loop over a temporary list).
const std::pair<std::uint64_t, long> kF8Cases[2] = {{31337, 29278}, {77, 429518}};
} // namespace

void* operator new(std::size_t n)
{
    if (g_countAllocations)
        ++g_allocations;
    if (void* p = g_malloc(n ? n : 1))
        return p;
    throw std::bad_alloc();
}

void operator delete(void* p) noexcept
{
    g_free(p);
}

void operator delete(void* p, std::size_t) noexcept
{
    g_free(p);
}

using namespace camclip;
using camclip::detail::Arrangement;
using camclip::detail::Edge;
using camclip::detail::NodingOptions;
using camclip::detail::NodingPath;
using camclip::detail::Workspace;
using camclip::test::genOpen;
using camclip::test::genPolygon;
using camclip::test::genRect;
using camclip::test::genCircle;
using camclip::test::orient8;
using corpus::Case;


namespace {

using namespace noracle;

bool g_trace = false;

double since(std::chrono::steady_clock::time_point t)
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
}

struct Totals {
    long runs = 0, oracleRuns = 0, allPairRuns = 0, labelSamples = 0, labelUsed = 0;
    long long vertices = 0, live = 0, prims = 0, pairs = 0, sepTested = 0;
    long components = 0, faces = 0;
    int maxDegree = 0;
    double nodeSeconds = 0.0, oracleSeconds = 0.0;
    long maxPrims = 0;
};
Totals g_tot;

void fail(const std::string& label, const std::string& what) { CHECK_MSG(false, label + ": " + what); }

// ---- The runs.

Status runCase(const Case& c, Workspace& ws, std::int32_t allPairsBelow = 48)
{
    const std::vector<NodingPath> in = corpus::inputsOf(c);
    NodingOptions opt;
    opt.allPairsBelow = allPairsBelow;
    opt.eps = c.eps;
    const auto t0 = std::chrono::steady_clock::now();
    const Status s = detail::node(in.data(), in.size(), opt, ws);
    g_tot.nodeSeconds += since(t0);
    return s;
}

Case movedCase(const Case& c, double dx, double dy)
{
    Case m = c;
    for (Paths* ps : {&m.ch0, &m.ch1, &m.open0, &m.open1})
        for (Path& p : *ps)
            p = corpus::shiftedBy(p, dx, dy);
    return m;
}

// ---- G4.8 to G4.10: the checks that need no drawing oracle.

void checkTopology(const Workspace& ws, const std::string& label)
{
    const Arrangement& arr = ws.arr;
    const double eps = ws.stats.eps;
    const std::size_t nv = arr.vertex.size();

    // G4.9: R1 exactly; the least distance; maxWeld.
    {
        std::vector<std::pair<double, std::int32_t>> byX(nv);
        for (std::size_t v = 0; v < nv; ++v)
            byX[v] = {arr.vertex[v].p.x, static_cast<std::int32_t>(v)};
        std::sort(byX.begin(), byX.end());
        const Rat half2 = ro(0.5 * eps) * ro(0.5 * eps);
        long close = 0;
        double least = 1e300;
        for (std::size_t i = 0; i < nv; ++i) {
            for (std::size_t j = i + 1; j < nv && byX[j].first - byX[i].first <= 2.0 * eps; ++j) {
                const Point p = arr.vertex[static_cast<std::size_t>(byX[i].second)].p;
                const Point q = arr.vertex[static_cast<std::size_t>(byX[j].second)].p;
                if (std::fabs(p.y - q.y) > 2.0 * eps)
                    continue;
                const long double dx = (static_cast<long double>(p.x) - q.x) / eps, dy = (static_cast<long double>(p.y) - q.y) / eps;
                least = std::min(least, static_cast<double>(std::sqrt(dx * dx + dy * dy)));
                const Rat ex = ro(p.x) - ro(q.x), ey = ro(p.y) - ro(q.y);
                if (xo::sgn(ex * ex + ey * ey - half2) <= 0)
                    ++close;
            }
        }
        GUARANTEE("G4.9 R1: vertices at most eps/2 apart (exact)", static_cast<double>(close), 0.0);
        if (close)
            fail(label, "G4.9 two vertices at most eps / 2 apart: " + std::to_string(close));
        if (least < 1e300)
            GUARANTEE_AT_LEAST("G4.9b R1: least distance of two vertices [eps]", least, 0.5);
        GUARANTEE("G4.9c Report::maxWeld [eps]", eps > 0.0 ? ws.stats.maxWeld / eps : 0.0, 0.5);
    }

    // G4.8: balance.
    {
        std::vector<long> bal(2 * nv, 0);
        for (const Edge& E : arr.edge) {
            if (E.flags & detail::EdgeRemoved)
                continue;
            for (int c = 0; c < 2; ++c) {
                bal[2 * static_cast<std::size_t>(E.v1) + static_cast<std::size_t>(c)] += E.dw[c];
                bal[2 * static_cast<std::size_t>(E.v0) + static_cast<std::size_t>(c)] -= E.dw[c];
            }
        }
        long bad = 0;
        for (const long b : bal)
            if (b != 0)
                ++bad;
        GUARANTEE("G4.8 K7: dw out of balance at a vertex", static_cast<double>(bad), 0.0);
        if (bad)
            fail(label, "G4.8 dw out of balance at " + std::to_string(bad));
    }

    // G4.10: owners, chains, dw, clean-up, after the moves (K11): every record is its segment's;
    // a record on an edge that is not of the segment's own walk lies in T_o (Theorem 9, X10).
    {
        long bad = 0;
        std::string first;
        auto note = [&](const std::string& w) {
            ++bad;
            if (first.empty())
                first = w;
        };
        std::vector<std::map<std::int32_t, long>> walk(static_cast<std::size_t>(ws.xinputSegs));
        for (std::size_t e = 0; e < arr.edge.size(); ++e) {
            const Edge& E = arr.edge[e];
            const XPieceRec& P = ws.xpiece[static_cast<std::size_t>(E.piece)];
            int sum[2] = {0, 0};
            bool onlyBS = true;
            for (std::int32_t o = E.owner; o >= 0; o = arr.owner[static_cast<std::size_t>(o)].next) {
                const detail::Owner& w = arr.owner[static_cast<std::size_t>(o)];
                const std::int32_t seg = ws.xownerSeg[static_cast<std::size_t>(o)];
                const XSeg& S = ws.xseg[static_cast<std::size_t>(seg)];
                if (w.role != S.role || w.channel != S.channel || w.tag.path != S.tag.path || w.tag.seg != S.tag.seg)
                    note("a record not its segment's");
                bool own = false;
                for (std::int32_t k = 0; k < P.owners; ++k) {
                    const XOwnerRef& r = ws.xowner[static_cast<std::size_t>(P.firstOwner + k)];
                    if (r.seg == seg && r.dir == w.dir)
                        own = true;
                }
                if (!own && S.role != detail::Strut && !detail::edgeInRegion(ws, static_cast<std::int32_t>(e), seg))
                    note("a record off its own walk and outside its region");
                if (S.role != detail::Open && S.role != detail::Strut && S.channel < 2)
                    sum[S.channel] += w.dir;
                if (S.role != detail::Boundary && S.role != detail::Strut)
                    onlyBS = false;
                if (S.role == detail::Open && (E.flags & detail::EdgeRemoved))
                    note("an edge of an Open path removed");
                if (seg < ws.xinputSegs) {
                    walk[static_cast<std::size_t>(seg)][w.dir > 0 ? E.v1 : E.v0] += 1;
                    walk[static_cast<std::size_t>(seg)][w.dir > 0 ? E.v0 : E.v1] -= 1;
                }
            }
            if (E.dw[0] != sum[0] || E.dw[1] != sum[1])
                note("dw not the sum of its owners");
            const bool removable = E.dw[0] == 0 && E.dw[1] == 0 && onlyBS;
            if (removable != ((E.flags & detail::EdgeRemoved) != 0))
                note("the clean-up rule");
            if (E.v0 == E.v1)
                note("v0 = v1");
        }
        // Per input segment: its records form a walk from o(start) to o(end).
        std::vector<std::pair<double, std::int32_t>> byX(nv);
        for (std::size_t v = 0; v < nv; ++v)
            byX[v] = {arr.vertex[v].p.x, static_cast<std::int32_t>(v)};
        std::sort(byX.begin(), byX.end());
        for (std::int32_t s = 0; s < ws.xinputSegs; ++s) {
            const XSeg& S = ws.xseg[static_cast<std::size_t>(s)];
            std::map<std::int32_t, long>& bnd = walk[static_cast<std::size_t>(s)];
            const std::int32_t oa = ownerOfPoint(ws, byX, S.a), ob = ownerOfPoint(ws, byX, S.b);
            if (oa < 0 || ob < 0) {
                note("an input point in no cell");
                continue;
            }
            if (oa != ob) {
                bnd[ob] -= 1;
                bnd[oa] += 1;
            }
            for (const auto& kv : bnd)
                if (kv.second != 0) {
                    note("segment " + std::to_string(s) + ": its edges are no walk from o(start) to o(end)");
                    break;
                }
        }
        GUARANTEE("G4.10 owners: walks, Open kept, dw, clean-up, T_o", static_cast<double>(bad), 0.0);
        if (bad)
            fail(label, "G4.10 " + std::to_string(bad) + " defects, first: " + first);
    }
}

// ---- G4.1 to G4.7: the drawing oracle.

int g_labelSamples = 16;

void checkDrawings(Workspace& ws, const std::string& label)
{
    const auto t0 = std::chrono::steady_clock::now();
    detail::computeRotation(ws);
    GUARANTEE("G4.4 K5: two ends of one fan on one ray (code)", static_cast<double>(ws.stats.fanTies), 0.0);
    if (ws.stats.fanTies)
        fail(label, "G4.4 computeRotation found ties: " + std::to_string(ws.stats.fanTies));
    ODrawings d;
    buildDrawings(ws, d, 4000000);
    if (!CHECK_MSG(d.built, label + ": the oracle cannot read the drawings: " + d.why))
        return;
    const bool allPairs = d.prim.size() < 2000;
    const double tBuild = since(t0);
    const PlanarityResult p = planarityOf(d, allPairs);
    const double tPlan = since(t0);
    const FanResult f = fansAndFaces(ws, d);
    const double tFan = since(t0);
    const SeparationResult s = separation(ws, d);
    const double tSep = since(t0);
    const LabelResult lr = labels(ws, d, g_labelSamples, static_cast<std::uint64_t>(g_tot.runs), 4, 1);
    g_tot.labelSamples += lr.samples;
    g_tot.labelUsed += lr.used;
    ++g_tot.oracleRuns;
    if (allPairs)
        ++g_tot.allPairRuns;
    g_tot.prims += p.prims;
    g_tot.maxPrims = std::max(g_tot.maxPrims, p.prims);
    g_tot.pairs += p.pairs;
    g_tot.sepTested += s.tested;
    g_tot.components += f.components;
    g_tot.faces += f.faces;
    g_tot.maxDegree = std::max(g_tot.maxDegree, f.maxDegree);
    g_tot.oracleSeconds += since(t0);

    const long k1 = p.meetings + p.selfMeetings + p.sharedJoints;
    GUARANTEE("G4.1 K1: meetings, self-meetings, shared joints", static_cast<double>(k1), 0.0);
    if (k1)
        fail(label, "G4.1 " + std::to_string(p.meetings) + " meetings (" + p.example + "), " + std::to_string(p.selfMeetings) +
                        " drawings not simple, " + std::to_string(p.sharedJoints) + " shared joints");
    GUARANTEE("G4.2 K2, K3: shape defects", static_cast<double>(d.shapeDefects), 0.0);
    if (d.shapeDefects)
        fail(label, "G4.2 shape defects: " + std::to_string(d.shapeDefects));
    GUARANTEE("G4.3 K4: joints with spoke and part on one ray", static_cast<double>(p.joints), 0.0);
    if (p.joints)
        fail(label, "G4.3 joints on one ray: " + std::to_string(p.joints));
    GUARANTEE("G4.4 K5: two ends of one fan on one ray (oracle)", static_cast<double>(f.ties), 0.0);
    GUARANTEE("G4.4b fans whose order differs from computeRotation", static_cast<double>(f.mismatches), 0.0);
    if (f.ties || f.mismatches)
        fail(label, "G4.4 fans: " + std::to_string(f.ties) + " ties, " + std::to_string(f.mismatches) + " orders differ");
    GUARANTEE("G4.5 Theorem 3: components with V - E + F != 2", static_cast<double>(f.eulerDefects), 0.0);
    if (f.eulerDefects)
        fail(label, "G4.5 Euler fails in " + std::to_string(f.eulerDefects) + " components");
    GUARANTEE("G4.6 K6: vertex within 1/4 - 2^-48 of a drawing (exact)", static_cast<double>(s.violations), 0.0);
    if (s.violations)
        fail(label, "G4.6 " + std::to_string(s.violations) + " vertices too near a drawing (" + s.example + ")");
    if (s.least < 1e300)
        GUARANTEE_AT_LEAST("G4.6b K6: least vertex-drawing distance [eps]", s.least, 0.25 - std::ldexp(1.0, -48));
    // A measurement: the exact count is G4.7b; the distance is approxSure's (relative
    // error under 2^-44 for a 53-bit long double, 2^-55 on x87), its root, the division by eps and
    // the rounding to a double, so a vertex exactly at rho may measure up to 2^-40 above it.
    GUARANTEE("G4.7 K10: end vertex from its joint [eps]", s.largestEnd, 11.0 / 16.0 * (1.0 + 0x1p-40));
    GUARANTEE("G4.7b end vertices beyond rho of their joint (exact)", static_cast<double>(s.endDefects), 0.0);
    if (s.endDefects)
        fail(label, "G4.7 end vertices beyond rho: " + std::to_string(s.endDefects));
    GUARANTEE("G4.17 K9: labels against the input's winding numbers", static_cast<double>(lr.wrong), 0.0);
    if (lr.wrong)
        fail(label, "G4.17 " + std::to_string(lr.wrong) + " labels differ, first " + lr.example);
    if (g_trace)
        std::printf("TRACE   %s: oracle %.3f s (drawings %.3f, planarity %.3f, fans %.3f, separation %.3f, labels %.3f), %ld prims "
                    "(%s), %ld pairs (%ld exact, within %.3f s), %ld separation tests, degree %d\n",
                    label.c_str(), since(t0), tBuild, tPlan - tBuild, tFan - tPlan, tSep - tFan, since(t0) - tSep, p.prims,
                    allPairs ? "all pairs" : "boxes", p.pairs, p.exactPairs, p.withinSeconds, s.tested, f.maxDegree);
}

// ---- G4.11: two arrangements, the second of the input scaled by 2^k.

bool sameBreak(const XBreak& a, const XBreak& b) { return a.kind == b.kind && a.index == b.index && a.u == b.u; }

long differences(const Workspace& a, const Workspace& b, int k)
{
    long d = 0;
    if (a.arr.vertex.size() != b.arr.vertex.size() || a.xvisit.size() != b.xvisit.size() || a.arr.edge.size() != b.arr.edge.size() ||
        a.arr.owner.size() != b.arr.owner.size())
        return 1000000;
    if (std::ldexp(a.stats.eps, k) != b.stats.eps)
        ++d;
    for (std::size_t i = 0; i < a.arr.vertex.size(); ++i) {
        const detail::Vertex& u = a.arr.vertex[i];
        const detail::Vertex& v = b.arr.vertex[i];
        if (std::ldexp(u.p.x, k) != v.p.x || std::ldexp(u.p.y, k) != v.p.y || u.cls != v.cls || u.orig != v.orig || u.j != v.j)
            ++d;
    }
    for (std::size_t i = 0; i < a.xvisit.size(); ++i) {
        const XVisit& p = a.xvisit[i];
        const XVisit& q = b.xvisit[i];
        if (p.piece != q.piece || p.vertex != q.vertex || !sameBreak(p.in, q.in) || !sameBreak(p.out, q.out))
            ++d;
    }
    for (std::size_t i = 0; i < a.arr.edge.size(); ++i) {
        const Edge& p = a.arr.edge[i];
        const Edge& q = b.arr.edge[i];
        if (p.v0 != q.v0 || p.v1 != q.v1 || p.curve != q.curve || p.piece != q.piece || !sameBreak(p.b, q.b) || !sameBreak(p.a, q.a) ||
            p.key != q.key || p.owner != q.owner || p.dw[0] != q.dw[0] || p.dw[1] != q.dw[1] || p.flags != q.flags)
            ++d;
    }
    for (std::size_t i = 0; i < a.arr.owner.size(); ++i) {
        const detail::Owner& p = a.arr.owner[i];
        const detail::Owner& q = b.arr.owner[i];
        if (p.next != q.next || p.dir != q.dir || p.role != q.role || p.channel != q.channel || p.tag.path != q.tag.path ||
            p.tag.seg != q.tag.seg || p.tag.user != q.tag.user)
            ++d;
    }
    return d;
}

void noteDifferences(long d, const std::string& label, const std::string& what)
{
    GUARANTEE("G4.11 K12: tree, all pairs, reuse, 2^k scaling: differences", static_cast<double>(d), 0.0);
    if (d)
        fail(label, "G4.11 " + what + ": " + std::to_string(d) + " differences");
}

// ---- One case.

struct RunOpts {
    bool oracle = true;          // the drawing oracle (G4.1 to G4.7)
    bool compare = false;        // tree, all pairs, a used workspace
    std::vector<int> scales;     // G4.11 against these scales (the scaled runs are compared)
    bool oracleOnScaled = false; // the oracle on the scaled runs too
};

// Runs c, checks it, compares it; returns false if the run was not Ok.
bool runAndCheck(const Case& c, const std::string& label, const RunOpts& o, Workspace& ws)
{
    static Workspace other;
    const auto t0 = std::chrono::steady_clock::now();
    const Status st = runCase(c, ws);
    const double tNode = since(t0);
    ++g_tot.runs;
    if (!corpus::caseInDomain(c)) {
        const bool ok = st == Status::InvalidInput && ws.arr.vertex.empty() && ws.arr.edge.empty();
        GUARANTEE("G4.12 status: not Ok inside the domain, not refused outside", ok ? 0.0 : 1.0, 0.0);
        if (!ok)
            fail(label, "outside the domain, not refused");
        return false;
    }
    GUARANTEE("G4.12 status: not Ok inside the domain, not refused outside", st == Status::Ok ? 0.0 : 1.0, 0.0);
    if (st != Status::Ok) {
        fail(label, "node() not Ok");
        return false;
    }
    g_tot.vertices += static_cast<long long>(ws.arr.vertex.size());
    g_tot.live += ws.stats.liveEdges;
    try {
        checkTopology(ws, label);
        if (o.oracle)
            checkDrawings(ws, label);
    } catch (const std::exception& e) {
        fail(label, std::string("oracle exception: ") + e.what());
    }
    if (g_trace)
        std::printf("TRACE %s: node %.3f s, all %.3f s, %zu vertices, %d live edges\n", label.c_str(), tNode, since(t0),
                    ws.arr.vertex.size(), ws.stats.liveEdges);
    if (o.compare) {
        runCase(c, other, 1 << 30);
        noteDifferences(differences(ws, other, 0), label, "all pairs against the tree");
        runCase(c, other, 0);
        noteDifferences(differences(ws, other, 0), label, "the tree in a used workspace");
    }
    for (const int k : o.scales) {
        const Case s = corpus::transformedCase(c, 0, k);
        const Status sk = runCase(s, other);
        if (!corpus::caseInDomain(s)) {
            GUARANTEE("G4.12 status: not Ok inside the domain, not refused outside", sk == Status::InvalidInput ? 0.0 : 1.0, 0.0);
            continue;
        }
        GUARANTEE("G4.12 status: not Ok inside the domain, not refused outside", sk == Status::Ok ? 0.0 : 1.0, 0.0);
        if (sk != Status::Ok) {
            fail(label, "scaled by 2^" + std::to_string(k) + ": not Ok");
            continue;
        }
        noteDifferences(differences(ws, other, k), label, "scaled by 2^" + std::to_string(k));
        if (o.oracleOnScaled) {
            try {
                checkTopology(other, label + ", scaled by 2^" + std::to_string(k));
                checkDrawings(other, label + ", scaled by 2^" + std::to_string(k));
            } catch (const std::exception& e) {
                fail(label, std::string("oracle exception: ") + e.what());
            }
        }
    }
    return true;
}

// A case in every orientation with every check; the comparisons of o (tree, all pairs, reuse,
// the scales) in the orientations below compareBelow (all eight by default; the default suite
// compares in the first two, the long mode large in all). only >= 0: that orientation alone.
int g_compareBelow = 8;

void allOrientations(const Case& c0, const RunOpts& o, int only = -1)
{
    static Workspace ws;
    RunOpts plain;
    plain.oracle = o.oracle;
    for (int r = 0; r < 8; ++r) {
        if (only >= 0 && r != only)
            continue;
        const Case c = corpus::transformedCase(c0, r, 0);
        runAndCheck(c, c0.name + ", orientation " + std::to_string(r), r < g_compareBelow ? o : plain, ws);
    }
}

// The same in the given orientations only when the suite is the default one (g_compareBelow <
// 8); in all eight otherwise.
void someOrientations(const Case& c0, const RunOpts& o, std::initializer_list<int> orientations)
{
    if (g_compareBelow == 8) {
        allOrientations(c0, o);
        return;
    }
    static Workspace ws;
    for (const int r : orientations)
        runAndCheck(corpus::transformedCase(c0, r, 0), c0.name + ", orientation " + std::to_string(r), r < g_compareBelow ? o : RunOpts(), ws);
}

// Every scale: 2^k, k in {-250, -200, ..., 250}.
std::vector<int> everyScale()
{
    std::vector<int> s;
    for (int k = -250; k <= 250; k += 50)
        if (k != 0)
            s.push_back(k);
    return s;
}

// A case in every orientation, compared at every scale; moved by 2^249 (and by 2^(k + 40) at
// the scales 2^k), every check on each moved run (a different input: translation rounds it).
void everyScaleAndMoved(const Case& c0, bool oracleOnScaled)
{
    static Workspace ws;
    RunOpts o;
    o.compare = true;
    o.scales = everyScale();
    o.oracleOnScaled = oracleOnScaled;
    RunOpts plain;
    for (int r = 0; r < 8; ++r) {
        const Case c = corpus::transformedCase(c0, r, 0);
        const std::string label = c0.name + ", orientation " + std::to_string(r);
        runAndCheck(c, label, o, ws);
        for (const int k : everyScale()) {
            const Case s = corpus::transformedCase(c0, r, k);
            for (const int t : {249, std::min(249, k + 40)}) {
                const double m = std::ldexp(1.0, t);
                const Case moved = movedCase(s, m, -m);
                runAndCheck(moved, label + ", scale 2^" + std::to_string(k) + " moved by 2^" + std::to_string(t), plain, ws);
            }
        }
    }
}

// ---- The hard cases (each in 8 orientations, every check).

Case mk(const char* n, Paths a, Paths b = Paths())
{
    Case c;
    c.name = n;
    c.ch0 = std::move(a);
    c.ch1 = std::move(b);
    return c;
}

Path loopOf(std::initializer_list<std::array<double, 3>> v)
{
    Path p;
    p.closed = true;
    for (const std::array<double, 3>& q : v) {
        camclip::Vertex x;
        x.p = pt(q[0], q[1]);
        x.bulge = q[2];
        p.v.push_back(x);
    }
    return p;
}

Path openOf(std::initializer_list<std::array<double, 3>> v)
{
    Path p = loopOf(v);
    p.closed = false;
    return p;
}

void hardCases()
{
    RunOpts every;
    every.compare = true;
    every.scales = {-10, 10};
    std::vector<Case> cases;

    // (a) An out-and-back on an Open path whose corner is the apex of an arc over half a turn:
    // the arc of bulge 1.5 from (0, 0) to (1, 0) has its apex at (0.5, -0.75), where normalisation
    // splits it; the path goes on to (0.5, -0.75) and back, and another open path comes up to that
    // point and goes back down. The corner is not the apex of the arc, and the out-and-back is not
    // a spur: every owner rides its own walk, and an edge of an Open path is never removed
    // (G4.10).
    {
        Case c = mk("out-and-back at the apex of an arc over half a turn", Paths());
        c.open0.push_back(corpus::withTags(openOf({{0, 0, 1.5}, {1, 0, 0}, {0.5, -0.75, 0}, {1, 0, 0}}), 0));
        c.open0.push_back(corpus::withTags(genOpen({pt(0.5, -2), pt(0.5, -0.75), pt(0.5, -2)}), 1));
        cases.push_back(c);
        Case b = c;
        b.name = "out-and-back at the apex of an arc over half a turn, closed arc";
        b.open0.erase(b.open0.begin());
        b.ch0.push_back(corpus::withTags(loopOf({{0, 0, 1.5}, {1, 0, 0}}), 2));
        cases.push_back(b);
    }
    // (b) A spur across the junction of two consecutive chords of a chorded arc (radius 2 Rmax,
    // so normalisation makes chords of it): an open path whose corner lies 0.55 eps off a
    // junction and goes back, so that both chords visit its vertex on either side of the
    // junction (v, J, v), and a second open path that runs out to the junction itself and back.
    {
        Box ab;
        ab.xmin = -4;
        ab.ymin = -1;
        ab.xmax = 4;
        ab.ymax = 1;
        const double e = tolerance(ab);
        const double R = 2.0 * detail::radiusCap(e);
        const double sag = 16.0 / (R + std::sqrt(R * R - 16.0));
        Path arc;
        arc.closed = false;
        camclip::Vertex v0, v1;
        v0.p = pt(-4, 0);
        v0.bulge = 2 * sag / 8.0;
        v1.p = pt(4, 0);
        arc.v = {v0, v1};
        Workspace w;
        Case probe = mk("chorded arc", Paths());
        probe.open0.push_back(arc);
        if (CHECK(runCase(probe, w) == Status::Ok) && CHECK_MSG(w.stats.chordedArcs == 1, "the arc at 2 Rmax is not chorded") &&
            CHECK(w.normalized.size() == 1 && w.normalized[0].v.size() >= 3)) {
            const Point J = w.normalized[0].v[w.normalized[0].v.size() / 2].p;
            Case c = mk("spur across a junction of chords", Paths());
            c.open0.push_back(corpus::withTags(arc, 0));
            c.open0.push_back(corpus::withTags(genOpen({pt(J.x, J.y + 6 * e), pt(J.x, J.y + 0.55 * e), pt(J.x, J.y + 6 * e)}), 1));
            c.open0.push_back(corpus::withTags(genOpen({pt(J.x + 3 * e, J.y - 5 * e), J, pt(J.x + 3 * e, J.y - 5 * e)}), 2));
            cases.push_back(c);
        }
    }
    // The verifier's hard cases: four circles of radius 1.3 eps (caller eps 0.01),
    // three circles and a rectangle, the shifted copies F8 seed 2027 #15818, the arc copies F8 seed
    // 77 #429518, and a walk v, w, v (an arc across the bisector of v and w twice inside v's cell),
    // closed and as an open path.
    {
        const double ce = 0.01, r = 1.3 * ce;
        Case four = mk("4 circles of radius 1.3 eps", Paths());
        for (int k = 0; k < 4; ++k)
            four.ch0.push_back(genCircle(pt(k * 0.7 * r, (k % 2) * 0.5 * r), r));
        four.eps = ce;
        cases.push_back(four);
        Case three = mk("3 circles and a rectangle, radius 1.3 eps", Paths());
        for (int k = 0; k < 3; ++k)
            three.ch0.push_back(genCircle(pt(k * 0.7 * r, (k % 2) * 0.5 * r), r));
        three.ch1.push_back(genRect(-0.5 * r, -0.25 * r, 1.6 * r, 0.9 * r));
        three.eps = ce;
        cases.push_back(three);
        const double E = 1.0 / 64, Rr = 2.0, top = 0.35, wy = 0.6;
        auto P = [&](double x, double y) { return pt(x * E, y * E); };
        Case closed = mk("revisit v-w-v, closed", Paths());
        closed.eps = E;
        closed.ch0.push_back(genPolygon({P(0, 0), P(-5, -40), P(5, -40)}));
        closed.ch0.push_back(genPolygon({P(-0.3, wy), P(-5, 40), P(-8, 40)}));
        closed.ch0.push_back(genPolygon({P(0.3, wy), P(8, 40), P(5, 40)}));
        closed.ch1.push_back(genCircle(P(0, top - Rr), Rr * E));
        cases.push_back(closed);
        Case open = closed;
        open.name = "revisit v-w-v, open";
        open.ch1.clear();
        Path op;
        camclip::Vertex a, b;
        a.p = P(-Rr, top - Rr);
        a.bulge = -1.0;
        b.p = P(Rr, top - Rr);
        op.v = {a, b};
        op.closed = false;
        open.open1.push_back(op);
        cases.push_back(open);
    }
    // The verifier's open path: an arc of bulge -1.09 and chord 1.5 eps whose apex is a
    // vertex, with and without a square around it.
    {
        Path p;
        p.moveTo(pt(-0.5702587027940589, -0.7675790197616785));
        p.lineTo(pt(-0.22025730319048864, -1.108610229395361));
        p.bulgeTo(pt(-0.419110924030207, -1.1459415559892974), -1.3053347729706521);
        p.bulgeTo(pt(-0.41911092383676113, -1.1459415553051389), -1.0947884423440934);
        p.lineTo(pt(-0.4191109240738474, -1.145941555562122));
        for (int withRect = 0; withRect < 2; ++withRect) {
            Case c;
            c.name = withRect ? "spur across an apex, in a square" : "spur across an apex";
            c.open0.push_back(corpus::withTags(p, 0));
            if (withRect)
                c.ch0.push_back(corpus::withTags(genRect(-0.5, -0.5, 0.5, 0.5), 2));
            cases.push_back(c);
        }
    }
    // An open path that passes an end of another, 0.7 eps left of its start.
    {
        Box b;
        b.xmin = -1;
        b.ymin = 0;
        b.xmax = 2;
        b.ymax = 1;
        const double e0 = tolerance(b);
        Case c = mk("open paths, A-B-A at an end", Paths());
        c.open0 = Paths{genOpen({pt(0, 0), pt(2, 0)}), genOpen({pt(-0.7 * e0, 0), pt(-1, 1)})};
        cases.push_back(c);
    }
    // The verifier's copies of arcs (copies of arcs at their extremes, a caller eps of
    // 0.07 with a short arc back to an edge's far end).
    {
        cases.push_back(mk("copies of an arc at its extreme",
            Paths{loopOf({{0.2857738229947076, 0.42431517797546175, -0.10787298556224977},
                          {-0.3967733333791022, 0.18038695086067835, 0.099098967069895266},
                          {-0.45166370168518311, -0.74421376721301258, 0.73987588378390523},
                          {0.32413757131879856, -0.20438041790944253, 0.15650797753755943}}),
                  loopOf({{0.32413757096955259, -0.20438041831689616, -0.73987588378390523},
                          {-0.45166370203442907, -0.7442137676204662, -0.099098967069895266},
                          {-0.39677333372834817, 0.18038695045322473, 0.10787298556224977},
                          {0.28577382264546164, 0.42431517756800813, -0.15650797753755943}}),
                  loopOf({{0.28577382282008462, 0.42431517791725409, -0.10787298556224977},
                          {-0.39677333355372518, 0.18038695080247069, 0.099098967069895266},
                          {-0.45166370185980609, -0.74421376727122024, 0.73987588378390523},
                          {0.32413757114417557, -0.20438041796765019, 0.15650797753755943}}),
                  loopOf({{0.32413757096955259, -0.20438041837510382, -0.73987588378390523},
                          {-0.45166370203442907, -0.74421376767867387, -0.099098967069895266},
                          {-0.39677333372834817, 0.18038695039501706, 0.10787298556224977},
                          {0.28577382264546164, 0.42431517750980047, -0.15650797753755943}})},
            Paths{loopOf({{0.32413757102776025, -0.20438041785123487, -0.73987588378390523},
                          {-0.45166370197622141, -0.74421376715480492, -0.099098967069895266},
                          {-0.3967733336701405, 0.18038695091888601, 0.10787298556224977},
                          {0.2857738227036693, 0.42431517803366942, -0.15650797753755943}}),
                  loopOf({{-0.3967733333791022, 0.18038695045322473, 0.10787298556224977},
                          {0.2857738229947076, 0.42431517756800813, -0.15650797753755943},
                          {0.32413757131879856, -0.20438041831689616, -0.73987588378390523},
                          {-0.45166370168518311, -0.7442137676204662, -0.099098967069895266}})}));
        cases.push_back(mk("copies of an arc, fan at its extreme",
            Paths{loopOf({{0.40013351959830068, 0.6993019037489685, -0.75339846141394262},
                          {-0.43597996943674255, 0.97512954128619378, -0.8520014548322199},
                          {0.96462558823249878, 0.40645819902859182, 0},
                          {-0.019174594755782426, 0.83095677133072621, 0.0057572882127494562}}),
                  loopOf({{0.40013351994754665, 0.69930190334151487, -0.75339846141394262},
                          {-0.43597996908749659, 0.97512954087874015, -0.8520014548322199},
                          {0.96462558858174474, 0.40645819862113819, 0},
                          {-0.01917459440653646, 0.83095677092327258, 0.0057572882127494562}}),
                  loopOf({{-0.019174595105028391, 0.83095677167997217, -0.0},
                          {0.96462558788325281, 0.40645819937783778, 0.8520014548322199},
                          {-0.43597996978598852, 0.97512954163543974, 0.75339846141394262},
                          {0.40013351924905471, 0.69930190409821447, -0.0057572882127494562}})},
            Paths{loopOf({{-0.019174594639367104, 0.83095677127251855, -0.0},
                          {0.9646255883489141, 0.40645819897038415, 0.8520014548322199},
                          {-0.43597996932032723, 0.97512954122798612, 0.75339846141394262},
                          {0.400133519714716, 0.69930190369076084, -0.0057572882127494562}}),
                  loopOf({{0.40013351913263939, 0.69930190334151487, -0.75339846141394262},
                          {-0.43597996990240384, 0.97512954087874015, -0.8520014548322199},
                          {0.96462558776683749, 0.40645819862113819, 0},
                          {-0.019174595221443713, 0.83095677092327258, 0.0057572882127494562}}),
                  loopOf({{-0.01917459440653646, 0.83095677109789556, -0.0},
                          {0.96462558858174474, 0.40645819879576117, 0.8520014548322199},
                          {-0.43597996908749659, 0.97512954105336314, 0.75339846141394262},
                          {0.40013351994754665, 0.69930190351613786, -0.0057572882127494562}})}));
        Case c3 = mk("caller eps 0.07, a short arc back to an edge's far end",
            Paths{loopOf({{-0.38307955237456182, 0.87162242654954447, 0.82346570322840962},
                          {0.87523349242427972, -0.1887995463630161, 0.21322742253728477},
                          {0.66625458055254216, -0.38192022869746833, 0},
                          {-0.52189399728559627, 0.49451154889041371, 0},
                          {0.36874399746278197, -0.97281697251477395, 0},
                          {0.068007124852225154, -0.190452472788458, 0},
                          {-0.18697781309544181, -0.66943210817179355, 0.82304196135416241},
                          {0.17006389310201109, 0.0438865690796999, -0.57400583565889884},
                          {0.83743123447240864, 0.91486762777381414, 0},
                          {0.21730803319030834, -0.63328175202370574, 0}}),
                  loopOf({{0.16482512488780543, -0.63810481923863449, 0.79194102368978014},
                          {0.66403233491577573, 0.49435139534043926, -0.88832669535196929},
                          {-0.49935439597648346, 0.11182891117967553, 0.16324483907552523}})},
            Paths{loopOf({{-0.044696307722472906, 0.64727322322809511, 0},
                          {-0.18801697675355444, -0.99616848701493566, 0},
                          {0.13589007277253828, 0.75190609876352532, -0.83791728306940616},
                          {0.89795941809068625, 0.0084326577564826088, 0},
                          {0.27972513651210917, -0.46140445978266631, -0.66948802652355255},
                          {-0.4156564827477256, -0.93338112550811658, 0},
                          {-0.64877188432131994, -0.015596061481746526, 0},
                          {0.082760364597632474, 0.91512198857680715, 0},
                          {0.74470958143052601, 0.091849107960171095, 0},
                          {-0.25079983939377781, 0.15325317804761407, 0}})});
        c3.eps = 0.07;
        cases.push_back(c3);
    }
    // Tied parameters: three horizontal lines eps / 2 apart across a vertical one, in the
    // six input orders; four rectangles moved by quarters of 4 eps.
    {
        Box b;
        b.xmin = -4;
        b.ymin = -4;
        b.xmax = 4;
        b.ymax = 4;
        const double e = tolerance(b);
        const int orders[6][3] = {{1, 2, 3}, {1, 3, 2}, {2, 1, 3}, {2, 3, 1}, {3, 1, 2}, {3, 2, 1}};
        for (const auto& order : orders) {
            static std::vector<std::string> names;
            names.push_back("tied parameters, order " + std::to_string(order[0]) + std::to_string(order[1]) + std::to_string(order[2]));
            Case c = mk(names.back().c_str(), Paths{genRect(-4, -4, 4, 4)});
            for (int k = 0; k < 3; ++k)
                c.open0.push_back(genOpen({pt(-2, order[k] * e), pt(2, order[k] * e)}));
            c.open0.push_back(genOpen({pt(0, -2), pt(0, 2)}));
            cases.push_back(c);
        }
        const double q = 4 * e;
        cases.push_back(mk("tied parameters, boundaries",
                           Paths{camclip::test::reversedCopy(genRect(-0.25 * q, 0.75 * q, 2 - 0.25 * q, 3 + 0.75 * q)),
                                 genRect(-0.75 * q, 0.25 * q, 2 - 0.75 * q, 2 + 0.25 * q),
                                 camclip::test::reversedCopy(genRect(-0.5 * q, 0.5 * q, 3 - 0.5 * q, 1 + 0.5 * q)),
                                 camclip::test::reversedCopy(genRect(0.75 * q, -q, 2 + 0.75 * q, 3 - q))}));
    }
    for (const Case& c : cases) {
        // The copies of arcs at their extremes take a few seconds a run: in the default suite in the
        // orientations 0, 1 and 7, in the long mode catalogue in all eight.
        const bool heavy = c.name.rfind("copies of an arc", 0) == 0 || c.name.rfind("caller eps 0.07", 0) == 0;
        if (!heavy || g_compareBelow == 8) {
            allOrientations(c, every);
            continue;
        }
        someOrientations(c, every, {0, 1, 7});
    }
    // The hard random sets and the verifier's crossings: in the default suite in orientation 1
    // (it swaps the axes), in the long mode catalogue in all eight.
    {
        const std::pair<std::uint64_t, long> named[] = {{31337, 129118}, {31337, 381208}, {123, 29438}, {77, 119628},
                                                        {77, 346638},    {2027, 15818},   {5, 29},      {5, 1718},
                                                        {77, 739},       {123, 50658},    {77, 40748}};
        for (const auto& n : named) {
            Case c = corpus::randomCase(n.first, n.second);
            c.name += " seed " + std::to_string(n.first) + " #" + std::to_string(n.second);
            someOrientations(c, every, {1});
        }
    }

    // A tangency is one vertex (G4.16): a line tangent to a circle.
    {
        Case lt = mk("line tangent to circle", Paths{genCircle(pt(0, 0), 3)});
        lt.open0.push_back(corpus::withTags(genOpen({pt(-5, 3), pt(5, 3)}), 200));
        static Workspace ws;
        for (int r = 0; r < 8; ++r) {
            const Case c = corpus::transformedCase(lt, r, 0);
            const std::string label = lt.name + ", orientation " + std::to_string(r);
            if (!runAndCheck(c, label, r < g_compareBelow ? every : RunOpts(), ws))
                continue;
            const Point t = orient8(pt(0, 3), r);
            const double tx = t.x - ws.arr.origin.x, ty = t.y - ws.arr.origin.y;
            int near = 0;
            for (const detail::Vertex& v : ws.arr.vertex)
                if (std::hypot(v.p.x - tx, v.p.y - ty) <= 1000.0 * ws.stats.eps)
                    ++near;
            GUARANTEE("G4.16 a tangency: vertices near the touch other than one", static_cast<double>(std::abs(near - 1)), 0.0);
            if (near != 1)
                fail(label, "G4.16 " + std::to_string(near) + " vertices near the touch");
        }
    }

    // Input whose points are all one point: every path collapses under the eps of the
    // domain's smallest box about the point, and is reported.
    {
        Path one;
        for (int k = 0; k < 4; ++k) {
            camclip::Vertex v;
            v.p = pt(3.25, -1.5);
            one.v.push_back(v);
        }
        one.closed = true;
        Path dot;
        camclip::Vertex v;
        v.p = pt(3.25, -1.5);
        dot.v.push_back(v);
        dot.closed = false;
        const Case c = mk("all points one point", Paths{one, dot});
        static Workspace ws;
        runAndCheck(c, c.name, every, ws);
        CHECK_MSG(ws.stats.eps > 0.0 && std::isfinite(ws.stats.eps), "all points one point: eps 0");
        CHECK_MSG(ws.stats.collapsedPaths >= 1 && ws.stats.liveEdges == 0, "all points one point: not collapsed");
        Report rep;
        detail::addToReport(ws.stats, rep);
        CHECK_MSG(rep.eps > 0.0 && rep.droppedSlivers >= 1, "all points one point: report");
    }

    // The edges of the input domain: a square and a circle scaled to the largest and the
    // smallest power of two that keep them inside, and one step beyond (refused, nothing kept).
    {
        const Case base = mk("domain edges", Paths{genRect(-1.5, 0.5, 2.5, 3.5)}, Paths{genCircle(pt(1, 2), 1.25)});
        int hi = 0, lo = 0;
        while (corpus::caseInDomain(corpus::transformedCase(base, 0, hi + 1)))
            ++hi;
        while (corpus::caseInDomain(corpus::transformedCase(base, 0, lo - 1)))
            --lo;
        CHECK_MSG(hi >= 240 && lo <= -240, "domain edges: the range of scales");
        static Workspace ws;
        for (const int k : {lo, hi}) {
            for (int r = 0; r < 8; ++r) {
                const Case in = corpus::transformedCase(base, r, k);
                runAndCheck(in, "domain edge 2^" + std::to_string(k) + ", orientation " + std::to_string(r), RunOpts(), ws);
                const Case out = corpus::transformedCase(base, r, k < 0 ? k - 1 : k + 1);
                runAndCheck(out, "domain edge, just outside", RunOpts(), ws);
            }
        }
    }

    // Weld (R1): within eps / 2 one vertex, beyond it two; no chaining; exactly eps / 2 welds.
    {
        Box b;
        b.xmin = -8;
        b.ymin = -8;
        b.xmax = 8;
        b.ymax = 8;
        const double e = tolerance(b);
        const Path sq = genRect(-8, -8, 8, 8);
        auto tri = [&](double dx) { return genPolygon({pt(0 + dx, 0), pt(4, 1), pt(4, -1)}); };
        static Workspace ws;
        for (const double d : {0.49, 0.5, 0.51}) {
            Case c = mk("weld", Paths{sq, tri(0)}, Paths{genPolygon({pt(d * e, 0), pt(-4, 1), pt(-4, -1)})});
            runAndCheck(c, "weld at " + std::to_string(d) + " eps", every, ws);
            const std::int32_t vp = ws.pathVertex[static_cast<std::size_t>(ws.firstPathVertex[1])];
            const std::int32_t vq = ws.pathVertex[static_cast<std::size_t>(ws.firstPathVertex[2])];
            CHECK_MSG((vp == vq) == (d <= 0.5), "weld: points " + std::to_string(d) + " eps apart");
            if (d == 0.5)
                CHECK(ws.stats.maxWeld == 0.5 * e);
        }
        Case c = mk("weld chain", Paths{sq, tri(0)},
                    Paths{genPolygon({pt(0.4 * e, 0), pt(-4, 1), pt(-4, -1)}), genPolygon({pt(0.8 * e, 0), pt(-3, 3), pt(-3, 2)})});
        runAndCheck(c, "weld chain", every, ws);
        const std::int32_t v1 = ws.pathVertex[static_cast<std::size_t>(ws.firstPathVertex[1])];
        const std::int32_t v2 = ws.pathVertex[static_cast<std::size_t>(ws.firstPathVertex[2])];
        const std::int32_t v3 = ws.pathVertex[static_cast<std::size_t>(ws.firstPathVertex[3])];
        CHECK_MSG(v1 == v2 && v3 != v1, "weld chain: the second welds to the first, the third does not");
    }

    // Scaling to the edges of the domain: a circle, and a corner 0.92 eps from another.
    {
        const Case circle = mk("circle", Paths{genCircle(pt(0, 0), 3)});
        const double e = std::ldexp(1.0, -30);
        const Case corner = mk("corner 0.92 eps", Paths{genRect(0, 0, 4, 4)},
                               Paths{genPolygon({pt(-0.7 * e, 0.6 * e), pt(4, 0), pt(4, 4), pt(0, 4)})});
        RunOpts far = every;
        far.scales = {-251, -60, 60, 240, 247};
        static Workspace ws;
        for (const Case* c : {&circle, &corner})
            runAndCheck(*c, c->name + " at the edges of the domain", far, ws);
        for (const int k : {-600, 600}) {
            runAndCheck(corpus::transformedCase(circle, 0, k), "circle beyond the domain", RunOpts(), ws);
            runAndCheck(corpus::transformedCase(corner, 0, k), "corner beyond the domain", RunOpts(), ws);
        }
    }

    // A drawing below the floor of the tolerance at 2^50: every path collapses, counted.
    {
        const double off = std::ldexp(1.0, 50);
        const Case c = mk("below the floor at 2^50",
                          Paths{genRect(off, off, off + 1, off + 1), genRect(off + 0.5, off + 0.5, off + 1.5, off + 1.5)},
                          Paths{genCircle(pt(off + 0.75, off + 0.75), 0.5)});
        static Workspace ws;
        runAndCheck(c, c.name, RunOpts(), ws);
        CHECK(ws.stats.eps == 8.0);
        CHECK(ws.stats.liveEdges == 0);
        CHECK_MSG(ws.stats.collapsedPaths == 3, "paths erased by the tolerance are counted");
        Report rep;
        detail::addToReport(ws.stats, rep);
        CHECK_MSG(rep.droppedSlivers == 3, "paths erased by the tolerance reach the report");
        const Case c0 = mk("the same at the origin", Paths{genRect(0, 0, 1, 1), genRect(0.5, 0.5, 1.5, 1.5)},
                           Paths{genCircle(pt(0.75, 0.75), 0.5)});
        runAndCheck(c0, c0.name, RunOpts(), ws);
        CHECK(ws.stats.collapsedPaths == 0 && ws.stats.liveEdges > 0);
    }

    // Identical squares in two channels: every live edge has two owners and dw (+-1, +-1); a
    // square and its reverse cancel.
    {
        static Workspace ws;
        const Case ident = mk("identical squares", Paths{genRect(0, 0, 3, 2)}, Paths{genRect(0, 0, 3, 2)});
        runAndCheck(ident, ident.name, every, ws);
        int good = 0;
        for (const Edge& e : ws.arr.edge) {
            if (e.flags & detail::EdgeRemoved)
                continue;
            const detail::Owner& o = ws.arr.owner[static_cast<std::size_t>(e.owner)];
            if (o.next >= 0 && ws.arr.owner[static_cast<std::size_t>(o.next)].next < 0 && e.dw[0] == e.dw[1] && (e.dw[0] == 1 || e.dw[0] == -1))
                ++good;
        }
        CHECK_MSG(good == ws.stats.liveEdges && good == 4, "identical squares: edges with two owners");
        const Case rev = mk("square and its reverse", Paths{genRect(0, 0, 3, 2), camclip::test::reversedCopy(genRect(0, 0, 3, 2))});
        runAndCheck(rev, rev.name, every, ws);
        CHECK_MSG(ws.stats.liveEdges == 0, "square and its reverse: live edges left");
        const Case sq = mk("square", Paths{genRect(0, 0, 3, 2)});
        runAndCheck(sq, sq.name, every, ws);
        CHECK_MSG(ws.stats.vertices == 4 && ws.stats.liveEdges == 4, "square: 4 vertices and 4 edges");
    }

    // The orientations of the square group are not a symmetry of node(): a circle given by two half arcs between its x-extremes has no cut
    // inside its segments; turned a quarter turn, its x-extremes lie inside them and cut it. So V,
    // E and F per component are compared across the scales 2^k (G4.11, bit for bit), and every
    // orientation is checked on its own.
    {
        const Case circ = mk("circle", Paths{genCircle(pt(0, 0), 3)});
        static Workspace ws;
        int v[2] = {0, 0};
        for (int r = 0; r < 2; ++r) {
            CHECK(runCase(corpus::transformedCase(circ, r, 0), ws) == Status::Ok);
            v[r] = ws.stats.vertices;
        }
        std::printf("a circle of two half arcs: %d vertices, a quarter turn: %d vertices\n", v[0], v[1]);
        CHECK_MSG(v[0] == 2 && v[1] == 4, "the circle and its quarter turn: 2 and 4 vertices expected");
    }

    // Invalid input.
    {
        Path bad = genRect(0, 0, 1, 1);
        bad.v[2].p.x = std::nan("");
        static Workspace ws;
        CHECK(runCase(mk("nan", Paths{bad}), ws) == Status::InvalidInput);
        CHECK(ws.arr.vertex.empty() && ws.arr.edge.empty());
    }
}

// ---- NodingOptions at the edges of their range.

void options()
{
    const Case c = mk("eps options", Paths{genRect(0, 0, 4, 4)}, Paths{genCircle(pt(2, 2), 1.5)});
    const std::vector<NodingPath> in = corpus::inputsOf(c);
    Box b;
    b.xmin = 0;
    b.ymin = 0;
    b.xmax = 4;
    b.ymax = 4;
    const double floor = minTolerance(b);
    Workspace ref, ws;
    NodingOptions o;
    o.eps = floor;
    CHECK(detail::node(in.data(), in.size(), o, ref) == Status::Ok);
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (const double bad : {inf, -inf, nan, -1.0, -floor, -0x1p-1074}) {
        o = NodingOptions();
        o.eps = bad;
        CHECK_MSG(detail::node(in.data(), in.size(), o, ws) == Status::InvalidInput, "eps option not finite or negative");
        CHECK(ws.arr.vertex.empty() && ws.arr.edge.empty());
        o = NodingOptions();
        o.epsScale = bad;
        CHECK_MSG(detail::node(in.data(), in.size(), o, ws) == Status::InvalidInput, "eps scale not finite");
    }
    for (const double bad : {0.0, -1.0}) {
        o = NodingOptions();
        o.epsScale = bad;
        CHECK_MSG(detail::node(in.data(), in.size(), o, ws) == Status::InvalidInput, "eps scale not positive");
    }
    o = NodingOptions();
    o.eps = 1e308;
    o.epsScale = 16;
    CHECK_MSG(detail::node(in.data(), in.size(), o, ws) == Status::InvalidInput, "eps times scale beyond DBL_MAX");
    for (const double s : {std::ldexp(1.0, -8), std::ldexp(1.0, -40), std::ldexp(1.0, -997)}) {
        for (const double callerEps : {0.0, 0.01}) {
            o = NodingOptions();
            o.eps = callerEps;
            o.epsScale = s;
            CHECK(detail::node(in.data(), in.size(), o, ws) == Status::Ok);
            if (callerEps == 0.0 || callerEps * s < floor) {
                CHECK_MSG(ws.stats.eps == floor, "eps scale below the floor");
                noteDifferences(differences(ref, ws, 0), "eps options", "a scale below the floor: not the arrangement at the floor");
            }
        }
    }
    o = NodingOptions();
    o.eps = ref.stats.eps;
    o.epsScale = 16;
    CHECK(detail::node(in.data(), in.size(), o, ws) == Status::Ok);
    CHECK(ws.stats.eps == 16 * floor);
    for (const double bad : {3.0, 0.75, 1.0 + 0x1p-52, 1e-300 * 3}) {
        o = NodingOptions();
        o.epsScale = bad;
        CHECK_MSG(detail::node(in.data(), in.size(), o, ws) == Status::InvalidInput, "eps scale not a power of two");
    }
    for (const double good : {0.5, 2.0, std::ldexp(1.0, -1000)}) {
        o = NodingOptions();
        o.epsScale = good;
        CHECK_MSG(detail::node(in.data(), in.size(), o, ws) == Status::Ok, "eps scale a power of two");
    }
}

// ---- G4.13 allocations of a warm run, G4.14 dw beyond int16, the workspace.

void allocationsOverflowWorkspace()
{
    {
        std::vector<Case> cases;
        cases.push_back(mk("circle and rectangle", Paths{genCircle(pt(0, 0), 3), genRect(-1, -1, 4, 2)}));
        cases.push_back(mk("digitised outline", Paths{camclip::test::genDigitisedOutline(7, 1500)}));
        Case c = mk("pencil 100 gap eps", Paths());
        Box pb;
        pb.xmin = -7;
        pb.ymin = -7;
        pb.xmax = 7;
        pb.ymax = 7;
        c.open0 = camclip::test::genPencil(100, pt(0, 0), 7, tolerance(pb));
        cases.push_back(c);
        cases.push_back(corpus::randomCase(77, 429518));
        for (const Case& k : cases) {
            const std::vector<NodingPath> in = corpus::inputsOf(k);
            NodingOptions opt;
            opt.eps = k.eps;
            Workspace ws;
            CHECK(detail::node(in.data(), in.size(), opt, ws) == Status::Ok);
            CHECK(detail::node(in.data(), in.size(), opt, ws) == Status::Ok);
            g_allocations = 0;
            g_countAllocations = true;
            const Status st = detail::node(in.data(), in.size(), opt, ws);
            g_countAllocations = false;
            CHECK(st == Status::Ok);
            std::printf("warm run, %s: %ld heap allocations (%d pieces, %d vertices)\n", k.name.c_str(), g_allocations, ws.stats.pieces,
                        ws.stats.vertices);
            if (!GUARANTEE("G4.13 heap allocations of a warm noding run", static_cast<double>(g_allocations), 0.0))
                fail(k.name, "allocations in a warm run");
        }
    }
    // G4.14: n coincident copies of a square in one channel: dw +-n on its four edges; int16
    // holds -32767 .. 32767 here (-32768 is refused too, so that a reversed operand's dw
    // is representable).
    {
        const Path sq = genRect(0, 0, 1, 1);
        long wrong = 0;
        for (const int n : {32767, 32768, 32769}) {
            const Paths copies(static_cast<std::size_t>(n), sq);
            std::vector<NodingPath> in(copies.size());
            for (std::size_t i = 0; i < copies.size(); ++i)
                in[i].path = &copies[i];
            Workspace ws;
            NodingOptions opt;
            const auto t0 = std::chrono::steady_clock::now();
            const Status st = detail::node(in.data(), in.size(), opt, ws);
            const bool fits = st == Status::Ok;
            if (fits != (n == 32767))
                ++wrong;
            if (fits) {
                int live = 0;
                for (const Edge& ed : ws.arr.edge) {
                    if (ed.flags & detail::EdgeRemoved)
                        continue;
                    ++live;
                    if (!(ed.dw[0] == n || ed.dw[0] == -n) || ed.dw[1] != 0)
                        ++wrong;
                }
                if (live != 4)
                    ++wrong;
            } else if (st != Status::InvalidInput || ws.stats.windingOverflow == 0 || !ws.arr.edge.empty()) {
                ++wrong;
            }
            std::printf("%d coincident squares: %s, %d overflow, %.2f s\n", n, fits ? "Ok" : "refused", ws.stats.windingOverflow, since(t0));
        }
        GUARANTEE("G4.14 dw beyond int16 stored or refused wrongly", static_cast<double>(wrong), 0.0);
    }
    // The workspace: reuse, release, a small case after a large one.
    {
        Case big = mk("digitised outline x 2", Paths{camclip::test::genDigitisedOutline(7, 1500)},
                      Paths{corpus::shiftedBy(camclip::test::genDigitisedOutline(8, 1500), 0.37, -0.21)});
        Workspace& ws = detail::threadWorkspace();
        const auto t0 = std::chrono::steady_clock::now();
        CHECK(runCase(big, ws) == Status::Ok);
        std::printf("digitised outline x 2: %d pieces, %lld pairs, %lld crossings, %d vertices, %d live edges, %.1f ms, workspace %.1f MB\n",
                    ws.stats.pieces, ws.stats.xPairs, ws.stats.xCrossings, ws.stats.vertices, ws.stats.liveEdges, 1000.0 * since(t0),
                    static_cast<double>(ws.bytes()) / 1048576.0);
        checkTopology(ws, big.name);
        checkDrawings(ws, big.name);
        Workspace copy;
        runCase(big, copy);
        noteDifferences(differences(ws, copy, 0), big.name, "workspace reuse");
        const std::size_t cap = ws.arr.vertex.capacity();
        runCase(big, ws);
        CHECK(ws.arr.vertex.capacity() == cap);
        // Released above the limit, kept below it.
        const std::size_t held = ws.bytes();
        CHECK(held > 0);
        CHECK(detail::endCall(ws) == (held > detail::workspaceLimit));
        runCase(big, ws);
        CHECK(!detail::endCall(ws, ws.bytes()));
        CHECK(detail::endCall(ws, 1024));
        CHECK(ws.bytes() < 1024);
        runCase(big, ws);
        noteDifferences(differences(ws, copy, 0), big.name, "after release");
        const Case small = corpus::randomCase(99, 3);
        Workspace fresh;
        runCase(small, ws);
        runCase(small, fresh);
        noteDifferences(differences(ws, fresh, 0), small.name, "a small case after a large one");
    }
}

// ---- G4.15: the oracle's distance to short and flat arcs against exact samples.

void distanceHelper()
{
    // The samples in the tests' reference type (long double on x87, else a double-double),
    // whose error is far below the slack below.
    using camclip::test::Real;
    using std::atan2;
    using std::cos;
    using std::fabs;
    using std::sin;
    using std::sqrt;
    corpus::Rng rng(20261201);
    const double eps = 1.0;
    long disagree = 0, cases = 0;
    double worst = 0.0;
    for (int i = 0; i < 400; ++i) {
        // An arc of length 0.3 to 3 eps on a circle of radius 2^0 .. 2^40 eps (short arcs of a
        // small circle, and flat arcs of a large one), inside the upper or the lower half.
        const double R = std::ldexp(1.0, rng.range(0, 40)) * rng.uniform(1.0, 2.0);
        const double len = rng.uniform(0.3, 3.0);
        const double span = std::min(len / R, 2.5);
        const int half = rng.coin() ? 1 : -1;
        const double mid = half > 0 ? rng.uniform(0.6, 2.5) : -rng.uniform(0.6, 2.5);
        const double t1 = mid - 0.5 * span * (half > 0 ? 1 : -1), t2 = mid + 0.5 * span * (half > 0 ? 1 : -1);
        const double cx = rng.uniform(-4, 4), cy = rng.uniform(-4, 4);
        // Counter-clockwise from a to b: in the upper half x decreases, in the lower it increases.
        const Real thA = std::min(t1, t2), thB = std::max(t1, t2);
        const Point a = pt(static_cast<double>(cx + R * cos(thA)), static_cast<double>(cy + R * sin(thA)));
        const Point b = pt(static_cast<double>(cx + R * cos(thB)), static_cast<double>(cy + R * sin(thB)));
        const double bulge = std::tan(static_cast<double>((thB - thA) / 4));
        if (!(bulge > 0.0) || (a.x == b.x && a.y == b.y))
            continue;
        OPiece P;
        P.c = oseg(a, b, bulge, eps);
        if (!P.c.circle)
            continue;
        P.half = half;
        P.axis = 0;
        P.s = op(a);
        P.e = op(b);
        P.dir = sg(P.e.x - P.s.x);
        // The arc must lie in the half (both ends; it is shorter than half a turn).
        if (P.dir == 0 || half * sg(P.s.y - qr(P.c.Cy)) < 0 || half * sg(P.e.y - qr(P.c.Cy)) < 0)
            continue;
        OPrim A;
        A.kind = 1;
        A.p = P.s;
        A.q = P.e;
        A.piece = &P;
        // The exact circle in Real, and its samples.
        const Real ccx = xo::approxReal(P.c.Cx), ccy = xo::approxReal(P.c.Cy), rr = sqrt(xo::approxReal(P.c.r2));
        const Real phA = atan2(static_cast<Real>(a.y) - ccy, static_cast<Real>(a.x) - ccx);
        Real phB = atan2(static_cast<Real>(b.y) - ccy, static_cast<Real>(b.x) - ccx);
        while (phB < phA)
            phB += 2 * camclip::test::realPi();
        const int N = 20000;
        for (int k = 0; k < 12; ++k) {
            // A point near the arc, its ends, or its middle, within 2 eps.
            const Real ph = phA + (phB - phA) * static_cast<Real>(rng.uniform(-0.6, 1.6));
            const Real off = static_cast<Real>(rng.uniform(-2.0, 2.0));
            const Point w = pt(static_cast<double>(ccx + (rr + off) * cos(ph)), static_cast<double>(ccy + (rr + off) * sin(ph)));
            Real best = 1e300L;
            for (int s = 0; s <= N; ++s) {
                const Real f = phA + (phB - phA) * s / N;
                const Real x = ccx + rr * cos(f) - w.x, y = ccy + rr * sin(f) - w.y;
                best = std::min(best, sqrt(x * x + y * y));
            }
            // Sampling error: at most half the spacing of the samples, plus the rounding of the
            // Real points (relative 2^-60 of the radius on x87, far less in DD).
            const Real slack = 0.5L * rr * (phB - phA) / N + rr * 0x1p-58L + 0x1p-40L;
            const double thr = rng.uniform(0.05, 2.0);
            const QS r = qd(thr), r2 = qd(thr * thr);
            long double ad = 0.0L;
            const int sgn = distanceSign(A, op(w), r, r2, &ad);
            const double diff = static_cast<double>(fabs(ad - best));
            ++cases;
            worst = std::max(worst, diff - static_cast<double>(slack));
            if (best - slack > thr && sgn <= 0)
                ++disagree;
            if (best + slack < thr && sgn >= 0)
                ++disagree;
            if (diff > static_cast<double>(slack) + std::ldexp(1.0, -12)) {
                char buf[200];
                std::snprintf(buf, sizeof buf, "R %.3g, length %.3g: oracle %.12Lg, samples %.12Lg", R, len, ad, static_cast<long double>(best));
                fail("G4.15", buf);
            }
        }
    }
    GUARANTEE("G4.15 short and flat arcs: |oracle - samples| - slack [eps]", std::max(0.0, worst), std::ldexp(1.0, -12));
    GUARANTEE("G4.15b short and flat arcs: exact decision against the samples", static_cast<double>(disagree), 0.0);
    std::printf("G4.15: %ld points against arcs of radius 1 to 2^41 eps and length 0.3 to 3 eps\n", cases);
}

// ---- The catalogue and the random sets.

bool largeCase(const std::string& name)
{
    return name.rfind("pencil 1000", 0) == 0 || name.rfind("closed pencil 1000", 0) == 0 || name == "1000 diagonal lines" ||
           name == "tangent circle family 50" || name == "concentric circle family 100";
}

bool g4Pencil(const std::string& name)
{
    return name == "pencil 1000 gap eps/4" || name == "pencil 1000 gap eps" || name == "pencil 1000 gap 4 eps";
}

void catalogueSmall()
{
    RunOpts o;
    o.compare = true;
    o.scales = {-10, 10, -250, 250};
    const auto tc = std::chrono::steady_clock::now();
    for (const Case& c0 : corpus::catalogue(false)) {
        if (largeCase(c0.name))
            continue;
        // The pencils of 100 lines take most of the catalogue's time: in the default suite only
        // the open pencil of 150 lines below; all of them in the mode catalogue.
        if (g_compareBelow < 8 && c0.name.find("pencil 100 ") != std::string::npos)
            continue;
        someOrientations(c0, o, {0});
    }
    std::printf("  the catalogue without its large cases: %.1f s\n", since(tc));
    // The open pencils of the verifier: 150 lines at gap 0.1 eps, 300 at 0.15 eps, 400 at
    // eps / 4, every check in all eight orientations (hard case (e)): the 150 lines in the default
    // suite, all three in the long mode catalogue.
    Box b7;
    b7.xmin = -7;
    b7.ymin = -7;
    b7.xmax = 7;
    b7.ymax = 7;
    const double e7 = tolerance(b7);
    const struct {
        int n;
        double gap;
    } pencils[3] = {{150, 0.1}, {300, 0.15}, {400, 0.25}};
    RunOpts p;
    p.scales = {-10, 10};
    for (const auto& pc : pencils) {
        Case c0;
        char name[96];
        std::snprintf(name, sizeof name, "open pencil %d gap %g eps", pc.n, pc.gap);
        c0.name = name;
        const Paths lines = camclip::test::genPencil(pc.n, pt(0, 0), 7, pc.gap * e7);
        for (std::size_t i = 0; i < lines.size(); ++i)
            c0.open0.push_back(corpus::withTags(lines[i], 200 + static_cast<int>(i)));
        if (pc.n != 150 && g_compareBelow < 8)
            continue;
        const auto t0 = std::chrono::steady_clock::now();
        allOrientations(c0, p);
        std::printf("  %s, 8 orientations: %.1f s\n", name, since(t0));
    }
}

// The 1,000-line pencils of G4 (gaps eps / 4, eps, 4 eps): every orientation, compared at 2^-10
// and 2^10; orientation 1 compared at every scale 2^k, k in {-250, -200, ..., 250}.
void pencils1000(long part, int only)
{
    long k = 0;
    for (const Case& c0 : corpus::catalogue(true)) {
        if (!g4Pencil(c0.name))
            continue;
        if (++k != part && part != 0)
            continue;
        const auto t0 = std::chrono::steady_clock::now();
        RunOpts o;
        o.scales = {-10, 10};
        static Workspace ws;
        for (int r = 0; r < 8; ++r) {
            if (only >= 0 && r != only)
                continue;
            RunOpts q = o;
            if (r == 1) {
                q.scales = everyScale();
                q.scales.push_back(-10);
                q.scales.push_back(10);
            }
            runAndCheck(corpus::transformedCase(c0, r, 0), c0.name + ", orientation " + std::to_string(r), q, ws);
        }
        std::printf("  %s: %.1f s\n", c0.name.c_str(), since(t0));
    }
}

// part 0: everything; part k > 0: only the k-th of the parts (the large catalogue cases in the
// catalogue's order, the tangency of the fifty circles, the two named F8 cases), so that they can
// be run side by side. only >= 0: the large catalogue cases in that orientation alone (the closed
// pencil of 1,000 lines takes most of the time of this mode); the other parts ignore it.
void largeRest(long part, int only)
{
    RunOpts o;
    o.scales = {-10, 10};
    long k = 0;
    for (const Case& c0 : corpus::catalogue(true)) {
        if (!largeCase(c0.name) || g4Pencil(c0.name))
            continue;
        if (++k != part && part != 0)
            continue;
        const auto t0 = std::chrono::steady_clock::now();
        allOrientations(c0, o, only);
        std::printf("  %s: %.1f s\n", c0.name.c_str(), since(t0));
    }
    // The fifty tangent circles: a tangency is one vertex (G4.16).
    if (++k == part || part == 0) {
        const Case fam = mk("tangent circle family 50", camclip::test::genTangentCircles(50, pt(-4, 0), 0.01, 1.1));
        static Workspace ws;
        for (int r = 0; r < 8; ++r) {
            const Case c = corpus::transformedCase(fam, r, 0);
            if (runCase(c, ws) != Status::Ok)
                continue;
            const Point t = orient8(pt(-4, 0), r);
            const double tx = t.x - ws.arr.origin.x, ty = t.y - ws.arr.origin.y;
            int near = 0;
            for (const detail::Vertex& v : ws.arr.vertex)
                if (std::hypot(v.p.x - tx, v.p.y - ty) <= 1000.0 * ws.stats.eps)
                    ++near;
            GUARANTEE("G4.16 a tangency: vertices near the touch other than one", static_cast<double>(std::abs(near - 1)), 0.0);
            if (near != 1)
                fail(fam.name, "G4.16 " + std::to_string(near) + " vertices near the touch, orientation " + std::to_string(r));
        }
    }
    // F8 seed 31337 #29278 and the arc copies F8 seed 77 #429518: every orientation at every
    // scale, and moved far; the oracle on the scaled runs too.
    for (const auto& n : kF8Cases) {
        if (++k != part && part != 0)
            continue;
        Case c = corpus::randomCase(n.first, n.second);
        c.name += " seed " + std::to_string(n.first) + " #" + std::to_string(n.second);
        const auto t0 = std::chrono::steady_clock::now();
        g_labelSamples = 64;
        everyScaleAndMoved(c, true);
        g_labelSamples = 16;
        std::printf("  %s, every orientation and scale: %.1f s\n", c.name.c_str(), since(t0));
    }
}

// count F8 cases of one seed (indices 8, 18, 28, ...), each in every orientation.
void randomF8(std::uint64_t seed, long count, long first = 0, int orientations = 8)
{
    static Workspace ws;
    for (long i = first; i < first + count; ++i) {
        const long index = 10 * i + 8;
        const Case base = corpus::randomCase(seed, index);
        RunOpts o;
        o.compare = i % 16 == 0;
        if (i % 64 == 0)
            o.scales = {-250, 250};
        for (int r = 0; r < orientations; ++r) {
            char label[96];
            std::snprintf(label, sizeof label, "F8 seed %llu #%ld, orientation %d", static_cast<unsigned long long>(seed), index, r);
            runAndCheck(corpus::transformedCase(base, r, 0), label, o, ws);
        }
        if ((i + 1 - first) % 50 == 0)
            std::printf("  F8 seed %llu: %ld cases done (to #%ld)\n", static_cast<unsigned long long>(seed), i + 1 - first, index);
    }
}

// count random cases of every family of one seed (case i in orientation i mod 8).
void randomAll(std::uint64_t seed, long count)
{
    static Workspace ws;
    for (long i = 0; i < count; ++i) {
        const Case base = corpus::randomCase(seed, i);
        RunOpts o;
        o.compare = i % 16 == 0;
        if (i % 50 == 0)
            o.scales = {-250, -60, 60, 250};
        char label[96];
        std::snprintf(label, sizeof label, "seed %llu #%ld (%s), orientation %ld", static_cast<unsigned long long>(seed), i, base.name.c_str(),
                      i % 8);
        runAndCheck(corpus::transformedCase(base, static_cast<int>(i % 8), 0), label, o, ws);
    }
}

} // namespace

int main(int argc, char** argv)
{
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    const camclip::test::Args args = camclip::test::parseArgs(argc, argv, 5, 20);
    g_trace = std::getenv("T_NODING_TRACE") != nullptr;
    const std::string mode = argc > 3 ? argv[3] : "short";
    const auto t0 = std::chrono::steady_clock::now();
    const std::uint64_t seeds[] = {5, 2027, 31337, 77, 123};
    if (mode == "short") {
        g_compareBelow = 1;
        distanceHelper();
        options();
        allocationsOverflowWorkspace();
        std::printf("  the distance helper, the options, allocations, int16, the workspace: %.1f s\n", since(t0));
        hardCases();
        std::printf("  the hard cases: %.1f s\n", since(t0));
        catalogueSmall();
        std::printf("  the catalogue without its large cases: %.1f s\n", since(t0));
        // The named F8 cases (in every orientation and at every scale: t_noding_long_large), the
        // random F8 cases (t_noding_long_f8_*) and the random cases of every family
        // (t_noding_long_catalogue) run in the long tests.
    } else if (mode == "pencils") {
        pencils1000(argc > 4 ? std::atol(argv[4]) : 0, argc > 5 ? std::atoi(argv[5]) : -1);
    } else if (mode == "large") {
        largeRest(argc > 4 ? std::atol(argv[4]) : 0, argc > 5 ? std::atoi(argv[5]) : -1);
    } else if (mode == "catalogue") {
        // The hard cases and the catalogue with their comparisons in every orientation, the
        // named F8 cases in three orientations compared at 2^-10 and 2^10, and random cases of
        // every family of each seed.
        hardCases();
        catalogueSmall();
        RunOpts o;
        o.compare = true;
        o.scales = {-10, 10};
        g_labelSamples = 64;
        for (const auto& n : kF8Cases) {
            Case c = corpus::randomCase(n.first, n.second);
            c.name += " seed " + std::to_string(n.first) + " #" + std::to_string(n.second);
            someOrientations(c, o, {0, 1, 7});
        }
        g_labelSamples = 16;
        for (const std::uint64_t s : seeds) {
            randomF8(s, 1, 0, 2);
            randomAll(s, 5);
        }
    } else if (mode == "f8") {
        randomF8(args.seed, args.count, argc > 4 ? std::atol(argv[4]) : 0);
    } else {
        std::printf("usage: %s [seed] [count] [short | pencils | catalogue | large | f8] [first]\n", argv[0]);
        return 2;
    }
    std::printf("runs %ld (%ld with the drawing oracle, %ld of them all pairs, largest %ld primitives): %lld vertices, %lld live "
                "edges, %lld primitives, %lld primitive pairs, %lld separation tests, %ld components, %ld faces, largest fan %d, "
                "label points %ld of %ld drawn; node() %.1f s, oracle %.1f s, all %.1f s\n",
                g_tot.runs, g_tot.oracleRuns, g_tot.allPairRuns, g_tot.maxPrims, g_tot.vertices, g_tot.live, g_tot.prims, g_tot.pairs,
                g_tot.sepTested, g_tot.components, g_tot.faces, g_tot.maxDegree, g_tot.labelUsed, g_tot.labelSamples, g_tot.nodeSeconds,
                g_tot.oracleSeconds, since(t0));
    const XFamilyStats* st = xKernelStats();
    for (int f = 0; f < static_cast<int>(XFamily::Count); ++f) {
        const long long all = st[f].stage0 + st[f].stage1 + st[f].exact;
        if (all > 0)
            std::printf("  X%d: %lld decisions, stage 0 %.1f %%, stage 1 %.1f %%, exact %.2f %%\n", f + 1, all,
                        100.0 * static_cast<double>(st[f].stage0) / static_cast<double>(all),
                        100.0 * static_cast<double>(st[f].stage1) / static_cast<double>(all),
                        100.0 * static_cast<double>(st[f].exact) / static_cast<double>(all));
    }
    return camclip::test::finish();
}
