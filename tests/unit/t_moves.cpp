// CamClip v1. SPDX-License-Identifier: MIT
//
// Gate G6 of the noding method: the moves (arr/moves.cpp, steps 12 and 13 of node),
// Theorems 9 to 11, contract item K11 of arr/noding.h.
//
// Every run here is made twice: without the moves (setNodingMovesForTest(false): the arrangement
// of steps 1 to 11 and 14, whose edges are the edges of the run with the moves, since a move adds
// and changes no edge) and with them, under the check switch (setNodingMoveCheckForTest: every
// search of M1 checked at the owner's turn, and the post-condition of M2 at the end, against a
// brute force over every edge).
//
//   G6.1   (Theorem 10, M1) searches of M1 whose answer differs from the brute force at the
//          owner's turn (found where none exists, none where one exists, another least largest
//          key, a longer walk, an edge outside H_o or not a walk from v_s to v_e)          0
//          G6.1b (K11 (M2c)) the same for the search of M2 from a chain of two edges or
//          more, at its turn                                                            0
//   G6.2   (Theorem 10, M2) live edges with a non-strut owner whose H_e, after M2, still holds a
//          walk between their ends (brute force over every edge)                       0
//   G6.3   (Theorem 9) owner records on an edge that is neither of the owner's own walk (an edge
//          of one of its pieces, in the piece's direction) nor inside T_o = N(S_o, 4) (X10);
//          and NodingStats::moveDefects                                                  0
//   G6.4   (K7, Lemma M (a)) dw out of balance at a vertex; an edge whose dw is not the sum of
//          the directions of its records that are neither Open nor Strut; an input segment
//          whose records are not one walk from the owner of its start to that of its end (owners
//          by the oracle); an edge with an Open record removed                         0
//   G6.5   (Theorem 11) on the copies
//          (below): copy segments o that satisfy Q1 to Q3 against a Pi of the first drawing of
//          rank below o's: one segment S, or else a chain of 2 to 6 consecutive segments of one
//          path (Q1 and Q2 decided exactly by X10 on curve parts with delta_M = 3/2, chainQ12:
//          every point of S_o within 3/2 of Pi, and every point of a superset of the part of Pi
//          between the points nearest to the ends of S_o within 3/2 of S_o; for an arc only the
//          part between those points, not the whole arc; Q3: no segment of Pi moved in M1)
//          and (a) did not move in M1 although their walk is not empty (v_s != v_e), or, with an
//          empty walk (v_s = v_e), were not skipped or rode on an edge before the moves (v_s and
//          v_e the owners of the end points, by the oracle; not the welded vertices va,
//          vb), or (b) ride after the moves on an edge with a key not below their rank or outside
//          T_o, or (c) have an edge of their walk before the moves that carried o and no other
//          record (no strut) still live, or (d) have an edge of their walk before the moves that
//          carried o and struts only still live with struts only                 0
//          Reported (Theorem 11 (d)): the edges of o's walk before the moves that carried o and
//          struts only and are live after them: with o and a strut of rank below o's (o's new
//          walk runs over them); without o, with a segment of higher rank
//          that moved in M1 (its walk of M1 runs over them: fine #189, 41 to 48 per
//          seed in the verifier's probes); or otherwise (owners put on them by a move of M2)
//          Regression (part 1): the empty walk decided by the owners both ways (a circle
//          and its copy; a loop of fine detail and its copies), and (d) kept by a later move of
//          M1; each kind met (> 0)
//   G6.6   copy segments outside Q1 to Q3 on the copies of the corpus and the chains at scale 1
//          in every orientation (a construction defect: the copies are built inside the class of
//          Theorem 11; a run moved to 2^249 is a new input whose segments outside it are counted,
//          not gated)                                                                    0
//   G6.7   (reported, not gated: the face sentence of K11 is false)
//          per copy segment o under Theorem 11 (Q1 to Q3 against its Pi, the segments of the
//          first drawing of G6.5): the live edges with a record of o and none of a segment of
//          its Pi, how many of them do not lie inside D(v', 4) for one corner v' of the copy (an
//          input point of it), decided exactly for every drawing by the oracle (cornerDisc: the
//          largest distance from v' of a spoke or a line part is at an end; of a part of a
//          circle, at an end or at the point of the circle farthest from v' where the part holds
//          it; small fillets and narrow slots included), and G6.7b their worst reach (the largest
//          distance of the drawing from its nearest corner, sampled, in eps);
//          G6.7c the thin faces (bounded, area at most eps times the perimeter, in long double):
//          how many do not lie inside D(v', 4) of one corner (exactly, as G6.7), and their worst
//          reach. Per family: the corpus, the offsets, and the three classes below
//          (acute inward offsets, with the reach against the bound
//          d / sin(theta / 2) of the sharpest corner; thin features below 3 eps with small
//          fillets and narrow slots; loops that cross themselves and shapes crossed by a third
//          path, with copies); in class (2) also the thin faces of the first drawing alone in
//          the same run (the far thin face of a rectangle 2 eps wide is its own)
//   G6.8   (Corollary 11a (ii)) offsets by d <= 3/2 along their source (a rectangle and a slot
//          offset inwards: parallel lines and concentric arcs, exact; and the acute inward
//          offsets): offset segments that do not satisfy G6.5                             0
//   G6.9   (gate G4 after the moves) status other than Ok on any run here               0
//   G6.10 the regression of the kernel errors: a failure injected into every
//          decision of X1, X5 and X11 of a case with crossings and crossing struts
//          (xKernelFailForTest) that node() or construct() answers with Status::Ok, or with
//          NodingStats::kernelErrors 0; the case without injection not Ok or with errors  0
//          G6.10b the same for every decision of every family that node() decides
//          (X1 to X7, X10, X11; a family with no decision there fails) on a copy with moves, one
//          workspace used again and again (a failed X7 decision crashed the process in the sort
//          of computeCellVisits)                                                        0
//          G6.10c xSort under comparators that are no order: results not a permutation; the
//          rotation with an X8 failure injected into each of its decisions: errors not counted 0
//          G6.10d X9 (the ray sums of the labels), on the
//          spokes of the copy: an injected failure not counted once, not answered 0, or
//          changing another answer                                                      0
//   G6.11  moves onto the empty walk and NodingStats::moveDefects
//          on the configuration nearest to a closed walk and on random sub-eps loops     0
//          G6.11b each defect path of moves.cpp taken once (setNodingMoveDefectForTest)
//          and answered with a result: node() must fail with InvalidInput               0
//   G6.12  (K1 to K4 after the moves) the exact planarity of drawing_oracle.h on every run of
//          the copies, the offsets, the three classes and G6.11 (it shares no code with the
//          kernel)                                                                       0
//   G6.13  (K9, Theorem 9) labels against the input's winding numbers at sample points farther
//          than 4 eps from the input (drawing_oracle.h), on the same runs: 24 uniform in the box
//          and 24 in the band 4 to 6 eps from the input, where a move can change a label (a
//          uniform point lands there with a probability of about 2e-7)                  0
//          G6.13b the band finds the wrong labels of an arrangement mutated as a wrong move
//          would (the dw of a square of side 16 eps inside a pocket negated): found     > 0
//   G6.14  (K12 with the moves) in long mode, every copy and offset in
//          every orientation at every scale 2^k compared with scale 1 bit for bit: vertices
//          scaled exactly; weights, visits, edges, keys, owners, their segments and the results
//          of M1 the same                                                               0
//
// Reported, not gated: the faces left. A face of the live edges is
// traced on the rotation (next edge clockwise at the head); it is a thin face if it is bounded
// (counter-clockwise) and its area is at most eps times its perimeter (G12's sliver measure; the
// area and length of the drawings measured in doubles, arcs sampled). Counted with and without
// the moves, per family: the copies (G6.7c), F8 seed 31337 #29278, and the random families of the
// corpus.
//
// The copies (G6): the CAM corpus (a pocket rectangle, a rounded rectangle, a slot,
// a circle as two half arcs, the base loops of two F8 cases, two loops that cross themselves:
// the verifier's case c23 and one with arcs) with caller eps 2^-24 and a copy
// moved by delta in {1/16, 1/4, 1/2, 1, 5/4, 3/2} eps in 16 directions (k pi / 8), the move
// shortened by 2^-20 of itself so that the rounding of the copy's points keeps it within delta
// (Q1 and Q2 are then decided exactly by G6.6), also reversed and with a rotated start, in
// channel 0 or 1. Modes: short (the default suite) runs each (shape, delta, direction) once, in
// the orientation direction mod 8, reversed and rotated by the direction's bits, and the
// offsets in every orientation; long (t_moves_long) runs every combination of reversal and
// rotated start, and the offsets, in all 8 orientations, each with every check at scale 1,
// at every scale 2^k, k in {-250, -200, ..., 250}, compared with scale 1 (G6.14), and at every
// scale (1 included) moved by (2^249, -2^249) and by (2^(k + 40), -2^(k + 40)) with every check
// ("every scale"); plus G6.11 on 2,000 random cases, the
// reports on more random cases, and random loops that cross themselves with a copy (24 in short
// mode, 1,500 in long mode), each with every check of the copies.
//
// Outside the class of Theorem 11, measured: each shape with a
// copy and a copy of that copy (the outer one farther than 3/2 from the source), and with one copy
// at 2 to 3 eps; every segment of every path an o against a Pi of lower rank on any path, G6.5,
// G6.9, G6.12 and G6.13 gated on every run; the faces reported per family.
//
// Three classes of hard inputs, permanent cases with every check of
// the copies (G6.1 to G6.6, G6.8, G6.9, G6.12, G6.13 gated; G6.7 to G6.7c reported per class):
//   (1) acute inward offsets: isosceles triangles with an apex half-angle from 0.7 to 45 degrees
//       and their inward offsets by d in {1/16, ..., 3/2} eps (the verifier's triangle
//       (-6, -3) (6, 0) (-6, 3) among them), and random convex polygons with random inward
//       offsets; the reach of the thin faces against d / sin(theta / 2) of the sharpest corner;
//   (2) features narrower than 3 eps (rectangles 1/2 to 2.9 eps wide, slots 1 to 2.9 eps wide, a
//       needle triangle 3 eps at its base), small fillets (rounded rectangles with corners of
//       2, 5 and 8 eps), narrow slots (3, 6, 10 eps) and a circle of radius 5 eps, with copies
//       as above; the verifier's rectangle 2 eps wide with copies at 1, 5/4, 1.38 and 3/2 eps
//       in all 16 directions, in every mode (part 2 of the long gate), where the opposite wall
//       is itself a Pi of the copy; and short rectangles 2.5 by 33.55 eps and 2.129 by 87.41
//       eps with the same copies (part 2), where the class shows: an edge of the copy
//       without its Pi along the whole feature;
//   (3) loops that cross themselves with a copy (the random section, every loop
//       taken), and a pocket, a rounded rectangle, a slot or a circle with a copy and a third
//       path, a regular polygon, crossing both (the verifier's mode "cross").
// Short mode: (1) every triangle and d once and 8 random polygons, (2) each shape and delta once,
// (3) 24 loops and 12 crossed shapes; long mode: (1) and (2) in every orientation, scale and
// move as the copies (in four directions for (2); the short rectangles in every orientation at
// scale 1), 300 random polygons, 1,500 loops and 400 crossed shapes.
//
// The empty-walk cases, with every check of the copies:
//   chains: a random star loop whose sides are cut into 1 to 4 consecutive segments, with a copy
//       of the uncut loop moved by up to 3/2 eps (24 in short mode, 300 in long mode, part 1;
//       strict: G6.6 gates every copy segment); gated also that some copy segment is decided
//       with a chain Pi (> 0);
//   an empty walk: the verifier's copy segment 0.596 eps long whose ends are welded into one
//       vertex (v_s = v_e), at eps 2^-176 and 2^-24, in all 8 orientations (part 0); gated also
//       that every run has such a segment under Theorem 11.
//
// Arguments: [seed] [random cases per seed for the report] [short | long] [part/parts]. With
// part/parts the copies, the triangles of (1) and the shapes of (2) are split by their index
// modulo parts, G6.10, G6.11, the band and the empty-walk cases run in
// part 0, the offsets, the chains and the random polygons of (1) in part 1, the reports and the
// short rectangles of (2) in part 2 and the loops and crossed shapes of (3) in part 3 (all in
// part 0 when there are fewer parts); the parts together are the whole gate (ctest:
// t_moves_long, t_moves_long_1 to _3).

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <initializer_list>
#include <map>
#include <string>
#include <vector>

#include "arr/noding.h"
#include "arr/workspace.h"
#include "check.h"
#include "drawing_oracle.h"
#include "gen.h"
#include "noding_corpus.h"
#include "noding_oracle.h"

using namespace camclip;
using camclip::detail::Edge;
using camclip::detail::NodingOptions;
using camclip::detail::NodingPath;
using camclip::detail::Workspace;
using camclip::detail::XSeg;
using camclip::detail::XPieceRec;
using camclip::detail::XOwnerRef;
using corpus::Case;

namespace {

double since(std::chrono::steady_clock::time_point t)
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
}

void fail(const std::string& label, const std::string& what) { CHECK_MSG(false, label + ": " + what); }

inline std::size_t uz(std::int32_t i) { return static_cast<std::size_t>(i); }

struct Totals {
    long runs = 0;
    long long edges = 0, m1Moved = 0, m1Removed = 0, m1NoWalk = 0, m2Moved = 0, m1Checked = 0, m2Checked = 0;
    long long m2Chains = 0, m2ChainMoved = 0, m2ChainChecked = 0;
    long gatedSegments = 0, outsideSegments = 0, q3Fails = 0, cornerEdges = 0, cornerFaces = 0, fullRuns = 0, keptOnStrut = 0;
    long keptOther = 0, keptByM1 = 0;
    long oracleRuns = 0, compared = 0, moved = 0;
    long long labelSamples = 0, labelUsed = 0, bandSamples = 0, bandUsed = 0;
    double nodeSeconds = 0.0, oracleSeconds = 0.0;
};
Totals g_tot;

// ---- Runs.

Status runCase(const Case& c, Workspace& ws, bool moves, bool check = true)
{
    const std::vector<NodingPath> in = corpus::inputsOf(c);
    NodingOptions opt;
    opt.eps = c.eps;
    detail::setNodingMovesForTest(moves);
    detail::setNodingMoveCheckForTest(moves && check);
    const auto t0 = std::chrono::steady_clock::now();
    const Status s = detail::node(in.data(), in.size(), opt, ws);
    g_tot.nodeSeconds += since(t0);
    detail::setNodingMoveCheckForTest(false);
    detail::setNodingMovesForTest(true);
    return s;
}

// ---- G6.1 to G6.4 on a run with the moves; `off` is the same input without them.

void checkMoves(const Workspace& ws, const Workspace& off, const std::string& label)
{
    const detail::Arrangement& arr = ws.arr;
    const detail::NodingStats& st = ws.stats;
    ++g_tot.runs;
    g_tot.edges += static_cast<long long>(arr.edge.size());
    g_tot.m1Moved += st.m1Moved;
    g_tot.m1Removed += st.m1Removed;
    g_tot.m1NoWalk += st.m1NoWalk;
    g_tot.m2Moved += st.m2Moved;
    g_tot.m1Checked += st.m1Checked;
    g_tot.m2Checked += st.m2Checked;
    g_tot.m2Chains += st.m2Chains;
    g_tot.m2ChainMoved += st.m2ChainMoved;
    g_tot.m2ChainChecked += st.m2ChainChecked;
    GUARANTEE("G6.1 M1 searches against the brute force", static_cast<double>(st.m1CheckDiffs), 0.0);
    if (st.m1CheckDiffs)
        fail(label, "G6.1 " + std::to_string(st.m1CheckDiffs) + " searches differ from the brute force");
    GUARANTEE("G6.1b M2 searches of chains against the brute force at their turn", static_cast<double>(st.m2ChainCheckDiffs), 0.0);
    if (st.m2ChainCheckDiffs)
        fail(label, "G6.1b " + std::to_string(st.m2ChainCheckDiffs) + " searches of chains differ from the brute force");
    GUARANTEE("G6.2 M2 post-condition violated", static_cast<double>(st.m2CheckViolations), 0.0);
    if (st.m2CheckViolations)
        fail(label, "G6.2 " + std::to_string(st.m2CheckViolations) + " edges whose H_e holds a walk");
    if (!CHECK_MSG(arr.edge.size() == off.arr.edge.size(), label + ": the edges with and without the moves differ"))
        return;
    for (std::size_t e = 0; e < arr.edge.size(); ++e)
        if (arr.edge[e].v0 != off.arr.edge[e].v0 || arr.edge[e].v1 != off.arr.edge[e].v1 || arr.edge[e].piece != off.arr.edge[e].piece) {
            fail(label, "edge " + std::to_string(e) + " differs with and without the moves");
            return;
        }

    // G6.3: every record on its own walk (an edge of a piece it owns, in the piece's direction)
    // or inside T_o.
    long outside = st.moveDefects;
    for (std::size_t e = 0; e < arr.edge.size(); ++e) {
        const Edge& E = arr.edge[e];
        const XPieceRec& P = ws.xpiece[uz(E.piece)];
        for (std::int32_t r = E.owner; r >= 0; r = arr.owner[uz(r)].next) {
            const std::int32_t seg = ws.xownerSeg[uz(r)];
            bool own = false;
            for (std::int32_t k = 0; k < P.owners; ++k) {
                const XOwnerRef& o = ws.xowner[uz(P.firstOwner + k)];
                if (o.seg == seg && o.dir == arr.owner[uz(r)].dir)
                    own = true;
            }
            if (own || ws.xseg[uz(seg)].role == detail::Strut)
                continue;
            if (!detail::edgeInRegion(ws, static_cast<std::int32_t>(e), seg))
                ++outside;
        }
    }
    GUARANTEE("G6.3 Theorem 9: records outside T_o", static_cast<double>(outside), 0.0);
    if (outside)
        fail(label, "G6.3 " + std::to_string(outside) + " records outside their region (or move defects)");

    // G6.4: balance, dw, the walk of every input segment, Open kept.
    long bad = 0;
    std::string first;
    auto note = [&](const std::string& w) {
        ++bad;
        if (first.empty())
            first = w;
    };
    const std::size_t nv = arr.vertex.size();
    std::vector<long> bal(2 * nv, 0);
    std::vector<std::map<std::int32_t, long>> walk(uz(ws.xinputSegs));
    for (std::size_t e = 0; e < arr.edge.size(); ++e) {
        const Edge& E = arr.edge[e];
        int sum[2] = {0, 0};
        bool open = false;
        for (std::int32_t r = E.owner; r >= 0; r = arr.owner[uz(r)].next) {
            const detail::Owner& o = arr.owner[uz(r)];
            const std::int32_t seg = ws.xownerSeg[uz(r)];
            const XSeg& S = ws.xseg[uz(seg)];
            if (o.role != S.role || o.channel != S.channel || o.tag.path != S.tag.path || o.tag.seg != S.tag.seg)
                note("a record not its segment's");
            if (S.role != detail::Open && S.role != detail::Strut && S.channel < 2)
                sum[S.channel] += o.dir;
            if (S.role == detail::Open)
                open = true;
            if (seg < ws.xinputSegs) {
                walk[uz(seg)][o.dir > 0 ? E.v1 : E.v0] += 1;
                walk[uz(seg)][o.dir > 0 ? E.v0 : E.v1] -= 1;
            }
        }
        if (E.dw[0] != sum[0] || E.dw[1] != sum[1])
            note("dw not the sum of its records");
        if (open && (E.flags & detail::EdgeRemoved))
            note("an edge with an Open record removed");
        if (!(E.flags & detail::EdgeRemoved))
            for (int c = 0; c < 2; ++c) {
                bal[2 * uz(E.v1) + static_cast<std::size_t>(c)] += E.dw[c];
                bal[2 * uz(E.v0) + static_cast<std::size_t>(c)] -= E.dw[c];
            }
    }
    for (const long b : bal)
        if (b != 0)
            note("dw out of balance");
    std::vector<std::pair<double, std::int32_t>> byX(nv);
    for (std::size_t v = 0; v < nv; ++v)
        byX[v] = {arr.vertex[v].p.x, static_cast<std::int32_t>(v)};
    std::sort(byX.begin(), byX.end());
    for (std::int32_t s = 0; s < ws.xinputSegs; ++s) {
        const XSeg& S = ws.xseg[uz(s)];
        const std::int32_t oa = noracle::ownerOfPoint(ws, byX, S.a), ob = noracle::ownerOfPoint(ws, byX, S.b);
        std::map<std::int32_t, long>& w = walk[uz(s)];
        if (oa != ob) {
            w[ob] -= 1;
            w[oa] += 1;
        }
        for (const auto& kv : w)
            if (kv.second != 0) {
                note("segment " + std::to_string(s) + ": its records are no walk from o(start) to o(end)");
                break;
            }
    }
    GUARANTEE("G6.4 K7, dw, walks, Open kept", static_cast<double>(bad), 0.0);
    if (bad)
        fail(label, "G6.4 " + std::to_string(bad) + " defects, first: " + first);
}

// ---- G6.12 and G6.13: the drawing oracle on a run with the moves (drawing_oracle.h, which
// shares no code with the kernel): K1 (exact planarity of the live edges, all pairs below 2,000
// primitives) and K9 (labels against the input's winding numbers at sample points farther than
// R = 4 eps from every input segment, Theorem 9). These do not use X10 or the keys, which G6.1
// and G6.3 share with the code they check.

int g_labelSamples = 24, g_bandSamples = 24;

void checkOracle(const Workspace& ws, noracle::ODrawings& d, const std::string& label)
{
    const auto t0 = std::chrono::steady_clock::now();
    noracle::buildDrawings(ws, d, 4000000);
    if (!CHECK_MSG(d.built, label + ": the oracle cannot read the drawings: " + d.why))
        return;
    const noracle::PlanarityResult p = noracle::planarityOf(d, d.prim.size() < 2000);
    const long k1 = p.meetings + p.selfMeetings + p.sharedJoints + p.joints + d.shapeDefects;
    GUARANTEE("G6.12 K1 to K4 after the moves: meetings, shared joints, shape defects (exact)", static_cast<double>(k1), 0.0);
    if (k1)
        fail(label, "G6.12 " + std::to_string(p.meetings) + " meetings (" + p.example + "), " + std::to_string(p.selfMeetings) +
                        " drawings not simple, " + std::to_string(p.sharedJoints) + " shared joints, " + std::to_string(p.joints) +
                        " joints on one ray, " + std::to_string(d.shapeDefects) + " shape defects");
    const noracle::LabelResult lr = noracle::labels(ws, d, g_labelSamples, static_cast<std::uint64_t>(g_tot.oracleRuns + 1), 4, 1);
    GUARANTEE("G6.13 K9 labels beyond 4 eps against the input's winding numbers (exact)", static_cast<double>(lr.wrong), 0.0);
    if (lr.wrong)
        fail(label, "G6.13 " + std::to_string(lr.wrong) + " labels differ, first " + lr.example);
    // The band [4, 6] eps about the input, where a move can change a label (Theorem 9).
    const noracle::LabelResult lb =
        noracle::labels(ws, d, g_bandSamples, static_cast<std::uint64_t>(g_tot.oracleRuns + 1) ^ 0xb4dULL, 4, 1, true);
    GUARANTEE("G6.13 K9 labels in the band 4 to 6 eps from the input against its winding numbers (exact)", static_cast<double>(lb.wrong),
              0.0);
    if (lb.wrong)
        fail(label, "G6.13 " + std::to_string(lb.wrong) + " labels in the band differ, first " + lb.example);
    ++g_tot.oracleRuns;
    g_tot.labelSamples += lr.samples;
    g_tot.labelUsed += lr.used;
    g_tot.bandSamples += lb.samples;
    g_tot.bandUsed += lb.used;
    g_tot.oracleSeconds += since(t0);
}

// ---- Faces (reported): traced on the rotation, measured in doubles.

struct FaceCount {
    long faces = 0, thin = 0;
};

// The drawing of edge e from v0 to v1 as points in doubles (arcs sampled).
void drawingPoints(const Workspace& ws, std::int32_t e, std::vector<Point>& out)
{
    out.clear();
    const Edge& E = ws.arr.edge[uz(e)];
    const Point b = detail::edgeJointApprox(ws, e, 0), a = detail::edgeJointApprox(ws, e, 1);
    out.push_back(ws.arr.vertex[uz(E.v0)].p);
    out.push_back(b);
    const detail::XCurve& C = ws.xpiece[uz(E.piece)].x.curve;
    if (C.bulge != 0.0) {
        Point c;
        double r;
        test::arcCentre(C.a, C.b, C.bulge, c, r);
        const double t0 = std::atan2(b.y - c.y, b.x - c.x);
        double t1 = std::atan2(a.y - c.y, a.x - c.x);
        while (t1 < t0)
            t1 += 6.283185307179586;   // a piece runs counter-clockwise on its circle
        if (t1 - t0 < 3.2)
            for (int k = 1; k < 8; ++k) {
                const double t = t0 + (t1 - t0) * k / 8.0;
                out.push_back(Point{c.x + r * std::cos(t), c.y + r * std::sin(t)});
            }
    }
    out.push_back(a);
    out.push_back(ws.arr.vertex[uz(E.v1)].p);
}

// The faces of the live edges; `marked` (per edge, may be empty): the faces with a marked edge on
// their boundary are counted in *markedFaces; `thinOut` (may be null) receives the edges of every
// thin face. Areas and lengths in long double relative to the face's first vertex.
FaceCount faces(Workspace& ws, const std::vector<char>& marked, long* markedFaces,
                std::vector<std::vector<std::int32_t>>* thinOut = nullptr)
{
    FaceCount fc;
    detail::computeRotation(ws);
    const detail::Arrangement& arr = ws.arr;
    const std::size_t ne = arr.edge.size();
    std::vector<std::int32_t> pos(2 * ne, -1);
    for (std::size_t i = 0; i < arr.fan.size(); ++i)
        pos[uz(arr.fan[i])] = static_cast<std::int32_t>(i);
    std::vector<char> seen(2 * ne, 0);
    std::vector<Point> pts;
    std::vector<std::int32_t> edges;
    const long double eps = ws.stats.eps;
    for (std::size_t h0 = 0; h0 < 2 * ne; ++h0) {
        if (seen[h0] || (arr.edge[h0 / 2].flags & detail::EdgeRemoved))
            continue;
        long double area = 0.0L, len = 0.0L;
        bool mark = false;
        edges.clear();
        const Point o = arr.vertex[uz(arr.edge[h0 / 2].v0)].p;
        for (std::size_t h = h0; !seen[h];) {
            seen[h] = 1;
            const std::int32_t e = static_cast<std::int32_t>(h / 2);
            const bool fwd = h % 2 == 0;
            const Edge& E = arr.edge[uz(e)];
            edges.push_back(e);
            if (!marked.empty() && marked[uz(e)])
                mark = true;
            drawingPoints(ws, e, pts);
            if (!fwd)
                std::reverse(pts.begin(), pts.end());
            for (std::size_t i = 0; i + 1 < pts.size(); ++i) {
                const long double x0 = static_cast<long double>(pts[i].x) - o.x, y0 = static_cast<long double>(pts[i].y) - o.y;
                const long double x1 = static_cast<long double>(pts[i + 1].x) - o.x, y1 = static_cast<long double>(pts[i + 1].y) - o.y;
                area += 0.5L * (x0 * y1 - x1 * y0);
                len += std::hypot(x1 - x0, y1 - y0);
            }
            // At the head, the end of e there; the next end clockwise leaves the head.
            const std::int32_t head = fwd ? E.v1 : E.v0;
            const std::int32_t code = 2 * e + (fwd ? 1 : 0);
            const std::int32_t i = pos[uz(code)];
            const std::int32_t s = arr.fanStart[uz(head)], n = arr.fanStart[uz(head) + 1] - s;
            const std::int32_t nxt = arr.fan[uz(s + (i - s - 1 + n) % n)];
            h = 2 * uz(nxt / 2) + (nxt % 2 == 0 ? 0 : 1);
        }
        ++fc.faces;
        if (area > 0.0L && area <= eps * len) {
            ++fc.thin;
            if (thinOut)
                thinOut->push_back(edges);
        }
        if (mark && area > 0.0L && markedFaces)
            ++*markedFaces;
    }
    return fc;
}

// The sign of max over X in A of |X - W| minus r (r > 0, r2 = r^2), exactly, by the oracle: <= 0
// iff the primitive A lies in the closed disc D(W, r). On a spoke or a line part |X - W| is
// convex, so its largest value is at an end. On a part of a circle (centre c, radius R; inside
// one half and monotone in x, K3) it is at an end or at the point of the circle farthest from W,
// F = c - R u / |u| with u = W - c, where the part holds F (on its half and in its x range, as
// distanceSign of drawing_oracle.h decides the nearest point); there it is |u| + R. When W = c
// every point is at distance R, and the ends decide. This decides every radius, the arc parts of
// small fillets and narrow slots included.
int farSign(const noracle::OPrim& A, const noracle::OP& W, const xo::QS& r, const xo::QS& r2)
{
    using noracle::qr;
    using noracle::sg;
    using noracle::sq;
    const int ends = std::max(sg(sq(A.p.x - W.x) + sq(A.p.y - W.y) - r2), sg(sq(A.q.x - W.x) + sq(A.q.y - W.y) - r2));
    if (ends > 0 || A.kind == 0 || !A.piece->c.circle)
        return ends;
    const noracle::OPiece& P = *A.piece;
    const xo::QS cx = qr(P.c.Cx), cy = qr(P.c.Cy);
    const xo::QS ux = W.x - cx, uy = W.y - cy;
    const xo::QS d2 = ux * ux + uy * uy;
    if (sg(d2) == 0)
        return ends;
    const xo::QS R = xo::qsRoot(P.c.r2);
    const xo::QS rho = xo::qsRoot(d2.c.empty() ? noracle::ri(0) : d2.c[0]);   // d2 is rational (W and c are)
    // F - c = -R u / rho: on the part's half iff half * (-uy) >= 0; its x times rho is
    // cx rho - R ux, compared with the part's x range times rho > 0.
    const bool halfOk = P.half * -sg(uy) >= 0;
    const xo::QS Fx_rho = cx * rho - R * ux;
    const bool pFirst = sg(A.p.x - A.q.x) <= 0;
    const xo::QS& xlo = pFirst ? A.p.x : A.q.x;
    const xo::QS& xhi = pFirst ? A.q.x : A.p.x;
    if (halfOk && sg(Fx_rho - xlo * rho) >= 0 && sg(xhi * rho - Fx_rho) >= 0)
        return std::max(ends, sg(rho + R - r));
    return ends;
}

// Whether the drawing of live edge e lies inside D(q, 4 eps), exactly (the oracle's drawings d of
// the run): its two vertices first (rationals), then the largest distance of every primitive
// (farSign).
bool nearCorner(const Workspace& ws, const noracle::ODrawings& d, std::int32_t e, Point q)
{
    if (!d.built || d.first[uz(e)] < 0)
        return false;
    const noracle::OP W = noracle::op(q);
    const xo::QS r = noracle::qd(4.0 * ws.stats.eps), r2 = r * r;
    const Edge& E = ws.arr.edge[uz(e)];
    for (const std::int32_t v : {E.v0, E.v1}) {
        const noracle::OP V = noracle::op(ws.arr.vertex[uz(v)].p);
        if (noracle::sg(noracle::sq(V.x - W.x) + noracle::sq(V.y - W.y) - r2) > 0)
            return false;
    }
    const std::int32_t f = d.first[uz(e)];
    for (std::int32_t k = f; k < f + d.count[uz(e)]; ++k)
        if (farSign(d.prim[uz(k)], W, r, r2) > 0)
            return false;
    return true;
}

// The largest distance of the drawing of edge e (vertices, joints, arcs sampled) from q, in eps.
double reachFrom(const Workspace& ws, std::int32_t e, Point q, std::vector<Point>& drawn)
{
    drawingPoints(ws, e, drawn);
    double worst = 0.0;
    for (const Point& p : drawn)
        worst = std::max(worst, std::hypot(p.x - q.x, p.y - q.y) / ws.stats.eps);
    return worst;
}

// Whether edge e lies inside D(v', 4 eps) for one of the corners (exactly, nearCorner); *best gets
// the largest distance of its drawing (vertices, joints, arcs sampled) from its nearest corner, in
// eps (G6.7b).
bool nearOneCorner(const Workspace& ws, const noracle::ODrawings& d, std::int32_t e, const std::vector<Point>& corners, double* best)
{
    std::vector<Point> drawn;
    bool near = false;
    double b = 1e300;
    for (const Point& q : corners) {
        b = std::min(b, reachFrom(ws, e, q, drawn));
        if (!near)
            near = nearCorner(ws, d, e, q);
    }
    *best = b;
    return near;
}

// ---- Theorem 11 on one run of an original (path 0) and a copy or offset (path 1); a third path
// (path 2, the crossed shapes of class (3)) is neither.

struct CopyResult {
    long gated = 0, outside = 0, q3 = 0, violations = 0, cornerEdges = 0, farCorner = 0;
    long notMoved = 0, aloneLeft = 0, keyOrRegion = 0, keptOnStrut = 0, keptOther = 0;
    long keptByM1 = 0;                    // (d) kept with a segment of higher rank that moved in M1
    long keptStruts = 0;                  // (d) kept with struts only (gated: never)
    long thin = 0, thinFar = 0;
    long chainGated = 0, emptyWalk = 0;   // gated with a chain Pi (m >= 2); gated with v_s = v_e
    // gated segments whose two ends are welded into one vertex but owned by two (the walk
    // is not empty), and whose ends are welded into two vertices but owned by one (it is empty).
    long weldOneOwnersTwo = 0, weldTwoOwnerOne = 0;
    long thinAlone = 0;                   // thin faces of the first drawing alone (g_measureAlone)
    double worstCorner = 0.0, worstThin = 0.0, worstThinAlone = 0.0;
    bool full = false;
};

// Q1 and Q2 of Theorem 11 for the copy segment o against a chain Pi = (S_1, ..., S_m) of
// consecutive segments of the first drawing, decided exactly (until then Pi was one
// segment, and of an arc S the whole of S was tested). Every test is X10 on curve parts
// (XPrim::part) whose ends are exact points, so the decision is a sufficient condition decided
// without rounding: a segment it accepts satisfies Q1 and Q2; one it rejects is counted outside.
//
// The part of a segment S between two of its points is a union of curve parts: S's line, or the
// pieces of an arc of at most half a turn (one, or two split at the x-extreme of its circle that
// is interior to the arc; the normalisation keeps |bulge| <= 1).
struct SegParts {
    detail::XCurve c;
    int n = 0;
    detail::XPiece p[2];
    detail::XPoint mid;   // the x-extreme between p[0] and p[1]
};

detail::XPiece halfPiece(const detail::XCurve& c, int half)
{
    detail::XPiece H;
    H.curve = c;
    H.half = static_cast<std::int8_t>(half);
    H.s = detail::XPoint::extreme(c, half > 0 ? 1 : -1);
    H.e = detail::XPoint::extreme(c, half > 0 ? -1 : 1);
    return H;
}

bool segParts(const XSeg& S, SegParts& out)
{
    using detail::XPoint;
    out.c = detail::XCurve::segment(S.a, S.b, S.bulge);
    const XPoint A = XPoint::at(S.a), B = XPoint::at(S.b);
    if (S.bulge == 0.0) {
        out.n = 1;
        out.p[0].curve = out.c;
        out.p[0].half = 0;
        out.p[0].s = A;
        out.p[0].e = B;
        return true;
    }
    // The points X of the arc satisfy cross(b - a, X - a) bulge <= 0 (the arc's side of its
    // chord); an x-extreme is interior to the arc where the sign is strict.
    const detail::XCurve chord = detail::XCurve::segment(S.a, S.b, 0.0);
    const int sg = S.bulge > 0.0 ? 1 : -1;
    int inner = 0, which = 0;
    for (const int side : {1, -1})
        if (detail::xConditionSign(chord, XPoint::extreme(out.c, side)) * sg < 0) {
            ++inner;
            which = side;
        }
    const detail::XPiece U = halfPiece(out.c, 1), L = halfPiece(out.c, -1);
    const bool au = detail::xOnPiece(U, A), al = detail::xOnPiece(L, A), bu = detail::xOnPiece(U, B), bl = detail::xOnPiece(L, B);
    if (inner == 0) {
        int h;
        if (au != al)
            h = au ? 1 : -1;
        else if (bu != bl)
            h = bu ? 1 : -1;
        else   // both ends are the x-extremes: a half turn, above its chord where (b - a).x bulge < 0
            h = (S.b.x - S.a.x) * S.bulge < 0.0 ? 1 : -1;
        out.n = 1;
        out.p[0].curve = out.c;
        out.p[0].half = static_cast<std::int8_t>(h);
        out.p[0].s = A;
        out.p[0].e = B;
        return true;
    }
    if (inner > 1 || au == al || bu == bl)
        return false;   // over half a turn (never after the normalisation)
    out.n = 2;
    out.mid = XPoint::extreme(out.c, which);
    out.p[0].curve = out.p[1].curve = out.c;
    out.p[0].half = static_cast<std::int8_t>(au ? 1 : -1);
    out.p[0].s = A;
    out.p[0].e = out.mid;
    out.p[1].half = static_cast<std::int8_t>(bu ? 1 : -1);
    out.p[1].s = out.mid;
    out.p[1].e = B;
    return out.p[0].half != out.p[1].half;
}

// The curve parts of S between its points X and Y (for a line: of its line, X and Y anywhere on
// it). 0 if X or Y is not on the arc.
int partsBetween(const SegParts& sp, const detail::XPoint& X, const detail::XPoint& Y, detail::XPiece out[2])
{
    if (sp.n == 1 && sp.p[0].half == 0) {
        out[0] = sp.p[0];
        out[0].s = X;
        out[0].e = Y;
        return 1;
    }
    auto where = [&sp](const detail::XPoint& Z) {
        for (int i = 0; i < sp.n; ++i)
            if (detail::xOnPiece(sp.p[i], Z))
                return i;
        return -1;
    };
    const int ix = where(X), iy = where(Y);
    if (ix < 0 || iy < 0)
        return 0;
    if (ix == iy) {
        out[0] = sp.p[ix];
        out[0].s = X;
        out[0].e = Y;
        return 1;
    }
    out[0] = sp.p[ix];
    out[0].s = X;
    out[0].e = sp.mid;
    out[1] = sp.p[iy];
    out[1].s = sp.mid;
    out[1].e = Y;
    return 2;
}

// Whether the parts of S between X and Y lie in N(T, 3/2).
bool partsInside(const SegParts& sp, const detail::XPoint& X, const detail::XPoint& Y, const detail::XCurve& T, double eps)
{
    detail::XPiece parts[2];
    const int n = partsBetween(sp, X, Y, parts);
    for (int i = 0; i < n; ++i)
        if (!detail::xInside(detail::XPrim::part(parts[i]), T, detail::XLen{3, -1}, eps))
            return false;
    return n > 0;
}

// The point of S nearest to p: the foot where it is interior to S (X11), else the nearer end.
detail::XPoint nearestOn(const XSeg& S, const detail::XCurve& C, Point p, double eps)
{
    if (detail::xFootInterior(C, p))
        return detail::XPoint::foot(C, p, 1);
    const bool toA = detail::xConditionSign(detail::XCurve::bisector(S.a, 0, S.b, 0, eps), detail::XPoint::at(p)) <= 0;
    return detail::XPoint::at(toA ? S.a : S.b);
}

// Q1 and Q2 for o against the chain pi, its first segment next to A = o.a and its last next to
// B = o.b; J_k is the end that pi[k] and pi[k + 1] share.
//   - every point of o within 3/2 of Pi: for m = 1, o in N(S_1); for m >= 2, o is split at the
//     points F_k of its curve nearest to J_k (for an arc they must lie on o), and the part of o
//     from F_(k-1) to F_k (F_0 = A, F_m = B) must lie in N(S_k). The parts make a connected set
//     from A to B on o's line, or inside the arc o, so they cover o. Q2 follows (A and B are
//     points of o).
//   - every point of the part of Pi between the points N_A, N_B of Pi nearest to A and B within
//     3/2 of o: tested on a superset T, connected along Pi, that holds every candidate for N_A and
//     N_B (the points of each S_k nearest to A and to B): the parts of S_1 from its points
//     nearest to A and to B to J_1, the whole of S_2 to S_(m-1), and the parts of S_m from J_(m-1)
//     to its points nearest to A and to B (m = 1: the part of S_1 between its points nearest to
//     A and to B). The part of Pi between any two points of T lies in T.
bool chainQ12(const XSeg& o, const std::vector<const XSeg*>& pi, double eps)
{
    using detail::XPoint;
    const std::size_t m = pi.size();
    if (m == 0)
        return false;
    SegParts so;
    if (!segParts(o, so))
        return false;
    std::vector<SegParts> sp(m);
    std::vector<detail::XCurve> cs(m);
    for (std::size_t k = 0; k < m; ++k) {
        if (!segParts(*pi[k], sp[k]))
            return false;
        cs[k] = sp[k].c;
    }
    std::vector<Point> J(m > 0 ? m - 1 : 0);
    for (std::size_t k = 0; k + 1 < m; ++k) {
        const XSeg& s = *pi[k];
        const XSeg& t = *pi[k + 1];
        if (s.b.x == t.a.x && s.b.y == t.a.y)
            J[k] = s.b;
        else if (s.a.x == t.b.x && s.a.y == t.b.y)
            J[k] = s.a;
        else
            return false;
    }
    const detail::XLen reach{3, -1};
    // Every point of o within 3/2 of Pi.
    if (m == 1) {
        if (!detail::xInside(detail::XPrim::arcOf(so.c), cs[0], reach, eps))
            return false;
    } else {
        XPoint prev = XPoint::at(o.a);
        for (std::size_t k = 0; k < m; ++k) {
            XPoint next = XPoint::at(o.b);
            if (k + 1 < m) {
                if (o.bulge != 0.0 && detail::xSegmentDistanceCompare(so.c, XPoint::at(J[k]), reach, eps) > 0)
                    return false;   // J_k may be the centre of o's circle; not decided here
                next = XPoint::foot(so.c, J[k], 1);
            }
            if (!partsInside(so, prev, next, cs[k], eps))
                return false;
            prev = next;
        }
    }
    // The part of Pi between the points nearest to A and to B, within 3/2 of o.
    const XPoint nA0 = nearestOn(*pi[0], cs[0], o.a, eps), nB0 = nearestOn(*pi[0], cs[0], o.b, eps);
    if (m == 1)
        return partsInside(sp[0], nA0, nB0, so.c, eps);
    const XPoint j0 = XPoint::at(J[0]), jl = XPoint::at(J[m - 2]);
    if (!partsInside(sp[0], nA0, j0, so.c, eps) || !partsInside(sp[0], nB0, j0, so.c, eps))
        return false;
    for (std::size_t k = 1; k + 1 < m; ++k)
        if (!detail::xInside(detail::XPrim::arcOf(cs[k]), so.c, reach, eps))
            return false;
    const XPoint nAl = nearestOn(*pi[m - 1], cs[m - 1], o.a, eps), nBl = nearestOn(*pi[m - 1], cs[m - 1], o.b, eps);
    return partsInside(sp[m - 1], jl, nAl, so.c, eps) && partsInside(sp[m - 1], jl, nBl, so.c, eps);
}

// Q1 and Q2 of the copy segment o against the one segment S.
bool insideBoth(const XSeg& o, const XSeg& S, double eps)
{
    return chainQ12(o, std::vector<const XSeg*>{&S}, eps);
}

// A chain Pi of two or more consecutive segments of one path of the first drawing (`orig`, in
// the order of xseg), each of rank below `rank`, that satisfies Q1 and Q2 for o, either way
// along the path; the shortest first, at most 6 segments. Empty if none is found.
std::vector<std::int32_t> chainPi(const Workspace& ws, const XSeg& o, std::int32_t rank, const std::vector<std::int32_t>& orig,
                                  double eps)
{
    const detail::XLen reach{3, -1};
    // The segments of each path in path order (by XSeg::seg).
    std::map<std::int32_t, std::vector<std::int32_t>> byPath;
    for (const std::int32_t s : orig)
        byPath[ws.xseg[uz(s)].path].push_back(s);
    for (auto& kv : byPath)
        std::sort(kv.second.begin(), kv.second.end(),
                  [&ws](std::int32_t x, std::int32_t y) { return ws.xseg[uz(x)].seg < ws.xseg[uz(y)].seg; });
    for (std::size_t m = 2; m <= 6; ++m)
        for (const auto& kv : byPath) {
            const std::vector<std::int32_t>& ring = kv.second;
            const std::size_t n = ring.size();
            if (m > n)
                continue;
            auto joined = [&ws](std::int32_t x, std::int32_t y) {
                const XSeg& s = ws.xseg[uz(x)];
                const XSeg& t = ws.xseg[uz(y)];
                return s.b.x == t.a.x && s.b.y == t.a.y;
            };
            const bool closed = joined(ring[n - 1], ring[0]);
            for (std::size_t i = 0; i < n; ++i) {
                if (!closed && i + m > n)
                    break;
                std::vector<std::int32_t> w;
                bool ok = true;
                for (std::size_t k = 0; k < m && ok; ++k) {
                    const std::int32_t s = ring[(i + k) % n];
                    ok = ws.xrank[uz(s)] < rank && (k == 0 || joined(w.back(), s));
                    w.push_back(s);
                }
                if (!ok || (closed && m == n && i > 0))
                    continue;
                for (const bool rev : {false, true}) {
                    std::vector<std::int32_t> c = w;
                    if (rev)
                        std::reverse(c.begin(), c.end());
                    const XSeg& first = ws.xseg[uz(c.front())];
                    const XSeg& last = ws.xseg[uz(c.back())];
                    if (detail::xSegmentDistanceCompare(detail::XCurve::segment(first.a, first.b, first.bulge), detail::XPoint::at(o.a),
                                                        reach, eps) > 0 ||
                        detail::xSegmentDistanceCompare(detail::XCurve::segment(last.a, last.b, last.bulge), detail::XPoint::at(o.b), reach,
                                                        eps) > 0)
                        continue;
                    std::vector<const XSeg*> pi;
                    for (const std::int32_t s : c)
                        pi.push_back(&ws.xseg[uz(s)]);
                    if (chainQ12(o, pi, eps))
                        return c;
                }
            }
        }
    return {};
}

// The run of theorem11 with the moves (g_on) and without them (g_off), and the oracle's drawings
// of g_on.
Workspace g_off, g_on;
noracle::ODrawings g_drawings;
bool g_measureAlone = false;   // theorem11 also counts the thin faces of the first drawing alone
// theorem11 takes every input segment (not a strut) of any path as an o, against a Pi of
// lower rank on any path (copies of copies, copies farther apart than 3/2, a segment of one path
// against that path's own earlier segments). Its corners (G6.7) are those of every path but the
// first (of the first, if it is the only one).
bool g_everySegment = false;

CopyResult theorem11(const Case& c, const std::string& label)
{
    CopyResult res;
    Workspace& off = g_off;
    Workspace& on = g_on;
    const Status s0 = runCase(c, off, false), s1 = runCase(c, on, true);
    const bool ok = s0 == Status::Ok && s1 == Status::Ok;
    GUARANTEE("G6.9 status not Ok", ok ? 0.0 : 1.0, 0.0);
    if (!ok) {
        fail(label, "node() not Ok");
        return res;
    }
    checkMoves(on, off, label);
    noracle::ODrawings& d = g_drawings;
    checkOracle(on, d, label);
    const double eps = on.stats.eps;
    std::vector<std::int32_t> orig, copy;
    // By the tag of the path (withTags: 0 the first drawing, 1 the copy, 2 a third path); the
    // index XSeg::path follows the channels, so a copy in channel 1 comes after a third path in
    // channel 0.
    std::vector<Point> corners;
    for (std::int32_t s = 0; s < on.xinputSegs; ++s) {
        const XSeg& S = on.xseg[uz(s)];
        if (g_everySegment) {
            if (S.role == detail::Strut)
                continue;
            orig.push_back(s);
            copy.push_back(s);
            if (S.tag.path != 0) {
                corners.push_back(S.a);
                corners.push_back(S.b);
            }
        } else if (S.tag.path == 0) {
            orig.push_back(s);
        } else if (S.tag.path == 1) {
            copy.push_back(s);
            corners.push_back(S.a);
            corners.push_back(S.b);
        }
    }
    if (g_everySegment && corners.empty())   // one path: its own input points
        for (const std::int32_t s : orig) {
            corners.push_back(on.xseg[uz(s)].a);
            corners.push_back(on.xseg[uz(s)].b);
        }
    // v_s and v_e of Theorem 11 are the owners of the end points of S_o, not
    // the vertices they are welded into: a later vertex can own a welded point. Decided by the
    // oracle (exact powers, drawing_oracle.h).
    std::vector<std::pair<double, std::int32_t>> byX(on.arr.vertex.size());
    for (std::size_t v = 0; v < on.arr.vertex.size(); ++v)
        byX[v] = {on.arr.vertex[v].p.x, static_cast<std::int32_t>(v)};
    std::sort(byX.begin(), byX.end());
    // Records per segment, with and without the moves.
    auto segsOf = [](const Workspace& ws, std::size_t e, std::vector<std::int32_t>& out) {
        out.clear();
        for (std::int32_t r = ws.arr.edge[e].owner; r >= 0; r = ws.arr.owner[uz(r)].next)
            out.push_back(ws.xownerSeg[uz(r)]);
    };
    std::vector<std::int32_t> segs;
    res.full = true;
    // Pi of every copy segment: the segments of the first drawing it satisfies Q1 and Q2 against
    // (empty for a segment outside Q1 to Q3: then not gated).
    std::map<std::int32_t, std::vector<std::int32_t>> piOf;
    auto moved = [&](std::int32_t s) { return on.xmove[uz(s)] == detail::MoveMoved || on.xmove[uz(s)] == detail::MoveRemoved; };
    for (const std::int32_t o : copy) {
        const XSeg& So = on.xseg[uz(o)];
        const std::int32_t rank = on.xrank[uz(o)];
        // Pi: every single segment of lower rank that satisfies Q1 to Q3 (each is a Pi of the
        // theorem; G6.7 counts an edge as with its Pi if it carries one of them); else a chain of
        // two or more.
        bool q12 = false;
        std::vector<std::int32_t> pi;
        for (const std::int32_t s : orig)
            if (on.xrank[uz(s)] < rank && insideBoth(So, on.xseg[uz(s)], eps)) {
                q12 = true;
                if (!moved(s))
                    pi.push_back(s);
            }
        bool chain = false;
        if (pi.empty()) {
            const std::vector<std::int32_t> c = chainPi(on, So, rank, orig, eps);
            if (!c.empty()) {
                q12 = true;
                bool q3 = true;
                for (const std::int32_t s : c)
                    q3 = q3 && !moved(s);
                if (q3) {
                    pi = c;
                    chain = true;
                }
            }
        }
        if (!q12) {
            ++res.outside;
            res.full = false;
            continue;
        }
        if (pi.empty()) {
            ++res.q3;
            res.full = false;
            continue;
        }
        piOf[o] = pi;
        ++res.gated;
        if (chain)
            ++res.chainGated;
        long v = 0;
        // (a) o moved in M1, or its walk is empty (v_s = v_e: o rides on no edge, before the
        // moves or after them, and rule 2.6 step 1 skips it). v_s and v_e are the owners of
        // A and B (until then the welded vertices va and vb, which can differ from them in
        // both directions).
        const std::int32_t vS = noracle::ownerOfPoint(on, byX, So.a), vE = noracle::ownerOfPoint(on, byX, So.b);
        if (vS < 0 || vE < 0) {
            ++v;   // K10: every input point has an owner within 0.523
            ++res.notMoved;
        } else if (vS == vE) {
            ++res.emptyWalk;
            if (So.va != So.vb)
                ++res.weldTwoOwnerOne;
            bool rides = false;
            for (std::size_t e = 0; e < off.arr.edge.size() && !rides; ++e) {
                segsOf(off, e, segs);
                rides = std::find(segs.begin(), segs.end(), o) != segs.end();
            }
            if (rides || (on.xmove[uz(o)] != detail::MoveSkipped && on.xmove[uz(o)] != detail::MoveRemoved)) {
                ++v;
                ++res.notMoved;
            }
        } else {
            if (So.va >= 0 && So.va == So.vb)
                ++res.weldOneOwnersTwo;
            if (on.xmove[uz(o)] != detail::MoveMoved && on.xmove[uz(o)] != detail::MoveRemoved) {
                ++v;
                ++res.notMoved;
            }
        }
        for (std::size_t e = 0; e < on.arr.edge.size(); ++e) {
            // The edges of o's walk before the moves that carried o and struts only (exclusive),
            // and among them those that carried o alone.
            segsOf(off, e, segs);
            bool hasO = false, exclusive = true, struts = false;
            for (const std::int32_t s : segs) {
                if (s == o)
                    hasO = true;
                else if (off.xseg[uz(s)].role != detail::Strut)
                    exclusive = false;
                else
                    struts = true;
            }
            segsOf(on, e, segs);
            if (hasO && exclusive && !(on.arr.edge[e].flags & detail::EdgeRemoved)) {
                if (!struts) {
                    // (c) an edge that carried o alone is removed.
                    ++v;
                    ++res.aloneLeft;
                } else {
                    // (d): kept only if a move put a segment on it again. Gated: it
                    // carries a record that is not a strut (before the moves it carried o and
                    // struts only, so any such record was put there by a move). Reported: with o
                    // and a strut of rank below o's (o's new walk runs over it);
                    // without o, with a segment of higher rank that moved in M1 (its walk of
                    // M1 runs over it, or a move of M2 put it there: fine #189); otherwise.
                    bool stillO = false, strut = false, segment = false, laterM1 = false;
                    for (const std::int32_t t : segs) {
                        const bool isStrut = on.xseg[uz(t)].role == detail::Strut;
                        segment = segment || !isStrut;
                        if (t == o)
                            stillO = true;
                        else if (isStrut && on.xrank[uz(t)] < rank)
                            strut = true;
                        else if (!isStrut && t < on.xinputSegs && on.xrank[uz(t)] > rank && on.xmove[uz(t)] == detail::MoveMoved)
                            laterM1 = true;
                    }
                    if (!segment) {
                        ++v;
                        ++res.keptStruts;
                    } else if (stillO && strut) {
                        ++res.keptOnStrut;
                    } else if (!stillO && laterM1) {
                        ++res.keptByM1;
                    } else {
                        ++res.keptOther;
                    }
                }
            }
            // (b) o rides only on edges of keys below its rank inside T_o.
            if (std::find(segs.begin(), segs.end(), o) != segs.end() &&
                (on.arr.edge[e].key >= rank || !detail::edgeInRegion(on, static_cast<std::int32_t>(e), o))) {
                ++v;
                ++res.keyOrRegion;
            }
        }
        res.violations += v;
    }
    // G6.7 (reported): a live edge that carries a copy segment o under Theorem 11 and no segment
    // of its Pi, inside D(v', 4) of one corner v' of the copy or not (per segment).
    std::vector<char> marked(on.arr.edge.size(), 0);
    for (std::size_t e = 0; e < on.arr.edge.size(); ++e) {
        if (on.arr.edge[e].flags & detail::EdgeRemoved)
            continue;
        segsOf(on, e, segs);
        bool alone = false;
        for (const std::int32_t s : segs) {
            const auto it = piOf.find(s);
            if (it == piOf.end())
                continue;
            bool withPi = false;
            for (const std::int32_t t : it->second)
                withPi = withPi || std::find(segs.begin(), segs.end(), t) != segs.end();
            alone = alone || !withPi;
        }
        if (!alone)
            continue;
        marked[e] = 1;
        ++res.cornerEdges;
        double best = 0.0;
        if (!nearOneCorner(on, d, static_cast<std::int32_t>(e), corners, &best))
            ++res.farCorner;
        res.worstCorner = std::max(res.worstCorner, best);
    }
    // G6.7c (reported): the thin faces (bounded, area at most eps times the perimeter); those
    // whose boundary edges are not all inside D(v', 4) of one corner v' of the copy (exactly), and
    // the worst reach (the least over the corners of the largest distance of the boundary's
    // drawings from it, sampled).
    {
        std::vector<std::vector<std::int32_t>> thin;
        faces(on, std::vector<char>(), nullptr, &thin);
        std::vector<Point> drawn;
        for (const std::vector<std::int32_t>& f : thin) {
            ++res.thin;
            bool atCorner = false;
            double reach = 1e300;
            for (const Point& q : corners) {
                double r = 0.0;
                for (const std::int32_t e : f)
                    r = std::max(r, reachFrom(on, e, q, drawn));
                reach = std::min(reach, r);
                if (!atCorner) {
                    bool all = true;
                    for (const std::int32_t e : f)
                        all = all && nearCorner(on, d, e, q);
                    atCorner = all;
                }
            }
            if (!atCorner)
                ++res.thinFar;
            if (reach < 1e300)
                res.worstThin = std::max(res.worstThin, reach);
        }
    }
    // The thin faces of the first drawing alone (path 0 of c, the first of channel 0), in the same
    // orientation, scale and move (class (2), where the far thin face is the input's own).
    if (g_measureAlone && !c.ch0.empty()) {
        static Workspace alone;
        Case a = c;
        a.ch0.resize(1);
        a.ch1.clear();
        a.open0.clear();
        a.open1.clear();
        if (runCase(a, alone, true, false) == Status::Ok) {
            std::vector<std::vector<std::int32_t>> thin;
            faces(alone, std::vector<char>(), nullptr, &thin);
            std::vector<Point> drawn;
            for (const std::vector<std::int32_t>& f : thin) {
                ++res.thinAlone;
                double reach = 1e300;
                for (const Point& q : corners) {
                    double r = 0.0;
                    for (const std::int32_t e : f)
                        r = std::max(r, reachFrom(alone, e, q, drawn));
                    reach = std::min(reach, r);
                }
                if (reach < 1e300)
                    res.worstThinAlone = std::max(res.worstThinAlone, reach);
            }
        } else {
            fail(label, "the first drawing alone not Ok");
        }
    }
    long markedFaces = 0;
    faces(on, marked, &markedFaces);
    g_tot.cornerFaces += markedFaces;
    g_tot.cornerEdges += res.cornerEdges;
    g_tot.gatedSegments += res.gated;
    g_tot.outsideSegments += res.outside;
    g_tot.q3Fails += res.q3;
    g_tot.keptOnStrut += res.keptOnStrut;
    g_tot.keptOther += res.keptOther;
    g_tot.keptByM1 += res.keptByM1;
    if (res.full)
        ++g_tot.fullRuns;
    return res;
}

// ---- The copies of the corpus.

struct Shape {
    std::string name;
    Path path;
};

std::vector<Shape> shapes()
{
    std::vector<Shape> s;
    s.push_back({"pocket rectangle", test::genRect(-6, -3, 6, 3)});
    s.push_back({"rounded rectangle", test::genRoundedRect(corpus::pt(0, 0), 6, 3, 1.5)});
    s.push_back({"slot", test::genSlot(corpus::pt(0, 0), 10, 3)});
    s.push_back({"circle of two half arcs", test::genCircle(corpus::pt(0, 0), 4)});
    for (const long index : {8L, 18L}) {
        const Case f = corpus::randomCase(5, index);
        Path base = f.ch0[0];
        // The F8 loops live in [-1, 1]^2; scaled by 4 (exactly) to the size of the others.
        for (camclip::Vertex& v : base.v) {
            v.p.x *= 4.0;
            v.p.y *= 4.0;
        }
        s.push_back({"F8 base loop seed 5 #" + std::to_string(index), base});
    }
    // Loops that cross themselves: at a crossing of two segments of the
    // loop the crossings of the copies make a lens of the two original segments, which the chains
    // of M2 close. Before them a copy shifted by 0.967 eps left a thin face there, 2.35 units
    // from every corner (the verifier's case c23), and so did the second loop, which has arcs.
    auto loop = [](const std::vector<std::array<double, 3>>& pts) {
        Path p;
        p.closed = true;
        for (const auto& q : pts) {
            camclip::Vertex v;
            v.p = corpus::pt(q[0], q[1]);
            v.bulge = q[2];
            p.v.push_back(v);
        }
        return p;
    };
    s.push_back({"self-crossing loop c23",
                 loop({{1.9816391501256998, 0.92834831694917952, -0.23451741132091497},
                       {5.0294282458933104, 1.0185983400428666, -0.69800176406153769},
                       {5.7389073348519091, -2.7088768239552943, 0.0},
                       {-3.0787984438640912, 0.58215837242612611, 0.0},
                       {-4.0430890559548676, 1.34051535368563, 0.0},
                       {-2.5395602144730844, -3.2307058364984673, 0.0}})});
    s.push_back({"self-crossing loop with arcs",
                 loop({{3.5713882550682845, -5.5155735030538473, 0.0},
                       {-1.5805950300806, -1.7257104840933071, 0.0},
                       {-2.571048527194792, 0.6703949480722482, 0.0},
                       {-3.1791958132574827, -4.3080820269123645, 0.75156670247782498},
                       {-3.5708424860843948, -0.07476413277524685, 0.54197267237070568},
                       {-1.0224637523258933, -3.0594440108096279, 0.0},
                       {-1.5118357857250624, 4.7336291583515662, 0.39219104470778049}})});
    return s;
}

const double kDeltas[6] = {1.0 / 16, 0.25, 0.5, 1.0, 1.25, 1.5};
const double kCopyEps = 0x1p-24;

Case copyCase(const Shape& sh, double delta, int dir, bool reversed, int rotate, int channel)
{
    const double ang = dir * 3.141592653589793 / 8.0;
    const double m = delta * kCopyEps * (1.0 - 0x1p-20);
    Path b = corpus::shiftedBy(sh.path, m * std::cos(ang), m * std::sin(ang));
    if (reversed)
        b = test::reversedCopy(b);
    if (rotate > 0)
        b = test::rotatedStart(b, static_cast<std::size_t>(rotate) % b.v.size());
    Case c;
    c.name = sh.name;
    c.eps = kCopyEps;
    c.ch0.push_back(corpus::withTags(sh.path, 0));
    (channel == 0 ? c.ch0 : c.ch1).push_back(corpus::withTags(b, 1));
    return c;
}

// The totals of a family of the corpus. Gated: G6.5 (or G6.8) and G6.6. Reported (G6.7 to
// G6.7c): the edges of a copy segment without its Pi and the thin faces, how many are
// not inside D(v', 4) of one corner, and their worst reach; for the acute inward offsets of class
// (1) also the reach against tip = d / sin(theta / 2) of the sharpest corner (the source corner
// lies that far from the offset corner, Proposition 11b).
struct Gate {
    std::string name;
    long runs = 0, violations = 0, outside = 0, movedOutside = 0;
    long copyOnly = 0, far = 0, thin = 0, thinFar = 0, keptOnStrut = 0, keptOther = 0, keptByM1 = 0;
    long gated = 0, chainGated = 0, emptyWalk = 0, thinAlone = 0, weldOneOwnersTwo = 0, weldTwoOwnerOne = 0;
    double worstCorner = 0.0, worstThin = 0.0, worstThinAlone = 0.0;
    long tipRuns = 0, tipRunsThin = 0;
    double tipLargest = 0.0, tipWorstOver = -1e300, tipWorstRatio = 0.0, tipAtWorstRatio = 0.0;
    std::string firstFar = {}, firstThinFar = {};   // the first run with such an edge, and with such a face
};
Gate g_copies{"copies of the corpus"}, g_offsets{"offsets of the corpus"}, g_acute{"class (1), acute inward offsets"},
    g_thinShapes{"class (2), thin features, small fillets, narrow slots"}, g_crossing{"class (3), crossing inputs with a copy"},
    g_shortThin{"class (2), short features narrower than 3 eps"}, g_chains{"copies of a source cut into chains (Pi of two or more segments)"},
    g_regress{"the empty walk"}, g_regress40{"ends owned apart from their weld"},
    g_copyOfCopy{"copies of copies, the outer one farther than 3/2 from the source"},
    g_farCopy{"copies at 2 to 3 eps"};

// `strict`: the run is of the corpus as built (every orientation, scale 1), whose copy segments
// all satisfy Q1 to Q3 by construction (G6.6). A run moved to |x| near 2^249 or 2^(k + 40) is a
// new input (the translation rounds it), and Theorem 11 is checked on
// those of its copy segments that satisfy Q1 to Q3; the others are counted, not a defect.
// `tip` > 0: d / sin(theta / 2) of the run's sharpest corner, in eps (class (1)).
void noteCopy(const CopyResult& r, const std::string& label, Gate& g, bool offsets, bool strict, double tip = 0.0)
{
    ++g.runs;
    g.violations += r.violations;
    if (strict)
        g.outside += r.outside;
    else
        g.movedOutside += r.outside + r.q3;
    const char* idV = offsets ? "G6.8 offsets: Theorem 11 (a) to (d) violated" : "G6.5 Theorem 11 (a) to (d) violated";
    GUARANTEE(idV, static_cast<double>(r.violations), 0.0);
    if (r.violations)
        fail(label, std::string(offsets ? "G6.8 " : "G6.5 ") + std::to_string(r.violations) + " violations of Theorem 11 (not moved " +
                        std::to_string(r.notMoved) + ", edges of o alone left " + std::to_string(r.aloneLeft) + ", key or region " +
                        std::to_string(r.keyOrRegion) + ", edges of o and struts kept with struts only " + std::to_string(r.keptStruts) +
                        ")");
    if (strict) {
        GUARANTEE("G6.6 copy segments outside Q1 and Q2", static_cast<double>(r.outside), 0.0);
        if (r.outside)
            fail(label, "G6.6 " + std::to_string(r.outside) + " segments outside Q1, Q2");
    }
    // Reported.
    g.gated += r.gated;
    g.chainGated += r.chainGated;
    g.emptyWalk += r.emptyWalk;
    g.thinAlone += r.thinAlone;
    g.worstThinAlone = std::max(g.worstThinAlone, r.worstThinAlone);
    g.keptOnStrut += r.keptOnStrut;
    g.keptOther += r.keptOther;
    g.keptByM1 += r.keptByM1;
    g.weldOneOwnersTwo += r.weldOneOwnersTwo;
    g.weldTwoOwnerOne += r.weldTwoOwnerOne;
    g.copyOnly += r.cornerEdges;
    g.far += r.farCorner;
    g.worstCorner = std::max(g.worstCorner, r.worstCorner);
    g.thin += r.thin;
    g.thinFar += r.thinFar;
    if (r.farCorner && g.firstFar.empty())
        g.firstFar = label;
    if (r.thinFar && g.firstThinFar.empty())
        g.firstThinFar = label;
    g.worstThin = std::max(g.worstThin, r.worstThin);
    if (tip > 0.0) {
        ++g.tipRuns;
        g.tipLargest = std::max(g.tipLargest, tip);
        if (r.thin > 0) {
            ++g.tipRunsThin;
            g.tipWorstOver = std::max(g.tipWorstOver, r.worstThin - tip);
            if (r.worstThin / tip > g.tipWorstRatio) {
                g.tipWorstRatio = r.worstThin / tip;
                g.tipAtWorstRatio = tip;
            }
        }
    }
}

void printGate(const Gate& g)
{
    if (g.runs == 0)
        return;
    std::printf("REPORT %s: %ld runs; G6.5 violations %ld on %ld segments under Theorem 11 (%ld with a chain Pi of two or more "
                "segments, %ld with an empty walk, v_s = v_e; ends welded into one vertex, owned by two %ld; welded into two, owned by "
                "one %ld); exclusive edges with struts kept: with o and a strut of lower rank %ld, with a segment of higher rank that "
                "moved in M1 %ld, otherwise %ld; G6.7 edges of a copy segment without its Pi %ld, not inside D(v', 4) of one corner %ld, G6.7b worst "
                "reach %.4f eps; G6.7c thin faces %ld, not inside D(v', 4) of one corner %ld, worst reach %.4f eps\n",
                g.name.c_str(), g.runs, g.violations, g.gated, g.chainGated, g.emptyWalk, g.weldOneOwnersTwo, g.weldTwoOwnerOne, g.keptOnStrut,
                g.keptByM1, g.keptOther, g.copyOnly, g.far,
                g.worstCorner, g.thin, g.thinFar, g.worstThin);
    if (g.thinAlone > 0 || g.worstThinAlone > 0.0)
        std::printf("REPORT %s: thin faces of the first drawing alone in the same runs (orientation, scale, move) %ld, worst reach "
                    "from a corner of the copy %.4f eps\n",
                    g.name.c_str(), g.thinAlone, g.worstThinAlone);
    if (!g.firstFar.empty())
        std::printf("REPORT %s: first run with an edge of a copy segment without its Pi far from every corner: %s\n", g.name.c_str(),
                    g.firstFar.c_str());
    if (!g.firstThinFar.empty())
        std::printf("REPORT %s: first run with a thin face far from every corner: %s\n", g.name.c_str(), g.firstThinFar.c_str());
    if (g.tipRuns > 0)
        std::printf("REPORT %s: tip bound d / sin(theta / 2) of the sharpest corner up to %.4f eps over %ld runs; runs with a thin face "
                    "%ld; worst (reach - bound) %.4f eps; worst reach / bound %.4f (at bound %.4f eps)\n",
                    g.name.c_str(), g.tipLargest, g.tipRuns, g.tipRunsThin, g.tipRunsThin ? g.tipWorstOver : 0.0, g.tipWorstRatio,
                    g.tipAtWorstRatio);
}
// K12 with the moves (Theorem 14 (c)): b is the run of the input of a scaled by 2^k. Every
// vertex scaled exactly, and every class, weight, visit, edge (ends, piece, joints, key, owner
// list, dw, flags), owner record (with its segment) and result of M1 the same.
bool sameBreak(const detail::XBreak& a, const detail::XBreak& b) { return a.kind == b.kind && a.index == b.index && a.u == b.u; }

long scaledDifferences(const Workspace& a, const Workspace& b, int k)
{
    if (a.arr.vertex.size() != b.arr.vertex.size() || a.xvisit.size() != b.xvisit.size() || a.arr.edge.size() != b.arr.edge.size() ||
        a.arr.owner.size() != b.arr.owner.size() || a.xownerSeg.size() != b.xownerSeg.size() || a.xmove.size() != b.xmove.size())
        return 1000000;
    long d = std::ldexp(a.stats.eps, k) != b.stats.eps ? 1 : 0;
    for (std::size_t i = 0; i < a.arr.vertex.size(); ++i) {
        const detail::Vertex& u = a.arr.vertex[i];
        const detail::Vertex& v = b.arr.vertex[i];
        if (std::ldexp(u.p.x, k) != v.p.x || std::ldexp(u.p.y, k) != v.p.y || u.cls != v.cls || u.orig != v.orig || u.j != v.j)
            ++d;
    }
    for (std::size_t i = 0; i < a.xvisit.size(); ++i) {
        const detail::XVisit& p = a.xvisit[i];
        const detail::XVisit& q = b.xvisit[i];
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
            p.tag.seg != q.tag.seg || p.tag.user != q.tag.user || a.xownerSeg[i] != b.xownerSeg[i])
            ++d;
    }
    for (std::size_t i = 0; i < a.xmove.size(); ++i)
        if (a.xmove[i] != b.xmove[i])
            ++d;
    return d;
}

Case movedCase(const Case& c, double dx, double dy)
{
    Case m = c;
    for (Paths* ps : {&m.ch0, &m.ch1, &m.open0, &m.open1})
        for (Path& p : *ps)
            p = corpus::shiftedBy(p, dx, dy);
    return m;
}

// One case of the corpus: in each of the given
// orientations, every check (G6.1 to G6.9, G6.12, G6.13) at scale 1; in full mode also, in every
// one of those orientations, the input scaled by 2^k for every k in {-250, -200, ..., 250} other
// than 0 and inside the domain, run with the moves and compared with scale 1 bit for bit (G6.14;
// that the scaled run passes every check follows, each check being invariant under the
// scaling), and each scale moved by (2^249, -2^249) and by (2^(k + 40), -2^(k + 40)) inside the
// domain, each a new input with every check.
Workspace g_scaled;
long g_scaleDiffs = 0;

void sweep(const Case& base, const std::string& label, Gate& g, bool offsets, const std::vector<int>& orientations, bool full,
           long& runs, double tip = 0.0)
{
    for (const int r : orientations) {
        const Case c = corpus::transformedCase(base, r, 0);
        if (!corpus::caseInDomain(c))
            continue;
        const std::string l = label + ", orientation " + std::to_string(r);
        noteCopy(theorem11(c, l), l, g, offsets, true, tip);
        ++runs;
        if (!full)
            continue;
        std::vector<int> scales;
        for (int k = -250; k <= 250; k += 50)
            if (k != 0)
                scales.push_back(k);
        for (const int k : scales) {
            const Case sc = corpus::transformedCase(base, r, k);
            if (!corpus::caseInDomain(sc))
                continue;
            const Status st = runCase(sc, g_scaled, true, false);
            GUARANTEE("G6.9 status not Ok", st == Status::Ok ? 0.0 : 1.0, 0.0);
            if (st != Status::Ok) {
                fail(l, "scaled by 2^" + std::to_string(k) + ": node() not Ok");
                continue;
            }
            const long d = scaledDifferences(g_on, g_scaled, k);
            ++g_tot.compared;
            g_scaleDiffs += d;
            GUARANTEE("G6.14 K12 with the moves: differences from scale 1 at 2^k", static_cast<double>(d), 0.0);
            if (d)
                fail(l, "G6.14 scaled by 2^" + std::to_string(k) + ": " + std::to_string(d) + " differences from scale 1");
        }
        scales.push_back(0);
        for (const int k : scales) {
            const Case sc = corpus::transformedCase(base, r, k);
            std::vector<int> moves{249};
            if (k + 40 < 249)
                moves.push_back(k + 40);   // else the same translation
            for (const int t : moves) {
                const double m = std::ldexp(1.0, t);
                const Case moved = movedCase(sc, m, -m);
                if (!corpus::caseInDomain(moved))
                    continue;
                const std::string lm = l + ", scale 2^" + std::to_string(k) + " moved by 2^" + std::to_string(t);
                noteCopy(theorem11(moved, lm), lm, g, offsets, false);
                ++runs;
                ++g_tot.moved;
            }
        }
    }
}

int g_part = 0, g_parts = 1;

// The thin faces of a case alone (moves on), in every orientation (printed beside the thin faces
// of G6.7c, which counts those of the case alone too).
long aloneThin(const Case& c)
{
    static Workspace ws;
    long thin = 0;
    for (int r = 0; r < 8; ++r) {
        const Case t = corpus::transformedCase(c, r, 0);
        if (!corpus::caseInDomain(t))
            continue;
        if (runCase(t, ws, true, false) != Status::Ok) {
            ++thin;
            continue;
        }
        thin += faces(ws, std::vector<char>(), nullptr).thin;
    }
    return thin;
}

void copies(bool full)
{
    const auto t0 = std::chrono::steady_clock::now();
    const std::vector<Shape> sh = shapes();
    long runs = 0, bases = 0;
    for (const Shape& s : sh) {
        const auto ts = std::chrono::steady_clock::now();
        {
            Case alone;
            alone.name = s.name;
            alone.eps = kCopyEps;
            alone.ch0.push_back(corpus::withTags(s.path, 0));
            const long t = aloneThin(alone);
            if (t != 0)
                std::printf("  the %s alone has %ld thin faces in its 8 orientations (counted by G6.7c too)\n", s.name.c_str(), t);
        }
        for (int di = 0; di < 6; ++di)
            for (int dir = 0; dir < 16; ++dir) {
                const int combos = full ? 4 : 1;
                for (int k = 0; k < combos; ++k) {
                    if (bases++ % g_parts != g_part)
                        continue;
                    const bool rev = full ? (k & 1) != 0 : (dir & 1) != 0;
                    const int rot = full ? ((k & 2) ? 1 : 0) : ((dir & 2) ? 1 : 0);
                    const int channel = (dir & 4) ? 1 : 0;
                    const Case base = copyCase(s, kDeltas[di], dir, rev, rot, channel);
                    char label[160];
                    std::snprintf(label, sizeof label, "%s, copy at %g eps, direction %d, %s%s", s.name.c_str(), kDeltas[di], dir,
                                  rev ? "reversed" : "same way", rot ? ", rotated start" : "");
                    std::vector<int> orientations;
                    if (full)
                        orientations = {0, 1, 2, 3, 4, 5, 6, 7};
                    else
                        orientations = {dir % 8};
                    sweep(base, label, g_copies, false, orientations, full, runs);
                }
            }
        std::printf("  copies of the %s: %.1f s\n", s.name.c_str(), since(ts));
    }
    std::printf("copies: %ld runs, %.1f s\n", runs, since(t0));
}

// Offsets inwards by d along their source (Corollary 11a (ii)): exact, axis-aligned.
void offsets(bool full)
{
    const auto t0 = std::chrono::steady_clock::now();
    long runs = 0;
    const double e = kCopyEps;
    for (int di = 0; di < 6; ++di) {
        const double d = kDeltas[di] * e;
        Case rect;
        rect.name = "rectangle and its inward offset";
        rect.eps = e;
        rect.ch0.push_back(corpus::withTags(test::genRect(-6, -3, 6, 3), 0));
        rect.ch0.push_back(corpus::withTags(test::genRect(-6 + d, -3 + d, 6 - d, 3 - d), 1));
        // The slot: lines y = +-1.5 from x = -3.5 to 3.5 and half circles about (+-3.5, 0) of
        // radius 1.5; its offset has radius 1.5 - d about the same centres (concentric, exact).
        auto slot = [](double r) {
            Path p;
            p.closed = true;
            const double pts[4][3] = {{-3.5, -r, 0.0}, {3.5, -r, 1.0}, {3.5, r, 0.0}, {-3.5, r, 1.0}};
            for (const auto& q : pts) {
                camclip::Vertex v;
                v.p = corpus::pt(q[0], q[1]);
                v.bulge = q[2];
                p.v.push_back(v);
            }
            return p;
        };
        Case sl;
        sl.name = "slot and its inward offset";
        sl.eps = e;
        sl.ch0.push_back(corpus::withTags(slot(1.5), 0));
        sl.ch0.push_back(corpus::withTags(slot(1.5 - d), 1));
        for (const Case& base : {rect, sl}) {
            char label[160];
            std::snprintf(label, sizeof label, "%s by %g eps", base.name.c_str(), kDeltas[di]);
            sweep(base, label, g_offsets, true, {0, 1, 2, 3, 4, 5, 6, 7}, full, runs);
        }
    }
    std::printf("offsets: %ld runs, %.1f s\n", runs, since(t0));
}

// The thin faces of one run of a case alone (moves on); -1 if it is not Ok.
long thinOf(const Case& c)
{
    static Workspace ws;
    if (runCase(c, ws, true, false) != Status::Ok)
        return -1;
    return faces(ws, std::vector<char>(), nullptr).thin;
}

// ---- Class (3): random loops that cross themselves, and their copies: each loop of 3 to 7 points in [-6, 6] x [-4, 4] (arcs with
// probability 0.4, |bulge| <= 0.8), a copy moved by delta in [1/16, 3/2) eps in a random direction
// (shortened by 2^-20 as copyCase), maybe reversed, in channel 0 or 1, in a random orientation,
// with every check of the copies (G6.1 to G6.9, G6.12, G6.13 gated; G6.7 to G6.7c reported).
// Every loop is taken, also one whose run alone has a thin face, and the thin faces of the loops alone are printed beside those of the
// runs with the copy. The copy of one segment at a crossing can ride on the walk of the other
// segment there (the verifier's round 2): reported by G6.7.
void selfCrossings(bool full)
{
    const auto t0 = std::chrono::steady_clock::now();
    test::Rng rng(0x5e1f0c55);
    const long n = full ? 1500 : 24;
    Box bx;
    bx.xmin = -6;
    bx.ymin = -4;
    bx.xmax = 6;
    bx.ymax = 4;
    long runs = 0, thinAlone = 0, loopsThinAlone = 0;
    for (long i = 0; i < n; ++i) {
        const Path sh = test::randomCrossingLoop(rng, rng.range(3, 7), bx, 0.4, 0.8);
        const double delta = rng.uniform(0.0625, 1.5) * (1.0 - 0x1p-20), ang = rng.uniform(0.0, 6.283185307179586);
        Path b = corpus::shiftedBy(sh, delta * kCopyEps * std::cos(ang), delta * kCopyEps * std::sin(ang));
        const bool rev = rng.coin();
        if (rev)
            b = test::reversedCopy(b);
        const int channel = rng.range(0, 1);
        const int r = rng.range(0, 7);
        Case alone;
        alone.name = "random self-crossing loop #" + std::to_string(i);
        alone.eps = kCopyEps;
        alone.ch0.push_back(corpus::withTags(sh, 0));
        Case c = alone;
        (channel == 0 ? c.ch0 : c.ch1).push_back(corpus::withTags(b, 1));
        const Case t = corpus::transformedCase(c, r, 0);
        if (!corpus::caseInDomain(t))
            continue;
        const long ta = thinOf(corpus::transformedCase(alone, r, 0));
        if (ta != 0) {
            ++loopsThinAlone;
            thinAlone += ta > 0 ? ta : 0;
        }
        char label[200];
        std::snprintf(label, sizeof label, "random self-crossing loop #%ld, copy at %.4f eps, angle %.4f, %s, channel %d, orientation %d", i,
                      delta, ang, rev ? "reversed" : "same way", channel, r);
        noteCopy(theorem11(t, label), label, g_crossing, false, true);
        ++runs;
    }
    std::printf("class (3), self-crossing loops: %ld runs; the loops alone: %ld with thin faces, %ld thin faces; %.1f s\n", runs,
                loopsThinAlone, thinAlone, since(t0));
}

// Class (3): a pocket, a rounded rectangle, a slot or a circle, its copy
// within 3/2 eps (shortened by 2^-20 as copyCase, maybe reversed, in channel 0 or 1), and a third
// path, a regular polygon of 3 to 6 sides that crosses both, in channel 0 or 1, in a random
// orientation (the verifier's mode "cross": edges of the copy without its Pi far from every corner
// of the copy, where the third path cuts the copy and its source). Every check of the copies; the
// third path (path 2) is neither the first drawing nor the copy.
void crossedShapes(bool full)
{
    const auto t0 = std::chrono::steady_clock::now();
    test::Rng rng(0xc2055ed5);
    const long n = full ? 400 : 12;
    long runs = 0;
    for (long i = 0; i < n; ++i) {
        const int which = rng.range(0, 3);
        const Path sh = which == 0   ? test::genRect(-6, -3, 6, 3)
                        : which == 1 ? test::genRoundedRect(corpus::pt(0, 0), 6, 3, 1.5)
                        : which == 2 ? test::genSlot(corpus::pt(0, 0), 10, 3)
                                     : test::genCircle(corpus::pt(0, 0), 4);
        const double delta = rng.uniform(0.0625, 1.5) * (1.0 - 0x1p-20), ang = rng.uniform(0.0, 6.283185307179586);
        Path b = corpus::shiftedBy(sh, delta * kCopyEps * std::cos(ang), delta * kCopyEps * std::sin(ang));
        const bool rev = rng.coin();
        if (rev)
            b = test::reversedCopy(b);
        const int chCopy = rng.range(0, 1);
        const int sides = rng.range(3, 6);
        const Point centre = corpus::pt(rng.uniform(-4, 4), rng.uniform(-3, 3));
        const double radius = rng.uniform(2, 7), phase = rng.uniform(0, 6.283185307179586);
        const Path third = test::genRegularPolygon(sides, centre, radius, phase);
        const int chThird = rng.range(0, 1);
        const int r = rng.range(0, 7);
        Case c;
        c.name = "crossed shape";
        c.eps = kCopyEps;
        c.ch0.push_back(corpus::withTags(sh, 0));
        (chCopy == 0 ? c.ch0 : c.ch1).push_back(corpus::withTags(b, 1));
        (chThird == 0 ? c.ch0 : c.ch1).push_back(corpus::withTags(third, 2));
        const Case t = corpus::transformedCase(c, r, 0);
        if (!corpus::caseInDomain(t))
            continue;
        char label[220];
        std::snprintf(label, sizeof label, "crossed shape #%ld (shape %d, copy at %.4f eps, angle %.4f, %s, channel %d; a %d-gon in channel %d), "
                      "orientation %d", i, which, delta, ang, rev ? "reversed" : "same way", chCopy, sides, chThird, r);
        noteCopy(theorem11(t, label), label, g_crossing, false, true);
        ++runs;
    }
    std::printf("class (3), shapes with a copy crossed by a third path: %ld runs, %.1f s\n", runs, since(t0));
}

// ---- Class (1): acute inward offsets.

// The inward offset by D (absolute) of a convex polygon given counter-clockwise: vertex i is the
// meet of the lines of the edges i - 1 and i, each moved by D to its left, in long double, then
// rounded (an error of a few units of the last place, far below the margin 2^-20 d that the
// callers leave to delta_M).
Path inwardOffset(const std::vector<Point>& p, double D)
{
    const std::size_t n = p.size();
    Path out;
    out.closed = true;
    for (std::size_t i = 0; i < n; ++i) {
        const Point a0 = p[(i + n - 1) % n], a1 = p[i], b1 = p[(i + 1) % n];
        const long double t1x = static_cast<long double>(a1.x) - a0.x, t1y = static_cast<long double>(a1.y) - a0.y;
        const long double t2x = static_cast<long double>(b1.x) - a1.x, t2y = static_cast<long double>(b1.y) - a1.y;
        const long double l1 = std::sqrt(t1x * t1x + t1y * t1y), l2 = std::sqrt(t2x * t2x + t2y * t2y);
        const long double n1x = -t1y / l1, n1y = t1x / l1, n2x = -t2y / l2, n2y = t2x / l2;
        const long double c1 = n1x * a0.x + n1y * a0.y + D, c2 = n2x * a1.x + n2y * a1.y + D;
        const long double det = n1x * n2y - n1y * n2x;
        camclip::Vertex v;
        v.p = Point{static_cast<double>((c1 * n2y - c2 * n1y) / det), static_cast<double>((n1x * c2 - n2x * c1) / det)};
        v.bulge = 0.0;
        out.v.push_back(v);
    }
    return out;
}

// d / sin(theta / 2) for the sharpest corner of the convex polygon p (d in eps): the distance of
// the source corner from the offset corner (Proposition 11b).
double tipBound(const std::vector<Point>& p, double d)
{
    const std::size_t n = p.size();
    double worst = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const Point a = p[(i + n - 1) % n], c = p[i], b = p[(i + 1) % n];
        const double ux = a.x - c.x, uy = a.y - c.y, vx = b.x - c.x, vy = b.y - c.y;
        const double theta = std::acos(std::max(-1.0, std::min(1.0, (ux * vx + uy * vy) / (std::hypot(ux, uy) * std::hypot(vx, vy)))));
        worst = std::max(worst, d / std::sin(theta / 2.0));
    }
    return worst;
}

Case offsetCase(const std::string& name, const std::vector<Point>& poly, double d, int channel)
{
    Case c;
    c.name = name;
    c.eps = kCopyEps;
    c.ch0.push_back(corpus::withTags(test::genPolygon(poly), 0));
    (channel == 0 ? c.ch0 : c.ch1).push_back(corpus::withTags(inwardOffset(poly, d * kCopyEps * (1.0 - 0x1p-20)), 1));
    return c;
}

// The triangles (-6, -h) (6, 0) (-6, h), apex half-angle atan(h / 12) from 0.7 to 45 degrees (h = 3
// is the verifier's case), each with its inward offset by every d of the copies, in channel d mod
// 2; every orientation, scale and move in long mode (split over the parts), one orientation in
// short mode. Then random convex polygons (3 to 8 points on a circle of radius 2 to 6, squeezed in
// x by 0.15 to 1, which makes acute corners) with an inward offset by d uniform in [1/16, 3/2],
// in channel 0 or 1, in a random orientation at scale 1 (part 1; 300 in long mode, 8 in short).
void acuteOffsets(bool full)
{
    const auto t0 = std::chrono::steady_clock::now();
    const double hs[10] = {0.15, 0.3, 0.6, 1.0, 1.5, 2.0, 3.0, 4.5, 7.0, 12.0};
    long runs = 0, bases = 0;
    for (int ti = 0; ti < 10; ++ti) {
        const std::vector<Point> tri{corpus::pt(-6, -hs[ti]), corpus::pt(6, 0), corpus::pt(-6, hs[ti])};
        for (int di = 0; di < 6; ++di) {
            if (bases++ % g_parts != g_part)
                continue;
            const Case base = offsetCase("triangle", tri, kDeltas[di], di % 2);
            char label[200];
            std::snprintf(label, sizeof label, "triangle (-6, -%g) (6, 0) (-6, %g), apex half-angle %.3f degrees, inward offset by %g eps", hs[ti],
                          hs[ti], std::atan(hs[ti] / 12.0) * 180.0 / 3.141592653589793, kDeltas[di]);
            std::vector<int> orientations;
            if (full)
                orientations = {0, 1, 2, 3, 4, 5, 6, 7};
            else
                orientations = {(ti + di) % 8};
            sweep(base, label, g_acute, true, orientations, full, runs, tipBound(tri, kDeltas[di]));
        }
    }
    if (g_part == (g_parts > 1 ? 1 : 0)) {
        test::Rng rng(0xac07e5ULL);
        const long n = full ? 300 : 8;
        for (long i = 0; i < n; ++i) {
            const int k = rng.range(3, 8);
            const double radius = rng.uniform(2, 6), squeeze = rng.uniform(0.15, 1.0), turn = rng.uniform(0, 6.283185307179586);
            std::vector<double> angles;
            while (static_cast<int>(angles.size()) < k) {
                const double a = rng.uniform(0, 6.283185307179586);
                bool apart = true;
                for (const double b : angles) {
                    const double g = std::fabs(a - b);
                    apart = apart && std::min(g, 6.283185307179586 - g) > 0.1;
                }
                if (apart)
                    angles.push_back(a);
            }
            std::sort(angles.begin(), angles.end());
            std::vector<Point> poly;
            for (const double a : angles) {
                // A circle squeezed in x, then turned: convex, counter-clockwise.
                const double x = squeeze * radius * std::cos(a), y = radius * std::sin(a);
                poly.push_back(corpus::pt(x * std::cos(turn) - y * std::sin(turn), x * std::sin(turn) + y * std::cos(turn)));
            }
            const double d = rng.uniform(0.0625, 1.5);
            const int channel = rng.range(0, 1), r = rng.range(0, 7);
            const Case base = offsetCase("random convex polygon", poly, d, channel);
            const Case t = corpus::transformedCase(base, r, 0);
            if (!corpus::caseInDomain(t))
                continue;
            char label[200];
            std::snprintf(label, sizeof label, "random convex polygon #%ld (%d points), inward offset by %.5f eps, channel %d, orientation %d", i, k,
                          d, channel, r);
            noteCopy(theorem11(t, label), label, g_acute, true, true, tipBound(poly, d));
            ++runs;
        }
    }
    std::printf("class (1), acute inward offsets: %ld runs, %.1f s\n", runs, since(t0));
}

// ---- Class (2): features narrower than 3 eps, small fillets and narrow
// slots, with copies as the corpus's (copyCase). Short mode: each shape and delta once (direction
// (3 shape + 5 delta) mod 16, its orientation, reversal and rotated start as in copies()); long mode:
// four directions per shape and delta, every orientation, scale and move (split over the parts).
void thinFeatures(bool full)
{
    const auto t0 = std::chrono::steady_clock::now();
    g_measureAlone = true;
    const double e = kCopyEps;
    std::vector<Shape> sh;
    for (const double w : {0.5, 1.0, 2.0, 2.9}) {
        char name[80];
        std::snprintf(name, sizeof name, "rectangle %g eps wide", w);
        sh.push_back({name, test::genRect(-6, 0, 6, w * e)});
    }
    for (const double w : {1.0, 2.0, 2.9, 3.0, 6.0, 10.0}) {
        char name[80];
        std::snprintf(name, sizeof name, "slot %g eps wide", w);
        sh.push_back({name, test::genSlot(corpus::pt(0, 0), 10, w * e)});
    }
    sh.push_back({"needle triangle 3 eps at its base", test::genPolygon({corpus::pt(-6, 0), corpus::pt(6, -1.5 * e), corpus::pt(6, 1.5 * e)})});
    for (const double r : {2.0, 5.0, 8.0}) {
        char name[80];
        std::snprintf(name, sizeof name, "rounded rectangle with fillets of %g eps", r);
        sh.push_back({name, test::genRoundedRect(corpus::pt(0, 0), 6, 3, r * e)});
    }
    sh.push_back({"circle of radius 5 eps", test::genCircle(corpus::pt(0, 0), 5 * e)});
    long runs = 0, bases = 0;
    for (std::size_t si = 0; si < sh.size(); ++si) {
        const Shape& s = sh[si];
        for (int di = 0; di < 6; ++di) {
            const int first = full ? static_cast<int>(si % 4) : static_cast<int>((3 * si + 5 * static_cast<std::size_t>(di)) % 16);
            for (int k = 0; k < (full ? 4 : 1); ++k) {
                if (bases++ % g_parts != g_part)
                    continue;
                const int dir = (first + 4 * k) % 16;
                const bool rev = (dir & 1) != 0;
                const int rot = (dir & 2) ? 1 : 0;
                const int channel = (dir & 4) ? 1 : 0;
                const Case base = copyCase(s, kDeltas[di], dir, rev, rot, channel);
                char label[200];
                std::snprintf(label, sizeof label, "%s, copy at %g eps, direction %d, %s%s", s.name.c_str(), kDeltas[di], dir,
                              rev ? "reversed" : "same way", rot ? ", rotated start" : "");
                std::vector<int> orientations;
                if (full)
                    orientations = {0, 1, 2, 3, 4, 5, 6, 7};
                else
                    orientations = {dir % 8};
                sweep(base, label, g_thinShapes, false, orientations, full, runs);
            }
        }
    }
    // The verifier's form of the case (a rectangle 2 eps wide, (-5, -1)..(5, 1) eps, with copies at
    // 1, 5/4, 1.38 and 3/2 eps in all 16 directions, in orientation 1, part 2), where M1 can move
    // the copy of a long wall onto the opposite wall; the same in every mode.
    if (g_part == (g_parts > 2 ? 2 : 0)) {
        const Shape v{"rectangle 2 eps wide about the axis", test::genRect(-5, -e, 5, e)};
        for (const double delta : {1.0, 1.25, 1.38021, 1.5})
            for (int dir = 0; dir < 16; ++dir) {
                const Case base = copyCase(v, delta, dir, false, 1, 0);
                char label[200];
                std::snprintf(label, sizeof label, "%s, copy at %g eps, direction %d, rotated start", v.name.c_str(), delta, dir);
                sweep(base, label, g_thinShapes, false, {1}, false, runs);
            }
    }
    // Short features narrower than 3 eps, where the class shows: rectangles 2.5 eps by
    // 33.55 eps and 2.129 eps by 87.41 eps (the verifier's sizes), whose own face is not thin
    // (area above eps times the perimeter), with copies at 1, 5/4, 1.38 and 3/2 eps in all 16
    // directions; one orientation (direction mod 8) in short mode, all 8 in long mode (part 2).
    // The copy of a long wall moved inwards and along (directions 10 and 14) comes within 3/2 of
    // the opposite wall, but one of its ends does not (Q1 fails there), so the opposite wall is
    // not a Pi of it; M1 can still move it onto the opposite wall's walk (a lower key inside
    // T_o), and G6.7 counts an edge without its Pi along the whole feature (about 32.5 and 86.7
    // eps from every corner of the copy). In a rectangle 2 eps wide (above) the opposite wall is
    // itself a Pi of such a copy, and G6.7 counts nothing.
    if (g_part == (g_parts > 2 ? 2 : 0)) {
        const Shape shortRects[2] = {{"rectangle 2.5 eps by 33.55 eps", test::genRect(-16.777216 * e, -1.25 * e, 16.777216 * e, 1.25 * e)},
                                     {"rectangle 2.129 eps by 87.41 eps", test::genRect(-43.705 * e, -1.0645 * e, 43.705 * e, 1.0645 * e)}};
        for (const Shape& v : shortRects)
            for (const double delta : {1.0, 1.25, 1.38021, 1.5})
                for (int dir = 0; dir < 16; ++dir) {
                    const Case base = copyCase(v, delta, dir, false, 0, 0);
                    char label[200];
                    std::snprintf(label, sizeof label, "%s, copy at %g eps, direction %d", v.name.c_str(), delta, dir);
                    std::vector<int> orientations;
                    if (full)
                        orientations = {0, 1, 2, 3, 4, 5, 6, 7};
                    else
                        orientations = {dir % 8};
                    sweep(base, label, g_shortThin, false, orientations, false, runs);
                }
    }
    for (const Shape& s : sh) {
        Case alone;
        alone.name = s.name;
        alone.eps = e;
        alone.ch0.push_back(corpus::withTags(s.path, 0));
        if (g_part == 0) {
            const long t = aloneThin(alone);
            if (t != 0)
                std::printf("  the %s alone has %ld thin faces in its 8 orientations (counted by G6.7c too)\n", s.name.c_str(), t);
        }
    }
    g_measureAlone = false;
    std::printf("class (2), thin features, small fillets and narrow slots (%zu shapes): %ld runs, %.1f s\n", sh.size(), runs, since(t0));
}

// ---- Theorem 11 with a chain Pi: the source's sides are cut into 1 to 4 consecutive
// segments (a line into collinear pieces, an arc into sub-arcs of its circle), and the copy keeps
// each side whole, moved by delta (1 - 2^-20) eps with delta uniform in [0, 3/2] in a random
// direction, in channel 0 or 1, in a random orientation at scale 1: a copy side is within 3/2 of
// the chain of its pieces, and G6.5 decides Q1 and Q2 against it (chainQ12). Strict: G6.6 gates
// every copy segment inside the class. 24 cases in short mode, 300 in long mode (part 1). A Pi of
// one segment would not hold these copies: G6.6 would fail on them.
void chains(bool full)
{
    const auto t0 = std::chrono::steady_clock::now();
    test::Rng rng(0xc4a175ULL);
    const double e = kCopyEps;
    const long n = full ? 300 : 24;
    long runs = 0;
    for (long i = 0; i < n; ++i) {
        const Path base = test::randomStarLoop(rng, rng.range(3, 8), corpus::pt(0, 0), 2, 5, 0.4);
        Path src;
        src.closed = true;
        for (std::size_t k = 0; k < base.v.size(); ++k) {
            const camclip::Vertex& a = base.v[k];
            const camclip::Vertex& b = base.v[(k + 1) % base.v.size()];
            const int m = rng.range(1, 4);
            Point c;
            double r = 0.0;
            if (a.bulge != 0.0)
                test::arcCentre(a.p, b.p, a.bulge, c, r);
            const double sweep = 4.0 * std::atan(a.bulge), t0a = a.bulge != 0.0 ? std::atan2(a.p.y - c.y, a.p.x - c.x) : 0.0;
            for (int j = 0; j < m; ++j) {
                camclip::Vertex v;
                const double t = static_cast<double>(j) / m;
                if (j == 0)
                    v.p = a.p;
                else if (a.bulge == 0.0)
                    v.p = corpus::pt(a.p.x + t * (b.p.x - a.p.x), a.p.y + t * (b.p.y - a.p.y));
                else
                    v.p = corpus::pt(c.x + r * std::cos(t0a + t * sweep), c.y + r * std::sin(t0a + t * sweep));
                v.bulge = a.bulge != 0.0 ? std::tan(sweep / m / 4.0) : 0.0;
                src.v.push_back(v);
            }
        }
        const double delta = rng.uniform(0.0, 1.5) * (1.0 - 0x1p-20), ang = rng.uniform(0, 6.283185307179586);
        const Path cp = corpus::shiftedBy(base, delta * e * std::cos(ang), delta * e * std::sin(ang));
        Case c;
        c.name = "chain";
        c.eps = e;
        c.ch0.push_back(corpus::withTags(src, 0));
        const int channel = rng.range(0, 1), r = rng.range(0, 7);
        (channel == 0 ? c.ch0 : c.ch1).push_back(corpus::withTags(cp, 1));
        if (g_part != (g_parts > 1 ? 1 : 0))
            continue;
        const Case t = corpus::transformedCase(c, r, 0);
        if (!corpus::caseInDomain(t))
            continue;
        char label[200];
        std::snprintf(label, sizeof label, "chain #%ld (%zu source segments, %zu copy segments), copy at %.5f eps, angle %.5f, channel %d, "
                      "orientation %d", i, src.v.size(), base.v.size(), delta, ang, channel, r);
        noteCopy(theorem11(t, label), label, g_chains, false, true);
        ++runs;
    }
    if (g_part == (g_parts > 1 ? 1 : 0)) {
        GUARANTEE("G6.5 chains: copy segments gated with a chain Pi (0: none, the family does not test chains)",
                  g_chains.chainGated > 0 ? 0.0 : 1.0, 0.0);
        if (g_chains.chainGated == 0)
            fail("chains", "no copy segment was gated with a chain Pi");
        std::printf("chains: %ld runs, %ld copy segments under Theorem 11, %ld of them with a chain Pi, %.1f s\n", runs, g_chains.gated,
                    g_chains.chainGated, since(t0));
    }
}

// ---- The empty walk (part 0).
//
// Theorem 11 (a) with an empty walk: a copy segment 0.596 eps long whose two ends are welded into
// one vertex with points of the source (the verifier's case, found by a random search of degenerate
// inputs, seed 4 #15), at eps 2^-176 and scaled by 2^152 (eps 2^-24), in all 8 orientations. It
// satisfies Q1 to Q3, its walk is empty (v_s = v_e) and M1 skips it; it rides on no edge before
// or after the moves, as Theorem 11 (a) says of an empty walk. Gated: G6.5 0 violations, and the
// empty walk under Theorem 11 met in every run (> 0).
void emptyWalkCopy()
{
    const double p0[7][2] = {{0x0p+0, 0x1.26e8b154482cp-152},
                             {0x0p+0, 0x1.26e8b154482cp-152},
                             {-0x1.e506a1b6b17dcp-178, 0x1.26e8b0f7c8db4p-152},
                             {0x1.55bc1147150ecp-151, 0x1.78f1518ec7da2p-205},
                             {0x1.55bc1120e8993p-151, -0x1.0ed229b1ecf94p-180},
                             {0x1.23e605f4542cap-205, -0x1.08a24d3ef76eap-152},
                             {-0x1.395343f57958ap-152, -0x1.03346a106acaep-204}};
    const double p1[7][2] = {{-0x1.3953439fb1f16p-152, 0x1.09699331ee31ep-178},
                             {0x1.571d9d3024d54p-178, -0x1.08a24cfc9d09cp-152},
                             {0x1.55bc114bcc4cdp-151, 0x1.8b6a120c801c2p-179},
                             {0x1.55bc1171f8c26p-151, 0x1.096993a1d9769p-178},
                             {-0x1.1bd2095612d28p-179, 0x1.26e8b13a23402p-152},
                             {0x1.571d9d0ba8148p-178, 0x1.26e8b196a290ep-152},
                             {0x1.571d9d0ba8148p-178, 0x1.26e8b196a290ep-152}};
    long runs = 0, missing = 0;
    for (const int k : {0, 152}) {
        Path a, b;
        a.closed = b.closed = true;
        for (const auto& q : p0) {
            camclip::Vertex v;
            v.p = Point{std::ldexp(q[0], k), std::ldexp(q[1], k)};
            a.v.push_back(v);
        }
        for (const auto& q : p1) {
            camclip::Vertex v;
            v.p = Point{std::ldexp(q[0], k), std::ldexp(q[1], k)};
            b.v.push_back(v);
        }
        Case c;
        c.name = "a copy segment with an empty walk";
        c.eps = std::ldexp(0x1p-176, k);
        c.ch0.push_back(corpus::withTags(a, 0));
        c.ch1.push_back(corpus::withTags(b, 1));
        for (int r = 0; r < 8; ++r) {
            const Case t = corpus::transformedCase(c, r, 0);
            const std::string label = c.name + ", scaled by 2^" + std::to_string(k) + ", orientation " + std::to_string(r);
            if (!CHECK_MSG(corpus::caseInDomain(t), label + ": not in the domain"))
                continue;
            const CopyResult res = theorem11(t, label);
            noteCopy(res, label, g_regress, false, false);
            ++runs;
            if (res.emptyWalk == 0) {
                ++missing;
                fail(label, "no copy segment under Theorem 11 with an empty walk");
            }
        }
    }
    GUARANTEE("G6.5 empty walk: runs without the empty walk under Theorem 11", static_cast<double>(missing), 0.0);
    std::printf("empty walk, a copy segment with an empty walk: %ld runs, %ld segments under Theorem 11, %ld with an empty walk, "
                "G6.5 violations %ld\n",
                runs, g_regress.gated, g_regress.emptyWalk, g_regress.violations);
}

// ---- Ends owned apart from their weld (part 1 of the long gate).
//
// (i) and (ii): v_s and v_e of Theorem 11 (a) are the owners of the end points, not the vertices
// they are welded into (a later vertex can own a welded point), so va = vb neither makes nor
// breaks an empty walk:
//   (i) the verifier's arcs #712 seed 3: a circle of radius 0.806 eps of two half arcs and its copy
//       0.40 eps away, both in channel 0. The copy's half arcs are welded into vertices 0 and 1,
//       both ends owned by vertex 2: the walk is empty and M1 skips them;
//   (ii) the verifier's fine #280 seed 2 (a loop of 15 points with arcs and steps below eps) and its
//       copy moved by 2^-30, 1/16, 1/4 and 1/2 eps in 4 directions: segments whose ends are welded
//       into one vertex but owned by two; the walk is not empty and they move.
// Gated: G6.5 0 violations, and both kinds of segment met (> 0 each).
// (iii) Theorem 11 (d): an edge of o's walk that carried o and struts only is kept when a later
// move puts a segment on it, and that segment can be one of higher rank whose own walk of M1 runs
// over it (the verifier's fine #4000 seed 3 #189: edge 11 carried o = segment 7 and strut 20,
// and after the moves strut 20 and segment 10, MoveMoved). Run with every segment of the loop as an o against its own path's segments of lower
// rank (g_everySegment), all 8 orientations. Gated: G6.5 0 violations (the restated (d): no edge
// kept with struts only), and the kind met (> 0).
void regressions40()
{
    const auto t0 = std::chrono::steady_clock::now();
    auto mk = [](std::initializer_list<std::array<double, 3>> pts) {
        Path p;
        p.closed = true;
        for (const auto& q : pts) {
            camclip::Vertex v;
            v.p = Point{q[0], q[1]};
            v.bulge = q[2];
            p.v.push_back(v);
        }
        return p;
    };
    const double e = 0x1p-24;
    long runs = 0;
    {
        Case c;
        c.name = "weld (i), arcs #712 seed 3: a circle of radius 0.806 eps and its copy";
        c.eps = e;
        c.ch0.push_back(corpus::withTags(
            mk({{-0x1.268f0fcb96378p-27, -0x1.9bc9660a3a128p-27, 1.0}, {0x1.77cd982653c11p-24, -0x1.9bc9660a3a128p-27, 1.0}}), 0));
        c.ch0.push_back(corpus::withTags(mk({{0x1.04eb810b56836p-26, 0x0p+0, 1.0}, {0x1.10475ada7f0bap-24, 0x0p+0, 1.0}}), 1));
        for (int r = 0; r < 8; ++r) {
            const Case t = corpus::transformedCase(c, r, 0);
            const std::string label = c.name + ", orientation " + std::to_string(r);
            if (!CHECK_MSG(corpus::caseInDomain(t), label + ": not in the domain"))
                continue;
            noteCopy(theorem11(t, label), label, g_regress40, false, false);
            ++runs;
        }
    }
    {
        const Path p = mk({{-0x0p+0, 0x0p+0, -0x0p+0},
                           {0x1.1271069ddbf22p-25, 0x1.45725c690b15cp-25, 0x1.a294d824c2d1p-4},
                           {0x1.17a47fcf9dap-25, 0x1.44ca5793efb84p-26, 0x1.efc78a1a0598cp-2},
                           {-0x1.c2dfe7320f98p-29, 0x1.e8fd9ef870ddap-26, -0x0p+0},
                           {0x1.8dd622f3b588p-26, 0x1.42a36b5c6ca3p-29, 0x1.3c5cf5f3200aap-1},
                           {-0x1.daa66e701fd94p-24, 0x1.c0dfa002c7913p-25, -0x0p+0},
                           {-0x1.4051208f40a9ap-25, -0x1.a9f0451857ad7p-25, -0x0p+0},
                           {-0x1.0853a94d2d7bep-24, -0x1.2d39430ec5ffap-25, 0x1.287ab7eb55c8p-2},
                           {-0x1.cd50ecf3cd802p-25, 0x1.c85b0a24b3b77p-24, -0x0p+0},
                           {-0x1.e1edbe1c80c3fp-25, 0x1.25be199737b6p-22, -0x0p+0},
                           {-0x1.c4e423b52c5a8p-27, 0x1.bce2457a6d0dap-22, -0x0p+0},
                           {-0x1.9bf96c6b54b25p-27, 0x1.da4e17ec75ff3p-22, -0x0p+0},
                           {-0x1.4ca823e32880ap-24, 0x1.b025bc5b76eb5p-22, -0x0p+0},
                           {0x1.2beeecaf8008p-26, 0x1.06a937c2c8526p-21, -0x1.8921469b2d2ap-3},
                           {-0x1.e9c6cf3e8a74ap-21, 0x1.f504612e6cc4ep-20, -0x0p+0}});
        for (const double delta : {0x1p-30, 0.0625, 0.25, 0.5})
            for (const int dir : {0, 4, 8, 12})
                for (int r = 0; r < 8; ++r) {
                    const double ang = dir * 3.141592653589793 / 8.0, m = delta * e * (1.0 - 0x1p-20);
                    Case c;
                    c.name = "weld (ii), fine #280 seed 2 and its copy";
                    c.eps = e;
                    c.ch0.push_back(corpus::withTags(p, 0));
                    c.ch1.push_back(corpus::withTags(corpus::shiftedBy(p, m * std::cos(ang), m * std::sin(ang)), 1));
                    const Case t = corpus::transformedCase(c, r, 0);
                    char label[200];
                    std::snprintf(label, sizeof label, "%s at %g eps, direction %d, orientation %d", c.name.c_str(), delta, dir, r);
                    if (!CHECK_MSG(corpus::caseInDomain(t), std::string(label) + ": not in the domain"))
                        continue;
                    noteCopy(theorem11(t, label), label, g_regress40, false, false);
                    ++runs;
                }
    }
    {
        const Path p = mk({{0x0p+0, 0x0p+0, 0x0p+0},
                           {-0x1.c197b5bb14fb7p-24, 0x1.40da131705c41p-24, -0x1.1b7936c5903a4p-2},
                           {-0x1.0388c43825a86p-23, 0x1.fda3dfa471f02p-24, 0x0p+0},
                           {-0x1.c986deb998862p-24, 0x1.d94346ccf439ep-23, 0x0p+0},
                           {-0x1.71c1213eeffbp-23, 0x1.934c495436136p-22, 0x0p+0},
                           {-0x1.1ce1b5c4b30eap-23, 0x1.9f799117b4bacp-22, 0x0p+0},
                           {-0x1.f0fc7b5c24f35p-24, 0x1.5e39385786bbap-22, 0x0p+0},
                           {-0x1.5d4d2588c43cap-24, 0x1.559f017b0a5ebp-22, -0x1.d6e1aaa81a45ap-1},
                           {-0x1.a2f582aa5c99ap-24, 0x1.eed8bd366af0cp-23, 0x0p+0},
                           {-0x1.a55e5064efa89p-24, 0x1.f98becebc576ep-23, 0x0p+0},
                           {-0x1.fa468fbc40525p-24, 0x1.194670f87f92cp-22, 0x0p+0},
                           {0x1.61605309f6018p-20, 0x1.38f7146fe86b7p-19, 0x0p+0}});
        Case c;
        c.name = "weld (iii), fine #4000 seed 3 #189, every segment against its path";
        c.eps = e;
        c.ch0.push_back(corpus::withTags(p, 0));
        g_everySegment = true;
        for (int r = 0; r < 8; ++r) {
            const Case t = corpus::transformedCase(c, r, 0);
            const std::string label = c.name + ", orientation " + std::to_string(r);
            if (!CHECK_MSG(corpus::caseInDomain(t), label + ": not in the domain"))
                continue;
            noteCopy(theorem11(t, label), label, g_regress40, false, false);
            ++runs;
        }
        g_everySegment = false;
    }
    const Gate& g = g_regress40;
    GUARANTEE("G6.5 weld (i): gated segments with ends welded into two vertices, owned by one (0: not met)",
              g.weldTwoOwnerOne > 0 ? 0.0 : 1.0, 0.0);
    if (g.weldTwoOwnerOne == 0)
        fail("weld (i)", "no gated segment with ends welded into two vertices and owned by one");
    GUARANTEE("G6.5 weld (ii): gated segments with ends welded into one vertex, owned by two (0: not met)",
              g.weldOneOwnersTwo > 0 ? 0.0 : 1.0, 0.0);
    if (g.weldOneOwnersTwo == 0)
        fail("weld (ii)", "no gated segment with ends welded into one vertex and owned by two");
    GUARANTEE("G6.5 weld (iii): edges of (d) kept by a later segment's move of M1 (0: not met)", g.keptByM1 > 0 ? 0.0 : 1.0,
              0.0);
    if (g.keptByM1 == 0)
        fail("weld (iii)", "no edge of (d) kept with a segment of higher rank that moved in M1");
    std::printf("ends owned apart from their weld: %ld runs, %ld segments under Theorem 11, %ld with an empty walk; ends welded into one vertex and "
                "owned by two %ld, welded into two and owned by one %ld; (d) kept by a later move of M1 %ld; G6.5 violations %ld; %.1f s\n",
                runs, g.gated, g.emptyWalk, g.weldOneOwnersTwo, g.weldTwoOwnerOne, g.keptByM1, g.violations, since(t0));
}

// ---- Copies of copies and copies farther apart than 3/2.
//
// Not proven, and not gated as such: measured. Each shape of the corpus with (a) a copy at d1 and a
// copy of that copy at d2 further in the same direction (d1, d2 in {1/2, 1, 5/4, 3/2}, d1 + d2 >
// 3/2: the outer copy is farther than 3/2 from the source, item 2), and (b) one copy at 2, 5/2 or
// 3 eps (item 1). Every segment of every path is an o against a Pi of lower rank on any path
// (g_everySegment): gated, as everywhere, G6.5 on every segment that the exact test puts inside
// Q1 to Q3, G6.9, G6.12, G6.13; reported: the segments outside, the edges without their Pi and
// the thin faces, how many are not inside D(v', 4) of one corner of a copy, and the worst reach.
void copyChains(bool full)
{
    const auto t0 = std::chrono::steady_clock::now();
    const std::vector<Shape> sh = shapes();
    const double pairs[][2] = {{0.5, 1.5}, {1.0, 1.0}, {1.25, 1.25}, {1.5, 1.5}, {2.0, 0.0}, {2.5, 0.0}, {3.0, 0.0}};
    const std::vector<int> dirs = full ? std::vector<int>{1, 4, 9, 14} : std::vector<int>{3};
    long runs = 0, bases = 0;
    g_everySegment = true;
    for (const Shape& s : sh)
        for (const auto& pr : pairs)
            for (const int dir : dirs) {
                if (bases++ % g_parts != g_part)
                    continue;
                const double ang = dir * 3.141592653589793 / 8.0;
                const double m1 = pr[0] * kCopyEps * (1.0 - 0x1p-20), m2 = pr[1] * kCopyEps * (1.0 - 0x1p-20);
                const Path c1 = corpus::shiftedBy(s.path, m1 * std::cos(ang), m1 * std::sin(ang));
                Case c;
                c.name = s.name;
                c.eps = kCopyEps;
                c.ch0.push_back(corpus::withTags(s.path, 0));
                c.ch1.push_back(corpus::withTags(test::reversedCopy(c1), 1));
                if (pr[1] > 0.0)
                    c.ch0.push_back(corpus::withTags(corpus::shiftedBy(c1, m2 * std::cos(ang), m2 * std::sin(ang)), 2));
                char label[200];
                if (pr[1] > 0.0)
                    std::snprintf(label, sizeof label, "%s, copy at %g eps and its copy %g eps further, direction %d", s.name.c_str(), pr[0],
                                  pr[1], dir);
                else
                    std::snprintf(label, sizeof label, "%s, copy at %g eps, direction %d", s.name.c_str(), pr[0], dir);
                std::vector<int> orientations;
                if (full)
                    orientations = {0, 1, 2, 3, 4, 5, 6, 7};
                else
                    orientations = {dir % 8};
                for (const int r : orientations) {
                    const Case t = corpus::transformedCase(c, r, 0);
                    if (!corpus::caseInDomain(t))
                        continue;
                    const std::string l = std::string(label) + ", orientation " + std::to_string(r);
                    noteCopy(theorem11(t, l), l, pr[1] > 0.0 ? g_copyOfCopy : g_farCopy, false, false);
                    ++runs;
                }
            }
    g_everySegment = false;
    std::printf("copies of copies and far copies: %ld runs; segments under Theorem 11 %ld and %ld, outside Q1 to Q3 %ld and %ld; %.1f s\n",
                runs, g_copyOfCopy.gated, g_farCopy.gated, g_copyOfCopy.movedOutside, g_farCopy.movedOutside, since(t0));
}

// ---- G6.11: the move onto the empty walk is never met.
//
// A closed walk that is not empty has o(a) = o(b) = V, a and b interior to the convex cell C(V)
// (Lemma C): a line o lies in C(V) and visits V alone; an arc o with a usable T_o has
// |bulge| <= 1 and a chord below 2 * 0.523 eps, so a sagitta below eps, and the normalisation
// made it a line. moves.cpp counts the case in NodingStats::moveDefects.
// Checked here on the configuration that comes nearest: a half circle o from a = (-0.45, 0) to
// b = (0.45, 0) (in eps) below its chord, a and b welded to the point V = (0, 0) of a path that
// comes first, and the point W = (0, -0.85) of another path 0.40 from the bottom of the half
// circle: o is made a line by the normalisation (chordedArcs), its walk is empty and it is
// skipped. And on random sub-eps loops: closed paths of 3 to 6 points on the eps/8 grid of a
// square of side 3 eps with bulges in {0, +-1/2, +-1}, each with a far point, two or three of
// them, in both channels. Every run in every orientation, with G6.1 to G6.4, G6.12 and G6.13;
// the gate: moves onto the empty walk and moveDefects, 0.
void emptyWalks(bool full)
{
    const double e = kCopyEps;
    std::vector<Case> cases;
    {
        Case c;
        c.name = "a half circle with both ends at one vertex, 0.40 eps from another";
        c.eps = e;
        Path a;
        a.closed = true;
        const double pa[4][3] = {{1.0, 3.0, 0.0}, {-0.45 * e, 0.0, 1.0}, {0.45 * e, 0.0, 0.0}, {3.0, 3.0, 0.0}};
        for (const auto& q : pa) {
            camclip::Vertex v;
            v.p = corpus::pt(q[0], q[1]);
            v.bulge = q[2];
            a.v.push_back(v);
        }
        c.ch0.push_back(corpus::withTags(test::genPolygon({corpus::pt(0, 0), corpus::pt(-1, 4), corpus::pt(-3, 3)}), 0));
        c.ch0.push_back(corpus::withTags(a, 1));
        c.ch1.push_back(corpus::withTags(test::genPolygon({corpus::pt(0, -0.85 * e), corpus::pt(-3, -4), corpus::pt(3, -4)}), 2));
        cases.push_back(c);
    }
    test::Rng rng(0x5eed2511);
    const int randomCases = full ? 2000 : 20;
    for (int i = 0; i < randomCases; ++i) {
        Case c;
        c.name = "random sub-eps loops #" + std::to_string(i);
        c.eps = e;
        const int loops = rng.range(2, 3);
        for (int l = 0; l < loops; ++l) {
            Path p;
            p.closed = true;
            const int n = rng.range(3, 6);
            for (int k = 0; k < n; ++k) {
                camclip::Vertex v;
                if (k == 0) {
                    const double ang = rng.uniform(0.0, 6.283185307179586);
                    v.p = corpus::pt(std::ldexp(std::round(std::ldexp(3.0 * std::cos(ang), 10)), -10),
                                     std::ldexp(std::round(std::ldexp(3.0 * std::sin(ang), 10)), -10));
                } else {
                    v.p = corpus::pt(rng.range(-12, 12) * e / 8.0, rng.range(-12, 12) * e / 8.0);
                }
                const double bulges[5] = {0.0, 0.5, -0.5, 1.0, -1.0};
                v.bulge = k == 0 ? 0.0 : bulges[rng.range(0, 4)];
                p.v.push_back(v);
            }
            (rng.coin() ? c.ch0 : c.ch1).push_back(corpus::withTags(p, l));
        }
        cases.push_back(c);
    }
    static Workspace off, on;
    long runs = 0, removed = 0, defects = 0, skippedOneVertex = 0;
    std::string first;
    for (std::size_t ci = 0; ci < cases.size(); ++ci)
        for (int r = 0; r < 8; ++r) {
            const Case t = corpus::transformedCase(cases[ci], r, 0);
            if (!corpus::caseInDomain(t))
                continue;
            const std::string label = t.name + ", orientation " + std::to_string(r);
            const Status s0 = runCase(t, off, false), s1 = runCase(t, on, true);
            GUARANTEE("G6.9 status not Ok", s0 == Status::Ok && s1 == Status::Ok ? 0.0 : 1.0, 0.0);
            if (s0 != Status::Ok || s1 != Status::Ok) {
                fail(label, "node() not Ok");
                continue;
            }
            checkMoves(on, off, label);
            {
                noracle::ODrawings d;
                checkOracle(on, d, label);
            }
            ++runs;
            removed += on.stats.m1Removed;
            defects += on.stats.moveDefects;
            if ((on.stats.m1Removed || on.stats.moveDefects) && first.empty())
                first = label;
            for (std::int32_t sg = 0; sg < on.xinputSegs; ++sg)
                if (on.xseg[uz(sg)].va == on.xseg[uz(sg)].vb && on.xmove[uz(sg)] == detail::MoveSkipped)
                    ++skippedOneVertex;
            if (ci == 0) {
                // The half circle: a line now, from V to V, skipped.
                bool seen = false;
                for (std::int32_t sg = 0; sg < on.xinputSegs; ++sg) {
                    const XSeg& S = on.xseg[uz(sg)];
                    if (S.path == 1 && S.va >= 0 && S.va == S.vb) {
                        seen = true;
                        CHECK_MSG(S.bulge == 0.0 && on.xmove[uz(sg)] == detail::MoveSkipped,
                                  label + ": the half circle not a line from V to V, skipped");
                    }
                }
                CHECK_MSG(seen, label + ": no segment of the half circle's path from one vertex to itself");
            }
        }
    GUARANTEE("G6.11 moves onto the empty walk and move defects (never)", static_cast<double>(removed + defects), 0.0);
    if (removed + defects)
        fail(first, "G6.11 " + std::to_string(removed) + " moves onto the empty walk, " + std::to_string(defects) + " move defects");
    std::printf("G6.11: %ld runs (the half circle and %d random sub-eps cases, 8 orientations), %ld moves onto the empty walk, %ld move "
                "defects; %ld segments from a vertex to itself skipped (empty walks); node() so far %.1f s, oracle so far %.1f s\n",
                runs, randomCases, removed, defects, skippedOneVertex, g_tot.nodeSeconds, g_tot.oracleSeconds);
}

// ---- G6.10: kernel errors are failures, never silent.

// A failure injected into decisions of every family of a clean run of node() on `c` (its moves
// on, the default), one run per decision taken: every decision of a family with at most `every`
// of them, else `every` of them spread evenly (k = 0, step, 2 step, ...), all in one workspace
// that is used again and again (the crash of X7 in std::sort needed the state of earlier runs).
// Returns the injections that node() answered with Status::Ok, kernelErrors 0 or a non-empty
// arrangement; `tried` counts the injections.
long injectEveryFamily(const Case& c, long long every, long& tried, long long perFamily[])
{
    const std::vector<NodingPath> in = corpus::inputsOf(c);
    NodingOptions opt;
    opt.eps = c.eps;
    static Workspace ws;
    const int nf = static_cast<int>(detail::XFamily::Count);
    std::vector<long long> count(static_cast<std::size_t>(nf));
    const detail::XFamilyStats* st = detail::xKernelStats();
    for (int f = 0; f < nf; ++f)
        count[static_cast<std::size_t>(f)] = -(st[f].stage0 + st[f].stage1 + st[f].exact);
    const long long before = detail::xKernelErrors();
    const Status sc = detail::node(in.data(), in.size(), opt, ws);
    if (!CHECK_MSG(sc == Status::Ok && ws.stats.kernelErrors == 0 && detail::xKernelErrors() == before && ws.stats.m1Moved > 0,
                   c.name + ": the run without injection is not Ok, has kernel errors or moves nothing"))
        return 1;
    for (int f = 0; f < nf; ++f) {
        count[static_cast<std::size_t>(f)] += st[f].stage0 + st[f].stage1 + st[f].exact;
        perFamily[f] = count[static_cast<std::size_t>(f)];
    }
    long silent = 0;
    for (int f = 0; f < nf; ++f) {
        const long long n = count[static_cast<std::size_t>(f)];
        const long long step = n > every ? n / every : 1;
        for (long long k = 0; k < n; k += step) {
            detail::xKernelFailForTest(static_cast<detail::XFamily>(f), k);
            const Status s = detail::node(in.data(), in.size(), opt, ws);
            detail::xKernelFailForTest(static_cast<detail::XFamily>(f), -1);
            ++tried;
            if (s == Status::Ok || ws.stats.kernelErrors == 0 || !ws.arr.edge.empty()) {
                if (++silent <= 5)
                    std::printf("G6.10b: X%d decision %lld of %lld answered silently (status %d, kernel errors %lld)\n", f + 1, k, n,
                                static_cast<int>(s), ws.stats.kernelErrors);
            }
        }
    }
    return silent;
}

void kernelErrors(bool full)
{
    // Two crossing squares (crossings of X1), and an input point 1.25 eps off the interior of a
    // long segment of the other square (a crossing strut: X11, X5 and X1 in crossingStrut).
    Box b;
    b.xmin = -4;
    b.ymin = -4;
    b.xmax = 4;
    b.ymax = 4;
    const double e = tolerance(b);
    Case c;
    c.name = "kernel errors";
    c.ch0.push_back(corpus::withTags(test::genRect(-4, -4, 2, 2), 0));
    c.ch1.push_back(corpus::withTags(test::genPolygon({corpus::pt(-1, -1), corpus::pt(4, -1), corpus::pt(4, 4), corpus::pt(-3, 4),
                                                       corpus::pt(-3, 2 + 1.25 * e)}), 1));
    const std::vector<NodingPath> in = corpus::inputsOf(c);
    NodingOptions opt;
    static Workspace ws;
    long silent = 0, tried = 0;
    const long long before = detail::xKernelErrors();
    const Status s0 = detail::node(in.data(), in.size(), opt, ws);
    const bool clean = s0 == Status::Ok && ws.stats.kernelErrors == 0 && detail::xKernelErrors() == before && ws.stats.strutCrossings > 0 &&
                       ws.stats.xCrossings > 0;
    GUARANTEE("G6.10 kernel errors: the clean run not Ok", clean ? 0.0 : 1.0, 0.0);
    if (!clean)
        fail(c.name, "the run without injection is not Ok, has kernel errors, or has no crossing strut or crossing");
    for (int which = 0; which < 2; ++which) {
        auto run = [&]() {
            return which == 0 ? detail::node(in.data(), in.size(), opt, ws) : detail::construct(in.data(), in.size(), opt, ws);
        };
        // The decisions of each family in a clean run of this function.
        long long count[static_cast<int>(detail::XFamily::Count)];
        const detail::XFamilyStats* st = detail::xKernelStats();
        for (int f = 0; f < static_cast<int>(detail::XFamily::Count); ++f)
            count[f] = -(st[f].stage0 + st[f].stage1 + st[f].exact);
        const Status sc = run();
        if (!CHECK_MSG(sc == Status::Ok && ws.stats.kernelErrors == 0, "kernel errors: a clean run failed"))
            continue;
        for (int f = 0; f < static_cast<int>(detail::XFamily::Count); ++f)
            count[f] += st[f].stage0 + st[f].stage1 + st[f].exact;
        for (const detail::XFamily f : {detail::XFamily::X1, detail::XFamily::X5, detail::XFamily::X11}) {
            const long long n = count[static_cast<int>(f)];
            CHECK_MSG(n > 0, "kernel errors: the case makes no decision of a family it should");
            for (long long k = 0; k < n; ++k) {
                detail::xKernelFailForTest(f, k);
                const Status s = run();
                detail::xKernelFailForTest(f, -1);
                ++tried;
                if (s == Status::Ok || ws.stats.kernelErrors == 0 || !ws.arr.edge.empty())
                    ++silent;
            }
        }
    }
    GUARANTEE("G6.10 injected kernel errors answered silently", static_cast<double>(silent), 0.0);
    if (silent)
        fail(c.name, "G6.10 " + std::to_string(silent) + " injected kernel errors gave a result");
    std::printf("G6.10: %ld injected kernel errors (X1, X5, X11; node() and construct()), every one a failed status\n", tried);

    // G6.10b: every family X1 to X11 on a copy with moves (a rounded rectangle and its copy
    // 0.7e-7, 0.3e-7 off in the other channel, eps 2^-24). A failed X7 or X8 decision makes the
    // comparator of a sort along a piece or about a vertex inconsistent; with std::sort the
    // process crashed in computeCellVisits.
    Case cp;
    cp.name = "kernel errors in every family, a copy";
    cp.eps = 0x1p-24;
    cp.ch0.push_back(corpus::withTags(test::genRoundedRect(corpus::pt(0, 0), 6, 3, 1.5), 0));
    cp.ch1.push_back(corpus::withTags(corpus::shiftedBy(test::genRoundedRect(corpus::pt(0, 0), 6, 3, 1.5), 0.7e-7, 0.3e-7), 1));
    long tried2 = 0;
    long long perFamily[static_cast<int>(detail::XFamily::Count)] = {};
    const long silent2 = injectEveryFamily(cp, full ? 1000000 : 400, tried2, perFamily);
    GUARANTEE("G6.10b injected kernel errors in every family answered silently", static_cast<double>(silent2), 0.0);
    if (silent2)
        fail(cp.name, "G6.10b " + std::to_string(silent2) + " injected kernel errors gave a result");
    // node() decides X1 to X7, X10 and X11; X8 is decided by computeRotation (G6.10c) and X9 by
    // the labels (G6.10d). Every family node() decides is injected.
    long missing = 0;
    for (int f = 0; f < static_cast<int>(detail::XFamily::Count); ++f) {
        const bool nodeFamily = f != static_cast<int>(detail::XFamily::X8) && f != static_cast<int>(detail::XFamily::X9);
        if (nodeFamily && perFamily[f] == 0)
            ++missing;
    }
    GUARANTEE("G6.10b families of node() (X1 to X7, X10, X11) with no decision injected", static_cast<double>(missing), 0.0);
    if (missing)
        fail(cp.name, "G6.10b " + std::to_string(missing) + " families of node() make no decision on the copy");
    std::printf("G6.10b: %ld injected kernel errors in the families node() decides, X1 to X7, X10 and X11 (decisions of the clean run:",
                tried2);
    for (int f = 0; f < static_cast<int>(detail::XFamily::Count); ++f)
        std::printf(" X%d %lld", f + 1, perFamily[f]);
    std::printf("; X8 is the rotation's, G6.10c; X9 has no caller in node(), G6.10d), every one a failed status\n");

    // G6.10c: xSort (arr/exact.h) under comparators that are no order at all (random answers, a
    // constant true, a cycle), sizes 0 to 300: every result a permutation of its range (an
    // index outside it would crash or show here). And the rotation (X8 about each vertex) of the
    // copy with a failure injected into each of its X8 decisions: the error counted, no crash.
    long badSort = 0;
    std::uint64_t rs = 0x9e3779b97f4a7c15ULL;
    auto rnd = [&rs]() {
        rs ^= rs << 13;
        rs ^= rs >> 7;
        rs ^= rs << 17;
        return rs;
    };
    for (int n = 0; n <= 300; ++n)
        for (int kind = 0; kind < 3; ++kind) {
            std::vector<int> v(static_cast<std::size_t>(n));
            for (int i = 0; i < n; ++i)
                v[static_cast<std::size_t>(i)] = i;
            if (kind == 0)
                detail::xSort(v.begin(), v.end(), [&rnd](int, int) { return (rnd() & 1) != 0; });
            else if (kind == 1)
                detail::xSort(v.begin(), v.end(), [](int, int) { return true; });
            else
                detail::xSort(v.begin(), v.end(), [n](int a, int b) { return (b - a + n) % n < (n + 1) / 2 && a != b; });
            std::vector<int> w = v;
            std::sort(w.begin(), w.end());
            for (int i = 0; i < n; ++i)
                if (w[static_cast<std::size_t>(i)] != i) {
                    ++badSort;
                    break;
                }
        }
    long badRotation = 0, rotations = 0;
    {
        const std::vector<NodingPath> in = corpus::inputsOf(cp);
        NodingOptions opt;
        opt.eps = cp.eps;
        static Workspace ws;
        if (CHECK_MSG(detail::node(in.data(), in.size(), opt, ws) == Status::Ok, "G6.10c: the copy not Ok")) {
            const detail::XFamilyStats& s8 = detail::xKernelStats()[static_cast<int>(detail::XFamily::X8)];
            const long long c0 = s8.stage0 + s8.stage1 + s8.exact;
            detail::computeRotation(ws);
            const long long n8 = s8.stage0 + s8.stage1 + s8.exact - c0;
            CHECK_MSG(n8 > 0, "G6.10c: the rotation makes no decision of X8");
            for (long long k = 0; k < n8; ++k) {
                const long long e0 = detail::xKernelErrors();
                detail::xKernelFailForTest(detail::XFamily::X8, k);
                detail::computeRotation(ws);
                detail::xKernelFailForTest(detail::XFamily::X8, -1);
                ++rotations;
                if (detail::xKernelErrors() != e0 + 1)
                    ++badRotation;
            }
        }
    }
    // G6.10d: X9 (xBelow, the ray sums of the labels) on the spokes of the copy's live edges, at a
    // point eps above each spoke's vertex (its x is in the spoke's closed x range): a failure
    // injected into each of its decisions is counted once, answers 0, and changes no other answer.
    long badBelow = 0, belows = 0;
    {
        const std::vector<NodingPath> in = corpus::inputsOf(cp);
        NodingOptions opt;
        opt.eps = cp.eps;
        static Workspace ws;
        if (CHECK_MSG(detail::node(in.data(), in.size(), opt, ws) == Status::Ok, "G6.10d: the copy not Ok")) {
            std::vector<detail::XPrim> spokes;
            std::vector<Point> ys;
            for (std::size_t e = 0; e < ws.arr.edge.size(); ++e) {
                if (ws.arr.edge[e].flags & detail::EdgeRemoved)
                    continue;
                detail::XPrim prim[3];
                const int n = detail::edgePrims(ws, static_cast<std::int32_t>(e), prim);
                for (const int i : {0, n - 1}) {
                    spokes.push_back(prim[i]);
                    ys.push_back(Point{prim[i].v.x, prim[i].v.y + ws.stats.eps});
                }
            }
            std::vector<int> clean(spokes.size());
            const detail::XFamilyStats& s9 = detail::xKernelStats()[static_cast<int>(detail::XFamily::X9)];
            const long long c0 = s9.stage0 + s9.stage1 + s9.exact, e0 = detail::xKernelErrors();
            for (std::size_t i = 0; i < spokes.size(); ++i)
                clean[i] = detail::xBelow(spokes[i], ys[i]);
            const long long n9 = s9.stage0 + s9.stage1 + s9.exact - c0;
            CHECK_MSG(n9 > 0 && detail::xKernelErrors() == e0, "G6.10d: X9 makes no decision, or the clean sweep has errors");
            for (long long k = 0; k < n9; ++k) {
                const long long e1 = detail::xKernelErrors();
                detail::xKernelFailForTest(detail::XFamily::X9, k);
                long failedZero = 0, failed = 0, differ = 0;
                for (std::size_t i = 0; i < spokes.size(); ++i) {
                    const long long before = detail::xKernelErrors();
                    const int r = detail::xBelow(spokes[i], ys[i]);
                    if (detail::xKernelErrors() != before) {
                        ++failed;
                        failedZero += r == 0 ? 1 : 0;
                    } else if (r != clean[i]) {
                        ++differ;
                    }
                }
                detail::xKernelFailForTest(detail::XFamily::X9, -1);
                ++belows;
                if (detail::xKernelErrors() != e1 + 1 || failed != 1 || failedZero != 1 || differ != 0)
                    ++badBelow;
            }
        }
    }
    GUARANTEE("G6.10d X9 errors injected and not counted once, not answered 0, or changing another answer", static_cast<double>(badBelow),
              0.0);
    if (badBelow)
        fail(cp.name, "G6.10d " + std::to_string(badBelow) + " injected X9 errors not counted once, not answered 0, or changing another answer");
    std::printf("G6.10d: %ld injected X9 errors on the spokes of the copy, each counted once and answered 0\n", belows);
    GUARANTEE("G6.10c xSort results not a permutation, rotations with an uncounted X8 error", static_cast<double>(badSort + badRotation),
              0.0);
    if (badSort + badRotation)
        fail(cp.name, "G6.10c " + std::to_string(badSort) + " sorts not a permutation, " + std::to_string(badRotation) +
                          " injected X8 errors not counted");
    std::printf("G6.10c: 903 sorts by comparators that are no order, each a permutation; %ld rotations with an X8 error injected, each "
                "counted\n",
                rotations);
}

// ---- G6.11b: a move defect fails the run. The two defect paths of
// moves.cpp (an owner's walk that is not a chain in M1; a chain of M2 outside its own region)
// taken once by setNodingMoveDefectForTest on a copy that moves in both phases: node() answers
// Status::InvalidInput with an empty arrangement and NodingStats::moveDefects 1 (it answered Ok
// before, the defect counted and the result handed over).
//
// G6.13b: the label check of G6.13 sees a wrong label where a move could make one. A pocket
// (-6, -3)-(6, 3) and a square of side 16 eps inside it, eps 2^-24; after node() the dw of the
// square's edges is negated (a balanced change, as a wrong move is): the labels inside the square
// farther than 4 eps from it, an 8 by 8 eps patch, are wrong. The band samples find them; the
// uniform samples (the only ones of G6.13 before) are printed for comparison (about 3e-15 of them
// fall in the patch).
void regressions()
{
    long silent = 0;
    {
        Case cp;
        cp.name = "a move defect";
        cp.eps = 0x1p-24;
        cp.ch0.push_back(corpus::withTags(test::genRoundedRect(corpus::pt(0, 0), 6, 3, 1.5), 0));
        cp.ch1.push_back(corpus::withTags(corpus::shiftedBy(test::genRoundedRect(corpus::pt(0, 0), 6, 3, 1.5), 0.7e-7, 0.3e-7), 1));
        static Workspace ws;
        const Status clean = runCase(cp, ws, true, false);
        CHECK_MSG(clean == Status::Ok && ws.stats.moveDefects == 0 && ws.stats.m1Moved > 0 && ws.stats.m2Edges > 0,
                  "G6.11b: the copy without a defect not Ok, or no move in M1 or no edge in M2");
        for (const int which : {1, 2}) {
            detail::setNodingMoveDefectForTest(which);
            const Status s = runCase(cp, ws, true, false);
            detail::setNodingMoveDefectForTest(0);
            if (s != Status::InvalidInput || ws.stats.moveDefects != 1 || !ws.arr.edge.empty()) {
                ++silent;
                std::printf("G6.11b: defect path %d answered status %d with %d move defects and %zu edges\n", which, static_cast<int>(s),
                            ws.stats.moveDefects, ws.arr.edge.size());
            }
        }
    }
    GUARANTEE("G6.11b move defects answered with a result", static_cast<double>(silent), 0.0);
    if (silent)
        fail("a move defect", "G6.11b " + std::to_string(silent) + " move defects answered with a result");

    Case c;
    c.name = "a wrong label in the band";
    c.eps = 0x1p-24;
    c.ch0.push_back(corpus::withTags(test::genRect(-6, -3, 6, 3), 0));
    const double side = 16.0 * c.eps;
    c.ch0.push_back(corpus::withTags(test::genRect(1.0, 1.0, 1.0 + side, 1.0 + side), 1));
    static Workspace ws;
    long bandWrong = 0, uniformWrong = 0, mutated = 0;
    if (CHECK_MSG(runCase(c, ws, true, false) == Status::Ok, "G6.13b: the case not Ok")) {
        for (Edge& E : ws.arr.edge) {
            if (E.flags & detail::EdgeRemoved)
                continue;
            bool square = E.owner >= 0;
            for (std::int32_t r = E.owner; r >= 0; r = ws.arr.owner[uz(r)].next)
                square = square && ws.xseg[uz(ws.xownerSeg[uz(r)])].path == 1;
            if (square) {
                E.dw[0] = static_cast<std::int16_t>(-E.dw[0]);
                ++mutated;
            }
        }
        noracle::ODrawings d;
        noracle::buildDrawings(ws, d, 4000000);
        if (CHECK_MSG(d.built && mutated >= 4, "G6.13b: the oracle cannot read the drawings, or the square has fewer than 4 edges")) {
            const noracle::LabelResult u = noracle::labels(ws, d, 400, 1, 4, 1);
            const noracle::LabelResult b = noracle::labels(ws, d, 400, 1, 4, 1, true);
            uniformWrong = u.wrong;
            bandWrong = b.wrong;
            std::printf("G6.13b: the square's %ld edges negated; wrong labels found by 400 band samples %ld (%ld used), by 400 uniform "
                        "samples %ld (%ld used)\n",
                        mutated, b.wrong, b.used, u.wrong, u.used);
        }
    }
    GUARANTEE("G6.13b band samples missing the wrong labels of the mutated square (0: found)", bandWrong > 0 ? 0.0 : 1.0, 0.0);
    if (bandWrong == 0)
        fail(c.name, "G6.13b the band samples found no wrong label in the mutated square (uniform: " + std::to_string(uniformWrong) + ")");
}

// ---- The faces left (reported): with and without the moves.

void reportFaces(const std::string& family, const std::vector<Case>& cases)
{
    static Workspace off, on;
    long thinOff = 0, thinOn = 0, facesOff = 0, facesOn = 0, runs = 0;
    for (const Case& c : cases) {
        const Status s0 = runCase(c, off, false), s1 = runCase(c, on, true);
        GUARANTEE("G6.9 status not Ok", s0 == Status::Ok && s1 == Status::Ok ? 0.0 : 1.0, 0.0);
        if (s0 != Status::Ok || s1 != Status::Ok) {
            fail(c.name, "node() not Ok");
            continue;
        }
        checkMoves(on, off, c.name);
        const std::vector<char> none;
        const FaceCount a = faces(off, none, nullptr), b = faces(on, none, nullptr);
        thinOff += a.thin;
        thinOn += b.thin;
        facesOff += a.faces;
        facesOn += b.faces;
        ++runs;
    }
    std::printf("faces left, %s: %ld runs; without the moves %ld faces, %ld thin; with them %ld faces, %ld thin\n", family.c_str(), runs,
                facesOff, thinOff, facesOn, thinOn);
}

void reports(long perSeed, bool full)
{
    const auto t0 = std::chrono::steady_clock::now();
    std::vector<Case> named;
    for (int r = 0; r < (full ? 8 : 2); ++r)
        named.push_back(corpus::transformedCase(corpus::randomCase(31337, 29278), r, 0));
    reportFaces("F8 seed 31337 #29278", named);
    const std::uint64_t seeds[] = {5, 2027, 31337, 77, 123};
    for (int fam = 0; fam < 10; ++fam) {
        std::vector<Case> cs;
        for (const std::uint64_t s : seeds)
            for (long i = 0; i < perSeed; ++i) {
                const long index = 10 * i + fam;
                cs.push_back(corpus::transformedCase(corpus::randomCase(s, index), static_cast<int>(i % 8), 0));
            }
        reportFaces("random F" + std::to_string(fam), cs);
    }
    std::printf("reports: %.1f s\n", since(t0));
}

} // namespace

int main(int argc, char** argv)
{
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    const camclip::test::Args args = camclip::test::parseArgs(argc, argv, 5, 4);
    const std::string mode = argc > 3 ? argv[3] : "short";
    const bool full = mode == "long";
    if (mode != "short" && mode != "long") {
        std::printf("usage: %s [seed] [count] [short | long]\n", argv[0]);
        return 2;
    }
    // [part/parts]: the long gate split over processes (the copies by their index modulo parts;
    // the other sections in parts 0, 1 and 2). The parts together run the whole gate.
    if (argc > 4 && std::sscanf(argv[4], "%d/%d", &g_part, &g_parts) != 2) {
        std::printf("usage: %s [seed] [count] [short | long] [part/parts]\n", argv[0]);
        return 2;
    }
    if (g_parts < 1 || g_part < 0 || g_part >= g_parts) {
        std::printf("bad part %d/%d\n", g_part, g_parts);
        return 2;
    }
    const auto t0 = std::chrono::steady_clock::now();
    if (g_part == 0) {
        kernelErrors(full);
        regressions();
        emptyWalkCopy();
        emptyWalks(full);
    }
    if (g_part == (g_parts > 1 ? 1 : 0)) {
        regressions40();
        offsets(full);
    }
    chains(full);
    copies(full);
    acuteOffsets(full);
    thinFeatures(full);
    if (g_part == (g_parts > 2 ? 2 : 0))
        reports(args.count, full);
    if (g_part == (g_parts > 3 ? 3 : 0)) {
        selfCrossings(full);
        crossedShapes(full);
    }
    copyChains(full);
    std::printf("part %d of %d; scaled runs compared with scale 1 bit for bit %ld (differences %ld); moved runs %ld (their copy segments "
                "outside Q1 to Q3, not gated: %ld); drawing oracle on %ld runs, %lld uniform label samples, %lld used (farther than 4 "
                "eps), %lld band samples (4 to 6 eps from the input), %lld used; oracle %.1f s\n",
                g_part, g_parts, g_tot.compared, g_scaleDiffs, g_tot.moved,
                g_copies.movedOutside + g_offsets.movedOutside + g_acute.movedOutside + g_thinShapes.movedOutside + g_shortThin.movedOutside, g_tot.oracleRuns,
                g_tot.labelSamples, g_tot.labelUsed, g_tot.bandSamples, g_tot.bandUsed, g_tot.oracleSeconds);
    std::printf("runs %ld with the moves checked (%lld edges): M1 moved %lld (%lld onto the empty walk), no walk %lld; M2 moved %lld "
                "(chains of two edges or more: %lld searched, %lld moved, %lld checked); "
                "searches checked %lld (M1) and %lld edges (M2); copy and offset segments under Theorem 11 %ld, outside Q1, Q2 %ld, "
                "Q3 %ld; runs with every copy segment under it %ld; edges of a copy segment without its Pi %ld on %ld faces; exclusive "
                "edges with struts kept with o and a strut of lower rank (item 24) %ld, with a segment of higher rank moved in M1 %ld, "
                "otherwise %ld; node() %.1f s, all %.1f s\n",
                g_tot.runs, g_tot.edges, g_tot.m1Moved, g_tot.m1Removed, g_tot.m1NoWalk, g_tot.m2Moved, g_tot.m2Chains, g_tot.m2ChainMoved,
                g_tot.m2ChainChecked, g_tot.m1Checked, g_tot.m2Checked,
                g_tot.gatedSegments, g_tot.outsideSegments, g_tot.q3Fails, g_tot.fullRuns, g_tot.cornerEdges, g_tot.cornerFaces,
                g_tot.keptOnStrut, g_tot.keptByM1, g_tot.keptOther, g_tot.nodeSeconds, since(t0));
    for (const Gate* g : {&g_copies, &g_offsets, &g_acute, &g_thinShapes, &g_shortThin, &g_crossing, &g_chains, &g_regress, &g_regress40,
                          &g_copyOfCopy, &g_farCopy})
        printGate(*g);
    return camclip::test::finish();
}
