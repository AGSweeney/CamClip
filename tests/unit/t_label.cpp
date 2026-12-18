// CamClip v1. SPDX-License-Identifier: MIT
//
// Gates G5 and G7: the rotation system, the faces, the labels and the extraction, on the corpus of
// the noding gates (the catalogue and the random families F0 to F9) in every orientation.
//
//   L1 C4 (Euler, V - E + cycles = 2 per component) never fires.
//   L2 the fans are strictly sorted by X8 on the true joints (K5: no tie; the rays the rotation
//      compares in place of the joints are proved equal, this checks them), on every tangent case.
//   L3 C2 and C3 never fire.
//   L4 the second labeller (one ray sum per vertex) agrees with the propagation on every vertex,
//      and the labeller of attempt 1 gives every face the label the propagation gives (P8).
//   L5 G5: at random points farther than 4 eps from every input segment (uniform in the box and
//      in the band 4 to 6 eps beside the input), for every channel c and every label k != 0
//      present (the unbounded face has label 0, and a region is bounded),
//      the point is in the region of the faces with label k in channel c exactly when the
//      input's winding number about it in channel c is k (long double ray casting, the oracle
//      of tests/support; the point is at least 2.5 eps from every output loop); and a point whose
//      input winding w is not 0 in channel c finds a selection of label w there, so that a face
//      with a wrong label is seen also where no face carries w.
//   L6 C5 never fires (every extracted loop's depth parity matches its orientation), and every
//      region as stored holds I1 exactly (region_i1_oracle.h: no two output segments meet but at
//      a stored vertex of both, on one curve they share no stretch, no loop passes a stored point
//      twice).
//   L7 G7: every output part (arcs, lines and whole segments) lies within 3/2 eps of its
//      representative curve, the reference segment of its piece, decided exactly in the local
//      frame by the extraction itself (setOutputCheckAllForTest; the reference of a piece owned
//      by struts alone is a strut); no part is made a line at depth 48 while longer than
//      eps / 4 (Lemma O); the largest distance of a part from its reference curve, sampled at 17
//      points a part, is reported against 3/2 eps (the measured worst of G7). In global doubles,
//      exactly: every output segment lies within
//      11/2 eps of the segment its tag names (the tag is the winning owner, which may have been
//      moved onto the edge: within 4 eps of the drawing, Theorem 9, so within 4 + 3/2 of the
//      output by the output rule), and within 3/2 eps of some input segment where its reference is
//      an input segment. Where it is a strut (the extraction lists those segments,
//      setStrutPartsForTest), within 5/2 eps of some input segment: the part is within 3/2 eps of
//      the strut, and every point of a strut within 15/16 eps of an input segment (3/2 is
//      not a bound there, copies #325 and #538 of the long gate are 1.5 to 2 eps away). Reported: within 3/2 eps of the tagged segment, the strut references,
//      the reversed runs and the splits of the output rule.
//   L9 copies of a loop shifted by 0.02 to 3.5 eps, reversed and with rotated
//      starts, every check above; some boundary darts must lie on pieces owned by struts alone
//      (a reference that is no input segment), and makeRegion on the same input in a fresh
//      sequence must give the same bytes as the warm one.
//   L10 makeRegion's driver on the catalogue: every channel of closed loops of every
//      catalogue case run above, with NonZero and EvenOdd, Ok at attempt 0 with no fan tie;
//      the region it returns with P4, G3 against the windings under the rule, and its area against
//      the sum of the areas of the label regions of the same case (labels k != 0, or odd).
//   L8 P19 for makeRegion: checks made to fail on purpose give attempt 1 (Repaired, the same
//      region), attempt 2 (Repaired), and after four failures Status::Fallback and the empty
//      region.
//   L11 the spike tip (random F8 #1038): the tip of a spike cut off; with the tip cut refused
//      (a test hook) C5 fires and no region is returned with a segment left out; with the tip
//      refused and the family cut allowed, every region is P4-clean and its area within 8 eps
//      times the length of the loops of the normal run's.
//
// Arguments: seed, random cases per family, mode (short: the catalogue without its large cases
// and its pencils of 100 lines, in orientations 0 and 1; anything else: every orientation, the
// large cases and the pencils too), and optionally a part k/n: the runs of the large cases
// of the catalogue (every orientation and scale) go to the parts in turn, the rest (the catalogue
// without them, the random families, L9, L8) to part n - 1. The n parts together run the gate.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <string>
#include <vector>

#include "arr/topology.h"
#include "boolean_oracle.h"
#include "camclip/boolean.h"
#include "camclip/measure.h"
#include "check.h"
#include "gen.h"
#include "noding_corpus.h"
#include "oracle.h"
#include "region_i1_oracle.h"

using namespace camclip;
using namespace camclip::detail;
using namespace camclip::test;
using corpus::Case;

namespace {

struct Totals {
    long cases = 0, vertices = 0, edges = 0, cycles = 0, components = 0;
    long samples = 0, used = 0, membership = 0, regions = 0;
    long outSegs = 0, outArcs = 0, outTagged = 0, outUnchecked = 0, splits = 0, outputChecks = 0;
    long outTagUnchecked = 0, outAnyInput = 0, outStrutBeyond = 0;
    long long secondChecked = 0, partChecks = 0, strutRefs = 0, reversedRuns = 0, i1Pairs = 0, i1Repairs = 0, keptSlivers = 0;
    int maxSplitDepth = 0;
    double worstPart = 0.0;
} g;

// G5 per family (the random families F0 to F9, and the L9 copies as family 10).
long g_famUsed[11] = {0};
int g_family = -1;               // the family of the case being run, -1 for the catalogue
int g_sampleTarget = 0;          // samples used per case to reach (0: draw g_samples)
int g_part = 0, g_parts = 1;     // this run is part g_part of g_parts
long g_largeRuns = 0;            // runs of large cases met so far (run or not)

int g_samples = 64;
bool g_verbose = false;

double seconds()
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

// The input segments of a case by tag.path, for G7.
struct InputSegs {
    std::map<int, const Path*> byPath;
    std::vector<const Path*> all;
};

InputSegs inputSegs(const Case& c)
{
    InputSegs s;
    for (const Paths* ps : {&c.ch0, &c.ch1, &c.open0, &c.open1})
        for (const Path& p : *ps) {
            s.all.push_back(&p);
            if (!p.v.empty())
                s.byPath[p.v[0].tag.path] = &p;
        }
    return s;
}

bool segOfPath(const Path& p, std::size_t i, Point& a, Point& b, double& bulge)
{
    const std::size_t n = p.v.size();
    if (i >= n || (!p.closed && i + 1 >= n))
        return false;
    a = p.v[i].p;
    b = p.v[(i + 1) % n].p;
    bulge = p.v[i].bulge;
    return !(a.x == b.x && a.y == b.y);
}

// Whether the output segment (p0, p1, bulge) lies within 3/2 eps of the input segment (a, b,
// sb), exactly; -1 if the input segment is over half a turn (X10 takes at most half a turn).
int insideSeg(Point p0, Point p1, double bulge, Point a, Point b, double sb, double eps, XLen r = XLen{3, -1})
{
    if (std::fabs(sb) > 1.0)
        return -1;
    return xInside(XPrim::arcOf(XCurve::segment(p0, p1, bulge)), XCurve::segment(a, b, sb), r, eps) ? 1 : 0;
}

// Whether p0 to p1 is one of the output segments drawn on a strut (setStrutPartsForTest).
bool onStrut(const std::vector<std::pair<Point, Point>>& strutParts, Point p0, Point p1)
{
    for (const auto& s : strutParts)
        if (s.first.x == p0.x && s.first.y == p0.y && s.second.x == p1.x && s.second.y == p1.y)
            return true;
    return false;
}

// Whether the output segment is within r of some input segment (exactly), 1; 0 if not; -1 if
// not and some input segment could not be checked (over half a turn).
int nearSomeInput(const InputSegs& in, Point p0, Point p1, double bu, double eps, XLen r)
{
    bool unchecked = false;
    Point a, b;
    double sb = 0.0;
    for (std::size_t k = 0; k < in.all.size(); ++k) {
        const Path& Q = *in.all[k];
        const std::size_t m = Q.closed ? Q.v.size() : (Q.v.empty() ? 0 : Q.v.size() - 1);
        for (std::size_t j = 0; j < m; ++j)
            if (segOfPath(Q, j, a, b, sb)) {
                const int x = insideSeg(p0, p1, bu, a, b, sb, eps, r);
                if (x == 1)
                    return 1;
                if (x < 0)
                    unchecked = true;
            }
    }
    return unchecked ? -1 : 0;
}

void checkOutput(const Region& R, const InputSegs& in, double eps, const std::string& name,
                 const std::vector<std::pair<Point, Point>>& strutParts)
{
    for (const Contour& ct : R.contours()) {
        const Path& P = ct.path;
        const std::size_t n = P.v.size();
        for (std::size_t i = 0; i < n; ++i) {
            const Point p0 = P.v[i].p, p1 = P.v[(i + 1) % n].p;
            const double bu = P.v[i].bulge;
            ++g.outSegs;
            if (bu != 0.0)
                ++g.outArcs;
            const Tag& tag = P.v[i].tag;
            bool tagged = false, any = false, unchecked = false;
            auto it = in.byPath.find(tag.path);
            Point a, b;
            double sb = 0.0;
            const bool hasTag =
                it != in.byPath.end() && tag.seg >= 0 && segOfPath(*it->second, static_cast<std::size_t>(tag.seg), a, b, sb);
            CHECK_MSG(hasTag, name + ": an output segment whose tag names no input segment");
            if (hasTag) {
                const int r = insideSeg(p0, p1, bu, a, b, sb, eps);
                tagged = r == 1;
                unchecked = r < 0;
                // Within 11/2 eps of the tagged segment (Theorem 9).
                const int r2 = insideSeg(p0, p1, bu, a, b, sb, eps, XLen{11, -1});
                if (r2 < 0)
                    ++g.outTagUnchecked;
                else {
                    CHECK_MSG(r2 == 1, name + ": an output segment farther than 11/2 eps from its tagged segment");
                    GUARANTEE("L7 output segments farther than 11/2 eps from the segment their tag names", r2 == 1 ? 0.0 : 1.0, 0.0);
                }
            }
            any = tagged;
            for (std::size_t k = 0; !any && k < in.all.size(); ++k) {
                const Path& Q = *in.all[k];
                const std::size_t m = Q.closed ? Q.v.size() : (Q.v.empty() ? 0 : Q.v.size() - 1);
                for (std::size_t j = 0; !any && j < m; ++j)
                    if (segOfPath(Q, j, a, b, sb)) {
                        const int r = insideSeg(p0, p1, bu, a, b, sb, eps);
                        if (r == 1)
                            any = true;
                        else if (r < 0)
                            unchecked = true;
                    }
            }
            if (tagged)
                ++g.outTagged;
            if (any)
                ++g.outAnyInput;
            if (!any && unchecked) {
                ++g.outUnchecked;
                continue;
            }
            if (!any && onStrut(strutParts, p0, p1)) {
                // Drawn on a strut: within 3/2 eps of the strut, the strut within 15/16 eps
                // of an input segment.
                ++g.outStrutBeyond;
                const int r = nearSomeInput(in, p0, p1, bu, eps, XLen{5, -1});
                if (r < 0) {
                    ++g.outUnchecked;
                    continue;
                }
                CHECK_MSG(r == 1, name + ": an output segment drawn on a strut farther than 5/2 eps from every input segment");
                GUARANTEE("L7 output segments drawn on a strut not within 5/2 eps of an input segment", r == 1 ? 0.0 : 1.0, 0.0);
                continue;
            }
            CHECK_MSG(any, name + ": an output segment farther than 3/2 eps from every input segment");
            GUARANTEE("L7 G7 output segments not within 3/2 eps of an input segment (reference an input segment)", any ? 0.0 : 1.0,
                      0.0);
        }
    }
}

bool select1(const std::int32_t* w, const void* ctx)
{
    const int* k = static_cast<const int*>(ctx);
    return w[k[0]] == k[1];
}

int windingOf(const Paths& closed, Point q)
{
    return closed.empty() ? 0 : refWinding(closed, q);
}

void runCaseBody(const Case& c, std::uint64_t seed, bool samples);

// L10: makeRegion's driver on the catalogue (the catalogue finishes at attempt 0): each channel of closed loops, with NonZero and EvenOdd, Ok at attempt 0 with no fan
// tie. L6 checks C5 through extractRegion per label selection; this runs the driver itself, and
// checks the region it returns: P4 (boolean_oracle.h: loops closed, I1 exactly, bulges, chords,
// orientation, tree, order, G12), G3 against the ray-cast winding of the channel under the rule
// (points beyond 4 eps classified right, the boundary within 4 eps of the input), and its area
// against the regions of the labels of the same case (L5 checks those against the windings): the
// sum of the areas of the labels k != 0 (NonZero) or odd (EvenOdd) of the channel, within 8 eps
// times the length of the channel's loops.
long g_driverCases = 0, g_driverBad = 0;
boolcheck::P4Counts g_driverP4;
boolcheck::G3Stats g_driverG3;
double g_driverArea = 0.0;
// The areas of the label regions of the last case runCaseBody ran: channel, label, area.
struct LabelArea {
    int ch, k;
    double area;
};
std::vector<LabelArea> g_labelAreas;
std::string g_labelAreasOf;

void driverCase(const Case& c)
{
    const bool haveLabels = g_labelAreasOf == c.name;
    for (const Paths* ch : {&c.ch0, &c.ch1}) {
        bool closed = !ch->empty();
        for (const Path& p : *ch)
            closed = closed && p.closed;
        if (!closed)
            continue;
        for (const FillRule rule : {FillRule::NonZero, FillRule::EvenOdd}) {
            Options o;
            o.eps = c.eps;
            Report rep;
            const Region M = makeRegion(*ch, rule, o, &rep);
            ++g_driverCases;
            const long failsBefore = state().failures;
            const bool ok = rep.status == Status::Ok && rep.attempt == 0 && rep.fanTies == 0;
            CHECK_MSG(ok, "L10 " + c.name + ": makeRegion rule " + std::to_string(static_cast<int>(rule)) + " status " +
                              std::to_string(static_cast<int>(rep.status)) + " attempt " + std::to_string(rep.attempt));
            const std::string nm = "L10 " + c.name + " channel " + std::to_string(ch == &c.ch0 ? 0 : 1) + " rule " +
                                   std::to_string(static_cast<int>(rule));
            const long p4Before = g_driverP4.faults();
            boolcheck::checkStructure(M, rep.eps, g_driverP4);
            CHECK_MSG(g_driverP4.faults() == p4Before, nm + ": P4");
            const Paths none;
            std::string fault;
            Rng rng = Rng(0x10d71e5ULL).fork(static_cast<std::uint64_t>(g_driverCases));
            boolcheck::g3(*ch, none, M, rep.eps, rng, 64,
                          [&](Point q) {
                              const int w = refWinding(*ch, q);
                              return rule == FillRule::EvenOdd ? (w % 2 != 0) : w != 0;
                          },
                          g_driverG3, &fault);
            CHECK_MSG(fault.empty(), nm + ": " + fault);
            if (haveLabels) {
                const int chIndex = ch == &c.ch0 ? 0 : 1;
                double want = 0.0;
                for (const LabelArea& la : g_labelAreas)
                    if (la.ch == chIndex && (rule == FillRule::EvenOdd ? la.k % 2 != 0 : la.k != 0))
                        want += la.area;
                double len = 0.0;
                for (const Path& p : *ch)
                    len += length(p);
                const double ratio = std::fabs(M.area() - want) / (8.0 * rep.eps * len);
                g_driverArea = std::max(g_driverArea, ratio);
                CHECK_MSG(ratio <= 1.0, nm + ": area " + std::to_string(M.area()) + " against the labels' " + std::to_string(want));
            }
            if (state().failures != failsBefore || !ok)
                ++g_driverBad;
        }
    }
}

void runCase(const Case& c, std::uint64_t seed, bool samples)
{
    const double t0 = seconds();
    runCaseBody(c, seed, samples);
    const double dt = seconds() - t0;
    if (g_verbose || dt > 5.0) {
        std::printf("  %s: %.2f s\n", c.name.c_str(), dt);
        std::fflush(stdout);
    }
}

void runCaseBody(const Case& c, std::uint64_t seed, bool samples)
{
    const std::vector<NodingPath> in = corpus::inputsOf(c);
    Workspace& ws = threadWorkspace();
    NodingOptions opt;
    opt.eps = c.eps;
    const Status st = node(in.data(), in.size(), opt, ws);
    CHECK_MSG(st == Status::Ok, c.name + ": noding status");
    if (st != Status::Ok)
        return;
    ++g.cases;
    Topology& t = threadTopology();
    const bool c4 = buildFaces(ws, t);
    CHECK_MSG(c4, c.name + ": C4");
    GUARANTEE("L1 C4 (Euler per component) firings", static_cast<double>(t.stats.c4), 0.0);
    g.vertices += static_cast<long>(ws.arr.vertex.size());
    g.cycles += t.stats.cycles;
    g.components += t.stats.components;
    for (const Edge& E : ws.arr.edge)
        if (!(E.flags & EdgeRemoved))
            ++g.edges;

    // L2: the fans by the true joints.
    long fanBad = 0;
    const Arrangement& arr = ws.arr;
    for (std::size_t v = 0; v < arr.vertex.size(); ++v) {
        const std::int32_t f0 = arr.fanStart[v], f1 = arr.fanStart[v + 1];
        for (std::int32_t i = f0; i + 1 < f1; ++i) {
            const std::int32_t a = arr.fan[static_cast<std::size_t>(i)], b = arr.fan[static_cast<std::size_t>(i) + 1];
            if (xAngleCompare(arr.vertex[v].p, edgeJoint(ws, a / 2, a % 2), edgeJoint(ws, b / 2, b % 2)) >= 0)
                ++fanBad;
        }
    }
    CHECK_MSG(fanBad == 0, c.name + ": a fan out of order or tied");
    GUARANTEE("L2 fan entries out of order or tied (X8 on the joints)", static_cast<double>(fanBad), 0.0);
    GUARANTEE("L2 K5 ties counted by the rotation", static_cast<double>(ws.stats.fanTies), 0.0);

    // L3, L4.
    const bool okP = labelPropagate(ws, t);
    CHECK_MSG(okP, c.name + ": C2 or C3 fired");
    GUARANTEE("L3 C2 firings", static_cast<double>(t.stats.c2), 0.0);
    GUARANTEE("L3 C3 firings", static_cast<double>(t.stats.c3), 0.0);
    const std::vector<std::int32_t> prop = t.label;
    const long long diffs = checkSecondLabeller(ws, t);
    g.secondChecked += t.stats.secondChecked;
    GUARANTEE("L4 vertices where the second labeller differs (G5, P8)", static_cast<double>(diffs), 0.0);
    {
        Topology& t2 = t;
        const bool okR = labelRaySums(ws, t2);
        CHECK_MSG(okR, c.name + ": the ray-sum labeller's checks fired");
        long faceDiffs = 0;
        for (std::size_t i = 0; i < prop.size(); ++i)
            if (prop[i] != t2.label[i])
                ++faceDiffs;
        GUARANTEE("L4 face labels that differ between the two labellers (P8)", static_cast<double>(faceDiffs), 0.0);
        t.label = prop;
    }

    // L5, L6, L7: a region per channel and label.
    const double eps = ws.stats.eps;
    const InputSegs segs = inputSegs(c);
    struct Sel {
        int ch, k;
        Region R;
    };
    std::vector<Sel> sels;
    g_labelAreas.clear();
    g_labelAreasOf.clear();
    for (int ch = 0; ch < 2; ++ch) {
        std::int32_t lo = 0, hi = 0;
        for (std::size_t i = 0; i < t.cycleDart.size(); ++i) {
            lo = std::min(lo, t.label[2 * i + static_cast<std::size_t>(ch)]);
            hi = std::max(hi, t.label[2 * i + static_cast<std::size_t>(ch)]);
        }
        if (lo == 0 && hi == 0)
            continue;
        for (int k = lo; k <= hi; ++k) {
            if (k == 0)
                continue;               // the unbounded face has label 0: no region
            int ctx[2] = {ch, k};
            Sel s;
            s.ch = ch;
            s.k = k;
            const int c5before = t.stats.c5, capBefore = t.stats.splitCapHits;
            const long long failBefore = t.stats.partFailures, checksBefore = t.stats.partChecks;
            const long long strutBefore = t.stats.strutReferences;
            const int reversedBefore = t.stats.reversedRuns;
            const int repairsBefore = t.stats.i1Repairs, keptSliversBefore = t.stats.keptSlivers;
            std::vector<std::pair<Point, Point>> strutParts;
            setStrutPartsForTest(&strutParts);
            t.stats.maxPartDistance = 0.0;
            const bool ok = extractRegion(ws, t, select1, ctx, Status::Ok, s.R);
            setStrutPartsForTest(nullptr);
            CHECK_MSG(ok, c.name + ": C5 fired");
            GUARANTEE("L6 C5 firings", static_cast<double>(t.stats.c5 - c5before), 0.0);
            const long long fails = t.stats.partFailures - failBefore;
            CHECK_MSG(fails == 0, c.name + ": an output part farther than 3/2 eps from its reference curve");
            GUARANTEE("L7 G7 output parts not within 3/2 eps of their reference curve (exact, all parts)", static_cast<double>(fails),
                      0.0);
            GUARANTEE("L7 parts made a line at depth 48 while longer than eps / 4 (Lemma O)",
                      static_cast<double>(t.stats.splitCapHits - capBefore), 0.0);
            // The measured worst of G7: the largest distance of an output part from its reference
            // curve (17 points a part, in eps; the exact check above is the gate).
            // A measurement (policy): the distances are taken in doubles in the
            // local frame, where the coordinates are at most about 2^33 eps for the corpus
            // (automatic eps, half diagonal under 2^33 eps), so each is within about 8 u 2^33 eps
            // = 2^-17 eps of the true one; the allowance is 2^-14 eps. The gate is the exact count.
            GUARANTEE("L7 G7 largest distance of an output part from its reference curve (sampled, eps; allowance 2^-14)",
                      t.stats.maxPartDistance, 1.5 + 0x1p-14);
            g.worstPart = std::max(g.worstPart, t.stats.maxPartDistance);
            g.partChecks += t.stats.partChecks - checksBefore;
            g.strutRefs += t.stats.strutReferences - strutBefore;
            g.reversedRuns += t.stats.reversedRuns - reversedBefore;
            g.i1Repairs += t.stats.i1Repairs - repairsBefore;
            g.keptSlivers += t.stats.keptSlivers - keptSliversBefore;
            ++g.regions;
            checkOutput(s.R, segs, eps, c.name, strutParts);
            // I1 on the region as stored (after RegionAccess::assemble), exactly.
            i1oracle::Result i1;
            i1oracle::check(s.R, i1);
            g.i1Pairs += i1.pairs;
            CHECK_MSG(i1.bad == 0 && i1.repeated == 0, c.name + ": I1 (two output segments meet other than at a stored vertex of both)");
            GUARANTEE("L6 I1 pairs of output segments meeting other than at a stored vertex of both (exact)", static_cast<double>(i1.bad), 0.0);
            GUARANTEE("L6 I1 loops passing a stored point twice (exact)", static_cast<double>(i1.repeated), 0.0);
            g_labelAreas.push_back(LabelArea{ch, k, s.R.area()});
            sels.push_back(std::move(s));
        }
    }
    g_labelAreasOf = c.name;
    g.splits += t.stats.outputSplits;
    g.outputChecks += t.stats.outputChecks;
    g.maxSplitDepth = std::max(g.maxSplitDepth, t.stats.maxSplitDepth);
    if (!samples)
        return;

    // L5.
    Paths all;
    for (const Paths* ps : {&c.ch0, &c.ch1, &c.open0, &c.open1})
        all.insert(all.end(), ps->begin(), ps->end());
    const Box box = bounds(all);
    Rng rng = Rng(seed).fork(static_cast<std::uint64_t>(g.cases));
    std::vector<Paths> loops(sels.size());
    for (std::size_t i = 0; i < sels.size(); ++i)
        loops[i] = sels[i].R.paths();
    // g_sampleTarget > 0 (the random families of the long gate): draw until that many points are
    // used, so that every family reaches the 10^5 points of G5 (at most 20 draws per point).
    long usedHere = 0;
    const long draws = g_sampleTarget > 0 ? 20L * g_sampleTarget : g_samples;
    for (long s = 0; s < draws && (g_sampleTarget <= 0 || usedHere < g_sampleTarget); ++s) {
        ++g.samples;
        Point q;
        if (s % 2 == 0 || all.empty()) {
            q.x = rng.uniform(box.xmin - 8 * eps, box.xmax + 8 * eps);
            q.y = rng.uniform(box.ymin - 8 * eps, box.ymax + 8 * eps);
        } else {
            // In the band 4 to 6 eps beside a random input segment.
            const Path& P = all[static_cast<std::size_t>(rng.range(0, static_cast<int>(all.size()) - 1))];
            const std::size_t m = P.closed ? P.v.size() : P.v.size() - 1;
            if (m == 0)
                continue;
            const std::size_t i = static_cast<std::size_t>(rng.range(0, static_cast<int>(m) - 1));
            const Point on = refPointOn(P, i, rng.uniform());
            const double d = rng.uniform(4.0, 6.0) * eps, a = rng.uniform(0.0, 6.283185307179586);
            q.x = on.x + d * std::cos(a);
            q.y = on.y + d * std::sin(a);
        }
        if (!(refDistance(all, q) > 4.0 * eps * (1.0 + 1e-9)))
            continue;
        ++g.used;
        ++usedHere;
        if (g_family >= 0)
            ++g_famUsed[g_family];
        const int w[2] = {windingOf(c.ch0, q), windingOf(c.ch1, q)};
        // A point whose input winding w != 0 has no region of label w to be in when no face
        // carries a label as far out as w (the selections cover the labels present): that is a
        // face with a wrong label, which the memberships below would not see.
        for (int ch = 0; ch < 2; ++ch) {
            if (w[ch] == 0)
                continue;
            bool asked = false;
            for (const Sel& sl : sels)
                asked = asked || (sl.ch == ch && sl.k == w[ch]);
            ++g.membership;
            if (!asked) {
                char buf[240];
                std::snprintf(buf, sizeof buf, "%s: at (%.17g, %.17g) channel %d: input winding %d, and no face has that label",
                              c.name.c_str(), q.x, q.y, ch, w[ch]);
                CHECK_MSG(false, buf);
            }
            GUARANTEE("L5 G5 points of input winding w != 0 where no face has label w", asked ? 0.0 : 1.0, 0.0);
        }
        for (std::size_t i = 0; i < sels.size(); ++i) {
            const bool inR = !loops[i].empty() && refWinding(loops[i], q) != 0;
            const bool want = w[sels[i].ch] == sels[i].k;
            ++g.membership;
            if (inR != want) {
                char buf[240];
                std::snprintf(buf, sizeof buf, "%s: at (%.17g, %.17g) channel %d label %d: in %d, input winding %d", c.name.c_str(), q.x,
                              q.y, sels[i].ch, sels[i].k, inR ? 1 : 0, w[sels[i].ch]);
                CHECK_MSG(false, buf);
            }
            GUARANTEE("L5 G5 points whose face label differs from the input winding", inR != want ? 1.0 : 0.0, 0.0);
        }
    }
}

// random F8 #1038 of seed 6 (corpus::randomCase(6, 1038)) as x86 made it, written out bit
// for bit. The generator draws its star loop with libm sin and cos, so on another platform the
// same seed is another drawing and the regression would not be exercised.
// Each path is withTags(path, id): tag.path = id, tag.seg = its index.
Case f8Case1038()
{
    struct Lit {
        int id;
        std::vector<std::array<double, 3>> v;   // x, y, bulge
    };
    static const Lit ch0[] = {
        {0, {{0x1.f13b4893651bfp-2, 0x1.0f8e5963471efp-2, -0x1.d70162c56fc47p-3}, {-0x1.74c4cc3919c09p-4, 0x1.2f5bd3b471d66p-2, 0x1.5521eda717198p-3}, {-0x1.b962b0e0eafebp-1, 0x1.4339641956cedp-5, -0x1.f4a9f4dc2c3e7p-4}, {-0x1.b22f95ab0e3cep-2, -0x1.8b5ee523b82dfp-2, 0x0p+0}, {0x1.332159c5cb91cp-2, -0x1.6b4799f925a73p-4, 0x1.23b3e1f86d70dp-2}}},
        {1, {{0x1.f13b4895651bfp-2, 0x1.0f8e596b471efp-2, -0x1.23b3e1f86d70dp-2}, {0x1.332159c7cb91cp-2, -0x1.6b4799d925a73p-4, -0x0p+0}, {-0x1.b22f95a90e3cep-2, -0x1.8b5ee51bb82dfp-2, 0x1.f4a9f4dc2c3e7p-4}, {-0x1.b962b0dfeafebp-1, 0x1.4339645956cedp-5, -0x1.5521eda717198p-3}, {-0x1.74c4cc3119c09p-4, 0x1.2f5bd3bc71d66p-2, 0x1.d70162c56fc47p-3}}},
        {3, {{0x1.f13b4895651bfp-2, 0x1.0f8e595d471efp-2, -0x1.d70162c56fc47p-3}, {-0x1.74c4cc3119c09p-4, 0x1.2f5bd3ae71d66p-2, 0x1.5521eda717198p-3}, {-0x1.b962b0dfeafebp-1, 0x1.433963e956cedp-5, -0x1.f4a9f4dc2c3e7p-4}, {-0x1.b22f95a90e3cep-2, -0x1.8b5ee529b82dfp-2, 0x0p+0}, {0x1.332159c7cb91cp-2, -0x1.6b479a1125a73p-4, 0x1.23b3e1f86d70dp-2}}},
    };
    static const Lit ch1[] = {
        {2, {{0x1.f13b4897651bfp-2, 0x1.0f8e5969471efp-2, -0x1.d70162c56fc47p-3}, {-0x1.74c4cc2919c09p-4, 0x1.2f5bd3ba71d66p-2, 0x1.5521eda717198p-3}, {-0x1.b962b0deeafebp-1, 0x1.4339644956cedp-5, -0x1.f4a9f4dc2c3e7p-4}, {-0x1.b22f95a70e3cep-2, -0x1.8b5ee51db82dfp-2, 0x0p+0}, {0x1.332159c9cb91cp-2, -0x1.6b4799e125a73p-4, 0x1.23b3e1f86d70dp-2}}},
        {4, {{-0x1.b22f95ad0e3cep-2, -0x1.8b5ee51db82dfp-2, 0x0p+0}, {0x1.332159c3cb91cp-2, -0x1.6b4799e125a73p-4, 0x1.23b3e1f86d70dp-2}, {0x1.f13b4891651bfp-2, 0x1.0f8e5969471efp-2, -0x1.d70162c56fc47p-3}, {-0x1.74c4cc4119c09p-4, 0x1.2f5bd3ba71d66p-2, 0x1.5521eda717198p-3}, {-0x1.b962b0e1eafebp-1, 0x1.4339644956cedp-5, -0x1.f4a9f4dc2c3e7p-4}}},
        {5, {{-0x1.74c4cc3519c09p-4, 0x1.2f5bd3b671d66p-2, 0x1.d70162c56fc47p-3}, {0x1.f13b4894651bfp-2, 0x1.0f8e5965471efp-2, -0x1.23b3e1f86d70dp-2}, {0x1.332159c6cb91cp-2, -0x1.6b4799f125a73p-4, -0x0p+0}, {-0x1.b22f95aa0e3cep-2, -0x1.8b5ee521b82dfp-2, 0x1.f4a9f4dc2c3e7p-4}, {-0x1.b962b0e06afebp-1, 0x1.4339642956cedp-5, -0x1.5521eda717198p-3}}},
    };
    auto pathOf = [](const Lit& l) {
        Path p;
        p.closed = true;
        for (const std::array<double, 3>& q : l.v) {
            camclip::Vertex v;
            v.p.x = q[0];
            v.p.y = q[1];
            v.bulge = q[2];
            p.v.push_back(v);
        }
        return corpus::withTags(p, l.id);
    };
    Case c;
    c.name = "random F8";
    for (const Lit& l : ch0)
        c.ch0.push_back(pathOf(l));
    for (const Lit& l : ch1)
        c.ch1.push_back(pathOf(l));
    return c;
}

// L9: a loop (rounded rectangle, circle, slot or random star with arcs) and 1 to 3 copies of it
// shifted by 0.02 to 3.5 eps in a random direction, maybe reversed, maybe with another start.
// The moves put the owners of the copies on edges of pieces that struts alone own.
Case copiesCase(std::uint64_t seed, long index)
{
    Rng rng = Rng(seed ^ 0x5eedc0b1e5ULL).fork(static_cast<std::uint64_t>(index));
    Case c;
    c.name = "copies #" + std::to_string(index);
    const double eps = tolerance(Box{-10, -10, 10, 10});
    c.eps = eps;
    Path base;
    switch (rng.range(0, 3)) {
    case 0: base = genRoundedRect(Point{0, 0}, 4, 2.5, 1); break;
    case 1: base = genCircle(Point{0, 0}, 3); break;
    case 2: base = genSlot(Point{0, 0}, 6, 1.5); break;
    default: base = randomStarLoop(rng, 12, Point{0, 0}, 1.5, 4, 0.4); break;
    }
    c.ch0.push_back(corpus::withTags(base, 0));
    const int k = rng.range(1, 3);
    for (int i = 0; i < k; ++i) {
        const double d = rng.uniform(0.02, 3.5) * eps, a = rng.uniform(0, 6.283185307179586);
        Path p = corpus::shiftedBy(base, d * std::cos(a), d * std::sin(a));
        if (rng.coin(0.3))
            p = reversedCopy(p);
        if (rng.coin(0.3))
            p = rotatedStart(p, static_cast<std::size_t>(rng.range(0, static_cast<int>(p.v.size()) - 1)));
        c.ch0.push_back(corpus::withTags(p, 1 + i));
    }
    return c;
}

bool sameBytes(const Region& a, const Region& b)
{
    if (a.size() != b.size() || a.status() != b.status())
        return false;
    for (std::size_t i = 0; i < a.size(); ++i) {
        const Path& p = a[i].path;
        const Path& q = b[i].path;
        if (p.v.size() != q.v.size() || a[i].parent != b[i].parent || a[i].depth != b[i].depth)
            return false;
        for (std::size_t j = 0; j < p.v.size(); ++j)
            if (std::memcmp(&p.v[j].p, &q.v[j].p, sizeof(Point)) != 0 || std::memcmp(&p.v[j].bulge, &q.v[j].bulge, sizeof(double)) != 0)
                return false;
    }
    return true;
}

// L8.
void fallbackChecks()
{
    Rng rng(99);
    const Path loop = randomCrossingLoop(rng, 20, Box{0, 0, 10, 10}, 0.3);
    Report r0, r1, r2, r4;
    const Region a = makeRegion(loop, FillRule::NonZero, Options(), &r0);
    CHECK(r0.status == Status::Ok && r0.attempt == 0 && !a.empty());
    setTopologyCheckFailForTest(1);
    const Region b = makeRegion(loop, FillRule::NonZero, Options(), &r1);
    CHECK(r1.status == Status::Repaired && r1.attempt == 1 && b.status() == Status::Repaired);
    // Attempt 1 labels by ray sums: the same faces, the same region.
    bool same = a.size() == b.size();
    for (std::size_t i = 0; same && i < a.size(); ++i) {
        const Path& p = a[i].path;
        const Path& q = b[i].path;
        same = p.v.size() == q.v.size();
        for (std::size_t j = 0; same && j < p.v.size(); ++j)
            same = p.v[j].p.x == q.v[j].p.x && p.v[j].p.y == q.v[j].p.y && p.v[j].bulge == q.v[j].bulge;
    }
    CHECK_MSG(same, "attempt 1 gives another region than attempt 0");
    setTopologyCheckFailForTest(2);
    const Region c = makeRegion(loop, FillRule::NonZero, Options(), &r2);
    CHECK(r2.status == Status::Repaired && r2.attempt == 2 && !c.empty());
    setTopologyCheckFailForTest(4);
    const Region d = makeRegion(loop, FillRule::NonZero, Options(), &r4);
    CHECK(r4.status == Status::Fallback && d.empty() && d.status() == Status::Fallback);
    setTopologyCheckFailForTest(-1);
    const Region e = makeRegion(loop, FillRule::NonZero);
    CHECK(e.status() == Status::Ok && e.size() == a.size());
    GUARANTEE("L8 P19 makeRegion fallback cases wrong", (r1.attempt == 1 && r2.attempt == 2 && r4.status == Status::Fallback) ? 0.0 : 1.0, 0.0);
    // A kernel error in node() (injected) is not InvalidInput: the driver nodes again at 16 eps
    // (attempt 2, Repaired), as for a failed check. Every family that the
    // first noding decides is tried.
    long wrong = 0, tried = 0, inNode = 0;
    for (int f = 0; f < static_cast<int>(XFamily::Count); ++f) {
        XFamilyStats* st = xKernelStats();
        const long long before = st[f].stage0 + st[f].stage1 + st[f].exact;
        (void)makeRegion(loop, FillRule::NonZero);
        st = xKernelStats();
        if (st[f].stage0 + st[f].stage1 + st[f].exact == before)
            continue;                   // the family decides nothing here
        ++tried;
        xKernelFailForTest(static_cast<XFamily>(f), 0);
        Report rk;
        const Region k = makeRegion(loop, FillRule::NonZero, Options(), &rk);
        xKernelFailForTest(static_cast<XFamily>(f), -1);
        // In node(): attempt 2. In the labels or the extraction (X8, X9, X10): that
        // attempt fails like a check, attempt 1.
        const bool ok = rk.status == Status::Repaired && (rk.attempt == 1 || rk.attempt == 2) && k.status() == Status::Repaired && !k.empty();
        if (rk.attempt == 2)
            ++inNode;
        if (!ok) {
            ++wrong;
            CHECK_MSG(false, "L8: a kernel error of X" + std::to_string(f + 1) + " gives status " +
                                 std::to_string(static_cast<int>(rk.status)) + " attempt " + std::to_string(rk.attempt));
        }
    }
    CHECK(tried > 0 && inNode > 0);
    std::printf("L8 kernel errors injected in %ld families, %ld of them answered by noding again (attempt 2)\n", tried, inNode);
    GUARANTEE("L8 kernel errors not answered by a later attempt (Repaired)", static_cast<double>(wrong), 0.0);
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc > 3 ? 3 : argc, argv, 6, 20);
    const bool shortMode = argc > 3 && std::strcmp(argv[3], "short") == 0;
    setSecondLabellerCheckForTest(true);
    setOutputCheckAllForTest(true);
    g_verbose = std::getenv("CAMCLIP_VERBOSE") != nullptr;
    g_samples = shortMode ? 64 : 768;
    if (argc > 4 && std::sscanf(argv[4], "%d/%d", &g_part, &g_parts) != 2)
        g_parts = 1;
    if (g_parts < 1 || g_part < 0 || g_part >= g_parts) {
        g_part = 0;
        g_parts = 1;
    }
    const bool lastPart = g_part == g_parts - 1;
    const std::vector<Case> cat = corpus::catalogue(!shortMode);
    // The large cases: those catalogue(true) adds to catalogue(false).
    std::vector<std::string> smallNames;
    for (const Case& c : corpus::catalogue(false))
        smallNames.push_back(c.name);
    auto large = [&smallNames](const Case& c) {
        return std::find(smallNames.begin(), smallNames.end(), c.name) == smallNames.end();
    };
    // Whether this part runs a run of c (the large cases in turn, the rest in the last part).
    auto mine = [&](const Case& c) {
        if (!large(c))
            return lastPart;
        return g_largeRuns++ % g_parts == g_part;
    };
    if (g_parts > 1)
        std::printf("part %d of %d\n", g_part, g_parts);
    // The short mode leaves out the pencils of 100 lines (seconds of noding each, as in t_noding).
    auto heavy = [](const Case& c) { return c.name.find("pencil 100") != std::string::npos; };
    for (const Case& c0 : cat) {
        if (shortMode && heavy(c0))
            continue;
        for (int o = 0; o < 8; ++o) {
            if (shortMode && o > 1)
                break;
            const Case c = corpus::transformedCase(c0, o, 0);
            if (mine(c0)) {
                runCase(c, args.seed, true);
                driverCase(c);
            }
        }
    }
    // Scales: the catalogue at 2^k in orientation 0 for k in {-250, -200, ..., 250} ("every
    // scale"; the short run and the large cases: -250, -40, 40 and 250) and at 2^-40 and
    // 2^40, wherever the scaled case is in the domain, each also moved far out (by 2^(k + 40) and
    // by 2^249, as the noding gates move them), and the catalogue at scale 1 moved by 2^40 and
    // 2^249. Below about 2^-218 the automatic eps is under 2^-250, the floor of the domain.
    const std::vector<int> few{-250, -40, 0, 40, 250};
    const std::vector<int> every{-250, -200, -150, -100, -50, -40, 0, 40, 50, 100, 150, 200, 250};
    for (const Case& c0 : cat)
        for (int e : (shortMode || large(c0)) ? few : every) {
            if (shortMode && heavy(c0))
                continue;
            const Case c = corpus::transformedCase(c0, 0, e);
            if (e != 0 && corpus::caseInDomain(c) && mine(c0))
                runCase(c, args.seed, !shortMode);
            for (const int t : {std::min(249, e + 40), 249}) {
                if (t == 0)
                    continue;
                const double m = std::ldexp(1.0, t);
                Case moved = c;
                moved.name = c.name + " scale 2^" + std::to_string(e) + " moved by 2^" + std::to_string(t);
                for (Paths* ps : {&moved.ch0, &moved.ch1, &moved.open0, &moved.open1})
                    for (Path& p : *ps)
                        p = corpus::shiftedBy(p, m, -m);
                if (corpus::caseInDomain(moved) && mine(c0))
                    runCase(moved, args.seed, !shortMode);
            }
        }
    // The random families F0 to F9; in the long gate at least 500 points used per case, 10^5
    // per family at 200 cases (G5). A case with no region (every label 0) gives no points, so the
    // target of a case is raised to what the family still needs over its cases left (F2 has 30
    // such cases of 200).
    const int perCase = (100000 + static_cast<int>(args.count) - 1) / static_cast<int>(args.count);
    for (long i = 0; lastPart && i < 10 * args.count; ++i) {
        const Case c = corpus::randomCase(args.seed, i);
        g_family = static_cast<int>(i % 10);
        const long left = args.count - i / 10, need = 100000 - g_famUsed[g_family];
        g_sampleTarget = shortMode ? 0 : std::max(perCase, static_cast<int>((need + left - 1) / left));
        runCase(corpus::transformedCase(c, static_cast<int>(i % 8), 0), args.seed, true);
    }
    // random F8 #1038 of the long gate (seed 6), in its 8 orientations. Its region of label
    // -1 runs out to a vertex along one arc and back along another within 1 eps of it for 10^8
    // eps; the written arcs cross again far from the vertex, where no chord at it reaches, so its
    // tip, a sliver, is cut off (else C5 fires). In the short run (the long gate runs it anyway).
    if (shortMode && lastPart) {
        const Case c = f8Case1038();
        g_family = 8;
        g_sampleTarget = 0;
        int tips = 0;
        for (int o = 0; o < 8; ++o) {
            Case co = corpus::transformedCase(c, o, 0);
            co.name = c.name + " #1038 orientation " + std::to_string(o);
            runCase(co, 6, true);
            tips += threadTopology().stats.i1SpikeTips;
        }
        CHECK_MSG(tips > 0, "spike tip: random F8 #1038 cut no spike tip (the case is not exercised)");
        std::printf("spike tip, random F8 #1038: spike tips cut %d in 8 orientations\n", tips);
        // the tip cut, chosen, refused where the loop is written (a test hook), and the
        // family cut refused too. The two segments of the tip must then be written by
        // themselves: the crossing they make is found again and fires C5, and no label region is
        // returned with a segment left out (its area against the region of the normal run, bit
        // for bit where both succeed). With the tip refused and the family cut allowed,
        // every region returned is P4-clean and its area within 8 eps times the length of the
        // channel's loops of the normal run's.
        {
            Case co = corpus::transformedCase(c, 6, 0);
            const std::vector<NodingPath> in = corpus::inputsOf(co);
            Workspace& ws = threadWorkspace();
            NodingOptions opt;
            opt.eps = co.eps;
            Topology& t = threadTopology();
            const bool built = node(in.data(), in.size(), opt, ws) == Status::Ok && buildFaces(ws, t) && labelPropagate(ws, t);
            CHECK_MSG(built, "tip refused: random F8 #1038 orientation 6 did not node or label");
            long refusedC5 = 0, wrong = 0, rescued = 0, rescuedBad = 0, familyCuts = 0;
            double worstArea = 0.0;
            for (int ch = 0; built && ch < 2; ++ch)
                for (int k = -3; k <= 3; ++k) {
                    if (k == 0)
                        continue;
                    int ctx[2] = {ch, k};
                    Region normal, refused, family;
                    const bool okN = extractRegion(ws, t, select1, ctx, Status::Ok, normal);
                    setSpikeTipRefusedForTest(true);
                    setFamilyCutRefusedForTest(true);
                    const bool okR = extractRegion(ws, t, select1, ctx, Status::Ok, refused);
                    setFamilyCutRefusedForTest(false);
                    const int cutsBefore = t.stats.i1FamilyCuts;
                    const bool okF = extractRegion(ws, t, select1, ctx, Status::Ok, family);
                    familyCuts += t.stats.i1FamilyCuts - cutsBefore;
                    setSpikeTipRefusedForTest(false);
                    if (okN && !okR)
                        ++refusedC5;
                    if (okR && (!okN || !sameBytes(normal, refused)))
                        ++wrong;
                    if (okF && !okR) {
                        ++rescued;
                        boolcheck::P4Counts c4;
                        boolcheck::checkStructure(family, ws.stats.eps, c4);
                        double len = 0.0;
                        for (const Path& p : ch == 0 ? co.ch0 : co.ch1)
                            len += length(p);
                        const double ratio = okN ? std::fabs(family.area() - normal.area()) / (8.0 * ws.stats.eps * len) : 2.0;
                        worstArea = std::max(worstArea, ratio);
                        if (c4.faults() != 0 || ratio > 1.0)
                            ++rescuedBad;
                    }
                }
            std::printf("random F8 #1038 orientation 6, tip refused: %ld label regions fire C5, %ld returned differing; "
                        "with the family cut: %ld returned (%ld cuts), %ld failing P4 or the area (worst %.3g of 8 eps length)\n",
                        refusedC5, wrong, rescued, familyCuts, rescuedBad, worstArea);
            GUARANTEE_AT_LEAST("L11 label regions whose refused tip fires C5 (exercised)", static_cast<double>(refusedC5), 1.0);
            GUARANTEE("L11 label regions returned with the tip refused that differ from the normal run", static_cast<double>(wrong), 0.0);
            GUARANTEE("L11 tip refused, family cut: regions failing P4 or the area against the normal run", static_cast<double>(rescuedBad),
                      0.0);
            GUARANTEE("L11 tip refused, family cut: |area - normal| / (8 eps length)", worstArea, 1.0);
        }
    }
    // L9: the copies, with makeRegion warm and in a fresh sequence compared.
    if (lastPart) {
        g_family = 10;
        // Short: the first 60, and #325 and #538 of the long gate, whose output has segments
        // drawn on a strut 1.5 to 2 eps from every input segment.
        std::vector<long> which;
        for (long i = 0; i < (shortMode ? 60 : 600); ++i)
            which.push_back(i);
        if (shortMode)
            which.insert(which.end(), {325, 538});
        const long long before = g.strutRefs, beyondBefore = g.outStrutBeyond;
        long differ = 0;
        for (const long i : which) {
            const Case c = copiesCase(args.seed, i);
            runCase(corpus::transformedCase(c, static_cast<int>(i % 8), 0), args.seed, true);
            const Case ct = corpus::transformedCase(c, static_cast<int>(i % 8), 0);
            Options o;
            o.eps = ct.eps;
            const Region warm = makeRegion(ct.ch0, FillRule::NonZero, o);
            releaseThreadWorkspacesForTest();
            const Region fresh = makeRegion(ct.ch0, FillRule::NonZero, o);
            if (!sameBytes(warm, fresh))
                ++differ;
        }
        g_family = -1;
        CHECK_MSG(g.strutRefs > before, "L9: no boundary dart on a piece owned by struts alone (the regression is not exercised)");
        GUARANTEE_AT_LEAST("L9 boundary darts on pieces owned by struts alone (exercised)", static_cast<double>(g.strutRefs - before), 1.0);
        GUARANTEE("L9 makeRegion results that differ between a warm and a released workspace", static_cast<double>(differ), 0.0);
        if (args.seed == 6)
            GUARANTEE_AT_LEAST("L9 output segments drawn on a strut beyond 3/2 eps of the input (5/2 checked, exercised)",
                               static_cast<double>(g.outStrutBeyond - beyondBefore), 1.0);
    }
    g_sampleTarget = 0;
    std::printf("L10 makeRegion on the catalogue: %ld calls\n", g_driverCases);
    GUARANTEE("L10 makeRegion on the catalogue not Ok at attempt 0, or failing P4, G3 or the area", static_cast<double>(g_driverBad), 0.0);
    std::printf("L10 P4: %ld regions, %ld faults; G3: %ld points, %ld beyond 4 eps, %ld wrong, boundary within %.3g eps\n", g_driverP4.regions,
                g_driverP4.faults(), g_driverG3.points, g_driverG3.beyond, g_driverG3.wrong, g_driverG3.worstBoundary);
    GUARANTEE("L10 P4 structure faults of makeRegion's regions", static_cast<double>(g_driverP4.faults()), 0.0);
    GUARANTEE("L10 G3 points beyond 4 eps classified wrong", static_cast<double>(g_driverG3.wrong), 0.0);
    GUARANTEE("L10 G3 region boundary distance from the input [eps]", g_driverG3.worstBoundary, 4.0);
    GUARANTEE("L10 |area - sum of the label regions' areas| / (8 eps length)", g_driverArea, 1.0);
    if (lastPart)
        fallbackChecks();
    std::printf("cases %ld, vertices %ld, edges %ld, cycles %ld, components %ld; second labeller on %lld vertices\n", g.cases,
                g.vertices, g.edges, g.cycles, g.components, g.secondChecked);
    std::printf("G5 samples %ld, used %ld (farther than 4 eps), region memberships %ld in %ld regions\n", g.samples, g.used,
                g.membership, g.regions);
    std::printf("G5 points used per family:");
    long fewest = -1;
    for (int f = 0; f < 11; ++f) {
        std::printf(" %s%d %ld", f < 10 ? "F" : "copies", f < 10 ? f : 0, g_famUsed[f]);
        if (f < 10)
            fewest = fewest < 0 ? g_famUsed[f] : std::min(fewest, g_famUsed[f]);
    }
    std::printf("\n");
    if (!shortMode && args.count >= 200 && lastPart)
        GUARANTEE_AT_LEAST("L5 G5 points used in the random family with fewest", static_cast<double>(fewest), 100000.0);
    std::printf("G7 output segments %ld (%ld arcs); output parts checked against their reference %lld; within 3/2 eps of the tagged "
                "segment %ld, of some input segment %ld, not checkable (input over half a turn) %ld and %ld (11/2 eps); exact arc "
                "checks %ld, splits of the output rule %ld (deepest %d); boundary darts with a strut reference %lld, output segments drawn on a "
                "strut farther than 3/2 eps from every input segment %ld; reversed runs %lld\n",
                g.outSegs, g.outArcs, g.partChecks, g.outTagged, g.outAnyInput, g.outUnchecked, g.outTagUnchecked, g.outputChecks,
                g.splits, g.maxSplitDepth, g.strutRefs, g.outStrutBeyond, g.reversedRuns);
    std::printf("G7 largest sampled distance of an output part from its reference curve %.6g eps (bound 1.5, %.4f of it); I1 pairs "
                "of output segments decided exactly %lld; output segments cut with a chord at a common stored end (I1 repair) "
                "%lld; loops with |area| <= eps * length kept because a kept loop lies inside them %lld\n",
                g.worstPart, g.worstPart / 1.5, g.i1Pairs, g.i1Repairs, g.keptSlivers);
    return finish();
}
