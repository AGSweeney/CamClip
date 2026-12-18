// CamClip v1. SPDX-License-Identifier: MIT
//
// Properties of the open offsets on random input (P12, P18, 11.1
// policy, G4 G5 G6). Case k draws from its own generator
// (Rng::fork(k)), so that a part of the run repeats exactly. The families, in turn:
//
//   k % 4 == 0  one random open path that crosses itself freely (2 to 60 segments, lines and arcs
//               of up to 0.8 bulge) in a box of side 2 s, s from 1 to 500 (1 mm to 1 m);
//   k % 4 == 1  a band: a random crossing loop or a star loop with arcs, the same sizes;
//   k % 4 == 2  a lathe profile (genLatheProfile, 3 to 12 features), offsetSide on both sides at a
//               tool radius from 0.1 to 4 mm, and its band;
//   k % 4 == 3  2 to 5 open paths and points together; one case in 8 of this family instead a
//               jittered outline (genDigitisedOutline, 300 to 2,000 vertices, radius about 100)
//               opened at one vertex, at 0.2 to 5 (the regime of the run reduction).
//
// The half width is log-uniform from 1e-3 to the size of the box; one case in 4 runs without
// safeSide.
//
//   P9   every result segment at its ends, its middle and 8 more points: the brute-force distance
//        from the paths in [w, w + 6 eps] (safeSide) or w +/- 3 eps.
//   P12  xor area with the exact band (openoffset_oracle.h, openReference at w + bias) under
//        8 eps times the perimeters of the two (inputs up to 200 segments).
//   P18  OffsetCheck::Samples gives the same loops as Exact, bit for bit (one case in 4).
//   S1 to S6 the checks of offsetSide against the definition (openoffset_oracle.h), with P4 of
//        the pieces.
//   G2, G7 every arc of every result: ends equidistant from the arcOf centre; on its exact offset
//        circle (Offset) or the circle of radius d about its vertex (Join, Cap) to 1.5 eps.
//   P4   structure of every result.
//   Policy: every offsetOpen Ok, attempt 0, no fan tie, no doubtful face, no rejected
//   edge; every offsetSide Ok; no Fallback.
//
// Arguments: seed, cases, and optionally "long k/n": cases k * count / n .. (k + 1) * count / n.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "../unit/boolean_oracle.h"
#include "../unit/offset_oracle.h"
#include "../unit/openoffset_oracle.h"
#include "camclip/measure.h"
#include "camclip/openoffset.h"
#include "check.h"
#include "gen.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;
using offsetcheck::mkpt;

namespace {

boolcheck::P4Counts g4;
long g_open = 0, g_side = 0, g_policy = 0, g_fallback = 0, g_p12 = 0, g_p18 = 0, g_jitter = 0, g_dropped = 0;

OffsetOptions exactOpt(bool safe)
{
    OffsetOptions o;
    o.check = OffsetCheck::Exact;
    o.safeSide = safe;
    return o;
}

bool clean(const Report& r)
{
    return r.status == Status::Ok && r.attempt == 0 && r.fanTies == 0 && r.doubtfulFaces == 0 &&
           r.rejectedEdges == 0;
}

std::string statusText(const Report& r)
{
    return "status " + std::to_string(static_cast<int>(r.status)) + " attempt " + std::to_string(r.attempt) +
           " doubtful " + std::to_string(r.doubtfulFaces) + " rejected " + std::to_string(r.rejectedEdges);
}

void openCase(const std::string& name, const Paths& P, double w, bool safe, bool p12, bool p18)
{
    Report rep;
    const Region O = offsetOpen(P, w, exactOpt(safe), &rep);
    ++g_open;
    if (!clean(rep))
        ++g_policy;
    if (rep.status == Status::Fallback)
        ++g_fallback;
    CHECK_MSG(clean(rep), name + ": not clean (" + statusText(rep) + ")");
    const long f0 = g4.faults();
    boolcheck::checkStructure(O, rep.eps, g4);
    CHECK_MSG(g4.faults() == f0, name + ": P4");
    CHECK_MSG(!O.empty(), name + ": empty");
    const Paths src = openoffsetcheck::distanceSource(P);
    const offsetcheck::SourceDistance sd(src);
    offsetcheck::P9Stats st;
    const double lo = safe ? 0.0 : -3.0, hi = safe ? 6.0 : 3.0;
    offsetcheck::p9(O, sd, w, rep.eps, lo, hi, st);
    CHECK_MSG(st.below == 0 && st.above == 0, name + ": P9 " + std::to_string(st.worstLo) + " .. " + std::to_string(st.worstHi));
    if (st.points > 0) {
        if (safe) {
            GUARANTEE_AT_LEAST("G4 P9 open (distance - w) / eps, safeSide", st.worstLo, 0.0);
            GUARANTEE("G5 P9 open (distance - w) / eps, safeSide", st.worstHi, 6.0);
        } else {
            GUARANTEE_AT_LEAST("G6 P9 open (distance - w) / eps, no safeSide", st.worstLo, -3.0);
            GUARANTEE("G6 P9 open (distance - w) / eps, no safeSide, upper", st.worstHi, 3.0);
        }
    }
    {
        openoffsetcheck::ArcStats as;
        openoffsetcheck::arcChecks(O, P, w + (safe ? 4.0 * rep.eps : rep.bias), rep.eps, as);
        CHECK_MSG(as.g2Faults == 0 && as.g7Faults == 0,
                  name + ": G2 / G7 worst " + std::to_string(as.worstG2) + " / " + std::to_string(as.worstG7));
        if (as.arcs > 0) {
            GUARANTEE("G2 offsetOpen arc ends from arcOf centre, units of 2 ulp r + 4 ulp xy", as.worstG2, 1.0);
            GUARANTEE("G7 offsetOpen arc from its exact offset circle or join circle, eps", as.worstG7, 1.5);
        }
        openoffsetcheck::LineTagStats ls;
        openoffsetcheck::lineTagChecks(O, P, w + (safe ? 4.0 * rep.eps : rep.bias), rep.eps, ls);
        CHECK_MSG(ls.faults == 0, name + ": G7 line tags worst " + std::to_string(ls.worst));
        if (ls.lines > 0)
            GUARANTEE("G7 T offsetOpen line from the set its tag names (offset or join circle), eps", ls.worst, 1.5);
        CHECK_MSG(ls.chordFaults == 0, name + ": G7 line tags of a chorded arc worst " + std::to_string(ls.chordWorst));
        if (ls.chordLines > 0)
            GUARANTEE("G7 T offsetOpen line of an arc above Rmax from distance d to the arc, eps", ls.chordWorst, 2.0);
    }
    if (p12) {
        const double d = w + (safe ? 4.0 * rep.eps : rep.bias);
        Report rr;
        const Region ref = openoffsetcheck::openReference(src, d, &rr);
        const double per = offsetcheck::perimeter(O) + offsetcheck::perimeter(ref);
        const double x = offsetcheck::xorArea(O, ref) / (rep.eps * std::max(per, 1e-300));
        CHECK_MSG(x <= 8.0, name + ": P12 " + std::to_string(x));
        GUARANTEE("P12 open xor(offsetOpen, exact band) / (eps perimeter)", x, 8.0);
        ++g_p12;
    }
    if (p18) {
        OffsetOptions s = exactOpt(safe);
        s.check = OffsetCheck::Samples;
        const Region S = offsetOpen(P, w, s);
        GUARANTEE("P18 open Samples and Exact differ (cases)", boolcheck::sameLoops(S, O) ? 0.0 : 1.0, 0.0);
        ++g_p18;
    }
}

void sideCase(const std::string& name, const Path& P, double delta, bool safe)
{
    Report rep;
    const SideOffset so = offsetSide(P, delta, exactOpt(safe), &rep);
    ++g_side;
    if (so.status != Status::Ok)
        ++g_policy;
    CHECK_MSG(so.status == Status::Ok, name + ": " + statusText(rep));
    openoffsetcheck::SideStats s;
    openoffsetcheck::sideChecks(P, delta, so, rep.eps, safe, s);
    g_dropped += static_cast<long>(so.dropped.size());
    CHECK_MSG(s.below == 0 && s.above == 0, name + ": S1 " + std::to_string(s.worstLo) + " .. " + std::to_string(s.worstHi));
    CHECK_MSG(s.offSide == 0, name + ": S2 worst " + std::to_string(s.worstOff));
    CHECK_MSG(s.missed == 0, name + ": S3 worst " + std::to_string(s.worstMiss));
    CHECK_MSG(s.orderFaults == 0 && s.droppedFaults == 0, name + ": S4 or S5");
    if (s.points > 0) {
        if (safe) {
            GUARANTEE_AT_LEAST("G4 S1 offsetSide (distance - |delta|) / eps, safeSide", s.worstLo, 0.0);
            GUARANTEE("G5 S1 offsetSide (distance - |delta|) / eps, safeSide", s.worstHi, 6.0);
        } else {
            GUARANTEE_AT_LEAST("G6 S1 offsetSide (distance - |delta|) / eps, no safeSide", s.worstLo, -3.0);
            GUARANTEE("G6 S1 offsetSide (distance - |delta|) / eps, no safeSide, upper", s.worstHi, 3.0);
        }
        GUARANTEE("S2 offsetSide piece from the elementary offset of its side, eps", s.worstOff, 4.0);
    }
    if (s.validSamples > 0)
        GUARANTEE("S3 offsetSide point of the true one-sided offset from the pieces, eps", s.worstMiss, 6.0);
    GUARANTEE("S4 offsetSide order or direction faults", static_cast<double>(s.orderFaults), 0.0);
    GUARANTEE("S5 offsetSide dropped faults", static_cast<double>(s.droppedFaults), 0.0);
    CHECK_MSG(s.splits == 0, name + ": S6 " + std::to_string(s.splits) + " pieces end where the next starts");
    GUARANTEE("S6 offsetSide consecutive pieces that touch (one run split)", static_cast<double>(s.splits), 0.0);
    if (s.joints > 0)
        GUARANTEE_AT_LEAST("S6 offsetSide least gap between consecutive pieces, eps", s.leastGap, 8.0);
    CHECK_MSG(s.p4Faults == 0, name + ": P4 of the pieces");
    GUARANTEE("P4 offsetSide piece structure faults", static_cast<double>(s.p4Faults), 0.0);
    if (s.arcs.arcs > 0) {
        GUARANTEE("G2 offsetSide arc ends from arcOf centre, units of 2 ulp r + 4 ulp xy", s.arcs.worstG2, 1.0);
        GUARANTEE("G7 offsetSide arc from its exact offset circle or join circle, eps", s.arcs.worstG7, 1.5);
    }
    CHECK_MSG(s.lines.faults == 0, name + ": G7 line tags of the pieces worst " + std::to_string(s.lines.worst));
    if (s.lines.lines > 0)
        GUARANTEE("G7 T offsetSide line from the set its tag names (offset or join circle), eps", s.lines.worst, 1.5);
    CHECK_MSG(s.lines.chordFaults == 0, name + ": G7 line tags of a chorded arc in the pieces worst " + std::to_string(s.lines.chordWorst));
    if (s.lines.chordLines > 0)
        GUARANTEE("G7 T offsetSide line of an arc above Rmax from distance d to the arc, eps", s.lines.chordWorst, 2.0);
}

std::size_t segments(const Paths& P)
{
    std::size_t n = 0;
    for (const Path& p : P)
        n += refSegmentCount(p);
    return n;
}

void runCase(long k, const Rng& base)
{
    Rng rng = base.fork(static_cast<std::uint64_t>(k));
    const std::string name = "case " + std::to_string(k);
    const int family = static_cast<int>(k % 4);
    const double s = std::exp(rng.uniform(std::log(1.0), std::log(500.0)));
    Box box;
    box.xmin = -s;
    box.ymin = -s;
    box.xmax = s;
    box.ymax = s;
    const bool safe = rng.uniform() < 0.75;
    double w = std::exp(rng.uniform(std::log(1e-3 * s), std::log(s)));
    Paths P;
    if (family == 0) {
        P.push_back(stamped(randomOpenPath(rng, rng.range(2, 60), box, rng.uniform(0.0, 0.6), 0.8), 0));
    } else if (family == 1) {
        if (rng.coin())
            P.push_back(stamped(randomCrossingLoop(rng, rng.range(2, 40), box, rng.uniform(0.0, 0.6), 0.8), 0));
        else
            P.push_back(stamped(randomStarLoop(rng, rng.range(3, 60), mkpt(0, 0), 0.4 * s, s, rng.uniform(0.0, 0.6)), 0));
    } else if (family == 2) {
        const Path L = stamped(genLatheProfile(rng, rng.range(3, 12)), 0);
        const double tool = std::exp(rng.uniform(std::log(0.1), std::log(4.0)));
        sideCase(name + " profile outside", L, -tool, safe);
        sideCase(name + " profile inside", L, tool, safe);
        P.push_back(L);
        w = tool;
    } else if (k % 32 == 3) {
        Path J = genDigitisedOutline(static_cast<std::uint64_t>(k) + 7, rng.range(300, 2000));
        J.closed = false;
        J.v.push_back(J.v[0]);
        P.push_back(stamped(J, 0));
        w = rng.uniform(0.2, 5.0);
        ++g_jitter;
    } else {
        const int n = rng.range(2, 5);
        for (int i = 0; i < n; ++i) {
            if (rng.uniform() < 0.25) {
                Path pt;
                pt.v.push_back(camclip::Vertex());
                pt.v[0].p = mkpt(rng.uniform(-s, s), rng.uniform(-s, s));
                pt.v[0].tag.path = i;
                P.push_back(pt);
            } else {
                P.push_back(stamped(randomOpenPath(rng, rng.range(1, 20), box, rng.uniform(0.0, 0.5), 0.8), i));
            }
        }
    }
    const bool p12 = segments(P) <= 200 && safe;
    openCase(name, P, w, safe, p12, k % 4 == 3 || k % 4 == 1);
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 9, 60);
    long first = 0, last = args.count;
    if (argc > 4 && std::string(argv[3]) == "long") {
        int part = 0, parts = 1;
        if (std::sscanf(argv[4], "%d/%d", &part, &parts) == 2 && parts > 0) {
            first = args.count * part / parts;
            last = args.count * (part + 1) / parts;
        }
    }
    const Rng base(args.seed);
    const auto t0 = std::chrono::steady_clock::now();
    for (long k = first; k < last; ++k)
        runCase(k, base);
    const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("cases %ld .. %ld in %.1f s: %ld offsetOpen (P12 on %ld, P18 on %ld, %ld jittered outlines), %ld offsetSide "
                "(%ld segments dropped); P4 %ld regions %ld faults; policy %ld not clean, %ld Fallback\n",
                first, last, sec, g_open, g_p12, g_p18, g_jitter, g_side, g_dropped, g4.regions, g4.faults(), g_policy,
                g_fallback);
    GUARANTEE("P4 structure faults", static_cast<double>(g4.faults()), 0.0);
    GUARANTEE("Policy: Fallback in a random campaign", static_cast<double>(g_fallback), 0.0);
    GUARANTEE("Policy: cases not clean", static_cast<double>(g_policy), std::floor(static_cast<double>(last - first) / 100000.0));
    return finish();
}
