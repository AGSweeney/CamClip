// CamClip v1. SPDX-License-Identifier: MIT
//
// Properties of the round offset on random regions (P11, P12, P16, P17,
// P18, policy, G4 to G9). Seeded random cases; case k
// draws from its own generator (Rng::fork(k)), so that a part of the run repeats exactly. Each
// case is a region from makeRegion of a random star loop with up to 3 holes and arcs (3 to 200
// segments), and a delta of either sign, |delta| log-uniform from 1e-3 to twice the size of the
// region, or (one case in 8) a few eps. One case in 16 is instead a jittered outline of the kind
// of the stand-in outline (genDigitisedOutline, 500 to 3,000 vertices, radius about 100) offset by
// 0.2 to 5 either way, the regime of the run reduction's detours. The
// closed forms and the fixed families of P10, P13 to P15 and P19 are in t_offset.
//
//   P9   every result segment at its ends, its middle and 8 more points: the brute-force distance
//        to the source in [|delta|, |delta| + 6 eps] (safeSide), or |delta| +/- 3 eps (one case
//        in 4 runs without safeSide).
//   P11  points of the elementary offsets at distance d from the source (within eps / 2) lie on
//        the result boundary within 6 eps (one case in 4).
//   P12  xor area with offsetReference(R, d) under 8 eps times the perimeter of the source and
//        the result (one case in 4; inputs up to 200 segments).
//   P16  (one case in 8) offset(offset(R, -a), -b) against offset(R, -(a + b)), xor area under
//        8 eps times the perimeter; offsetRings ring k bit for bit the direct offset.
//   P17  every Offset segment within [|delta|, |delta| + 6 eps] of the source segment its tag
//        names, every Join segment within 3/2 eps of the circle of radius |delta| + 4 eps about
//        the vertex it names (G7, measured as curve position).
//   P18  OffsetCheck::Samples gives the same loops as Exact, bit for bit (one case in 4).
//   P4   structure of every result (boolean_oracle.h).
//   Policy: every offset Ok, attempt 0, no fan tie, no doubtful face, no rejected edge;
//   a case that is not is written to tests/data/cases as a .ccl file and counted; no Fallback.
//
// Arguments: seed, cases, and optionally "long k/n": cases k * count / n .. (k + 1) * count / n.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "../unit/boolean_oracle.h"
#include "../unit/offset_g6.h"
#include "../unit/offset_oracle.h"
#include "camclip/boolean.h"
#include "camclip/measure.h"
#include "camclip/offset.h"
#include "ccl.h"
#include "check.h"
#include "gen.h"
#include "offset/offset_impl.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;
using offsetcheck::mkpt;

namespace {

std::uint64_t g_seed = 0;
boolcheck::P4Counts g4;
long g_offsets = 0, g_policy = 0, g_fallback = 0, g_p12 = 0, g_p16 = 0, g_p18 = 0, g_p11 = 0, g_jitter = 0, g_detours = 0;

bool clean(const Report& r)
{
    return r.status == Status::Ok && r.attempt == 0 && r.fanTies == 0 && r.doubtfulFaces == 0 &&
           r.rejectedEdges == 0;
}

void writeCase(const Region& R, double delta, bool safe, long k, const Report& rep)
{
    CclCase c;
    c.op = "offset";
    c.set("delta", delta);
    c.set("safe", safe ? "1" : "0");
    c.set("check", "exact");
    c.comments.push_back("p_offset seed " + std::to_string(g_seed) + " case " + std::to_string(k) + ": status " +
                         cclStatusName(rep.status) + " attempt " + std::to_string(rep.attempt) + " doubtful " +
                         std::to_string(rep.doubtfulFaces) + " rejected " + std::to_string(rep.rejectedEdges));
    c.add(R.paths(), 0);
    const std::string name = cclCaseDir() + "/p_offset_" + std::to_string(g_seed) + "_" + std::to_string(k) + ".ccl";
    std::string err;
    writeCclFile(name, c, &err);
    std::printf("case %ld: status %s attempt %d doubtful %d rejected %d, written to %s\n", k, cclStatusName(rep.status),
                rep.attempt, rep.doubtfulFaces, rep.rejectedEdges, name.c_str());
}

OffsetOptions exactOpt(bool safe)
{
    OffsetOptions o;
    o.check = OffsetCheck::Exact;
    o.safeSide = safe;
    return o;
}

void p17(const Paths& P, const Region& O, double delta, double e)
{
    const double ad = std::fabs(delta);
    for (const Contour& C : O.contours())
        for (std::size_t j = 0; j < C.path.v.size(); ++j) {
            const Tag& tg = C.path.v[j].tag;
            // The tag names (input loop, as stamped, segment).
            CHECK_MSG(tg.path >= 0 && static_cast<std::size_t>(tg.path) < P.size(), "P17 tag names an input loop");
            if (tg.path < 0 || static_cast<std::size_t>(tg.path) >= P.size())
                continue;
            const Path& src = P[static_cast<std::size_t>(tg.path)];
            const std::size_t n = src.v.size();
            if (tg.seg < 0 || static_cast<std::size_t>(tg.seg) >= n)
                continue;
            const std::size_t i = static_cast<std::size_t>(tg.seg);
            if (tg.kind == SegKind::Offset) {
                Path one;
                one.v.push_back(src.v[i]);
                camclip::Vertex end;
                end.p = src.v[(i + 1) % n].p;
                one.v.push_back(end);
                for (int k = 0; k <= 4; ++k) {
                    const double m = static_cast<double>((refDistance(one, refPointOn(C.path, j, k / 4.0)) - ad) / e);
                    GUARANTEE_AT_LEAST("P17 Offset segment from its tagged segment, (dist - |delta|) / eps", m, 0.0);
                    GUARANTEE("P17 Offset segment from its tagged segment, (dist - |delta|) / eps upper", m, 6.0);
                }
            } else if (tg.kind == SegKind::Join && offsetcheck::aboveRadiusCapRef(src, i, e)) {
                // A join of an arc above the radius cap: the arc was replaced on entry by chords
                // with its tag, and the join is about one of their vertices, a point
                // of the arc; its points lie within 2 eps of distance d from the arc (1.5 eps from
                // their circle, the chords within eps / 2 of the arc).
                Path one;
                one.v.push_back(src.v[i]);
                camclip::Vertex end;
                end.p = src.v[(i + 1) % n].p;
                one.v.push_back(end);
                const double d = ad + 4.0 * e;
                double worst = 0.0;
                for (int q = 0; q <= 8; ++q)
                    worst = std::max(worst, static_cast<double>(std::fabs(refDistance(one, refPointOn(C.path, j, q / 8.0)) - d) / e));
                GUARANTEE("G7 P17 Join segment of an arc above Rmax from distance d to the arc, eps", worst, 2.0);
            } else if (tg.kind == SegKind::Join) {
                // G7 as the brackets state it, "measured as curve position": the points of the
                // output segment lie within 3/2 eps of the circle of radius d = |delta| + 4 eps
                // about the vertex. (The centre of the output arc itself is no such measure: an arc
                // of a small sweep written by the apex rule between vertices within rho of its
                // curve has its centre far from v, 836 eps at a sweep of 1.5e-5 in p_offset_long.)
                const Point v = src.v[(i + 1) % n].p;
                const double d = ad + 4.0 * e;
                double worst = 0.0;
                for (int q = 0; q <= 8; ++q) {
                    const Point x = refPointOn(C.path, j, q / 8.0);
                    worst = std::max(worst, std::fabs(std::hypot(x.x - v.x, x.y - v.y) - d) / e);
                }
                GUARANTEE("G7 P17 Join segment from the circle about its vertex, eps", worst, 1.5);
            } else {
                CHECK_MSG(false, "P17 a result segment of kind other than Offset or Join");
            }
        }
}

void runCase(long k, const Rng& base)
{
    Rng rng = base.fork(static_cast<std::uint64_t>(k));
    const bool jitter = k % 16 == 9;
    const int n = jitter ? rng.range(500, 3000) : rng.range(3, 200);
    const double size = jitter ? 100.0 : rng.uniform(1.0, 20.0);
    Paths P = jitter ? Paths{genDigitisedOutline(rng.next(), n)}
                     : randomLoopWithHoles(rng, n, mkpt(rng.uniform(-50, 50), rng.uniform(-50, 50)), 0.5 * size, size,
                                           rng.uniform(0.0, 0.6), rng.range(0, 3));
    for (std::size_t i = 0; i < P.size(); ++i)
        P[i] = stamped(P[i], static_cast<std::int32_t>(i));
    Report mr;
    const Region R = makeRegion(P, FillRule::NonZero, Options(), &mr);
    if (R.empty())
        return;
    const bool safe = k % 4 != 1;
    double delta;
    if (jitter) {
        delta = rng.uniform(0.2, 5.0);
    } else if (k % 8 == 5) {
        const double e = detail::offsetEps(R, 0.0, Options());
        delta = e * rng.uniform(4.5, 40.0);
    } else {
        delta = std::exp(rng.uniform(std::log(1e-3), std::log(2.0 * size)));
    }
    if (rng.uniform() < 0.5)
        delta = -delta;
    Report rep;
    const Region O = offset(R, delta, exactOpt(safe), &rep);
    ++g_offsets;
    if (jitter) {
        ++g_jitter;
        g_detours += detail::lastOffsetStats().raw.detours;
    }
    if (rep.status == Status::Fallback)
        ++g_fallback;
    if (!clean(rep)) {
        ++g_policy;
        writeCase(R, delta, safe, k, rep);
    }
    if (delta == 0.0)
        return;
    const long f0 = g4.faults();
    boolcheck::checkStructure(O, rep.eps, g4);
    CHECK_MSG(g4.faults() == f0, "P4 case " + std::to_string(k));
    // P9.
    const offsetcheck::SourceDistance sd(R.paths());
    offsetcheck::P9Stats st;
    offsetcheck::p9(O, sd, delta, rep.eps, safe ? 0.0 : -3.0, safe ? 6.0 : 3.0, st);
    if (st.points > 0) {
        if (safe) {
            GUARANTEE_AT_LEAST("G4 P9 (distance - |delta|) / eps, safeSide", st.worstLo, 0.0);
            GUARANTEE("G5 P9 (distance - |delta|) / eps, safeSide", st.worstHi, 6.0);
        } else {
            GUARANTEE_AT_LEAST("G6 P9 (distance - |delta|) / eps, no safeSide", st.worstLo, -3.0);
            GUARANTEE("G6 P9 (distance - |delta|) / eps, no safeSide, upper", st.worstHi, 3.0);
        }
    }
    // G6 as sets (every case).
    offsetcheck::g6Check("case " + std::to_string(k), R, sd, O, delta, rep.eps, safe);
    if (safe)
        p17(P, O, delta, rep.eps);
    const double d = std::fabs(delta) + (safe ? 4 * rep.eps : rep.bias);   // bias: 0, or eps
    const int side = delta > 0 ? 1 : -1;
    // P12.
    std::size_t segs = 0;
    for (const Path& p : P)
        segs += refSegmentCount(p);
    if (k % 4 == 0 && segs <= 200) {
        const Region ref = offsetcheck::offsetReference(R, d, side);
        const double per = offsetcheck::perimeter(R) + offsetcheck::perimeter(O);
        const double x = offsetcheck::xorArea(O, ref) / (rep.eps * std::max(per, 1e-300));
        GUARANTEE("P12 xor(offset, offsetReference) / (eps perimeter)", x, 8.0);
        ++g_p12;
    }
    // P11.
    if (k % 4 == 2 && !O.empty()) {
        const offsetcheck::SourceDistance res(O.paths());
        for (const Path& pr : offsetcheck::offsetPrimitives(R, d, side)) {
            const std::size_t m = refSegmentCount(pr);
            for (std::size_t i = 0; i < m; ++i)
                for (int j = 1; j < 4; ++j) {
                    const Point q = refPointOn(pr, i, j / 4.0);
                    if (!(std::fabs(static_cast<double>(sd.exact(q)) - d) <= 0.5 * rep.eps))
                        continue;
                    GUARANTEE("P11 elementary offset point at d from the source, from the result boundary, eps",
                              static_cast<double>(res.exact(q) / rep.eps), 6.0);
                    ++g_p11;
                }
        }
    }
    // P18.
    if (k % 4 == 3) {
        OffsetOptions s = exactOpt(safe);
        s.check = OffsetCheck::Samples;
        Report rs;
        const Region S = offset(R, delta, s, &rs);
        GUARANTEE("P18 Samples and Exact differ (cases)", boolcheck::sameLoops(S, O) ? 0.0 : 1.0, 0.0);
        ++g_p18;
    }
    // P16.
    if (k % 8 == 6 && safe) {
        const double a = std::fabs(delta) * rng.uniform(0.2, 0.8), b = std::fabs(delta) - a;
        Report r1, r2;
        const Region A = offset(offset(R, -a, exactOpt(true), &r1), -b, exactOpt(true), &r2);
        const Region B = offset(R, -(a + b), exactOpt(true));
        const double per = offsetcheck::perimeter(R);
        GUARANTEE("G9 P16 xor(offset(offset(R,-a),-b), offset(R,-(a+b))) / (eps perimeter)",
                  offsetcheck::xorArea(A, B) / (std::max(r1.eps, r2.eps) * std::max(per, 1e-300)), 8.0);
        const double step = std::fabs(delta) / 3.0;
        const std::vector<Region> rings = offsetRings(R, step, step, 6, exactOpt(true));
        long bad = 0;
        for (std::size_t i = 0; i < rings.size(); ++i)
            if (!boolcheck::sameRegion(rings[i], offset(R, -(step + static_cast<double>(i) * step), exactOpt(true))))
                ++bad;
        GUARANTEE("P16 rings that differ from the direct offset", static_cast<double>(bad), 0.0);
        ++g_p16;
    }
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 8, 400);
    g_seed = args.seed;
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
    const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("cases %ld .. %ld: %ld offsets, %.1f s; P4 %ld regions %ld faults; P11 %ld points, P12 %ld, P16 %ld, P18 %ld; "
                "policy %ld not clean, %ld Fallback\n",
                first, last, g_offsets, s, g4.regions, g4.faults(), g_p11, g_p12, g_p16, g_p18, g_policy, g_fallback);
    std::printf("jittered outlines: %ld cases, %ld detours of the run reduction\n", g_jitter, g_detours);
    std::printf("G6 as sets: %ld results, %ld points (%ld climbed centres), %ld on the wrong side, %ld exempt as slivers\n",
                offsetcheck::g6Totals().results, offsetcheck::g6Totals().points, offsetcheck::g6Totals().centres,
                offsetcheck::g6Totals().violations, offsetcheck::g6Totals().slivers);
    CHECK_MSG(g_jitter < 8 || g_detours > 0, "the jittered cases reach the detours of the run reduction");
    GUARANTEE("P4 structure faults", static_cast<double>(g4.faults()), 0.0);
    GUARANTEE("Policy: Fallback in a random campaign", static_cast<double>(g_fallback), 0.0);
    // Under 1 in 100,000: over this run, at most count / 100,000 cases (0 below 100,000).
    GUARANTEE("Policy: cases not clean", static_cast<double>(g_policy), std::floor(static_cast<double>(last - first) / 100000.0));
    return finish();
}
