// CamClip v1. SPDX-License-Identifier: MIT
//
// The round offset of a region (offset/offset_impl.h; guarantees G4 to G9, checks P9 to P19).
// Every result goes through P4 (boolean_oracle.h: structure, I1 exactly), P9 (offset_oracle.h:
// distance from the source at the ends, the middle and 8 more points of every result segment, in
// units of the eps the offset reports) and the policy of the gates (Status::Ok, attempt 0, no fan
// tie, no doubtful face, no rejected edge). All offsets of the tests run with OffsetCheck::Exact
// unless a check says otherwise.
//
//   O1  closed forms (P13, G7) in the 8 orientations at 2^-10, 1 and 2^10: a circle grown and
//       shrunk is one circle (isCircle) of radius r +- d within 3/2 eps (G7); a rectangle, a
//       rounded rectangle and a slot grown by t have an area in [S(t), S(t + 6 eps)] (Steiner,
//       S(x) = A + x L + pi x^2) to relative 1e-12, and [S(t - 3 eps), S(t + 3 eps)] without
//       safeSide; a rectangle shrunk by t has (w - 2x)(h - 2x) for x in [t, t + 6 eps]; G14: the
//       result at 2^k is the result at 1 scaled, bit for bit.
//   O2  emptiness and closure (P10, G8): the polygon of issue 873 by 29.75, the 450-gon of radius
//       10000 by 11000 and 30000, the 0.0001 x 10 sliver by 0.17, the square of side 2 by 1.5,
//       the 3-4-5 triangle by 3, regular polygons by more than their inradius: empty; a plate with
//       a square hole of side 2 grown by 1.5 and by 2: one loop, no hole.
//   O3  the slot family (P14, G9): straight and round-ended slots of width w = 2t + k eps shrunk by
//       t; with safeSide nothing up to w = 2t + 8 eps, and above it one loop of width w - 2t - 8 eps
//       (within 4 eps) where that width is above the sliver size 2 eps of G12; without safeSide
//       the same about 2t.
//   O4  near-tangent concave joints (P15): the kinked fillet with kinks from eps / (16 d) to
//       16 sqrt(2 eps / d), grown and shrunk: Ok, attempt 0, P9.
//   O5  tags (P17, G7): every Offset segment within [|delta|, |delta| + 6 eps] of the source
//       segment its tag names, every Join arc centred on the vertex it names (within 3/2 eps, G7)
//       and its points within [|delta|, |delta| + 6 eps] of that vertex; sourceCoverage: every
//       projection of a sampled Offset point lies in a returned interval, and the middle of every
//       interval, offset by d, lies on the result boundary (within 6 eps).
//   O6  morphology (P16, G9): offset(offset(R, -a), -b) against offset(R, -(a + b)) (xor area
//       under 8 eps times the perimeter); opening inside R and closing containing R shrunk by
//       8 eps (the area outside under 8 eps times the perimeter); the corner blend
//       offset(offset(R, -(a + b)), +b) inside R the same way; offsetRings ring k equal to
//       offset(R, -(first + k step)) bit for bit; isThickerThan and erodedArea against offset.
//   O7  P18: Samples and Exact give the same loops, bit for bit; every report clean.
//   O8  P19: with every check failing on purpose, a grow returns the rounded box of the source
//       grown by d with Status::Fallback, which contains the reference offset; a shrink, the
//       rings and isThickerThan return nothing.
//   O9  P11 (completeness): points of the elementary offsets of every segment and convex vertex
//       whose distance from the rest of the source is at least d + 4 eps lie on the result
//       boundary (within 6 eps).
//   O10 the catalogue shapes (circle, rounded rectangle, plate with a hole, a star with arcs, a D,
//       a lens, touching discs, a ring, a touching hole, touching squares, three mutually tangent
//       circles, radius ratios 1e3 and 1e6, tangent and concentric circle families, an arc of
//       radius 1e4 and sagitta 1e-3, caps of radius Rmax / 2, Rmax and 2 Rmax, an arc in centre
//       form with radii 1e-6 apart) at several distances: P4, P9, the policy, G14.
//   O11 miter and square joins: the corners of a square at the closed-form points;
//       the miter limit squares a sharp corner; P9 lower bound (never closer than |delta|).
//   O12 refused input: NaN or infinite delta, NaN eps, a miter limit below 1: InvalidInput and
//       nothing; an empty region gives an empty region; delta = 0, and |delta| <= 3 eps without
//       safeSide, give the region back; offsets by 1/4 to 5 eps both ways on five shapes.
//   O13 the run reduction (chords and detours) on and off on jittered outlines: both
//       checked, and their xor under the band of P9.
//   O14 the verifier's cases: raw loops below the floor of the domain, circles
//       shrunk to an offset radius near 0, the thin crescent of near-equal tangent circles.
//   O15 tangent and cusp configurations at arbitrary turns: the verifier's cases (three tangent
//       circles whose shrink keeps two loops, a cusp shape grown, a turned crescent shrunk past
//       its collapse) exactly, with P12, and random turns of the same families.
//   O16 the coverage test of the run reduction: never true for a part not within lim.
//   O17 contacts: holes and islands of tangent discs (the verifier's cases, where a hole is easily
//       lost) exactly and at random turns, positions and scales.
//   O18 slots at arbitrary turns shrunk by half their width plus a few eps.
//   O19 small holes of grown results and small islands of shrunk ones near the sliver size of G6:
//       the centre on the right side unless the hole or loop is a sliver, and G6 as sets
//       measuring every one that is filled or lost at its centre.
//   O21 the speed pass h3: the covered runs split at their chain
//       breaks and the coverage hint, with the reduction on and off at the depths of the pocket
//       ladders (xor under the band of P9) and the cost they remove; sourceSegCloser against
//       sourceDistance < limit.
//   O22 miter and square joins without the triangle v, E, S of each corner against the
//       corners with it; their cost over the round offset in kernel decisions (O22 cost).
//   O23 flat corners: convex vertices of a tiny turn, where the pieces meet and no join is made,
//       between lines and arcs of every kind, grown and shrunk; and offsets of offsets by a small
//       step, whose number of segments must not grow where a join is as flat as a line.
//   O24 quickCloser against distPointSeg < limit: segments and points of every kind and scale, limits
//       at the distance and a few parts in 2^20 to 2^52 from it; sourceCloser against the smallest
//       distance of all segments.
//   O25 chords (votes.cpp, the chains): dense outlines of lines and of short arcs (a flower with a
//       hole, turned at random) and the drawings bird1 and bird2 where they are present, grown and
//       shrunk with the checks None, Samples and Exact, each with chords and without: the same
//       loops bit for bit and the same report, which is clean (the policy);
//       chords kept on every dense outline.
//   Every result of O1 to O19 also goes through G6 as sets (offset_g6.h), which measures a lost
//   or extra loop where P9 sees no boundary, with the centres of holes, islands and pinches
//   climbed to.
//
// O2, O3, O4 and the fixed shapes of O10 run in the 8 orientations at the scales 2^-10, 1 and
// 2^10 (every power from 2^-10 to 2^10 in t_offset_long), 11.4; O10 also checks G14 on them.
//
// Arguments: seed, count (random star loops of O9 and O10), then optionally "long" (every scale
// 2^-10 to 2^10 and the long part of O13: t_offset_long, configuration Long) and "part k/4": the
// sections of part k alone. The whole run (no part) takes every section on
// one generator, as before; part 1 takes its sections on the generator of the seed (they see the
// points of the whole run up to the first section of another part), the other parts on a
// generator of their own. Every section runs in exactly one part, so parts 1 to 4 together run
// every check of the whole run. The default suite runs t_offset (part 1) and t_offset_2 to _4.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

#include "../unit/boolean_oracle.h"
#include "../unit/offset_g6.h"
#include "../unit/offset_oracle.h"
#include "arr/exact.h"
#include "camclip/boolean.h"
#include "camclip/measure.h"
#include "camclip/offset.h"
#include "camclip/query.h"
#include "check.h"
#include "core/region_access.h"
#include "dxfmin.h"
#include "geom/primdist.h"
#include "gen.h"
#include "offset/offset_impl.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;
using offsetcheck::mkpt;

namespace {

const long double kPi = 3.141592653589793238462643383279502884L;

boolcheck::P4Counts g4;
long policyCases = 0, policyFaults = 0;
// The scales of the catalogue (11.4: 2^-10 to 2^10): the two ends and 1 in the default suite,
// every power from 2^-10 to 2^10 in t_offset_long.
std::vector<int> g_scales = {-10, 0, 10};
long g_formCases = 0, g_formFaults = 0;

OffsetOptions exactOpt(bool safe = true)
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

Region regionOf(const Paths& p)
{
    Report r;
    const Region R = makeRegion(p, FillRule::NonZero, Options(), &r);
    CHECK_MSG(r.status == Status::Ok, "makeRegion of a test shape");
    return R;
}

// P4, P9 and the policy on one result.
void checkResult(const std::string& name, const Region& src, const Region& out, const Report& rep, double delta,
                 bool safe, const offsetcheck::SourceDistance* sd = nullptr)
{
    ++policyCases;
    if (!clean(rep))
        ++policyFaults;
    CHECK_MSG(clean(rep), name + ": report not clean (status " + std::to_string(static_cast<int>(rep.status)) +
                              ", attempt " + std::to_string(rep.attempt) + ", doubtful " +
                              std::to_string(rep.doubtfulFaces) + ", rejected " + std::to_string(rep.rejectedEdges) + ")");
    const long f0 = g4.faults();
    boolcheck::checkStructure(out, rep.eps, g4);
    CHECK_MSG(g4.faults() == f0, name + ": P4");
    // The form (a full circle split at its leftmost and rightmost points, each loop at its
    // smallest vertex, the order of the tree): the loops assembled again are the same loops.
    {
        Paths p;
        std::vector<int> parent;
        for (const Contour& c : out.contours()) {
            p.push_back(c.path);
            parent.push_back(c.parent);
        }
        const bool canonical = boolcheck::sameLoops(out, RegionAccess::assemble(p, parent, out.tolerance()));
        ++g_formCases;
        if (!canonical)
            ++g_formFaults;
        CHECK_MSG(canonical, name + ": loops not in the canonical form");
    }
    offsetcheck::SourceDistance local(src.paths());
    const offsetcheck::SourceDistance& S = sd ? *sd : local;
    offsetcheck::P9Stats st;
    const double lo = safe ? 0.0 : -3.0, hi = safe ? 6.0 : 3.0;
    offsetcheck::p9(out, S, delta, rep.eps, lo, hi, st);
    CHECK_MSG(st.below == 0 && st.above == 0, name + ": P9 " + std::to_string(st.worstLo) + " .. " + std::to_string(st.worstHi));
    if (st.points > 0) {
        if (safe) {
            GUARANTEE_AT_LEAST("G4 P9 (distance - |delta|) / eps, safeSide", st.worstLo, 0.0);
            GUARANTEE("G5 P9 (distance - |delta|) / eps, safeSide", st.worstHi, 6.0);
        } else {
            GUARANTEE_AT_LEAST("G6 P9 (distance - |delta|) / eps, no safeSide", st.worstLo, -3.0);
            GUARANTEE("G6 P9 (distance - |delta|) / eps, no safeSide, upper", st.worstHi, 3.0);
        }
    }
    // G6 as sets: a lost or extra loop leaves no boundary for P9 to measure.
    offsetcheck::g6Check(name, src, S, out, delta, rep.eps, safe);
}

Paths orientScale(const Paths& p, int o, int k) { return scalePow2(orient8(p, o), k); }

Region scaledRegion(const Region& R, int k)
{
    Paths p;
    for (const Contour& c : R.contours())
        p.push_back(scalePow2(c.path, k));
    std::vector<int> parent;
    for (const Contour& c : R.contours())
        parent.push_back(c.parent);
    return RegionAccess::assemble(p, parent, std::ldexp(R.tolerance(), k));
}

// ---- O1.

void o1()
{
    long cases = 0;
    double worstRadius = 0.0, worstArea = 0.0;
    for (int o = 0; o < 8; ++o)
        for (int k : {-10, 0, 10}) {
            const double s = std::ldexp(1.0, k);
            // Circle.
            {
                const Region R = regionOf(orientScale({genCircle(mkpt(1, 2), 5)}, o, k));
                for (double t : {0.5, 3.0, -1.0, -4.5}) {
                    Report rep;
                    const Region O = offset(R, t * s, exactOpt(), &rep);
                    checkResult("O1 circle", R, O, rep, t * s, true);
                    Point c;
                    double r = 0.0;
                    const bool circ = O.size() == 1 && isCircle(O[0].path, &c, &r);
                    CHECK_MSG(circ, "O1 circle in, circle out");
                    const double d = std::fabs(t * s) + 4.0 * rep.eps;
                    const double want = 5.0 * s + (t > 0 ? d : -d);
                    if (circ) {
                        ArcInfo a;
                        for (std::size_t i = 0; i < O[0].path.v.size(); ++i)
                            if (arcOf(O[0].path, i, a)) {
                                const double e = std::fabs(a.radius - want) / rep.eps;
                                worstRadius = std::max(worstRadius, e);
                                GUARANTEE("G7 O1 offset arc radius - (r +- d), eps", e, 1.5);
                            }
                    }
                    ++cases;
                }
            }
            // Convex loops grown: Steiner brackets.
            struct Shape {
                Path p;
                long double A, L;
            };
            const long double pi = kPi;
            std::vector<Shape> shapes;
            shapes.push_back({genRect(0, 0, 10, 4), 40, 28});
            shapes.push_back({genRoundedRect(mkpt(0, 0), 5, 3, 1), 60 - (4 - pi), 32 - 8 + 2 * pi});
            shapes.push_back({genSlot(mkpt(0, 0), 8, 2), 16 + pi, 16 + 2 * pi});
            for (const Shape& sh : shapes) {
                const Region R = regionOf(orientScale({sh.p}, o, k));
                for (bool safe : {true, false})
                    for (double t : {0.25, 2.0}) {
                        Report rep;
                        const Region O = offset(R, t * s, exactOpt(safe), &rep);
                        checkResult("O1 Steiner", R, O, rep, t * s, safe);
                        auto S = [&](long double x) {
                            return sh.A * s * s + x * sh.L * s + pi * x * x;
                        };
                        const long double ts = static_cast<long double>(t) * s, e = rep.eps;
                        const long double lo = safe ? S(ts) : S(ts - 3 * e), hi = safe ? S(ts + 6 * e) : S(ts + 3 * e);
                        const long double a = O.area();
                        const long double rel = 1e-12L;
                        const bool ok = a >= lo * (1 - rel) && a <= hi * (1 + rel);
                        CHECK_MSG(ok, "O1 P13 Steiner bracket");
                        const double over = static_cast<double>(std::max(lo - a, a - hi) / hi);
                        worstArea = std::max(worstArea, over);
                        GUARANTEE("P13 O1 area outside [S(t), S(t + 6 eps)] relative", over, 1e-12);
                        ++cases;
                    }
            }
            // Rectangle shrunk.
            {
                const Region R = regionOf(orientScale({genRect(0, 0, 10, 4)}, o, k));
                for (double t : {0.5, 1.5}) {
                    Report rep;
                    const Region O = offset(R, -t * s, exactOpt(), &rep);
                    checkResult("O1 rectangle shrunk", R, O, rep, -t * s, true);
                    const long double e = rep.eps, ts = t * s;
                    const long double hi = (10 * s - 2 * ts) * (4 * s - 2 * ts);
                    const long double lo = (10 * s - 2 * (ts + 6 * e)) * (4 * s - 2 * (ts + 6 * e));
                    const long double a = O.area();
                    CHECK_MSG(a >= lo * (1 - 1e-12L) && a <= hi * (1 + 1e-12L), "O1 shrunk rectangle area");
                    GUARANTEE("P13 O1 shrunk rectangle area outside bracket, relative",
                              static_cast<double>(std::max(lo - a, a - hi) / hi), 1e-12);
                    ++cases;
                }
            }
        }
    // G14: scaling by 2^k scales the result bit for bit.
    long g14 = 0, g14bad = 0;
    for (const Paths& P : {Paths{genCircle(mkpt(1, 2), 5)}, Paths{genRoundedRect(mkpt(0.3, 0.1), 5, 3, 1)},
                           genPlateWithSquareHole(10, 2)})
        for (double t : {0.75, -1.25}) {
            const Region R = regionOf(P);
            const Region O = offset(R, t, exactOpt());
            for (int k : {-10, 10}) {
                const Region Rk = regionOf(scalePow2(P, k));
                const Region Ok = offset(Rk, std::ldexp(t, k), exactOpt());
                ++g14;
                if (!boolcheck::sameLoops(Ok, scaledRegion(O, k)))
                    ++g14bad;
            }
        }
    CHECK_MSG(g14bad == 0, "O1 G14 scaling bit for bit");
    GUARANTEE("G14 O1 results not scaled bit for bit", static_cast<double>(g14bad), 0.0);
    std::printf("O1: %ld closed-form cases, worst radius error %.3f eps, worst area excess %.3g; G14 %ld pairs\n", cases,
                worstRadius, worstArea, g14);
}

// ---- O2.

void expectEmpty(const std::string& name, const Paths& P, double delta, long& n)
{
    for (int o = 0; o < 8; ++o)
        for (const int k : g_scales) {
            const Region R = regionOf(orientScale(P, o, k));
            Report rep;
            const Region O = offset(R, std::ldexp(delta, k), exactOpt(), &rep);
            const std::string at = " (orientation " + std::to_string(o) + ", 2^" + std::to_string(k) + ")";
            CHECK_MSG(O.empty(), name + at + ": not empty");
            CHECK_MSG(clean(rep), name + at + ": report");
            ++policyCases;
            if (!clean(rep))
                ++policyFaults;
            GUARANTEE("G8 O2 loops left by an offset that must leave nothing", static_cast<double>(O.size()), 0.0);
            ++n;
        }
}

void o2(Rng& rng)
{
    long n = 0;
    expectEmpty("O2 issue 873", {genIssue873Like()}, -29.75, n);
    expectEmpty("O2 450-gon 11000", {genRegularPolygon(450, mkpt(0, 0), 10000)}, -11000, n);
    expectEmpty("O2 450-gon 30000", {genRegularPolygon(450, mkpt(0, 0), 10000)}, -30000, n);
    expectEmpty("O2 sliver", {genRect(0, 0, 10, 0.0001)}, -0.17, n);
    expectEmpty("O2 square by 1.5", {genRect(0, 0, 2, 2)}, -1.5, n);
    expectEmpty("O2 square past its circumradius", {genRect(0, 0, 2, 2)}, -2.0, n);
    expectEmpty("O2 3-4-5 triangle by 3", {genPolygon({mkpt(0, 0), mkpt(4, 0), mkpt(0, 3)})}, -3, n);
    expectEmpty("O2 3-4-5 triangle by its inradius", {genPolygon({mkpt(0, 0), mkpt(4, 0), mkpt(0, 3)})}, -1, n);
    for (int i = 0; i < 20; ++i) {
        const int m = rng.range(3, 40);
        const double r = rng.uniform(0.5, 50);
        const double inr = r * std::cos(static_cast<double>(kPi) / m);
        expectEmpty("O2 regular polygon", {genRegularPolygon(m, mkpt(rng.uniform(-5, 5), rng.uniform(-5, 5)), r, rng.uniform(0, 1))},
                    -inr * rng.uniform(1.0 + 1e-9, 3.0), n);
    }
    for (double g : {1.5, 2.0})
        for (int o = 0; o < 8; ++o)
            for (const int k : g_scales) {
                const Region R = regionOf(orientScale(genPlateWithSquareHole(10, 1), o, k));
                Report rep;
                const Region O = offset(R, std::ldexp(g, k), exactOpt(), &rep);
                checkResult("O2 plate grown past its hole", R, O, rep, std::ldexp(g, k), true);
                CHECK_MSG(O.size() == 1 && O[0].depth == 0, "O2 the hole closes");
                ++n;
            }
    std::printf("O2: %ld emptiness and closure cases (8 orientations, %zu scales)\n", n, g_scales.size());
}

// ---- O3.

void o3()
{
    const double t = 1.0;
    long n = 0;
    double worstWidth = 0.0;
    for (int o = 0; o < 8; ++o)
        for (const int sc : g_scales)
            for (int roundEnds = 0; roundEnds < 2; ++roundEnds)
                for (bool safe : {true, false}) {
                    const double s = std::ldexp(1.0, sc);
                    const Region R0 = regionOf(orientScale({genRect(0, 0, 10, 2)}, o, sc));
                    const double eps = detail::offsetEps(R0, -t * s, Options());
                    for (double k : {-100.0, -1.0, 0.0, 1.0, 8.0, 9.0, 12.0, 12.5, 13.0, 16.0, 100.0, 1e-6 * s / eps}) {
                        // The width at scale 1 whose image at 2^sc is 2 t 2^sc + k eps (exact: the
                        // scaling is by a power of 2).
                        const double w = 2 * t + k * (eps / s);
                        const Path p = roundEnds ? genSlot(mkpt(5, 0), 10 - w, w) : genRect(0, -w / 2, 10, w / 2);
                        const Region R = regionOf(orientScale({p}, o, sc));
                        Report rep;
                        const Region O = offset(R, -t * s, exactOpt(safe), &rep);
                        CHECK(clean(rep));
                        CHECK_MSG(rep.eps == eps, "O3 eps of the family");
                        // The width left. P14: nothing where it is at most 0, one loop of that
                        // width within 4 eps above. At most 2 eps nothing (G12: a loop of width
                        // 2 eps has |area| <= eps * length). One loop where G6 demands it: the
                        // result contains shrink(R, |delta| + 6 eps) with safeSide (a strip of
                        // width left - 4 eps) and shrink(R, |delta| + 3 eps) without (left -
                        // 6 eps); at a width left of exactly 4 eps with safeSide the strip G6 asks
                        // for is empty, and the result may be (the slot along y loses it).
                        const double left = w * s - 2 * (t * s + (safe ? 4 * eps : 0.0));
                        const bool expectLoop = left > (safe ? 4.0 : 6.0) * eps;
                        const bool expectNone = left <= 2.0 * eps;
                        if (expectNone)
                            CHECK_MSG(O.empty(), "O3 a slot no wider than 2 |delta| (+ 8 eps) passes nothing");
                        if (expectLoop) {
                            CHECK_MSG(O.size() == 1, "O3 one loop above 2 |delta| + 8 eps (orientation " + std::to_string(o) +
                                                         ", 2^" + std::to_string(sc) + ", round " + std::to_string(roundEnds) +
                                                         ", safe " + std::to_string(safe) + ", k " + std::to_string(k) +
                                                         ", loops " + std::to_string(O.size()) + ")");
                            if (O.size() == 1) {
                                // The width across the straight part: the smaller extent (the
                                // orientations turn by quarter turns and mirror).
                                const Box b = O.bounds();
                                const double width = std::min(b.xmax - b.xmin, b.ymax - b.ymin);
                                const double e = std::fabs(width - left) / eps;
                                worstWidth = std::max(worstWidth, e);
                                GUARANTEE("G9 O3 slot width - (w - 2 d), eps", e, 4.0);
                                checkResult("O3 slot", R, O, rep, -t * s, safe);
                            }
                        }
                        ++n;
                    }
                }
    std::printf("O3: %ld slots (8 orientations, %zu scales), worst width error %.3f eps\n", n, g_scales.size(), worstWidth);
}

// ---- O4.

void o4()
{
    long n = 0;
    for (int o = 0; o < 8; ++o)
        for (const int sc : g_scales)
            for (double d0 : {0.5, 1.0, 3.0})
                for (int sign : {1, -1}) {
                    const double d = std::ldexp(d0, sc);
                    const Region R0 = regionOf(orientScale({genKinkedFillet(10, 4, 2, 0.0)}, o, sc));
                    const double eps = detail::offsetEps(R0, d, Options()) / std::ldexp(1.0, sc);   // at scale 1
                    const double k0 = eps / (16 * d0), k1 = 16 * std::sqrt(2 * eps / d0);
                    for (double kink = k0; kink <= k1 * 1.0001; kink *= 4)
                        for (int s : {1, -1}) {
                            const Region R = regionOf(orientScale({genKinkedFillet(10, 4, 2, s * kink)}, o, sc));
                            Report rep;
                            const Region O = offset(R, sign * d, exactOpt(), &rep);
                            checkResult("O4 kinked fillet", R, O, rep, sign * d, true);
                            ++n;
                        }
                }
    std::printf("O4: %ld kinked joints (8 orientations, %zu scales)\n", n, g_scales.size());
}

// ---- O5.

void o5(Rng& rng)
{
    long nOff = 0, nJoin = 0, nCov = 0;
    for (int c = 0; c < 12; ++c) {
        Path p = c == 0 ? genRoundedRect(mkpt(0, 0), 5, 3, 1)
                        : randomStarLoop(rng, rng.range(5, 30), mkpt(0, 0), 4, 10, 0.4);
        p = stamped(p, 7);
        const Region R = regionOf({p});
        for (double delta : {0.3, 1.2, -0.3, -1.0}) {
            Report rep;
            const Region O = offset(R, delta, exactOpt(), &rep);
            checkResult("O5", R, O, rep, delta, true);
            const double ad = std::fabs(delta), e = rep.eps;
            // The segments of the source as found in the region: tags name (7, seg).
            const Path& src = R[0].path;
            const std::size_t n = src.v.size();
            auto segIndex = [&](const Tag& tg) -> long {
                for (std::size_t i = 0; i < n; ++i)
                    if (src.v[i].tag.seg == tg.seg && src.v[i].tag.path == tg.path)
                        return static_cast<long>(i);
                return -1;
            };
            for (const Contour& C : O.contours())
                for (std::size_t j = 0; j < C.path.v.size(); ++j) {
                    const Tag& tg = C.path.v[j].tag;
                    const long i = segIndex(tg);
                    CHECK_MSG(i >= 0 && tg.path == 7, "O5 tag names a source segment");
                    if (i < 0)
                        continue;
                    if (tg.kind == SegKind::Offset) {
                        Path one;
                        one.v.push_back(src.v[static_cast<std::size_t>(i)]);
                        camclip::Vertex end;
                        end.p = src.v[(static_cast<std::size_t>(i) + 1) % n].p;
                        one.v.push_back(end);
                        for (int k = 0; k < 10; ++k) {
                            const Point q = refPointOn(C.path, j, k / 10.0);
                            const double m = static_cast<double>((refDistance(one, q) - ad) / e);
                            GUARANTEE_AT_LEAST("P17 O5 Offset segment from its tagged segment, (dist - |delta|) / eps", m, 0.0);
                            GUARANTEE("P17 O5 Offset segment from its tagged segment, (dist - |delta|) / eps upper", m, 6.0);
                        }
                        ++nOff;
                    } else if (tg.kind == SegKind::Join) {
                        const Point v = src.v[(static_cast<std::size_t>(i) + 1) % n].p;
                        ArcInfo a;
                        if (arcOf(C.path, j, a)) {
                            const double dc = std::hypot(a.centre.x - v.x, a.centre.y - v.y) / e;
                            GUARANTEE("G7 O5 Join arc centre from its vertex, eps", dc, 1.5);
                        }
                        for (int k = 0; k < 10; ++k) {
                            const Point q = refPointOn(C.path, j, k / 10.0);
                            const double m = (std::hypot(q.x - v.x, q.y - v.y) - ad) / e;
                            GUARANTEE_AT_LEAST("P17 O5 Join point from its vertex, (dist - |delta|) / eps", m, 0.0);
                            GUARANTEE("P17 O5 Join point from its vertex, (dist - |delta|) / eps upper", m, 6.0);
                        }
                        ++nJoin;
                    } else {
                        CHECK_MSG(false, "O5 a result segment of kind other than Offset or Join");
                    }
                }
            // sourceCoverage.
            const std::vector<Interval> cov = sourceCoverage(O, p, 7);
            std::vector<long double> start(n + 1, 0);
            for (std::size_t i = 0; i < n; ++i) {
                Path one;
                one.v.push_back(p.v[i]);
                camclip::Vertex end;
                end.p = p.v[(i + 1) % n].p;
                one.v.push_back(end);
                start[i + 1] = start[i] + refLength(one);
            }
            for (std::size_t a = 1; a < cov.size(); ++a)
                CHECK_MSG(cov[a - 1].hi < cov[a].lo, "O5 coverage sorted and merged");
            const double tolLen = 1e-9 * static_cast<double>(start[n]);
            for (const Contour& C : O.contours())
                for (std::size_t j = 0; j < C.path.v.size(); ++j) {
                    const Tag& tg = C.path.v[j].tag;
                    if (tg.kind != SegKind::Offset || tg.path != 7)
                        continue;
                    const std::size_t i = static_cast<std::size_t>(tg.seg);
                    for (int k = 1; k < 10; k += 2) {
                        const Point q = refPointOn(C.path, j, k / 10.0);
                        // The foot by bisection on the source segment (the oracle's own).
                        long double lo = 0, hi = 1;
                        Path one;
                        one.v.push_back(p.v[i]);
                        camclip::Vertex end;
                        end.p = p.v[(i + 1) % n].p;
                        one.v.push_back(end);
                        for (int it = 0; it < 80; ++it) {
                            const long double m1 = lo + (hi - lo) / 3, m2 = hi - (hi - lo) / 3;
                            const Point a1 = refPointOn(one, 0, static_cast<double>(m1)), a2 = refPointOn(one, 0, static_cast<double>(m2));
                            if (std::hypot(a1.x - q.x, a1.y - q.y) < std::hypot(a2.x - q.x, a2.y - q.y))
                                hi = m2;
                            else
                                lo = m1;
                        }
                        const double s = static_cast<double>(start[i] + (lo + hi) / 2 * (start[i + 1] - start[i]));
                        bool in = false;
                        for (const Interval& iv : cov)
                            if (s >= iv.lo - tolLen && s <= iv.hi + tolLen)
                                in = true;
                        CHECK_MSG(in, "O5 a covered point outside sourceCoverage");
                        ++nCov;
                    }
                }
            // The middle of every interval, offset by d, on the result boundary.
            offsetcheck::SourceDistance res(O.paths());
            const double d = ad + 4 * e;
            for (const Interval& iv : cov) {
                if (iv.hi - iv.lo < 1e-6)
                    continue;
                const double mid = (iv.lo + iv.hi) / 2;
                std::size_t i = 0;
                while (i + 1 < n && start[i + 1] < mid)
                    ++i;
                Path one;
                one.v.push_back(p.v[i]);
                camclip::Vertex end;
                end.p = p.v[(i + 1) % n].p;
                one.v.push_back(end);
                const double tt = static_cast<double>((mid - start[i]) / (start[i + 1] - start[i]));
                const Point a0 = refPointOn(one, 0, tt);
                const Point am = refPointOn(one, 0, std::max(0.0, tt - 1e-5)), ap = refPointOn(one, 0, std::min(1.0, tt + 1e-5));
                const double tx = ap.x - am.x, ty = ap.y - am.y, tl = std::hypot(tx, ty);
                const double side = delta > 0 ? 1.0 : -1.0;
                const Point q = mkpt(a0.x + side * d * ty / tl, a0.y - side * d * tx / tl);
                const double m = static_cast<double>(res.exact(q) / e);
                GUARANTEE("P17 O5 middle of a covered interval offset by d, from the result, eps", m, 6.0);
            }
        }
    }
    std::printf("O5: %ld Offset and %ld Join segments checked, %ld coverage points\n", nOff, nJoin, nCov);
}

// ---- O6.

void o6(Rng& rng)
{
    long n = 0;
    for (int c = 0; c < 6; ++c) {
        const Paths P = c == 0 ? genPlateWithSquareHole(10, 2)
                               : randomLoopWithHoles(rng, rng.range(6, 24), mkpt(0, 0), 6, 10, 0.3, 2);
        const Region R = regionOf(P);
        const double per = boolcheck::perimeter(R);
        const double a = rng.uniform(0.2, 1.5), b = rng.uniform(0.2, 1.5);
        Report r1, r2, r3;
        const Region A = offset(offset(R, -a, exactOpt(), &r1), -b, exactOpt(), &r2);
        const Region B = offset(R, -(a + b), exactOpt(), &r3);
        const double eps = std::max(r2.eps, r3.eps);
        const double x = offsetcheck::xorArea(A, B) / (eps * std::max(per, 1e-300));
        GUARANTEE("G9 P16 O6 xor(offset(offset(R,-a),-b), offset(R,-(a+b))) / (eps perimeter)", x, 8.0);
        // Opening inside R, closing contains R shrunk by 8 eps, the blend inside R.
        const Region open = offset(offset(R, -a, exactOpt()), a, exactOpt(), &r1);
        const Region close = offset(offset(R, a, exactOpt()), -a, exactOpt(), &r2);
        const Region blend = offset(offset(R, -(a + b), exactOpt()), b, exactOpt(), &r3);
        const double e2 = std::max(r1.eps, std::max(r2.eps, r3.eps));
        GUARANTEE("G9 P16 O6 area of opening outside R / (eps perimeter)", subtract(open, R).area() / (e2 * per), 8.0);
        GUARANTEE("G9 P16 O6 area of blend outside R / (eps perimeter)", subtract(blend, R).area() / (e2 * per), 8.0);
        CHECK_MSG(clean(r1) && clean(r2) && clean(r3), "O6 opening, closing and blend clean");
        // R shrunk by 8 eps without safeSide: a d of a few eps, where the two pieces at a concave
        // joint merge with their connector in the noding; and the closing,
        // whose shrink meets the grow's join arcs at a radius within 2 eps of d.
        Report rs;
        const Region shrunk = offset(R, -8 * e2, exactOpt(false), &rs);
        CHECK_MSG(clean(rs) && !shrunk.empty(), "O6 R shrunk by 8 eps: clean and not empty");
        CHECK_MSG(!close.empty(), "O6 closing not empty");
        GUARANTEE("G9 P16 O6 area of R shrunk by 8 eps outside closing / (eps perimeter)",
                  subtract(shrunk, close).area() / (e2 * per), 8.0);
        // G9 as containment, not as area: the closing contains R shrunk by
        // 8 eps, and the opening and the blend lie inside R grown by 8 eps.
        Report rg;
        const Region grown = offset(R, 8 * e2, exactOpt(false), &rg);
        CHECK_MSG(clean(rg), "O6 R grown by 8 eps: clean");
        GUARANTEE("G9 P16 O6 loops of R shrunk by 8 eps outside the closing", static_cast<double>(subtract(shrunk, close).size()), 0.0);
        GUARANTEE("G9 P16 O6 loops of the opening outside R grown by 8 eps", static_cast<double>(subtract(open, grown).size()), 0.0);
        GUARANTEE("G9 P16 O6 loops of the blend outside R grown by 8 eps", static_cast<double>(subtract(blend, grown).size()), 0.0);
        // Rings.
        Report rr;
        const std::vector<Region> rings = offsetRings(R, 0.3, 0.7, 30, exactOpt(), &rr);
        CHECK_MSG(!rings.empty(), "O6 rings");
        long bad = 0;
        for (std::size_t k = 0; k < rings.size(); ++k) {
            const Region D = offset(R, -(0.3 + static_cast<double>(k) * 0.7), exactOpt());
            if (!boolcheck::sameRegion(rings[k], D))
                ++bad;
        }
        const Region after = offset(R, -(0.3 + static_cast<double>(rings.size()) * 0.7), exactOpt());
        CHECK_MSG(rings.size() == 30 || after.empty(), "O6 rings stop at the first empty ring");
        GUARANTEE("P16 O6 rings that differ from the direct offset", static_cast<double>(bad), 0.0);
        // isThickerThan, erodedArea.
        const double t = rng.uniform(0.5, 6);
        const Region E = offset(R, -t / 2, OffsetOptions());
        CHECK(isThickerThan(R, t) == !E.empty());
        CHECK(erodedArea(R, t) == E.area());
        ++n;
    }
    std::printf("O6: %ld regions\n", n);
}

// ---- O7.

void o7(Rng& rng)
{
    long n = 0, diff = 0;
    for (int c = 0; c < 10; ++c) {
        const Paths P = randomLoopWithHoles(rng, rng.range(5, 30), mkpt(0, 0), 5, 10, 0.4, 2);
        const Region R = regionOf(P);
        for (double delta : {0.4, 2.5, -0.4, -2.0}) {
            OffsetOptions s;
            s.check = OffsetCheck::Samples;
            Report ra, rb;
            const Region A = offset(R, delta, s, &ra);
            const Region B = offset(R, delta, exactOpt(), &rb);
            if (!boolcheck::sameLoops(A, B))
                ++diff;
            CHECK(clean(ra) && clean(rb));
            ++n;
        }
    }
    GUARANTEE("P18 O7 Samples and Exact results that differ", static_cast<double>(diff), 0.0);
    std::printf("O7: %ld pairs, %ld differ\n", n, diff);
}

// ---- O8.

void o8()
{
    const Region R = regionOf(genPlateWithSquareHole(10, 2));
    Report rep;
    detail::setOffsetCheckFailForTest(1000);
    const Region G = offset(R, 1.5, exactOpt(), &rep);
    CHECK(rep.status == Status::Fallback && G.status() == Status::Fallback);
    const double eps = rep.eps, d = 1.5 + 4 * eps;
    CHECK(G.size() == 1);
    // Every segment tagged Generated.
    for (const Contour& c : G.contours())
        for (const auto& v : c.path.v)
            CHECK(v.tag.kind == SegKind::Generated);
    Report rs;
    const Region Sh = offset(R, -1.5, exactOpt(), &rs);
    CHECK(rs.status == Status::Fallback && Sh.empty());
    Report rr;
    const std::vector<Region> rings = offsetRings(R, 0.5, 0.5, 10, exactOpt(), &rr);
    CHECK(rings.empty() && rr.status == Status::Fallback);
    CHECK(!isThickerThan(R, 1.0));
    detail::setOffsetCheckFailForTest(-1);
    const Region ref = offsetcheck::offsetReference(R, d, 1);
    const double outside = subtract(ref, G).area();
    GUARANTEE("P19 O8 area of the reference offset outside the grow fallback", outside, 0.0);
    std::printf("O8: fallbacks checked\n");
}

// ---- O9.

void o9(Rng& rng, long count)
{
    long samples = 0, valid = 0;
    for (long c = 0; c < count; ++c) {
        const Paths P = randomLoopWithHoles(rng, rng.range(5, 25), mkpt(0, 0), 5, 10, 0.4, 2);
        const Region R = regionOf(P);
        const offsetcheck::SourceDistance sd(R.paths());
        for (double delta : {0.3, 1.7, -0.3, -1.4}) {
            Report rep;
            const Region O = offset(R, delta, exactOpt(), &rep);
            checkResult("O9", R, O, rep, delta, true, &sd);
            const offsetcheck::SourceDistance res(O.paths());
            const double e = rep.eps, d = std::fabs(delta) + 4 * e;
            const int side = delta > 0 ? 1 : -1;
            const Paths prims = offsetcheck::offsetPrimitives(R, d, side);
            // The far edge of each primitive is an elementary offset: its points at distance d
            // from their own element. Sample the primitive's boundary and keep the points at
            // distance d (within 1e-9 relative) of the source.
            for (const Path& pr : prims) {
                const std::size_t m = refSegmentCount(pr);
                for (std::size_t i = 0; i < m; ++i)
                    for (int k = 1; k < 8; ++k) {
                        const Point q = refPointOn(pr, i, k / 8.0);
                        const long double ds = sd.exact(q);
                        ++samples;
                        // A point of the border of grow(R, d) (or shrink): at distance d from the
                        // source, its nearest point inside an element (P11).
                        if (!(std::fabs(static_cast<double>(ds) - d) <= 0.5 * e))
                            continue;
                        ++valid;
                        const double m2 = static_cast<double>(res.exact(q) / e);
                        GUARANTEE("P11 O9 valid elementary offset point from the result boundary, eps", m2, 6.0);
                    }
            }
        }
    }
    std::printf("O9: %ld samples, %ld valid points checked\n", samples, valid);
}

// ---- O10.

// A closed path of one vertex at (x, y) per pair, with bulges.
Path loopOf(std::initializer_list<std::pair<Point, double>> v)
{
    Path p;
    p.closed = true;
    for (const auto& q : v) {
        camclip::Vertex x;
        x.p = q.first;
        x.bulge = q.second;
        p.v.push_back(x);
    }
    return p;
}

void o10(Rng& rng, long count)
{
    std::vector<std::pair<std::string, Paths>> cat;
    cat.push_back({"circle", {genCircle(mkpt(0.5, 0.25), 3)}});
    cat.push_back({"rounded rectangle", {genRoundedRect(mkpt(0, 0), 5, 3, 1)}});
    cat.push_back({"plate with hole", genPlateWithSquareHole(6, 2)});
    cat.push_back({"D shape", {genDShape(mkpt(0, 0), 4, 1)}});
    cat.push_back({"lens", {genLens(mkpt(0, 0), 4, 3)}});
    cat.push_back({"touching discs", genKissingCircles(mkpt(0, 0), 2, 3)});
    cat.push_back({"ring", {genCircle(mkpt(0, 0), 6), reversedCopy(genCircle(mkpt(0, 0), 3))}});
    cat.push_back({"touching hole", genPlateWithTouchingHole(5, 2)});
    cat.push_back({"touching squares", genTouchingSquares(4, 1)});
    // More rows of the catalogue.
    cat.push_back({"three mutually tangent circles", genThreeKissingCircles(1.0, 0.47718161622167538, 1.4650820941730223)});
    cat.push_back({"three mutually tangent circles 2", genThreeKissingCircles(2.0, 1.0, 3.0)});
    cat.push_back({"kissing radius ratio 1e6", genKissingCircles(mkpt(0, 0), 2, 2e-6)});
    cat.push_back({"kissing radius ratio 1e3", genKissingCircles(mkpt(0, 0), 2e-3, 2)});
    cat.push_back({"touching hole radius ratio 1e6", genPlateWithTouchingHole(3, 3e-6)});
    cat.push_back({"tangent circle family", genTangentCircles(5, mkpt(0, 0), 0.5, 1.6)});
    cat.push_back({"concentric circle family", genConcentricCircles(5, mkpt(0.25, 0), 0.5, 0.75)});
    {
        Path flat = genFlatArc(1e4, 1e-3);   // radius 1e4, sagitta 1e-3, closed by its chord
        flat.closed = true;
        cat.push_back({"arc of radius 1e4 and sagitta 1e-3", {flat}});
    }
    {
        // Caps of radius Rmax / 2, Rmax and 2 Rmax over a chord of 10 (Rmax = 2^44 eps, design
        // 4.1; the last is chorded by makeRegion and counted).
        const double Rmax = std::ldexp(tolerance(Box{-5, -1, 5, 1}), 44);
        for (const double f : {0.5, 1.0, 2.0}) {
            const double R = f * Rmax, h = 5.0, sag = R - std::sqrt(R * R - h * h);
            cat.push_back({"cap of radius " + std::to_string(f) + " Rmax", {loopOf({{mkpt(-h, 0), 0.0}, {mkpt(h, 0), sag / h}})}});
        }
    }
    // An arc in the centre form of CAM programs, its two radii 1e-6 apart.
    cat.push_back({"centre form radii 1e-6 apart",
                   {loopOf({{mkpt(2, 0), bulgeOfCentre(mkpt(2, 0), mkpt(-2, 1e-6), mkpt(0, 0), false)}, {mkpt(-2, 1e-6), 0.0}})}});
    const std::size_t fixed = cat.size();
    for (long i = 0; i < count; ++i)
        cat.push_back({"star", {randomStarLoop(rng, rng.range(5, 30), mkpt(0, 0), 3, 8, 0.4)}});
    long n = 0, g14 = 0, g14bad = 0;
    for (std::size_t ci = 0; ci < cat.size(); ++ci) {
        const auto& c = cat[ci];
        // The catalogue at every scale of g_scales, the random stars at 1.
        const std::vector<int> scales = ci < fixed ? g_scales : std::vector<int>{0};
        for (int o = 0; o < 8; ++o)
            for (double delta : {0.2, 1.0, 4.0, -0.2, -0.9, -2.0}) {
                Region at1;
                bool have1 = false;
                for (const int k : scales) {
                    const Region R = regionOf(orientScale(c.second, o, k));
                    Report rep;
                    const double dk = std::ldexp(delta, k);
                    const Region O = offset(R, dk, exactOpt(), &rep);
                    checkResult("O10 " + c.first + " (orientation " + std::to_string(o) + ", 2^" + std::to_string(k) + ")", R,
                                O, rep, dk, true);
                    ++n;
                    if (k == 0) {
                        at1 = O;
                        have1 = true;
                    }
                }
                // G14: the result at 2^k is the result at 1 scaled, bit for bit.
                if (have1)
                    for (const int k : scales) {
                        if (k == 0)
                            continue;
                        const Region Rk = regionOf(orientScale(c.second, o, k));
                        const Region Ok = offset(Rk, std::ldexp(delta, k), exactOpt());
                        ++g14;
                        if (!boolcheck::sameLoops(Ok, scaledRegion(at1, k))) {
                            ++g14bad;
                            if (g14bad <= 10)
                                std::printf("G14 differs: %s orientation %d 2^%d delta %g\n", c.first.c_str(), o, k, delta);
                        }
                    }
            }
    }
    CHECK_MSG(g14bad == 0, "O10 G14 scaling bit for bit");
    GUARANTEE("G14 O10 catalogue results not scaled bit for bit", static_cast<double>(g14bad), 0.0);
    std::printf("O10: %ld catalogue offsets (%zu shapes, 8 orientations, %zu scales; %ld stars at 1), G14 %ld pairs\n", n,
                fixed, g_scales.size(), count, g14);
}

// ---- O11.

void o11()
{
    const Region R = regionOf({genRect(0, 0, 4, 4)});
    long n = 0;
    // Miter: the corners of the square grown by 1 at (-d, -d) ...
    {
        OffsetOptions o = exactOpt();
        o.join = JoinType::Miter;
        Report rep;
        const Region O = offset(R, 1.0, o, &rep);
        CHECK(rep.status == Status::Ok && O.size() == 1);
        const double d = 1.0 + 4 * rep.eps;
        const Box b = O.bounds();
        CHECK_NEAR(b.xmin, -d, 8 * rep.eps);
        CHECK_NEAR(b.xmax, 4 + d, 8 * rep.eps);
        CHECK_NEAR(O.area(), (4 + 2 * d) * (4 + 2 * d), 1e-9);
        ++n;
        // A miter corner is farther than d: P4 and the lower bound of P9 only.
        {
            const long f0 = g4.faults();
            boolcheck::checkStructure(O, rep.eps, g4);
            CHECK_MSG(g4.faults() == f0 && clean(rep), "O11 miter: P4 and policy");
            offsetcheck::SourceDistance sd(R.paths());
            offsetcheck::P9Stats st;
            offsetcheck::p9(O, sd, 1.0, rep.eps, 0.0, 1e300, st);
            GUARANTEE_AT_LEAST("G4 O11 miter square (distance - |delta|) / eps", st.worstLo, 0.0);
        }
    }
    // Square: the corner cut at distance d from the vertex along the bisector.
    {
        OffsetOptions o = exactOpt();
        o.join = JoinType::Square;
        Report rep;
        const Region O = offset(R, 1.0, o, &rep);
        CHECK(O.size() == 1);
        const double d = 1.0;
        const double k = d * std::tan(static_cast<double>(kPi) / 8);
        // Area: the miter square minus four corner triangles of legs (d - k).
        const double want = (4 + 2 * d) * (4 + 2 * d) - 2 * (d - k) * (d - k);
        CHECK_NEAR(O.area(), want, 1e-6);
        ++n;
    }
    // Miter limit: a sharp triangle corner is squared when 1 / cos(turn / 2) exceeds the limit.
    {
        const Region T = regionOf({genPolygon({mkpt(0, 0), mkpt(10, 0), mkpt(10, 1)})});
        OffsetOptions o = exactOpt();
        o.join = JoinType::Miter;
        o.miterLimit = 2.0;
        Report rep;
        const Region O = offset(T, 0.5, o, &rep);
        const Box b = O.bounds();
        CHECK_MSG(b.xmin > -0.5 * 2.0 - 1e-9, "O11 the miter limit holds the tip");
        // Never closer than |delta|.
        offsetcheck::SourceDistance sd(T.paths());
        offsetcheck::P9Stats st;
        offsetcheck::p9(O, sd, 0.5, rep.eps, 0.0, 1e300, st);
        GUARANTEE_AT_LEAST("G4 O11 miter (distance - |delta|) / eps", st.worstLo, 0.0);
        ++n;
    }
    // Shrink with miter on a reflex corner: an L shape.
    {
        const Region L = regionOf({genPolygon({mkpt(0, 0), mkpt(6, 0), mkpt(6, 2), mkpt(2, 2), mkpt(2, 6), mkpt(0, 6)})});
        OffsetOptions o = exactOpt();
        o.join = JoinType::Miter;
        Report rep;
        const Region O = offset(L, -0.5, o, &rep);
        offsetcheck::SourceDistance sd(L.paths());
        offsetcheck::P9Stats st;
        offsetcheck::p9(O, sd, -0.5, rep.eps, 0.0, 1e300, st);
        GUARANTEE_AT_LEAST("G4 O11 miter shrink (distance - |delta|) / eps", st.worstLo, 0.0);
        CHECK_NEAR(O.area(), 5.0 * 1.0 + 1.0 * 4.0, 1e-6);
        ++n;
    }
    std::printf("O11: %ld miter and square cases\n", n);
}

// ---- O12.

void o12()
{
    const Region R = regionOf({genRect(0, 0, 4, 4)});
    for (double bad : {std::nan(""), static_cast<double>(INFINITY), -static_cast<double>(INFINITY)}) {
        Report rep;
        const Region O = offset(R, bad, OffsetOptions(), &rep);
        CHECK(rep.status == Status::InvalidInput && O.empty() && O.status() == Status::InvalidInput);
    }
    {
        OffsetOptions o;
        o.eps = std::nan("");
        Report rep;
        CHECK(offset(R, 1.0, o, &rep).empty() && rep.status == Status::InvalidInput);
        o = OffsetOptions();
        o.miterLimit = 0.5;
        CHECK(offset(R, 1.0, o, &rep).empty() && rep.status == Status::InvalidInput);
    }
    {
        Report rep;
        CHECK(offset(Region(), 1.0, OffsetOptions(), &rep).empty() && rep.status == Status::Ok);
        // delta = 0, and |delta| up to 3 eps without safeSide: the region unchanged (it keeps G4 to
        // G6 there); with safeSide every delta other than 0 is offset at |delta| + 4 eps, since the
        // region itself would be closer than |delta| to its own boundary.
        Region O = offset(R, 0.0, OffsetOptions(), &rep);
        CHECK(boolcheck::sameLoops(O, R) && rep.status == Status::Ok);
        const double e = detail::offsetEps(R, 0.0, Options());
        O = offset(R, 2.5 * e, exactOpt(false), &rep);
        CHECK(boolcheck::sameLoops(O, R) && rep.status == Status::Ok);
        O = offset(R, 1e-12, exactOpt(true), &rep);
        CHECK_MSG(!boolcheck::sameLoops(O, R), "O12 a grow by 1e-12 with safeSide is made");
        checkResult("O12 square grown by 1e-12 with safeSide", R, O, rep, 1e-12, true);
    }
    // Distances of a few eps, both ways, with and without safeSide, on shapes with lines, arcs,
    // convex and concave vertices and a hole, in two orientations.
    long n = 0;
    {
        Path star = genRegularPolygon(7, mkpt(0, 0), 3.0, 0.1);
        for (std::size_t i = 0; i < star.v.size(); i += 2)
            star.v[i].bulge = 0.3;
        const Paths shapes[] = {{genRect(0, 0, 4, 4)}, {genCircle(mkpt(1, 2), 1.5)}, {genSlot(mkpt(0, 0), 5, 1)},
                                {genRect(-3, -3, 3, 3), genCircle(mkpt(0.5, 0), 1)}, {star}};
        for (const Paths& sh : shapes)
            for (int o = 0; o < 2; ++o) {
                const Region R2 = regionOf(orient8(sh, 3 * o));
                const double e2 = detail::offsetEps(R2, 0.0, Options());
                for (const double k : {0.25, 1.0, 2.0, 3.0, 3.5, 3.99, 4.0, 5.0})
                    for (const double sg : {1.0, -1.0})
                        for (const bool safe : {true, false}) {
                            Report rep;
                            const double delta = sg * k * e2;
                            const Region O = offset(R2, delta, exactOpt(safe), &rep);
                            checkResult("O12 offset by a few eps", R2, O, rep, delta, safe);
                            ++n;
                        }
            }
    }
    std::printf("O12: refused input checked; %ld offsets by a few eps\n", n);
}

} // namespace

// ---- O13.

// The run reduction of step 2 (the covered runs replaced by chords and by detours over the
// source) does not change the set: on jittered outlines of the kind of the synthetic
// outline, each offset with the reduction on and off is checked (P4, P9, the policy), and
// the two results differ by less than the band of P9 (both boundaries lie within 6 eps beyond
// |delta|, so their xor lies in that band: under 6 eps times the perimeter).
// With `full` (t_offset_long) also the synthetic outline itself (18,688 vertices) at 0.5, 3, 25
// and 76 mm, outside and inside; at 25 and 76 mm the reduced result alone (P4, P9, the policy).
void o13(bool full)
{
    long n = 0, detours = 0, chords = 0;
    for (const std::uint64_t seed : {5ULL, 77ULL}) {
        for (const int verts : {1500, 4000, 18688}) {
            if (verts == 18688 && (!full || seed != 5ULL))
                continue;
            const Region R = regionOf(Paths{genDigitisedOutline(seed, verts)});
            const offsetcheck::SourceDistance sd(R.paths());
            const std::vector<double> deltas = verts == 18688 ? std::vector<double>{0.5, 3.0, 25.0, 76.0, -0.5, -3.0, -25.0, -76.0}
                                                              : std::vector<double>{0.5, 3.0, -0.5, -3.0};
            for (const double delta : deltas) {
                Report on, off;
                const Region A = offset(R, delta, exactOpt(), &on);
                detours += detail::lastOffsetStats().raw.detours;
                chords += detail::lastOffsetStats().raw.runChords;
                if (std::fabs(delta) > 3.0) {
                    // Without the reduction the raw curve of the outline at 25 and 76 mm keeps
                    // every element and its noding takes hours: the reduced result is checked.
                    checkResult("O13 reduced", R, A, on, delta, true, &sd);
                    ++n;
                    continue;
                }
                detail::setOffsetRunReductionForTest(false);
                const Region B = offset(R, delta, exactOpt(), &off);
                detail::setOffsetRunReductionForTest(true);
                CHECK_MSG(detail::lastOffsetStats().raw.detours == 0 && detail::lastOffsetStats().raw.runChords == 0,
                          "O13 reduction off: no detour, no chord");
                checkResult("O13 reduced", R, A, on, delta, true, &sd);
                checkResult("O13 not reduced", R, B, off, delta, true, &sd);
                const double per = std::max(boolcheck::perimeter(A), boolcheck::perimeter(B));
                const double e = std::max(on.eps, off.eps);
                GUARANTEE("O13 xor(reduced, not reduced) / (eps perimeter)",
                          offsetcheck::xorArea(A, B) / (e * std::max(per, 1e-300)), 6.0);
                ++n;
            }
        }
    }
    CHECK_MSG(detours > 0 && chords > 0, "O13 the detours and the chords of step 2 ran");
    std::printf("O13: %ld offsets (with and without the reduction up to 3), %ld detours, %ld chords\n", n, detours, chords);
}

// ---- O14.

// The verifier's cases:
//   a. a raw loop below the floor of the domain (a hole that closes to under 2^-250, a circle shrunk
//      nearly to nothing at 2^-245): the region is in the domain, so the offset is too (options.h),
//      and the result is checked like any other;
//   b. a circle shrunk to an offset radius within a few eps of 0, on either side: empty, clean
//      (P10);
//   c. the crescent between internally tangent circles of radii 5 (1 + 1e-9) and 5, about 2.7 eps
//      thick, shrunk by 0.5 to 4.9: empty, clean.
void o14(Rng& rng)
{
    long n = 0;
    // a.
    for (const int k : {-249, -247, -245, -240, -230, -200}) {
        const Region R = regionOf({scalePow2(genRect(-5, -5, 5, 5), k), scalePow2(reversedCopy(genCircle(mkpt(0, 0), 1)), k)});
        for (const double f : {0.9, 0.99, 0.999, 0.9999, 0.99999}) {
            const double delta = std::ldexp(f, k);
            Report rep;
            const Region O = offset(R, delta, exactOpt(), &rep);
            CHECK_MSG(rep.status != Status::InvalidInput, "O14a plate grown at 2^" + std::to_string(k) + ": InvalidInput");
            checkResult("O14a plate grown at 2^" + std::to_string(k), R, O, rep, delta, true);
            CHECK_MSG(O.size() >= 1, "O14a a grow is not empty");
            ++n;
        }
        const Region C = regionOf({scalePow2(genCircle(mkpt(0, 0), 1), k)});
        for (const double f : {0.9, 0.999, 0.99999}) {
            const double delta = -std::ldexp(f, k);
            Report rep;
            const Region O = offset(C, delta, exactOpt(), &rep);
            CHECK_MSG(rep.status != Status::InvalidInput, "O14a circle shrunk at 2^" + std::to_string(k) + ": InvalidInput");
            checkResult("O14a circle shrunk at 2^" + std::to_string(k), C, O, rep, delta, true);
            ++n;
        }
    }
    // b.
    long bad = 0;
    {
        const Region C = regionOf({genCircle(mkpt(3, 1), 2)});
        for (const double delta : {-0x1.ffffffd8p+0, -0x1.ffffffe8p+0}) {
            for (const bool safe : {true, false}) {
                Report rep;
                const Region O = offset(C, delta, exactOpt(safe), &rep);
                if (!clean(rep))
                    ++bad;
                checkResult("O14b circle shrunk to a radius near 0", C, O, rep, delta, safe);
                ++n;
            }
        }
        const Region D = regionOf({genCircle(mkpt(0x1.9ef2cf9c0bac8p+2, 0x1.1bcf8a950bdp+2), 0x1.1c4d357529cffp-1)});
        Report rep;
        const Region O = offset(D, -0x1.1c4d35636736fp-1, exactOpt(), &rep);
        if (!clean(rep))
            ++bad;
        checkResult("O14b circle of the verification", D, O, rep, -0x1.1c4d35636736fp-1, true);
        ++n;
    }
    for (int i = 0; i < 200; ++i) {
        const Point c = mkpt(rng.uniform(-10, 10), rng.uniform(-10, 10));
        const double r = rng.uniform(0.1, 20);
        const Region C = regionOf({genCircle(c, r)});
        const bool safe = rng.range(0, 1) == 1;
        Report probe;
        offset(C, -r / 2, exactOpt(safe), &probe);
        const double e = probe.eps;
        const double bias = safe ? 4.0 * e : 0.0;
        // The offset radius r - |delta| - bias is k eps, k in [-10, 4].
        const double delta = -(r - bias - rng.uniform(-10.0, 4.0) * e);
        Report rep;
        const Region O = offset(C, delta, exactOpt(safe), &rep);
        if (!clean(rep))
            ++bad;
        checkResult("O14b random circle shrunk to a radius near 0", C, O, rep, delta, safe);
        ++n;
    }
    GUARANTEE("O14b circles shrunk to a radius near 0: reports not clean", static_cast<double>(bad), 0.0);
    // c.
    {
        const double q = 1e-9, r = 5;
        Report cr;
        const Region cres = subtract(regionOf({genCircle(mkpt(0, 0), r * (1 + q))}), regionOf({genCircle(mkpt(-r * q, 0), r)}),
                                     Options(), &cr);
        CHECK_MSG(cr.status == Status::Ok && !cres.empty(), "O14c the crescent");
        long cbad = 0;
        for (const double d : {0.5, 1.0, 2.0, 3.0, 4.0, 4.9}) {
            for (const bool safe : {true, false}) {
                Report rep;
                const Region O = offset(cres, -d, exactOpt(safe), &rep);
                if (!clean(rep))
                    ++cbad;
                checkResult("O14c crescent shrunk", cres, O, rep, -d, safe);
                CHECK_MSG(O.empty(), "O14c the crescent shrunk is empty");
                ++n;
            }
        }
        GUARANTEE("O14c crescent shrunk: reports not clean", static_cast<double>(cbad), 0.0);
    }
    std::printf("O14: %ld offsets (domain floor, radius near 0, crescent)\n", n);
}

// ---- O15.

// The paths turned by a about the origin and moved by t (each point rounded once), as a region of
// arbitrary orientation: the 8 exact orientations keep tangent points and cusps on stored vertices
// with exact tangents, an arbitrary turn does not.
Paths turned(const Paths& P, double a, Point t)
{
    Paths Q = P;
    const double c = std::cos(a), s = std::sin(a);
    for (Path& p : Q)
        for (camclip::Vertex& v : p.v)
            v.p = mkpt(c * v.p.x - s * v.p.y + t.x, s * v.p.x + c * v.p.y + t.y);
    return Q;
}

// The xor of a result with offsetReference (P12), in eps times the perimeter of the reference.
double p12(const Region& R, const Region& O, const Report& rep, double delta, bool safe)
{
    // The distance used (Report::bias: 4 eps with safeSide; 0, or eps after the second pass,
    // without).
    const double d = std::fabs(delta) + (safe ? 4.0 * rep.eps : rep.bias);
    const Region ref = offsetcheck::offsetReference(R, d, delta > 0 ? 1 : -1);
    const double per = std::max(boolcheck::perimeter(ref), boolcheck::perimeter(O));
    return offsetcheck::xorArea(O, ref) / (rep.eps * std::max(per, 1e-300));
}

// Tangent and cusp configurations at arbitrary turns ("three mutually tangent curves", "a line
// tangent to an arc", "a hole touching its outer loop"):
//   a. the verifier's cases, exactly: three mutually tangent circles shrunk by 0.879 must keep the
//      disc of radius 0.121 (two loops); a cusp shape at a turn of 2.287 grown at ten distances;
//      the crescent of a plate and a touching hole turned by 2.541 shrunk past its collapse
//      (empty); and the turned kissing circles, whose shrink has a strut 1.503 eps inside d;
//   b. random turns and translations: three mutually tangent circles of random radii shrunk by
//      random distances (one loop per circle of radius above the distance); the three cusp shapes
//      grown and shrunk; plates with a touching hole shrunk past their collapse (empty).
// Every result: P4, P9, the policy; the cases of a also P12 against offsetReference.
void o15(Rng& rng, long count)
{
    long n = 0, loopsWrong = 0;
    double worstXor = 0.0;
    auto run = [&](const std::string& name, const Region& R, double delta, bool safe, bool reference) {
        Report rep;
        const Region O = offset(R, delta, exactOpt(safe), &rep);
        checkResult(name, R, O, rep, delta, safe);
        if (reference) {
            const double x = p12(R, O, rep, delta, safe);
            worstXor = std::max(worstXor, x);
            GUARANTEE("P12 O15 xor with offsetReference / (eps perimeter)", x, 8.0);
        }
        ++n;
        return O;
    };
    // a.
    {
        const Region R = regionOf(genThreeKissingCircles(1.0, 0.47718161622167538, 1.4650820941730223));
        for (const bool safe : {true, false}) {
            const Region O = run("O15a three tangent circles shrunk by 0.879", R, -0.87904925650381338, safe, true);
            CHECK_MSG(O.size() == 2, "O15a three tangent circles shrunk by 0.879: two loops");
            CHECK_MSG(locate(O, mkpt(-0.0945252150112192, -0.0580802684595716), 0.0) == Location::Inside,
                      "O15a the disc of radius 0.121 is kept");
        }
    }
    {
        Path p = genPolygon({mkpt(-43.565968463576638, -46.22916884660539), mkpt(-44.879251258652332, -44.720762966161345),
                             mkpt(-46.192534053728025, -43.212357085717301), mkpt(-43.929925233061958, -41.242432893103761),
                             mkpt(-41.303359642910571, -44.25924465399185)});
        p.v[0].bulge = 1.0;
        p.v[1].bulge = 1.0;
        const Region R = regionOf({p});
        for (const double d : {1e-6, 3.0e-4, 0.01, 0.1, 0.2, 0.5, 0.99, 1.0, 2.43, 5.0})
            for (const bool safe : {true, false}) {
                const Region O = run("O15a cusp shape grown", R, d, safe, d >= 0.01);
                CHECK_MSG(O.status() != Status::Fallback, "O15a cusp shape grown: no Fallback");
            }
        run("O15a cusp shape shrunk", R, -0.1, true, true);
    }
    {
        const Region R = regionOf(turned(genPlateWithTouchingHole(3.0, 2.5215212735720329), 2.5411771354403805,
                                         mkpt(-22.501020783625989, -57.611862489284874)));
        for (const double d : {0.4785, 0.5, 0.7, 1.0, 2.0, 2.9, 3.1})
            for (const bool safe : {true, false}) {
                const Region O = run("O15a turned crescent shrunk past its collapse", R, -d, safe, false);
                CHECK_MSG(O.empty(), "O15a turned crescent shrunk past its collapse: empty");
            }
    }
    {
        const Region R = regionOf(turned(genThreeKissingCircles(1.0, 1.3919340485317122, 1.1208225646429786), 1.1950638472017889,
                                         mkpt(49.470251897117123, -58.211241098051538)));
        const Region O = run("O15a turned tangent circles shrunk by 0.641", R, -0.64129750688815146, false, true);
        CHECK_MSG(O.size() == 3, "O15a turned tangent circles shrunk by 0.641: three loops");
    }
    // b.
    for (long c = 0; c < 8 * count; ++c) {
        const double a = rng.uniform(0, 6.283185307179586);
        const Point t = mkpt(rng.uniform(-100, 100), rng.uniform(-100, 100));
        // Three mutually tangent circles.
        {
            const double rs[3] = {1.0, rng.uniform(0.2, 3), rng.uniform(0.2, 3)};
            const Region R = regionOf(turned(genThreeKissingCircles(rs[0], rs[1], rs[2]), a, t));
            const double rmax = std::max(rs[0], std::max(rs[1], rs[2]));
            for (const double frac : {0.3, 0.6, 0.9}) {
                const double d = frac * rmax;
                const bool safe = rng.range(0, 1) == 1;
                long expect = 0;
                bool near = false;
                for (const double r : rs) {
                    expect += r > d ? 1 : 0;
                    near = near || std::fabs(r - d) < 1e-6;
                }
                const Region O = run("O15b turned tangent circles shrunk", R, -d, safe, false);
                if (!near && static_cast<long>(O.size()) != expect) {
                    ++loopsWrong;
                    CHECK_MSG(false, "O15b turned tangent circles shrunk: one loop per circle of radius above d");
                }
            }
            run("O15b turned tangent circles grown", R, rng.uniform(0.01, 2.0), rng.range(0, 1) == 1, false);
        }
        // The cusp shapes: two bites (three cusps), one bite at a corner, a line tangent to an arc.
        for (int shape = 0; shape < 3; ++shape) {
            Path p = shape < 2 ? genPolygon({mkpt(-2, 0), mkpt(0, 0), mkpt(2, 0), mkpt(2, -3), mkpt(-2, -3)})
                               : genPolygon({mkpt(0, 0), mkpt(2, 0), mkpt(4, 0), mkpt(4, -2), mkpt(0, -2)});
            p.v[0].bulge = 1.0;
            if (shape == 0)
                p.v[1].bulge = 1.0;
            if (shape == 2)
                p.v[1].bulge = -1.0;
            const Region R = regionOf(turned({p}, a, t));
            run("O15b turned cusp shape grown", R, rng.uniform(1e-4, 3.0), rng.range(0, 1) == 1, false);
            run("O15b turned cusp shape shrunk", R, -rng.uniform(1e-4, 0.9), rng.range(0, 1) == 1, false);
        }
        // A plate with a touching hole, shrunk past its collapse (the crescent's thickness is
        // 2 (3 - h) at most).
        {
            const double h = rng.uniform(0.5, 2.99);
            const Region R = regionOf(turned(genPlateWithTouchingHole(3.0, h), a, t));
            const double d = (3.0 - h) * rng.uniform(1.001, 3.0);
            const Region O = run("O15b turned crescent shrunk past its collapse", R, -d, rng.range(0, 1) == 1, false);
            CHECK_MSG(O.empty(), "O15b turned crescent shrunk past its collapse: empty");
        }
    }
    GUARANTEE("O15 turned tangent circles shrunk with the wrong number of loops", static_cast<double>(loopsWrong), 0.0);
    std::printf("O15: %ld offsets of tangent and cusp configurations at arbitrary turns, worst P12 xor %.3f eps perimeter\n", n,
                worstXor);
}

// ---- O16.

// The coverage test of the run reduction (detail::partWithin): it
// may answer false for a part within lim of the source segment, never true for one that is not.
//   a. the case that found it: a line whose ends and middle are within lim of an arc of radius 1
//      and whose foot on the arc's centre is not (lim 0.5; the point (0.3, 0) is 0.7 from it);
//   b. random arcs and lines as source segments, random parts (lines and arcs up to a quarter
//      turn) near them: each part the test accepts is sampled at 257 points and every sample
//      must be within lim (the worst sample distance - lim is reported, bound < 0).
void o16(Rng& rng, long count)
{
    using detail::distPointSeg;
    using detail::partWithin;
    using detail::Seg;
    // a.
    {
        Seg s;   // the right half of the unit circle, counter-clockwise
        s.a = mkpt(0, -1);
        s.b = mkpt(0, 1);
        s.bulge = 1.0;
        Seg part;
        part.a = mkpt(0.3, -0.45);
        part.b = mkpt(0.3, 1.3);
        CHECK_MSG(!partWithin(s, part, 0.5), "O16a a line through the hole of the arc's neighbourhood is not within");
        Seg near;
        near.a = mkpt(0.9, -0.2);
        near.b = mkpt(0.95, 0.3);
        CHECK_MSG(partWithin(s, near, 0.5), "O16a a short line along the arc is within");
    }
    // b.
    long accepted = 0, tried = 0;
    double worst = -1e300;
    for (long i = 0; i < 400 * count; ++i) {
        Seg s;
        s.a = mkpt(rng.uniform(-1, 1), rng.uniform(-1, 1));
        s.b = mkpt(rng.uniform(-1, 1), rng.uniform(-1, 1));
        s.bulge = rng.range(0, 3) == 0 ? 0.0 : rng.uniform(-3, 3);
        const double lim = rng.uniform(0.05, 1.5);
        Seg part;
        part.a = mkpt(rng.uniform(-2, 2), rng.uniform(-2, 2));
        part.b = mkpt(part.a.x + rng.uniform(-2, 2), part.a.y + rng.uniform(-2, 2));
        part.bulge = rng.range(0, 1) == 0 ? 0.0 : rng.uniform(-0.41, 0.41);
        ++tried;
        if (!partWithin(s, part, lim))
            continue;
        ++accepted;
        for (int j = 0; j <= 256; ++j) {
            const Point p = detail::pointOnSeg(part.a, part.b, part.bulge, j / 256.0);
            worst = std::max(worst, distPointSeg(s.a, s.b, s.bulge, p) - lim);
        }
    }
    CHECK_MSG(accepted > 0, "O16b some parts accepted");
    GUARANTEE("O16 coverage test: sample distance - lim of an accepted part (must be < 0)", worst, -1e-12);
    std::printf("O16: coverage test, %ld of %ld random parts accepted, worst sample distance - lim %.3g\n", accepted, tried,
                worst);
}

// ---- O17.

// Contacts between offset pieces: holes formed by externally tangent discs
// in a plate, and chains of tangent discs as holes or islands, at arbitrary turns, positions and
// scales, grown and shrunk with and without safeSide. At the point of contact the join about the
// contact vertex touches the offset of the disc's arc, and the noding merges the border piece onto
// the join over a stretch where the join is a few eps inside the covered ground.
//   a. the verifier's cases, exactly: a hole of two discs (two configurations) and a hole of a
//      chain of four discs, each easily lost or partly filled; each under Exact, Samples and None,
//      with its loop count;
//   b. random members of the same families (the generators of the verifier's probes 36, 40
//      and 42): every result through P4, P9, G6 as sets and the policy.

// p turned by a about the origin, moved by t, then scaled by 2^k (the order of the probes).
Path turnedScaled(const Path& p, double a, Point t, int k)
{
    Path q = p;
    const double c = std::cos(a), s = std::sin(a);
    for (camclip::Vertex& v : q.v) {
        const double x = v.p.x, y = v.p.y;
        v.p = mkpt(std::ldexp(c * x - s * y + t.x, k), std::ldexp(s * x + c * y + t.y, k));
    }
    return q;
}

// A plate minus the union of the discs (centres c, radii r), all turned and scaled; or the union
// itself (islands). The plate is the box of the discs grown by 2^k, or the square of half side 6
// before the turn when square is set.
Region discsRegion(const std::vector<Point>& c, const std::vector<double>& r, double a, Point t, int k, bool holes,
                   bool square)
{
    Region discs = regionOf({turnedScaled(genCircle(c[0], r[0]), a, t, k)});
    for (std::size_t i = 1; i < c.size(); ++i)
        discs = unite(discs, regionOf({turnedScaled(genCircle(c[i], r[i]), a, t, k)}));
    if (!holes)
        return discs;
    if (square)
        return subtract(regionOf({turnedScaled(genRect(-6, -6, 6, 6), a, t, k)}), discs);
    const Box b = discs.bounds();
    const double m = std::ldexp(1.0, k);
    return subtract(regionOf({genRect(b.xmin - m, b.ymin - m, b.xmax + m, b.ymax + m)}), discs);
}

void o17(Rng& rng, long count)
{
    long n = 0;
    double worstXor = 0.0;
    auto run = [&](const std::string& name, const Region& R, double delta, bool safe, OffsetCheck check, bool reference) {
        OffsetOptions o = exactOpt(safe);
        o.check = check;
        Report rep;
        const Region O = offset(R, delta, o, &rep);
        checkResult(name, R, O, rep, delta, safe);
        if (reference) {
            const double x = p12(R, O, rep, delta, safe);
            worstXor = std::max(worstXor, x);
            GUARANTEE("P12 O17 xor with offsetReference / (eps perimeter)", x, 8.0);
        }
        ++n;
        return O;
    };
    // a.
    struct Pair {
        double ra, rb, a, tx, ty;
        int k;
        double delta;
    };
    const Pair pairs[2] = {
        {1.3088818047548787, 0.92388137510715129, 2.9105611539558729, 4.4316859233152144, -0.14104918649436371, -2,
         0.16167924064375147},
        {1.2730938781878645, 1.350087550970096, 0.020138845648002623, -4.3279231876965376, -1.5333885340196609, 0,
         1.0820548755795498}};
    for (int i = 0; i < 2; ++i) {
        const Pair& P = pairs[i];
        const Region R = discsRegion({mkpt(-P.ra, 0), mkpt(P.rb, 0)}, {P.ra, P.rb}, P.a, mkpt(P.tx, P.ty), P.k, true, true);
        CHECK_MSG(R.size() == 2, "O17a two touching discs: a plate with one hole");
        for (const OffsetCheck ck : {OffsetCheck::Exact, OffsetCheck::Samples, OffsetCheck::None})
            for (const bool safe : {false, true}) {
                const std::string name = "O17a two touching disc holes grown, case " + std::to_string(i);
                const Region O = run(name, R, P.delta, safe, ck, ck == OffsetCheck::Exact);
                CHECK_MSG(O.size() == 3, name + ": the plate and one hole per disc");
            }
    }
    {
        const std::vector<Point> c = {mkpt(0, 0), mkpt(-0.36806929878676148, 1.1004203560373711),
                                      mkpt(1.2290261235395721, 0.078699168838436862),
                                      mkpt(2.2132453579725602, -2.1181793469224246)};
        const std::vector<double> r = {0.61663215677237715, 0.54371260608510763, 1.3522378079254829, 1.0550350711722531};
        const Region R = discsRegion(c, r, 2.3483556605567659, mkpt(-25.240074420668265, -5.3853387023792649), -2, true, false);
        for (const OffsetCheck ck : {OffsetCheck::Exact, OffsetCheck::Samples, OffsetCheck::None}) {
            const double delta = 0.054561529883882603;
            const Region O = run("O17a chain of four tangent disc holes grown", R, delta, false, ck, ck == OffsetCheck::Exact);
            const Region ref = offsetcheck::offsetReference(R, delta, 1);
            CHECK_MSG(O.size() == ref.size(), "O17a chain of four tangent disc holes grown: the loops of the reference");
        }
    }
    // b.
    for (long it = 0; it < 6 * count; ++it) {
        const double a = rng.uniform(0, 6.283185307179586);
        const double tx0 = rng.uniform(-30, 30), ty0 = rng.uniform(-30, 30);
        const Point t = mkpt(tx0, ty0);
        const int k = rng.range(-3, 3);
        const double sc = std::ldexp(1.0, k);
        // Two touching disc holes in a square plate (probes 36 and 42, family 0).
        {
            const double ra = rng.uniform(0.3, 1.5), rb = rng.uniform(0.3, 1.5);
            const double tx = rng.uniform(-5, 5), ty = rng.uniform(-5, 5);
            const Region R = discsRegion({mkpt(-ra, 0), mkpt(rb, 0)}, {ra, rb}, a, mkpt(tx, ty), k, true, true);
            for (int j = 0; j < 2; ++j) {
                const double d = rng.uniform(0.02, 1.2) * std::max(ra, rb) * sc;
                const bool safe = rng.coin();
                run("O17b two touching disc holes", R, j == 0 ? d : -0.3 * d, safe, OffsetCheck::Exact, false);
            }
        }
        // A chain of tangent discs, as holes or islands (probe 40).
        {
            const int m = rng.range(2, 5);
            std::vector<Point> c = {mkpt(0, 0)};
            std::vector<double> r = {rng.uniform(0.3, 1.5)};
            for (int i = 1; i < m; ++i) {
                const double ri = rng.uniform(0.3, 1.5), th = rng.uniform(0, 6.283185307179586);
                const double dd = r.back() + ri;
                c.push_back(mkpt(c.back().x + dd * std::cos(th), c.back().y + dd * std::sin(th)));
                r.push_back(ri);
            }
            const bool holes = rng.coin();
            const Region R = discsRegion(c, r, a, t, k, holes, false);
            for (int j = 0; j < 3; ++j) {
                const double ad = rng.uniform(0.02, 1.2) * 0.3 * sc;
                const double delta = rng.coin() ? ad : -ad;
                const bool safe = rng.coin();
                run(std::string("O17b chain of tangent discs, ") + (holes ? "holes" : "islands"), R, delta, safe,
                    OffsetCheck::Exact, j == 0 && it % 4 == 0);
            }
        }
    }
    std::printf("O17: %ld offsets of touching discs (pairs and chains), worst P12 xor %.3f eps perimeter\n", n, worstXor);
}

// ---- O18.

// Slots at arbitrary turns shrunk by half their width plus a few eps: the
// two offset lines pass each other by a few eps, the end arcs' offset radius is about -eps, and
// the far side of an offset line is covered by less than the slack of C8. O3 runs the 8 exact
// orientations only.
//   a. the verifier's round-ended slot at d = w/2 + eps, where a face is close to doubtful, with
//      and without safeSide;
//   b. round-ended and straight slots at random turns and positions, shrunk by w/2 + k eps for k
//      in {-3, -1, -1/2, 0, 1/2, 1, 3/2, 2, 3, 5}: every result through P4, P9, G6 as sets and the
//      policy.
void o18(Rng& rng, long count)
{
    long n = 0;
    auto turnedPath = [](const Path& p, double a, Point t) {
        Path q = p;
        const double c = std::cos(a), s = std::sin(a);
        for (camclip::Vertex& v : q.v)
            v.p = mkpt(c * v.p.x - s * v.p.y + t.x, s * v.p.x + c * v.p.y + t.y);
        return q;
    };
    // a.
    {
        const Region R = regionOf({turnedPath(genSlot(mkpt(0, 0), 5, 1.8689067671711703), 5.8595254659006422, mkpt(0, 0))});
        for (const bool safe : {false, true}) {
            const double delta = safe ? -0.93445337799764971 : -0.93445338544823031;
            Report rep;
            const Region O = offset(R, delta, exactOpt(safe), &rep);
            checkResult("O18a turned slot shrunk by w/2 + eps", R, O, rep, delta, safe);
            CHECK_MSG(O.empty(), "O18a turned slot shrunk by w/2 + eps: empty");
            ++n;
        }
    }
    // b.
    const double ks[] = {-3, -1, -0.5, 0, 0.5, 1, 1.5, 2, 3, 5};
    for (long c = 0; c < 4 * count; ++c) {
        const double a = rng.uniform(0, 6.283185307179586);
        Point t = mkpt(0, 0);
        if (rng.coin()) {
            const double tx = rng.uniform(-1e3, 1e3), ty = rng.uniform(-1e3, 1e3);
            t = mkpt(tx, ty);
        }
        const double w = rng.uniform(0.05, 2.0);
        const bool round = rng.coin(0.75);
        const Region R = regionOf({turnedPath(round ? genSlot(mkpt(0, 0), 5, w) : genRect(-3, -w / 2, 3, w / 2), a, t)});
        const double e = detail::offsetEps(R, -w / 2, Options());
        for (const double k : ks)
            for (const bool safe : {false, true}) {
                const double delta = -(w / 2 + k * e);
                Report rep;
                const Region O = offset(R, delta, exactOpt(safe), &rep);
                checkResult(std::string("O18b turned ") + (round ? "round-ended" : "straight") + " slot shrunk by w/2 + k eps",
                            R, O, rep, delta, safe);
                ++n;
            }
    }
    std::printf("O18: %ld offsets of turned slots near half their width\n", n);
}

// ---- O19.

// Small holes of a grown result and small loops of a shrunk one (G6): a hole or loop of the exact set at |delta| + hi eps (hi = 6 with
// safeSide, 3 without) that holds no disc of radius 2 eps is a sliver and may be filled or lost;
// every other must stay. The centre c of the hole or island is at q(c) = |delta| + m eps.
//   a. the verifier's probe 57: a plate [-3, 3]^2 with a round or square hole of
//      half size 1 grown by 1 - m eps, and a disc or square of half size 1 shrunk by 1 - m eps, for
//      m from -4.5 to 9.5 by 1/8, with and without safeSide: the centre is on the right side where
//      m >= hi + 2 (the hole open, the island kept) and where m < lo; where it is on the wrong
//      side with m > hi + 1/16, G6 as sets measures it as a sliver at its peak (the climbed
//      centre reaches m within 1/16), so that no lost hole or loop goes unseen;
//   b. the verifier's probe 52: a plate minus two externally tangent
//      disc holes, the second a disc or a square, at random turns, positions and scales 2^-4 to
//      2^4, grown so that the first hole has its centre at m in {5.5, 6, 6.25, 6.5, 6.75, 6.875,
//      7, 7.5, 8, 9, 12}, with and without safeSide: the same.
// Every result also goes through checkResult (P4, P9, G6 as sets with the climbed centres, the
// policy).
void o19(Rng& rng, long count)
{
    long n = 0, filled = 0, belowLo = 0;
    double worstFilled[2] = {-1e9, -1e9};
    auto run = [&](const std::string& name, const Region& R, Point ctr, double delta, bool safe) {
        Report rep;
        const Region O = offset(R, delta, exactOpt(safe), &rep);
        const offsetcheck::SourceDistance sd(R.paths());
        checkResult(name, R, O, rep, delta, safe, &sd);
        ++n;
        const bool grow = delta > 0;
        const double lo = safe ? 0.0 : -3.0, hi = safe ? 6.0 : 3.0;
        const double m = static_cast<double>((sd.exact(ctr) - static_cast<long double>(std::fabs(delta))) / rep.eps);
        const bool in = refWinding(O.paths(), ctr) != 0;
        const bool wrong = grow ? in : !in;   // the centre on the far side of the upper bound
        char buf[160];
        std::snprintf(buf, sizeof buf, " (m %.4f, safeSide %d, centre %s the result)", m, safe ? 1 : 0, in ? "in" : "not in");
        if (m >= hi + 2.0)
            CHECK_MSG(!wrong, name + ": a hole or loop wider than the sliver size closed" + buf);
        // Below lo the centre must be on the far side of the upper bound: in a grown result, out of
        // a shrunk one (the check had the sign of a grow for both, and no case reached it).
        if (m < lo) {
            ++belowLo;
            CHECK_MSG(wrong, name + ": the centre on the wrong side of the lower bound" + buf);
        }
        if (wrong && m > hi) {
            ++filled;
            worstFilled[safe ? 1 : 0] = std::max(worstFilled[safe ? 1 : 0], m);
        }
        if (wrong && m > hi + 1.0 / 16) {
            offsetcheck::G6Stats g;
            offsetcheck::g6Sets(R, sd, O, delta, rep.eps, safe, g);
            CHECK_MSG(g.violations == 0 && g.anySliver && g.worstSliver >= m - 1.0 / 16,
                      name + ": G6 as sets does not measure the sliver at its centre" + buf);
        }
    };
    // a.
    const Path plate = genRect(-3, -3, 3, 3);
    for (int shape = 0; shape < 4; ++shape) {
        const bool square = shape % 2 == 1, hole = shape < 2;
        const Path s = square ? genRect(-1, -1, 1, 1) : genCircle(mkpt(0, 0), 1.0);
        const Region R = hole ? regionOf({plate, reversedCopy(s)}) : regionOf({s});
        const double e = detail::offsetEps(R, 1.0, Options());
        const std::string name = std::string("O19a ") + (square ? "square " : "round ") + (hole ? "hole grown" : "island shrunk");
        for (int j = -36; j <= 76; ++j)
            for (const bool safe : {false, true}) {
                const double ad = 1.0 - j / 8.0 * e;
                run(name, R, mkpt(0, 0), hole ? ad : -ad, safe);
            }
    }
    // b.
    const double ms[] = {5.5, 6, 6.25, 6.5, 6.75, 6.875, 7, 7.5, 8, 9, 12};
    for (long it = 0; it < count; ++it) {
        const double r1 = rng.uniform(0.3, 2), r2 = rng.uniform(0.3, 2);
        const double a = rng.uniform(0, 6.283185307179586);
        const Point t = mkpt(rng.uniform(-20, 20), rng.uniform(-20, 20));
        const int k = rng.range(-4, 4);
        const bool square = rng.coin();
        const Region U = unite(regionOf({turnedScaled(genCircle(mkpt(-r1, 0), r1), a, t, k)}),
                               regionOf({turnedScaled(square ? genRect(0, -r2, 2 * r2, r2) : genCircle(mkpt(r2, 0), r2), a, t, k)}));
        const Box b = U.bounds();
        const double sc = std::ldexp(1.0, k);
        const Region R = subtract(regionOf({genRect(b.xmin - sc, b.ymin - sc, b.xmax + sc, b.ymax + sc)}), U);
        const offsetcheck::SourceDistance sd(R.paths());
        const double c = std::cos(a), s = std::sin(a);
        const Point ctr = mkpt(std::ldexp(c * -r1 + t.x, k), std::ldexp(s * -r1 + t.y, k));
        const double rr1 = static_cast<double>(sd.exact(ctr));
        const double e = detail::offsetEps(R, rr1, Options());
        for (const double m : ms)
            for (const bool safe : {false, true})
                run(std::string("O19b two tangent disc holes, the second ") + (square ? "a square" : "a disc"), R, ctr,
                    rr1 - m * e, safe);
    }
    CHECK_MSG(belowLo > 0, "O19: no case below the lower bound");
    std::printf("O19: %ld offsets of small holes and islands (%ld with the centre below lo); %ld centres on the wrong side beyond hi (slivers), "
                "largest m %s without safeSide (bound 5), %s with (bound 8)\n",
                n, belowLo, filled, worstFilled[0] > -1e8 ? std::to_string(worstFilled[0]).c_str() : "none",
                worstFilled[1] > -1e8 ? std::to_string(worstFilled[1]).c_str() : "none");
}

// ---- O20.

// Islands of tangent discs shrunk to near the radius of a disc, without safeSide (the second pass
// of offset_impl.h decides these). At the contact the offsets of the two discs' short pinch lines, a connector and the
// joins meet within a few eps of the small result loop.
//   a. the verifier's cases, exactly: two tangent discs united by makeRegion (probe 65, seed 1
//      it 367) shrunk by two distances that leave a loop of 3.5e5 and 8.8e4 eps about the small
//      disc's centre; the chain of four tangent discs of probe 62 shrunk by 35.250868935023014 +
//      j eps / 8, j = -40 to 40 (at j = -1 to 3 a loop of about 2.5 eps that C8 must not reject);
//      the two loops of probe 64 shrunk by 0.006703903154361493 times 0.25 to 2 (a loop of 2.7e6
//      eps at 1 and 1.01); each under Exact and Samples, with and without safeSide: the policy, P4, P9, G6 as
//      sets, P12 against offsetReference, and the centre of the small loop in the result wherever
//      it is at least hi + 2 eps beyond |delta|;
//   b. random pairs and chains of three tangent discs (islands, united by makeRegion), turned,
//      moved and scaled by 2^-8 to 2^8, shrunk by q(c) (1 - u) for the centre c of the last disc,
//      u log-uniform in [1e-7, 0.3], with and without safeSide: the same checks but P12.
void o20(Rng& rng, long count)
{
    long n = 0, kept = 0;
    double worstXor = 0.0;
    auto run = [&](const std::string& name, const Region& R, const offsetcheck::SourceDistance& sd, Point ctr,
                   double delta, bool safe, OffsetCheck check, bool reference) {
        OffsetOptions o = exactOpt(safe);
        o.check = check;
        Report rep;
        const Region O = offset(R, delta, o, &rep);
        checkResult(name, R, O, rep, delta, safe, &sd);
        if (reference) {
            const double x = p12(R, O, rep, delta, safe);
            worstXor = std::max(worstXor, x);
            GUARANTEE("P12 O20 xor with offsetReference / (eps perimeter)", x, 8.0);
        }
        const double hi = safe ? 6.0 : 3.0;
        const double m = static_cast<double>((sd.exact(ctr) - static_cast<long double>(std::fabs(delta))) / rep.eps);
        if (m >= hi + 2.0) {
            ++kept;
            char buf[96];
            std::snprintf(buf, sizeof buf, " (m %.4g, safeSide %d)", m, safe ? 1 : 0);
            CHECK_MSG(refWinding(O.paths(), ctr) != 0, name + ": the loop about the centre lost" + buf);
        }
        ++n;
    };
    auto islands = [&](const std::vector<Point>& c, const std::vector<double>& r, double a, Point t, int k) {
        Paths p;
        for (std::size_t i = 0; i < c.size(); ++i)
            p.push_back(turnedScaled(genCircle(c[i], r[i]), a, t, k));
        return regionOf(p);
    };
    auto image = [](Point p, double a, Point t, int k) {
        const double c = std::cos(a), s = std::sin(a);
        return mkpt(std::ldexp(c * p.x - s * p.y + t.x, k), std::ldexp(s * p.x + c * p.y + t.y, k));
    };
    // a. Probe 65.
    {
        const double r1 = 1.2559889093490348, r2 = 0.6065358252811679, a = 3.8762775989427847, th = 5.7873424141056562;
        const Point t = mkpt(2.3239398088007945, 6.8836395044644831);
        const Point c2 = mkpt((r1 + r2) * std::cos(th), (r1 + r2) * std::sin(th));
        const Region R = islands({mkpt(0, 0), c2}, {r1, r2}, a, t, 2);
        const offsetcheck::SourceDistance sd(R.paths());
        for (const double d : {2.4248498614958405, 2.4258136570030606})
            for (const OffsetCheck ck : {OffsetCheck::Exact, OffsetCheck::Samples})
                for (const bool safe : {false, true})
                    run("O20a two tangent discs shrunk to the small one (probe 65)", R, sd, image(c2, a, t, 2), -d, safe, ck,
                        ck == OffsetCheck::Exact);
    }
    // a. Probe 62.
    {
        const double V[][3] = {
            {-2114.8759688530686, -414.70625768765353, 1}, {-2033.5905126199139, -577.68819604993325, 0.27857868444303707},
            {-1983.1903203915836, -498.1455753772259, 0.56423692280149196}, {-1818.538577938167, -602.47303045959643, 0.525046746368241},
            {-1792.1598461502781, -416.88563798876032, 0.31143519563800653}, {-1752.5274023576658, -422.51885151284733, 0.85063850001033181},
            {-1773.1968556849524, -356.07013078589438, 0.080708082823294905}, {-1764.635538631675, -353.4070584026407, 1},
            {-1789.5875664050236, -303.37683108983595, 0.85063849844472583}, {-1773.196856656557, -356.07013092331442, 0.080708083737552186},
            {-1783.9930788434747, -359.42839003068872, 0.52504673759697251}, {-1792.1598482147599, -416.88563608461277, 0.31143520318069395},
            {-1920.1729789159974, -398.69030667020121, 0.27857868537377301}, {-1983.1903203243444, -498.1455722352585, 0.5642369216628117}};
        Path p;
        p.closed = true;
        for (const auto& v : V) {
            camclip::Vertex x;
            x.p = mkpt(v[0], v[1]);
            x.bulge = v[2];
            p.v.push_back(x);
        }
        const Region R = regionOf({p});
        const offsetcheck::SourceDistance sd(R.paths());
        const double d0 = 35.250868935023014;
        const double e = detail::offsetEps(R, -d0, Options());
        const Point ctr = mkpt(-1768.2602407, -390.9736208);   // about the centre of the disc of radius ~d0
        for (int j = -40; j <= 40; ++j)
            for (const OffsetCheck ck : {OffsetCheck::Exact, OffsetCheck::Samples})
                for (const bool safe : {false, true})
                    run("O20a chain of four tangent discs shrunk to one's radius (probe 62)", R, sd, ctr, -(d0 + j * e / 8), safe,
                        ck, j % 8 == 0 && ck == OffsetCheck::Exact);
    }
    // a. Probe 64.
    {
        const double A[][3] = {
            {-0.074706907336354697, 0.086159516156721433, 0.79460053501142924}, {-0.032794459143183179, 0.069141734854215167, 0.11445413202974507},
            {-0.037454668719189954, 0.057664280754753459, 1}, {0.016688692484082689, 0.049050009366487457, 0.064600436386918925},
            {0.016891514971135724, 0.056101009078709074, 0}, {0.016891342014563396, 0.056102727754508967, 0},
            {0.016891138530191141, 0.056104748395795538, 0.69430685245874457}, {-0.032794458556690484, 0.06914173568693642, 0.11445413117981189},
            {-0.028847240436895197, 0.078863190112900855, 0.50943439471315932}, {-0.055386540841036433, 0.10544730970461198, 0.32499960772139569},
            {-0.045238224876871652, 0.11557851669776316, 0.3138142402306307}, {-0.051304877405491854, 0.12812511505738286, 0.52228520461563199},
            {-0.016798673342566711, 0.14480988946535683, 1}, {-0.06292062960547623, 0.1521479460502595, 0.31381424445333872},
            {-0.051304878089815181, 0.12812511544218738, 0.52228519972288145}, {-0.069326712802000506, 0.11941102298677955, 0.50943439022088832},
            {-0.055386541565129128, 0.10544730959066038, 0.32499961166476538}};
        const double B[][3] = {
            {0.016891256435514854, 0.05610357842568231, 0}, {0.016891342014563396, 0.056102727754508967, 0},
            {0.016891461701942924, 0.056101539841600642, 0.87853321917406324}, {0.030340777383581864, 0.055716277932920846, 1},
            {0.016941493290176145, 0.057848119529450612, 0.064584617107688105}};
        Path pa, pb;
        pa.closed = pb.closed = true;
        for (const auto& v : A) {
            camclip::Vertex x;
            x.p = mkpt(v[0], v[1]);
            x.bulge = v[2];
            pa.v.push_back(x);
        }
        for (const auto& v : B) {
            camclip::Vertex x;
            x.p = mkpt(v[0], v[1]);
            x.bulge = v[2];
            pb.v.push_back(x);
        }
        const Region R = regionOf({pa, pb});
        const offsetcheck::SourceDistance sd(R.paths());
        const Point ctr = mkpt(0.023641134987633039, 0.056782198381939764);
        for (const double f : {0.25, 0.5, 0.9, 0.99, 1.0, 1.01, 1.1, 1.5, 2.0})
            for (const OffsetCheck ck : {OffsetCheck::Exact, OffsetCheck::Samples})
                for (const bool safe : {false, true})
                    run("O20a two loops of a chain of tangent discs (probe 64)", R, sd, ctr, -0.006703903154361493 * f, safe, ck,
                        ck == OffsetCheck::Exact);
    }
    // b.
    for (long it = 0; it < 4 * count; ++it) {
        const int discs = rng.range(2, 3);
        std::vector<Point> c = {mkpt(0, 0)};
        std::vector<double> r = {rng.uniform(0.2, 2)};
        for (int i = 1; i < discs; ++i) {
            const double ri = rng.uniform(0.2, 2), th = rng.uniform(0, 6.283185307179586);
            const double dd = r.back() + ri;
            c.push_back(mkpt(c.back().x + dd * std::cos(th), c.back().y + dd * std::sin(th)));
            r.push_back(ri);
        }
        const double a = rng.uniform(0, 6.283185307179586);
        const Point t = mkpt(rng.uniform(-30, 30), rng.uniform(-30, 30));
        const int k = rng.range(-8, 8);
        const Region R = islands(c, r, a, t, k);
        const offsetcheck::SourceDistance sd(R.paths());
        const Point ctr = image(c.back(), a, t, k);
        const double q = static_cast<double>(sd.exact(ctr));
        for (int j = 0; j < 2; ++j) {
            const double u = std::pow(10.0, rng.uniform(-7, std::log10(0.3)));
            for (const bool safe : {false, true})
                run(std::string("O20b chain of ") + std::to_string(discs) + " tangent discs shrunk to the last one's radius", R,
                    sd, ctr, -q * (1 - u), safe, OffsetCheck::Exact, false);
        }
    }
    std::printf("O20: %ld offsets of tangent discs shrunk to a disc's radius, %ld loops that must stay, worst P12 xor "
                "%.3f eps perimeter\n",
                n, kept, worstXor);
}

// ---- O21.

// The speed pass h3 in step 2 and in the vote and check queries:
//   a. jittered outlines of 1,500 vertices (the synthetic outline, smaller) shrunk by 10,
//      25, 43.5 and 60, the depths of the pocket ladders, where covered runs break their chain:
//      the result with the reduction (each covered run split at its chain breaks; the
//      coverage tried first with the segment that covered the last leaf) and without it
//      are both checked (P4, P9, the policy, G6 as sets), and their xor lies under the band of
//      P9 as in O13. The cost the split and the hint remove, against bounds between the values
//      with and without them: the raw elements put into the arrangement per segment of the
//      result at 43.5 and 60 (1.4 to 1.7; 2.7 to 5.0 without the split; bound 2.2), and the
//      nearest queries of the coverage test per raw element the detours replaced at 43.5 and 60
//      (0.7 to 1.7; 1.7 to 2.7 without the hint; bound 2.0).
//   b. sourceSegCloser against sourceDistance < limit on random lines and arcs near the
//      outlines, with limits at the distance, a few ulps either side of it and random, and hints
//      none, right, wrong and out of range: the same answer every time.
void o21(Rng& rng)
{
    long n = 0, cmp = 0, differ = 0;
    double worstPieces = 0.0, worstQueries = 0.0;
    for (const std::uint64_t seed : {5ULL, 77ULL}) {
        const Region R = regionOf(Paths{genDigitisedOutline(seed, 1500)});
        const offsetcheck::SourceDistance sd(R.paths());
        for (const double delta : {-10.0, -25.0, -43.5, -60.0}) {
            Report on, off;
            const Region A = offset(R, delta, exactOpt(), &on);
            const detail::RawStats st = detail::lastOffsetStats().raw;
            detail::setOffsetRunReductionForTest(false);
            const Region B = offset(R, delta, exactOpt(), &off);
            detail::setOffsetRunReductionForTest(true);
            checkResult("O21 reduced", R, A, on, delta, true, &sd);
            checkResult("O21 not reduced", R, B, off, delta, true, &sd);
            const double per = std::max(boolcheck::perimeter(A), boolcheck::perimeter(B));
            const double e = std::max(on.eps, off.eps);
            GUARANTEE("O21 xor(reduced, not reduced) / (eps perimeter)",
                      offsetcheck::xorArea(A, B) / (e * std::max(per, 1e-300)), 6.0);
            if (delta < -40.0) {
                CHECK_MSG(st.detours > 0 && A.segmentCount() > 0, "O21 the deep offsets detour");
                const double pieces = static_cast<double>(st.pieces) / static_cast<double>(std::max<std::size_t>(1, A.segmentCount()));
                const double queries = static_cast<double>(st.coverQueries) / static_cast<double>(std::max(1, st.detourPieces));
                worstPieces = std::max(worstPieces, pieces);
                worstQueries = std::max(worstQueries, queries);
            }
            ++n;
        }
        // b.
        detail::OffsetSource src;
        detail::buildOffsetSource(R, src);
        const Box bb = src.bounds;
        for (int i = 0; i < 4000; ++i) {
            const Point a{rng.uniform(bb.xmin, bb.xmax), rng.uniform(bb.ymin, bb.ymax)};
            const double len = std::ldexp(1.0, rng.range(-6, 4));
            const double ang = rng.uniform(0.0, 6.283185307179586);
            const Point b{a.x + len * std::cos(ang), a.y + len * std::sin(ang)};
            const double bulge = rng.range(0, 2) == 0 ? 0.0 : rng.uniform(-1.0, 1.0);
            const detail::Seg s{a, b, bulge};
            const double reach = std::ldexp(1.0, rng.range(-4, 5));
            const double dist = detail::sourceDistance(src, s, reach);
            std::int32_t hint = -1;
            switch (rng.range(0, 3)) {
            case 0:
                break;
            case 1:
                hint = static_cast<std::int32_t>(rng.range(0, static_cast<int>(src.seg.size()) - 1));
                break;
            case 2:
                hint = static_cast<std::int32_t>(src.seg.size()) + rng.range(0, 5);
                break;
            default: {
                // The nearest source segment.
                double best = INFINITY;
                for (std::size_t k = 0; k < src.seg.size(); ++k) {
                    const double dk = detail::distSegSeg(s, src.seg[k]);
                    if (dk < best) {
                        best = dk;
                        hint = static_cast<std::int32_t>(k);
                    }
                }
            }
            }
            for (int j = 0; j < 4; ++j) {
                double limit = 0.0;
                if (!std::isfinite(dist))
                    limit = rng.uniform(0.0, 2.0 * reach);
                else if (j == 0)
                    limit = dist;
                else if (j == 1)
                    limit = std::nextafter(dist, INFINITY);
                else if (j == 2)
                    limit = std::nextafter(dist, -INFINITY);
                else
                    limit = rng.uniform(0.0, 2.0 * reach);
                const bool want = dist < limit;
                const bool got = detail::sourceSegCloser(src, s, reach, limit, hint);
                CHECK_MSG(got == want, "O21b sourceSegCloser against sourceDistance < limit");
                if (got != want)
                    ++differ;
                ++cmp;
            }
        }
    }
    std::printf("O21: %ld offsets with and without the reduction; raw elements per result segment at 43.5 and 60 "
                "%.3f, coverage queries per replaced element %.3f; %ld sourceSegCloser comparisons\n",
                n, worstPieces, worstQueries, cmp);
    GUARANTEE("O21a raw elements per result segment at 43.5 and 60 (split runs)", worstPieces, 2.2);
    GUARANTEE("O21a coverage queries per replaced element at 43.5 and 60 (hint)", worstQueries, 2.0);
    GUARANTEE("O21b sourceSegCloser differing from sourceDistance < limit", static_cast<double>(differ), 0.0);
}

// ---- O22.

// Miter and square joins without the triangle v, E, S of each corner,
// against the corners with it (the kite v, E, T, S and the pentagon v, E, E', S', S, built here
// from the source, united with the round
// result or subtracted from it): on a jittered outline of 600 vertices grown and shrunk by 3, the
// two results differ by less than eps times the perimeter (the triangle lies in the disc
// of radius d about v; only the roundings of E and S can put a few ulps of it beyond), and the
// result is checked (P4, the policy, the lower bound of P9). (The cost the triangle would add
// shows on the dense drawing bird1, 6 times at 3 mm, which is not in the repository:
// tools/bench.)
void o22()
{
    long n = 0;
    double worstXor = 0.0;
    for (const std::uint64_t seed : {5ULL}) {
        const Region R = regionOf(Paths{genDigitisedOutline(seed, 600)});
        const offsetcheck::SourceDistance sd(R.paths());
        for (const double delta : {3.0, -3.0}) {
            OffsetOptions ro = exactOpt();
            Report rr;
            const Region round = offset(R, delta, ro, &rr);
            const int side = delta > 0.0 ? 1 : -1;
            const double d = std::fabs(delta) + rr.bias;
            for (const JoinType join : {JoinType::Miter, JoinType::Square}) {
                OffsetOptions o = exactOpt();
                o.join = join;
                Report rep;
                const Region O = offset(R, delta, o, &rep);
                {
                    const long f0 = g4.faults();
                    boolcheck::checkStructure(O, rep.eps, g4);
                    CHECK_MSG(g4.faults() == f0 && clean(rep), "O22 corner joins: P4 and policy");
                    offsetcheck::P9Stats st;
                    offsetcheck::p9(O, sd, std::fabs(delta), rep.eps, 0.0, 1e300, st);
                    GUARANTEE_AT_LEAST("G4 O22 corner joins (distance - |delta|) / eps", st.worstLo, 0.0);
                }
                // The corners with the vertex, from the source loops.
                Paths corners;
                for (const Path& p : R.paths()) {
                    const std::size_t m = p.v.size();
                    for (std::size_t i = 0; i < m; ++i) {
                        const Vertex& a = p.v[(i + m - 1) % m];
                        const Vertex& v = p.v[i];
                        const Vertex& b = p.v[(i + 1) % m];
                        if (a.bulge != 0.0 || v.bulge != 0.0)
                            continue;           // the outlines are polylines
                        const double l1 = std::hypot(v.p.x - a.p.x, v.p.y - a.p.y), l2 = std::hypot(b.p.x - v.p.x, b.p.y - v.p.y);
                        if (l1 == 0.0 || l2 == 0.0)
                            continue;
                        const Point t1{(v.p.x - a.p.x) / l1, (v.p.y - a.p.y) / l1}, t2{(b.p.x - v.p.x) / l2, (b.p.y - v.p.y) / l2};
                        const double turn = std::atan2(t1.x * t2.y - t1.y * t2.x, t1.x * t2.x + t1.y * t2.y);
                        if (!(side * turn > 0.0))
                            continue;
                        auto normal = [side](Point t) { return side > 0 ? Point{t.y, -t.x} : Point{-t.y, t.x}; };
                        const Point n1 = normal(t1), n2 = normal(t2);
                        const Point E{v.p.x + n1.x * d, v.p.y + n1.y * d}, S{v.p.x + n2.x * d, v.p.y + n2.y * d};
                        const double half = std::fabs(turn) / 2.0;
                        std::vector<Point> poly{v.p, E};
                        if (join == JoinType::Miter && 1.0 / std::cos(half) <= o.miterLimit) {
                            const double k = d / (1.0 + n1.x * n2.x + n1.y * n2.y);
                            poly.push_back(Point{v.p.x + (n1.x + n2.x) * k, v.p.y + (n1.y + n2.y) * k});
                        } else {
                            const double k = d * std::tan(half / 2.0);
                            poly.push_back(Point{E.x + t1.x * k, E.y + t1.y * k});
                            poly.push_back(Point{S.x - t2.x * k, S.y - t2.y * k});
                        }
                        poly.push_back(S);
                        Path c;
                        c.closed = true;
                        for (const Point& q : poly) {
                            Vertex vx;
                            vx.p = q;
                            c.v.push_back(vx);
                        }
                        corners.push_back(std::move(c));
                    }
                }
                Options bo;
                bo.eps = rep.eps;
                const Region K = makeRegion(corners, FillRule::NonZero, bo);
                const Region W = side > 0 ? unite(round, K, bo) : subtract(round, K, bo);
                const double per = std::max(boolcheck::perimeter(O), boolcheck::perimeter(W));
                const double x = offsetcheck::xorArea(O, W) / (rep.eps * std::max(per, 1e-300));
                worstXor = std::max(worstXor, x);
                ++n;
            }
        }
    }
    std::printf("O22: %ld miter and square offsets against the corners with their vertex\n", n);
    GUARANTEE("O22 xor(corner joins, corners with the vertex) / (eps perimeter)", worstXor, 1.0);
}

// The cost of the corner joins, as a count that does not depend on the
// machine: the decisions of the exact kernel (every family, every stage) of a miter or square
// offset over those of the round offset of the same region, on the dense flat outline of 720
// vertices r = 20 + 3 sin 5a + 0.4 sin 37a grown and shrunk by 3. With the vertex v in each corner
// every corner spans d from its vertex, so a point next to the source lies in about
// d / spacing of them (about 18 here) and the corner boolean nodes them all against one another:
// 14.5 to 22.3 times the round offset. Without it 5.0 to 9.7 (the corner region and the union
// with the round result, each about the size of a round offset plus the crossings of the corners
// with their neighbours). Bound 12. Every offset here is made without chords (votes.cpp), which
// make the round offset of this outline much cheaper and are not what is measured.
void o22cost()
{
    detail::setOffsetChainsForTest(false);
    std::vector<Point> pts;
    const int n = 720;
    for (int i = 0; i < n; ++i) {
        const double a = 2.0 * static_cast<double>(kPi) * i / n;
        const double r = 20.0 + 3.0 * std::sin(5.0 * a) + 0.4 * std::sin(37.0 * a);
        pts.push_back(Point{r * std::cos(a), r * std::sin(a)});
    }
    const Region R = regionOf(Paths{genPolygon(pts)});
    auto decisions = [] {
        long long k = 0;
        const detail::XFamilyStats* s = detail::xKernelStats();
        for (int f = 0; f < static_cast<int>(detail::XFamily::Count); ++f)
            k += s[f].stage0 + s[f].stage1 + s[f].exact;
        return k;
    };
    double worst = 0.0;
    for (const double delta : {3.0, -3.0}) {
        long long round = 0;
        for (const JoinType join : {JoinType::Round, JoinType::Miter, JoinType::Square}) {
            OffsetOptions o = exactOpt();
            o.join = join;
            Report rep;
            detail::xKernelResetStats();
            const Region O = offset(R, delta, o, &rep);
            const long long k = decisions();
            CHECK_MSG(clean(rep) && !O.empty(), "O22 cost: the offset is clean");
            if (join == JoinType::Round) {
                round = k;
                continue;
            }
            const double ratio = static_cast<double>(k) / static_cast<double>(std::max(round, 1LL));
            std::printf("O22 cost: delta %g, %s: %lld kernel decisions, %.2f times round (%lld)\n", delta,
                        join == JoinType::Miter ? "miter" : "square", k, ratio, round);
            worst = std::max(worst, ratio);
        }
    }
    detail::setOffsetChainsForTest(true);
    GUARANTEE("O22 cost: kernel decisions of a miter or square offset / those of round", worst, 12.0);
}

// ---- O23.

// Flat corners (rawcurve.cpp flatCorner).
//   a. One vertex of turn t between two pieces, each a line or an arc bending either way, convex
//      towards the offset side: t from far below the welding to far above the flat corner, so that
//      both sides of each bound of the rule are met; every result under P4, P9 and G6, exactly.
//   b. An outline offset again and again by a small step. A join with a sagitta just below eps is
//      output as a line with a corner at each end; a join at each of those would double the pieces
//      with every step. The number of segments stays bounded, every report is clean, and the last
//      outline is within 3 eps a step of the distance of all steps together.
void o23(bool full)
{
    long n = 0, flat = 0, joined = 0;
    const auto corner = [](double turn, double bendA, double bendB, double lengthB = 10.0) {
        // Into (0, 0) along +x, out of it turned by `turn`; the region on the left.
        const double fa = 2.0 * std::atan(bendA), fb = 2.0 * std::atan(bendB);
        const Point a = mkpt(-10.0 * std::cos(fa), 10.0 * std::sin(fa));
        const Point b = mkpt(lengthB * std::cos(turn + fb), lengthB * std::sin(turn + fb));
        return Paths{loopOf({{a, bendA}, {mkpt(0, 0), bendB}, {b, 0.0}, {mkpt(b.x, 40), 0.0}, {mkpt(a.x, 40), 0.0}})};
    };
    const std::vector<double> bends = full ? std::vector<double>{0.0, 0.2, -0.2, 0.02, -0.02} : std::vector<double>{0.0, 0.2, -0.02};
    for (const int sc : g_scales)
        for (const double d0 : {0.05, 1.0, 6.0})
            for (const int sign : {1, -1})
                for (const bool safe : {true, false})
                    for (const double ba : bends)
                        for (const double bb : bends)
                            for (double t = 1e-10; t < 2e-2; t *= 10.0) {
                                const Region R = regionOf(orientScale(corner(sign * t, ba, bb), static_cast<int>(n % 8), sc));
                                const double delta = std::ldexp(sign * d0, sc);
                                Report rep;
                                const Region O = offset(R, delta, exactOpt(safe), &rep);
                                flat += detail::lastOffsetStats().raw.flatCorners;
                                joined += detail::lastOffsetStats().raw.joins;
                                checkResult("O23a flat corner", R, O, rep, delta, safe);
                                ++n;
                            }
    // Turns on either side of the bound of the rule (the sagitta of the join in eps), with a line and with
    // an arc whose offset has a radius of a few lengths of the join only.
    for (const int sc : g_scales)
        for (const double d : {0.05, 1.0, 6.0})
            for (const int sign : {1, -1})
                for (const bool safe : {true, false})
                    for (const double sag : {0.01, 0.06, 0.07, 0.5, 2.0, 3.9})
                        for (const double lengths : {0.0, 1.5, 17.0, 60.0, 300.0, 3000.0}) {
                            const double eps = detail::offsetEps(regionOf(corner(0.1, 0.0, 0.0)), d, Options());
                            const double t = std::sqrt(8.0 * sag * eps / d), rho = lengths * d * t;
                            // the arc bends away from the offset side: its offset radius is r - d
                            const double bulge = lengths == 0.0 ? 0.0 : -sign * 0.3;
                            const double chord = lengths == 0.0 ? 10.0 : 2.0 * (d + rho) * std::sin(2.0 * std::atan(0.3));
                            const Region R = regionOf(orientScale(corner(sign * t, 0.0, bulge, chord), static_cast<int>(n % 8), sc));
                            const double delta = std::ldexp(sign * d, sc);
                            Report rep;
                            const Region O = offset(R, delta, exactOpt(safe), &rep);
                            flat += detail::lastOffsetStats().raw.flatCorners;
                            checkResult("O23a bound of the flat corner", R, O, rep, delta, safe);
                            ++n;
                        }
    CHECK_MSG(flat > 500 && joined > 1000, "O23a reaches corners with and without a join");
    std::size_t most = 0;
    long steps = 0;
    for (const int sc : g_scales)
        for (const int sign : {1, -1})
            for (const double ba : {0.0, 0.2, -0.02})
                for (const double t : {1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 1e-5}) {
                    const Region R = regionOf(orientScale(corner(sign * t, ba, 0.0), static_cast<int>(steps % 8), sc));
                    const double step = std::ldexp(sign * 0.05, sc);
                    Region K = R;
                    double eps = 0.0;
                    const int count = 12;
                    bool ok = true;
                    for (int i = 0; i < count; ++i, ++steps) {
                        Report rep;
                        K = offset(K, step, exactOpt(false), &rep);
                        ok = ok && clean(rep);
                        eps = std::max(eps, rep.eps);
                    }
                    CHECK_MSG(ok, "O23b a step of an offset of an offset is not clean");
                    most = std::max(most, K.segmentCount());
                    const offsetcheck::SourceDistance S(R.paths());
                    offsetcheck::P9Stats st;
                    offsetcheck::p9(K, S, count * step, eps, -3.0 * count, 3.0 * count, st);
                    CHECK_MSG(st.below == 0 && st.above == 0, "O23b the steps together are not one offset of their sum");
                }
    // 5 segments, 4 joins at the other corners and what is left of the join at the flat one.
    GUARANTEE("O23 segments after 12 offsets of an offset", static_cast<double>(most), 16.0);
    std::printf("O23: %ld corners (%ld flat, %ld joins), %ld steps of offsets of offsets, at most %zu segments\n", n, flat, joined,
                steps, most);
}

// ---- O24.

// The prepared answer to "is p closer than limit to the segment" (detail::quickCloser) may abstain (0) but
// never differ from distPointSeg. Points: anywhere, at the distance limit from the segment, at and next
// to the ends and the centre, on and next to the rays from the centre through the ends (where the nearest
// point changes from the arc to an end). Limits: the distance itself and at 2^-20 to 2^-52 of it.
void o24(Rng& rng, long count)
{
    long asked = 0, answered = 0, differ = 0, farAsked = 0, farAnswered = 0;
    for (long i = 0; i < 20000 * count; ++i) {
        const int e = rng.range(0, 9) == 0 ? rng.range(-200, 200) : rng.range(-12, 12);
        const double L = std::ldexp(rng.uniform(1.0, 2.0), e);                     // the size of the segment
        const double off = rng.coin(0.5) ? 0.0 : std::ldexp(L, rng.range(0, 24));   // and how far from the origin
        const double dir = rng.uniform(0.0, 6.283185307179586);
        detail::Seg s;
        s.a = mkpt(off * rng.uniform(-1, 1), off * rng.uniform(-1, 1));
        s.b = mkpt(s.a.x + L * std::cos(dir), s.a.y + L * std::sin(dir));
        switch (rng.range(0, 4)) {
        case 0: s.bulge = 0.0; break;
        case 1: s.bulge = rng.coin() ? 1.0 : -1.0; break;
        case 2: s.bulge = (rng.coin() ? 1.0 : -1.0) * std::ldexp(rng.uniform(1.0, 2.0), -rng.range(1, 40)); break;
        default: s.bulge = rng.uniform(-1.0, 1.0);
        }
        Point c = s.a;
        double r = L;
        if (s.bulge != 0.0)
            detail::arcCentre(s.a, s.b, s.bulge, c, r);
        const detail::QuickSeg q = detail::quickSeg(s);
        const double reach = std::min(r, 64.0 * L);
        for (int j = 0; j < 6; ++j) {
            Point p;
            const Point end = rng.coin() ? s.a : s.b;
            switch (j) {
            case 0: p = mkpt(s.a.x + 3 * L * rng.uniform(-1, 1), s.a.y + 3 * L * rng.uniform(-1, 1)); break;
            case 1: {   // near the segment, as the points of an offset by a little
                const Point m = detail::pointOnSeg(s.a, s.b, s.bulge, rng.uniform(0.0, 1.0));
                const double h = L * std::ldexp(1.0, -rng.range(0, 30)), a = rng.uniform(0.0, 6.283185307179586);
                p = mkpt(m.x + h * std::cos(a), m.y + h * std::sin(a));
                break;
            }
            case 2: p = mkpt(end.x + L * std::ldexp(rng.uniform(-1, 1), -rng.range(0, 60)), end.y + L * std::ldexp(rng.uniform(-1, 1), -rng.range(0, 60))); break;
            case 3: p = mkpt(c.x + reach * std::ldexp(rng.uniform(-1, 1), -rng.range(0, 60)), c.y + reach * std::ldexp(rng.uniform(-1, 1), -rng.range(0, 60))); break;
            default: {  // next to the ray from the centre (a line: across its end) through an end
                const Point u = s.bulge != 0.0 ? mkpt((end.x - c.x) / r, (end.y - c.y) / r) : mkpt(-std::sin(dir), std::cos(dir));
                const double h = reach * rng.uniform(-1.5, 1.5), t = reach * std::ldexp(rng.uniform(-1, 1), -rng.range(10, 60));
                p = mkpt(end.x + h * u.x - t * u.y, end.y + h * u.y + t * u.x);
            }
            }
            const double dist = detail::distPointSeg(s.a, s.b, s.bulge, p);
            for (int k = 0; k < 8; ++k) {
                double limit = dist;
                if (k >= 6)
                    limit = dist * rng.uniform(0.0, 2.5);
                else if (k > 0)
                    limit = dist * (1.0 + (rng.coin() ? 1.0 : -1.0) * std::ldexp(rng.uniform(1.0, 2.0), -rng.range(20, 53)));
                const int got = detail::quickCloser(q, p, limit);
                ++asked;
                answered += got != 0;
                if (k >= 6 && off == 0.0 && std::fabs(s.bulge) > 1e-3 && std::fabs(limit - dist) > 1e-6 * (r + limit)) {
                    ++farAsked;
                    farAnswered += got != 0;
                }
                if (got != 0 && (got > 0) != (dist < limit)) {
                    ++differ;
                    if (differ <= 5)
                        std::printf("O24: (%a, %a)-(%a, %a) bulge %a, p (%a, %a), limit %a, distance %a: %d\n", s.a.x, s.a.y, s.b.x, s.b.y,
                                    s.bulge, p.x, p.y, limit, dist, got);
                }
            }
        }
    }
    GUARANTEE("O24 quickCloser differing from distPointSeg < limit", static_cast<double>(differ), 0.0);
    CHECK_MSG(farAsked > 1000 && static_cast<double>(farAnswered) > 0.999 * static_cast<double>(farAsked), "O24 the prepared values answer where the limit is not close");
    // A whole source: sourceCloser against the smallest distance.
    long whole = 0, wrong = 0;
    for (int m = 0; m < 8; ++m) {
        Path star;
        star.closed = true;
        for (int i = 0; i < 24; ++i) {
            camclip::Vertex v;
            const double a = 6.283185307179586 * i / 24, h = rng.uniform(6.0, 10.0);
            v.p = mkpt(h * std::cos(a), h * std::sin(a));
            v.bulge = rng.coin(0.4) ? 0.0 : rng.uniform(-0.15, 0.15);
            star.v.push_back(v);
        }
        detail::OffsetSource src;
        detail::buildOffsetSource(regionOf({star}), src);
        CHECK_MSG(src.quick.size() == src.seg.size(), "O24 one prepared segment for each");
        for (long i = 0; i < 400 * count; ++i) {
            const Point p = mkpt(rng.uniform(-14, 14), rng.uniform(-14, 14));
            double best = INFINITY;
            for (const detail::Seg& s : src.seg)
                best = std::min(best, detail::distPointSeg(s.a, s.b, s.bulge, p));
            for (const double limit : {best, std::nextafter(best, INFINITY), best * (1 + 1e-12), best * (1 - 1e-12), rng.uniform(0.0, 8.0)}) {
                ++whole;
                wrong += detail::sourceCloser(src, p, limit, rng.range(-1, 23)) != (best < limit);
            }
        }
    }
    GUARANTEE("O24 sourceCloser differing from the smallest distance < limit", static_cast<double>(wrong), 0.0);
    std::printf("O24: %ld questions, %.1f %% answered from the prepared values (%.2f %% where the limit is not close); %ld of whole sources\n",
                asked, 100.0 * static_cast<double>(answered) / static_cast<double>(asked),
                100.0 * static_cast<double>(farAnswered) / static_cast<double>(farAsked), whole);
}

namespace {

// The sections of the run in their order, each with its part of the default suite.
struct Section {
    const char*                name;
    int                        part;
    std::function<void(Rng&)>  run;
};

constexpr int kParts = 4;

} // namespace

// A closed outline r(t) = R (1 + a cos(k t)) about c, of n vertices, turned by phi; with arcs,
// each element bends by a quarter of the turn at its start (a smooth outline of short arcs).
Path flowerPath(Point c, double R, double a, int k, int n, double phi, bool arcs, bool reverse)
{
    Path p;
    p.closed = true;
    for (int i = 0; i < n; ++i) {
        const double t = 6.283185307179586 * i / n;
        const double r = R * (1.0 + a * std::cos(k * t));
        Vertex v;
        v.p = mkpt(c.x + r * std::cos(t + phi), c.y + r * std::sin(t + phi));
        p.v.push_back(v);
    }
    if (reverse)
        std::reverse(p.v.begin(), p.v.end());
    if (arcs)
        for (std::size_t i = 0; i < p.v.size(); ++i) {
            const Point a0 = p.v[(i + p.v.size() - 1) % p.v.size()].p, a1 = p.v[i].p, a2 = p.v[(i + 1) % p.v.size()].p;
            const double turn = std::atan2((a1.x - a0.x) * (a2.y - a1.y) - (a1.y - a0.y) * (a2.x - a1.x),
                                           (a1.x - a0.x) * (a2.x - a1.x) + (a1.y - a0.y) * (a2.y - a1.y));
            p.v[i].bulge = std::tan(turn / 4.0);
        }
    return p;
}

void o25(Rng& rng)
{
    long cases = 0, differ = 0, kept = 0, dense = 0, denseKept = 0;
    auto compare = [&](const Region& R, double delta, OffsetCheck check, bool isDense, const char* what) {
        OffsetOptions opt;
        opt.check = check;
        Report r1, r0;
        const Region on = offset(R, delta, opt, &r1);
        const bool keptHere = detail::lastOffsetStats().chainsKept;
        detail::setOffsetChainsForTest(false);
        const Region off = offset(R, delta, opt, &r0);
        detail::setOffsetChainsForTest(true);
        ++cases;
        kept += keptHere ? 1 : 0;
        if (isDense) {
            ++dense;
            denseKept += keptHere ? 1 : 0;
        }
        if (!boolcheck::sameLoops(on, off) || r1.status != r0.status || r1.attempt != r0.attempt) {
            ++differ;
            std::printf("O25 %s delta %.17g check %d: chords and none differ\n", what, delta, static_cast<int>(check));
        }
        CHECK_MSG(clean(r1), std::string("O25 ") + what + ": the policy");
    };
    for (int s = 0; s < 4; ++s) {
        const double phi = rng.uniform(0.0, 6.283185307179586);
        const bool arcs = (s & 1) != 0;
        Paths P;
        P.push_back(flowerPath(mkpt(0, 0), 50.0, 0.15, 5 + s, 600, phi, arcs, false));
        P.push_back(flowerPath(mkpt(5, -3), 18.0, 0.1, 3, 240, -phi, arcs, true));
        const Region R = makeRegion(P, FillRule::NonZero, Options());
        for (const double d : {0.5, 3.0, 10.0})
            for (const double sg : {1.0, -1.0})
                compare(R, sg * d, s < 2 ? OffsetCheck::Exact : (s == 2 ? OffsetCheck::Samples : OffsetCheck::None), true,
                        arcs ? "flower of arcs" : "flower of lines");
    }
    for (const char* file : {"bird1.dxf", "bird2.dxf"}) {
        const std::string path = std::string(sampleDir()) + "/" + file;
        DxfDrawing d;
        std::string error;
        if (!fileExists(path.c_str()) || !readDxf(path, d, &error)) {
            std::printf("O25 %s not present: skipped\n", file);
            continue;
        }
        Paths P;
        for (const DxfContour& c : d.contours)
            if (c.path.closed)
                P.push_back(c.path);
        const Region R = makeRegion(P, FillRule::NonZero, Options());
        for (const double mm : {3.0, -3.0})
            compare(R, mm / d.toMm, OffsetCheck::None, false, file);
    }
    std::printf("O25: %ld cases, %ld with chords kept (%ld of %ld dense outlines)\n", cases, kept, denseKept, dense);
    GUARANTEE("O25 offsets with chords that differ from those without, cases", static_cast<double>(differ), 0.0);
    CHECK_MSG(denseKept == dense, "O25 chords kept on every dense outline");
}

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 8, 6);
    bool full = false;
    int part = 0, parts = 0;
    for (int a = 3; a < argc; ++a) {
        const std::string w = argv[a];
        if (w == "long") {
            full = true;
        } else if (w == "part" && a + 1 < argc && std::sscanf(argv[a + 1], "%d/%d", &part, &parts) == 2 && parts == kParts &&
                   part >= 1 && part <= parts) {
            ++a;
        } else {
            std::printf("usage: %s seed count [long] [part k/%d (1 <= k <= %d)]\n", argv[0], kParts, kParts);
            return 2;
        }
    }
    if (full) {
        g_scales.clear();
        for (int k = -10; k <= 10; ++k)
            g_scales.push_back(k);
    }
    const long count = args.count;
    const Section sections[] = {
        {"O1", 1, [](Rng&) { o1(); }},
        {"O2", 1, [](Rng& r) { o2(r); }},
        {"O3", 1, [](Rng&) { o3(); }},
        {"O4", 1, [](Rng&) { o4(); }},
        {"O5", 1, [](Rng& r) { o5(r); }},
        {"O6", 1, [](Rng& r) { o6(r); }},
        {"O7", 1, [](Rng& r) { o7(r); }},
        {"O8", 1, [](Rng&) { o8(); }},
        {"O9", 1, [count](Rng& r) { o9(r, count); }},
        {"O10", 2, [count](Rng& r) { o10(r, count); }},
        {"O11", 1, [](Rng&) { o11(); }},
        {"O12", 1, [](Rng&) { o12(); }},
        {"O13", 3, [full](Rng&) { o13(full); }},
        {"O14", 1, [](Rng& r) { o14(r); }},
        {"O15", 4, [count](Rng& r) { o15(r, count); }},
        {"O16", 1, [count](Rng& r) { o16(r, count); }},
        {"O17", 3, [count](Rng& r) { o17(r, count); }},
        {"O18", 1, [count](Rng& r) { o18(r, count); }},
        {"O19", 3, [count](Rng& r) { o19(r, count); }},
        {"O20", 4, [count](Rng& r) { o20(r, count); }},
        {"O21", 1, [](Rng& r) { o21(r); }},
        {"O22", 1, [](Rng&) { o22(); }},
        {"O22 cost", 1, [](Rng&) { o22cost(); }},
        {"O23", 4, [full](Rng&) { o23(full); }},
        {"O24", 1, [count](Rng& r) { o24(r, count); }},
        {"O25", 3, [](Rng& r) { o25(r); }},
    };
    Rng rng(args.seed);
    if (part > 0) {
        std::printf("part %d of %d\n", part, parts);
        if (part != 1)
            rng = Rng(args.seed * 7919ULL + 100ULL + static_cast<std::uint64_t>(part));
    }
    // Every section belongs to one of the parts, so that parts 1 to kParts run every section once.
    for (const Section& sec : sections)
        CHECK_MSG(sec.part >= 1 && sec.part <= kParts, std::string(sec.name) + ": in no part of the default suite");
    for (const Section& sec : sections) {
        if (part > 0 && sec.part != part)
            continue;
        const auto t0 = std::chrono::steady_clock::now();
        sec.run(rng);
        std::printf("time %s: %.1f s\n", sec.name, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    }
    std::printf("P4: %ld regions, %ld faults; policy: %ld cases, %ld not clean\n", g4.regions, g4.faults(), policyCases,
                policyFaults);
    GUARANTEE("P4 structure faults", static_cast<double>(g4.faults()), 0.0);
    std::printf("Canonical form: %ld results checked, %ld not in it\n", g_formCases, g_formFaults);
    std::printf("G6 as sets: %ld results, %ld points (%ld climbed centres), %ld on the wrong side, %ld exempt as slivers\n",
                offsetcheck::g6Totals().results, offsetcheck::g6Totals().points, offsetcheck::g6Totals().centres,
                offsetcheck::g6Totals().violations, offsetcheck::g6Totals().slivers);
    GUARANTEE("P4 results not in the canonical form", static_cast<double>(g_formFaults), 0.0);
    GUARANTEE("P18 policy (Ok, attempt 0, no tie, doubt or rejection) faults", static_cast<double>(policyFaults), 0.0);
    return finish();
}
