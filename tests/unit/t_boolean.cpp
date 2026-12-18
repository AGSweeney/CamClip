// CamClip v1. SPDX-License-Identifier: MIT
//
// The booleans. Every result goes through P4 (boolean_oracle.h: structure, I1 exactly) and the
// policy of the gates (Status::Ok, attempt 0, no fan tie).
//
//   Scales: B1, B2, B9 and B14 run at 2^-10, 1 and 2^10, B15 at 1, and all of them at every 2^k,
//   k = -10 to 10, with the third argument "all" (t_boolean_long, configuration Long); so do the
//   forms of B12 that the default run takes at those three scales only.
//
//   B1  closed forms in the 8 orientations at 2^-10, 1 and 2^10: two overlapping squares, two
//       overlapping discs (the lens), a plate with a square hole and a square island in the hole;
//       union, intersection, difference, xor: loop and hole counts exact, |area - closed form|
//       against 8 eps times the perimeter of the operands (GUARANTEE, measured in that unit).
//   B2  rows of the coincidence catalogue in the 8 orientations at 2^-10, 1 and 2^10 (three
//       mutually tangent curves: B12; curves tangent from inside at any angle: B14; the other
//       rows of 11.4: B15): identical operands (A + A, A * A equal A bit for bit; A - A and A xor A empty), squares sharing a whole edge, part of an
//       edge and one vertex, a square inside the hole of a plate (touching nothing and touching
//       the hole along an edge), discs tangent from outside and from inside at a stored vertex,
//       concentric circles (a ring): areas against closed forms, counts exact, G3 membership.
//   B3  the fast path: operands with disjoint boxes bypass the arrangement entirely and
//       come back bit for bit (P7, G15); a top-level piece of one operand inside a frame made of
//       the other operand's pieces is copied as an island in the frame's hole; a piece next to a
//       piece of its own operand that enters, enters too; Report::bypassedContours counted; the
//       result with the fast path equals (as a set, by xor area) the one without it.
//   B4  booleans on loose paths with the four fill rules (a doubly wound square, opposite
//       orientations): against the windings by G3.
//   B5  unite(list), intersectionArea, overlaps: unite(list) against pairwise unions by xor area;
//       intersectionArea(a, b) == intersect(a, b).area() bit for bit; overlaps with minArea.
//   B6  P19 for the booleans: with every check failing on purpose, a boolean on
//       regions returns its first operand with Status::Fallback, unite(list) the union of the
//       leading regions it could unite, intersectionArea the smaller area, overlaps true, and a
//       boolean on loose paths the empty region.
//   B7  refused input: a negative or NaN eps gives Status::InvalidInput and nothing.
//   B8  the 500-step subtract chain: a lathe stock cut by 500 moves of a
//       round insert (stadiums, along z, along slopes and facing) and of a grooving tool
//       (rectangles side by side, sharing edges with earlier cuts; spring passes over the same
//       lines). Every step Ok at attempt 0 and P4; area(stock) - area(next) =
//       intersectionArea(stock, cut) within 8 eps times the perimeters; the final stock against
//       the oracle (inside the blank and in no cut) at random points (G3, with the worst input
//       distance of a point classified wrong reported); the stock's segment count reported.
//   B9  near-coincident copies: two shapes and B the same loops moved by eps / 4,
//       eps / 2, eps and 4 eps along an axis, a diagonal and two random directions, at 2^-10, 1
//       and 2^10: the four operations, P4 (the chord rule on the written points), G3, P1.
//   B10 the fast path's copied subtrees on hard inputs: subtrees of an operand of another
//       eps (the plain path's result, P4 at the reported eps); a result of attempt 2 or 3 never
//       holds a copied subtree; two cases of the far-from-origin probe (two merged runs written
//       as one stretch; a written chord of 0.498 eps), Ok at attempt 0.
//   B11 empty operands and far spikes: a boolean or unite(list) of operands that are all empty but carry
//       an eps reports and stamps the largest operand eps (the caller's if given), not 0; a spike
//       of the output's I1 repair far from the origin (the gate's case 51582: makeRegion Ok at
//       attempt 0, then the four operations); the boolean cases of that kind are .ccl files
//       003 to 007 in tests/data/cases.
//   B12 three mutually tangent curves: three discs, each tangent to the
//       other two, with the touch points stored as vertices of both discs, of one, or of neither
//       (genThreeKissingCircles: A and B at a stored vertex of both, C between vertices), in the
//       8 orientations at every scale 2^-10 to 2^10 (forms with the touch points on one disc
//       only: 2^-10, 1, 2^10), and 300 random radius triples: makeRegion of
//       the three and the four operations of (A + B) with C, Ok at attempt 0, P4, G3, areas
//       against pi (ra^2 + rb^2 + rc^2) within 8 eps times the perimeters.
//   B13 every scale: two squares and two discs tangent inside, in [-1, 1]^2,
//       at 2^k for k = -250, -200, ..., 200 and 249 (at 2^250 their half diagonal leaves the
//       domain; two squares inside [-1/2, 1/2]^2 run at 2^250), and moved by 2^249: the four operations,
//       intersectionArea, overlaps and unite(list) Ok at attempt 0 with P4, G3 and the closed-form
//       areas; regions moved to 2^-225, 2^-235, 2^-245 by transformed(); makeRegion of a square
//       of side 2^k, k = -249 to -200 (automatic eps below 2^-250 from k = -219); a caller's eps
//       outside [2^-250, 2^250] refused by makeRegion and the booleans on paths.
//   B15 the other rows of the catalogue as operands of the booleans: a plate with a hole touching
//       its rim (with a disc, and with itself from another start vertex), the D shape and the lens,
//       the two halves of a circle and a half with its circle, concentric rings, pencils of 60
//       and of 40 and 30 thin wedges through one point and through points eps / 4, eps and 4 eps
//       apart, caps of radius Rmax / 2, Rmax and 2 Rmax, a half circle in the centre form with
//       radii 1e-6 apart: in the 8 orientations at 1 (every scale: "all"), the four operations
//       through the policy, P4 and G3, and P1 within 8 eps times the perimeters.
//   B14 two curves tangent from inside ("tangent curves" and "a hole touching its outer loop"):
//       a disc and a disc inside it tangent to it, the touch point stored as
//       a vertex of both (the same double), of the outer only, of the inner only, or of neither;
//       six reported inputs, and radii 22.5 eps apart (the two loops
//       joined at the touch point, the horns' tips cut); one pair in the 8 orientations at
//       2^-10, 1 and 2^10 in each form; 300
//       random pairs (random direction and start angles, radii down to 1e-9 R apart):
//       makeRegion of the outer disc with the inner one as a hole and the four operations of the
//       two discs, Ok at attempt 0, P4, G3, areas within 8 eps times the perimeters.
//   B16 curves tangent at one common point in any position: genTangentCircles(3) and (4)
//       turned by angles that are not quarter turns, three circles at the origin two of them 1.2
//       eps apart (a loop passed the origin twice before), five circles 1.1e-7 apart, and random
//       families (1 to 5 circles on one side of the point, 0 to 3 on the other, ratios down to 1 -
//       1e-8, the point stored on all, none or every other circle, a random turn; at 1, at a random
//       2^k, k in [-200, 200], or moved by up to 2^30; 60 families, 600 with "all"): makeRegion
//       with EvenOdd and NonZero against the windings (G3) and the closed-form areas, and the four
//       operations of the even and the odd circles, Ok at attempt 0 with P4 (no loop passing a
//       stored point twice); and the cut of a loop at a point it passes twice, on its own.
//       Two more generators of their own (seeds 11 and 23, 10 families each) in every run; with
//       the argument "b16" only the random families of B16 run, count of them from the seed
//       (t_boolean_long_b16_1 to _4: four seeds, 600 each).
//   B17 near-equal radii: circles tangent at one stored point with radii a few eps to a
//       few thousand eps apart, the verifier's six circles at 2^-20 and three families of the
//       B16 generator: makeRegion with EvenOdd (closed-form area) and NonZero, the four
//       operations, Ok at attempt 0 with P4 and G3; the family cut used.
//   B18 the wedge cut: a square and five circles tangent to its side at one point (the
//       verifier's vz_tan seed 53 family 6 case 205 at 2^-44), the square with the EvenOdd region
//       of the circles: the four operations Ok at attempt 0 with P4 and G3, and again with the
//       pin refused, the wedge cut used.
//   B19 the pin: a square and four circles tangent to its side (vz_tan seed 52 family 6
//       case 288): the four operations Ok at attempt 0 with P4 and G3, the pin used.
//       B17 to B19 each report their own cases (not counted in B16) with a GUARANTEE line.
//   B20 the wedge cut where the sides part: sixteen circles through one stored point in
//       pairs 6 to 18 eps apart and a pentagon along their common tangent (the verifier's
//       r_d17s) at 2^-201 in the orientations where the wedge cut decides, and
//       fourteen circles 6.23 eps apart with a square (va_fam_b seed 71 case 12) at 2^-38;
//       with "all" in all 8 orientations and moved to 2^-1 too: makeRegion with EvenOdd (every
//       rule in the first orientation) Ok at attempt 0 with P4 and G3, the wedge cut used. No
//       closed form: the areas checked by area(NonZero) = area(Positive) + area(Negative) and
//       the EvenOdd area the same in every orientation.
//   B21 tangent families outside the proved class of tangencies: the touch point stored on
//       none or some of the curves, arcs that end before they part, a rectangle or triangle
//       along the tangent; 12 families (60 with "all", seed sweeps t_boolean_long_b21_*).
//
// Arguments: seed, count (random points per membership test), and "all" for every scale; or
// seed, families and "b16" for the seed sweep of B16; or seed, count and "b20" for B20 alone; or
// seed, families and "b21" for the seed sweep of B21.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

#include "arr/topology.h"
#include "boolean_oracle.h"
#include "camclip/boolean.h"
#include "camclip/measure.h"
#include "check.h"
#include "gen.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;
using namespace boolcheck;

namespace {

const BoolOp kOps[4] = {BoolOp::Union, BoolOp::Intersection, BoolOp::Difference, BoolOp::Xor};

P4Counts g4;
G3Stats g3s;
long policyCases = 0;
int membershipPoints = 200;
// The scales of the catalogue ("at scales 2^-10 to 2^10"): 2^-10, 1 and 2^10 in the default suite; every
// 2^k, k = -10 to 10, with the argument "all" (t_boolean_long).
std::vector<int> g_scales{-10, 0, 10};
bool g_allScales = false;
bool sparseScale(int e) { return !g_allScales && e != -10 && e != 0 && e != 10; }

bool clean(const Report& r) { return r.status == Status::Ok && r.attempt == 0 && r.fanTies == 0; }

std::string tagOf(const std::string& name, int o, int e) { return name + " orientation " + std::to_string(o) + " scale 2^" + std::to_string(e); }

Region region(const Paths& loops, FillRule rule = FillRule::NonZero)
{
    Report rep;
    Region R = makeRegion(loops, rule, Options(), &rep);
    CHECK_MSG(clean(rep), "operand not Ok at attempt 0");
    return R;
}

// One boolean through the policy, P4 and G3.
Region run(BoolOp o, const Region& A, const Region& B, const std::string& what, Rng& rng, Report* out = nullptr)
{
    Report rep;
    const Region R = boolean(o, A, B, Options(), &rep);
    ++policyCases;
    CHECK_MSG(clean(rep), what + " " + opName(o) + ": not Ok at attempt 0");
    const P4Counts before = g4;
    checkStructure(R, rep.eps, g4);
    CHECK_MSG(g4.faults() == before.faults(), what + " " + opName(o) + ": structure (P4)");
    const Paths a = A.paths(), b = B.paths();
    std::string fault;
    g3(a, b, R, rep.eps, rng, membershipPoints, RegionOp{&a, &b, o}, g3s, &fault);
    CHECK_MSG(fault.empty(), what + " " + opName(o) + ": " + fault);
    if (out)
        *out = rep;
    return R;
}

long holes(const Region& R)
{
    long h = 0;
    for (const Contour& c : R.contours())
        h += c.depth % 2;
    return h;
}

struct Expect {
    double area;
    long loops, holes;
};

void closedForm(const std::string& name, const Paths& a, const Paths& b, const Expect (&want)[4], Rng& rng, FillRule rule = FillRule::NonZero)
{
    for (int o = 0; o < 8; ++o)
        for (int e : g_scales) {
            const Region A = region(scalePow2(orient8(a, o), e), rule);
            const Region B = region(scalePow2(orient8(b, o), e), rule);
            const double s2 = std::ldexp(1.0, 2 * e);
            for (int k = 0; k < 4; ++k) {
                Report rep;
                const Region R = run(kOps[k], A, B, tagOf(name, o, e), rng, &rep);
                const double L = perimeter(A) + perimeter(B);
                const double err = std::fabs(R.area() - want[k].area * s2) / (8.0 * rep.eps * L);
                GUARANTEE("B1 |area - closed form| / (8 eps perimeter)", err, 1.0);
                const bool counts = static_cast<long>(R.size()) == want[k].loops && holes(R) == want[k].holes;
                CHECK_MSG(counts, tagOf(name, o, e) + " " + opName(kOps[k]) + ": got " + std::to_string(R.size()) + " loops, " +
                                      std::to_string(holes(R)) + " holes");
            }
        }
}

// ---- B1, B2.

void closedForms(Rng& rng)
{
    const double pi = 3.14159265358979323846;
    {
        const Paths a{genRect(0, 0, 2, 2)}, b{genRect(1, 1, 3, 3)};
        const Expect w[4] = {{7, 1, 0}, {1, 1, 0}, {3, 1, 0}, {6, 2, 0}};
        closedForm("squares", a, b, w, rng);
    }
    {
        const double lens = 2.0 * std::acos(0.5) - 0.5 * std::sqrt(3.0);
        const Paths a{genCircle(Point{0, 0}, 1.0)}, b{genCircle(Point{1, 0}, 1.0)};
        const Expect w[4] = {{2 * pi - lens, 1, 0}, {lens, 1, 0}, {pi - lens, 1, 0}, {2 * pi - 2 * lens, 2, 0}};
        closedForm("discs", a, b, w, rng);
    }
    {
        // A plate 10 x 10 with a hole 6 x 6; B a 2 x 2 island in the hole.
        const Paths a = genPlateWithSquareHole(5.0, 3.0);
        const Paths b{genRect(-1, -1, 1, 1)};
        const Expect w[4] = {{64 + 4, 3, 1}, {0, 0, 0}, {64, 2, 1}, {68, 3, 1}};
        closedForm("island in a hole", a, b, w, rng);
    }
}

void catalogue(Rng& rng)
{
    const double pi = 3.14159265358979323846;
    for (int e : g_scales)
    for (int o = 0; o < 8; ++o) {
        const std::string on = " orientation " + std::to_string(o) + " scale 2^" + std::to_string(e);
        // The case in orientation o at scale 2^e; areas scale by s2 (G14: exactly).
        auto S = [o, e](const Paths& p) { return scalePow2(orient8(p, o), e); };
        const double s2 = std::ldexp(1.0, 2 * e);
        // Identical operands.
        {
            const Region A = region(S(Paths{genRect(0, 0, 3, 2), genCircle(Point{5, 1}, 1.0)}));
            for (int k = 0; k < 4; ++k) {
                const Region R = run(kOps[k], A, A, "identical" + on, rng);
                if (k < 2)
                    CHECK_MSG(sameLoops(R, A), "identical" + on + " " + opName(kOps[k]) + ": not A bit for bit");
                else
                    CHECK_MSG(R.empty(), "identical" + on + " " + opName(kOps[k]) + ": not empty");
            }
        }
        // Squares sharing a whole edge, part of an edge, one vertex.
        for (double shift : {0.0, 0.5, 1.0}) {
            const Paths sq = S(genTouchingSquares(1.0, shift));
            const Region A = region(Paths{sq[0]}), B = region(Paths{sq[1]});
            const std::string nm = "touching squares shift " + std::to_string(shift) + on;
            const Region U = run(BoolOp::Union, A, B, nm, rng);
            const Region I = run(BoolOp::Intersection, A, B, nm, rng);
            const Region D = run(BoolOp::Difference, A, B, nm, rng);
            const Region X = run(BoolOp::Xor, A, B, nm, rng);
            CHECK_MSG(std::fabs(U.area() - 2.0 * s2) < 1e-12 * s2 && I.empty() && std::fabs(D.area() - 1.0 * s2) < 1e-12 * s2 &&
                          std::fabs(X.area() - 2.0 * s2) < 1e-12 * s2,
                      nm + ": areas");
            CHECK_MSG(U.size() == (shift == 1.0 ? 2u : 1u), nm + ": union loops " + std::to_string(U.size()));
        }
        // A square inside the hole of a plate: touching nothing, and along the hole's edge.
        for (double x0 : {-1.0, -3.0}) {
            const Region A = region(S(genPlateWithSquareHole(5.0, 3.0)));
            const Region B = region(S(Paths{genRect(x0, -1, x0 + 2, 1)}));
            const std::string nm = "square in the hole at " + std::to_string(x0) + on;
            const Region U = run(BoolOp::Union, A, B, nm, rng);
            const Region I = run(BoolOp::Intersection, A, B, nm, rng);
            run(BoolOp::Difference, A, B, nm, rng);
            run(BoolOp::Xor, A, B, nm, rng);
            CHECK_MSG(std::fabs(U.area() - 68.0 * s2) < 1e-11 * s2 && I.empty(), nm + ": areas");
        }
        // Discs tangent from outside and from inside, at a stored vertex of both.
        {
            const Paths k2 = S(genKissingCircles(Point{0, 0}, 1.0, 2.0));
            const Region A = region(Paths{k2[0]}), B = region(Paths{k2[1]});
            const std::string nm = "kissing discs" + on;
            const Region U = run(BoolOp::Union, A, B, nm, rng);
            const Region I = run(BoolOp::Intersection, A, B, nm, rng);
            run(BoolOp::Difference, A, B, nm, rng);
            CHECK_MSG(std::fabs(U.area() - 5.0 * pi * s2) < 1e-11 * s2 && I.empty(), nm + ": areas");
        }
        {
            const Paths t2 = S(genTangentCircles(2, Point{0, 0}, 1.0, 2.0));   // radii 1 and 2, inside
            const Region A = region(Paths{t2[1]}), B = region(Paths{t2[0]});
            const std::string nm = "tangent discs inside" + on;
            const Region U = run(BoolOp::Union, A, B, nm, rng);
            const Region I = run(BoolOp::Intersection, A, B, nm, rng);
            const Region D = run(BoolOp::Difference, A, B, nm, rng);
            run(BoolOp::Xor, A, B, nm, rng);
            CHECK_MSG(std::fabs(U.area() - 4.0 * pi * s2) < 1e-11 * s2 && std::fabs(I.area() - pi * s2) < 1e-11 * s2 &&
                          std::fabs(D.area() - 3.0 * pi * s2) < 1e-11 * s2,
                      nm + ": areas");
        }
        // Concentric circles: a ring.
        {
            const Region A = region(S(Paths{genCircle(Point{1, 2}, 3.0)}));
            const Region B = region(S(Paths{genCircle(Point{1, 2}, 1.0)}));
            const std::string nm = "concentric" + on;
            const Region D = run(BoolOp::Difference, A, B, nm, rng);
            run(BoolOp::Union, A, B, nm, rng);
            run(BoolOp::Intersection, A, B, nm, rng);
            const Region X = run(BoolOp::Xor, A, B, nm, rng);
            CHECK_MSG(std::fabs(D.area() - 8.0 * pi * s2) < 1e-11 * s2 && D.size() == 2 && holes(D) == 1, nm + ": ring");
            CHECK_MSG(sameLoops(D, X), nm + ": xor is the ring");
        }
    }
}

// ---- B3.

void fastPath(Rng& rng)
{
    // Disjoint boxes: nothing enters, every loop bit for bit.
    {
        const Region A = region(Paths{genRect(0, 0, 3, 2), genCircle(Point{10, 1}, 1.0)});
        const Region B = region(Paths{genRoundedRect(Point{5, 6}, 2.0, 1.0, 0.5)});
        Report rep;
        const Region U = boolean(BoolOp::Union, A, B, Options(), &rep);
        CHECK(clean(rep));
        CHECK_MSG(rep.bypassedContours == 3, "disjoint: bypassed " + std::to_string(rep.bypassedContours));
        bool all = U.size() == 3;
        for (const Region* X : {&A, &B})
            for (const Contour& c : X->contours()) {
                bool found = false;
                for (const Contour& d : U.contours())
                    if (d.path.v.size() == c.path.v.size()) {
                        bool same = true;
                        for (std::size_t j = 0; same && j < c.path.v.size(); ++j)
                            same = sameBitsD(c.path.v[j].p.x, d.path.v[j].p.x) && sameBitsD(c.path.v[j].p.y, d.path.v[j].p.y) &&
                                   sameBitsD(c.path.v[j].bulge, d.path.v[j].bulge);
                        found = found || same;
                    }
                all = all && found;
            }
        CHECK_MSG(all, "disjoint union: every loop bit for bit (G15, P7)");
        GUARANTEE("B3 disjoint operands not passed through bit for bit", all ? 0.0 : 1.0, 0.0);
        Report r2;
        const Region I = intersect(A, B, Options(), &r2);
        CHECK(I.empty() && clean(r2) && r2.bypassedContours == 3);
        const Region D = subtract(A, B, Options(), &r2);
        CHECK(sameLoops(D, A) && clean(r2));
        const Region D2 = subtract(B, A, Options(), &r2);
        CHECK(sameLoops(D2, B) && clean(r2));
        CHECK(tolerance(Box{0, 0, 11, 7}) == U.tolerance());
    }
    // The frame: B is four bars round a hole, A a square in the middle of it and a square far out.
    for (int o = 0; o < 8; ++o) {
        const std::string on = " orientation " + std::to_string(o);
        const Region B = region(orient8(Paths{genRect(0, 0, 10, 2), genRect(0, 8, 10, 10)}, o));
        const Region A = region(orient8(Paths{genRect(0, 1, 2, 9), genRect(8, 1, 10, 9), genRect(4, 4, 6, 6), genRect(20, 0, 21, 1)}, o));
        Report rep;
        const Region U = run(BoolOp::Union, A, B, "frame" + on, rng, &rep);
        CHECK_MSG(rep.bypassedContours == 2, "frame" + on + ": bypassed " + std::to_string(rep.bypassedContours));
        // The frame (outer and its hole), the island in the hole, the far square.
        int islands = 0;
        for (const Contour& c : U.contours())
            if (c.depth == 2)
                ++islands;
        CHECK_MSG(U.size() == 4 && islands == 1 && std::fabs(U.area() - (64 + 4 + 1)) < 1e-11,
                  "frame" + on + ": the island is not a child of the frame's hole");
        // Without the fast path (the same loops as loose paths): the same set.
        Report rl;
        const Region L = boolean(BoolOp::Union, A.paths(), B.paths(), FillRule::NonZero, Options(), &rl);
        Report rx;
        const Region X = exclusiveOr(U, L, Options(), &rx);
        GUARANTEE("B3 xor area of the fast path and the plain path / (8 eps perimeter)",
                  X.area() / (8.0 * rx.eps * (perimeter(U) + perimeter(L))), 1.0);
    }
    // The same operand: a piece next to a piece of its own operand that enters enters too.
    {
        const Region A2 = region(Paths{genRect(0, 0, 2, 2), genRect(2, 3, 4, 5)});                     // two loops
        const Region B = region(Paths{genRect(1, 1, 3, 1.5)});
        Report rep;
        run(BoolOp::Difference, A2, B, "own operand", rng, &rep);
        CHECK_MSG(rep.bypassedContours == 1, "own operand far: bypassed " + std::to_string(rep.bypassedContours));
        const Region A3 = region(Paths{genRect(0, 0, 2, 2), genRect(2, 2, 4, 4)});                      // touching at (2, 2)
        run(BoolOp::Difference, A3, B, "own operand touching", rng, &rep);
        CHECK_MSG(rep.bypassedContours == 0, "own operand touching: bypassed " + std::to_string(rep.bypassedContours));
    }
}

// ---- B4.

void loosePaths(Rng& rng)
{
    // A square wound twice (counter-clockwise), and a square wound once clockwise.
    Path twice = genRect(0, 0, 4, 4);
    {
        const std::size_t n = twice.v.size();
        for (std::size_t i = 0; i < n; ++i)
            twice.v.push_back(twice.v[i]);
    }
    const Paths subject{twice};
    const Paths clip{reversedCopy(genRect(2, 2, 6, 6))};
    const FillRule rules[4] = {FillRule::NonZero, FillRule::EvenOdd, FillRule::Positive, FillRule::Negative};
    for (FillRule rule : rules)
        for (BoolOp o : kOps) {
            Report rep;
            const Region R = boolean(o, subject, clip, rule, Options(), &rep);
            ++policyCases;
            CHECK_MSG(clean(rep), std::string("loose ") + opName(o) + ": not Ok");
            checkStructure(R, rep.eps, g4);
            auto inside = [&](Point q) {
                auto in = [&](int w) {
                    switch (rule) {
                    case FillRule::NonZero: return w != 0;
                    case FillRule::EvenOdd: return (w & 1) != 0;
                    case FillRule::Positive: return w > 0;
                    case FillRule::Negative: return w < 0;
                    }
                    return false;
                };
                return op(o, in(refWinding(subject, q)), in(refWinding(clip, q)));
            };
            std::string fault;
            g3(subject, clip, R, rep.eps, rng, membershipPoints, inside, g3s, &fault);
            CHECK_MSG(fault.empty(), std::string("loose ") + opName(o) + ": " + fault);
        }
}

// ---- B5.

void listAndArea(Rng& rng)
{
    std::vector<Region> discs;
    for (int i = 0; i < 12; ++i)
        discs.push_back(region(Paths{genCircle(Point{1.5 * i, 0.25 * (i % 3)}, 1.0)}));
    discs.push_back(region(Paths{genRect(100, 100, 101, 101)}));   // far: bypassed
    Report rep;
    const Region U = unite(discs, Options(), &rep);
    ++policyCases;
    CHECK(clean(rep));
    CHECK_MSG(rep.bypassedContours == 1, "unite(list): bypassed " + std::to_string(rep.bypassedContours));
    checkStructure(U, rep.eps, g4);
    Region acc = discs[0];
    for (std::size_t i = 1; i < discs.size(); ++i)
        acc = unite(acc, discs[i]);
    Report rx;
    const Region X = exclusiveOr(U, acc, Options(), &rx);
    const double L = perimeter(U) + perimeter(acc);
    GUARANTEE("B5 xor area of unite(list) and the pairwise unions / (8 eps perimeter)", X.area() / (8.0 * rx.eps * L), 1.0);
    CHECK(U.size() == 2);
    Paths all;
    for (const Region& d : discs)
        for (const Path& p : d.paths())
            all.push_back(p);
    std::string fault;
    g3(all, Paths(), U, rep.eps, rng, membershipPoints, [&](Point q) { return refWinding(all, q) != 0; }, g3s, &fault);
    CHECK_MSG(fault.empty(), "unite(list): " + fault);

    // intersectionArea equals the area of the intersection bit for bit; overlaps compares it.
    for (int i = 0; i + 1 < 12; ++i) {
        const double s = intersectionArea(discs[static_cast<std::size_t>(i)], discs[static_cast<std::size_t>(i + 1)]);
        const double t = intersect(discs[static_cast<std::size_t>(i)], discs[static_cast<std::size_t>(i + 1)]).area();
        CHECK_MSG(sameBitsD(s, t), "intersectionArea differs from intersect().area()");
        CHECK(overlaps(discs[static_cast<std::size_t>(i)], discs[static_cast<std::size_t>(i + 1)], 0.5 * s));
        CHECK(!overlaps(discs[static_cast<std::size_t>(i)], discs[static_cast<std::size_t>(i + 1)], s));
    }
    CHECK(intersectionArea(discs[0], discs[12]) == 0.0);
    CHECK(!overlaps(discs[0], discs[12], 0.0));
    // Two squares sharing an edge overlap in no area.
    const Paths sq = genTouchingSquares(1.0, 0.0);
    CHECK(intersectionArea(region(Paths{sq[0]}), region(Paths{sq[1]})) == 0.0);
    CHECK(unite(std::vector<Region>()).empty());
}

// ---- B6, B7.

void fallbacks()
{
    const Region A = region(Paths{genRect(0, 0, 2, 2)});
    const Region B = region(Paths{genRect(1, 1, 3, 3)});
    const Region C = region(Paths{genRect(2.5, 0, 4, 2)});
    for (BoolOp o : kOps) {
        detail::setTopologyCheckFailForTest(4);
        Report rep;
        const Region R = boolean(o, A, B, Options(), &rep);
        detail::setTopologyCheckFailForTest(-1);
        CHECK_MSG(rep.status == Status::Fallback && R.status() == Status::Fallback && sameLoops(R, A),
                  std::string("P19 ") + opName(o) + ": not the first operand with Fallback");
        GUARANTEE("B6 P19 booleans not returning their safe result", rep.status == Status::Fallback && sameLoops(R, A) ? 0.0 : 1.0, 0.0);
    }
    {
        // unite(list): the list call fails (4 attempts), then A + B succeeds, then (A + B) + C fails.
        detail::setTopologyCheckFailForTest(4);
        Report rep;
        const std::vector<Region> list{A, B, C};
        // After the first four failures the pairwise unions run with the checks on again, so the
        // safe result is the whole union; with eight failures the first pairwise union fails too.
        const Region R = unite(list, Options(), &rep);
        detail::setTopologyCheckFailForTest(-1);
        CHECK_MSG(rep.status == Status::Fallback && R.status() == Status::Fallback && std::fabs(R.area() - 9.5) < 1e-12,
                  "P19 unite(list): not the union of the leading regions");
        detail::setTopologyCheckFailForTest(8);
        const Region R2 = unite(list, Options(), &rep);
        detail::setTopologyCheckFailForTest(-1);
        CHECK_MSG(rep.status == Status::Fallback && sameLoops(R2, A), "P19 unite(list): not the first region");
    }
    {
        const Region small = region(Paths{genRect(1, 1, 2, 1.5)});
        detail::setTopologyCheckFailForTest(4);
        const double s = intersectionArea(A, small);
        detail::setTopologyCheckFailForTest(4);
        const bool ov = overlaps(A, B, 100.0);
        detail::setTopologyCheckFailForTest(4);
        Report rep;
        const Region L = boolean(BoolOp::Union, A.paths(), B.paths(), FillRule::NonZero, Options(), &rep);
        detail::setTopologyCheckFailForTest(-1);
        CHECK_MSG(s == 0.5, "P19 intersectionArea: not the smaller area");
        CHECK_MSG(ov, "P19 overlaps: not true");
        CHECK_MSG(L.empty() && rep.status == Status::Fallback, "P19 loose paths: not empty with Fallback");
    }
    for (double bad : {-1.0, std::nan("")}) {
        Options o;
        o.eps = bad;
        Report rep;
        const Region R = boolean(BoolOp::Union, A, B, o, &rep);
        CHECK(R.empty() && rep.status == Status::InvalidInput && R.status() == Status::InvalidInput);
        CHECK(intersectionArea(A, B, o) == 0.0 && !overlaps(A, B, 0.0, o));
        CHECK(unite(std::vector<Region>{A, B}, o).status() == Status::InvalidInput);
    }
}

// ---- B8: the 500-step subtract chain.

// The region swept by a disc of radius r from a to b (a != b): two lines and two half turns.
Path stadium(Point a, Point b, double r)
{
    const double dx = b.x - a.x, dy = b.y - a.y, d = std::hypot(dx, dy), nx = -dy / d * r, ny = dx / d * r;
    Path st;
    st.closed = true;
    auto vx = [&](double x, double y, double bulge) {
        camclip::Vertex v;
        v.p = Point{x, y};
        v.bulge = bulge;
        st.v.push_back(v);
    };
    vx(a.x - nx, a.y - ny, 0.0);
    vx(b.x - nx, b.y - ny, 1.0);
    vx(b.x + nx, b.y + ny, 0.0);
    vx(a.x + nx, a.y + ny, 1.0);
    return st;
}

void subtractChain(Rng& rng)
{
    const Path blank = genRect(0, 0, 100, 30);
    Region stock = region(Paths{blank});
    std::vector<Path> cuts;
    const double r = 0.8;
    // The moves: 500 in all, in groups that share edges with earlier ones.
    double xEnd = 10.0;
    int level = 0;
    while (cuts.size() < 500) {
        const double y = 30.0 - 0.75 * ((level % 36) + 1);
        const double x0 = 103.0, x1 = xEnd + 0.4 * (level % 36) + 7.0 * (level / 36);
        // A roughing pass along z: the stadium of the insert from x0 to x1, bottom at y.
        cuts.push_back(genSlot(Point{0.5 * (x0 + x1), y + r}, x0 - x1, 2 * r));
        // A spring pass over the same lines, shorter.
        cuts.push_back(genSlot(Point{0.5 * (x0 + x1 + 5.0), y + r}, x0 - x1 - 5.0, 2 * r));
        // Grooves side by side under the pass: rectangles sharing their vertical edges, and their
        // top on the line of the pass.
        for (int g = 0; g < 3; ++g) {
            const double gx = x1 + 6.0 + 3.0 * g + 0.5 * (level % 4);
            cuts.push_back(genRect(gx, y - 1.0, gx + 3.0, y));
        }
        // A sloped move of the insert, and a facing move at the end of the pass.
        const double ax = x1 + 20.0 + (level % 7), ay = y - 0.5;
        cuts.push_back(stadium(Point{ax, ay}, Point{ax + 6.0, y + 0.7}, r));
        cuts.push_back(stadium(Point{x1 - r, y + 3.0}, Point{x1 - r, y + r}, r));
        ++level;
    }
    cuts.resize(500);
    long steps = 0, maxSegments = 0;
    double worstArea = 0.0;
    for (const Path& c : cuts) {
        const Region cut = region(Paths{c});
        Report ri;
        const double lost = intersectionArea(stock, cut, Options(), &ri);
        Report rep;
        const Region next = subtract(stock, cut, Options(), &rep);
        ++steps;
        ++policyCases;
        CHECK_MSG(clean(rep) && clean(ri), "chain step " + std::to_string(steps) + ": not Ok at attempt 0");
        const P4Counts before = g4;
        checkStructure(next, rep.eps, g4);
        CHECK_MSG(g4.faults() == before.faults(), "chain step " + std::to_string(steps) + ": structure (P4)");
        const double L = perimeter(stock) + perimeter(cut);
        const double err = std::fabs(stock.area() - next.area() - lost) / (8.0 * rep.eps * L);
        worstArea = std::max(worstArea, err);
        GUARANTEE("B8 chain |area(stock) - area(next) - intersectionArea| / (8 eps perimeter)", err, 1.0);
        stock = next;
        maxSegments = std::max(maxSegments, static_cast<long>(stock.segmentCount()));
    }
    std::printf("B8: %ld steps, the stock has %zu loops and %zu segments at the end, at most %ld\n", steps, stock.size(),
                stock.segmentCount(), maxSegments);
    GUARANTEE("B8 chain stock segments (most over the run)", static_cast<double>(maxSegments), 2000.0);
    // The final stock against the oracle.
    Paths inputs{blank};
    for (const Path& c : cuts)
        inputs.push_back(c);
    const Paths fin = stock.paths();
    G3Stats s;
    const double eps = stock.tolerance();
    for (int i = 0; i < 20 * membershipPoints; ++i) {
        const Point q{rng.uniform(-1.0, 104.0), rng.uniform(-1.0, 31.0)};
        long double d = refDistance(inputs, q);
        if (!(d > 0) || !(refDistance(fin, q) > 0))
            continue;
        bool want = refWinding(blank, q) != 0;
        for (const Path& c : cuts)
            if (want && refWinding(c, q) != 0)
                want = false;
        const bool got = !fin.empty() && refWinding(fin, q) != 0;
        ++s.points;
        if (got != want) {
            const double de = static_cast<double>(d / eps);
            s.worstWrong = std::max(s.worstWrong, de);
            if (de > 4.0)
                ++s.wrong;
        }
    }
    std::printf("B8: %ld membership points of the final stock, %ld classified wrong beyond 4 eps\n", s.points, s.wrong);
    CHECK_MSG(s.wrong == 0, "B8: the final stock differs from the blank minus the cuts");
    GUARANTEE("B8 chain final membership: worst input distance of a wrong point [eps]", s.worstWrong, 4.0);
}

Path moveBy(const Path& p, double dx, double dy)
{
    Path q = p;
    for (camclip::Vertex& v : q.v)
        v.p = Point{v.p.x + dx, v.p.y + dy};
    return q;
}

// ---- B9: near-coincident copies (11.4: copies eps / 4, eps / 2, eps and 4 eps apart).

void nearCopies(Rng& rng)
{
    const double pi = 3.14159265358979323846;
    const Paths shapes[2] = {Paths{genCircle(Point{5, 5}, 3.0), genRoundedRect(Point{12, 5}, 3.0, 2.0, 0.5)},
                             genPlateWithSquareHole(4.0, 2.0)};
    long cases = 0;
    for (int e : g_scales)
        for (int sh = 0; sh < 2; ++sh) {
            const Region A = region(scalePow2(shapes[sh], e));
            const double eps = A.tolerance();
            for (double k : {0.25, 0.5, 1.0, 4.0})
                for (int d = 0; d < 4; ++d) {
                    // Along an axis, a diagonal, and two random directions.
                    const double theta = d == 0 ? 0.0 : d == 1 ? 0.25 * pi : rng.uniform(0.0, 2.0 * pi);
                    const double dx = k * eps * std::cos(theta), dy = k * eps * std::sin(theta);
                    Paths moved;
                    for (const Path& p : A.paths())
                        moved.push_back(moveBy(p, dx, dy));
                    const Region B = region(moved);
                    const std::string nm = "near copy " + std::to_string(k) + " eps direction " + std::to_string(theta) +
                                           " shape " + std::to_string(sh) + " scale 2^" + std::to_string(e);
                    double area[4];
                    double reps = 0.0;
                    for (int i = 0; i < 4; ++i) {
                        Report rep;
                        area[i] = run(kOps[i], A, B, nm, rng, &rep).area();
                        reps = rep.eps;
                    }
                    ++cases;
                    // P1 on the copies: the identities within 8 eps times the perimeters.
                    const double L = perimeter(A) + perimeter(B);
                    const double err = std::max(std::fabs(area[0] + area[1] - A.area() - B.area()),
                                                std::fabs(area[2] - (A.area() - area[1]))) / (8.0 * reps * L);
                    GUARANTEE("B9 near-coincident copies: P1 area identities / (8 eps perimeter)", err, 1.0);
                }
        }
    std::printf("B9: %ld near-coincident copies, 4 operations each\n", cases);
}

// ---- B10: the fast path's copied subtrees, each on an input that tests it.

Paths farCrossingLoops(std::uint64_t seed, std::uint64_t k, int which)
{
    // p_boolean's family F7 as the verifier's probe drew it (seed, case k), moved by
    // (1.37, -0.71) 2^40 times the size 10.
    Rng r = Rng(seed).fork(k);
    (void)r.coin();
    (void)r.coin();
    const Path a = randomCrossingLoop(r, 5 + r.range(0, 10), Box{0, 0, 10, 10}, 0.3);
    const Path b = randomCrossingLoop(r, 5 + r.range(0, 10), Box{0, 0, 10, 10}, 0.3);
    const double ox = std::ldexp(10.0, 40) * 1.37, oy = std::ldexp(10.0, 40) * -0.71;
    return Paths{moveBy(which == 0 ? a : b, ox, oy)};
}

void copiedSubtrees(Rng& rng)
{
    // 1. The eps of copied subtrees (fastpath.h item 4): A's own eps is far below the operation's
    //    (a thin strip 1 x 3e-5 and a square with a segment 2e-5 long), B far away. The result is
    //    that of the plain path (no subtree copied), P4 at the reported eps.
    {
        Paths a{genRect(0, 0, 1, 3e-5)};
        Path sq = genRect(2, 0, 3, 1);
        Path q;
        q.closed = true;
        q.v.push_back(sq.v[0]);
        camclip::Vertex v = sq.v[0];
        const double dx = sq.v[1].p.x - sq.v[0].p.x, dy = sq.v[1].p.y - sq.v[0].p.y, d = std::hypot(dx, dy);
        v.p = Point{sq.v[0].p.x + 2e-5 * dx / d, sq.v[0].p.y + 2e-5 * dy / d + 1e-6};
        q.v.push_back(v);
        for (std::size_t i = 1; i < sq.v.size(); ++i)
            q.v.push_back(sq.v[i]);
        a.push_back(q);
        const Region A = region(a);
        const Region B = region(Paths{genRect(1e6, 1e6, 1e6 + 1, 1e6 + 1)});
        CHECK(A.size() == 2 && A.tolerance() < 1e-9);
        for (BoolOp o : {BoolOp::Union, BoolOp::Difference, BoolOp::Xor}) {
            Report rep;
            const Region R = run(o, A, B, "B10 fast path eps", rng, &rep);
            const Region L = boolean(o, A.paths(), B.paths(), FillRule::NonZero);
            CHECK_MSG(sameLoops(R, L), std::string("B10 fast path eps ") + opName(o) + ": not the plain path's result");
        }
        Report rl;
        const Region U = unite(std::vector<Region>{A, B}, Options(), &rl);
        checkStructure(U, rl.eps, g4);
        CHECK_MSG(clean(rl) && U.size() == 2 && sameLoops(U, boolean(BoolOp::Union, A.paths(), B.paths(), FillRule::NonZero)),
                  "B10 unite(list) of operands of other eps");
        Options opt;
        opt.eps = 1e-3;
        Report rc;
        const Region D = subtract(A, B, opt, &rc);
        const P4Counts before = g4;
        checkStructure(D, rc.eps, g4);
        CHECK_MSG(clean(rc) && g4.faults() == before.faults() && D.size() == 1, "B10 subtract with the caller's eps 1e-3");
    }
    // 2. Attempt 2 (fastpath.h item 5; the verifier's probe): a square bypassed 8.25 or 12 eps
    //    from a thin triangle, with the checks failing on purpose so that the arrangement is
    //    made at attempt 2 (noding at 16 eps): a result of attempt 2 or 3 has no copied subtree,
    //    and P4 and G3 hold at the eps it reports.
    {
        const double eps = std::ldexp(1.0, -28);
        const Region B = region(Paths{genRect(-10, -10, 10, 0)});
        long bad = 0, runs = 0, late = 0;
        for (double hk : {1.0, 4.0})
            for (double gk : {8.25, 12.0})
                for (int fails : {2, 3})
                    for (BoolOp o : kOps) {
                        const double h = hk * eps, gap = gk * eps;
                        const Region A = region(Paths{genPolygon({Point{-1, -1}, Point{1, -1}, Point{1, h}}), genRect(1 + gap, gap, 3, 2)});
                        detail::setTopologyCheckFailForTest(fails);
                        Report rep;
                        const Region R = boolean(o, A, B, Options(), &rep);
                        detail::setTopologyCheckFailForTest(-1);
                        const P4Counts before = g4;
                        checkStructure(R, rep.eps, g4);
                        const Paths la = A.paths(), lb = B.paths();
                        std::string fault;
                        g3(la, lb, R, rep.eps, rng, membershipPoints, RegionOp{&la, &lb, o}, g3s, &fault);
                        ++runs;
                        // The first run bypasses the square and is made at attempt 2 or 3, so
                        // the operation runs again with every subtree entering (here at attempt
                        // 0, the failures used up): the copied square is never the result.
                        if (rep.attempt >= 2)
                            ++late;
                        const bool ok = (rep.attempt < 2 || rep.bypassedContours == 0) && g4.faults() == before.faults() &&
                                        fault.empty() && (rep.status == Status::Ok || rep.status == Status::Repaired) &&
                                        rep.bypassedContours == 0;
                        if (!ok)
                            ++bad;
                        CHECK_MSG(ok, std::string("B10 attempt ") + std::to_string(fails) + " " + opName(o) + " h " + std::to_string(hk) +
                                          " gap " + std::to_string(gk) + ": status " + std::to_string(static_cast<int>(rep.status)) +
                                          " attempt " + std::to_string(rep.attempt) + " bypassed " + std::to_string(rep.bypassedContours) +
                                          " " + fault);
                    }
        std::printf("B10: %ld operations with the checks failing, %ld made at attempt 2 or 3\n", runs, late);
        GUARANTEE("B10 results of attempt 2 or 3 with copied subtrees, or failing P4 or G3", static_cast<double>(bad), 0.0);
    }
    // 3. Far from the origin (the verifier's probe, seed 21): case 545, whose intersection needed
    //    attempt 2 (two merged runs between the same two vertices, written as one stretch twice),
    //    and case 5, whose intersection and xor wrote a chord of 0.498 eps (an input point and a
    //    computed point placed in the caller's frame).
    for (std::uint64_t k : {545ull, 5ull}) {
        const Region A = makeRegion(farCrossingLoops(21, k, 0), FillRule::EvenOdd);
        const Region B = makeRegion(farCrossingLoops(21, k, 1), FillRule::EvenOdd);
        CHECK(A.status() == Status::Ok && B.status() == Status::Ok && A.tolerance() == 0.0625);
        const std::string nm = "B10 far case " + std::to_string(k);
        for (BoolOp o : kOps)
            run(o, A, B, nm, rng);
    }
}

// ---- B11: empty operands and far spikes.

void emptyOperands(Rng& rng)
{
    // Operands that are all empty but carry an eps (the verifier's pencil probe): thin wedges far
    // from the origin, which makeRegion drops as I4 slivers at their eps of 0.0625. A boolean or
    // unite(list) of them reports, and stamps on its empty result, the largest operand eps (the
    // caller's eps if given); it was 0.
    const double pi = 3.14159265358979323846;
    const double ox = std::ldexp(10.0, 40) * 1.37, oy = std::ldexp(10.0, 40) * -0.71;
    std::vector<Region> wedges;
    double most = 0.0;
    for (int i = 0; i < 3; ++i) {
        const double a0 = 2 * pi * i / 60, a1 = a0 + 0.3 * 2 * pi / 60;
        const Path w = shifted(genPolygon({Point{0, 0}, Point{5 * std::cos(a0), 5 * std::sin(a0)}, Point{5 * std::cos(a1), 5 * std::sin(a1)}}), ox, oy);
        wedges.push_back(region(Paths{w}));
        CHECK_MSG(wedges.back().empty() && wedges.back().tolerance() > 0.0, "B11 the wedge is not an empty region with an eps");
        most = std::max(most, wedges.back().tolerance());
    }
    long bad = 0;
    auto expect = [&](const Region& R, const Report& rep, double want, const std::string& what) {
        const bool ok = clean(rep) && R.empty() && rep.eps == want && R.tolerance() == want && R.status() == Status::Ok;
        if (!ok)
            ++bad;
        char buf[160];
        std::snprintf(buf, sizeof buf, ": eps %.17g, tolerance %.17g, want %.17g", rep.eps, R.tolerance(), want);
        CHECK_MSG(ok, what + buf);
    };
    {
        Report rep;
        const Region U = unite(wedges, Options(), &rep);
        expect(U, rep, most, "B11 unite(list) of empty regions");
    }
    for (BoolOp o : kOps) {
        Report rep;
        const Region R = run(o, wedges[0], wedges[1], "B11 empty operands", rng, &rep);
        expect(R, rep, std::max(wedges[0].tolerance(), wedges[1].tolerance()), std::string("B11 ") + opName(o) + " of empty regions");
        Options opt;
        opt.eps = 1e-3;
        Report rc;
        const Region C = boolean(o, wedges[0], wedges[1], opt, &rc);
        expect(C, rc, 1e-3, std::string("B11 ") + opName(o) + " of empty regions, the caller's eps");
    }
    {
        Report rep;
        const Region D = intersect(Region(), Region(), Options(), &rep);
        expect(D, rep, 0.0, "B11 intersection of two default regions");
    }
    // A spike of the I1 repair (p_boolean seed 7 case 51582, family 6 moved far
    // from the origin as P9 moves it): makeRegion of a circle and two rounded rectangles under
    // EvenOdd, eps 0.0625. Two arcs of one output loop leave a vertex nearly tangent, curving to
    // the same side; the longest chords at that vertex, each chosen alone, would cross the other
    // arc. The chords are chosen together: Ok at attempt 0. Then the
    // four operations with the case's B, through the policy, P4 and G3.
    {
        auto moved = [&](std::vector<std::vector<double>> pts) {
            Path p;
            p.closed = true;
            for (std::size_t i = 0; i < pts.size(); ++i) {
                camclip::Vertex v;
                v.p = Point{pts[i][0] + ox, pts[i][1] + oy};
                v.bulge = pts[i][2];
                p.v.push_back(v);
            }
            return p;
        };
        const Paths a{moved({{4.1422564473105563, 2.6854486654559979, 1}, {7.9853861708722089, 2.6854486654559979, 1}}),
                      moved({{6.5279041133863691, 6.549911868824605, 0},
                             {8.6587845942226878, 6.549911868824605, 0.41421356237309515},
                             {9.5933443538045289, 7.4844716284064461, 0},
                             {9.5933443538045289, 7.6153521092427638, 0.41421356237309515},
                             {8.6587845942226878, 8.549911868824605, 0},
                             {6.5279041133863691, 8.549911868824605, 0.41421356237309515},
                             {5.593344353804528, 7.6153521092427638, 0},
                             {5.593344353804528, 7.4844716284064461, 0.41421356237309515}}),
                      moved({{5.5035766519621525, 6.5684498449719637, 0},
                             {8.7809324918861158, 6.5684498449719637, 0.41421356237309515},
                             {9.1422545719241342, 6.9297719250099821, 0},
                             {9.1422545719241342, 8.2071277649339454, 0.41421356237309515},
                             {8.7809324918861158, 8.5684498449719637, 0},
                             {5.5035766519621525, 8.5684498449719637, 0.41421356237309515},
                             {5.1422545719241342, 8.2071277649339454, 0},
                             {5.1422545719241342, 6.9297719250099821, 0.41421356237309515}})};
        const Paths b{moved({{6.7045293665874137, 3.9587860673922668, 0},
                             {6.9693813256634325, 3.9587860673922668, 0.41421356237309515},
                             {8.3369553461254231, 5.3263600878542574, 0},
                             {8.3369553461254231, 5.5912120469302762, 0.41421356237309515},
                             {6.9693813256634325, 6.9587860673922668, 0},
                             {6.7045293665874137, 6.9587860673922668, 0.41421356237309515},
                             {5.3369553461254231, 5.5912120469302762, 0},
                             {5.3369553461254231, 5.3263600878542574, 0.41421356237309515}})};
        Report ra;
        const Region A = makeRegion(a, FillRule::EvenOdd, Options(), &ra);
        const P4Counts before = g4;
        checkStructure(A, ra.eps, g4);
        const bool ok = clean(ra) && ra.eps == 0.0625 && g4.faults() == before.faults();
        if (!ok)
            ++bad;
        CHECK_MSG(ok, "B11 makeRegion of the far spike case: status " + std::to_string(static_cast<int>(ra.status)) + " attempt " +
                          std::to_string(ra.attempt));
        const Region B = region(b, FillRule::EvenOdd);
        for (BoolOp o : kOps)
            run(o, A, B, "B11 far spike case", rng);
    }
    std::printf("B11: %zu empty operands with eps %.17g\n", wedges.size(), most);
    GUARANTEE("B11 results of empty operands without the operands' (or the caller's) eps, or the spike not Ok", static_cast<double>(bad), 0.0);
}

// ---- B12: three mutually tangent curves (a catalogue row).

// A closed loop of arcs about c through the given points, each at the given angle about c (the
// points are on the circle of radius r about c up to their rounding); the angles increase from
// the first and end less than a full turn after it, no two consecutive more than half a turn
// apart, so every bulge tan(sweep / 4) is at most 1.
Path loopThrough(const std::vector<std::pair<double, Point>>& at)
{
    const double twoPi = 6.28318530717958647692;
    Path p;
    p.closed = true;
    for (std::size_t i = 0; i < at.size(); ++i) {
        const double a1 = i + 1 < at.size() ? at[i + 1].first : at[0].first + twoPi;
        camclip::Vertex v;
        v.p = at[i].second;
        v.bulge = std::tan((a1 - at[i].first) / 4.0);
        p.v.push_back(v);
    }
    return p;
}

// The three discs of genThreeKissingCircles(ra, rb, rc) (A at the origin, B at (ra + rb, 0), C
// above), with their touch points stored or not: form 0 is genThreeKissingCircles (A and B touch
// at a stored vertex of both, C touches A and B between vertices of both); form 1 stores every
// touch point as a vertex of both discs (the same double); form 2 stores the touch points on C
// only (between vertices of A and B, and A and B as in form 0); form 3 stores them on A and B
// only (C as in form 0).
Paths threeTangent(double ra, double rb, double rc, int form)
{
    const double pi = 3.14159265358979323846;
    const Paths base = genThreeKissingCircles(ra, rb, rc);
    if (form == 0)
        return base;
    const double ab = ra + rb, ac = ra + rc, bc = rb + rc;
    const double cx = (ab * ab + (ra - rb) * (ab + 2.0 * rc)) / (2.0 * ab);
    const double cy = std::sqrt((ac - cx) * (ac + cx));
    const Point tab{ra, 0.0}, tac{ra * cx / ac, ra * cy / ac}, tbc{ab + rb * (cx - ab) / bc, rb * cy / bc};
    const double thAC = std::atan2(cy, cx), thBC = std::atan2(cy, cx - ab);
    const double thCA = std::atan2(-cy, -cx), thCB = std::atan2(-cy, ab - cx);
    const double mid = 0.5 * (thCB + thCA + 2.0 * pi);
    const Path A = loopThrough({{0.0, tab}, {thAC, tac}, {pi, Point{-ra, 0.0}}});
    const Path B = loopThrough({{0.0, Point{ab + rb, 0.0}}, {thBC, tbc}, {pi, tab}});
    const Path C = loopThrough({{thCA, tac}, {thCB, tbc}, {mid, Point{cx + rc * std::cos(mid), cy + rc * std::sin(mid)}}});
    if (form == 1)
        return Paths{A, B, C};
    if (form == 2)
        return Paths{base[0], base[1], C};
    return Paths{A, B, base[2]};
}

long g_b12Cases = 0, g_b12Bad = 0;
double g_b12Area = 0.0;

// makeRegion of the three, and the four operations of (A + B) with C, at attempt 0, P4
// (I1 exactly), G3, and the areas against pi (ra^2 + rb^2 + rc^2) and pi (ra^2 + rb^2) within 8 eps
// times the perimeters (B1's unit; measured).
void threeTangentCase(const Paths& t3, double ra, double rb, double rc, double s2, const std::string& nm, Rng& rng)
{
    const double pi = 3.14159265358979323846;
    ++g_b12Cases;
    const long failsBefore = state().failures;
    Report rm;
    const Region M = makeRegion(t3, FillRule::NonZero, Options(), &rm);
    const P4Counts before = g4;
    checkStructure(M, rm.eps, g4);
    CHECK_MSG(clean(rm) && g4.faults() == before.faults(),
              nm + ": makeRegion status " + std::to_string(static_cast<int>(rm.status)) + " attempt " + std::to_string(rm.attempt));
    const double all = pi * (ra * ra + rb * rb + rc * rc) * s2, ab = pi * (ra * ra + rb * rb) * s2;
    const Region A = region(Paths{t3[0], t3[1]}), C = region(Paths{t3[2]});
    const double L = perimeter(A) + perimeter(C);
    g_b12Area = std::max(g_b12Area, std::fabs(M.area() - all) / (8.0 * rm.eps * L));
    const double want[4] = {all, 0.0, ab, all};
    for (int k = 0; k < 4; ++k) {
        Report rep;
        const Region R = run(kOps[k], A, C, nm, rng, &rep);
        g_b12Area = std::max(g_b12Area, std::fabs(R.area() - want[k]) / (8.0 * rep.eps * L));
    }
    if (state().failures != failsBefore)
        ++g_b12Bad;
}

void threeTangent(Rng& rng)
{
    // The catalogue row in the 8 orientations at every scale from 2^-10 to 2^10, in the four forms
    // (the touch points at stored vertices of both, of one, of neither). Form 0 in orientations
    // 0 and 2 is the hard one: the two loops meet at a stored vertex of both.
    const int saved = membershipPoints;
    membershipPoints = 24;
    // Forms 0 and 1 at every scale; forms 2 and 3 at 2^-10, 1 and 2^10 (time).
    for (int form = 0; form < 4; ++form)
        for (int e = -10; e <= 10; ++e)
            for (int o = 0; o < 8; ++o) {
                if (form >= 2 && sparseScale(e))
                    continue;
                const Paths t3 = scalePow2(orient8(threeTangent(1.0, 2.0, 0.5, form), o), e);
                threeTangentCase(t3, 1.0, 2.0, 0.5, std::ldexp(1.0, 2 * e), "B12 three tangent discs form " + std::to_string(form) +
                                 " orientation " + std::to_string(o) + " scale 2^" + std::to_string(e), rng);
            }
    // Random radius triples (the verifier's scan: 47 of 300 makeRegion calls and 94 of 900
    // booleans not Ok before), each form, in a random orientation.
    membershipPoints = 8;
    for (int i = 0; i < 300; ++i) {
        const double rb = std::exp(rng.uniform(-2.0, 2.0)), rc = std::exp(rng.uniform(-3.0, 1.5));
        const int form = i % 4, o = static_cast<int>(rng.uniform(0.0, 8.0)) % 8;
        const Paths t3 = orient8(threeTangent(1.0, rb, rc, form), o);
        threeTangentCase(t3, 1.0, rb, rc, 1.0, "B12 random triple " + std::to_string(i) + " form " + std::to_string(form), rng);
    }
    membershipPoints = saved;
    std::printf("B12: %ld cases of three mutually tangent discs (makeRegion and four operations each)\n", g_b12Cases);
    GUARANTEE("B12 three tangent discs: cases not Ok at attempt 0, or failing P4 or G3", static_cast<double>(g_b12Bad), 0.0);
    GUARANTEE("B12 |area - closed form| / (8 eps perimeter)", g_b12Area, 1.0);
}

// ---- B14: two curves tangent from inside (the rows "tangent curves" and "a hole touching its
// outer loop").

// A loop of nv arcs about c of radius r, counter-clockwise, its vertices at the angles a0 + 2 pi i
// / nv (rounded).
Path circleThrough(Point c, double r, double a0, int nv)
{
    const double twoPi = 6.28318530717958647692;
    Path p;
    p.closed = true;
    const double sw = twoPi / nv;
    for (int i = 0; i < nv; ++i) {
        const double a = a0 + i * sw;
        camclip::Vertex v;
        v.p = Point{c.x + r * std::cos(a), c.y + r * std::sin(a)};
        v.bulge = std::tan(sw / 4.0);
        p.v.push_back(v);
    }
    return p;
}

// The disc O of radius R about the origin and the disc I of radius r < R inside it, tangent to it
// at the angle th: form 0 stores the touch point as vertex 0 of both (the same double), form 1 as
// a vertex of O only, form 2 of I only, form 3 of neither (O's vertices from a0, I's from b0).
Paths insideTangent(double R, double r, double th, int form, double a0, double b0, int na, int nb)
{
    Path O = circleThrough(Point{0.0, 0.0}, R, form <= 1 ? th : a0, na);
    Path I = circleThrough(Point{(R - r) * std::cos(th), (R - r) * std::sin(th)}, r, form == 0 || form == 2 ? th : b0, nb);
    if (form == 0)
        I.v[0].p = O.v[0].p;
    return Paths{O, I};
}

long g_b14Cases = 0, g_b14Bad = 0;
double g_b14Area = 0.0;

// makeRegion of O with I as a hole (I reversed), and the four operations of O with I, at attempt
// 0, P4 (I1 exactly), G3, and the areas against areaO - areaI (makeRegion, the difference,
// xor), areaO (union) and areaI (intersection) within 8 eps times the perimeters (measured).
void insideTangentCase(const Path& O, const Path& I, double areaO, double areaI, const std::string& nm, Rng& rng)
{
    ++g_b14Cases;
    const long failsBefore = state().failures;
    Report rm;
    const Region M = makeRegion(Paths{O, reversedCopy(I)}, FillRule::NonZero, Options(), &rm);
    const P4Counts before = g4;
    checkStructure(M, rm.eps, g4);
    CHECK_MSG(clean(rm) && g4.faults() == before.faults(),
              nm + ": makeRegion with the hole: status " + std::to_string(static_cast<int>(rm.status)) + " attempt " + std::to_string(rm.attempt));
    const Region A = region(Paths{O}), B = region(Paths{I});
    const double L = perimeter(A) + perimeter(B);
    const double ring = areaO - areaI;
    g_b14Area = std::max(g_b14Area, std::fabs(M.area() - ring) / (8.0 * rm.eps * L));
    const double want[4] = {areaO, areaI, ring, ring};
    for (int k = 0; k < 4; ++k) {
        Report rep;
        const Region R = run(kOps[k], A, B, nm, rng, &rep);
        g_b14Area = std::max(g_b14Area, std::fabs(R.area() - want[k]) / (8.0 * rep.eps * L));
    }
    if (state().failures != failsBefore)
        ++g_b14Bad;
}

camclip::Vertex vtx(double x, double y, double bulge)
{
    camclip::Vertex v;
    v.p = Point{x, y};
    v.bulge = bulge;
    return v;
}

void insideTangent(Rng& rng)
{
    const double pi = 3.14159265358979323846;
    const int saved = membershipPoints;
    membershipPoints = 24;
    // Six reported inputs (a disc with a hole tangent from inside, where the hole is easily
    // lost): outer loop a and hole h (clockwise) as given; the
    // areas are those of the operands as made.
    {
        struct Fixed {
            const char* name;
            std::vector<camclip::Vertex> a, h;
        };
        const double q = 0x1.279a74590331dp-1, q1 = 0x1.279a74590331ap-1, q2 = 0x1.279a74590331cp-1, h1 = 0x1.fffffffffffffp-1;
        const Fixed fixed[6] = {
            {"touch at a stored vertex of both",
             {vtx(-0x1.8e6c481dbd2cdp-2, 0x1.729b25676a30ep-2, q1), vtx(-0x1.e6f8955e04ec2p-4, -0x1.092c78d8529d5p-1, q),
              vtx(0x1.041536ba9f33cp-1, 0x1.3f7b989276133p-3, q)},
             {vtx(0x1.3293f621f6449p-3, 0x1.e7eb0164a318cp-3, -q), vtx(-0x1.d07e3c0e0c3f8p-3, -0x1.5507329ac688fp-3, -q1),
              vtx(-0x1.8e6c481dbd2cdp-2, 0x1.729b25676a30ep-2, -q)}},
            {"touch at a stored vertex of both, large",
             {vtx(0x1.52c054d7d71bfp+0, -0x1.29d0ab7c5cfc4p+1, q), vtx(0x1.5a748c5070d6ep+0, 0x1.27975706f156ep+1, q1),
              vtx(-0x1.569a709423f98p+1, 0x1.1caa3ab5d2d4p-6, q)},
             {vtx(0x1.6a7e6db56fep-10, -0x1.8d510beca2cbdp+0, -q1), vtx(0x1.554c1be8b2039p+0, -0x1.96d354a846e84p-1, -q),
              vtx(0x1.52c054d7d71bfp+0, -0x1.29d0ab7c5cfc4p+1, -q)}},
            {"touch between vertices",
             {vtx(0x1.03d92517696f3p+0, -0x1.5cc4614d15ecfp-2, h1), vtx(-0x1.03d92517696f3p+0, 0x1.5cc4614d15ed2p-2, h1)},
             {vtx(-0x1.6e6a40d2caef2p-3, 0x1.2de04d97ae961p-2, -q2), vtx(0x1.d9adf8a1781bfp-1, 0x1.d9e9308ee0c33p-2, -q2),
              vtx(0x1.0987f79d990a4p-1, -0x1.279a5ba241c5dp-1, -q2)}},
            {"gap 0.2 eps far from the origin",
             {vtx(-0x1.cff000fb8e58bp+33, 0x1.e903cd18886dep+36, h1), vtx(-0x1.cff000fdee8f5p+33, 0x1.e903cd191aab6p+36, h1)},
             {vtx(-0x1.cff000fa440a1p+33, 0x1.e903cd18d8d4cp+36, -q2), vtx(-0x1.cff000fa3389ap+33, 0x1.e903cd18d294dp+36, -q2),
              vtx(-0x1.cff000fa6716bp+33, 0x1.e903cd18d3eb8p+36, -q2)}},
            {"touch between vertices, a hole of four arcs",
             {vtx(0x1.7f39f161a86e4p+1, 0x1.784c1801a4206p+1, q2), vtx(-0x1.02bf818488c98p+2, 0x1.1f786243ba958p+0, q2),
              vtx(0x1.0c8a234ed249p+0, -0x1.04042491c0b58p+2, q2)},
             {vtx(-0x1.3db7a858ef02p-3, -0x1.07560210bcf46p+2, -0x1.a827999fcef32p-2), vtx(-0x1.16cd84872c3c8p+1, -0x1.1d5618ba7ac82p+0, -0x1.a827999fcef32p-2),
              vtx(0x1.a4cdccf44121p-1, 0x1.d11bf6917fa14p-1, -0x1.a827999fcef32p-2), vtx(0x1.6c257d3ead94ap+1, -0x1.0bb9fa1fdc9c6p+1, -0x1.a827999fcef32p-2)}},
            {"touch between vertices, two half circles",
             {vtx(0x1.77ad617a84bc5p-1, -0x1.22885694505c5p+0, h1), vtx(-0x1.77ad617a84bcdp-1, 0x1.22885694505c2p+0, h1)},
             {vtx(0x1.f4820f2eeb8edp-1, -0x1.4ed668bc33d2p-7, -h1), vtx(-0x1.3aefa79bea76p-6, -0x1.dda67eb8cc119p-1, -h1)}},
        };
        for (const Fixed& f : fixed) {
            Path a, h;
            a.closed = h.closed = true;
            a.v = f.a;
            h.v = f.h;
            const Path disc = reversedCopy(h);
            insideTangentCase(a, disc, region(Paths{a}).area(), region(Paths{disc}).area(), std::string("B14 ") + f.name, rng);
        }
        // Radii 22.5 eps apart (random pair 209 of the first run of B14, form 1): the written arcs
        // cross again far along the horn, where no chord at the touch point reaches; the two
        // loops are joined there and the horns' tips cut off. The disc inside is given counter-clockwise.
        {
            const double t3 = 0x1.279a74590331cp-1, t4 = 0x1.a827999fcef32p-2;
            Path a, disc;
            a.closed = disc.closed = true;
            a.v = {vtx(0x1.b8fc9b25152fdp-4, -0x1.81d255d315e94p-3, t3), vtx(0x1.bfc4ef9874ff1p-4, 0x1.7fdd1998dd359p-3, t3),
                   vtx(-0x1.bc60c55ec5172p-3, 0x1.f53c3a38b353cp-11, t3)};
            disc.v = {vtx(-0x1.6c604898b7a68p-3, 0x1.fcbf0c1230527p-4, t4), vtx(-0x1.fcbf0c551e306p-4, -0x1.6c60491371834p-3, t4),
                      vtx(0x1.6c6048f1fa944p-3, -0x1.fcbf0d4a91e9fp-4, t4), vtx(0x1.fcbf0d07a40cp-4, 0x1.6c60487740b78p-3, t4)};
            Report rm;
            makeRegion(Paths{a, reversedCopy(disc)}, FillRule::NonZero, Options(), &rm);
            const int joins = detail::lastTopologyStats().i1CuspJoins;
            CHECK_MSG(joins > 0, "B14 radii 22.5 eps apart: no loops joined (the case is not exercised)");
            insideTangentCase(a, disc, region(Paths{a}).area(), region(Paths{disc}).area(), "B14 radii 22.5 eps apart", rng);
        }
    }
    // One pair (R = 1, r = 5/8, touching at the angle 0.7) in the 8 orientations, every form, at
    // 2^-10, 1 and 2^10 (every scale 2^-10 to 2^10 in t_boolean_long).
    for (int form = 0; form < 4; ++form)
        for (int e = -10; e <= 10; ++e)
            for (int o = 0; o < 8; ++o) {
                if (sparseScale(e))
                    continue;
                const Paths p = scalePow2(orient8(insideTangent(1.0, 0.625, 0.7, form, 1.9, 4.1, 3, 2), o), e);
                const double s2 = std::ldexp(1.0, 2 * e);
                insideTangentCase(p[0], p[1], pi * s2, pi * 0.390625 * s2,
                                  "B14 tangent inside form " + std::to_string(form) + " orientation " + std::to_string(o) + " scale 2^" +
                                      std::to_string(e),
                                  rng);
            }
    // Random pairs: R = e^U(-2, 2), r = R (1 - 10^U(-9, -0.05)) (down to radii 1e-9 R apart), a
    // random direction and random start angles, 2 to 4 arcs a loop, every form.
    membershipPoints = 8;
    for (int i = 0; i < 300; ++i) {
        const double R = std::exp(rng.uniform(-2.0, 2.0));
        const double r = R * (1.0 - std::pow(10.0, rng.uniform(-9.0, -0.05)));
        const double th = rng.uniform(0.0, 2.0 * pi), a0 = rng.uniform(0.0, 7.0), b0 = rng.uniform(0.0, 7.0);
        const int form = i % 4, na = 2 + (i / 4) % 3, nb = 2 + (i / 12) % 3;
        const Paths p = insideTangent(R, r, th, form, a0, b0, na, nb);
        insideTangentCase(p[0], p[1], pi * R * R, pi * r * r, "B14 random pair " + std::to_string(i) + " form " + std::to_string(form), rng);
    }
    membershipPoints = saved;
    std::printf("B14: %ld cases of two discs tangent inside (makeRegion with the hole and four operations each)\n", g_b14Cases);
    GUARANTEE("B14 discs tangent inside: cases not Ok at attempt 0, or failing P4 or G3", static_cast<double>(g_b14Bad), 0.0);
    GUARANTEE("B14 |area - closed form| / (8 eps perimeter)", g_b14Area, 1.0);
}

// ---- B16: curves tangent at one common point in any position (the rows "tangent curves" and
// "three mutually tangent curves").

long g_b16Cases = 0, g_b16Bad = 0;
double g_b16Area = 0.0;

// The loops turned by ang about the origin, scaled by s and moved by t (each point rounded).
Paths turned(Paths in, double ang, double s, Point t)
{
    const double c = std::cos(ang), sn = std::sin(ang);
    for (Path& p : in)
        for (camclip::Vertex& v : p.v)
            v.p = Point{(c * v.p.x - sn * v.p.y) * s + t.x, (sn * v.p.x + c * v.p.y) * s + t.y};
    return in;
}

double inputLength(const Paths& in)
{
    long double L = 0.0;
    for (const Path& p : in)
        L += refLength(p);
    return static_cast<double>(L);
}

// makeRegion of the loops with a fill rule: the policy (Ok at attempt 0), P4 (I1 exactly, no
// loop passing a stored point twice), G3 against the windings of the loops, and, where want >= 0,
// the area against it within 8 eps times the length of the loops.
Region tangentRegion(const Paths& in, FillRule rule, double want, const std::string& nm, Rng& rng, double* epsOut = nullptr)
{
    ++g_b16Cases;
    const long failsBefore = state().failures;
    Report rm;
    const Region M = makeRegion(in, rule, Options(), &rm);
    if (epsOut)
        *epsOut = rm.eps;
    const P4Counts before = g4;
    checkStructure(M, rm.eps, g4);
    CHECK_MSG(clean(rm) && g4.faults() == before.faults(), nm + ": makeRegion rule " + std::to_string(static_cast<int>(rule)) + " status " +
                                                               std::to_string(static_cast<int>(rm.status)) + " attempt " +
                                                               std::to_string(rm.attempt) + " (P4 repeated " +
                                                               std::to_string(g4.repeated - before.repeated) + ")");
    const Paths none;
    std::string fault;
    g3(in, none, M, rm.eps, rng, membershipPoints,
       [&](Point q) {
           const int w = refWinding(in, q);
           return rule == FillRule::EvenOdd ? (w % 2 != 0) : rule == FillRule::Positive ? w > 0 : rule == FillRule::Negative ? w < 0 : w != 0;
       },
       g3s, &fault);
    CHECK_MSG(fault.empty(), nm + ": makeRegion: " + fault);
    if (want >= 0.0)
        g_b16Area = std::max(g_b16Area, std::fabs(M.area() - want) / (8.0 * rm.eps * inputLength(in)));
    if (state().failures != failsBefore)
        ++g_b16Bad;
    return M;
}

// The four operations of the regions of the even-numbered and the odd-numbered loops (each
// NonZero), through the policy, P4 and G3.
void tangentOperations(const Paths& in, const std::string& nm, Rng& rng)
{
    Paths a, b;
    for (std::size_t k = 0; k < in.size(); ++k)
        (k % 2 == 0 ? a : b).push_back(in[k]);
    if (a.empty() || b.empty())
        return;
    const long failsBefore = state().failures;
    const Region A = region(a), B = region(b);
    for (int k = 0; k < 4; ++k)
        run(kOps[k], A, B, nm, rng);
    ++g_b16Cases;
    if (state().failures != failsBefore)
        ++g_b16Bad;
}

// A circle of radius r about (cx, 0), nv arcs; with atV its vertex 0 is the origin (the touch
// point, the same double for every circle), else its vertices start at the angle a0.
Path tangentCircle(double cx, double r, double th0, bool atV, double a0, int nv)
{
    Path p = circleThrough(Point{cx, 0.0}, r, atV ? th0 : a0, nv);
    if (atV)
        p.v[0].p = Point{0.0, 0.0};
    return p;
}

// Random families from the generator rng (names start with prefix): 1 to 5 circles on one side of
// the origin and 0 to 3 on the other, all tangent there, radii e^U(-1, 1) times ratio^k (ratio
// U(0.2, 0.95), or 1 - 10^U(-8, -2) in 3 of 10), the touch point stored on every circle, on
// none, or on every other one, 2 to 4 arcs a circle, turned by a random angle; a third at 1, a
// third at a random 2^k (k in [-200, 200]), a third moved by up to 2^30. makeRegion with EvenOdd
// and NonZero (areas against the closed forms) and the four operations of the even- and the
// odd-numbered circles.
void tangentRandomFamilies(Rng& rng, int families, const std::string& prefix)
{
    const double pi = 3.14159265358979323846;
    for (int i = 0; i < families; ++i) {
        const double ang = rng.uniform(0.0, 2.0 * pi);
        double s = 1.0;
        Point t{0.0, 0.0};
        if (i % 3 == 1) {
            s = std::ldexp(1.0, static_cast<int>(std::floor(rng.uniform(-200.0, 201.0))));
        } else if (i % 3 == 2) {
            const int e = static_cast<int>(rng.uniform(8.0, 30.0));
            t = Point{std::ldexp(rng.uniform(-1.0, 1.0), e), std::ldexp(rng.uniform(-1.0, 1.0), e)};
        }
        const int nR = 1 + static_cast<int>(rng.uniform(0.0, 5.0)), nL = static_cast<int>(rng.uniform(0.0, 4.0));
        const int mode = static_cast<int>(rng.uniform(0.0, 3.0));
        const double ratio = rng.uniform(0.0, 1.0) < 0.3 ? 1.0 - std::pow(10.0, rng.uniform(-8.0, -2.0)) : rng.uniform(0.2, 0.95);
        Paths in;
        double eo = 0.0, nz = 0.0;
        for (int side = 0; side < 2; ++side) {
            double r = std::exp(rng.uniform(-1.0, 1.0));
            const int count = side == 0 ? nR : nL;
            for (int k = 0; k < count; ++k, r *= ratio) {
                const bool atV = mode == 1 || (mode == 2 && k % 2 == side);
                const int nv = 2 + static_cast<int>(rng.uniform(0.0, 3.0));
                in.push_back(tangentCircle(side == 0 ? r : -r, r, side == 0 ? pi : 0.0, atV, rng.uniform(0.0, 7.0), nv));
                eo += (k % 2 == 0 ? 1.0 : -1.0) * pi * r * r * s * s;
                if (k == 0)
                    nz += pi * r * r * s * s;
            }
        }
        const Paths fam = turned(in, ang, s, t);
        const std::string nm = prefix + std::to_string(i) + " (" + std::to_string(nR) + " and " + std::to_string(nL) +
                               " circles, mode " + std::to_string(mode) + ")";
        tangentRegion(fam, FillRule::EvenOdd, eo, nm, rng);
        tangentRegion(fam, FillRule::NonZero, nz, nm, rng);
        tangentOperations(fam, nm, rng);
    }
}

// ---- B17: near-equal radii. Circles tangent at one stored point whose
// radii differ by a few eps to a few thousand eps: the horns between them stay thinner than the
// rounding of the written arcs for 1e5 eps and more, and the written arcs cross there, beyond
// every chord at the point. The verifier's six circles (vz_fb: vx_nested seed 22 case 439, scale
// 2^-20) and three families of the B16 generator (seeds 102 and 103: five
// circles 4e-8 apart at 2^2, five and three at 2^-17, four and one moved by 2^13). makeRegion with EvenOdd against the closed form and with NonZero, the four
// operations of the even and the odd circles, each Ok at attempt 0 with P4 and G3; and the
// family cut done at least once (TopologyStats::i1FamilyCuts).
long g_b17Cuts = 0;

// The cases of a check of its own among the B16 helpers (tangentRegion, tangentOperations): their
// cases, failures and worst area are taken out of B16's and reported under the check's number.
struct OwnCount {
    long   cases0, bad0;
    double area0;
    OwnCount() : cases0(g_b16Cases), bad0(g_b16Bad), area0(g_b16Area) { g_b16Area = 0.0; }
    // closedForm: whether the check gave areas in closed form (its area line is printed only then).
    void report(const std::string& id, bool closedForm = true)
    {
        const long cases = g_b16Cases - cases0, bad = g_b16Bad - bad0;
        const double area = g_b16Area;
        g_b16Cases = cases0;
        g_b16Bad = bad0;
        g_b16Area = area0;
        std::printf("%s: %ld cases\n", id.c_str(), cases);
        GUARANTEE((id + " cases not Ok at attempt 0, or failing P4 or G3").c_str(), static_cast<double>(bad), 0.0);
        if (closedForm)
            GUARANTEE((id + " |area - closed form| / (8 eps length)").c_str(), area, 1.0);
    }
};

void nearEqualFamilies(Rng& rng)
{
    const int saved = membershipPoints;
    membershipPoints = 24;
    OwnCount own;
    const double h = 0x1.fffffffffffffp-1, q = 0x1.a827999fcef32p-2, w = 0x1.279a74590331cp-1;
    struct Case {
        const char* name;
        double eo;
        std::vector<std::vector<std::array<double, 3>>> loops;
    };
    const std::vector<Case> cases = {
        {"B17 vz_fb six circles at 2^-20", 3.904374541956256e-12,
         {{{0, 0, h}, {0x1.866d668326adcp-21, 0x1.1457d050cf1b7p-20, h}},
          {{0, 0, h}, {0x1.866d6556d0738p-21, 0x1.1457cf7c3b524p-20, h}},
          {{0, 0, q}, {0x1.d78e80bce4a6ap-21, 0x1.44847249a9b28p-23, q}, {0x1.866d642a7a3a1p-21, 0x1.1457cea7a789bp-20, q},
           {-0x1.44847249a9b28p-23, 0x1.d78e80bce4a6cp-21, q}},
          {{0, 0, h}, {0x1.866d62fe24019p-21, 0x1.1457cdd313c1cp-20, h}},
          {{0, 0, h}, {0x1.866d61d1cdc9fp-21, 0x1.1457ccfe7ffa7p-20, h}},
          {{0, 0, h}, {-0x1.1cda3228cca59p-20, -0x1.933c1e2ea8d43p-20, h}}}},
        {"B17 four and one moved by 2^13", 1.2364332617996803,
         {{{0x1.640024f3ec6ecp+13, -0x1.a6fb58ede195p+10, w}, {0x1.63f2b83b50a73p+13, -0x1.a6cdb2e138babp+10, w},
           {0x1.63f47d8a512bap+13, -0x1.a7418834f823dp+10, w}},
          {{0x1.640024f3ec6ecp+13, -0x1.a6fb58ede195p+10, q}, {0x1.63f6c344e89d1p+13, -0x1.a6c0a6cee6ecbp+10, q},
           {0x1.63ef6d0109481p+13, -0x1.a70bb447057a2p+10, q}, {0x1.63f8ceb00d19bp+13, -0x1.a746666600227p+10, q}},
          {{0x1.640024f3ec6ecp+13, -0x1.a6fb58ede195p+10, w}, {0x1.63f2b87500b4bp+13, -0x1.a6cdb3a561416p+10, w},
           {0x1.63f47dbc654b9p+13, -0x1.a74187076054dp+10, w}},
          {{0x1.640024f3ec6ecp+13, -0x1.a6fb58ede195p+10, q}, {0x1.63f6c36d38f8ap+13, -0x1.a6c0a7cb203p+10, q},
           {0x1.63ef6d48e0ccp+13, -0x1.a70bb400bbe0fp+10, q}, {0x1.63f8cecf94422p+13, -0x1.a74665237d46p+10, q}},
          {{0x1.640024f3ec6ecp+13, -0x1.a6fb58ede195p+10, w}, {0x1.6408249d0e954p+13, -0x1.a7168bb068307p+10, w},
           {0x1.6407168626e03p+13, -0x1.a6d187b32889ap+10, w}}}},
        {"B17 five circles 4e-8 apart at 2^2", 11.224156468874487,
         {{{0, 0, h}, {-0x1.daa04dcca34e5p+1, -0x1.78d10f4b2cdf4p-1, h}},
          {{0, 0, h}, {-0x1.daa04c56be4cbp+1, -0x1.78d10e2254f0cp-1, h}},
          {{0, 0, h}, {-0x1.daa04ae0d94c2p+1, -0x1.78d10cf97d033p-1, h}},
          {{0, 0, h}, {-0x1.daa0496af44ccp+1, -0x1.78d10bd0a5168p-1, h}},
          {{0, 0, q}, {-0x1.1c6a454f814c9p+1, 0x1.7c6c054b1c03cp+0, q}, {-0x1.daa047f50f4e8p+1, -0x1.78d10aa7cd2abp-1, q},
           {-0x1.7c6c054b1c03fp+0, -0x1.1c6a454f814cap+1, q}}}},
        {"B17 five and three at 2^-17", 9.0468087760698749e-10,
         {{{0, 0, h}, {-0x1.0263f29901e84p-15, 0x1.63d190adabc51p-17, h}},
          {{0, 0, q}, {-0x1.52df1ada09a8ep-17, 0x1.5b5854b673cb4p-16, q}, {-0x1.0263f111bc4fep-15, 0x1.63d18e92ddedbp-17, q},
           {-0x1.5b5854b673cb5p-16, -0x1.52df1ada09a8fp-17, q}},
          {{0, 0, w}, {-0x1.368c701108d41p-16, 0x1.65345f9d5c8p-16, w}, {-0x1.d09f5e8e5b595p-16, -0x1.695cd90d41b38p-18, w}},
          {{0, 0, w}, {-0x1.368c6e3ac8029p-16, 0x1.65345d8075629p-16, w}, {-0x1.d09f5bcecb6fap-16, -0x1.695cd6ea0ebp-18, w}},
          {{0, 0, h}, {-0x1.0263ec7beb94bp-15, 0x1.63d18842747acp-17, h}},
          {{0, 0, w}, {0x1.6b025816e4ba2p-18, -0x1.a18bf4176471ep-18, w}, {0x1.0f8e28dc5eca5p-17, 0x1.a6683f852debep-20, w}},
          {{0, 0, q}, {0x1.8c1dd6b932ca5p-19, -0x1.96058245c0a3ap-18, q}, {0x1.2e0a36d12d046p-17, -0x1.9fed2dd24e7cfp-19, q},
           {0x1.96058245c0a3ap-18, 0x1.8c1dd6b932ca4p-19, q}},
          {{0, 0, q}, {0x1.8c1dd4615f5dap-19, -0x1.96057fdeed88fp-18, q}, {0x1.2e0a3507ce9bep-17, -0x1.9fed2b5c7bb46p-19, q},
           {0x1.96057fdeed89p-18, 0x1.8c1dd4615f5d9p-19, q}}}},
    };
    for (const Case& c : cases) {
        Paths in;
        for (const auto& l : c.loops) {
            Path p;
            p.closed = true;
            for (const auto& v : l)
                p.v.push_back(vtx(v[0], v[1], v[2]));
            in.push_back(p);
        }
        tangentRegion(in, FillRule::EvenOdd, c.eo, c.name, rng);
        g_b17Cuts += detail::lastTopologyStats().i1FamilyCuts;
        tangentRegion(in, FillRule::NonZero, -1.0, c.name, rng);
        tangentOperations(in, c.name, rng);
    }
    membershipPoints = saved;
    own.report("B17");
    std::printf("B17: %zu near-equal radii families, %ld spike tips cut by the family cut in their EvenOdd regions\n", cases.size(), g_b17Cuts);
    CHECK_MSG(g_b17Cuts > 0, "B17: the family cut never ran");
}

// ---- B18, B19: a square and circles tangent to its side at one point (the verifier's vz_tan
// family 6), the square's region with the EvenOdd region of the circles, whose loops already carry
// the tips the family cut wrote. Each of the four operations Ok at attempt 0 with P4 and G3.
//
// B18, the wedge cut: vz_tan seed 53 case 205 at 2^-44 (five circles, two
// inside, three outside, radii 1e-9 to 1e-3 apart, the point stored on some). A wedge of the
// complement thinner than the rounding of its written sides between two wedges of the region, and
// two nearly coincident sides both crossed by a third: the family cut cuts only tips of
// the region and finds none, and the pin repairs the pairs first, so the four operations run again with the pin refused
// (setPinRefusedForTest): Ok at attempt 0, the wedge cut done (TopologyStats::i1WedgeCuts).
//
// B19, the pin: vz_tan seed 52 case 288 at scale 1. The written arc of one
// circle runs within 1e-4 eps of the square's side for thousands of eps and, moved by the
// rounding of its far end, crosses a line of 0.036 eps between two snap vertices on that side,
// 249 eps beyond its end, with no common stored end. The pin done
// (TopologyStats::i1Pins).
struct SquareCase {
    const char*                                       name;
    std::vector<std::array<double, 2>>                square;
    std::vector<std::vector<std::array<double, 3>>>   circles;
};

const SquareCase kWedgeCase = {
    "B18 vz_tan 53 f6 it205",
    {{-0x1.462200bf3a60dp-44, 0x1.3a62654d3078p-45},
     {-0x1.3a62654d3078p-45, -0x1.462200bf3a60dp-44},
     {0x1.462200bf3a60dp-44, -0x1.3a62654d3078p-45},
     {0x1.3a62654d3078p-45, 0x1.462200bf3a60dp-44}},
    {{{0x1.046509d88ef35p-47, -0x1.b9c1d4cd3b65bp-45, 0x1.279a74590331dp-1},
      {-0x1.7dcd77bb1a6f9p-47, -0x1.6350874ef4338p-45, 0x1.279a74590331ap-1},
      {-0x1.68265e2cdc834p-47, -0x1.0cc9aeecaac5ap-44, 0x1.279a74590331dp-1}},
     {{-0x1.1d24f5fd2474fp-46, -0x1.d5237a88fa97bp-45, 0x1.279a74590331ap-1},
      {0x1.00c8479f73084p-48, -0x1.04bc6deced39dp-44, 0x1.279a74590331ap-1},
      {-0x1.3d4809c354778p-50, -0x1.5809657c3643ap-45, 0x1.279a74590332p-1}},
     {{-0x1.88d5f4dc54f08p-48, -0x1.e620bc33983aap-44, 0x1.279a74590331dp-1},
      {0x1.367de81a70ea9p-45, -0x1.822c96079b6b2p-44, 0x1.279a74590331ap-1},
      {-0x1.53732570d550cp-48, -0x1.1870f61a46ea2p-44, 0x1.279a74590332p-1}},
     {{-0x1.5928479f42b8p-51, -0x1.10217366459d4p-44, 0x1.279a74590331ap-1},
      {-0x1.481248afe36e4p-47, -0x1.da3ebc1c2fddbp-44, 0x1.279a74590331dp-1},
      {0x1.325deebf24155p-45, -0x1.965e0b6f7a54dp-44, 0x1.279a74590331dp-1}},
     {{-0x1.5928479f42b8p-51, -0x1.10217366459d4p-44, 0x1.279a74590331ap-1},
      {-0x1.481248a1057p-47, -0x1.da3ebc1262156p-44, 0x1.279a74590331dp-1},
      {0x1.325deeb004c3p-45, -0x1.965e0b68f76dep-44, 0x1.279a74590331dp-1}}}};

const SquareCase kPinCase = {
    "B19 vz_tan 52 f6 it288",
    {{-0x1.3732cea0e5928p-2, 0x1.6194a041603a2p+0},
     {-0x1.6194a041603a2p+0, -0x1.3732cea0e5928p-2},
     {0x1.3732cea0e5928p-2, -0x1.6194a041603a2p+0},
     {0x1.6194a041603a2p+0, 0x1.3732cea0e5928p-2}},
    {{{-0x1.971b88f122244p-1, -0x1.5b6c577eae9b8p-1, 0x1.279a74590331cp-1},
      {-0x1.5d828a714c61dp-3, -0x1.6b402cc47723dp-2, 0x1.279a74590331cp-1},
      {-0x1.86d3e337981p-1, 0x1.8bd7cde4ebc3p-6, 0x1.279a74590331dp-1}},
     {{-0x1.971b88f122244p-1, -0x1.5b6c577eae9b8p-1, 0x1.279a74590331cp-1},
      {-0x1.2835fbd8b181fp-1, -0x1.21eac6e393f67p-1, 0x1.279a74590331cp-1},
      {-0x1.9176022dbbcbap-1, -0x1.bd42f94356248p-2, 0x1.279a74590331dp-1}},
     {{-0x1.971b88f122244p-1, -0x1.5b6c577eae9b8p-1, 0x1.279a74590331cp-1},
      {-0x1.529744ff98f74p-1, -0x1.37e4bc82d92ebp-1, 0x1.279a74590331cp-1},
      {-0x1.939e6d7549fd2p-1, -0x1.0e523940cb658p-1, 0x1.279a74590331dp-1}},
     {{-0x1.971b88f122244p-1, -0x1.5b6c577eae9b8p-1, 0x1.279a74590331ap-1},
      {-0x1.4f699a901c788p+0, -0x1.e42ce851b6dfcp-1, 0x1.279a74590331dp-1},
      {-0x1.a489105fd8ba5p-1, -0x1.4217b95d22c89p+0, 0x1.279a74590331dp-1}}}};

// The four operations of the case's square with its circles' EvenOdd region; returns the sum of
// the stat over them.
long squareCaseOps(const SquareCase& c, Rng& rng, int detail::TopologyStats::*stat, const std::string& what, long& cases, long& bad)
{
    Path square;
    square.closed = true;
    for (const auto& v : c.square)
        square.v.push_back(vtx(v[0], v[1], 0.0));
    Paths circ;
    for (const auto& l : c.circles) {
        Path p;
        p.closed = true;
        for (const auto& v : l)
            p.v.push_back(vtx(v[0], v[1], v[2]));
        circ.push_back(p);
    }
    const Region A = region(Paths{square}), B = region(circ, FillRule::EvenOdd);
    long sum = 0;
    for (int k = 0; k < 4; ++k) {
        const long failsBefore = state().failures;
        run(kOps[k], A, B, what, rng);
        sum += detail::lastTopologyStats().*stat;
        ++cases;
        if (state().failures != failsBefore)
            ++bad;
    }
    return sum;
}

void squareCases(Rng& rng)
{
    const int saved = membershipPoints;
    membershipPoints = 24;
    long cases18 = 0, bad18 = 0, cases19 = 0, bad19 = 0;
    squareCaseOps(kWedgeCase, rng, &detail::TopologyStats::i1Pins, kWedgeCase.name, cases18, bad18);
    detail::setPinRefusedForTest(true);
    const long wedgeCuts = squareCaseOps(kWedgeCase, rng, &detail::TopologyStats::i1WedgeCuts, std::string(kWedgeCase.name) + " (pin refused)",
                                         cases18, bad18);
    detail::setPinRefusedForTest(false);
    const long pins = squareCaseOps(kPinCase, rng, &detail::TopologyStats::i1Pins, kPinCase.name, cases19, bad19);
    membershipPoints = saved;
    std::printf("B18: %ld operations\n", cases18);
    GUARANTEE("B18 operations not Ok at attempt 0, or failing P4 or G3", static_cast<double>(bad18), 0.0);
    std::printf("B19: %ld operations\n", cases19);
    GUARANTEE("B19 operations not Ok at attempt 0, or failing P4 or G3", static_cast<double>(bad19), 0.0);
    std::printf("B18: vz_tan 53 f6 it205 with the pin refused: %ld wedge tips cut in the four operations\n", wedgeCuts);
    CHECK_MSG(wedgeCuts > 0, "B18: the wedge cut never ran");
    std::printf("B19: vz_tan 52 f6 it288: %ld arcs pinned in the four operations\n", pins);
    CHECK_MSG(pins > 0, "B19: the pin never ran");
}

// ---- B20: the wedge cut where the sides part. Sixteen circles through one
// stored point P, 6 on one side and 10 on the other, in counter-clockwise and clockwise pairs whose
// radii differ by 6 to 18 eps, and a pentagon with one side along their common tangent, P stored
// on it (the verifier's va_fam_b seed 17 case 18 with each crescent as two circles, r_d17s, at
// 2^-201). The least L whose segments pass is about 13 eps, where the two sides of a horn are
// still 1e-7 eps apart, and a cut there would leave the rests of nearly coincident horns almost
// one point that cross far from it; so the cut is taken only where the sides are written more
// than eps / 2 apart. In the 4 orientations where this decides (all 8 with "all", and
// moved to 2^-1 too): makeRegion with EvenOdd (every rule in the first orientation) Ok at attempt 0
// with P4 and G3, and the wedge cut done in the EvenOdd regions.
const std::vector<std::vector<std::array<double, 3>>> kSixteenAndPentagon = {
         {{0x0p+0, 0x0p+0, 0x1.fffffffffffffp-1}, {-0x1.d16c4cbdce12ap-201, 0x1.28d8b048691dbp-201, 0x1.fffffffffffffp-1}},
         {{0x0p+0, 0x0p+0, -0x1.fffffffffffffp-1}, {-0x1.d16c4c82401f4p-201, 0x1.28d8b0226d42bp-201, -0x1.fffffffffffffp-1}},
         {{0x0p+0, 0x0p+0, 0x1.a827999fcef32p-2}, {-0x1.512738948187cp-203, 0x1.7d227e2191c9cp-201, 0x1.a827999fcef32p-2}, {-0x1.d16c4c46b22bbp-201, 0x1.28d8affc7167ep-201, 0x1.a827999fcef32p-2}, {-0x1.7d227e2191c9ep-201, -0x1.512738948187cp-203, 0x1.a827999fcef32p-2}},
         {{0x0p+0, 0x0p+0, -0x1.a827999fcef32p-2}, {-0x1.7d227df0cce2ap-201, -0x1.512738695d56ep-203, -0x1.a827999fcef32p-2}, {-0x1.d16c4c0b24385p-201, 0x1.28d8afd6758cep-201, -0x1.a827999fcef32p-2}, {-0x1.512738695d56ep-203, 0x1.7d227df0cce2ap-201, -0x1.a827999fcef32p-2}},
         {{0x0p+0, 0x0p+0, 0x1.279a74590331cp-1}, {-0x1.b90ed8edcb1efp-202, 0x1.a82b3d87a036dp-201, 0x1.279a74590331cp-1}, {-0x1.dd9b05407bd7ap-201, 0x1.519ca0116544p-205, 0x1.279a74590331cp-1}},
         {{0x0p+0, 0x0p+0, -0x1.279a74590331cp-1}, {-0x1.dd9b05035ed38p-201, 0x1.519c9fe6320a8p-205, -0x1.279a74590331cp-1}, {-0x1.b90ed8b55b4d7p-202, 0x1.a82b3d5159a1ep-201, -0x1.279a74590331cp-1}},
         {{0x0p+0, 0x0p+0, 0x1.a827999fcef32p-2}, {0x1.63a77769d903ap-203, -0x1.920c947298eb6p-201, 0x1.a827999fcef32p-2}, {0x1.eaf6724d0f2c5p-201, -0x1.3922b69822aa9p-201, 0x1.a827999fcef32p-2}, {0x1.920c947298eb7p-201, 0x1.63a77769d9038p-203, 0x1.a827999fcef32p-2}},
         {{0x0p+0, 0x0p+0, -0x1.a827999fcef32p-2}, {0x1.920c9441d4043p-201, 0x1.63a7773eb4d28p-203, -0x1.a827999fcef32p-2}, {0x1.eaf672118138dp-201, -0x1.3922b67226cf8p-201, -0x1.a827999fcef32p-2}, {0x1.63a7773eb4d2cp-203, -0x1.920c9441d4044p-201, -0x1.a827999fcef32p-2}},
         {{0x0p+0, 0x0p+0, 0x1.279a74590331cp-1}, {0x1.d142b8cde4bb9p-202, -0x1.bf71dc6f47p-201, 0x1.279a74590331cp-1}, {0x1.f7d04e59fa8a4p-201, -0x1.6423502f96f1p-205, 0x1.279a74590331cp-1}},
         {{0x0p+0, 0x0p+0, -0x1.279a74590331cp-1}, {0x1.f7d04e1cdd862p-201, -0x1.6423500463b7p-205, -0x1.279a74590331cp-1}, {0x1.d142b89574e9dp-202, -0x1.bf71dc39006b2p-201, -0x1.279a74590331cp-1}},
         {{0x0p+0, 0x0p+0, 0x1.a827999fcef32p-2}, {0x1.63a776bd483f4p-203, -0x1.920c93af854eap-201, 0x1.a827999fcef32p-2}, {0x1.eaf6715ed75e7p-201, -0x1.3922b600333eep-201, 0x1.a827999fcef32p-2}, {0x1.920c93af854ebp-201, 0x1.63a776bd483f2p-203, 0x1.a827999fcef32p-2}},
         {{0x0p+0, 0x0p+0, -0x1.a827999fcef32p-2}, {0x1.920c937ec0677p-201, 0x1.63a77692240e4p-203, -0x1.a827999fcef32p-2}, {0x1.eaf67123496bp-201, -0x1.3922b5da3763dp-201, -0x1.a827999fcef32p-2}, {0x1.63a77692240e6p-203, -0x1.920c937ec0678p-201, -0x1.a827999fcef32p-2}},
         {{0x0p+0, 0x0p+0, 0x1.279a74590331cp-1}, {0x1.d142b7ec2572cp-202, -0x1.bf71db962cac4p-201, 0x1.279a74590331cp-1}, {0x1.f7d04d658679ep-201, -0x1.64234f82ca15p-205, 0x1.279a74590331cp-1}},
         {{0x0p+0, 0x0p+0, -0x1.279a74590331cp-1}, {0x1.f7d04d286975ap-201, -0x1.64234f5796dbp-205, -0x1.279a74590331cp-1}, {0x1.d142b7b3b5a13p-202, -0x1.bf71db5fe6175p-201, -0x1.279a74590331cp-1}},
         {{0x0p+0, 0x0p+0, 0x1.a827999fcef32p-2}, {0x1.63a77610b77bp-203, -0x1.920c92ec71b1ep-201, 0x1.a827999fcef32p-2}, {0x1.eaf670709f90ap-201, -0x1.3922b56843d33p-201, 0x1.a827999fcef32p-2}, {0x1.920c92ec71b1ep-201, 0x1.63a77610b77aep-203, 0x1.a827999fcef32p-2}},
         {{0x0p+0, 0x0p+0, -0x1.a827999fcef32p-2}, {0x1.920c92bbaccaap-201, 0x1.63a775e59349ep-203, -0x1.a827999fcef32p-2}, {0x1.eaf67035119d2p-201, -0x1.3922b54247f82p-201, -0x1.a827999fcef32p-2}, {0x1.63a775e5934a2p-203, -0x1.920c92bbaccabp-201, -0x1.a827999fcef32p-2}},
         {{0x1.77c341835ccc8p-202, 0x1.2693de2e3c4dcp-201, 0x0p+0}, {0x0p+0, 0x0p+0, 0x0p+0}, {-0x1.77c341835ccc8p-202, -0x1.2693de2e3c4dcp-201, 0x0p+0}, {0x1.78b9c916efd98p-201, -0x1.47577e7b6548ep-200, 0x0p+0}, {0x1.783e854d2653p-200, -0x1.061d026947d9p-203, 0x0p+0}}};

// The second case of B20: the verifier's va_fam_b seed 71 case 12: fourteen circles through
// the origin, 5 on one side and 9 on the other, radii 6.23 eps apart (crescents as one loop through
// the origin twice), and a square along their common tangent, at 2^-38.
const std::vector<std::vector<std::array<double, 3>>> kFourteenAndSquare = {
         {{0x0p+0, 0x0p+0, 0x1.fffffffffffffp-1}, {-0x1.7ee3f9da8a3ap-39, -0x1.9b680b0732564p-38, 0x1.fffffffffffffp-1}, {0x0p+0, 0x0p+0, -0x1.fffffffffffffp-1}, {-0x1.7ee3f9c585717p-39, -0x1.9b680af09cd18p-38, -0x1.fffffffffffffp-1}},
         {{0x0p+0, 0x0p+0, 0x1.a827999fcef32p-2}, {-0x1.2d6d03d923d0ap-38, -0x1.b7ec1c038df08p-40, 0x1.a827999fcef32p-2}, {-0x1.7ee3f9b080a92p-39, -0x1.9b680ada074cdp-38, 0x1.a827999fcef32p-2}, {0x1.b7ec1c038df08p-40, -0x1.2d6d03d923d0cp-38, 0x1.a827999fcef32p-2}, {0x0p+0, 0x0p+0, -0x1.a827999fcef32p-2}, {0x1.b7ec1beb67afbp-40, -0x1.2d6d03c897dc3p-38, -0x1.a827999fcef32p-2}, {-0x1.7ee3f99b7be09p-39, -0x1.9b680ac371c82p-38, -0x1.a827999fcef32p-2}, {-0x1.2d6d03c897dc3p-38, -0x1.b7ec1beb67afbp-40, -0x1.a827999fcef32p-2}},
         {{0x0p+0, 0x0p+0, 0x1.fffffffffffffp-1}, {0x1.2d81385e93412p-39, 0x1.43f59cd3451bfp-38, 0x1.fffffffffffffp-1}, {0x0p+0, 0x0p+0, -0x1.fffffffffffffp-1}, {0x1.2d8138498e789p-39, 0x1.43f59cbcaf974p-38, -0x1.fffffffffffffp-1}},
         {{0x0p+0, 0x0p+0, 0x1.fffffffffffffp-1}, {0x1.2d81383489b04p-39, 0x1.43f59ca61a129p-38, 0x1.fffffffffffffp-1}, {0x0p+0, 0x0p+0, -0x1.fffffffffffffp-1}, {0x1.2d81381f84e7bp-39, 0x1.43f59c8f848ddp-38, -0x1.fffffffffffffp-1}},
         {{0x0p+0, 0x0p+0, 0x1.279a74590331cp-1}, {0x1.faaf874070bdcp-39, 0x1.63623c94b36ap-39, 0x1.279a74590331cp-1}, {-0x1.b36d99858475p-42, 0x1.343f4c6b0cd8bp-38, 0x1.279a74590331cp-1}, {0x0p+0, 0x0p+0, -0x1.279a74590331cp-1}, {-0x1.b36d996729a08p-42, 0x1.343f4c558fbbdp-38, -0x1.279a74590331cp-1}, {0x1.faaf871d1e365p-39, 0x1.63623c7bed15cp-39, -0x1.279a74590331cp-1}},
         {{0x0p+0, 0x0p+0, 0x1.fffffffffffffp-1}, {0x1.2d8137e0768e8p-39, 0x1.43f59c4bc3ffbp-38, 0x1.fffffffffffffp-1}, {0x0p+0, 0x0p+0, -0x1.fffffffffffffp-1}, {0x1.2d8137cb71c5fp-39, 0x1.43f59c352e7bp-38, -0x1.fffffffffffffp-1}},
         {{0x1.edb00d3bd6011p-39, -0x1.cb77f89fd9124p-40, 0x0p+0}, {0x0p+0, 0x0p+0, 0x0p+0}, {-0x1.edb00d3bd6011p-39, 0x1.cb77f89fd9124p-40, 0x0p+0}, {-0x1.d30183152daeap-38, -0x1.66400e86b6d1cp-38, 0x0p+0}, {0x1.aae8a26a8527p-42, -0x1.25fe056b51ad7p-37, 0x0p+0}}};

Paths loopsOf(const std::vector<std::vector<std::array<double, 3>>>& data)
{
    Paths out;
    for (const auto& l : data) {
        Path p;
        p.closed = true;
        for (const auto& v : l)
            p.v.push_back(vtx(v[0], v[1], v[2]));
        out.push_back(p);
    }
    return out;
}

// The areas of one input under the rules agree where they must (B20, B21 kind 1: no closed form):
// {w != 0} is {w > 0} and {w < 0}, disjoint, so area(NonZero) = area(Positive) + area(Negative).
// Each area is within 8 eps times the length of the loops of the exact one (the bound of the
// closed forms), so the three within 3 times that: measured as |area(NonZero) - area(Positive) -
// area(Negative)| / (24 eps length).
double ruleIdentity(const Region& nz, const Region& pos, const Region& neg, double eps, double length)
{
    return std::fabs(nz.area() - pos.area() - neg.area()) / (24.0 * eps * length);
}

void partedWedges(Rng& rng)
{
    const int saved = membershipPoints;
    membershipPoints = 24;
    OwnCount own;
    long wedgeCuts = 0;
    double identity = 0.0, turnedArea = 0.0;
    struct Case {
        const char*      name;
        Paths            base;
        int              scale;     // the binary exponent of the data
        std::vector<int> orients;   // the orientations that failed
    };
    const std::vector<Case> cases = {
        {"B20 sixteen circles and a pentagon", loopsOf(kSixteenAndPentagon), -201, {0, 3, 4, 5}},
        {"B20 fourteen circles and a square", loopsOf(kFourteenAndSquare), -38, {0}},
    };
    for (const Case& c : cases) {
        const std::vector<int> orients = g_allScales ? std::vector<int>{0, 1, 2, 3, 4, 5, 6, 7} : c.orients;
        const std::vector<int> moves = g_allScales ? std::vector<int>{0, -c.scale - 1} : std::vector<int>{0};
        for (const int e : moves) {
            double eo0 = -1.0;     // the EvenOdd area of the first orientation, scaled back by 4^-e
            for (const int o : orients) {
                const Paths in = scalePow2(orient8(c.base, o), e);
                const std::string nm = tagOf(c.name, o, c.scale + e);
                const FillRule rules[4] = {FillRule::EvenOdd, FillRule::NonZero, FillRule::Positive, FillRule::Negative};
                Region byRule[4];
                bool all4 = true;
                double eps = 0.0;
                for (int q = 0; q < 4; ++q) {
                    // Every rule in the first orientation, EvenOdd (the rule that failed) in the others.
                    if (rules[q] != FillRule::EvenOdd && !g_allScales && o != orients.front()) {
                        all4 = false;
                        continue;
                    }
                    byRule[q] = tangentRegion(in, rules[q], -1.0, nm, rng, &eps);
                    if (rules[q] == FillRule::EvenOdd)
                        wedgeCuts += detail::lastTopologyStats().i1WedgeCuts;
                }
                // The areas: the identity of the rules, and EvenOdd the same in every orientation
                // (exact maps; the area scales by 4^e exactly), each within 8 eps length of the exact.
                const double length = inputLength(in);
                if (all4) {
                    const double d = ruleIdentity(byRule[1], byRule[2], byRule[3], eps, length);
                    identity = std::max(identity, d);
                    CHECK_MSG(d <= 1.0, nm + ": area(NonZero) differs from area(Positive) + area(Negative)");
                }
                const double eo = std::ldexp(byRule[0].area(), -2 * e);
                if (eo0 < 0.0) {
                    eo0 = eo;
                } else {
                    const double d = std::fabs(eo - eo0) / (16.0 * std::ldexp(eps, -e) * inputLength(c.base));
                    turnedArea = std::max(turnedArea, d);
                    CHECK_MSG(d <= 1.0, nm + ": the EvenOdd area differs from that of the first orientation");
                }
            }
        }
    }
    // The wedge cut serves the vertices of its own data: with the trouble points of the
    // steps before it dropped, each case is still Ok (tangentRegion checks it), and the wedge
    // cut runs on at least one of them. Which inputs need it depends on the rounding of the
    // steps before, which differs between compilers and maths libraries, so every case and
    // orientation is tried until one does.
    {
        int cutsHere = 0;
        detail::setWedgeTroubleDroppedForTest(true);
        for (const Case& c : cases) {
            for (int o = 0; o < 8 && cutsHere == 0; ++o) {
                const Paths in = orient8(c.base, o);
                tangentRegion(in, FillRule::EvenOdd, -1.0, tagOf(std::string(c.name) + " (trouble of the steps before dropped)", o, c.scale), rng);
                cutsHere = detail::lastTopologyStats().i1WedgeCuts;
            }
            if (cutsHere > 0)
                break;
        }
        detail::setWedgeTroubleDroppedForTest(false);
        std::printf("B20: %d wedge tips cut with the trouble points of the steps before dropped\n", cutsHere);
        CHECK_MSG(cutsHere > 0, "B20: the wedge cut did not run on its own data");
    }
    membershipPoints = saved;
    own.report("B20", false);
    GUARANTEE("B20 |area(NonZero) - area(Positive) - area(Negative)| / (24 eps length)", identity, 1.0);
    GUARANTEE("B20 |area(EvenOdd) - that of the first orientation| / (16 eps length)", turnedArea, 1.0);
    std::printf("B20: %ld wedge tips cut in the EvenOdd regions\n", wedgeCuts);
    CHECK_MSG(wedgeCuts > 0, "B20: the wedge cut never ran");
}

// ---- B21: tangent families outside the proved class of tangencies. The
// touch point P stored on none of the curves or on some of them only; arcs that end before their
// sides part (partial arcs closed by their chords, short ones within 1e-4 to 0.5 rad of P); a
// rectangle or a triangle with a side along the common tangent, P stored on it or not. Radii in
// ratio 1 - 10^U(-12, -2) or 1 to 500 eps apart. Kind 0: 3 to maxN circles of 2 to 6 arcs, nested
// on each side of the tangent, with a rectangle on one side or none, so that the areas under the
// four rules have closed forms. Kind 1: 3 to maxN partial arcs and a triangle or none; the areas
// checked by the identity of the rules (ruleIdentity). Each at 1, at a random 2^k (k in [-200,
// 200]) or moved by up to 2^30, turned by a random angle (a quarter turn in one of four).
// makeRegion under the four rules and the four operations of the even- and the odd-numbered
// loops, and for kind 0 the rectangle with the EvenOdd region of the circles: each Ok at attempt 0
// with P4 and G3. Part of this is proved (the order of the extraction's steps) and the rest is
// this gate (the verifier's vy_fam2 and vy_arc: 0 of 11,936 makeRegion and 17,248 booleans not
// clean).
double g_b21Identity = 0.0;

// A partial arc of the circle of centre (cx, 0) through P = (0, 0) (at the angle th0, pi for cx > 0,
// 0 for cx < 0), from th0 - a to th0 + b in 2 pieces a side (P stored if atV) or 2 pieces in all,
// closed by its chord; reversed for dir < 0.
Path partialArc(double cx, double r, double a, double b, bool atV, int pieces, int dir)
{
    const double pi = 3.14159265358979323846;
    const double th0 = cx > 0.0 ? pi : 0.0, a0 = th0 - a, a1 = th0 + b;
    std::vector<double> angs;
    if (atV) {
        for (int i = 0; i < pieces; ++i)
            angs.push_back(a0 + (th0 - a0) * i / pieces);
        for (int i = 0; i <= pieces; ++i)
            angs.push_back(th0 + (a1 - th0) * i / pieces);
    } else {
        for (int i = 0; i <= 2 * pieces; ++i)
            angs.push_back(a0 + (a1 - a0) * i / (2 * pieces));
    }
    Path p;
    p.closed = true;
    for (std::size_t i = 0; i < angs.size(); ++i) {
        camclip::Vertex v;
        const bool isP = atV && angs[i] == th0;
        v.p = isP ? Point{0.0, 0.0} : Point{cx + r * std::cos(angs[i]), r * std::sin(angs[i])};
        v.bulge = i + 1 < angs.size() ? std::tan((angs[i + 1] - angs[i]) / 4.0) : 0.0;
        p.v.push_back(v);
    }
    if (dir < 0)
        p = reversed(p);
    return p;
}

// A polygon through the points, reversed for dir < 0.
Path polygonOf(const std::vector<Point>& q, int dir)
{
    Path p;
    p.closed = true;
    for (const Point& a : q)
        p.v.push_back(vtx(a.x, a.y, 0.0));
    return dir < 0 ? reversed(p) : p;
}

void outsideClass(Rng& rng, int families, int maxN, const std::string& prefix)
{
    const double pi = 3.14159265358979323846;
    const int saved = membershipPoints;
    membershipPoints = std::min(membershipPoints, 24);
    OwnCount own;
    const FillRule rules[4] = {FillRule::EvenOdd, FillRule::NonZero, FillRule::Positive, FillRule::Negative};
    for (int i = 0; i < families; ++i) {
        const int kind = i % 2;
        const double ang = rng.uniform(0.0, 1.0) < 0.25 ? pi / 2.0 * std::floor(rng.uniform(0.0, 4.0)) : rng.uniform(0.0, 2.0 * pi);
        double s = 1.0;
        Point t{0.0, 0.0};
        if (i % 3 == 1) {
            s = std::ldexp(1.0, static_cast<int>(std::floor(rng.uniform(-200.0, 201.0))));
        } else if (i % 3 == 2) {
            const int e = static_cast<int>(rng.uniform(8.0, 30.0));
            t = Point{std::ldexp(rng.uniform(-1.0, 1.0), e), std::ldexp(rng.uniform(-1.0, 1.0), e)};
        }
        const int n = 3 + static_cast<int>(rng.uniform(0.0, maxN - 2.0));
        int nR = std::min(n, 1 + static_cast<int>(rng.uniform(0.0, n)));
        if (rng.uniform(0.0, 1.0) < 0.4)
            nR = n;
        const int nL = n - nR;
        // P on none of the curves, or on some (the proved class stores it on every curve).
        const int store = rng.uniform(0.0, 1.0) < 0.5 ? 0 : 2;
        const bool epsGap = rng.uniform(0.0, 1.0) < 0.5;
        const double ratio = 1.0 - std::pow(10.0, rng.uniform(-12.0, -2.0));
        const int sideMode = static_cast<int>(rng.uniform(0.0, 3.0));   // 0 none, 1 right of the tangent, 2 left
        const bool sideAtV = store == 2 && rng.uniform(0.0, 1.0) < 0.5;
        const int sideDir = rng.uniform(0.0, 1.0) < 0.5 ? 1 : -1;
        const bool shortArcs = kind == 1 && rng.uniform(0.0, 1.0) < 0.5;
        const double r0[2] = {std::exp(rng.uniform(-1.0, 1.0)), std::exp(rng.uniform(-1.0, 1.0))};
        // eps in the frame of the family (about 2^-32 of the largest coordinate).
        const double extent = std::max(2.5 * std::max(r0[0], r0[1]) + 1.0, (std::fabs(t.x) + std::fabs(t.y)) / s);
        const double epsU = std::ldexp(extent, -32);
        Paths in, circles;
        std::vector<double> radii[2];
        std::vector<int> dirs[2];
        double rmax = 0.0;
        for (int side = 0; side < 2; ++side) {
            double r = r0[side];
            const int count = side == 0 ? nR : nL;
            for (int k = 0; k < count; ++k) {
                const bool atV = store == 2 && rng.uniform(0.0, 1.0) < 0.5;
                const int dir = rng.uniform(0.0, 1.0) < 0.5 ? 1 : -1;
                const double cx = side == 0 ? r : -r;
                if (kind == 0) {
                    Path c = tangentCircle(cx, r, side == 0 ? pi : 0.0, atV, rng.uniform(0.0, 7.0), 2 + static_cast<int>(rng.uniform(0.0, 5.0)));
                    in.push_back(dir < 0 ? reversed(c) : c);
                } else {
                    const double a = shortArcs ? std::exp(rng.uniform(std::log(1e-4), std::log(0.5))) : rng.uniform(0.1, 3.0);
                    const double b = shortArcs ? std::exp(rng.uniform(std::log(1e-4), std::log(0.5))) : rng.uniform(0.1, 3.0);
                    in.push_back(partialArc(cx, r, a, b, atV, 1 + static_cast<int>(rng.uniform(0.0, 3.0)), dir));
                }
                radii[side].push_back(r);
                dirs[side].push_back(dir);
                rmax = std::max(rmax, r);
                r = epsGap ? r - std::min(std::exp(rng.uniform(0.0, std::log(500.0))) * epsU, 0.9 * r0[side] / n) : r * ratio;
            }
        }
        circles = in;
        // The polygon with a side along the tangent x = 0, on the side sideMode.
        const double W = 2.5 * rmax + 0.5, H1 = 1.5 * rmax + 0.3, H2 = 1.2 * rmax + 0.7, sx = sideMode == 1 ? 1.0 : -1.0;
        if (sideMode != 0) {
            std::vector<Point> q;
            if (kind == 0)
                q = {Point{0.0, -H1}, Point{sx * W, -H1}, Point{sx * W, H2}, Point{0.0, H2}};
            else
                q = {Point{0.0, -H1}, Point{sx * W, 0.3 * (H2 - H1)}, Point{0.0, H2}};
            if (sideAtV)
                q.push_back(Point{0.0, 0.0});
            if (sideMode == 2)
                std::reverse(q.begin(), q.end());
            in.push_back(polygonOf(q, sideDir));
        }
        // The areas under the rules (kind 0): nested discs on each side, the rectangle over the
        // discs of its side.
        double want[4] = {0.0, 0.0, 0.0, 0.0};
        if (kind == 0) {
            auto fills = [&](int q, int w) {
                return rules[q] == FillRule::EvenOdd ? (w % 2 != 0) : rules[q] == FillRule::NonZero ? w != 0 : rules[q] == FillRule::Positive ? w > 0 : w < 0;
            };
            for (int side = 0; side < 2; ++side) {
                int w = sideMode == side + 1 ? sideDir : 0;
                const std::vector<double>& rs = radii[side];
                for (std::size_t k = 0; k < rs.size(); ++k) {
                    w += dirs[side][k];
                    const double lune = pi * (rs[k] * rs[k] - (k + 1 < rs.size() ? rs[k + 1] * rs[k + 1] : 0.0));
                    for (int q = 0; q < 4; ++q)
                        if (fills(q, w))
                            want[q] += lune * s * s;
                }
            }
            if (sideMode != 0) {
                const std::vector<double>& rs = radii[sideMode - 1];
                const double rest = W * (H1 + H2) - (rs.empty() ? 0.0 : pi * rs[0] * rs[0]);
                for (int q = 0; q < 4; ++q)
                    if (fills(q, sideDir))
                        want[q] += rest * s * s;
            }
        }
        const Paths fam = turned(in, ang, s, t);
        const std::string nm = prefix + std::to_string(i) + " (kind " + std::to_string(kind) + ", " + std::to_string(nR) + " and " +
                               std::to_string(nL) + ", store " + std::to_string(store) + (shortArcs ? ", short" : "") + ", side " +
                               std::to_string(sideMode) + (sideAtV ? " at P" : "") + ")";
        Region byRule[4];
        double eps = 0.0;
        for (int q = 0; q < 4; ++q)
            byRule[q] = tangentRegion(fam, rules[q], kind == 0 ? want[q] : -1.0, nm, rng, &eps);
        if (kind == 1) {
            const double d = ruleIdentity(byRule[1], byRule[2], byRule[3], eps, inputLength(fam));
            g_b21Identity = std::max(g_b21Identity, d);
            CHECK_MSG(d <= 1.0, nm + ": area(NonZero) differs from area(Positive) + area(Negative)");
        }
        tangentOperations(fam, nm, rng);
        if (kind == 0 && sideMode != 0) {
            const long failsBefore = state().failures;
            const Paths circ = turned(circles, ang, s, t);
            const Region A = region(Paths{fam.back()}), B = region(circ, FillRule::EvenOdd);
            for (int k = 0; k < 4; ++k)
                run(kOps[k], A, B, nm + " rectangle with the circles", rng);
            ++g_b16Cases;
            if (state().failures != failsBefore)
                ++g_b16Bad;
        }
    }
    membershipPoints = saved;
    own.report("B21");
    GUARANTEE("B21 |area(NonZero) - area(Positive) - area(Negative)| / (24 eps length)", g_b21Identity, 1.0);
}

// B22: the sub-cases of tangent families that are measured, not proved, each built on purpose
// (B21 reaches them only by chance). Right of the tangent x = 0 at P = (0, 0), d the difference
// of two radii in eps, the sides part at the angle about 1 / sqrt(d / eps):
// - kind 0, case (2), the two apex circles the same: arcs of one circle through P that end at
//   one point (the same arc again, with P stored or not, other pieces, either direction), or one
//   ends before the other on the same circle, or a circle 1 to 4 units of the last place smaller
//   through P; with an arc of a near-equal circle (1 to 500 eps) and, in half, a circle on the
//   other side;
// - kind 1, case (2), one side ends before they part and the other goes on: an arc ending at w
//   at 5 to 90 per cent of the parting angle, a near-equal arc going on to 1.5 to 6 times it, in
//   half a triangle with a corner at w (the very double) whose sides cross the other arc near w;
// - kind 2, case (1), the touch point not stored on every curve: 3 to 6 near-equal circles, P
//   stored on some, the others moved by up to 2 eps along the normal so that they pass P within
//   2 eps without visiting it, and a rectangle with a side along the tangent (P on it or not).
// Each family at 1, at a random 2^k or moved, turned by a random angle; makeRegion under the four
// rules (the identity of the rules for the areas) and the four operations of the even- and the
// odd-numbered loops, each Ok at attempt 0 with P4 and G3. The steps of the extraction that served
// them are counted (the repair, the pin, the family cut, the wedge cut).
double g_b22Identity = 0.0;

void subCases(Rng& rng, int families, const std::string& prefix)
{
    const double pi = 3.14159265358979323846;
    const int saved = membershipPoints;
    membershipPoints = std::min(membershipPoints, 24);
    OwnCount own;
    const FillRule rules[4] = {FillRule::EvenOdd, FillRule::NonZero, FillRule::Positive, FillRule::Negative};
    long kinds[3] = {0, 0, 0}, served[5] = {0, 0, 0, 0, 0}, regions = 0;
    for (int i = 0; i < families; ++i) {
        const int kind = i % 3;
        ++kinds[kind];
        const double ang = rng.uniform(0.0, 1.0) < 0.25 ? pi / 2.0 * std::floor(rng.uniform(0.0, 4.0)) : rng.uniform(0.0, 2.0 * pi);
        double s = 1.0;
        Point t{0.0, 0.0};
        if ((i / 3) % 3 == 1) {
            s = std::ldexp(1.0, static_cast<int>(std::floor(rng.uniform(-200.0, 201.0))));
        } else if ((i / 3) % 3 == 2) {
            const int e = static_cast<int>(rng.uniform(8.0, 30.0));
            t = Point{std::ldexp(rng.uniform(-1.0, 1.0), e), std::ldexp(rng.uniform(-1.0, 1.0), e)};
        }
        const double r = std::exp(rng.uniform(-1.0, 1.0));
        const double extent = std::max(2.5 * r + 1.0, (std::fabs(t.x) + std::fabs(t.y)) / s);
        const double epsU = std::ldexp(extent, -32);
        const double c = std::exp(rng.uniform(0.0, std::log(500.0)));   // the gap in eps
        const double rB = r - c * epsU;
        const double part = 1.0 / std::sqrt(c);                          // the parting angle
        auto dirOf = [&rng]() { return rng.uniform(0.0, 1.0) < 0.5 ? 1 : -1; };
        auto pieces = [&rng]() { return 1 + static_cast<int>(rng.uniform(0.0, 3.0)); };
        auto shortAngle = [&rng]() { return std::exp(rng.uniform(std::log(1e-4), std::log(0.3))); };
        Paths in;
        std::string what;
        if (kind == 0) {
            const double a = shortAngle(), b = shortAngle();
            const bool atV = rng.uniform(0.0, 1.0) < 0.5;
            in.push_back(partialArc(r, r, a, b, atV, pieces(), dirOf()));
            const int variant = static_cast<int>(rng.uniform(0.0, 3.0));
            if (variant == 0) {
                in.push_back(partialArc(r, r, a, b, rng.uniform(0.0, 1.0) < 0.5, pieces(), dirOf()));
                what = "the same arc";
            } else if (variant == 1) {
                in.push_back(partialArc(r, r, a, b * rng.uniform(0.2, 0.9), atV, pieces(), dirOf()));
                what = "one circle, one arc shorter";
            } else {
                double r2 = r;
                const int ulps = 1 + static_cast<int>(rng.uniform(0.0, 4.0));
                for (int k = 0; k < ulps; ++k)
                    r2 = std::nextafter(r2, 0.0);
                in.push_back(partialArc(r2, r2, a, b, atV, pieces(), dirOf()));
                what = std::to_string(ulps) + " ulps smaller";
            }
            in.push_back(partialArc(rB, rB, rng.uniform(0.0, 1.0) < 0.5 ? shortAngle() : rng.uniform(0.1, 3.0), shortAngle(),
                                    rng.uniform(0.0, 1.0) < 0.5, pieces(), dirOf()));
            if (rng.uniform(0.0, 1.0) < 0.5)
                in.push_back(partialArc(-r, r, shortAngle(), shortAngle(), true, pieces(), dirOf()));
        } else if (kind == 1) {
            const double b = part * rng.uniform(0.05, 0.9), b2 = std::min(3.0, part * rng.uniform(1.5, 6.0));
            const double a = rng.uniform(0.0, 1.0) < 0.5 ? part * rng.uniform(0.05, 0.9) : rng.uniform(0.1, 3.0);
            Path A = partialArc(r, r, a, b, rng.uniform(0.0, 1.0) < 0.7, pieces(), 1);
            const Point w = A.v.back().p;   // the end w of the first arc, the very double written
            in.push_back(dirOf() < 0 ? reversed(A) : A);
            in.push_back(partialArc(rB, rB, rng.uniform(0.1, 3.0), b2, rng.uniform(0.0, 1.0) < 0.7, pieces(), dirOf()));
            what = "one side ends before they part";
            if (rng.uniform(0.0, 1.0) < 0.5) {
                const double L = 0.3 * r, h = L * rng.uniform(0.05, 1.0);
                in.push_back(polygonOf({w, Point{w.x + L, w.y + h}, Point{w.x + L, w.y - h}}, dirOf()));
                what += ", a triangle at its end";
            }
        } else {
            const int n = 3 + static_cast<int>(rng.uniform(0.0, 4.0));
            double rr = r;
            int stored = 0;
            for (int k = 0; k < n; ++k) {
                const bool atV = (k == 0 || rng.uniform(0.0, 1.0) < 0.4);
                const double moved = atV ? 0.0 : rng.uniform(-2.0, 2.0) * epsU;
                stored += atV ? 1 : 0;
                Path cc = tangentCircle(rr + moved, rr, pi, atV, rng.uniform(0.0, 7.0), 2 + static_cast<int>(rng.uniform(0.0, 4.0)));
                in.push_back(dirOf() < 0 ? reversed(cc) : cc);
                rr -= std::min(std::exp(rng.uniform(0.0, std::log(500.0))) * epsU, 0.9 * r / n);
            }
            const bool sideAtV = rng.uniform(0.0, 1.0) < 0.5;
            std::vector<Point> q = {Point{0.0, -1.5 * r - 0.3}, Point{-2.5 * r - 0.5, -1.5 * r - 0.3}, Point{-2.5 * r - 0.5, 1.2 * r + 0.7},
                                    Point{0.0, 1.2 * r + 0.7}};
            if (sideAtV)
                q.push_back(Point{0.0, 0.0});
            in.push_back(polygonOf(q, dirOf()));
            what = std::to_string(stored) + " of " + std::to_string(n) + " circles store P" + (sideAtV ? ", the rectangle too" : "");
        }
        const Paths fam = turned(in, ang, s, t);
        const std::string nm = prefix + std::to_string(i) + " (kind " + std::to_string(kind) + ", " + what + ", gap " +
                               std::to_string(c) + " eps)";
        Region byRule[4];
        double eps = 0.0;
        for (int q = 0; q < 4; ++q) {
            byRule[q] = tangentRegion(fam, rules[q], -1.0, nm, rng, &eps);
            const detail::TopologyStats& st = detail::lastTopologyStats();
            ++regions;
            served[0] += st.i1Repairs + st.i1Unmerged > 0 ? 1 : 0;
            served[1] += st.i1Pins > 0 ? 1 : 0;
            served[2] += st.i1FamilyCuts > 0 ? 1 : 0;
            served[3] += st.i1WedgeCuts > 0 ? 1 : 0;
            served[4] += st.i1Rounds > 0 ? 1 : 0;
        }
        const double d = ruleIdentity(byRule[1], byRule[2], byRule[3], eps, inputLength(fam));
        g_b22Identity = std::max(g_b22Identity, d);
        CHECK_MSG(d <= 1.0, nm + ": area(NonZero) differs from area(Positive) + area(Negative)");
        tangentOperations(fam, nm, rng);
    }
    membershipPoints = saved;
    std::printf("B22: %ld families of kind 0 (the same apex circle), %ld of kind 1 (one side ends), %ld of kind 2 (P not stored on all)\n",
                kinds[0], kinds[1], kinds[2]);
    std::printf("B22: %ld makeRegion; the output check found a pair in %ld, repaired at common ends in %ld, pinned in %ld, family cut in "
                "%ld, wedge cut in %ld\n",
                regions, served[4], served[0], served[1], served[2], served[3]);
    own.report("B22", false);
    GUARANTEE("B22 |area(NonZero) - area(Positive) - area(Negative)| / (24 eps length)", g_b22Identity, 1.0);
}

// B23: the order of the steps of the extraction. Two families of B22
// (seed 4242, families 60 and 44, EvenOdd) whose repair needs rounds of the exact check of I1 and
// then passes it: an arc of a circle through P with a shorter arc of the same circle and a
// near-equal arc (the wedge cut serves it), and three near-equal circles, two of them storing P,
// with a rectangle (the family cut serves it). With setRepairC5RefusedForTest the repair's
// loops are refused as if C5 had failed on them: the driver must then take the family cut or the
// wedge cut in the same attempt (Ok at attempt 0, P4, G3), not end the attempt. No input is known on which C5 refuses loops
// that pass I1, hence the hook.
const std::vector<std::vector<std::array<double, 3>>> kSameCircleShorterArc = {
    {{0x1.d0456d31e3a54p+18, 0x1.6f496453e12d3p+10, 0x1.de86689359527p-15}, {0x1.d0456d2fe3942p+18, 0x1.6f4964540e0b5p+10, 0x1.de86689355527p-15}, {0x1.d0456d2de383p+18, 0x1.6f4964541dp+10, 0x1.fbc889f8842d9p-9}, {0x1.d0456ca60d031p+18, 0x1.6f496346abbedp+10, 0x1.fbc889f8842d9p-9}, {0x1.d0456c1e3edcdp+18, 0x1.6f49601e688b7p+10, 0x0p+0}},
    {{0x1.d0456d31e3a54p+18, 0x1.6f496453e12d3p+10, 0x1.de86689359527p-15}, {0x1.d0456d2fe3942p+18, 0x1.6f4964540e0b5p+10, 0x1.de86689355527p-15}, {0x1.d0456d2de383p+18, 0x1.6f4964541dp+10, 0x1.95aa703418b9ap-9}, {0x1.d0456cc15ddf4p+18, 0x1.6f4963a824e7bp+10, 0x1.95aa703418a9ap-9}, {0x1.d0456c54dc7d8p+18, 0x1.6f4961a4435e1p+10, 0x0p+0}},
    {{0x1.d0456d7407f7dp+18, 0x1.6f4964083bac5p+10, 0x1.1845d1a08cb29p-10}, {0x1.d0456d5089c3fp+18, 0x1.6f49644198d64p+10, 0x1.1845d1a08cb29p-10}, {0x1.d0456d2d0b669p+18, 0x1.6f4964541a2fbp+10, 0x0p+0}},
    {{0x1.d0456956135a7p+18, 0x1.6f499bb588c05p+10, -0x0p+0}, {0x1.d0457025a9d02p+18, 0x1.6f498550d65ffp+10, -0x1.d9f0e7537dd1cp-8}, {0x1.d0456f28c2317p+18, 0x1.6f4972fea204ap+10, -0x1.d9f0e7537dd1dp-8}, {0x1.d0456e2b6e017p+18, 0x1.6f4967fef086ep+10, -0x1.d9f0e7537dd1dp-8}, {0x1.d0456d2de383p+18, 0x1.6f4964541dp+10, -0x1.331ce28a0ff3ap-7}, {0x1.d0456be555ed1p+18, 0x1.6f496a7cdbe91p+10, -0x1.331ce28a0ff3ap-7}, {0x1.d0456a9d3e881p+18, 0x1.6f497cf4e16f7p+10, -0x1.331ce28a0ff3ap-7}},
};

const std::vector<std::vector<std::array<double, 3>>> kTwoOfThreeStoreP = {
    {{-0x1.ddc8138232246p+21, 0x1.575de4b2dbd5cp+20, 0x1.fffffffffffffp-1}, {-0x1.ddc83157cc6c4p+21, 0x1.575de79b56717p+20, 0x1.fffffffffffffp-1}},
    {{-0x1.ddc8138232246p+21, 0x1.575de4b2dbd5cp+20, -0x1.a827999fcef32p-2}, {-0x1.ddc822d4e93ecp+21, 0x1.575dc8e6a037dp+20, -0x1.a827999fcef32p-2}, {-0x1.ddc830bb070dbp+21, 0x1.575de78c0e6c9p+20, -0x1.a827999fcef32p-2}, {-0x1.ddc821684ff36p+21, 0x1.575e03584a0a8p+20, -0x1.a827999fcef32p-2}},
    {{-0x1.ddc8299841855p+21, 0x1.575de97f7be15p+20, -0x1.fffffffffffffp-1}, {-0x1.ddc813a85ab29p+21, 0x1.575de21115d2ep+20, -0x1.fffffffffffffp-1}},
    {{-0x1.ddc8124d1b782p+21, 0x1.575e163e9b1b9p+20, -0x0p+0}, {-0x1.ddc8138232246p+21, 0x1.575de4b2dbd5cp+20, -0x0p+0}, {-0x1.ddc814a753befp+21, 0x1.575db5b5ef4fcp+20, -0x0p+0}, {-0x1.ddc7eb5d89af7p+21, 0x1.575db1afa3bc3p+20, -0x0p+0}, {-0x1.ddc7e9035168ap+21, 0x1.575e12384f88p+20, -0x0p+0}},
};

void repairRefused(Rng& rng)
{
    const int saved = membershipPoints;
    membershipPoints = 24;
    OwnCount own;
    struct Case {
        const char* name;
        Paths       in;
        bool        wedge;   // the wedge cut serves it (else the family cut)
    };
    const std::vector<Case> cases = {
        {"B23 one circle, one arc shorter (B22 seed 4242 family 60)", loopsOf(kSameCircleShorterArc), true},
        {"B23 two of three circles store P (B22 seed 4242 family 44)", loopsOf(kTwoOfThreeStoreP), false},
    };
    for (const Case& c : cases) {
        for (const FillRule rule : {FillRule::EvenOdd, FillRule::NonZero}) {
            const std::string nm = std::string(c.name) + " rule " + std::to_string(static_cast<int>(rule));
            tangentRegion(c.in, rule, -1.0, nm, rng);
            const int rounds = detail::lastTopologyStats().i1Rounds;
            std::printf("%s: the repair took %d rounds of the exact check\n", nm.c_str(), rounds);
            CHECK_MSG(rounds > 0, nm + ": the repair found no pair (the hook would test nothing)");
            detail::setRepairC5RefusedForTest(true);
            tangentRegion(c.in, rule, -1.0, nm + " with the repair refused by C5", rng);
            detail::setRepairC5RefusedForTest(false);
            const detail::TopologyStats& st = detail::lastTopologyStats();
            std::printf("%s with the repair refused: attempt %d, %d family tips, %d wedge tips\n", nm.c_str(), st.attempt, st.i1FamilyCuts,
                        st.i1WedgeCuts);
            CHECK_MSG(st.attempt == 0 && (c.wedge ? st.i1WedgeCuts : st.i1FamilyCuts) > 0,
                      nm + ": the cut after the refused repair did not give the result");
        }
    }
    membershipPoints = saved;
    own.report("B23", false);
}

void tangentFamilies(Rng& rng)
{
    const double pi = 3.14159265358979323846;
    const int saved = membershipPoints;
    membershipPoints = 24;
    // genTangentCircles(n) under turns that are not quarter turns: three or four circles tangent
    // at a stored vertex of each (the verifier's vx_tc_repro, and four cases of its scan with n =
    // 4 that failed while the fan was placed without cutting the arcs that blocked it). Before
    // Fallback with the empty region (c5Crossing, i1Unrepaired at every attempt).
    {
        struct Turned {
            int n;
            double ratio, ang;
        };
        const Turned cases[5] = {{3, 0.72719137486913787, 3.2699997237180325},
                                 {4, 0.87883859332783931, 4.2378039510215668},
                                 {4, 0.86879722221611777, 1.6644301104960921},
                                 {4, 0.91898488230643816, 5.1202077688540184},
                                 {4, 0.86686703277781518, 4.137094323497803}};
        for (const Turned& c : cases) {
            const Paths in = turned(genTangentCircles(c.n, Point{0.0, 0.0}, 1.0, c.ratio), c.ang, 1.0, Point{0.0, 0.0});
            double eo = 0.0, r = 1.0;
            for (int k = 0; k < c.n; ++k, r *= c.ratio)
                eo += (k % 2 == 0 ? 1.0 : -1.0) * pi * r * r;
            const std::string nm = "B16 genTangentCircles(" + std::to_string(c.n) + ") turned " + std::to_string(c.ang);
            tangentRegion(in, FillRule::EvenOdd, eo, nm, rng);
            tangentRegion(in, FillRule::NonZero, pi, nm, rng);
            tangentOperations(in, nm, rng);
            // The ring of the first two with the third (vx_tc_repro).
            const Region ring = run(BoolOp::Difference, region(Paths{in[0]}), region(Paths{in[1]}), nm + " ring", rng);
            const Region C2 = region(Paths{in[2]});
            for (int k = 0; k < 4; ++k)
                run(kOps[k], ring, C2, nm + " ring with the third", rng);
        }
    }
    // Three circles tangent at the origin, a stored vertex of each, with radii 1.2 eps apart
    // for two of them (the verifier's vx_rep2), and genTangentCircles(3, ratio 0.8) turned and
    // moved (vx_rc1): output loops joined at the origin, which must be parted there (P4).
    {
        const double b1 = 0x1.fffffffffffffp-1, b4 = 0x1.a827999fcef32p-2;
        Path a, b, c;
        a.closed = b.closed = c.closed = true;
        a.v = {vtx(0x0p+0, 0x0p+0, b1), vtx(-0x1.2ca949b44102cp+1, -0x1.bc8797a0ee7b2p-1, b1)};
        b.v = {vtx(0x0p+0, 0x0p+0, b4), vtx(-0x1.9bca5b0bd8be3p+0, 0x1.7b0e03ed4efd4p-1, b4),
               vtx(-0x1.2ca8ae81401e7p+1, -0x1.bc86b22a627f1p-1, b4), vtx(-0x1.7b0e03ed4efd8p-1, -0x1.9bca5b0bd8be5p+0, b4)};
        c.v = {vtx(0x0p+0, 0x0p+0, b1), vtx(-0x1.2ca8134e8f56fp+1, -0x1.bc85ccb44cf58p-1, b1)};
        const Paths in{a, b, c};
        tangentRegion(in, FillRule::EvenOdd, -1.0, "B16 vx_rep2", rng);
        tangentRegion(in, FillRule::NonZero, -1.0, "B16 vx_rep2", rng);
        tangentOperations(in, "B16 vx_rep2", rng);
        const double angs[2] = {1.4408937682067495, 5.0628663504320182};
        const Point moves[2] = {Point{0x1.5522cde457dc2p+9, 0x1.a34e9c193ad9p+14}, Point{0x1.d73fa9278e19p+7, 0x1.6b216ad98de0cp+10}};
        for (int i = 0; i < 2; ++i) {
            const Paths t = turned(genTangentCircles(3, Point{0.0, 0.0}, 1.0, 0.8), angs[i], 1.0, moves[i]);
            const std::string nm = "B16 vx_rc1 case " + std::to_string(i);
            tangentRegion(t, FillRule::EvenOdd, pi * (1.0 - 0.64 + 0.4096), nm, rng);
            tangentOperations(t, nm, rng);
        }
    }
    // Five circles tangent at the origin, a stored vertex of each, radii 1.1e-7 apart (15 eps of
    // the last attempt; vx_nested seed 9 case 35): a spike of one output loop at the origin among
    // the arcs of the other loops there, its chords chosen alone, blocked a third arc for
    // every k unless the chords at the spike are chosen with the other arcs.
    {
        const double q4 = 0x1.a827999fcef32p-2, h = 0x1.fffffffffffffp-1;
        Paths in(5);
        for (Path& p : in)
            p.closed = true;
        in[0].v = {vtx(0x0p+0, 0x0p+0, q4), vtx(0x1.d34c00aa2451fp-1, -0x1.99fad90b210cfp+0, q4),
                   vtx(0x1.41d06cb0199bp+1, -0x1.60a9b16c1dc81p-1, q4), vtx(0x1.99fad90b210d2p+0, 0x1.d34c00aa2452p-1, q4)};
        in[1].v = {vtx(0x0p+0, 0x0p+0, q4), vtx(0x1.d34bfe009e6p-1, -0x1.99fad6b532fb7p+0, q4),
                   vtx(0x1.41d06adac115cp+1, -0x1.60a9af69c796fp-1, q4), vtx(0x1.99fad6b532fb9p+0, 0x1.d34bfe009e601p-1, q4)};
        in[2].v = {vtx(0x0p+0, 0x0p+0, h), vtx(0x1.41d0690568932p+1, -0x1.60a9ad677168dp-1, h)};
        in[3].v = {vtx(0x0p+0, 0x0p+0, q4), vtx(0x1.d34bf8ad9287bp-1, -0x1.99fad20956e29p+0, q4),
                   vtx(0x1.41d0673010134p+1, -0x1.60a9ab651b3d9p-1, q4), vtx(0x1.99fad20956e2cp+0, 0x1.d34bf8ad9287cp-1, q4)};
        in[4].v = {vtx(0x0p+0, 0x0p+0, h), vtx(0x1.41d0655ab795fp+1, -0x1.60a9a962c5153p-1, h)};
        tangentRegion(in, FillRule::EvenOdd, 5.3371749123874164, "B16 five circles 1.1e-7 apart", rng);
        tangentRegion(in, FillRule::NonZero, -1.0, "B16 five circles 1.1e-7 apart", rng);
        tangentOperations(in, "B16 five circles 1.1e-7 apart", rng);
    }
    // Random families (tangentRandomFamilies): 60 from the run's generator, 600 with "all"; and,
    // so that the gate is not one seed's, 10 more from each of two generators of their own (the
    // long runs sweep four more seeds of 600 each: t_boolean_long_b16_1 to _4, argument "b16").
    membershipPoints = 12;
    tangentRandomFamilies(rng, g_allScales ? 600 : 60, "B16 random family ");
    for (const std::uint64_t seed : {11u, 23u}) {
        Rng sweep(seed);
        tangentRandomFamilies(sweep, 10, "B16 seed " + std::to_string(seed) + " family ");
    }
    membershipPoints = saved;
    // The cut of a loop at a stored point it passes twice, on its own: a disc's rim and a
    // hole inside it tangent at the origin, written as one loop, and one passing the origin three
    // times; every segment kept, in its direction, and no loop passing a point twice.
    {
        Path joined;
        joined.closed = true;
        joined.v = {vtx(0.0, 0.0, 1.0), vtx(2.0, 0.0, 1.0), vtx(0.0, 0.0, -1.0), vtx(1.0, 0.0, -1.0)};
        Path thrice = joined;
        thrice.v.push_back(vtx(0.0, 0.0, -1.0));
        thrice.v.push_back(vtx(0.5, 0.0, -1.0));
        Path plain = circleThrough(Point{0.0, 0.0}, 1.0, 0.3, 3);
        struct Want {
            const Path* p;
            int cuts;
        };
        for (const Want& w : {Want{&joined, 1}, Want{&thrice, 2}, Want{&plain, 0}}) {
            Paths loops{*w.p};
            const int cuts = detail::splitAtRepeatedPointsForTest(loops);
            CHECK_MSG(cuts == w.cuts && loops.size() == static_cast<std::size_t>(w.cuts + 1), "B16 split: cuts " + std::to_string(cuts));
            std::vector<std::array<double, 5>> before, after;
            auto segsOf = [](const Path& p, std::vector<std::array<double, 5>>& out) {
                for (std::size_t j = 0; j < p.v.size(); ++j) {
                    const Point a = p.v[j].p, b = p.v[(j + 1) % p.v.size()].p;
                    out.push_back(std::array<double, 5>{{a.x, a.y, b.x, b.y, p.v[j].bulge}});
                }
            };
            segsOf(*w.p, before);
            for (const Path& p : loops) {
                segsOf(p, after);
                for (std::size_t x = 0; x < p.v.size(); ++x)
                    for (std::size_t y = x + 1; y < p.v.size(); ++y)
                        CHECK_MSG(!(p.v[x].p.x == p.v[y].p.x && p.v[x].p.y == p.v[y].p.y), "B16 split: a loop still passes a point twice");
            }
            std::sort(before.begin(), before.end());
            std::sort(after.begin(), after.end());
            CHECK_MSG(before == after, "B16 split: the segments changed");
        }
    }
    std::printf("B16: %ld cases of curves tangent at one point (makeRegion with a fill rule, or four operations)\n", g_b16Cases);
    GUARANTEE("B16 tangent at one point: cases not Ok at attempt 0, or failing P4 or G3", static_cast<double>(g_b16Bad), 0.0);
    GUARANTEE("B16 |area - closed form| / (8 eps length)", g_b16Area, 1.0);
}

// ---- B15: the other rows of the catalogue as operands of the booleans.

// A cap: a chord on the x axis of the given length and an arc of radius R over it.
Path capLoop(double R, double chord)
{
    const double h = chord / 2.0;
    const double sag = R - std::sqrt(R * R - h * h);
    Path p;
    p.closed = true;
    p.v = {vtx(-h, 0.0, 0.0), vtx(h, 0.0, sag / h)};
    return p;
}

// n thin triangles about c, one a direction, each with its apex moved off c by gap times 0, 1 or
// 2 across its direction (the pencils of the catalogue as regions: through one point, and points gap apart).
Paths pencilWedges(int n, Point c, double len, double gap, double width)
{
    const double twoPi = 6.28318530717958647692;
    Paths out;
    for (int i = 0; i < n; ++i) {
        const double t = twoPi * i / n;
        const double ux = std::cos(t), uy = std::sin(t);
        const Point apex{c.x - gap * (i % 3) * uy, c.y + gap * (i % 3) * ux};
        const Point e1{apex.x + len * ux - width * uy, apex.y + len * uy + width * ux};
        const Point e2{apex.x + len * ux + width * uy, apex.y + len * uy - width * ux};
        out.push_back(genPolygon({apex, e2, e1}));
    }
    return out;
}

void catalogueOperands(Rng& rng)
{
    struct Item {
        std::string name;
        Paths a, b;
    };
    std::vector<Item> items;
    {
        const Paths p = genPlateWithTouchingHole(5.0, 2.0);
        items.push_back({"plate with a touching hole and a disc", p, Paths{genCircle(Point{0, 0}, 3.0)}});
        items.push_back({"plate with a touching hole and itself from another start", p, Paths{rotatedStart(p[0], 1), p[1]}});
    }
    items.push_back({"D shape and lens", Paths{genDShape(Point{0, 0}, 2.0, 0.5)}, Paths{genLens(Point{0.5, 0}, 2.0, 1.5)}});
    {
        Path h1, h2;
        h1.closed = h2.closed = true;
        h1.v = {vtx(-2, 0, 1.0), vtx(2, 0, 0.0)};
        h2.v = {vtx(2, 0, 1.0), vtx(-2, 0, 0.0)};
        items.push_back({"circle halves", Paths{h1}, Paths{h2}});
        items.push_back({"half circle and its circle", Paths{h1}, Paths{genCircle(Point{0, 0}, 2.0)}});
    }
    items.push_back({"concentric rings", Paths{genCircle(Point{0, 0}, 3.0), reversedCopy(genCircle(Point{0, 0}, 2.0))},
                     Paths{genCircle(Point{0, 0}, 2.5), reversedCopy(genCircle(Point{0, 0}, 2.0))}});
    {
        const double eps = tolerance(Box{-5, -5, 5, 5});
        for (double gapE : {0.0, 0.25, 1.0, 4.0}) {
            const std::string g = std::to_string(gapE);
            items.push_back({"pencil gap " + g + " eps and a square", pencilWedges(60, Point{0, 0}, 4.0, gapE * eps, 0.02), Paths{genRect(-1, -1, 2, 2)}});
            items.push_back({"two pencils gap " + g + " eps", pencilWedges(40, Point{0, 0}, 4.0, gapE * eps, 0.03),
                             pencilWedges(30, Point{0, 0}, 3.0, gapE * eps, 0.04)});
        }
    }
    {
        // Arcs at Rmax / 2, Rmax and 2 Rmax (Rmax = 2^44 eps for the cap's eps).
        const double Rmax = std::ldexp(tolerance(Box{-5, -1, 5, 1}), 44);
        for (double f : {0.5, 1.0, 2.0})
            items.push_back({"cap of radius " + std::to_string(f) + " Rmax and a rectangle", Paths{capLoop(f * Rmax, 10.0)},
                             Paths{genRect(-2, -1, 2, 1e-4)}});
    }
    {
        // The centre form with radii 1e-6 apart: a half circle whose ends are 1e-6 off a diameter.
        Path p;
        p.closed = true;
        p.v = {vtx(2, 0, bulgeOfCentre(Point{2, 0}, Point{-2, 1e-6}, Point{0, 0}, false)), vtx(-2, 1e-6, 0.0)};
        items.push_back({"centre form, radii 1e-6 apart, and a circle", Paths{p}, Paths{genCircle(Point{0, 0}, 2.0)}});
    }
    const int saved = membershipPoints;
    membershipPoints = 32;
    long cases = 0;
    double worst = 0.0;
    // Scale 1 in the default suite (time: the pencils), every scale 2^-10 to 2^10 in
    // t_boolean_long.
    const std::vector<int> scales = g_allScales ? g_scales : std::vector<int>{0};
    for (const Item& it : items)
        for (int e : scales)
            for (int o = 0; o < 8; ++o) {
                const std::string nm = "B15 " + tagOf(it.name, o, e);
                const Region A = region(scalePow2(orient8(it.a, o), e)), B = region(scalePow2(orient8(it.b, o), e));
                double ar[4];
                Report rep;
                for (int i = 0; i < 4; ++i)
                    ar[i] = run(kOps[i], A, B, nm, rng, &rep).area();
                ++cases;
                // P1: the identities within 8 eps times the perimeters.
                const double L = perimeter(A) + perimeter(B);
                const double err = std::max({std::fabs(ar[0] + ar[1] - A.area() - B.area()), std::fabs(ar[2] - (A.area() - ar[1])),
                                             std::fabs(ar[3] - (ar[0] - ar[1]))}) /
                                   (8.0 * rep.eps * L);
                worst = std::max(worst, err);
            }
    membershipPoints = saved;
    std::printf("B15: %ld cases of the catalogue rows as operands (%zu rows), 4 operations each\n", cases, items.size());
    GUARANTEE("B15 catalogue operands: P1 area identities / (8 eps perimeter)", worst, 1.0);
}

// ---- B13: every scale (2^k for k in {-250, -200, ..., 250}, and moved to 2^249).

void everyScale(Rng& rng)
{
    const double pi = 3.14159265358979323846;
    // Operands inside [-1, 1]^2 whose boxes have half diagonals of at least 1, so that every
    // scale 2^k with -250 <= k <= 249 keeps them in the domain: two squares, and two discs tangent
    // from inside at a stored vertex of both. For 2^250 itself, two squares inside
    // [-1/2, 1/2]^2 (half diagonal under 1, so in the domain at 2^250 and below it at 2^-250),
    // not moved.
    struct Pair {
        const char* name;
        Paths a, b;
        double want[4];
        bool top;
    };
    const Pair pairs[3] = {
        {"squares", Paths{genRect(-1, -1, 0.5, 0.5)}, Paths{genRect(-0.5, -0.5, 1, 1)}, {3.5, 1.0, 1.25, 2.5}, false},
        {"discs tangent inside", Paths{genCircle(Point{0, 0}, 1.0)}, Paths{genCircle(Point{0.25, 0}, 0.75)},
         {pi, pi * 0.5625, pi * 0.4375, pi * 0.4375}, false},
        {"small squares", Paths{genRect(-0.5, -0.5, 0.25, 0.25)}, Paths{genRect(-0.25, -0.25, 0.5, 0.5)}, {0.875, 0.25, 0.3125, 0.625}, true},
    };
    long cases = 0, bad = 0, skipped = 0;
    double worst = 0.0;
    const int saved = membershipPoints;
    membershipPoints = 24;
    for (const Pair& P : pairs)
        for (int k = -250; k <= 250; k += 50)
            for (int moved = 0; moved < 2; ++moved) {
                // Moved (k = 250, 0, -250): scaled to 2^min(k, 240) and moved by (2^249, -2^249).
                // At the top the scale is 2^249: the operands' half diagonals are up to sqrt(2)
                // times their scale, so 2^250 itself leaves the domain (M <= 2^250).
                if (P.top && (moved || k != 250))
                    continue;
                const int e = moved ? std::min(k, 240) : (P.top ? k : std::min(k, 249));
                Paths a = scalePow2(P.a, e), b = scalePow2(P.b, e);
                if (moved) {
                    if (k != 250 && k != 0 && k != -250)
                        continue;
                    const double m = std::ldexp(1.0, 249);
                    for (Paths* ps : {&a, &b})
                        for (Path& p : *ps)
                            for (camclip::Vertex& v : p.v)
                                v.p = Point{v.p.x + m, v.p.y - m};
                }
                if (!inDomain(a) || !inDomain(b)) {
                    ++skipped;
                    std::printf("B13 %s scale 2^%d%s: outside the domain, left out\n", P.name, e, moved ? " moved by 2^249" : "");
                    continue;
                }
                const std::string nm = std::string("B13 ") + P.name + " scale 2^" + std::to_string(e) + (moved ? " moved by 2^249" : "");
                ++cases;
                const long failsBefore = state().failures;
                const Region A = region(a), B = region(b);
                const double s2 = std::ldexp(1.0, 2 * e);
                for (int i = 0; i < 4; ++i) {
                    Report rep;
                    const Region R = run(kOps[i], A, B, nm, rng, &rep);
                    if (!moved || e == 240) {
                        const double L = perimeter(A) + perimeter(B);
                        worst = std::max(worst, std::fabs(R.area() - P.want[i] * s2) / (8.0 * rep.eps * L));
                    }
                }
                // intersectionArea and overlaps on the same operands, and unite(list).
                // (Moved by 2^249 from a small scale, the operands collapse under eps = 32 ulp(2^249)
                // and are empty: then so are these.)
                const bool collapsed = A.empty() || B.empty();
                CHECK_MSG(collapsed == (moved && e < 200), nm + ": the operands collapsed or not as expected");
                Report ri;
                const double ia = intersectionArea(A, B, Options(), &ri);
                CHECK_MSG(clean(ri) && (ia > 0.0) == !collapsed && overlaps(A, B, 0.0) == !collapsed, nm + ": intersectionArea, overlaps");
                Report ru;
                const Region U = unite(std::vector<Region>{A, B}, Options(), &ru);
                CHECK_MSG(clean(ru) && U.empty() == collapsed, nm + ": unite(list)");
                if (state().failures != failsBefore)
                    ++bad;
            }
    // The verifier's probe: regions made at scale 1 and moved by transformed() to 2^-225, 2^-235
    // and 2^-245 (inside the domain; their automatic eps is below 2^-250). unite and
    // intersectionArea crashed there (the public nest refused the eps).
    for (int e : {-225, -235, -245}) {
        const Region A0 = region(Paths{genRect(0, 0, 10, 10)}), B0 = region(Paths{genRect(5, 5, 15, 15)});
        const Region A = transformed(A0, Transform::scale(std::ldexp(1.0, e))), B = transformed(B0, Transform::scale(std::ldexp(1.0, e)));
        const std::string nm = "B13 transformed squares scale 2^" + std::to_string(e);
        ++cases;
        const long failsBefore = state().failures;
        CHECK_MSG(inDomain(A) && inDomain(B), nm + ": not in the domain");
        const double s2 = std::ldexp(1.0, 2 * e);
        const double want[4] = {175.0, 25.0, 75.0, 150.0};
        for (int i = 0; i < 4; ++i) {
            Report rep;
            const Region R = run(kOps[i], A, B, nm, rng, &rep);
            worst = std::max(worst, std::fabs(R.area() - want[i] * s2) / (8.0 * rep.eps * (perimeter(A) + perimeter(B))));
        }
        Report ri;
        const double ia = intersectionArea(A, B, Options(), &ri);
        CHECK_MSG(clean(ri) && std::fabs(ia - 25.0 * s2) <= 1e-12 * 25.0 * s2, nm + ": intersectionArea");
        if (state().failures != failsBefore)
            ++bad;
    }
    // A region inside the domain with a loop that alone is below its floor: a unit square and a
    // square of side 2^-22 beside it, made at scale 1 and moved to 2^-235 by transformed() (the
    // region's eps is then about 2^-266, so the small loop, of half diagonal 2^-257.5, is kept).
    // Its loops enter the arrangement of a boolean one by one; the domain check of a caller's
    // path would refuse the small one; a loop of a region is not checked alone.
    {
        const double k = std::ldexp(1.0, -235), sm = std::ldexp(1.0, -22), h = std::ldexp(1.0, -23);
        const Transform T = Transform::scale(k);
        const Region A = transformed(region(Paths{genRect(0, 0, 1, 1), genRect(2, 0, 2 + sm, sm)}), T);
        const Region B = transformed(region(Paths{genRect(2 + h, h, 2 + h + sm, h + sm)}), T);
        ++cases;
        const long failsBefore = state().failures;
        CHECK_MSG(A.size() == 2 && inDomain(A) && inDomain(B) && inDomain(A[0].path) != inDomain(A[1].path),
                  "B13 the region with a loop below the floor");
        const double k2 = k * k;
        const double want[4] = {(1 + 2 * sm * sm - h * h) * k2, h * h * k2, (1 + sm * sm - h * h) * k2, (1 + 2 * sm * sm - 2 * h * h) * k2};
        for (int i = 0; i < 4; ++i) {
            Report rep;
            const Region R = run(kOps[i], A, B, "B13 a loop below the floor", rng, &rep);
            worst = std::max(worst, std::fabs(R.area() - want[i]) / (8.0 * rep.eps * (perimeter(A) + perimeter(B))));
        }
        if (state().failures != failsBefore)
            ++bad;
    }
    // makeRegion of a square of side 2^k for every k at which it is in the domain (half diagonal
    // 2^(k - 1/2) >= 2^-250): the automatic eps falls below 2^-250 from k = -219 (it crashed).
    for (int k = -249; k <= -200; ++k) {
        const Path sq = genRect(0, 0, std::ldexp(1.0, k), std::ldexp(1.0, k));
        ++cases;
        Report rep;
        const Region R = makeRegion(Paths{sq}, FillRule::NonZero, Options(), &rep);
        const P4Counts before = g4;
        checkStructure(R, rep.eps, g4);
        const bool ok = clean(rep) && R.size() == 1 && R.area() == std::ldexp(1.0, 2 * k) && g4.faults() == before.faults();
        CHECK_MSG(ok, "B13 makeRegion of a square of side 2^" + std::to_string(k));
        if (!ok)
            ++bad;
    }
    // A caller's eps outside the domain [2^-250, 2^250] is refused by makeRegion and the
    // booleans on paths as by those on regions (InvalidInput, the empty region).
    {
        const Paths sq{genRect(0, 0, 1, 1)};
        for (double eps : {0x1p-251, 0x1p-300, 0x1p+251}) {
            Options o;
            o.eps = eps;
            Report r1, r2, r3;
            const Region M = makeRegion(sq, FillRule::NonZero, o, &r1);
            const Region M1 = makeRegion(sq[0], FillRule::NonZero, o, &r2);
            const Region L = boolean(BoolOp::Union, sq, sq, FillRule::NonZero, o, &r3);
            const bool ok = M.empty() && M1.empty() && L.empty() && r1.status == Status::InvalidInput &&
                            r2.status == Status::InvalidInput && r3.status == Status::InvalidInput;
            CHECK_MSG(ok, "B13 a caller's eps outside the domain is not refused");
            ++cases;
            if (!ok)
                ++bad;
        }
    }
    membershipPoints = saved;
    std::printf("B13: %ld cases at every scale (%ld left out, outside the domain)\n", cases, skipped);
    GUARANTEE("B13 every scale: cases not Ok at attempt 0, failing P4 or G3, or crashing", static_cast<double>(bad), 0.0);
    GUARANTEE("B13 |area - closed form| / (8 eps perimeter)", worst, 1.0);
}

// A section of the run: its name, its part in the default suite and its code.
constexpr int kParts = 4;
struct Section {
    const char*                name;
    int                        part;
    std::function<void(Rng&)>  run;
};

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 7, 200);
    membershipPoints = static_cast<int>(args.count);
    if (argc > 3 && std::string(argv[3]) == "all") {
        g_allScales = true;
        g_scales.clear();
        for (int e = -10; e <= 10; ++e)
            g_scales.push_back(e);
    }
    Rng rng(args.seed);
    const long long kernel0 = detail::xKernelErrors();
    if (argc > 3 && std::string(argv[3]) == "b16") {
        // The seed sweep of B16 (t_boolean_long_b16_1 to _4): seed, then the number of families.
        membershipPoints = 12;
        tangentRandomFamilies(rng, static_cast<int>(args.count), "B16 seed " + std::to_string(args.seed) + " family ");
        std::printf("B16: %ld cases of curves tangent at one point (seed %llu)\n", g_b16Cases, static_cast<unsigned long long>(args.seed));
        GUARANTEE("B16 tangent at one point: cases not Ok at attempt 0, or failing P4 or G3", static_cast<double>(g_b16Bad), 0.0);
        GUARANTEE("B16 |area - closed form| / (8 eps length)", g_b16Area, 1.0);
        GUARANTEE("P4 structure faults (closed, I1, bulge, chord, orientation, tree, order, G12)", static_cast<double>(g4.faults()), 0.0);
        GUARANTEE("G3 points beyond 4 eps classified wrong", static_cast<double>(g3s.wrong), 0.0);
        GUARANTEE("G3 result boundary distance from the input [eps]", g3s.worstBoundary, 4.0);
        GUARANTEE("G1 kernel errors over the run", static_cast<double>(detail::xKernelErrors() - kernel0), 0.0);
        return finish();
    }
    if (argc > 3 && std::string(argv[3]) == "b21") {
        // The seed sweep of B21 (t_boolean_long_b21_1 to _2): seed, then the number of families.
        membershipPoints = 12;
        outsideClass(rng, static_cast<int>(args.count), 10, "B21 seed " + std::to_string(args.seed) + " family ");
        GUARANTEE("P4 structure faults (closed, I1, bulge, chord, orientation, tree, order, G12)", static_cast<double>(g4.faults()), 0.0);
        GUARANTEE("G3 points beyond 4 eps classified wrong", static_cast<double>(g3s.wrong), 0.0);
        GUARANTEE("G3 result boundary distance from the input [eps]", g3s.worstBoundary, 4.0);
        GUARANTEE("G1 kernel errors over the run", static_cast<double>(detail::xKernelErrors() - kernel0), 0.0);
        return finish();
    }
    if (argc > 3 && std::string(argv[3]) == "b22") {
        // The seed sweep of B22 (t_boolean_long_b22_1 to _2): seed, then the number of families.
        membershipPoints = 12;
        subCases(rng, static_cast<int>(args.count), "B22 seed " + std::to_string(args.seed) + " family ");
        GUARANTEE("P4 structure faults (closed, I1, bulge, chord, orientation, tree, order, G12)", static_cast<double>(g4.faults()), 0.0);
        GUARANTEE("G3 points beyond 4 eps classified wrong", static_cast<double>(g3s.wrong), 0.0);
        GUARANTEE("G3 result boundary distance from the input [eps]", g3s.worstBoundary, 4.0);
        GUARANTEE("G1 kernel errors over the run", static_cast<double>(detail::xKernelErrors() - kernel0), 0.0);
        return finish();
    }
    if (argc > 3 && std::string(argv[3]) == "b23") {
        // B23 alone (the order of the steps, run against a library without the hook's effect).
        repairRefused(rng);
        GUARANTEE("P4 structure faults (closed, I1, bulge, chord, orientation, tree, order, G12)", static_cast<double>(g4.faults()), 0.0);
        GUARANTEE("G3 points beyond 4 eps classified wrong", static_cast<double>(g3s.wrong), 0.0);
        return finish();
    }
    if (argc > 3 && std::string(argv[3]) == "b20") {
        // B20 alone.
        partedWedges(rng);
        GUARANTEE("P4 structure faults (closed, I1, bulge, chord, orientation, tree, order, G12)", static_cast<double>(g4.faults()), 0.0);
        GUARANTEE("G3 points beyond 4 eps classified wrong", static_cast<double>(g3s.wrong), 0.0);
        return finish();
    }
    // The sections in their order. The whole run (no "part") takes them all on one generator, as
    // before. "part k/N" (the default suite: t_boolean_1 to _N) takes the
    // sections of part k in the same order: part 1 on the generator of the seed (so its sections
    // see the points of the whole run up to the first section of another part), the others on
    // a generator of their own. Every section runs in exactly one part.
    const int n21 = g_allScales ? 60 : 12;
    const std::uint64_t seed = args.seed;
    const Section sections[] = {
        {"closed forms", 1, [](Rng& r) { closedForms(r); }},
        {"catalogue", 1, [](Rng& r) { catalogue(r); }},
        {"fast path", 1, [](Rng& r) { fastPath(r); }},
        {"loose paths", 1, [](Rng& r) { loosePaths(r); }},
        {"list and area", 1, [](Rng& r) { listAndArea(r); }},
        {"fallbacks B10", 1, [](Rng&) { fallbacks(); }},
        {"subtract chain B8", 1, [](Rng& r) { subtractChain(r); }},
        {"near copies B9", 1, [](Rng& r) { nearCopies(r); }},
        {"copied subtrees B10", 1, [](Rng& r) { copiedSubtrees(r); }},
        {"empty operands B11", 1, [](Rng& r) { emptyOperands(r); }},
        {"three tangent B12", 3, [](Rng& r) { threeTangent(r); }},
        {"inside tangent B14", 1, [](Rng& r) { insideTangent(r); }},
        {"tangent families B16", 1, [](Rng& r) { tangentFamilies(r); }},
        {"near-equal families B17 to B19", 3, [](Rng& r) { nearEqualFamilies(r); }},
        {"square cases", 3, [](Rng& r) { squareCases(r); }},
        {"parted wedges B20", 4, [](Rng& r) { partedWedges(r); }},
        // B21 on a generator of its own, so that the checks after it see the same points as before.
        {"outside the class B21", 4, [n21, seed](Rng&) {
             Rng r21(seed * 7919ULL + 21ULL);
             outsideClass(r21, n21, 7, "B21 family ");
         }},
        // B22 likewise on a generator of its own.
        {"sub-cases B22", 3, [n21, seed](Rng&) {
             Rng r22(seed * 7919ULL + 22ULL);
             subCases(r22, n21, "B22 family ");
         }},
        // B23 likewise.
        {"repair refused B23", 3, [seed](Rng&) {
             Rng r23(seed * 7919ULL + 23ULL);
             repairRefused(r23);
         }},
        {"catalogue operands B15", 2, [](Rng& r) { catalogueOperands(r); }},
        {"every scale B13", 1, [](Rng& r) { everyScale(r); }},
    };
    int part = 0, parts = 0;
    if (argc > 3 && std::string(argv[3]) == "part") {
        if (argc <= 4 || std::sscanf(argv[4], "%d/%d", &part, &parts) != 2 || parts != kParts || part < 1 || part > parts) {
            std::printf("usage: %s seed count part k/%d (1 <= k <= %d)\n", argv[0], kParts, kParts);
            return 2;
        }
        std::printf("part %d of %d\n", part, parts);
        if (part != 1)
            rng = Rng(seed * 7919ULL + 100ULL + static_cast<std::uint64_t>(part));
    }
    for (const Section& sec : sections) {
        if (part > 0 && sec.part != part)
            continue;
        const auto t0 = std::chrono::steady_clock::now();
        sec.run(rng);
        std::printf("time %s: %.1f s\n", sec.name, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    }
    std::printf("P4: %ld regions, %ld segment pairs decided exactly, %ld slivers kept\n", g4.regions, g4.pairs, g4.slivers);
    GUARANTEE("P4 structure faults (closed, I1, bulge, chord, orientation, tree, order, G12)", static_cast<double>(g4.faults()), 0.0);
    std::printf("G3: %ld points, %ld beyond 4 eps, %ld near the input classified against the operation; %ld boundary points\n",
                g3s.points, g3s.beyond, g3s.near, g3s.boundaryPoints);
    GUARANTEE("G3 points beyond 4 eps classified wrong", static_cast<double>(g3s.wrong), 0.0);
    GUARANTEE("G3 worst input distance of a point classified wrong [eps]", g3s.worstWrong, 4.0);
    GUARANTEE("G3 result boundary distance from the input [eps]", g3s.worstBoundary, 4.0);
    std::printf("policy: %ld operations\n", policyCases);
    GUARANTEE("G1 kernel errors over the run", static_cast<double>(detail::xKernelErrors() - kernel0), 0.0);
    return finish();
}
