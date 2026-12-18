// CamClip v1. SPDX-License-Identifier: MIT
//
// Differential test against Clipper2 2.0.1:
// makeRegion against Clipper2's union of the same closed paths under each of the four fill rules,
// by bracketing, with lines and arcs. Clipper2 sees the input flattened at chord tolerance e:
//
//   family A  self-crossing and multiply wound loops (random crossing loops and star loops with
//             arcs): flattened with every arc's chords inside its circle and, separately, every
//             arc's chords outside it. Both flattenings lie within e of the input, so at a point
//             farther than e from the input their winding numbers are the input's.
//   family B  loops with holes (a counter-clockwise star loop with arcs and clockwise star holes
//             with arcs, every loop at least 4 (e + g) from the others): the inner polygon A- (an
//             arc that turns counter-clockwise bulges away from the region on its left: chords
//             inside its circle; one that turns clockwise: chords outside) and the outer polygon
//             A+ (the reverse). The region of every fill rule is monotone in this input (windings
//             0 and 1 only), so C2(A-) and C2(A+) bracket it.
//
//   DR1 membership. A: at random points farther than e + 2 g + 4 eps from every input segment,
//       makeRegion's result, Clipper2 on either flattening and the fill rule applied to the
//       input's winding number (ray casting, tests/support) all agree. B: at random points and at
//       the points 4 (e + g) beside the middle of every result edge, farther than 4 eps + 2 g
//       from the input: inside the inner bound implies inside makeRegion's result, which implies
//       inside the outer bound.
//   DR2 area. A: |area - area(C2)| <= L (e + 3/2 eps + 2 g) for both flattenings, L the length
//       of the input (each boundary of either result is within that much of the input). B:
//       area(C2(A-)) - slack <= area <= area(C2(A+)) + slack, slack = L (3/2 eps + 2 g).
//   DR3 status Ok and attempt 0 on every case.
//   DR4 the tree against Clipper2's PolyTreeD (family B, C2(A-)): the ring count and the hole
//       count are equal, every contour is matched to a node of the same depth by area (within
//       its perimeter times (e + 3/2 eps + 2 g)) and box (within e + 2 g + 2 eps), and the
//       parent of every contour is matched to the parent of its node.
//
// Arguments: seed, cases per fill rule and family.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "camclip/boolean.h"
#include "camclip/measure.h"
#include "camclip/polyline.h"
#include "check.h"
#include "clipper_oracle.h"
#include "gen.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;

namespace {

// Every arc of every loop flattened on the side chosen: inner = true gives A- of family B (an arc
// turning counter-clockwise: chords inside its circle), false A+; side < 0 flattens every arc
// inside its circle, side > 0 every arc outside (family A).
Ring flattenLoop(const Path& p, double e, bool inner, int side)
{
    Ring r;
    const std::size_t n = p.v.size();
    for (std::size_t i = 0; i < n; ++i) {
        const camclip::Vertex& v = p.v[i];
        if (v.bulge == 0.0) {
            r.push_back(v.p);
            continue;
        }
        Path seg;
        seg.closed = false;
        seg.v.push_back(v);
        camclip::Vertex w = p.v[(i + 1) % n];
        w.bulge = 0.0;
        seg.v.push_back(w);
        ChordSide cs;
        if (side != 0)
            cs = side < 0 ? ChordSide::Inside : ChordSide::Outside;
        else
            cs = ((v.bulge > 0.0) == inner) ? ChordSide::Inside : ChordSide::Outside;
        const std::vector<Point> pts = flatten(seg, e, cs);
        for (std::size_t k = 0; k + 1 < pts.size(); ++k)    // the last is the next vertex
            r.push_back(pts[k]);
    }
    return r;
}

Rings flattenAll(const Paths& ps, double e, bool inner, int side)
{
    Rings out;
    for (const Path& p : ps)
        out.push_back(flattenLoop(p, e, inner, side));
    return out;
}

double lengthOf(const Paths& ps)
{
    long double L = 0.0;
    for (const Path& p : ps)
        L += refLength(p);
    return static_cast<double>(L);
}

bool ruleInside(FillRule r, int w)
{
    switch (r) {
    case FillRule::NonZero: return w != 0;
    case FillRule::EvenOdd: return (w & 1) != 0;
    case FillRule::Positive: return w > 0;
    case FillRule::Negative: return w < 0;
    }
    return false;
}

// Inside a Clipper2 union result: its rings with nonzero winding inside (its own orientation).
bool insideC2(const Rings& rs, Point q)
{
    int w = 0;
    for (const Ring& r : rs) {
        const std::size_t n = r.size();
        for (std::size_t i = 0; i < n; ++i) {
            const Point a = r[i], b = r[(i + 1) % n];
            if ((a.y <= q.y) != (b.y <= q.y)) {
                const long double t = (static_cast<long double>(q.y) - a.y) / (static_cast<long double>(b.y) - a.y);
                const long double x = a.x + t * (static_cast<long double>(b.x) - a.x);
                if (x > q.x)
                    w += b.y > a.y ? 1 : -1;
            }
        }
    }
    return w != 0;
}

// The least distance between two different loops of the input, from below: sampled at the
// vertices and 64 points per segment, less half the sample spacing.
double leastSeparation(const Paths& ps)
{
    double best = INFINITY;
    for (std::size_t i = 0; i < ps.size(); ++i) {
        const Path& P = ps[i];
        for (std::size_t s = 0; s < P.v.size(); ++s) {
            Path one;
            one.closed = false;
            one.v.push_back(P.v[s]);
            camclip::Vertex w = P.v[(s + 1) % P.v.size()];
            w.bulge = 0.0;
            one.v.push_back(w);
            const double h = static_cast<double>(refLength(one)) / 64.0;
            for (int k = 0; k <= 64; ++k) {
                const Point q = refPointOn(P, s, k / 64.0);
                for (std::size_t j = 0; j < ps.size(); ++j)
                    if (j != i)
                        best = std::min(best, static_cast<double>(refDistance(ps[j], q)) - h / 2);
            }
        }
    }
    return best;
}

struct BoxL {
    double x0 = INFINITY, y0 = INFINITY, x1 = -INFINITY, y1 = -INFINITY;
};

BoxL boxOfRing(const Ring& r)
{
    BoxL b;
    for (const Point& p : r) {
        b.x0 = std::min(b.x0, p.x);
        b.y0 = std::min(b.y0, p.y);
        b.x1 = std::max(b.x1, p.x);
        b.y1 = std::max(b.y1, p.y);
    }
    return b;
}

const FillRule kRules[4] = {FillRule::NonZero, FillRule::EvenOdd, FillRule::Positive, FillRule::Negative};
const C2Fill kFills[4] = {C2Fill::NonZero, C2Fill::EvenOdd, C2Fill::Positive, C2Fill::Negative};
const char* kNames[4] = {"NonZero", "EvenOdd", "Positive", "Negative"};

struct Totals {
    long cases = 0, points = 0, edgePoints = 0, treeCases = 0, treeSkipped = 0, contours = 0, arcs = 0;
    double worstAreaA = 0.0, worstAreaB = 0.0;
} g;

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 6, 40);
    const int precision = 8;                 // the most Clipper2 2.0.1 accepts
    const double gr = c2Grid(precision);
    const double e = 1e-4;                   // the chord tolerance of the flattenings
    Rng rng(args.seed);
    for (int f = 0; f < 4; ++f) {
        // Family A.
        for (long k = 0; k < args.count; ++k) {
            Paths in;
            const int kind = static_cast<int>(k % 3);
            if (kind == 0 || kind == 2)
                in.push_back(randomCrossingLoop(rng, 8 + static_cast<int>(rng.range(0, 40)), Box{0, 0, 10, 10}, 0.3));
            if (kind == 1 || kind == 2) {
                in.push_back(randomStarLoop(rng, 6 + static_cast<int>(rng.range(0, 30)), Point{5, 5}, 1.0, 5.0, 0.4));
                if (rng.uniform() < 0.5)
                    in.back() = reversedCopy(in.back());
            }
            for (const Path& p : in)
                for (const auto& v : p.v)
                    if (v.bulge != 0.0)
                        ++g.arcs;
            Report rep;
            const Region R = makeRegion(in, kRules[f], Options(), &rep);
            ++g.cases;
            CHECK_MSG(rep.status == Status::Ok && rep.attempt == 0, std::string(kNames[f]) + ": status or attempt");
            GUARANTEE("DR3 cases not Ok at attempt 0", rep.status == Status::Ok && rep.attempt == 0 ? 0.0 : 1.0, 0.0);
            const double eps = rep.eps;
            const Rings c2in = c2Union(flattenAll(in, e, true, -1), kFills[f], precision);
            const Rings c2out = c2Union(flattenAll(in, e, true, +1), kFills[f], precision);
            const Paths ours = R.paths();

            // DR2.
            const double L = lengthOf(in), bound = L * (e + 1.5 * eps + 2.0 * gr);
            for (const Rings* c2 : {&c2in, &c2out}) {
                const double dA = std::fabs(R.area() - c2Area(*c2));
                g.worstAreaA = std::max(g.worstAreaA, dA / bound);
                GUARANTEE("DR2 A |area - Clipper2 area| / (L (e + 3/2 eps + 2 g))", dA / bound, 1.0);
            }

            // DR1.
            for (int s = 0; s < 200; ++s) {
                const Point q{rng.uniform(-0.5, 10.5), rng.uniform(-0.5, 10.5)};
                if (!(refDistance(in, q) > e + 4.0 * eps + 2.0 * gr))
                    continue;
                ++g.points;
                const bool a = !ours.empty() && refWinding(ours, q) != 0;
                const bool want = ruleInside(kRules[f], refWinding(in, q));
                const bool bi = insideC2(c2in, q), bo = insideC2(c2out, q);
                const bool bad = a != want || bi != want || bo != want;
                if (bad) {
                    char buf[220];
                    std::snprintf(buf, sizeof buf, "A %s case %ld: at (%.17g, %.17g) makeRegion %d, rule %d, Clipper2 %d %d", kNames[f], k,
                                  q.x, q.y, a ? 1 : 0, want ? 1 : 0, bi ? 1 : 0, bo ? 1 : 0);
                    CHECK_MSG(false, buf);
                }
                GUARANTEE("DR1 A points where makeRegion, the rule and Clipper2 disagree", bad ? 1.0 : 0.0, 0.0);
            }
        }

        // Family B.
        for (long k = 0; k < args.count; ++k) {
            Paths in = randomLoopWithHoles(rng, 6 + rng.range(0, 24), Point{5, 5}, 2.0, 5.0, 0.4, 5);
            for (const Path& p : in)
                for (const auto& v : p.v)
                    if (v.bulge != 0.0)
                        ++g.arcs;
            Report rep;
            const Region R = makeRegion(in, kRules[f], Options(), &rep);
            ++g.cases;
            CHECK_MSG(rep.status == Status::Ok && rep.attempt == 0, std::string(kNames[f]) + ": status or attempt (B)");
            GUARANTEE("DR3 cases not Ok at attempt 0", rep.status == Status::Ok && rep.attempt == 0 ? 0.0 : 1.0, 0.0);
            const double eps = rep.eps;
            if (!(leastSeparation(in) > 4.0 * (e + gr))) {
                ++g.treeSkipped;                    // loops near one another: not a bracket case
                continue;
            }
            const Rings innerIn = flattenAll(in, e, true, 0), outerIn = flattenAll(in, e, false, 0);
            const Rings c2in = c2Union(innerIn, kFills[f], precision);
            const Rings c2out = c2Union(outerIn, kFills[f], precision);
            const Paths ours = R.paths();
            const double L = lengthOf(in);

            // DR2.
            {
                const double slack = L * (1.5 * eps + 2.0 * gr), A = R.area();
                const double lo = c2Area(c2in) - slack, hi = c2Area(c2out) + slack;
                const double excess = std::max(lo - A, A - hi) / slack;
                g.worstAreaB = std::max(g.worstAreaB, excess);
                CHECK_MSG(A >= lo && A <= hi, std::string(kNames[f]) + " B case " + std::to_string(k) + ": area outside the bracket");
                GUARANTEE("DR2 B area outside [area(C2(A-)) - slack, area(C2(A+)) + slack] (by slack)", std::max(0.0, excess), 0.0);
            }

            // DR1.
            auto member = [&](Point q, bool edge) {
                if (!(refDistance(in, q) > 4.0 * eps + 2.0 * gr))
                    return;
                ++(edge ? g.edgePoints : g.points);
                const bool a = !ours.empty() && refWinding(ours, q) != 0;
                const bool bi = insideC2(c2in, q), bo = insideC2(c2out, q);
                const bool bad = (bi && !a) || (a && !bo);
                if (bad) {
                    char buf[220];
                    std::snprintf(buf, sizeof buf, "B %s case %ld: at (%.17g, %.17g) inner %d, makeRegion %d, outer %d", kNames[f], k, q.x,
                                  q.y, bi ? 1 : 0, a ? 1 : 0, bo ? 1 : 0);
                    CHECK_MSG(false, buf);
                }
                GUARANTEE("DR1 B points outside the bracket inner => makeRegion => outer", bad ? 1.0 : 0.0, 0.0);
            };
            for (int s = 0; s < 200; ++s)
                member(Point{rng.uniform(-0.5, 10.5), rng.uniform(-0.5, 10.5)}, false);
            for (const Contour& C : R.contours())
                for (std::size_t i = 0; i < C.path.v.size(); ++i) {
                    const Point m = refPointOn(C.path, i, 0.5);
                    const Point a = refPointOn(C.path, i, 0.49), b = refPointOn(C.path, i, 0.51);
                    const double tx = b.x - a.x, ty = b.y - a.y, tl = std::hypot(tx, ty);
                    if (!(tl > 0))
                        continue;
                    const double d = 4.0 * (e + gr);
                    member(Point{m.x - ty / tl * d, m.y + tx / tl * d}, true);
                    member(Point{m.x + ty / tl * d, m.y - tx / tl * d}, true);
                }

            // DR4: the tree against PolyTreeD.
            {
                ++g.treeCases;
                const std::vector<C2Node> tree = c2Tree(C2Op::Union, innerIn, Rings(), kFills[f], precision);
                long holesOurs = 0, holesC2 = 0;
                for (const Contour& C : R.contours())
                    holesOurs += C.depth % 2;
                for (const C2Node& n : tree)
                    holesC2 += n.depth % 2;
                const bool counts = tree.size() == R.size() && holesOurs == holesC2;
                CHECK_MSG(counts, std::string(kNames[f]) + " B case " + std::to_string(k) + ": ring or hole count differs from PolyTreeD");
                GUARANTEE("DR4 cases whose ring or hole count differs from PolyTreeD", counts ? 0.0 : 1.0, 0.0);
                std::vector<int> match(R.size(), -1);
                long bad = 0;
                for (std::size_t i = 0; counts && i < R.size(); ++i) {
                    const Contour& C = R[i];
                    const double tolA = static_cast<double>(refLength(C.path)) * (e + 1.5 * eps + 2.0 * gr);
                    const double tolB = e + 2.0 * gr + 2.0 * eps;
                    int found = -1, nfound = 0;
                    for (std::size_t j = 0; j < tree.size(); ++j) {
                        const C2Node& n = tree[j];
                        if (n.depth != C.depth)
                            continue;
                        const BoxL b = boxOfRing(n.ring);
                        if (std::fabs(std::fabs(c2Area(n.ring)) - std::fabs(C.area)) > tolA)
                            continue;
                        if (std::fabs(b.x0 - C.bounds.xmin) > tolB || std::fabs(b.x1 - C.bounds.xmax) > tolB ||
                            std::fabs(b.y0 - C.bounds.ymin) > tolB || std::fabs(b.y1 - C.bounds.ymax) > tolB)
                            continue;
                        found = static_cast<int>(j);
                        ++nfound;
                    }
                    if (nfound != 1)
                        ++bad;
                    match[i] = found;
                    ++g.contours;
                }
                for (std::size_t i = 0; counts && i < R.size(); ++i) {
                    if (match[i] < 0)
                        continue;
                    const int p = R[i].parent;
                    const int want = p < 0 ? -1 : match[static_cast<std::size_t>(p)];
                    if (tree[static_cast<std::size_t>(match[i])].parent != want)
                        ++bad;
                }
                CHECK_MSG(bad == 0, std::string(kNames[f]) + " B case " + std::to_string(k) + ": the tree differs from PolyTreeD");
                GUARANTEE("DR4 contours not matched to one PolyTreeD node of the same depth and parent", static_cast<double>(bad), 0.0);
            }
        }
    }
    std::printf("Clipper2 %s; %ld cases (%ld input arcs), %ld random points and %ld points beside result edges compared; worst area "
                "difference A %.3g of its bound, B excess %.3g of its slack; tree: %ld cases, %ld contours matched, %ld cases with "
                "loops nearer than 4 (e + g) left out of B\n",
                c2Version(), g.cases, g.arcs, g.points, g.edgePoints, g.worstAreaA, g.worstAreaB, g.treeCases, g.contours,
                g.treeSkipped);
    CHECK(g.treeCases > 0 && g.arcs > 0);
    return finish();
}
