// CamClip v1. SPDX-License-Identifier: MIT
//
// The fuzz driver (policy). Every public
// operation on random and adversarial-but-realistic input, each result compared with an
// independent reference: the oracles of tests/support (ray-cast winding numbers, brute-force
// distances, areas and lengths in long double from the definitions), the oracles
// built on them (boolean_oracle.h, offset_oracle.h, openoffset_oracle.h, sweep_oracle.h,
// polyline_oracle.h), and Clipper2 2.0.1 on geometry flattened by the test itself (areas of the
// booleans and of makeRegion). Case k draws from its own generator (Rng::fork(k)) and runs
// operation k mod 22, so a part of the run repeats exactly and every operation gets the same
// share. Every function of the public headers is called.
//
// Input (realistic, at sizes s = 1 mm to 1 m, placed up to 2 s from the origin): star loops with
// arcs, loops with holes, pockets (a rounded rectangle with up to three islands: circles, slots,
// rounded rectangles), circles, slots, D shapes, rectangles, closed lathe sections; open paths
// that cross themselves, lathe profiles, zig-zags, arcs. Adversarial: a repeated vertex (a
// segment of no length), a line split at its middle (a collinear vertex), a rotated start, a
// reversed loop; second operands that are the first again (bit for bit, reversed, started
// elsewhere), shifted by a little, touching the first at its extreme, scaled inside it, an
// independent loop, a circle kissing its box.
//
//   Z1  makeRegion, four fill rules: membership (G3) of random points and points 8 eps beside
//       every input and output segment against the fill rule on the ray-cast windings (beyond
//       4 eps of the input never wrong); the result boundary within 4 eps of the input; P4; the
//       area against Clipper2's union of the flattened input within the tube bound (below).
//   Z2  boolean of two regions (the four operations): G3 against the operation on the windings;
//       P4; the area against Clipper2's boolean of the flattened operands; the named function of
//       the operation (unite, intersect, subtract, exclusiveOr) equal to it bit for bit.
//   Z3  boolean of two path sets under a fill rule: G3 against the rule and the operation.
//   Z4  unite of 2 to 5 regions: G3 against "inside any".
//   Z5  intersectionArea == intersect(a, b).area() bit for bit; overlaps(minArea) agrees; a
//       minArea that is not finite is refused (InvalidInput, false).
//   Z6  offset, round joins, grow or shrink, with or without safeSide: P9 (every result boundary
//       sample at a distance from the source in [|d|, |d| + 6 eps], or |d| +/- 3 eps) and G6 as
//       sets (offset_oracle.h); P4.
//   Z7  offset, miter and square joins: never closer than |d| (and 3 eps without safeSide),
//       never farther than the corner allows (max(miterLimit, sqrt(2)) |d| for Miter, since a
//       miter past the limit is squared; sqrt(2) |d| for Square) + 6 eps; P4.
//   Z8  offsetRings: each ring bit for bit offset(region, -(first + k step)); at most maxCount.
//   Z9  isThickerThan and erodedArea: !offset(-t / 2).empty() and its area, bit for bit.
//   Z10 sourceCoverage: intervals inside [0, length], ascending, disjoint; an outside offset of
//       a region of one loop covers some of it.
//   Z11 offsetOpen: P9 against the paths (points as points), membership with margin eps; P4.
//   Z12 offsetSide: S1 to S6 of openoffset_oracle.h (never closer than |d|, within 6 eps of the
//       elementary offset, order, P4 of the pieces).
//   Z13 clipOpen, clipInside, clipOutside, sides, within, avoids, crosses, and the Locator forms:
//       pieces cover [0, length] in order; the middle of an Inside piece inside, of an Outside
//       piece outside (when farther than 4 eps from the boundary), of a Boundary piece within
//       4 eps of it; the predicates and the Locator agree with the pieces (Locator::clipOpen
//       equal to clipOpen piece for piece, bit for bit).
//   Z14 levelIntervalsX and Y: ascending, disjoint; the middle of every interval inside and of
//       every gap between two outside (when farther than 4 eps from the boundary); every end
//       within 4 eps of the boundary; points sampled along the whole level line (before the
//       first interval and after the last too, and on a line that gives none) inside exactly
//       when in an interval.
//   Z15 boundsInWindow against bounds(intersect(region, window)) within 4 eps a side.
//   Z16 sweep: P21 membership and G3 on the boundary against sweep_oracle.h; P4.
//   Z17 locate (region and contour), windingNumber, nearest, distance (point, region, path to
//       path), and the Locator: against the ray cast and the brute-force distance (G10);
//       distance(path, path) between the sampled gap and the sampled gap less half the sample
//       spacing (1-Lipschitz), on a path near the loop and on one moved clear of it.
//   Z18 nest of disjoint nested loops given shuffled, against the containment of the oracle.
//   Z19 measures: area (G11), length, bounds, orientation, pointAt, splitAt, rotateStart.
//   Z20 polyline: flatten (chord error), fitArcs, simplify of paths (with a side), tidy, and
//       simplify of regions (Shrink inside, Grow containing, the band tol + 4 eps).
//   Z21 transforms and invalid input: translated and transformed regions (area, I1 by P4),
//       dropSmall, splitArcs, normalized; input with NaN, an infinity or a coordinate beyond
//       2^250, or an eps outside the domain, to a random operation: InvalidInput or the empty
//       answer, never a crash.
//   Z22 the rest of the public API: Locator(Paths) (nearest, distance, pathsWithin) against
//       brute force, with nearest and distance of one path (errors in the eps of the work: of the
//       paths' box, or with the query where every path is one point);
//       Locator(Region)::distance; locate of one contour; Region::children, outerContours, component and subtree against the tree
//       and the ray cast (with P4); flatten of a region equal to flatten of each loop;
//       isCircle and isConvex on shapes of known answer (perturbed, restarted, reversed);
//       longestSegment and orientedCounterClockwise against the reference lengths and areas;
//       Path::arcTo against the centre form; inDomain on input inside and outside the domain;
//       tolerance and minTolerance against the formula of options.h.
//
// The tube bound of the Clipper2 areas: the flattened input lies within the chord tolerance c of
// the true one (vertices on the arcs), so a point farther than w = c + 2 g + 4 eps from every
// input boundary (g the Clipper2 grid) has the same membership in both results; their symmetric
// difference lies in the w-neighbourhood of the input boundaries, of area at most
// 2 w L + pi w^2 N (L their total length, N their number of loops).
//
// Policy: every operation that reports a status is Ok at attempt 0, with no fan tie, no
// doubtful face and no rejected edge; a case that is not is written to tests/data/cases as a .ccl
// file (runner "fuzz", tests/ccl/op_fuzz.cpp) and counted; the count must stay under 1 in
// 100,000 operations; no Fallback; no InvalidInput on input inside the domain.
//
// Arguments: seed, cases, and optionally "long k/n": cases k * count / n .. (k + 1) * count / n;
// "range a b": cases a .. b - 1; "group n": only the cases of Zn (k mod 22 == n - 1). Case k is
// the same case in every run of a seed, so every failure prints its case (and the command that
// runs it alone), and the run ends with the list of the cases that failed.
// The default suite runs a short run; d_fuzz_long and d_fuzz_long_1 to _7 (label long,
// configuration Long) run the million cases of row 12 in eight parts.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

#include "../unit/boolean_oracle.h"
#include "../unit/offset_oracle.h"
#include "../unit/openoffset_oracle.h"
#include "../unit/polyline_oracle.h"
#include "../unit/sweep_oracle.h"
#include "camclip/camclip.h"
#include "ccl.h"
#include "check.h"
#include "clipper_oracle.h"
#include "gen.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;

namespace {

const double kPi = 3.14159265358979323846;
const int kOps = 22;
const char* const kOpNames[kOps] = {"Z1 makeRegion",  "Z2 boolean",       "Z3 boolean paths", "Z4 unite list",
                                    "Z5 intersectionArea", "Z6 offset round", "Z7 offset miter/square",
                                    "Z8 offsetRings", "Z9 isThickerThan", "Z10 sourceCoverage", "Z11 offsetOpen",
                                    "Z12 offsetSide", "Z13 clip",         "Z14 levelIntervals", "Z15 boundsInWindow",
                                    "Z16 sweep",      "Z17 queries",      "Z18 nest",         "Z19 measures",
                                    "Z20 polyline",   "Z21 transforms and invalid input",
                                    "Z22 the rest of the API"};

std::uint64_t g_seed = 0;

struct Policy {
    long operations = 0;   // operations that report a status
    long retries = 0;      // not Ok at attempt 0, or with a tie, a doubtful face or a rejected edge
    long fallbacks = 0;
    long invalid = 0;      // InvalidInput on input inside the domain
};
Policy g_policy;
long g_opCases[kOps] = {};
double g_opSeconds[kOps] = {};

Point P(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

// ---- Capture of a case under the policy.

void capture(const CclCase& c, long k, const char* call, const Report& rep)
{
    CclCase w = c;
    w.op = "fuzz";
    w.set("call", call);
    w.comments.push_back("d_fuzz seed " + std::to_string(g_seed) + " case " + std::to_string(k) + ": status " +
                         cclStatusName(rep.status) + " attempt " + std::to_string(rep.attempt) + " fan ties " +
                         std::to_string(rep.fanTies) + " doubtful " + std::to_string(rep.doubtfulFaces) +
                         " rejected " + std::to_string(rep.rejectedEdges));
    const std::string name = cclCaseDir() + "/d_fuzz_" + std::to_string(g_seed) + "_" + std::to_string(k) + "_" + call +
                             ".ccl";
    std::string err;
    writeCclFile(name, w, &err);
    std::printf("case %ld %s: status %s attempt %d ties %d doubtful %d rejected %d, written to %s\n", k, call,
                cclStatusName(rep.status), rep.attempt, rep.fanTies, rep.doubtfulFaces, rep.rejectedEdges, name.c_str());
}

// The policy on one report of an operation on input inside the domain. Returns true when
// the result is to be checked (not a Fallback and not refused).
bool policy(const Report& rep, long k, const char* call, const CclCase& c)
{
    ++g_policy.operations;
    if (rep.status == Status::InvalidInput) {
        ++g_policy.invalid;
        CHECK_MSG(false, std::string("InvalidInput on input inside the domain: ") + call + " case " + std::to_string(k));
        capture(c, k, call, rep);
        return false;
    }
    if (rep.status == Status::Fallback) {
        ++g_policy.fallbacks;
        capture(c, k, call, rep);
        return false;
    }
    if (rep.status != Status::Ok || rep.attempt != 0 || rep.fanTies != 0 || rep.doubtfulFaces != 0 ||
        rep.rejectedEdges != 0) {
        ++g_policy.retries;
        capture(c, k, call, rep);
    }
    return true;
}

// ---- Input.

struct Scene {
    double s = 1.0;   // size
    Point c;          // centre
};

Scene scene(Rng& r)
{
    Scene sc;
    sc.s = std::pow(10.0, r.uniform(0.0, 3.0));
    sc.c = P(r.uniform(-2.0, 2.0) * sc.s, r.uniform(-2.0, 2.0) * sc.s);
    return sc;
}

Path mapped(const Path& p, Point c, double f)   // c + f (q - c0) with c0 = 0: a similarity
{
    Path q = p;
    for (Vertex& v : q.v)
        v.p = P(c.x + f * v.p.x, c.y + f * v.p.y);
    return q;
}

Path aboutCentre(const Path& p, Point c, double f)   // c + f (q - c)
{
    Path q = p;
    for (Vertex& v : q.v)
        v.p = P(c.x + f * (v.p.x - c.x), c.y + f * (v.p.y - c.y));
    return q;
}

// Adversarial changes of one loop that keep its point set.
Path perturbLoop(Rng& r, Path p)
{
    if (p.v.size() >= 3 && r.coin(0.2)) {   // a repeated vertex: a segment of no length
        const std::size_t i = static_cast<std::size_t>(r.range(0, static_cast<int>(p.v.size()) - 1));
        Vertex dup = p.v[i];
        p.v[i].bulge = 0.0;
        p.v.insert(p.v.begin() + static_cast<std::ptrdiff_t>(i) + 1, dup);
    }
    if (r.coin(0.2)) {   // a line split at its middle: a collinear vertex
        for (std::size_t i = 0; i < p.v.size(); ++i) {
            if (p.v[i].bulge != 0.0)
                continue;
            const Point a = p.v[i].p, b = p.v[(i + 1) % p.v.size()].p;
            if (a.x == b.x && a.y == b.y)
                continue;
            Vertex m = p.v[i];
            m.p = P(0.5 * (a.x + b.x), 0.5 * (a.y + b.y));
            p.v.insert(p.v.begin() + static_cast<std::ptrdiff_t>(i) + 1, m);
            break;
        }
    }
    if (r.coin(0.2))
        p = rotatedStart(p, static_cast<std::size_t>(r.range(0, static_cast<int>(p.v.size()) - 1)));
    return p;
}

// Closed loops that form a region under NonZero (outer loops counter-clockwise, holes and
// islands' holes clockwise).
Paths genLoops(Rng& r, const Scene& sc, int kindIn = -1)
{
    const double s = sc.s;
    const Point c = sc.c;
    const int kind = kindIn >= 0 ? kindIn : r.range(0, 7);
    Paths out;
    switch (kind) {
    case 0:
        out.push_back(randomStarLoop(r, r.range(3, 24), c, 0.4 * s, s, 0.3));
        break;
    case 1:
        out = randomLoopWithHoles(r, r.range(4, 20), c, 0.6 * s, s, 0.3, 3);
        break;
    case 2: {   // a pocket: a rounded rectangle with up to three islands (holes of the region)
        out.push_back(genRoundedRect(c, s, 0.7 * s, r.uniform(0.05, 0.3) * s));
        const int islands = r.range(0, 3);
        const Point at[3] = {P(c.x - 0.55 * s, c.y), P(c.x, c.y + 0.2 * s), P(c.x + 0.55 * s, c.y - 0.1 * s)};
        for (int i = 0; i < islands; ++i) {
            const double h = r.uniform(0.08, 0.2) * s;
            Path isl;
            switch (r.range(0, 2)) {
            case 0: isl = genCircle(at[i], h); break;
            case 1: isl = genSlot(at[i], h, 0.6 * h); break;
            default: isl = genRoundedRect(at[i], h, 0.7 * h, 0.2 * h); break;
            }
            out.push_back(reversedCopy(isl));
        }
        break;
    }
    case 3:
        out.push_back(genCircle(c, r.uniform(0.3, 1.0) * s));
        break;
    case 4:
        out.push_back(genSlot(c, s, r.uniform(0.1, 0.6) * s));
        break;
    case 5: {   // a closed lathe section: the profile closed along the axis
        Path pr = genLatheProfile(r, r.range(2, 6), 1.0);
        const Point last = pr.v.back().p;
        Vertex v;
        v.p = P(last.x, 0.0);
        pr.v.push_back(v);
        pr.closed = true;
        Path q = mapped(pr, P(c.x + 0.5 * s, c.y - 0.4 * s), s / 60.0);
        if (area(q) < 0)
            q = reversedCopy(q);
        out.push_back(q);
        break;
    }
    case 6:
        out.push_back(genRect(c.x - s, c.y - r.uniform(0.2, 1.0) * s, c.x + r.uniform(0.2, 1.0) * s, c.y + 0.5 * s));
        break;
    default:
        out.push_back(genDShape(c, s, r.uniform(-0.6, 0.6) * s));
        break;
    }
    out[0] = perturbLoop(r, out[0]);
    return out;
}

// A second operand that meets the first in the ways that matter.
Paths genSecond(Rng& r, const Scene& sc, const Paths& a)
{
    const double s = sc.s;
    const Box b = bounds(a);
    switch (r.range(0, 6)) {
    case 0: {   // the same loops, maybe reversed (the same set under NonZero only if not) or restarted
        Paths out;
        for (const Path& p : a)
            out.push_back(r.coin(0.5) ? rotatedStart(p, static_cast<std::size_t>(r.range(0, static_cast<int>(p.v.size()) - 1))) : p);
        return out;
    }
    case 1: {   // shifted by a little
        const double dx = r.uniform(-0.2, 0.2) * s, dy = r.coin(0.3) ? 0.0 : r.uniform(-0.2, 0.2) * s;
        Paths out;
        for (const Path& p : a)
            out.push_back(shifted(p, dx, dy));
        return out;
    }
    case 2:   // touching the first at its extreme in x (a vertex or an edge of the box)
        return Paths(1, genRect(b.xmax, b.ymin + 0.25 * (b.ymax - b.ymin), b.xmax + s, b.ymax + 0.3 * s));
    case 3: {   // scaled about the centre (inside or around)
        Paths out;
        const double f = r.coin(0.5) ? 0.5 : 1.25;
        for (const Path& p : a)
            out.push_back(aboutCentre(p, sc.c, f));
        return out;
    }
    case 4: {   // a circle kissing the box at its top
        const double rr = r.uniform(0.2, 0.6) * s;
        return Paths(1, genCircle(P(0.5 * (b.xmin + b.xmax), b.ymax + rr), rr));
    }
    default: {
        Scene t = sc;
        t.c = P(sc.c.x + r.uniform(-0.8, 0.8) * s, sc.c.y + r.uniform(-0.8, 0.8) * s);
        t.s = s * r.uniform(0.4, 1.2);
        return genLoops(r, t);
    }
    }
}

Path genOpenPathIn(Rng& r, const Scene& sc)
{
    const double s = sc.s;
    const Point c = sc.c;
    Box box;
    box.xmin = c.x - s;
    box.xmax = c.x + s;
    box.ymin = c.y - s;
    box.ymax = c.y + s;
    switch (r.range(0, 4)) {
    case 0:
        return randomOpenPath(r, r.range(1, 12), box, 0.3, 0.8);
    case 1: {
        Path pr = genLatheProfile(r, r.range(1, 6), 1.0);
        return mapped(pr, P(c.x + 0.5 * s, c.y - 0.4 * s), s / 60.0);
    }
    case 2: {   // a zig-zag
        std::vector<Point> pts;
        const int n = r.range(3, 10);
        for (int i = 0; i < n; ++i)
            pts.push_back(P(c.x - s + 2.0 * s * i / (n - 1), c.y + (i % 2 ? 0.3 : -0.3) * s));
        return genOpen(pts);
    }
    case 3: {   // one arc
        Path p = genOpen({P(c.x - s, c.y), P(c.x + s, c.y)});
        p.v[0].bulge = r.uniform(-1.0, 1.0);
        return p;
    }
    default:   // a line
        return genOpen({P(c.x + r.uniform(-1, 1) * s, c.y + r.uniform(-1, 1) * s),
                        P(c.x + r.uniform(-1, 1) * s, c.y + r.uniform(-1, 1) * s)});
    }
}

// ---- References.

bool fill(FillRule rule, int w)
{
    switch (rule) {
    case FillRule::NonZero: return w != 0;
    case FillRule::EvenOdd: return (w & 1) != 0;
    case FillRule::Positive: return w > 0;
    case FillRule::Negative: return w < 0;
    }
    return false;
}

C2Fill c2fill(FillRule rule)
{
    switch (rule) {
    case FillRule::NonZero: return C2Fill::NonZero;
    case FillRule::EvenOdd: return C2Fill::EvenOdd;
    case FillRule::Positive: return C2Fill::Positive;
    case FillRule::Negative: return C2Fill::Negative;
    }
    return C2Fill::NonZero;
}

C2Op c2op(BoolOp o)
{
    switch (o) {
    case BoolOp::Union: return C2Op::Union;
    case BoolOp::Intersection: return C2Op::Intersection;
    case BoolOp::Difference: return C2Op::Difference;
    case BoolOp::Xor: return C2Op::Xor;
    }
    return C2Op::Union;
}

// The test's own flattening (vertices on the arcs, every chord within c of its arc), from the
// oracle's centre form.
Ring flatRef(const Path& p, double c)
{
    Ring out;
    const std::size_t n = refSegmentCount(p);
    for (std::size_t i = 0; i < n; ++i) {
        out.push_back(p.v[i].p);
        long double cx, cy, rad, a0, sw;
        if (!refArc(p, i, cx, cy, rad, a0, sw))
            continue;
        const long double h = std::min<long double>(1.0L, static_cast<long double>(c) / rad);
        const long double step = 2.0L * std::acos(1.0L - h);
        const int m = static_cast<int>(std::min<long double>(4096.0L, std::ceil(std::fabs(sw) / step)));
        for (int j = 1; j < m; ++j) {
            const long double t = a0 + sw * j / m;
            out.push_back(P(static_cast<double>(cx + rad * std::cos(t)), static_cast<double>(cy + rad * std::sin(t))));
        }
    }
    return out;
}

Rings flatRef(const Paths& ps, double c)
{
    Rings out;
    for (const Path& p : ps)
        if (p.closed && p.v.size() >= 2)
            out.push_back(flatRef(p, c));
    return out;
}

double totalLength(const Paths& ps)
{
    long double L = 0;
    for (const Path& p : ps)
        L += refLength(p);
    return static_cast<double>(L);
}

int c2Precision(double s)
{
    // a grid of about 1e-7 s, never more than 1e-9 relative to the coordinates' size 4 s
    const int p = static_cast<int>(std::ceil(-std::log10(1e-7 * s)));
    return std::max(0, std::min(9, p));
}

// The Clipper2 area check of one region result against the flattened operands.
void c2AreaCheck(const char* id, const Region& R, const Rings& c2, const Paths& inputs, double chord, double grid,
                 double eps, long k)
{
    const double w = chord + 2.0 * grid + 4.0 * eps;
    const double L = totalLength(inputs);
    const double bound = 2.0 * w * L + kPi * w * w * static_cast<double>(inputs.size()) + 1e-12 * std::fabs(R.area());
    const double diff = std::fabs(R.area() - c2Area(c2));
    GUARANTEE(id, bound > 0 ? diff / bound : diff, 1.0);
    if (!(diff <= bound))
        std::printf("case %ld %s: area %.17g, Clipper2 %.17g, tube bound %.3g\n", k, id, R.area(), c2Area(c2), bound);
}

void structure(const char* id, const Region& R, double eps)
{
    boolcheck::P4Counts pc;
    boolcheck::checkStructure(R, eps, pc);
    if (!GUARANTEE(id, static_cast<double>(pc.faults()), 0.0))
        std::printf("  %s: closed %ld simple %ld repeated %ld bulge %ld short %ld orient %ld tree %ld start %ld order %ld "
                    "g12 %ld (%zu loops)\n",
                    id, pc.closed, pc.simple, pc.repeated, pc.bulge, pc.shortSeg, pc.orient, pc.tree, pc.start, pc.order,
                    pc.g12, R.size());
    if (pc.shortSeg > 0)   // every segment of P4's short kind, with its tags
        for (std::size_t i = 0; i < R.size(); ++i) {
            const Path& p = R[i].path;
            for (std::size_t j = 0; j < p.v.size(); ++j) {
                const Vertex& v = p.v[j];
                const Vertex& w = p.v[(j + 1) % p.v.size()];
                const double len = std::hypot(w.p.x - v.p.x, w.p.y - v.p.y);
                if (len <= eps / 2)
                    std::printf("  short segment: loop %zu of %zu vertices, segment %zu, %.3g eps, (%.17g, %.17g) bulge %.3g "
                                "kind %d seg %d -> kind %d seg %d\n",
                                i, p.v.size(), j, len / eps, v.p.x, v.p.y, v.bulge, static_cast<int>(v.tag.kind), v.tag.seg,
                                static_cast<int>(w.tag.kind), w.tag.seg);
            }
        }
}

void g3Report(const char* idWrong, const char* idBoundary, const boolcheck::G3Stats& st, long k,
              const std::string& fault)
{
    GUARANTEE(idWrong, static_cast<double>(st.wrong), 0.0);
    GUARANTEE(idBoundary, st.worstBoundary, 4.0);
    if (st.wrong > 0)
        std::printf("case %ld %s: %s\n", k, idWrong, fault.c_str());
}

CclCase caseOf(const Paths& a, const Paths& b = Paths())
{
    CclCase c;
    c.add(a, 0);
    if (!b.empty())
        c.add(b, 1);
    return c;
}

const char* ruleName(FillRule f)
{
    switch (f) {
    case FillRule::NonZero: return "nonzero";
    case FillRule::EvenOdd: return "evenodd";
    case FillRule::Positive: return "positive";
    case FillRule::Negative: return "negative";
    }
    return "?";
}

const char* opName(BoolOp o) { return boolcheck::opName(o); }

// A region from generated loops; false (counted by the policy) if makeRegion was not clean.
bool regionOf(const Paths& loops, Region& R, long k, FillRule rule = FillRule::NonZero)
{
    Report rep;
    R = makeRegion(loops, rule, Options(), &rep);
    CclCase c = caseOf(loops);
    c.set("rule", ruleName(rule));
    return policy(rep, k, "makeregion", c);
}

// ---- The operations.

void zMakeRegion(Rng& r, const Scene& sc, long k)
{
    Paths in = genLoops(r, sc);
    if (r.coin(0.4)) {   // add crossing loops: the fill rules matter
        Box box;
        box.xmin = sc.c.x - sc.s;
        box.xmax = sc.c.x + sc.s;
        box.ymin = sc.c.y - sc.s;
        box.ymax = sc.c.y + sc.s;
        in.push_back(randomCrossingLoop(r, r.range(3, 10), box, 0.3, 0.8));
    }
    const FillRule rule = static_cast<FillRule>(r.range(0, 3));
    Region R;
    if (!regionOf(in, R, k, rule))
        return;
    const double eps = R.tolerance();
    boolcheck::G3Stats st;
    std::string fault;
    const Paths none;
    boolcheck::g3(in, none, R, eps, r, 40, [&](Point q) { return fill(rule, refWinding(in, q)); }, st, &fault);
    g3Report("Z1.1 makeRegion wrong points", "Z1.2 makeRegion boundary (eps)", st, k, fault);
    structure("Z1.3 makeRegion P4 faults", R, eps);
    const int prec = c2Precision(sc.s);
    const double chord = 1e-4 * sc.s;
    c2AreaCheck("Z1.4 makeRegion area / tube bound", R, c2Union(flatRef(in, chord), c2fill(rule), prec), in, chord,
                c2Grid(prec), eps, k);
}

void zBoolean(Rng& r, const Scene& sc, long k)
{
    const Paths a = genLoops(r, sc), b = genSecond(r, sc, a);
    Region A, B;
    if (!regionOf(a, A, k) || !regionOf(b, B, k))
        return;
    const BoolOp o = static_cast<BoolOp>(r.range(0, 3));
    Report rep;
    const Region R = boolean(o, A, B, Options(), &rep);
    CclCase c = caseOf(A.paths(), B.paths());
    c.set("op", opName(o));
    if (!policy(rep, k, "boolean", c))
        return;
    const Paths pa = A.paths(), pb = B.paths();
    boolcheck::G3Stats st;
    std::string fault;
    boolcheck::g3(pa, pb, R, rep.eps, r, 40, boolcheck::RegionOp{&pa, &pb, o}, st, &fault);
    g3Report("Z2.1 boolean wrong points", "Z2.2 boolean boundary (eps)", st, k, fault);
    structure("Z2.3 boolean P4 faults", R, rep.eps);
    const int prec = c2Precision(sc.s);
    const double chord = 1e-4 * sc.s;
    Paths both = pa;
    both.insert(both.end(), pb.begin(), pb.end());
    c2AreaCheck("Z2.4 boolean area / tube bound", R,
                c2Boolean(c2op(o), flatRef(pa, chord), flatRef(pb, chord), C2Fill::NonZero, prec), both, chord,
                c2Grid(prec), rep.eps, k);
    Report rn;
    Region N;
    switch (o) {
    case BoolOp::Union: N = unite(A, B, Options(), &rn); break;
    case BoolOp::Intersection: N = intersect(A, B, Options(), &rn); break;
    case BoolOp::Difference: N = subtract(A, B, Options(), &rn); break;
    case BoolOp::Xor: N = exclusiveOr(A, B, Options(), &rn); break;
    }
    GUARANTEE("Z2.5 named boolean function differs from boolean(op)",
              boolcheck::sameRegion(N, R) && rn.status == rep.status ? 0.0 : 1.0, 0.0);
}

void zBooleanPaths(Rng& r, const Scene& sc, long k)
{
    Paths a = genLoops(r, sc), b = genSecond(r, sc, a);
    Box box;
    box.xmin = sc.c.x - sc.s;
    box.xmax = sc.c.x + sc.s;
    box.ymin = sc.c.y - sc.s;
    box.ymax = sc.c.y + sc.s;
    if (r.coin(0.5))
        a.push_back(randomCrossingLoop(r, r.range(3, 8), box, 0.3, 0.8));
    const FillRule rule = static_cast<FillRule>(r.range(0, 3));
    const BoolOp o = static_cast<BoolOp>(r.range(0, 3));
    Report rep;
    const Region R = boolean(o, a, b, rule, Options(), &rep);
    CclCase c = caseOf(a, b);
    c.set("op", opName(o));
    c.set("rule", ruleName(rule));
    if (!policy(rep, k, "boolean", c))
        return;
    boolcheck::G3Stats st;
    std::string fault;
    boolcheck::g3(a, b, R, rep.eps, r, 40,
                  [&](Point q) { return boolcheck::op(o, fill(rule, refWinding(a, q)), fill(rule, refWinding(b, q))); },
                  st, &fault);
    g3Report("Z3.1 boolean(paths) wrong points", "Z3.2 boolean(paths) boundary (eps)", st, k, fault);
    structure("Z3.3 boolean(paths) P4 faults", R, rep.eps);
}

void zUniteList(Rng& r, const Scene& sc, long k)
{
    const int n = r.range(2, 5);
    std::vector<Region> regs;
    std::vector<Paths> loops;
    const Paths first = genLoops(r, sc);
    for (int i = 0; i < n; ++i) {
        const Paths l = i == 0 ? first : genSecond(r, sc, first);
        Region R;
        if (!regionOf(l, R, k))
            return;
        regs.push_back(R);
        loops.push_back(R.paths());
    }
    Report rep;
    const Region U = unite(regs, Options(), &rep);
    CclCase c;
    for (int i = 0; i < n; ++i)
        c.add(loops[static_cast<std::size_t>(i)], i);
    c.set("operands", static_cast<double>(n));
    if (!policy(rep, k, "unitelist", c))
        return;
    Paths all;
    for (const Paths& l : loops)
        all.insert(all.end(), l.begin(), l.end());
    boolcheck::G3Stats st;
    std::string fault;
    const Paths none;
    boolcheck::g3(all, none, U, rep.eps, r, 40,
                  [&](Point q) {
                      for (const Paths& l : loops)
                          if (refWinding(l, q) != 0)
                              return true;
                      return false;
                  },
                  st, &fault);
    g3Report("Z4.1 unite(list) wrong points", "Z4.2 unite(list) boundary (eps)", st, k, fault);
    structure("Z4.3 unite(list) P4 faults", U, rep.eps);
}

void zIntersectionArea(Rng& r, const Scene& sc, long k)
{
    const Paths a = genLoops(r, sc), b = genSecond(r, sc, a);
    Region A, B;
    if (!regionOf(a, A, k) || !regionOf(b, B, k))
        return;
    Report r1, r2, r3;
    const double ia = intersectionArea(A, B, Options(), &r1);
    const Region I = intersect(A, B, Options(), &r2);
    CclCase c = caseOf(A.paths(), B.paths());
    c.set("op", "intersection");
    if (!policy(r1, k, "boolean", c) || !policy(r2, k, "boolean", c))
        return;
    GUARANTEE("Z5.1 intersectionArea != intersect().area() bits", boolcheck::sameBitsD(ia, I.area()) ? 0.0 : 1.0, 0.0);
    const double minArea = r.coin(0.5) ? 0.0 : ia * r.uniform(0.5, 1.5);
    const bool ov = overlaps(A, B, minArea, Options(), &r3);
    if (!policy(r3, k, "boolean", c))
        return;
    GUARANTEE("Z5.2 overlaps disagrees with the area", ov == (ia > minArea) ? 0.0 : 1.0, 0.0);
    // A minArea outside the domain (options.h: it is finite) is refused like any other input
    // outside it: InvalidInput and the empty answer, false.
    long refusedWrong = 0;
    for (double bad : {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity(),
                       -std::numeric_limits<double>::infinity()}) {
        Report rb;
        rb.status = Status::Ok;
        const bool ob = overlaps(A, B, bad, Options(), &rb);
        if (ob || rb.status != Status::InvalidInput)
            ++refusedWrong;
    }
    GUARANTEE("Z5.3 overlaps with a minArea outside the domain not refused", static_cast<double>(refusedWrong), 0.0);
}

OffsetOptions offsetOptions(Rng& r, JoinType join)
{
    OffsetOptions o;
    o.join = join;
    o.safeSide = !r.coin(0.25);
    o.check = OffsetCheck::Exact;   // every test runs with Exact
    o.miterLimit = r.uniform(1.0, 4.0);
    return o;
}

CclCase offsetCase(const Region& R, double delta, const OffsetOptions& o)
{
    CclCase c = caseOf(R.paths());
    c.set("delta", delta);
    c.set("join", o.join == JoinType::Round ? "round" : o.join == JoinType::Miter ? "miter" : "square");
    c.set("safe", o.safeSide ? 1.0 : 0.0);
    c.set("miter", o.miterLimit);
    return c;
}

void zOffsetRound(Rng& r, const Scene& sc, long k)
{
    Region R;
    if (!regionOf(genLoops(r, sc), R, k))
        return;
    const OffsetOptions o = offsetOptions(r, JoinType::Round);
    const double delta = (r.coin(0.5) ? 1.0 : -1.0) * sc.s * std::pow(10.0, r.uniform(-3.0, -0.5));
    Report rep;
    const Region O = offset(R, delta, o, &rep);
    if (!policy(rep, k, "offset", offsetCase(R, delta, o)))
        return;
    const offsetcheck::SourceDistance sd(R.paths());
    offsetcheck::P9Stats p9;
    const double lo = o.safeSide ? 0.0 : -3.0, hi = o.safeSide ? 6.0 : 3.0;
    offsetcheck::p9(O, sd, delta, rep.eps, lo, hi, p9);
    if (p9.points > 0) {
        GUARANTEE_AT_LEAST("Z6.1 offset (dist - |d|) / eps, low end", p9.worstLo, lo);
        GUARANTEE("Z6.2 offset (dist - |d|) / eps, high end", p9.worstHi, hi);
    }
    offsetcheck::G6Stats g6;
    offsetcheck::g6Sets(R, sd, O, delta, rep.eps, o.safeSide, g6, 400);
    GUARANTEE("Z6.3 offset G6 as sets, wrong side", static_cast<double>(g6.violations), 0.0);
    if (g6.violations > 0)
        std::printf("case %ld Z6.3: %.3g eps beyond at (%.17g, %.17g)\n", k, g6.worstExcess, g6.worstPoint.x,
                    g6.worstPoint.y);
    structure("Z6.4 offset P4 faults", O, rep.eps);
    if (delta > 0)
        GUARANTEE("Z6.5 offset grown and empty", O.empty() ? 1.0 : 0.0, 0.0);
}

void zOffsetMiter(Rng& r, const Scene& sc, long k)
{
    Region R;
    if (!regionOf(genLoops(r, sc), R, k))
        return;
    const JoinType join = r.coin(0.5) ? JoinType::Miter : JoinType::Square;
    const OffsetOptions o = offsetOptions(r, join);
    const double ad = sc.s * std::pow(10.0, r.uniform(-3.0, -0.7));
    const double delta = r.coin(0.5) ? ad : -ad;
    Report rep;
    const Region O = offset(R, delta, o, &rep);
    if (!policy(rep, k, "offset", offsetCase(R, delta, o)))
        return;
    const offsetcheck::SourceDistance sd(R.paths());
    offsetcheck::P9Stats p9;
    // a miter beyond miterLimit becomes the square corner (offset.h)
    const double corner = join == JoinType::Miter ? std::max(std::sqrt(2.0), o.miterLimit) : std::sqrt(2.0);
    const double lo = o.safeSide ? 0.0 : -3.0;
    const double hi = (corner - 1.0) * ad / rep.eps + 6.0 + (o.safeSide ? 4.0 * corner : 3.0);
    offsetcheck::p9(O, sd, delta, rep.eps, lo, hi, p9);
    if (p9.points > 0) {
        GUARANTEE_AT_LEAST("Z7.1 offset miter/square (dist - |d|) / eps, low end", p9.worstLo, lo);
        GUARANTEE("Z7.2 offset miter/square dist / corner bound", (p9.worstHi + ad / rep.eps) / (hi + ad / rep.eps),
                  1.0);
    }
    structure("Z7.3 offset miter/square P4 faults", O, rep.eps);
}

void zOffsetRings(Rng& r, const Scene& sc, long k)
{
    Region R;
    if (!regionOf(genLoops(r, sc), R, k))
        return;
    OffsetOptions o = offsetOptions(r, JoinType::Round);
    const double first = sc.s * r.uniform(0.02, 0.2), step = sc.s * r.uniform(0.05, 0.3);
    const int maxCount = r.range(1, 3);
    Report rep;
    const std::vector<Region> rings = offsetRings(R, first, step, maxCount, o, &rep);
    if (!policy(rep, k, "offset", offsetCase(R, -first, o)))
        return;
    GUARANTEE("Z8.1 offsetRings more than maxCount", rings.size() > static_cast<std::size_t>(maxCount) ? 1.0 : 0.0, 0.0);
    for (std::size_t i = 0; i < rings.size() && i < 2; ++i) {
        const Region one = offset(R, -(first + static_cast<double>(i) * step), o);
        GUARANTEE("Z8.2 ring k != offset(-(first + k step)) bits", boolcheck::sameRegion(rings[i], one) ? 0.0 : 1.0, 0.0);
    }
}

void zThicker(Rng& r, const Scene& sc, long k)
{
    Region R;
    if (!regionOf(genLoops(r, sc), R, k))
        return;
    const double t = sc.s * r.uniform(0.05, 2.5);
    Report r1, r2;
    const bool th = isThickerThan(R, t, Options(), &r1);
    const double ea = erodedArea(R, t, Options(), &r2);
    OffsetOptions o;
    if (!policy(r1, k, "offset", offsetCase(R, -t / 2.0, o)) || !policy(r2, k, "offset", offsetCase(R, -t / 2.0, o)))
        return;
    const Region E = offset(R, -t / 2.0, o);
    GUARANTEE("Z9.1 isThickerThan != !offset(-t/2).empty()", th == !E.empty() ? 0.0 : 1.0, 0.0);
    GUARANTEE("Z9.2 erodedArea != offset(-t/2).area() bits", boolcheck::sameBitsD(ea, E.area()) ? 0.0 : 1.0, 0.0);
}

void zCoverage(Rng& r, const Scene& sc, long k)
{
    const Paths loops = genLoops(r, sc, r.range(0, 7));
    const Path src = stamped(loops[0], 7);
    Region R;
    if (!regionOf(Paths(1, src), R, k))
        return;
    OffsetOptions o = offsetOptions(r, JoinType::Round);
    const double delta = sc.s * r.uniform(0.01, 0.2);
    Report rep;
    const Region O = offset(R, delta, o, &rep);
    if (!policy(rep, k, "offset", offsetCase(R, delta, o)))
        return;
    const std::vector<Interval> cov = sourceCoverage(O, src, 7);
    const double L = length(src);
    long faults = 0;
    for (std::size_t i = 0; i < cov.size(); ++i) {
        if (!(cov[i].lo <= cov[i].hi) || cov[i].lo < -1e-9 * L || cov[i].hi > L * (1 + 1e-9))
            ++faults;
        if (i > 0 && !(cov[i - 1].hi < cov[i].lo))
            ++faults;
    }
    GUARANTEE("Z10.1 sourceCoverage intervals out of order or range", static_cast<double>(faults), 0.0);
    GUARANTEE("Z10.2 sourceCoverage of a grown loop empty", cov.empty() ? 1.0 : 0.0, 0.0);
    const std::vector<Interval> none = sourceCoverage(O, src, 8);
    GUARANTEE("Z10.3 sourceCoverage of another pathId not empty", none.empty() ? 0.0 : 1.0, 0.0);
}

void zOffsetOpen(Rng& r, const Scene& sc, long k)
{
    Paths in;
    const int n = r.range(1, 3);
    for (int i = 0; i < n; ++i)
        in.push_back(genOpenPathIn(r, sc));
    if (r.coin(0.2)) {   // a point, and a closed path as a band
        Path pt;
        Vertex v;
        v.p = P(sc.c.x + r.uniform(-1, 1) * sc.s, sc.c.y + r.uniform(-1, 1) * sc.s);
        pt.v.push_back(v);
        in.push_back(pt);
    }
    if (r.coin(0.2))
        in.push_back(genLoops(r, sc, 0)[0]);
    OffsetOptions o = offsetOptions(r, r.coin(0.7) ? JoinType::Round : (r.coin(0.5) ? JoinType::Miter : JoinType::Square));
    const double hw = sc.s * std::pow(10.0, r.uniform(-3.0, -0.5));
    Report rep;
    const Region O = offsetOpen(in, hw, o, &rep);
    CclCase c = caseOf(in);
    c.set("halfwidth", hw);
    c.set("join", o.join == JoinType::Round ? "round" : o.join == JoinType::Miter ? "miter" : "square");
    c.set("safe", o.safeSide ? 1.0 : 0.0);
    c.set("miter", o.miterLimit);
    if (!policy(rep, k, "offsetopen", c))
        return;
    const Paths src = openoffsetcheck::distanceSource(in);
    const offsetcheck::SourceDistance sd(src);
    const double lo = o.safeSide ? 0.0 : -3.0;
    if (o.join == JoinType::Round) {
        offsetcheck::P9Stats p9;
        const double hi = o.safeSide ? 6.0 : 3.0;
        offsetcheck::p9(O, sd, hw, rep.eps, lo, hi, p9);
        if (p9.points > 0) {
            GUARANTEE_AT_LEAST("Z11.1 offsetOpen (dist - w) / eps, low end", p9.worstLo, lo);
            GUARANTEE("Z11.2 offsetOpen (dist - w) / eps, high end", p9.worstHi, hi);
        }
    } else {
        offsetcheck::P9Stats p9;
        offsetcheck::p9(O, sd, hw, rep.eps, lo, INFINITY, p9);
        if (p9.points > 0)
            GUARANTEE_AT_LEAST("Z11.1 offsetOpen (dist - w) / eps, low end", p9.worstLo, lo);
    }
    // Membership: within w of the paths is inside, beyond w + 6 eps (round) outside.
    const Paths res = O.paths();
    const Box b = bounds(in);
    long wrong = 0, classified = 0;
    for (int i = 0; i < 60; ++i) {
        const double m = hw + 0.2 * sc.s;
        const Point q = P(r.uniform(b.xmin - m, b.xmax + m), r.uniform(b.ymin - m, b.ymax + m));
        const long double d = sd(q, hw * 4 + sc.s);
        const bool got = !res.empty() && refWinding(res, q) != 0;
        if (d < hw - rep.eps) {
            ++classified;
            wrong += got ? 0 : 1;
        } else if (o.join == JoinType::Round && d > hw + 7.0 * rep.eps) {
            ++classified;
            wrong += got ? 1 : 0;
        }
    }
    (void)classified;
    GUARANTEE("Z11.3 offsetOpen wrong points", static_cast<double>(wrong), 0.0);
    structure("Z11.4 offsetOpen P4 faults", O, rep.eps);
}

void zOffsetSide(Rng& r, const Scene& sc, long k)
{
    const Path p = stamped(genOpenPathIn(r, sc), 0);   // S4 and S5 read the tags
    OffsetOptions o = offsetOptions(r, JoinType::Round);
    const double ad = sc.s * std::pow(10.0, r.uniform(-3.0, -1.0));
    const double delta = r.coin(0.5) ? ad : -ad;
    Report rep;
    const SideOffset so = offsetSide(p, delta, o, &rep);
    CclCase c = caseOf(Paths(1, p));
    c.set("delta", delta);
    c.set("safe", o.safeSide ? 1.0 : 0.0);
    if (!policy(rep, k, "offsetside", c))
        return;
    GUARANTEE("Z12.1 offsetSide status != report", so.status == rep.status ? 0.0 : 1.0, 0.0);
    openoffsetcheck::SideStats ss;
    openoffsetcheck::sideChecks(p, delta, so, rep.eps, o.safeSide, ss);
    if (!ss.detail.empty()) {   // the input and the faults, to rebuild the case
        std::printf("case %ld Z12: delta %.17g safeSide %d eps %.17g, %zu pieces, %zu dropped; %s\n", k, delta,
                    o.safeSide ? 1 : 0, rep.eps, so.pieces.size(), so.dropped.size(), ss.detail.c_str());
        for (const Vertex& v : p.v)
            std::printf("case %ld Z12:   v %.17g %.17g %.17g\n", k, v.p.x, v.p.y, v.bulge);
    }
    const double lo = o.safeSide ? 0.0 : -3.0, hi = o.safeSide ? 6.0 : 3.0;
    if (ss.points > 0) {
        GUARANTEE_AT_LEAST("Z12.2 offsetSide (dist - |d|) / eps, low end", ss.worstLo, lo);
        GUARANTEE("Z12.3 offsetSide (dist - |d|) / eps, high end", ss.worstHi, hi);
    }
    GUARANTEE("Z12.4 offsetSide S2 points off the side asked", static_cast<double>(ss.offSide), 0.0);
    GUARANTEE("Z12.5 offsetSide S3 missed samples of the offset", static_cast<double>(ss.missed), 0.0);
    GUARANTEE("Z12.6 offsetSide S4 order and direction faults", static_cast<double>(ss.orderFaults), 0.0);
    GUARANTEE("Z12.7 offsetSide S5 dropped faults", static_cast<double>(ss.droppedFaults), 0.0);
    GUARANTEE("Z12.8 offsetSide P4 faults of the pieces", static_cast<double>(ss.p4Faults), 0.0);
}

void zClip(Rng& r, const Scene& sc, long k)
{
    Region R;
    if (!regionOf(genLoops(r, sc), R, k))
        return;
    Paths in;
    const int n = r.range(1, 3);
    for (int i = 0; i < n; ++i)
        in.push_back(genOpenPathIn(r, sc));
    if (r.coin(0.25))   // along the region's own boundary
        in.push_back(R[0].path);
    const double eps = R.tolerance();
    const Paths loops = R.paths();
    const std::vector<ClipPiece> pieces = clipOpen(in, R);
    const Locator loc(R);
    const std::vector<ClipPiece> lpieces = loc.clipOpen(in);
    bool samePieces = lpieces.size() == pieces.size();
    for (std::size_t i = 0; samePieces && i < pieces.size(); ++i) {
        const ClipPiece& x = pieces[i];
        const ClipPiece& y = lpieces[i];
        samePieces = x.source == y.source && x.side == y.side && boolcheck::sameBitsD(x.s0, y.s0) &&
                     boolcheck::sameBitsD(x.s1, y.s1) && x.path.closed == y.path.closed &&
                     x.path.v.size() == y.path.v.size();
        for (std::size_t j = 0; samePieces && j < x.path.v.size(); ++j)
            samePieces = boolcheck::sameBitsD(x.path.v[j].p.x, y.path.v[j].p.x) &&
                         boolcheck::sameBitsD(x.path.v[j].p.y, y.path.v[j].p.y) &&
                         boolcheck::sameBitsD(x.path.v[j].bulge, y.path.v[j].bulge);
    }
    GUARANTEE("Z13.1 Locator::clipOpen differs from clipOpen (pieces, bits)", samePieces ? 0.0 : 1.0, 0.0);
    long faults = 0, wrong = 0;
    std::vector<PathSides> seen(in.size());
    std::vector<double> reach(in.size(), 0.0);
    for (const ClipPiece& pc : pieces) {
        const std::size_t s = static_cast<std::size_t>(pc.source);
        if (s >= in.size()) {
            ++faults;
            continue;
        }
        const double L = length(in[s]);
        if (std::fabs(pc.s0 - reach[s]) > 1e-9 * L + 4.0 * eps || !(pc.s1 >= pc.s0))
            ++faults;
        reach[s] = pc.s1;
        (pc.side == Side::Inside ? seen[s].inside : pc.side == Side::Outside ? seen[s].outside : seen[s].boundary) = true;
        if (pc.path.v.size() < 2)
            continue;
        const Point m = refPointOn(pc.path, refSegmentCount(pc.path) / 2, refSegmentCount(pc.path) % 2 ? 0.5 : 0.0);
        const long double d = refDistance(loops, m);
        if (pc.side == Side::Boundary) {
            if (d > 4.0L * eps)
                ++wrong;
        } else if (d > 4.0L * eps) {
            const bool inside = refWinding(loops, m) != 0;
            if (inside != (pc.side == Side::Inside))
                ++wrong;
        }
    }
    for (std::size_t s = 0; s < in.size(); ++s) {
        const double L = length(in[s]);
        if (std::fabs(reach[s] - L) > 1e-9 * L + 4.0 * eps)
            ++faults;
        const PathSides ps = sides(in[s], R);
        const PathSides lps = loc.sides(in[s]);
        if (ps.inside != seen[s].inside || ps.outside != seen[s].outside || ps.boundary != seen[s].boundary)
            ++faults;
        if (lps.inside != ps.inside || lps.outside != ps.outside || lps.boundary != ps.boundary)
            ++faults;
        if (within(in[s], R) != !ps.outside || avoids(in[s], R) != !ps.inside ||
            crosses(in[s], R) != (ps.inside && ps.outside) || loc.within(in[s]) != !ps.outside ||
            loc.avoids(in[s]) != !ps.inside)
            ++faults;
    }
    std::size_t nin = 0, nout = 0;
    for (const ClipPiece& pc : pieces)
        (pc.side == Side::Outside ? nout : nin) += 1;
    if (clipInside(in, R).size() != nin || clipOutside(in, R).size() != nout)
        ++faults;
    GUARANTEE("Z13.2 clip pieces: cover, order, predicates", static_cast<double>(faults), 0.0);
    GUARANTEE("Z13.3 clip pieces on the wrong side", static_cast<double>(wrong), 0.0);
}

void zLevels(Rng& r, const Scene& sc, long k)
{
    Region R;
    if (!regionOf(genLoops(r, sc), R, k))
        return;
    const Paths loops = R.paths();
    const double eps = R.tolerance();
    const Box b = R.bounds();
    long faults = 0, wrong = 0, sampledWrong = 0;
    double worstEnd = 0.0;
    for (int axis = 0; axis < 2; ++axis) {
        for (int i = 0; i < 5; ++i) {
            double level;
            if (i == 0)   // through a vertex
                level = axis ? loops[0].v[0].p.x : loops[0].v[0].p.y;
            else if (i == 4)   // beside the region: no interval
                level = axis ? b.xmax + r.uniform(0.01, 0.5) * sc.s : b.ymin - r.uniform(0.01, 0.5) * sc.s;
            else
                level = axis ? r.uniform(b.xmin, b.xmax) : r.uniform(b.ymin, b.ymax);
            const std::vector<Interval> iv = axis ? levelIntervalsX(R, level) : levelIntervalsY(R, level);
            auto at = [&](double u) { return axis ? P(level, u) : P(u, level); };
            for (std::size_t j = 0; j < iv.size(); ++j) {
                if (!(iv[j].lo <= iv[j].hi) || (j > 0 && !(iv[j - 1].hi < iv[j].lo)))
                    ++faults;
                for (double e : {iv[j].lo, iv[j].hi})
                    worstEnd = worseOf(worstEnd, static_cast<double>(refDistance(loops, at(e)) / eps));
                const Point m = at(0.5 * (iv[j].lo + iv[j].hi));
                if (refDistance(loops, m) > 4.0L * eps && refWinding(loops, m) == 0)
                    ++wrong;
                if (j > 0) {
                    const Point g = at(0.5 * (iv[j - 1].hi + iv[j].lo));
                    if (refDistance(loops, g) > 4.0L * eps && refWinding(loops, g) != 0)
                        ++wrong;
                }
            }
            // The whole line, the parts before the first interval and after the last included:
            // a point is inside exactly when it is in an interval (beyond 4 eps of the boundary).
            const double u0 = axis ? b.ymin : b.xmin, u1 = axis ? b.ymax : b.xmax;
            for (int j = 0; j < 24; ++j) {
                const double u = r.uniform(u0 - 0.2 * sc.s, u1 + 0.2 * sc.s);
                bool inInterval = false;
                for (const Interval& v : iv)
                    inInterval = inInterval || (v.lo <= u && u <= v.hi);
                const Point q = at(u);
                if (refDistance(loops, q) > 4.0L * eps && (refWinding(loops, q) != 0) != inInterval)
                    ++sampledWrong;
            }
        }
    }
    GUARANTEE("Z14.1 levelIntervals order", static_cast<double>(faults), 0.0);
    GUARANTEE("Z14.2 levelIntervals wrong middles", static_cast<double>(wrong), 0.0);
    GUARANTEE("Z14.3 levelIntervals end from boundary (eps)", worstEnd, 4.0);
    GUARANTEE("Z14.4 levelIntervals points along the line on the wrong side", static_cast<double>(sampledWrong), 0.0);
}

void zBoundsInWindow(Rng& r, const Scene& sc, long k)
{
    Region R;
    if (!regionOf(genLoops(r, sc), R, k))
        return;
    const Box b = R.bounds();
    Box w;
    w.xmin = r.uniform(b.xmin - 0.2 * sc.s, b.xmax);
    w.xmax = r.uniform(w.xmin, b.xmax + 0.2 * sc.s);
    w.ymin = r.uniform(b.ymin - 0.2 * sc.s, b.ymax);
    w.ymax = r.uniform(w.ymin, b.ymax + 0.2 * sc.s);
    if (r.coin(0.2))
        w.xmax = INFINITY;
    const Box got = boundsInWindow(R, w);
    Box wf = w;
    wf.xmax = std::min(wf.xmax, b.xmax + sc.s);
    Region W;
    if (wf.xmax > wf.xmin && wf.ymax > wf.ymin && !regionOf(Paths(1, genRect(wf.xmin, wf.ymin, wf.xmax, wf.ymax)), W, k))
        return;
    Report rep;
    const Region I = W.empty() ? Region() : intersect(R, W, Options(), &rep);
    CclCase c = caseOf(R.paths(), W.paths());
    c.set("op", "intersection");
    if (!W.empty() && !policy(rep, k, "boolean", c))
        return;
    const Box want = I.bounds();
    double worst = 0.0;
    if (got.empty() != want.empty()) {
        // a sliver of the intersection under the G3 bound may come and go
        const Box& ne = got.empty() ? want : got;
        worst = std::min(ne.xmax - ne.xmin, ne.ymax - ne.ymin) / (4.0 * rep.eps + 1e-300) > 1.0 ? 2.0 : 0.0;
    } else if (!got.empty()) {
        worst = std::max(std::max(std::fabs(got.xmin - want.xmin), std::fabs(got.xmax - want.xmax)),
                         std::max(std::fabs(got.ymin - want.ymin), std::fabs(got.ymax - want.ymax))) /
                (4.0 * std::max(rep.eps, R.tolerance()));
    }
    GUARANTEE("Z15.1 boundsInWindow vs bounds(intersect) / 4 eps", worst, 1.0);
}

void zSweep(Rng& r, const Scene& sc, long k)
{
    // A tool: a circle, a rounded rectangle, a triangle or a rhombus about the origin.
    const double ts = sc.s * r.uniform(0.03, 0.2);
    Path tool;
    switch (r.range(0, 3)) {
    case 0: tool = genCircle(P(0, 0), ts); break;
    case 1: tool = genRoundedRect(P(0, 0), ts, 0.6 * ts, 0.2 * ts); break;
    case 2: tool = genRegularPolygon(3, P(0, 0), ts, r.uniform(0.0, 1.0)); break;
    default: tool = genPolygon({P(ts, 0), P(0, 0.4 * ts), P(-ts, 0), P(0, -0.4 * ts)}); break;
    }
    Region S;
    if (!regionOf(Paths(1, tool), S, k))
        return;
    Path path = genOpenPathIn(r, sc);
    if (path.v.size() > 6)
        path.v.resize(6);
    Report rep;
    const Region W = sweep(S, path, Options(), &rep);
    CclCase c = caseOf(S.paths(), Paths(1, path));
    if (!policy(rep, k, "sweep", c))
        return;
    const sweepcheck::Ref ref(S, path, 64, 2000);
    sweepcheck::Stats st;
    std::string fault;
    sweepcheck::membership(ref, W, rep.eps, r, 40, st, &fault);
    GUARANTEE("Z16.1 sweep wrong points", static_cast<double>(st.wrong), 0.0);
    if (st.wrong > 0)
        std::printf("case %ld Z16.1: %s\n", k, fault.c_str());
    GUARANTEE("Z16.2 sweep boundary (eps)", sweepcheck::boundary(ref, W, rep.eps, st), 4.0);
    structure("Z16.3 sweep P4 faults", W, rep.eps);
}

void zQueries(Rng& r, const Scene& sc, long k)
{
    Region R;
    if (!regionOf(genLoops(r, sc), R, k))
        return;
    const Paths loops = R.paths();
    const double eps = R.tolerance();
    const Locator loc(R);
    const Box b = R.bounds();
    long wrong = 0, lfaults = 0;
    double worstDist = 0.0;
    for (int i = 0; i < 40; ++i) {
        Point q = P(r.uniform(b.xmin - 0.1 * sc.s, b.xmax + 0.1 * sc.s), r.uniform(b.ymin - 0.1 * sc.s, b.ymax + 0.1 * sc.s));
        if (i % 4 == 0) {   // near the boundary
            const Path& L = loops[static_cast<std::size_t>(r.range(0, static_cast<int>(loops.size()) - 1))];
            q = refPointOn(L, static_cast<std::size_t>(r.range(0, static_cast<int>(refSegmentCount(L)) - 1)), r.uniform());
            q.x += r.uniform(-8.0, 8.0) * eps;
        }
        const long double d = refDistance(loops, q);
        const double tol = r.coin(0.5) ? 0.0 : 2.0 * eps;
        const Location got = locate(R, q, tol);
        if (d > tol + eps) {
            const Location want = refWinding(loops, q) != 0 ? Location::Inside : Location::Outside;
            if (got != want)
                ++wrong;
        } else if (d < tol - eps && got != Location::OnBoundary) {
            ++wrong;
        }
        if (loc.locate(q, tol) != got)
            ++lfaults;
        if (d > 0 && windingNumber(loops, q) != refWinding(loops, q))
            ++wrong;
        const Nearest nr = nearest(R, q);
        const Nearest ln = loc.nearest(q);
        worstDist = worseOf(worstDist, static_cast<double>(std::fabs(nr.distance - d) / eps));
        worstDist = worseOf(worstDist, static_cast<double>(std::fabs(distance(R, q) - d) / eps));
        if (!boolcheck::sameBitsD(nr.distance, ln.distance))
            ++lfaults;
        if (nr.path >= 0) {
            const long double dn = refDistance(loops[static_cast<std::size_t>(nr.path)], nr.point);
            worstDist = worseOf(worstDist, static_cast<double>(dn / eps));
        }
        if (loc.anyCloser(q, nr.distance * (1 + 1e-9) + eps) != true)
            ++lfaults;
        if (nr.distance > 2.0 * eps && loc.anyCloser(q, nr.distance * (1 - 1e-9) - eps))
            ++lfaults;
    }
    // distance(Path, Path) against sampling, on a path near the loop and on the same path moved
    // clear of the loop's box (a gap of known size). The distance to the loop is 1-Lipschitz
    // along a, so the true gap is at least the sampled one less half the largest arc length
    // between two samples; and never above the sampled gap.
    const Path& c0 = loops[0];
    double worstAbove = 0.0, worstBelow = -INFINITY;
    for (int moved = 0; moved < 2; ++moved) {
        Path a = genOpenPathIn(r, sc);
        if (moved) {
            const Box ba = bounds(a);
            a = shifted(a, b.xmax - ba.xmin + r.uniform(0.05, 0.5) * sc.s, 0.0);
        }
        const double dd = distance(a, c0);
        const int m = 64;
        long double sampled = INFINITY, spacing = 0;
        for (std::size_t i = 0; i < refSegmentCount(a); ++i) {
            Path one = genOpen({a.v[i].p, a.v[(i + 1) % a.v.size()].p});
            one.v[0].bulge = a.v[i].bulge;
            spacing = std::max(spacing, refLength(one) / m);
            for (int j = 0; j <= m; ++j)
                sampled = std::min(sampled, refDistance(c0, refPointOn(a, i, static_cast<double>(j) / m)));
        }
        if (refSegmentCount(a) == 0)
            sampled = refDistance(c0, a.v[0].p);
        worstAbove = worseOf(worstAbove, static_cast<double>((dd - sampled) / eps));
        const long double lower = sampled - spacing / 2;
        worstBelow = worseOf(worstBelow, static_cast<double>((lower - dd) / eps));
        if (dd < 0)
            worstBelow = INFINITY;
    }
    GUARANTEE("Z17.1 locate and windingNumber wrong", static_cast<double>(wrong), 0.0);
    GUARANTEE("Z17.2 Locator differs from the plain functions", static_cast<double>(lfaults), 0.0);
    GUARANTEE("Z17.3 distance and nearest error (eps)", worstDist, 1.0 / 16.0);
    GUARANTEE("Z17.4 distance(path, path) above the sampled gap (eps)", std::max(0.0, worstAbove), 1.0 / 16.0);
    GUARANTEE("Z17.5 distance(path, path) below the sampled gap less half the spacing (eps)", worstBelow, 1.0 / 16.0);
}

void zNest(Rng& r, const Scene& sc, long k)
{
    (void)k;
    // Disjoint nested loops: rings of circles and rounded rectangles about the centre, and
    // a few beside, given shuffled and in random orientation.
    Paths loops;
    const int depth = r.range(1, 4);
    for (int i = 0; i < depth; ++i) {
        const double rr = sc.s * std::pow(0.75, i);
        Path l = r.coin(0.5) ? genCircle(sc.c, rr) : genRoundedRect(sc.c, rr, rr, 0.3 * rr);
        loops.push_back(r.coin(0.5) ? reversedCopy(l) : l);
    }
    loops.push_back(genCircle(P(sc.c.x + 2.5 * sc.s, sc.c.y), 0.3 * sc.s));
    if (r.coin(0.5))
        loops.push_back(loops[0]);   // a duplicate
    for (std::size_t i = loops.size(); i > 1; --i)
        std::swap(loops[i - 1], loops[static_cast<std::size_t>(r.range(0, static_cast<int>(i) - 1))]);
    const Nesting n = nest(loops);
    long faults = 0;
    for (std::size_t i = 0; i < loops.size(); ++i) {
        if (n.crossing[i])
            ++faults;
        if (n.duplicateOf[i] >= 0)
            continue;
        // the oracle's parent: the containing loop of least area, duplicates resolved to the first
        int want = -1;
        long double best = INFINITY;
        const Point q = loops[i].v[0].p;
        for (std::size_t j = 0; j < loops.size(); ++j) {
            if (j == i || n.duplicateOf[j] >= 0 || refWinding(loops[j], q) == 0)
                continue;
            const long double a = std::fabs(refArea(loops[j]));
            if (a < best) {
                best = a;
                want = static_cast<int>(j);
            }
        }
        if (n.parent[i] != want)
            ++faults;
    }
    GUARANTEE("Z18.1 nest parents and duplicates", static_cast<double>(faults), 0.0);
}

void zMeasures(Rng& r, const Scene& sc, long k)
{
    (void)k;
    const Path p = genLoops(r, sc)[0];
    // G11: |area - A| <= 1e-13 (|A| + S), S the sizes of the terms (triangles and arc lenses).
    long double S = 0;
    for (std::size_t i = 0; i < refSegmentCount(p); ++i) {
        const Point a = p.v[i].p, b = p.v[(i + 1) % p.v.size()].p;
        S += std::fabs(static_cast<long double>(a.x) * b.y - static_cast<long double>(a.y) * b.x) / 2;
        long double cx, cy, rad, a0, sw;
        if (refArc(p, i, cx, cy, rad, a0, sw))
            S += rad * rad / 2 * std::fabs(sw - std::sin(sw));
    }
    const long double A = refArea(p);
    GUARANTEE("Z19.1 area error / 1e-13 (|A| + S)", static_cast<double>(std::fabs(area(p) - A) / (1e-13L * (std::fabs(A) + S))),
              1.0);
    const long double L = refLength(p);
    GUARANTEE("Z19.2 length relative error", static_cast<double>(std::fabs(length(p) - L) / L), 1e-13);
    GUARANTEE("Z19.3 isCounterClockwise wrong", isCounterClockwise(p) == (A > 0) ? 0.0 : 1.0, 0.0);
    const Box b = bounds(p);
    double out = 0.0;
    for (std::size_t i = 0; i < refSegmentCount(p); ++i)
        for (int j = 0; j <= 16; ++j) {
            const Point q = refPointOn(p, i, j / 16.0);
            out = std::max(out, std::max(std::max(b.xmin - q.x, q.x - b.xmax), std::max(b.ymin - q.y, q.y - b.ymax)));
        }
    GUARANTEE("Z19.4 bounds: points outside / 1e-12 s", out / (1e-12 * sc.s), 1.0);
    const double at = r.uniform(0.0, static_cast<double>(L));
    const Point q = pointAt(p, at);
    GUARANTEE("Z19.5 pointAt off the path / 1e-12 s", static_cast<double>(refDistance(p, q)) / (1e-12 * sc.s), 1.0);
    const std::vector<Path> parts = splitAt(p, at);
    double sum = 0.0;
    for (const Path& part : parts)
        sum += length(part);
    GUARANTEE("Z19.6 splitAt lengths sum / 1e-12 L", static_cast<double>(std::fabs(sum - L) / (1e-12L * L)), 1.0);
    const Path rs = rotateStart(p, static_cast<std::size_t>(r.range(0, static_cast<int>(p.v.size()) - 1)), r.uniform());
    GUARANTEE("Z19.7 rotateStart area change / 1e-12 (|A| + S)",
              static_cast<double>(std::fabs(area(rs) - A) / (1e-12L * (std::fabs(A) + S))), 1.0);
}

void zPolyline(Rng& r, const Scene& sc, long k)
{
    const Path p = r.coin(0.5) ? genLoops(r, sc)[0] : genOpenPathIn(r, sc);
    // flatten
    const double ct = sc.s * std::pow(10.0, r.uniform(-5.0, -2.0));
    const std::vector<Point> f = flatten(p, ct);
    Path fp = genOpen(f);
    fp.closed = p.closed;
    double worst = 0.0;
    for (const Point& q : f)
        worst = worseOf(worst, static_cast<double>(refDistance(p, q)) / ct);
    if (f.size() >= 2)
        for (std::size_t i = 0; i < refSegmentCount(p); ++i)
            for (int j = 0; j <= 8; ++j)
                worst = worseOf(worst, static_cast<double>(refDistance(fp, refPointOn(p, i, j / 8.0))) / ct);
    GUARANTEE("Z20.1 flatten distance / chordTol", worst, 1.0 + 1e-9);
    // fitArcs of the flattened path
    const double tol = sc.s * std::pow(10.0, r.uniform(-4.0, -2.0));
    if (f.size() >= 2) {
        const Path fit = fitArcs(f, p.closed, tol);
        const polyref::Local loc = polyref::localHausdorff(fp, fit, 8);
        GUARANTEE("Z20.2 fitArcs unmapped", loc.mapped ? 0.0 : 1.0, 0.0);
        if (loc.mapped)
            GUARANTEE("Z20.3 fitArcs Hausdorff / tol", static_cast<double>(std::max(loc.toOut, loc.toIn)) / tol, 1.0);
    }
    // simplify of a path, with a side
    const KeepOff ko = static_cast<KeepOff>(r.range(0, 2));
    const Path in = fp.v.size() >= 2 ? fp : p;
    const Path sp = simplify(in, tol, ko);
    const polyref::Local ls = polyref::localHausdorff(in, sp, 8, ko == KeepOff::Left ? 1 : ko == KeepOff::Right ? -1 : 0);
    GUARANTEE("Z20.4 simplify unmapped", ls.mapped ? 0.0 : 1.0, 0.0);
    if (ls.mapped) {
        GUARANTEE("Z20.5 simplify Hausdorff / tol", static_cast<double>(std::max(ls.toOut, ls.toIn)) / tol, 1.0);
        GUARANTEE("Z20.6 simplify vertices on the forbidden side", static_cast<double>(ls.wrongCount), 0.0);
    }
    // tidy
    const double minLength = tol * r.uniform(0.5, 4.0), minSagitta = tol * r.uniform(0.1, 1.0);
    const Path td = tidy(in, minLength, minSagitta);
    const polyref::Local lt = polyref::localHausdorff(in, td, 8);
    GUARANTEE("Z20.7 tidy unmapped", lt.mapped ? 0.0 : 1.0, 0.0);
    if (lt.mapped)
        GUARANTEE("Z20.8 tidy Hausdorff / (minLength + minSagitta)",
                  static_cast<double>(std::max(lt.toOut, lt.toIn)) / (minLength + minSagitta), 1.0);
    // simplify of a region
    Region R;
    if (!regionOf(genLoops(r, sc), R, k))
        return;
    const Bias bias = static_cast<Bias>(r.range(0, 2));
    Report rep;
    const Region Sr = simplify(R, tol, bias, Options(), &rep);
    CclCase c = caseOf(R.paths());
    c.set("tol", tol);
    c.set("bias", bias == Bias::Either ? "either" : bias == Bias::Shrink ? "shrink" : "grow");
    if (!policy(rep, k, "simplifyregion", c))
        return;
    const Paths src = R.paths(), res = Sr.paths();
    long wrongSide = 0;
    double band = 0.0;
    for (const Path& l : res)
        for (std::size_t i = 0; i < refSegmentCount(l); ++i)
            for (int j = 0; j < 4; ++j) {
                const Point q = refPointOn(l, i, j / 4.0);
                const long double d = refDistance(src, q);
                band = std::max(band, static_cast<double>(d / (tol + 4.0 * rep.eps)));
                if (d > 4.0L * rep.eps && bias != Bias::Either) {
                    const bool inside = refWinding(src, q) != 0;
                    if (inside != (bias == Bias::Shrink))
                        ++wrongSide;
                }
            }
    GUARANTEE("Z20.9 simplify(region) band / (tol + 4 eps)", band, 1.0);
    GUARANTEE("Z20.10 simplify(region) boundary on the wrong side", static_cast<double>(wrongSide), 0.0);
    structure("Z20.11 simplify(region) P4 faults", Sr, rep.eps);
}

// Input outside the domain: one bad number in a random place.
double badNumber(Rng& r)
{
    switch (r.range(0, 3)) {
    case 0: return std::numeric_limits<double>::quiet_NaN();
    case 1: return INFINITY;
    case 2: return -INFINITY;
    default: return std::ldexp(1.0, 260);
    }
}

void zTransformsInvalid(Rng& r, const Scene& sc, long k)
{
    Region R;
    if (!regionOf(genLoops(r, sc), R, k))
        return;
    // transforms
    const double ang = r.uniform(0.0, 2.0 * kPi), f = r.uniform(0.5, 2.0);
    const Region T = transformed(R, Transform::rotate(ang, sc.c));
    const Region Tm = transformed(R, Transform::mirrorX());
    const Region Ts = transformed(R, Transform::scale(f));
    const Region Tt = translated(R, r.uniform(-1, 1) * sc.s, r.uniform(-1, 1) * sc.s);
    const double A = R.area();
    double worst = 0.0;
    worst = worseOf(worst, std::fabs(T.area() - A) / std::fabs(A));
    worst = worseOf(worst, std::fabs(Tm.area() - A) / std::fabs(A));
    worst = worseOf(worst, std::fabs(Ts.area() - f * f * A) / std::fabs(f * f * A));
    worst = worseOf(worst, std::fabs(Tt.area() - A) / std::fabs(A));
    GUARANTEE("Z21.1 transformed area relative change", worst, 1e-9);
    for (const Region* X : {&T, &Tm, &Ts, &Tt})
        structure("Z21.2 transformed P4 faults", *X, X->tolerance());
    const Region D = dropSmall(R, A * 0.5);
    GUARANTEE("Z21.3 dropSmall kept a small loop", [&] {
        for (const Contour& c : D.contours())
            if (std::fabs(c.area) < A * 0.5)
                return 1.0;
        return 0.0;
    }(), 0.0);
    const Path p = R[0].path;
    const Path sp = splitArcs(p, kPi / 4);
    long over = 0;
    for (std::size_t i = 0; i < sp.v.size(); ++i)
        if (std::fabs(4.0 * std::atan(sp.v[i].bulge)) > kPi / 4 * (1 + 1e-12))
            ++over;
    GUARANTEE("Z21.4 splitArcs arcs over maxSweep", static_cast<double>(over), 0.0);
    GUARANTEE("Z21.5 splitArcs area change / 1e-12 |A|", std::fabs(area(sp) - area(p)) / (1e-12 * std::fabs(area(p))), 1.0);
    const Path np = normalized(p);
    GUARANTEE("Z21.6 normalized area change / (eps L)",
              std::fabs(area(np) - area(p)) / (R.tolerance() * static_cast<double>(refLength(p))), 1.0);

    // invalid input
    Path bad = p;
    Vertex& v = bad.v[static_cast<std::size_t>(r.range(0, static_cast<int>(bad.v.size()) - 1))];
    (r.coin(0.5) ? v.p.x : v.p.y) = badNumber(r);
    const Paths badPaths(1, bad);
    Options badOpt;
    badOpt.eps = r.coin(0.5) ? -1.0 : badNumber(r);
    long faults = 0;
    Report rep;
    auto refused = [&](const Region& X, const Report& rp) {
        if (!X.empty() || X.status() != Status::InvalidInput || rp.status != Status::InvalidInput)
            ++faults;
    };
    switch (r.range(0, 9)) {
    case 0: refused(makeRegion(badPaths, FillRule::NonZero, Options(), &rep), rep); break;
    case 1: refused(makeRegion(R.paths(), FillRule::NonZero, badOpt, &rep), rep); break;
    case 2: refused(boolean(BoolOp::Union, badPaths, R.paths(), FillRule::NonZero, Options(), &rep), rep); break;
    case 3: refused(offset(R, badNumber(r), OffsetOptions(), &rep), rep); break;
    case 4: refused(offsetOpen(badPaths, 1.0, OffsetOptions(), &rep), rep); break;
    case 5: refused(sweep(R, Path(bad), Options(), &rep), rep); break;
    case 6: refused(simplify(R, badNumber(r), Bias::Either, Options(), &rep), rep); break;
    case 7: {
        const SideOffset so = offsetSide(genOpen({P(0, 0), P(badNumber(r), 1)}), 1.0, OffsetOptions(), &rep);
        if (!so.pieces.empty() || so.status != Status::InvalidInput)
            ++faults;
        break;
    }
    case 8:
        if (area(bad) != 0.0 || length(bad) != 0.0 || !bounds(bad).empty() || locate(R, P(NAN, 0), 0.0) != Location::Outside ||
            nearest(bad, P(0, 0)).path != -1 || !clipOpen(badPaths, R).empty() || !fitArcs(std::vector<Point>{P(0, 0), P(badNumber(r), 1)}, false, 1.0).v.empty())
            ++faults;
        break;
    default:
        if (!flatten(bad, 0.1).empty() || !simplify(bad, 0.1).v.empty() || !tidy(bad, 0.1, 0.01).v.empty() ||
            windingNumber(badPaths, P(0, 0)) != 0 || !levelIntervalsY(R, NAN).empty())
            ++faults;
        break;
    }
    GUARANTEE("Z21.7 input outside the domain not refused", static_cast<double>(faults), 0.0);
}

// ---- Z22: the rest of the public API.

// tolerance and minTolerance by the formula of options.h, computed here on its own.
void toleranceRef(const Box& b, double& tol, double& minTol, bool& nearPow2)
{
    nearPow2 = false;
    tol = minTol = 0.0;
    if (b.empty() || !(b.xmax > b.xmin || b.ymax > b.ymin))
        return;
    const long double dx = static_cast<long double>(b.xmax) - b.xmin, dy = static_cast<long double>(b.ymax) - b.ymin;
    const long double h = std::sqrt(dx * dx + dy * dy) / 2;
    int e = 0;
    const long double f = std::frexp(h, &e);   // h = f 2^e, f in [0.5, 1)
    const double M = f == 0.5L ? std::ldexp(1.0, e - 1) : std::ldexp(1.0, e);
    nearPow2 = std::fabs(f - 0.5L) < 1e-15L || std::fabs(f - 1.0L) < 1e-15L;
    const double X = std::max(std::max(std::fabs(b.xmin), std::fabs(b.xmax)), std::max(std::fabs(b.ymin), std::fabs(b.ymax)));
    const double ulpX = X > 0 ? std::ldexp(1.0, std::ilogb(X) - 52) : 0.0;
    tol = std::max(std::max(std::ldexp(M, -32), 32.0 * ulpX), std::ldexp(1.0, -1018));
    minTol = std::max(std::max(std::ldexp(M, -36), 32.0 * ulpX), std::ldexp(1.0, -1022));
}

// A region with a tree of depth up to 3: a pocket outline with holes, an island in a hole and a
// hole in that island, and an outer loop beside it.
Paths nestedLoops(Rng& r, const Scene& sc)
{
    const double s = sc.s;
    const Point c = sc.c;
    Paths out;
    out.push_back(genRoundedRect(c, s, 0.7 * s, r.uniform(0.05, 0.3) * s));
    out.push_back(reversedCopy(genCircle(P(c.x - 0.45 * s, c.y), 0.35 * s)));          // hole
    out.push_back(genRoundedRect(P(c.x - 0.45 * s, c.y), 0.2 * s, 0.15 * s, 0.05 * s));  // island in it
    if (r.coin(0.5))
        out.push_back(reversedCopy(genCircle(P(c.x - 0.45 * s, c.y), 0.06 * s)));       // hole in the island
    out.push_back(reversedCopy(genSlot(P(c.x + 0.5 * s, c.y + 0.1 * s), 0.3 * s, 0.15 * s)));   // second hole
    if (r.coin(0.5))
        out.push_back(genCircle(P(c.x + 2.5 * s, c.y), 0.4 * s));   // a second outer loop
    for (Path& p : out)
        p = perturbLoop(r, p);
    return out;
}

void zRest(Rng& r, const Scene& sc, long k)
{
    const double s = sc.s;
    const Point c = sc.c;
    // -- Locator(Paths), nearest and distance of one path.
    Paths ps;
    const int n = r.range(1, 4);
    for (int i = 0; i < n; ++i)
        ps.push_back(r.coin(0.6) ? genOpenPathIn(r, sc) : genLoops(r, sc)[0]);
    long lfaults = 0;
    double worstDist = 0.0;
    double eps = 0.0;
    // Each term of Z22.2 over its bound is printed with what it measured.
    auto term = [&](const char* what, double v, Point q) {
        if (!(v <= 1.0 / 16.0))
            std::printf("case %ld Z22.2: %s %.17g eps at (%.17g, %.17g)\n", k, what, v, q.x, q.y);
        worstDist = worseOf(worstDist, v);   // a NaN term is kept, and fails
    };
    {
        const Box b = bounds(ps);
        eps = tolerance(b);
        // The eps of the work: that of the paths' box, or, where the paths have no
        // extent (every one a single point: tolerance() is 0 for a box of one point, options.h),
        // that of the box of the paths and the other operand, the query point or path.
        auto workEps = [&](const Box& other) {
            if (eps > 0)
                return eps;
            Box w = b;
            w.xmin = std::min(w.xmin, other.xmin);
            w.ymin = std::min(w.ymin, other.ymin);
            w.xmax = std::max(w.xmax, other.xmax);
            w.ymax = std::max(w.ymax, other.ymax);
            return tolerance(w);
        };
        const Locator loc(ps);
        for (int i = 0; i < 24; ++i) {
            const Point q = P(r.uniform(b.xmin - 0.2 * s, b.xmax + 0.2 * s), r.uniform(b.ymin - 0.2 * s, b.ymax + 0.2 * s));
            Box qb;
            qb.xmin = qb.xmax = q.x;
            qb.ymin = qb.ymax = q.y;
            const double e = workEps(qb);
            long double best = INFINITY;
            std::vector<long double> dp;
            for (const Path& p : ps) {
                const long double d = refDistance(p, q);
                dp.push_back(d);
                best = std::min(best, d);
                // nearest and distance of one path
                const Nearest np = nearest(p, q);
                term("|nearest(path).distance - ref|", inUnits(static_cast<double>(std::fabs(np.distance - d)), e), q);
                term("|distance(path, q) - ref|", inUnits(static_cast<double>(std::fabs(distance(p, q) - d)), e), q);
                term("nearest(path).point off the path", inUnits(static_cast<double>(refDistance(p, np.point)), e), q);
                // (a path of one point: segment 0, the point)
                if (np.path != 0 || np.seg < 0 ||
                    static_cast<std::size_t>(np.seg) >= std::max<std::size_t>(1, refSegmentCount(p)))
                    ++lfaults;
            }
            const Nearest ln = loc.nearest(q);
            term("|Locator::nearest.distance - ref|", inUnits(static_cast<double>(std::fabs(ln.distance - best)), e), q);
            if (ln.path < 0 || ln.path >= n)
                ++lfaults;
            else
                term("Locator::nearest.point off its path",
                     inUnits(static_cast<double>(refDistance(ps[static_cast<std::size_t>(ln.path)], ln.point)), e), q);
            // a cutoff under the distance: nothing found
            if (best > 4.0L * e && loc.nearest(q, static_cast<double>(best) * 0.5).path != -1)
                ++lfaults;
            const double radius = static_cast<double>(best) + r.uniform(0.0, 0.5) * s;
            const std::vector<int> within = loc.pathsWithin(q, radius);
            for (int j = 0; j < n; ++j) {
                const bool listed = std::find(within.begin(), within.end(), j) != within.end();
                const long double d = dp[static_cast<std::size_t>(j)];
                if ((d < radius - e && !listed) || (d > radius + e && listed))
                    ++lfaults;
            }
        }
        // Locator::distance(Path) against distance(path, path) of each path
        const Path a = genOpenPathIn(r, sc);
        double want = INFINITY;
        for (const Path& p : ps)
            want = std::min(want, distance(a, p));
        {
            const double got = loc.distance(a);
            const double e = workEps(bounds(a));
            term("|Locator::distance(path) - min distance(path, path)|", inUnits(std::fabs(got - want), e), a.v[0].p);
            if (!(inUnits(std::fabs(got - want), e) <= 1.0 / 16.0))
                std::printf("case %ld Z22.2: Locator::distance(path) %.17g, distance(path, path) %.17g\n", k, got, want);
        }
    }
    GUARANTEE("Z22.1 Locator(paths), nearest and distance of a path: faults", static_cast<double>(lfaults), 0.0);
    GUARANTEE("Z22.2 Locator(paths), nearest and distance of a path: error (eps)", worstDist, 1.0 / 16.0);

    // -- The region tree: children, outerContours, component, subtree; locate of one contour;
    //    Locator(Region)::distance; flatten of a region.
    Region R;
    if (!regionOf(nestedLoops(r, sc), R, k))
        return;
    const double re = R.tolerance();
    const Box rb = R.bounds();
    long treeFaults = 0, wrong = 0;
    const int m = static_cast<int>(R.size());
    std::vector<int> outers;
    for (int i = 0; i < m; ++i) {
        const Contour& ci = R[static_cast<std::size_t>(i)];
        // children: the contours one deeper whose loop lies inside this one (ray cast)
        std::vector<int> want;
        for (int j = 0; j < m; ++j) {
            const Contour& cj = R[static_cast<std::size_t>(j)];
            if (cj.depth == ci.depth + 1 && refWinding(ci.path, cj.path.v[0].p) != 0) {
                bool deeper = false;   // not inside another loop of depth ci.depth + 1 between them
                for (int t = 0; t < m; ++t)
                    if (t != j && R[static_cast<std::size_t>(t)].depth == ci.depth + 1 &&
                        refWinding(R[static_cast<std::size_t>(t)].path, cj.path.v[0].p) != 0)
                        deeper = true;
                if (!deeper)
                    want.push_back(j);
            }
        }
        if (R.children(i) != want)
            ++treeFaults;
        if (refArea(ci.path) > 0)
            outers.push_back(i);
        // locate of the contour on its own, against its ray cast
        for (int t = 0; t < 6; ++t) {
            const Point q = P(r.uniform(ci.bounds.xmin - 0.1 * s, ci.bounds.xmax + 0.1 * s),
                              r.uniform(ci.bounds.ymin - 0.1 * s, ci.bounds.ymax + 0.1 * s));
            const long double d = refDistance(ci.path, q);
            const double tol = r.coin(0.5) ? 0.0 : 2.0 * re;
            const Location got = locate(ci, q, tol);
            if (d > tol + re) {
                if (got != (refWinding(ci.path, q) != 0 ? Location::Inside : Location::Outside))
                    ++wrong;
            } else if (d < tol - re && got != Location::OnBoundary) {
                ++wrong;
            }
        }
    }
    if (R.outerContours() != outers)
        ++treeFaults;
    // component and subtree: membership against the ray cast on the loops they should hold
    auto members = [&](const Region& X, const Paths& want, const char* id) {
        structure(id, X, re);
        const Paths got = X.paths();
        for (int t = 0; t < 30; ++t) {
            const Point q = P(r.uniform(rb.xmin, rb.xmax), r.uniform(rb.ymin, rb.ymax));
            if (refDistance(want, q) <= 4.0L * re)
                continue;
            const bool in = !want.empty() && refWinding(want, q) != 0;
            const bool g = !got.empty() && refWinding(got, q) != 0;
            if (in != g)
                ++wrong;
        }
        if (std::fabs(static_cast<double>(std::fabs(refArea(want)) - std::fabs(X.area()))) > 1e-12 * s * s)
            ++treeFaults;
    };
    for (int o : outers) {
        Paths want(1, R[static_cast<std::size_t>(o)].path);
        for (int j = 0; j < m; ++j)
            if (R[static_cast<std::size_t>(j)].parent == o)
                want.push_back(R[static_cast<std::size_t>(j)].path);
        members(R.component(o), want, "Z22.5 component and subtree P4 faults");
    }
    const int root = r.range(0, m - 1);
    {
        Paths want;
        for (int j = 0; j < m; ++j) {
            bool under = false;
            for (int a = j; a >= 0; a = R[static_cast<std::size_t>(a)].parent)
                under = under || a == root;
            if (under)
                want.push_back(R[static_cast<std::size_t>(j)].path);
        }
        const Region st = R.subtree(root);
        members(st, want, "Z22.5 component and subtree P4 faults");
        if (st.size() != want.size())
            ++treeFaults;
    }
    if (!R.component(-1).empty() || !R.subtree(m).empty())
        ++treeFaults;
    for (int i = 0; i < m; ++i)   // the component of a hole is empty
        if (R[static_cast<std::size_t>(i)].isHole() && !R.component(i).empty())
            ++treeFaults;
    GUARANTEE("Z22.3 region tree (children, outerContours, component, subtree) faults", static_cast<double>(treeFaults), 0.0);
    GUARANTEE("Z22.4 component, subtree and locate(contour) wrong points", static_cast<double>(wrong), 0.0);
    {
        const Locator lr(R);
        const Path a = genOpenPathIn(r, sc);
        double want = INFINITY;
        for (const Contour& cc : R.contours())
            want = std::min(want, distance(a, cc.path));
        GUARANTEE("Z22.6 Locator(region)::distance against distance(path, loop) (eps)", std::fabs(lr.distance(a) - want) / re,
                  1.0 / 16.0);
        const double ct = s * std::pow(10.0, r.uniform(-5.0, -2.0));
        const ChordSide side = static_cast<ChordSide>(r.range(0, 2));
        const std::vector<std::vector<Point>> fr = flatten(R, ct, side);
        bool same = fr.size() == R.size();
        for (std::size_t i = 0; same && i < R.size(); ++i) {
            const std::vector<Point> fp = flatten(R[i].path, ct, side);
            same = fp.size() == fr[i].size();
            for (std::size_t j = 0; same && j < fp.size(); ++j)
                same = boolcheck::sameBitsD(fp[j].x, fr[i][j].x) && boolcheck::sameBitsD(fp[j].y, fr[i][j].y);
        }
        GUARANTEE("Z22.7 flatten(region) differs from flatten of its loops", same ? 0.0 : 1.0, 0.0);
    }

    // -- isCircle and isConvex on shapes of known answer.
    long shapeFaults = 0;
    double worstCircle = 0.0;
    {
        const double rr = r.uniform(0.2, 1.0) * s;
        Path circ = genCircle(c, rr);
        if (r.coin(0.5))
            circ = splitArcs(circ, r.uniform(0.3, 1.5));   // more arcs of the same circle
        if (r.coin(0.5))
            circ = rotatedStart(circ, static_cast<std::size_t>(r.range(0, static_cast<int>(circ.v.size()) - 1)));
        if (r.coin(0.3))
            circ = reversedCopy(circ);
        Point cc;
        double crad = 0.0;
        const double ce = tolerance(bounds(circ));
        if (!isCircle(circ, &cc, &crad))
            ++shapeFaults;
        else
            worstCircle = worseOf(worstCircle, std::max(std::hypot(cc.x - c.x, cc.y - c.y), std::fabs(crad - rr)) / ce);
        if (!isConvex(circ))
            ++shapeFaults;
        // convex, not circles
        const Path convex[4] = {genRect(c.x - s, c.y - 0.5 * s, c.x + s, c.y + 0.5 * s),
                                genRoundedRect(c, s, 0.6 * s, r.uniform(0.05, 0.5) * s), genSlot(c, s, r.uniform(0.2, 0.6) * s),
                                genDShape(c, s, r.uniform(-0.6, 0.6) * s)};
        for (Path p : convex) {
            p = perturbLoop(r, p);
            if (r.coin(0.3))
                p = reversedCopy(p);
            if (!isConvex(p) || isCircle(p))
                ++shapeFaults;
        }
        // not convex: an L, a star, a rectangle with one side bulging inwards
        const double u = s;
        Path ell = genPolygon({P(c.x, c.y), P(c.x + 2 * u, c.y), P(c.x + 2 * u, c.y + u), P(c.x + u, c.y + u),
                               P(c.x + u, c.y + 2 * u), P(c.x, c.y + 2 * u)});
        std::vector<Point> star;
        const int tips = r.range(4, 8);
        for (int i = 0; i < 2 * tips; ++i) {
            const double ang = kPi * i / tips;
            const double rad = (i % 2 ? 0.5 : 1.0) * u;
            star.push_back(P(c.x + rad * std::cos(ang), c.y + rad * std::sin(ang)));
        }
        Path dent = genRect(c.x - u, c.y - u, c.x + u, c.y + u);
        dent.v[2].bulge = -r.uniform(0.1, 0.9);   // the top side, from (xmax, ymax) to (xmin, ymax)
        for (Path p : {ell, genPolygon(star), dent}) {
            p = perturbLoop(r, p);
            if (r.coin(0.3))
                p = reversedCopy(p);
            if (isConvex(p) || isCircle(p))
                ++shapeFaults;
        }
    }
    GUARANTEE("Z22.8 isCircle and isConvex wrong on shapes of known answer", static_cast<double>(shapeFaults), 0.0);
    GUARANTEE("Z22.9 isCircle centre and radius error (eps)", worstCircle, 1.0);

    // -- longestSegment, orientedCounterClockwise.
    long measureFaults = 0;
    {
        const Path p = r.coin(0.5) ? genLoops(r, sc)[0] : genOpenPathIn(r, sc);
        const std::size_t sc0 = refSegmentCount(p);
        if (sc0 > 0) {
            std::vector<long double> len(sc0);
            long double best = 0, bestLine = 0;
            for (std::size_t i = 0; i < sc0; ++i) {
                Path one = genOpen({p.v[i].p, p.v[(i + 1) % p.v.size()].p});
                one.v[0].bulge = p.v[i].bulge;
                len[i] = refLength(one);
                best = std::max(best, len[i]);
                if (p.v[i].bulge == 0.0)
                    bestLine = std::max(bestLine, len[i]);
            }
            const long double slack = 1e-12L * best;
            const std::size_t any = longestSegment(p, false);
            if (any >= sc0 || len[any] < best - slack)
                ++measureFaults;
            const std::size_t line = longestSegment(p, true);
            if (bestLine > 0 ? (line >= sc0 || p.v[line].bulge != 0.0 || len[line] < bestLine - slack)
                             : (line >= sc0 || len[line] < best - slack))
                ++measureFaults;
        }
        if (p.closed) {
            const Path q = r.coin(0.5) ? reversedCopy(p) : p;
            const Path o = orientedCounterClockwise(q);
            const long double A = refArea(q);
            if (!(refArea(o) > 0) || std::fabs(std::fabs(refArea(o)) - std::fabs(A)) > 1e-12L * std::fabs(A) ||
                o.v.size() != q.v.size())
                ++measureFaults;
            if (A > 0 && !(o.v.size() == q.v.size() && std::equal(o.v.begin(), o.v.end(), q.v.begin(), [](const Vertex& x, const Vertex& y) {
                    return x.p.x == y.p.x && x.p.y == y.p.y && x.bulge == y.bulge;
                })))
                ++measureFaults;
        }
    }
    GUARANTEE("Z22.10 longestSegment and orientedCounterClockwise faults", static_cast<double>(measureFaults), 0.0);

    // -- Path::arcTo against the centre form.
    double worstArc = 0.0;
    long arcFaults = 0;
    {
        const Point ctr = P(c.x + r.uniform(-1, 1) * s, c.y + r.uniform(-1, 1) * s);
        const double rad = r.uniform(0.05, 1.0) * s;
        const double a0 = r.uniform(0.0, 2.0 * kPi);
        const double sw = r.coin(0.15) ? 0.0 : r.uniform(0.05, 2.0 * kPi - 0.05);
        const bool cw = r.coin(0.5);
        const double a1 = cw ? a0 - sw : a0 + sw;
        const Point st = P(ctr.x + rad * std::cos(a0), ctr.y + rad * std::sin(a0));
        const Point en = sw == 0.0 ? st : P(ctr.x + rad * std::cos(a1), ctr.y + rad * std::sin(a1));
        double mismatch = -1.0;
        Path p;
        p.moveTo(st).arcTo(en, ctr, cw, Tag(), &mismatch);
        const double want = std::fabs(std::hypot(st.x - ctr.x, st.y - ctr.y) - std::hypot(en.x - ctr.x, en.y - ctr.y));
        if (!(std::fabs(mismatch - want) <= 1e-14 * s))
            ++arcFaults;
        const std::size_t segs = refSegmentCount(p);
        if (sw == 0.0 ? segs != 2 : segs < 1)
            ++arcFaults;
        if (p.v.empty() || p.v.back().p.x != en.x || p.v.back().p.y != en.y)
            ++arcFaults;
        const double full = sw == 0.0 ? 2.0 * kPi : sw;
        worstArc = worseOf(worstArc, std::fabs(static_cast<double>(refLength(p)) - rad * full) / (1e-9 * s));
        for (std::size_t i = 0; i < segs; ++i) {
            ArcInfo ai;
            if (!arcOf(p, i, ai) || (ai.sweep < 0) != cw) {
                ++arcFaults;
                continue;
            }
            worstArc = worseOf(worstArc, std::hypot(ai.centre.x - ctr.x, ai.centre.y - ctr.y) / (1e-9 * s));
            worstArc = worseOf(worstArc, std::fabs(ai.radius - rad) / (1e-9 * s));
        }
    }
    GUARANTEE("Z22.11 arcTo direction, end and segment count faults", static_cast<double>(arcFaults), 0.0);
    GUARANTEE("Z22.12 arcTo centre, radius and length error / 1e-9 s", worstArc, 1.0);

    // -- inDomain, tolerance and minTolerance.
    long domainFaults = 0;
    {
        const Paths good = R.paths();
        Options opt;
        if (!inDomain(c) || !inDomain(good[0]) || !inDomain(good) || !inDomain(R) || !inDomain(opt))
            ++domainFaults;
        opt.eps = re;
        if (!inDomain(opt))
            ++domainFaults;
        Path bad = good[0];
        (r.coin(0.5) ? bad.v[0].p.x : bad.v[0].p.y) = badNumber(r);
        Paths badSet = good;
        badSet.push_back(bad);
        Options badOpt;
        badOpt.eps = r.coin(0.5) ? -re : badNumber(r);
        if (inDomain(bad.v[0].p) || inDomain(bad) || inDomain(badSet) || inDomain(badOpt))
            ++domainFaults;
        // The decision of inDomain is the one of the operations.
        Report rep;
        const Region X = makeRegion(badSet, FillRule::NonZero, Options(), &rep);
        if (rep.status != Status::InvalidInput || !X.empty())
            ++domainFaults;
    }
    GUARANTEE("Z22.13 inDomain wrong", static_cast<double>(domainFaults), 0.0);
    long tolFaults = 0;
    for (const Box& b : {rb, bounds(ps), bounds(genOpenPathIn(r, sc))}) {
        double tol, minTol;
        bool nearPow2;
        toleranceRef(b, tol, minTol, nearPow2);
        if (nearPow2)
            continue;
        if (!boolcheck::sameBitsD(tolerance(b), tol) || !boolcheck::sameBitsD(minTolerance(b), minTol))
            ++tolFaults;
    }
    Box none;
    if (tolerance(none) != 0.0 || minTolerance(none) != 0.0)
        ++tolFaults;
    GUARANTEE("Z22.14 tolerance and minTolerance differ from the formula", static_cast<double>(tolFaults), 0.0);
}

void runCase(Rng& r, long k)
{
    const Scene sc = scene(r);
    const int op = static_cast<int>(k % kOps);
    const auto t0 = std::chrono::steady_clock::now();
    switch (op) {
    case 0: zMakeRegion(r, sc, k); break;
    case 1: zBoolean(r, sc, k); break;
    case 2: zBooleanPaths(r, sc, k); break;
    case 3: zUniteList(r, sc, k); break;
    case 4: zIntersectionArea(r, sc, k); break;
    case 5: zOffsetRound(r, sc, k); break;
    case 6: zOffsetMiter(r, sc, k); break;
    case 7: zOffsetRings(r, sc, k); break;
    case 8: zThicker(r, sc, k); break;
    case 9: zCoverage(r, sc, k); break;
    case 10: zOffsetOpen(r, sc, k); break;
    case 11: zOffsetSide(r, sc, k); break;
    case 12: zClip(r, sc, k); break;
    case 13: zLevels(r, sc, k); break;
    case 14: zBoundsInWindow(r, sc, k); break;
    case 15: zSweep(r, sc, k); break;
    case 16: zQueries(r, sc, k); break;
    case 17: zNest(r, sc, k); break;
    case 18: zMeasures(r, sc, k); break;
    case 19: zPolyline(r, sc, k); break;
    case 20: zTransformsInvalid(r, sc, k); break;
    default: zRest(r, sc, k); break;
    }
    ++g_opCases[op];
    g_opSeconds[op] += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 12, 3300);
    g_seed = args.seed;
    long first = 0, last = args.count;
    int group = 0;   // 0: every operation; n: only Zn (the cases k with k mod 22 == n - 1)
    std::vector<long> listed;   // "cases k1,k2,...": these cases only
    const char* usage = "usage: %s seed count [long k/n] [range a b] [group n] [cases k1,k2,...]\n"
                        "  long k/n:  cases k count / n .. (k + 1) count / n - 1\n"
                        "  range a b: cases a .. b - 1 (case k is the same case in every run of the seed)\n"
                        "  group n:   only the cases of Zn (k mod 22 == n - 1), 1 <= n <= 22\n"
                        "  cases k1,k2,...: only these cases (the regression list of the default suite)\n";
    for (int i = 3; i < argc; ++i) {
        bool ok = false;
        if (std::strcmp(argv[i], "long") == 0 && i + 1 < argc) {
            int part = 0, parts = 1;
            ok = std::sscanf(argv[++i], "%d/%d", &part, &parts) == 2 && parts > 0 && part >= 0 && part < parts;
            first = args.count * part / parts;
            last = args.count * (part + 1) / parts;
        } else if (std::strcmp(argv[i], "range") == 0 && i + 2 < argc) {
            ok = std::sscanf(argv[i + 1], "%ld", &first) == 1 && std::sscanf(argv[i + 2], "%ld", &last) == 1 && first >= 0 &&
                 first <= last;
            i += 2;
        } else if (std::strcmp(argv[i], "group") == 0 && i + 1 < argc) {
            const char* g = argv[++i];
            if (g[0] == 'Z' || g[0] == 'z')
                ++g;
            ok = std::sscanf(g, "%d", &group) == 1 && group >= 1 && group <= kOps;
        } else if (std::strcmp(argv[i], "cases") == 0 && i + 1 < argc) {
            const char* t = argv[++i];
            ok = *t != '\0';
            while (ok && *t != '\0') {
                char* end = nullptr;
                const long v = std::strtol(t, &end, 10);
                ok = end != t && v >= 0 && (*end == ',' || *end == '\0');
                if (ok)
                    listed.push_back(v);
                t = *end == ',' ? end + 1 : end;
            }
        }
        if (!ok) {
            std::printf(usage, argv[0]);
            return 2;
        }
    }
    if (!listed.empty())
        std::printf("d_fuzz: %zu listed cases, %s\n", listed.size(), c2Version());
    else if (group == 0)
        std::printf("d_fuzz: cases %ld to %ld, every public operation (Z1 to Z22) in turn, %s\n", first, last - 1,
                    c2Version());
    else
        std::printf("d_fuzz: the cases of %s among %ld to %ld, %s\n", kOpNames[group - 1], first, last - 1, c2Version());
    const Rng base(args.seed);
    const auto t0 = std::chrono::steady_clock::now();
    std::vector<long> failedCases;
    long run = 0;
    auto runOne = [&](long k) {
        Rng r = base.fork(static_cast<std::uint64_t>(k));
        // Every failure names its case; "d_fuzz seed 0 range k k+1" runs that case alone.
        char ctx[160];
        std::snprintf(ctx, sizeof ctx, "seed %llu case %ld, %s; rerun: d_fuzz %llu 0 range %ld %ld",
                      static_cast<unsigned long long>(g_seed), k, kOpNames[k % kOps],
                      static_cast<unsigned long long>(g_seed), k, k + 1);
        setContext(ctx);
        const long failuresBefore = state().failures;
        runCase(r, k);
        if (state().failures != failuresBefore)
            failedCases.push_back(k);
        ++run;
        if (run % 50000 == 0) {
            std::printf("  %ld cases, %.0f s\n", run,
                        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
            std::fflush(stdout);
        }
    };
    if (!listed.empty())
        for (long k : listed)
            runOne(k);
    else
        for (long k = first; k < last; ++k)
            if (group == 0 || k % kOps == group - 1)
                runOne(k);
    setContext("");
    if (!failedCases.empty()) {
        std::printf("failed cases (%zu):", failedCases.size());
        for (long k : failedCases)
            std::printf(" %ld", k);
        std::printf("\n");
    }
    for (int op = 0; op < kOps; ++op)
        std::printf("%-34s %7ld cases, %8.3f ms a case\n", kOpNames[op], g_opCases[op],
                    g_opCases[op] ? 1e3 * g_opSeconds[op] / static_cast<double>(g_opCases[op]) : 0.0);
    const double rate = g_policy.operations ? 1e5 * static_cast<double>(g_policy.retries) / static_cast<double>(g_policy.operations) : 0.0;
    std::printf("policy: %ld operations with a status; %ld not Ok at attempt 0 or with a tie, doubtful face or rejected "
                "edge (%.3g per 100,000, must be under 1), %ld Fallback, %ld InvalidInput on valid input\n",
                g_policy.operations, g_policy.retries, rate, g_policy.fallbacks, g_policy.invalid);
    GUARANTEE("Z0.1 policy Fallback results", static_cast<double>(g_policy.fallbacks), 0.0);
    GUARANTEE("Z0.2 policy InvalidInput on valid input", static_cast<double>(g_policy.invalid), 0.0);
    GUARANTEE("Z0.3 policy retries per 100,000", rate, 1.0);
    return finish();
}
