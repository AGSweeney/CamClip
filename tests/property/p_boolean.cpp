// CamClip v1. SPDX-License-Identifier: MIT
//
// Properties of the booleans (policy, G3).
// Seeded random cases; every case k draws from its own generator (Rng::fork(k)), so
// that a part of the run repeats exactly. Families of operands (regions from makeRegion of random
// loops, NonZero or EvenOdd):
//
//   F0  loops with holes and arcs, overlapping;
//   F1  star loops with arcs, shifted;
//   F2  B shares a stretch of A's outer loop bit for bit (shared and partly shared edges), closed
//       by random points;
//   F3  B touches A at a vertex of A (B's nearest vertex replaced by it);
//   F4  identical operands: B is A's loops again, reversed or started elsewhere (the same set);
//   F5  B inside a hole of A (touching nothing, or with one vertex on the hole);
//   F6  circles and rounded rectangles (arcs everywhere, tangencies by construction);
//   F7  crossing loops under EvenOdd (many small faces).
//
// For each case the four operations are run; then
//
//   P1  area(A + B) + area(A * B) = area(A) + area(B); area(A - B) = area(A) - area(A * B);
//       area(A xor B) = area(A + B) - area(A * B): within 8 eps times the perimeter of A and B.
//   P2  (one identity per case, in turn) A + A = A and A * A = A (xor area, and membership by P3
//       against the windings of A), A - A empty, intersectionArea(A - B, B) = 0,
//       (A - B) - C = A - (B + C) (xor area, and membership by P3 on both sides against A and not
//       B and not C), and B + A, B * A, B xor A against A + B, A * B, A xor B (xor area;
//       membership by P3 on both). The xor area is the library's own exclusiveOr (it welds within
//       eps and drops slivers): membership is the independent check.
//   P3  membership (G3): random points and points 8 eps beside the middle of every input and
//       output segment against the operation on the ray-cast windings of the inputs; beyond 4 eps
//       of the input never wrong; the worst input distance of a point classified wrong is
//       reported (bound 4 eps), and the result boundary's distance from the input (bound 4 eps).
//   P4  structure of every result (boolean_oracle.h; I1 exactly).
//   P5  metamorphic (one transformation per case, in turn): translate by (1e3, -7e2), rotate by
//       0.3 rad, mirror, scale by 2^k (bit for bit), scale by 3, rotate the start vertex of each
//       input loop, split one input segment in two, shuffle the input loops: the result of the
//       transformed operands against the transformed result by xor area (8 eps perimeter).
//   P6  (every 16th case) the kernel after the operation's noding, by brute force and the exact
//       drawing oracle: R1 (vertices more than eps / 2 apart), K1 planarity, R2 (K6: a vertex at
//       least eps / 4 - eps 2^-48 from every drawing not ending at it; every end vertex within
//       11/16 eps of its joint), the candidate pairs of the crossing pass equal all pairs of
//       pieces whose grown boxes meet.
//   P7  (families F1 and F0, one case in 64 each) operands with disjoint boxes give the loops of
//       both (of A alone in a difference), and no other loop,
//       bit for bit; a loop of which one segment is cut by a small square keeps every other
//       segment bit for bit.
//   P9  (one case in 16) far from the origin: the case's operands moved
//       by (1.37, -0.71) 2^40 times their size 10, where the inputs sit on a grid of eps / 32
//       and the output is placed with an error of up to 0.044 eps: the four operations, P4 at
//       the reported eps and P3 against the moved inputs, under the same policy.
//   P8  the second labeller compares its ray-sum label at every vertex with the propagated one
//       (setSecondLabellerCheckForTest): 0 differences.
//   Policy: every operation Ok, attempt 0, no fan tie; a case that is not is written to
//   tests/data/cases as a .ccl file and counted; the count must stay under 1 in 100,000; no
//   Fallback ever.
//
// Arguments: seed, cases, and optionally "long k/n": cases k * count / n .. (k + 1) * count / n
// of the long gate (the boolean gate runs 100,000 in eight parts).

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "arr/topology.h"
#include "../unit/boolean_oracle.h"
#include "../unit/drawing_oracle.h"
#include "camclip/boolean.h"
#include "camclip/measure.h"
#include "ccl.h"
#include "check.h"
#include "gen.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;
using namespace boolcheck;

namespace {

const BoolOp kOps[4] = {BoolOp::Union, BoolOp::Intersection, BoolOp::Difference, BoolOp::Xor};

struct Totals {
    long cases = 0, operations = 0, retries = 0, fallbacks = 0, ties = 0;
    long p2 = 0, p5 = 0, p6 = 0, p7 = 0, p7segments = 0, p9 = 0;
    long long p8vertices = 0, p8diffs = 0;
    long bypassed = 0;
    double p1 = 0.0, p2x = 0.0, p5x = 0.0;
} g;

P4Counts g4;
double g_time[4] = {0, 0, 0, 0};   // seconds: the four operations, P4, P3, P6
G3Stats g3s;
std::uint64_t g_seed = 0;
double g_largestEnd = 0.0;   // P6: the largest end vertex to joint distance, in eps (approximately; the exact check is endDefects)
int g_points = 24;

const char* cclOpName(BoolOp o)
{
    switch (o) {
    case BoolOp::Union: return "union";
    case BoolOp::Intersection: return "intersection";
    case BoolOp::Difference: return "difference";
    case BoolOp::Xor: return "xor";
    }
    return "?";
}

void writeCase(const Region& A, const Region& B, BoolOp o, long k, const Report& rep)
{
    CclCase c;
    c.op = "boolean";
    c.set("op", cclOpName(o));
    c.comments.push_back("p_boolean seed " + std::to_string(g_seed) + " case " + std::to_string(k) + ": status " +
                         cclStatusName(rep.status) + " attempt " + std::to_string(rep.attempt) + " fan ties " +
                         std::to_string(rep.fanTies));
    c.add(A.paths(), 0);
    c.add(B.paths(), 1);
    const std::string name = cclCaseDir() + "/p_boolean_" + std::to_string(g_seed) + "_" + std::to_string(k) + "_" +
                             cclOpName(o) + ".ccl";
    std::string err;
    writeCclFile(name, c, &err);
    std::printf("case %ld %s: status %s attempt %d ties %d, written to %s\n", k, cclOpName(o), cclStatusName(rep.status), rep.attempt,
                rep.fanTies, name.c_str());
}

// The policy on one operation's report.
void policy(const Region& A, const Region& B, BoolOp o, long k, const Report& rep)
{
    ++g.operations;
    g.bypassed += rep.bypassedContours;
    if (rep.status == Status::Fallback)
        ++g.fallbacks;
    if (rep.fanTies)
        ++g.ties;
    if (rep.status != Status::Ok || rep.attempt != 0 || rep.fanTies != 0) {
        ++g.retries;
        writeCase(A, B, o, k, rep);
    }
    const long long secondChecked = detail::lastTopologyStats().secondChecked;
    const long long secondDiffs = detail::lastTopologyStats().secondDiffs;
    g.p8vertices += secondChecked;
    g.p8diffs += secondDiffs;
}

Region runOp(BoolOp o, const Region& A, const Region& B, long k, Report* out = nullptr)
{
    Report rep;
    const Region R = boolean(o, A, B, Options(), &rep);
    policy(A, B, o, k, rep);
    if (out)
        *out = rep;
    return R;
}

double xorArea(const Region& X, const Region& Y, double& eps)
{
    Report rep;
    const Region Z = exclusiveOr(X, Y, Options(), &rep);
    eps = rep.eps;
    return Z.area();
}

// ---- Operands.

Path starAt(Rng& rng, Point c, double r0, double r1)
{
    return randomStarLoop(rng, 5 + rng.range(0, 15), c, r0, r1, 0.4);
}

void operands(Rng& rng, int family, Paths& a, Paths& b, FillRule& ra, FillRule& rb)
{
    ra = rng.coin() ? FillRule::NonZero : FillRule::EvenOdd;
    rb = rng.coin() ? FillRule::NonZero : FillRule::EvenOdd;
    a.clear();
    b.clear();
    switch (family) {
    case 0:
        a = randomLoopWithHoles(rng, 6 + rng.range(0, 20), Point{5, 5}, 2.0, 5.0, 0.4, 3);
        b = randomLoopWithHoles(rng, 6 + rng.range(0, 20), Point{5 + rng.uniform(-3, 3), 5 + rng.uniform(-3, 3)}, 1.5, 4.0, 0.4, 3);
        break;
    case 1:
        a.push_back(starAt(rng, Point{5, 5}, 2.0, 5.0));
        b.push_back(starAt(rng, Point{5 + rng.uniform(-4, 4), 5 + rng.uniform(-4, 4)}, 1.0, 4.0));
        break;
    case 2: {
        a = randomLoopWithHoles(rng, 8 + rng.range(0, 16), Point{5, 5}, 2.0, 5.0, 0.4, 2);
        const Path& L = a[0];
        const std::size_t n = L.v.size();
        const std::size_t i = static_cast<std::size_t>(rng.range(0, static_cast<int>(n) - 1));
        const std::size_t m = static_cast<std::size_t>(rng.range(1, std::min(5, static_cast<int>(n) - 2)));
        Path p;
        p.closed = true;
        for (std::size_t j = 0; j <= m; ++j) {
            camclip::Vertex v = L.v[(i + j) % n];
            if (j == m)
                v.bulge = 0.0;
            p.v.push_back(v);
        }
        // Closed outside (or inside) A by random points about the far side.
        const int extra = 1 + rng.range(0, 3);
        const double side = rng.coin() ? 1.0 : -0.6;
        const Point s = L.v[i].p, e = L.v[(i + m) % n].p;
        for (int q = 0; q < extra; ++q) {
            const double t = 1.0 - (q + 1.0) / (extra + 1.0);
            const Point mid{s.x + t * (e.x - s.x), s.y + t * (e.y - s.y)};
            const Point out{mid.x + side * (mid.x - 5.0) * rng.uniform(0.2, 0.8), mid.y + side * (mid.y - 5.0) * rng.uniform(0.2, 0.8)};
            camclip::Vertex v;
            v.p = out;
            p.v.push_back(v);
        }
        b.push_back(p);
        break;
    }
    case 3: {
        a.push_back(starAt(rng, Point{5, 5}, 2.0, 4.0));
        const Point v = a[0].v[static_cast<std::size_t>(rng.range(0, static_cast<int>(a[0].v.size()) - 1))].p;
        const Point c{v.x + (v.x - 5.0) * 0.6, v.y + (v.y - 5.0) * 0.6};
        Path q = starAt(rng, c, 1.0, 2.5);
        std::size_t best = 0;
        double bd = INFINITY;
        for (std::size_t j = 0; j < q.v.size(); ++j) {
            const double d = std::hypot(q.v[j].p.x - v.x, q.v[j].p.y - v.y);
            if (d < bd) {
                bd = d;
                best = j;
            }
        }
        q.v[best].p = v;
        q.v[best].bulge = 0.0;
        q.v[(best + q.v.size() - 1) % q.v.size()].bulge = 0.0;
        b.push_back(q);
        break;
    }
    case 4: {
        a = randomLoopWithHoles(rng, 6 + rng.range(0, 20), Point{5, 5}, 2.0, 5.0, 0.4, 3);
        for (const Path& p : a)
            b.push_back(rng.coin() ? rotatedStart(p, static_cast<std::size_t>(rng.range(0, static_cast<int>(p.v.size()) - 1))) : p);
        rb = ra;
        break;
    }
    case 5: {
        a = randomLoopWithHoles(rng, 6 + rng.range(0, 20), Point{5, 5}, 2.0, 5.0, 0.4, 3);
        if (a.size() > 1) {
            const Path& h = a[1];
            const Box hb = bounds(h);
            const Point c{0.5 * (hb.xmin + hb.xmax), 0.5 * (hb.ymin + hb.ymax)};
            const double r = 0.25 * std::min(hb.xmax - hb.xmin, hb.ymax - hb.ymin);
            b.push_back(randomStarLoop(rng, 4 + rng.range(0, 6), c, 0.3 * r, r, 0.3));
            if (rng.coin()) {
                // One vertex on the hole: B's nearest vertex moved to a vertex of the hole.
                const Point v = h.v[0].p;
                Path& q = b[0];
                std::size_t best = 0;
                double bd = INFINITY;
                for (std::size_t j = 0; j < q.v.size(); ++j) {
                    const double d = std::hypot(q.v[j].p.x - v.x, q.v[j].p.y - v.y);
                    if (d < bd) {
                        bd = d;
                        best = j;
                    }
                }
                q.v[best].p = v;
                q.v[best].bulge = 0.0;
                q.v[(best + q.v.size() - 1) % q.v.size()].bulge = 0.0;
            }
        } else {
            b.push_back(starAt(rng, Point{5, 5}, 0.5, 1.0));
        }
        break;
    }
    case 6: {
        const int na = 1 + rng.range(0, 2), nb = 1 + rng.range(0, 2);
        for (int i = 0; i < na; ++i)
            a.push_back(rng.coin() ? genCircle(Point{rng.uniform(2, 8), rng.uniform(2, 8)}, rng.uniform(0.5, 3))
                                   : genRoundedRect(Point{rng.uniform(2, 8), rng.uniform(2, 8)}, 2.0, 1.0, rng.uniform(0.1, 1.0)));
        for (int i = 0; i < nb; ++i)
            b.push_back(rng.coin() ? genCircle(Point{rng.uniform(2, 8), rng.uniform(2, 8)}, rng.uniform(0.5, 3))
                                   : genRoundedRect(Point{rng.uniform(2, 8), rng.uniform(2, 8)}, 1.5, 1.5, rng.uniform(0.1, 1.5)));
        break;
    }
    default:
        a.push_back(randomCrossingLoop(rng, 5 + rng.range(0, 10), Box{0, 0, 10, 10}, 0.3));
        b.push_back(randomCrossingLoop(rng, 5 + rng.range(0, 10), Box{0, 0, 10, 10}, 0.3));
        ra = rb = FillRule::EvenOdd;
        break;
    }
}

// ---- P5.

Paths transformPaths(const Paths& ps, int kind, Rng& rng, Transform& T, bool& setLike)
{
    Paths out;
    setLike = true;
    switch (kind) {
    case 0: T = Transform::translate(1e3, -7e2); break;
    case 1: T = Transform::rotate(0.3); break;
    case 2: T = Transform::mirrorX(); break;
    case 3: T = Transform::scale(std::ldexp(1.0, 17)); setLike = false; break;
    case 4: T = Transform::scale(3.0); break;
    default: T = Transform(); break;
    }
    if (kind <= 4) {
        for (const Path& p : ps)
            out.push_back(transformed(p, T));
        return out;
    }
    out = ps;
    if (kind == 5) {
        for (Path& p : out)
            p = rotatedStart(p, static_cast<std::size_t>(rng.range(0, static_cast<int>(p.v.size()) - 1)));
    } else if (kind == 6) {
        Path& p = out[static_cast<std::size_t>(rng.range(0, static_cast<int>(out.size()) - 1))];
        const std::size_t i = static_cast<std::size_t>(rng.range(0, static_cast<int>(p.v.size()) - 1));
        const std::vector<Path> halves = splitAt(rotateStart(p, i), 0.5 * length(Path{std::vector<camclip::Vertex>{p.v[i], p.v[(i + 1) % p.v.size()]}, false}));
        // splitAt of the loop started at segment i: the first piece is half of segment i.
        Path q;
        q.closed = true;
        for (const Path& h : halves)
            for (std::size_t j = 0; j + 1 < h.v.size(); ++j)
                q.v.push_back(h.v[j]);
        if (q.v.size() >= 2)
            p = q;
    } else {
        for (std::size_t i = out.size(); i > 1; --i)
            std::swap(out[i - 1], out[static_cast<std::size_t>(rng.range(0, static_cast<int>(i) - 1))]);
    }
    return out;
}

// ---- P6.

void kernelInvariants(const std::string& what)
{
    const detail::Workspace& ws = detail::threadWorkspace();
    const double eps = ws.stats.eps;
    ++g.p6;
    // R1.
    long r1 = 0;
    const auto& V = ws.arr.vertex;
    for (std::size_t i = 0; i < V.size(); ++i)
        for (std::size_t j = i + 1; j < V.size(); ++j) {
            const long double dx = static_cast<long double>(V[i].p.x) - V[j].p.x, dy = static_cast<long double>(V[i].p.y) - V[j].p.y;
            if (!(dx * dx + dy * dy > static_cast<long double>(eps) * eps / 4))
                ++r1;
        }
    GUARANTEE("P6 R1 vertex pairs not more than eps / 2 apart", static_cast<double>(r1), 0.0);
    // Candidate pairs.
    std::vector<std::pair<std::int32_t, std::int32_t>> all;
    for (std::size_t i = 0; i < ws.xpiece.size(); ++i) {
        const Box bi = detail::BoxTree::grown(ws.xpiece[i].box, eps);
        for (std::size_t j = i + 1; j < ws.xpiece.size(); ++j)
            if (detail::BoxTree::meet(bi, detail::BoxTree::grown(ws.xpiece[j].box, eps)))
                all.emplace_back(static_cast<std::int32_t>(i), static_cast<std::int32_t>(j));
    }
    std::vector<std::pair<std::int32_t, std::int32_t>> got = ws.xpairs;
    std::sort(got.begin(), got.end());
    const bool pairsOk = got == all;
    CHECK_MSG(pairsOk, what + ": P6 candidate pairs differ from all pairs");
    GUARANTEE("P6 candidate pairs differing from all pairs", pairsOk ? 0.0 : 1.0, 0.0);
    // K1 and R2 by the exact drawing oracle.
    noracle::ODrawings d;
    noracle::buildDrawings(ws, d, 400000);
    if (!CHECK_MSG(d.built, what + ": the drawing oracle cannot read the drawings: " + d.why))
        return;
    const noracle::PlanarityResult p = noracle::planarityOf(d, d.prim.size() < 1500);
    const long k1 = p.meetings + p.selfMeetings + p.sharedJoints + p.joints + d.shapeDefects;
    GUARANTEE("P6 K1 planarity faults (exact)", static_cast<double>(k1), 0.0);
    CHECK_MSG(k1 == 0, what + ": P6 planarity " + p.example);
    const noracle::SeparationResult s = noracle::separation(ws, d);
    GUARANTEE("P6 R2 vertices closer than eps / 4 - eps 2^-48 to a drawing (exact)", static_cast<double>(s.violations), 0.0);
    GUARANTEE("P6 R2 end vertices farther than 11/16 eps from their joint (exact)", static_cast<double>(s.endDefects), 0.0);
    g_largestEnd = std::max(g_largestEnd, s.largestEnd);
    CHECK_MSG(s.violations == 0 && s.endDefects == 0, what + ": P6 separation " + s.example);
}

// ---- P7.

bool holdsSegment(const Region& R, Point a, Point b, double bulge)
{
    for (const Contour& C : R.contours()) {
        const std::size_t n = C.path.v.size();
        for (std::size_t i = 0; i < n; ++i) {
            const auto& v = C.path.v[i];
            const Point q = C.path.v[(i + 1) % n].p;
            if (v.p.x == a.x && v.p.y == a.y && q.x == b.x && q.y == b.y && sameBitsD(v.bulge, bulge))
                return true;
            if (v.p.x == b.x && v.p.y == b.y && q.x == a.x && q.y == a.y && sameBitsD(v.bulge, -bulge))
                return true;
        }
    }
    return false;
}

void passThrough(const Region& A, Rng& rng, long k)
{
    // Disjoint boxes: B far to the right.
    const Box ab = A.bounds();
    const Region B = makeRegion(Paths{genRect(ab.xmax + 1.0, ab.ymin, ab.xmax + 3.0, ab.ymin + 2.0)});
    for (BoolOp o : {BoolOp::Union, BoolOp::Difference, BoolOp::Xor}) {
        const Region R = runOp(o, A, B, k);
        // Every segment of A, and in a union and a xor every segment of B too (P7: every
        // untouched input point and bulge of either operand).
        bool all = true;
        for (const Region* X : {&A, &B}) {
            if (X == &B && o == BoolOp::Difference)
                continue;
            for (const Contour& c : X->contours())
                for (std::size_t i = 0; i < c.path.v.size(); ++i)
                    all = all && holdsSegment(R, c.path.v[i].p, c.path.v[(i + 1) % c.path.v.size()].p, c.path.v[i].bulge);
        }
        // Nothing else: the result holds exactly the loops it was given (A's, and B's but in a
        // difference).
        const std::size_t loops = A.size() + (o == BoolOp::Difference ? 0 : B.size());
        all = all && R.size() == loops;
        ++g.p7;
        CHECK_MSG(all, "case " + std::to_string(k) + ": P7 disjoint operands not passed through");
        GUARANTEE("P7 disjoint operands not passed through bit for bit", all ? 0.0 : 1.0, 0.0);
    }
    // One segment cut by a small square across its middle (a line segment of the outer loop).
    const Path& L = A[0].path;
    std::size_t s = L.v.size();
    for (std::size_t i = 0; i < L.v.size(); ++i)
        if (L.v[i].bulge == 0.0) {
            s = i;
            break;
        }
    if (s == L.v.size())
        return;
    const Point p = L.v[s].p, q = L.v[(s + 1) % L.v.size()].p;
    const Point m{0.5 * (p.x + q.x), 0.5 * (p.y + q.y)};
    const double h = 0.05 * std::hypot(q.x - p.x, q.y - p.y);
    const Region Q = makeRegion(Paths{genRect(m.x - h, m.y - h, m.x + h, m.y + h)});
    const Region R = runOp(BoolOp::Union, A, Q, k);
    // Every other segment whose box keeps away from the square.
    const Box qb{m.x - h, m.y - h, m.x + h, m.y + h};
    bool all = true;
    for (const Contour& c : A.contours())
        for (std::size_t i = 0; i < c.path.v.size(); ++i) {
            if (&c == &A[0] && i == s)
                continue;
            Box sb;
            sb.xmin = sb.ymin = INFINITY;
            sb.xmax = sb.ymax = -INFINITY;
            const Path seg{std::vector<camclip::Vertex>{c.path.v[i], camclip::Vertex{c.path.v[(i + 1) % c.path.v.size()].p, 0.0, Tag()}}, false};
            sb = bounds(seg);
            const double gap = 1e-3;
            if (sb.xmax + gap >= qb.xmin && qb.xmax + gap >= sb.xmin && sb.ymax + gap >= qb.ymin && qb.ymax + gap >= sb.ymin)
                continue;
            ++g.p7segments;
            all = all && holdsSegment(R, c.path.v[i].p, c.path.v[(i + 1) % c.path.v.size()].p, c.path.v[i].bulge);
        }
    (void)rng;
    CHECK_MSG(all, "case " + std::to_string(k) + ": P7 untouched segments not kept bit for bit");
    GUARANTEE("P7 untouched segments not kept bit for bit", all ? 0.0 : 1.0, 0.0);
}

// ---- P9.

void farCase(const Paths& a, const Paths& b, FillRule ra, FillRule rb, Rng& rng, long k, const std::string& what)
{
    const double ox = std::ldexp(10.0, 40) * 1.37, oy = std::ldexp(10.0, 40) * -0.71;
    auto moved = [&](const Paths& ps) {
        Paths out = ps;
        for (Path& p : out)
            for (camclip::Vertex& v : p.v)
                v.p = Point{v.p.x + ox, v.p.y + oy};
        return out;
    };
    Report rA, rB;
    const Region A = makeRegion(moved(a), ra, Options(), &rA);
    const Region B = makeRegion(moved(b), rb, Options(), &rB);
    CHECK_MSG(rA.status == Status::Ok && rB.status == Status::Ok, what + ": P9 operand not Ok");
    ++g.p9;
    const Paths la = A.paths(), lb = B.paths();
    for (int i = 0; i < 4; ++i) {
        Report rep;
        const Region R = runOp(kOps[i], A, B, k, &rep);
        const P4Counts before = g4;
        checkStructure(R, rep.eps, g4);
        CHECK_MSG(g4.faults() == before.faults(), what + " " + opName(kOps[i]) + ": P9 structure (P4)");
        std::string fault;
        g3(la, lb, R, rep.eps, rng, g_points / 2, RegionOp{&la, &lb, kOps[i]}, g3s, &fault);
        CHECK_MSG(fault.empty(), what + " " + opName(kOps[i]) + ": P9 " + fault);
    }
}

void runCase(long k)
{
    Rng rng = Rng(g_seed).fork(static_cast<std::uint64_t>(k));
    const int family = static_cast<int>(k % 8);
    Paths a, b;
    FillRule ra, rb;
    operands(rng, family, a, b, ra, rb);
    Report rA, rB;
    const Region A = makeRegion(a, ra, Options(), &rA);
    const Region B = makeRegion(b, rb, Options(), &rB);
    CHECK_MSG(rA.status == Status::Ok && rB.status == Status::Ok, "case " + std::to_string(k) + ": operand not Ok");
    ++g.cases;
    const std::string what = "case " + std::to_string(k) + " family " + std::to_string(family);
    const Paths la = A.paths(), lb = B.paths();

    // The four operations: P3, P4.
    Region R[4];
    Report rep[4];
    for (int i = 0; i < 4; ++i) {
        auto t0 = std::chrono::steady_clock::now();
        R[i] = runOp(kOps[i], A, B, k, &rep[i]);
        auto t1 = std::chrono::steady_clock::now();
        g_time[0] += std::chrono::duration<double>(t1 - t0).count();
        const P4Counts before = g4;
        checkStructure(R[i], rep[i].eps, g4);
        auto t2 = std::chrono::steady_clock::now();
        g_time[1] += std::chrono::duration<double>(t2 - t1).count();
        CHECK_MSG(g4.faults() == before.faults(), what + " " + opName(kOps[i]) + ": structure (P4)");
        std::string fault;
        g3(la, lb, R[i], rep[i].eps, rng, g_points, RegionOp{&la, &lb, kOps[i]}, g3s, &fault);
        auto t3 = std::chrono::steady_clock::now();
        g_time[2] += std::chrono::duration<double>(t3 - t2).count();
        CHECK_MSG(fault.empty(), what + " " + opName(kOps[i]) + ": " + fault);
        if (k % 16 == 0 && i == static_cast<int>((k / 16) % 4))
            kernelInvariants(what + " " + opName(kOps[i]));
        g_time[3] += std::chrono::duration<double>(std::chrono::steady_clock::now() - t3).count();
    }
    const double eps = rep[0].eps;
    const double L = perimeter(A) + perimeter(B);
    const double tol = 8.0 * eps * L;

    // P1.
    {
        const double aU = R[0].area(), aI = R[1].area(), aD = R[2].area(), aX = R[3].area();
        const double e1 = std::fabs(aU + aI - A.area() - B.area()) / tol;
        const double e2 = std::fabs(aD - (A.area() - aI)) / tol;
        const double e3 = std::fabs(aX - (aU - aI)) / tol;
        const double e = std::max(e1, std::max(e2, e3));
        g.p1 = std::max(g.p1, e);
        GUARANTEE("P1 area identities / (8 eps perimeter)", e, 1.0);
        CHECK_MSG(e <= 1.0, what + ": P1");
    }

    // P2.
    {
        ++g.p2;
        const int which = static_cast<int>(k % 5);
        double x = 0.0, xe = eps, perim = L;
        if (which == 0) {
            const Region U = runOp(BoolOp::Union, A, A, k), I = runOp(BoolOp::Intersection, A, A, k), D = runOp(BoolOp::Difference, A, A, k);
            x = std::max(xorArea(U, A, xe), xorArea(I, A, xe));
            perim = 2.0 * perimeter(A) + perimeter(U) + perimeter(I);
            // And by membership (P3 on both, against the windings of A; independent of the
            // library's xor, which welds within eps). A generator of its own, so that the cases
            // after this one are those of the run without it.
            Rng mr = rng.fork(0x5032u + static_cast<std::uint64_t>(k));
            for (int u = 0; u < 2; ++u) {
                std::string fault;
                g3(la, la, u == 0 ? U : I, (u == 0 ? U : I).tolerance(), mr, g_points / 2, RegionOp{&la, &la, u == 0 ? BoolOp::Union : BoolOp::Intersection},
                   g3s, &fault);
                CHECK_MSG(fault.empty(), what + (u == 0 ? ": P2 A + A " : ": P2 A * A ") + fault);
            }
            CHECK_MSG(D.empty(), what + ": P2 A - A not empty");
            GUARANTEE("P2 A - A not empty", D.empty() ? 0.0 : 1.0, 0.0);
        } else if (which == 1) {
            Report ri;
            const double s = intersectionArea(R[2], B, Options(), &ri);
            policy(R[2], B, BoolOp::Intersection, k, ri);
            GUARANTEE("P2 intersectionArea(A - B, B)", s, 0.0);
            CHECK_MSG(s == 0.0, what + ": P2 intersectionArea(A - B, B) = " + std::to_string(s));
        } else if (which == 2) {
            Paths c;
            c.push_back(starAt(rng, Point{rng.uniform(3, 7), rng.uniform(3, 7)}, 1.0, 3.5));
            const Region C = makeRegion(c);
            const Region left = runOp(BoolOp::Difference, R[2], C, k);
            const Region BC = runOp(BoolOp::Union, B, C, k);
            const Region right = runOp(BoolOp::Difference, A, BC, k);
            x = xorArea(left, right, xe);
            perim = perimeter(A) + perimeter(B) + perimeter(C) + perimeter(left) + perimeter(right);
            // And by membership: both sides against A and not B and not C on the windings.
            const Paths lc = C.paths();
            const auto abc = [&](Point q) {
                return !la.empty() && refWinding(la, q) != 0 && !(!lb.empty() && refWinding(lb, q) != 0) &&
                       !(!lc.empty() && refWinding(lc, q) != 0);
            };
            Rng mr = rng.fork(0x5033u + static_cast<std::uint64_t>(k));
            Paths lbc = lb;
            lbc.insert(lbc.end(), lc.begin(), lc.end());
            for (const Region* side : {&left, &right}) {
                std::string fault;
                g3(la, lbc, *side, side->tolerance(), mr, g_points / 2, abc, g3s, &fault);
                CHECK_MSG(fault.empty(), what + ": P2 (A - B) - C = A - (B + C) " + fault);
            }
        } else {
            const BoolOp o = which == 3 ? BoolOp::Union : (k % 2 ? BoolOp::Intersection : BoolOp::Xor);
            const int idx = o == BoolOp::Union ? 0 : (o == BoolOp::Intersection ? 1 : 3);
            Report rr;
            const Region S = runOp(o, B, A, k, &rr);
            x = xorArea(S, R[idx], xe);
            perim = perimeter(S) + perimeter(R[idx]) + L;
            std::string fault;
            g3(lb, la, S, rr.eps, rng, g_points / 2, RegionOp{&lb, &la, o}, g3s, &fault);
            CHECK_MSG(fault.empty(), what + ": P2 commuted " + fault);
        }
        const double e = x == 0.0 ? 0.0 : x / (8.0 * xe * perim);
        g.p2x = std::max(g.p2x, e);
        GUARANTEE("P2 identities: xor area / (8 eps perimeter)", e, 1.0);
        CHECK_MSG(e <= 1.0, what + ": P2 identity " + std::to_string(which));
    }

    // P5.
    {
        ++g.p5;
        const int kind = static_cast<int>((k / 8) % 8);
        const int oi = static_cast<int>(k % 4);
        Transform T;
        bool setLike = true;
        const Paths ta = transformPaths(a, kind, rng, T, setLike);
        Transform T2;
        bool dummy = true;
        Rng rng2 = rng.fork(99);
        const Paths tb = kind == 7 ? transformPaths(b, kind, rng2, T2, dummy) : transformPaths(b, kind, rng, T2, dummy);
        Report r1, r2, ro;
        const Region A2 = makeRegion(ta, ra, Options(), &r1);
        const Region B2 = makeRegion(tb, rb, Options(), &r2);
        const Region R2 = runOp(kOps[oi], A2, B2, k, &ro);
        const Region TR = kind <= 4 ? transformed(R[oi], T) : R[oi];
        if (!setLike) {
            // A scaling by a power of two: the operands and the result scale exactly.
            const bool same = sameLoops(R2, TR);
            CHECK_MSG(same, what + ": P5 scaling by 2^17 not exact");
            GUARANTEE("P5 scaling by 2^k not bit for bit", same ? 0.0 : 1.0, 0.0);
        } else {
            double xe = ro.eps;
            const double x = xorArea(R2, TR, xe);
            const double e = x == 0.0 ? 0.0 : x / (8.0 * xe * (perimeter(R2) + perimeter(TR) + perimeter(A2) + perimeter(B2)));
            g.p5x = std::max(g.p5x, e);
            GUARANTEE("P5 metamorphic: xor area / (8 eps perimeter)", e, 1.0);
            CHECK_MSG(e <= 1.0, what + ": P5 transformation " + std::to_string(kind));
        }
    }

    // P7.
    if ((family == 1 && k % 64 == 1) || (family == 0 && k % 64 == 0))
        passThrough(A, rng, k);

    // P9.
    if (k % 16 == 5 || k % 16 == 14) {
        Rng far = rng.fork(9);
        farCase(a, b, ra, rb, far, k, what);
    }
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 7, 10000);
    g_seed = args.seed;
    long first = 0, last = args.count;
    if (argc > 4 && std::strcmp(argv[3], "long") == 0) {
        int part = 0, parts = 1;
        if (std::sscanf(argv[4], "%d/%d", &part, &parts) != 2 || parts <= 0 || part < 0 || part >= parts) {
            std::printf("usage: %s seed count [long k/n]\n", argv[0]);
            return 2;
        }
        first = args.count * part / parts;
        last = args.count * (part + 1) / parts;
        std::printf("part %d of %d: cases %ld to %ld\n", part, parts, first, last - 1);
    }
    detail::setSecondLabellerCheckForTest(true);
    const long long kernel0 = detail::xKernelErrors();
    for (long k = first; k < last; ++k)
        runCase(k);
    detail::setSecondLabellerCheckForTest(false);
    const long n = g.cases;
    std::printf("%ld cases, %ld operations, %ld contours bypassed; P2 %ld, P5 %ld, P6 %ld, P7 %ld (%ld untouched segments), P9 %ld\n", n,
                g.operations, g.bypassed, g.p2, g.p5, g.p6, g.p7, g.p7segments, g.p9);
    std::printf("P3: %ld points, %ld beyond 4 eps, %ld near the input classified against the operation; %ld boundary points\n",
                g3s.points, g3s.beyond, g3s.near, g3s.boundaryPoints);
    std::printf("P6: largest end vertex to joint about %.6g eps (the exact check against 11/16 eps is the gate)\n", g_largestEnd);
    std::printf("P4: %ld regions, %ld segment pairs decided exactly; P8: %lld vertices compared\n", g4.regions, g4.pairs, g.p8vertices);
    std::printf("time: operations %.1f s, P4 %.1f s, P3 %.1f s, P6 %.1f s\n", g_time[0], g_time[1], g_time[2], g_time[3]);
    std::printf("policy: %ld operations not Ok at attempt 0 (or with a tie), %ld Fallback\n", g.retries, g.fallbacks);
    GUARANTEE("P3 points beyond 4 eps classified wrong", static_cast<double>(g3s.wrong), 0.0);
    GUARANTEE("P3 (G3) worst input distance of a point classified wrong [eps]", g3s.worstWrong, 4.0);
    GUARANTEE("P3 (G3) result boundary distance from the input [eps]", g3s.worstBoundary, 4.0);
    GUARANTEE("P4 structure faults (closed, I1, bulge, chord, orientation, tree, order, G12)", static_cast<double>(g4.faults()), 0.0);
    GUARANTEE("P8 vertices where the two labellers differ", static_cast<double>(g.p8diffs), 0.0);
    GUARANTEE_AT_LEAST("P8 vertices compared", static_cast<double>(g.p8vertices), 1.0);
    GUARANTEE("policy Fallback results", static_cast<double>(g.fallbacks), 0.0);
    GUARANTEE("policy fan ties", static_cast<double>(g.ties), 0.0);
    // Under 1 in 100,000 cases: retries * 100,000 < cases.
    const double rate = n > 0 ? static_cast<double>(g.retries) * 1e5 / static_cast<double>(n) : 0.0;
    std::printf("policy: %.3g cases with attempt > 0 or a tie per 100,000 (must be under 1)\n", rate);
    CHECK_MSG(rate < 1.0, "policy: the rate of retries is not under 1 in 100,000");
    GUARANTEE("G1 kernel errors over the run", static_cast<double>(detail::xKernelErrors() - kernel0), 0.0);
    return finish();
}
