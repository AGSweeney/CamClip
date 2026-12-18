// CamClip v1. SPDX-License-Identifier: MIT
//
// Module index: the box tree against brute force (the
// comparisons written out in index/boxtree.h, evaluated over every item).
//
//   B3.1  overlaps(box) reports exactly the items whose boxes meet the query, each once
//   B3.2  selfJoin(grow) reports exactly the pairs a < b whose grown boxes meet, each once
//   B3.3  column(x) reports exactly the items whose x range holds x, each once
//   B3.4  nearest(p, cutoff) returns the brute-force item and distance bit for bit, ties to
//         the smallest item, nothing beyond the cutoff
//   B3.5  anyCloser(p, limit, hint) equals "some item has dist < limit", whatever the hint
//         (none, any item, one past the last, and the largest int32_t and one below it)
//   B3.6  a callback returning false stops the query, and the query says so
//   B3.7  structure: bounds() is the union of the boxes, box(item) is the box given, every
//         level groups FanOut boxes, the leaves are in Hilbert order, and two builds of the
//         same boxes report in the same order (determinism)
//   B3.8  timing on bird1 (or the stand-in outline where the drawing is missing): build, and
//         100,000 nearest and 100,000 anyCloser queries, against their budgets; the
//         work in chunks of about a millisecond, each chunk's fastest run of several rounds,
//         summed: never below the code's cost on a quiet machine, and the load of other work
//         on the machine does not decide; with CAMCLIP_TIMING_GATES a time within
//         its budget passes on any host, and one over it fails only where the fastest reference
//         loop of the rounds was at most kQuietSlowdown = 3 times its quiet time (timing.h)
//   B3.9  that measure under simulated load (steady, preemption, bursts on the reference
//         loop, mixtures) is never below the intrinsic cost of the work
//   B3.10 join(other, grow) reports exactly the pairs (a, b), a of this tree and b of the other,
//         with meet(grown(box(a), grow), other.box(b)), each once: what other.overlaps of every
//         grown box finds; with itself, with trees of other heights, with
//         an empty tree, and stopped by its callback
//   B3.11 holds(boxes) says whether the tree is the one build(boxes) makes: true for the boxes
//         of the last build, false when one bit of one box differs (or the count), and a build of
//         the changed boxes is the tree of the changed boxes
//   B3.12 the verdict of a timing gate (timing.h): within its budget it passes anywhere; over it,
//         it fails on the quiet reference PC and is not decided (a skip, the time printed) on a
//         host that is not quiet; with the gates off nothing is decided
//
// Sets: random boxes of mixed sizes (points, slivers, long lines), all boxes equal, boxes at
// 2^250 and 1e-300, the segments of random line-arc loops, the digitised outline,
// and the drawings bird1 and bird2 when they are there.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

#include "camclip/measure.h"
#include "check.h"
#include "dxfmin.h"
#include "gen.h"
#include "geom/arcmath.h"
#include "geom/primdist.h"
#include "index/boxtree.h"
#include "timing.h"

using namespace camclip;
using namespace camclip::test;
using camclip::detail::BoxTree;

namespace {

Point pt(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

Box box(double x0, double y0, double x1, double y1)
{
    Box b;
    b.xmin = std::min(x0, x1);
    b.xmax = std::max(x0, x1);
    b.ymin = std::min(y0, y1);
    b.ymax = std::max(y0, y1);
    return b;
}

// A set of boxes with what their items are, so that distances can be exact.
struct ItemSet {
    std::string        name;
    std::vector<Box>   boxes;
    std::vector<detail::Seg> segs;    // empty: the items are the boxes themselves
};

// Distance from p to an item: the exact segment distance, or for a bare box the distance to
// its centre plus half its diagonal, which is never below the distance to the box.
double itemDistance(const ItemSet& set, std::int32_t item, Point p)
{
    const std::size_t i = static_cast<std::size_t>(item);
    if (!set.segs.empty())
        return detail::distPointSeg(set.segs[i].a, set.segs[i].b, set.segs[i].bulge, p);
    const Box& b = set.boxes[i];
    const double cx = 0.5 * b.xmin + 0.5 * b.xmax, cy = 0.5 * b.ymin + 0.5 * b.ymax;
    return std::hypot(cx - p.x, cy - p.y) + 0.5 * std::hypot(b.xmax - b.xmin, b.ymax - b.ymin);
}

ItemSet randomBoxes(Rng& rng, int n, double extent)
{
    ItemSet s;
    s.name = "random boxes " + std::to_string(n);
    for (int i = 0; i < n; ++i) {
        const double x = rng.uniform(-extent, extent), y = rng.uniform(-extent, extent);
        const int kind = rng.range(0, 5);
        double w = 0.0, h = 0.0;
        switch (kind) {
        case 0: break;                                                     // a point
        case 1: w = extent * std::pow(10.0, rng.uniform(-6.0, -1.0)); break;   // a sliver
        case 2: h = extent * std::pow(10.0, rng.uniform(-6.0, -1.0)); break;
        case 3: w = extent * rng.uniform(0.5, 1.5); h = extent * 1e-3; break;  // a long line
        default:
            w = extent * std::pow(10.0, rng.uniform(-4.0, -0.5));
            h = extent * std::pow(10.0, rng.uniform(-4.0, -0.5));
        }
        s.boxes.push_back(box(x, y, x + w, y + h));
    }
    return s;
}

ItemSet segmentSet(const std::string& name, const Paths& paths)
{
    ItemSet s;
    s.name = name;
    for (const Path& path : paths) {
        const std::size_t n = detail::segCount(path);
        for (std::size_t i = 0; i < n; ++i) {
            const detail::Seg g = detail::segOf(path, i);
            Box b = detail::segBounds(g.a, g.b, g.bulge);
            // Widened by 2^-40 of the coordinates, as the query module does, so that the
            // segment lies in its box after the rounding of the box and of the distance.
            const double m = std::max(std::max(std::fabs(b.xmin), std::fabs(b.xmax)),
                                      std::max(std::fabs(b.ymin), std::fabs(b.ymax)));
            b = BoxTree::grown(b, m * 0x1p-40);
            s.boxes.push_back(b);
            s.segs.push_back(g);
        }
    }
    return s;
}

Point randomPointNear(Rng& rng, const Box& all)
{
    const double w = all.xmax - all.xmin, h = all.ymax - all.ymin;
    return pt(rng.uniform(all.xmin - 0.2 * w, all.xmax + 0.2 * w),
              rng.uniform(all.ymin - 0.2 * h, all.ymax + 0.2 * h));
}

Box randomQuery(Rng& rng, const Box& all)
{
    const Point p = randomPointNear(rng, all);
    const double w = (all.xmax - all.xmin) * std::pow(10.0, rng.uniform(-4.0, 0.0));
    const double h = (all.ymax - all.ymin) * std::pow(10.0, rng.uniform(-4.0, 0.0));
    if (rng.coin(0.1))
        return box(p.x, p.y, p.x, p.y);
    return box(p.x, p.y, p.x + w, p.y + h);
}

Box unionOf(const std::vector<Box>& boxes)
{
    Box b = boxes[0];
    for (const Box& q : boxes) {
        b.xmin = std::min(b.xmin, q.xmin);
        b.ymin = std::min(b.ymin, q.ymin);
        b.xmax = std::max(b.xmax, q.xmax);
        b.ymax = std::max(b.ymax, q.ymax);
    }
    return b;
}

struct Tally {
    long mismatches = 0, cases = 0;
};

// ---------------------------------------------------------------- B3.1, B3.3, B3.2

void checkOverlaps(const ItemSet& set, const BoxTree& tree, Rng& rng, int queries, Tally& t)
{
    const std::size_t n = set.boxes.size();
    const Box all = unionOf(set.boxes);
    std::vector<int> seen(n);
    for (int q = 0; q < queries; ++q) {
        Box query = randomQuery(rng, all);
        if (q % 7 == 0 && n > 0) {
            // Exactly a box of the set, or touching one at a corner: shared edges and corners.
            const Box& b = set.boxes[static_cast<std::size_t>(rng.range(0, static_cast<int>(n) - 1))];
            query = q % 14 == 0 ? b : box(b.xmax, b.ymax, b.xmax + 1.0, b.ymax + 1.0);
        }
        std::fill(seen.begin(), seen.end(), 0);
        bool twice = false;
        tree.overlaps(query, [&](std::int32_t item) {
            if (seen[static_cast<std::size_t>(item)]++ != 0)
                twice = true;
        });
        long bad = twice ? 1 : 0;
        for (std::size_t i = 0; i < n; ++i)
            if ((seen[i] != 0) != BoxTree::meet(set.boxes[i], query))
                ++bad;
        t.mismatches += bad;
        ++t.cases;
    }
}

void checkColumn(const ItemSet& set, const BoxTree& tree, Rng& rng, int queries, Tally& t)
{
    const std::size_t n = set.boxes.size();
    const Box all = unionOf(set.boxes);
    std::vector<int> seen(n);
    for (int q = 0; q < queries; ++q) {
        double x = randomPointNear(rng, all).x;
        if (q % 3 == 0 && n > 0) {
            const Box& b = set.boxes[static_cast<std::size_t>(rng.range(0, static_cast<int>(n) - 1))];
            x = q % 2 == 0 ? b.xmin : b.xmax;
        }
        std::fill(seen.begin(), seen.end(), 0);
        bool twice = false;
        tree.column(x, [&](std::int32_t item) {
            if (seen[static_cast<std::size_t>(item)]++ != 0)
                twice = true;
        });
        long bad = twice ? 1 : 0;
        for (std::size_t i = 0; i < n; ++i)
            if ((seen[i] != 0) != (set.boxes[i].xmin <= x && x <= set.boxes[i].xmax))
                ++bad;
        t.mismatches += bad;
        ++t.cases;
    }
}

void checkSelfJoin(const ItemSet& set, const BoxTree& tree, double grow, Tally& t)
{
    const std::size_t n = set.boxes.size();
    std::vector<std::vector<std::int32_t>> got(n);
    long bad = 0;
    tree.selfJoin(grow, [&](std::int32_t a, std::int32_t b) {
        if (!(a < b) || a < 0 || static_cast<std::size_t>(b) >= n)
            ++bad;
        else
            got[static_cast<std::size_t>(a)].push_back(b);
    });
    for (std::size_t a = 0; a < n; ++a) {
        std::vector<std::int32_t>& g = got[a];
        std::sort(g.begin(), g.end());
        if (std::adjacent_find(g.begin(), g.end()) != g.end())
            ++bad;                                           // a pair reported twice
        std::vector<std::int32_t> want;
        const Box ga = BoxTree::grown(set.boxes[a], grow);
        for (std::size_t b = a + 1; b < n; ++b)
            if (BoxTree::meet(ga, BoxTree::grown(set.boxes[b], grow)))
                want.push_back(static_cast<std::int32_t>(b));
        g.erase(std::unique(g.begin(), g.end()), g.end());
        if (g != want)
            bad += static_cast<long>(std::max(g.size(), want.size()));
    }
    t.mismatches += bad;
    ++t.cases;
}

// ---------------------------------------------------------------- B3.10, B3.11

void checkJoin(const ItemSet& a, const BoxTree& ta, const ItemSet& b, const BoxTree& tb, double grow, Tally& t)
{
    const std::size_t na = a.boxes.size(), nb = b.boxes.size();
    std::vector<std::vector<std::int32_t>> got(na);
    long bad = 0;
    const bool done = ta.join(tb, grow, [&](std::int32_t i, std::int32_t j) {
        if (i < 0 || static_cast<std::size_t>(i) >= na || j < 0 || static_cast<std::size_t>(j) >= nb)
            ++bad;
        else
            got[static_cast<std::size_t>(i)].push_back(j);
    });
    if (!done)
        ++bad;
    for (std::size_t i = 0; i < na; ++i) {
        std::vector<std::int32_t>& g = got[i];
        std::sort(g.begin(), g.end());
        if (std::adjacent_find(g.begin(), g.end()) != g.end())
            ++bad;                                           // a pair reported twice
        g.erase(std::unique(g.begin(), g.end()), g.end());
        std::vector<std::int32_t> want;
        const Box gi = BoxTree::grown(a.boxes[i], grow);
        for (std::size_t j = 0; j < nb; ++j)
            if (BoxTree::meet(gi, b.boxes[j]))
                want.push_back(static_cast<std::int32_t>(j));
        // The same as the query of the grown box.
        std::vector<std::int32_t> query;
        tb.overlaps(gi, [&](std::int32_t j) { query.push_back(j); });
        std::sort(query.begin(), query.end());
        if (g != want || query != want)
            bad += static_cast<long>(std::max(g.size(), want.size())) + 1;
    }
    t.mismatches += bad;
    ++t.cases;
}

void checkJoins(const ItemSet& set, const BoxTree& tree, Rng& rng, Tally& t)
{
    const std::size_t n = set.boxes.size();
    if (n > 3000)
        return;
    const Box all = n == 0 ? Box() : unionOf(set.boxes);
    const double ext = n == 0 ? 1.0 : (all.xmax - all.xmin) + (all.ymax - all.ymin);
    checkJoin(set, tree, set, tree, 0.0, t);
    checkJoin(set, tree, set, tree, ext * 1e-3, t);
    checkJoin(set, tree, set, tree, -ext * 1e-4, t);
    // Trees of other heights: 1, 17 and 300 boxes near these.
    for (const int m : {0, 1, 17, 300}) {
        ItemSet other;
        other.name = "other";
        for (int k = 0; k < m; ++k)
            other.boxes.push_back(n == 0 ? box(0, 0, 1, 1) : randomQuery(rng, all));
        BoxTree to;
        to.build(other.boxes);
        checkJoin(set, tree, other, to, 0.0, t);
        checkJoin(other, to, set, tree, ext * 1e-3, t);
    }
    if (n >= 3) {
        int calls = 0;
        const bool joined = tree.join(tree, HUGE_VAL, [&](std::int32_t, std::int32_t) { return ++calls < 3; });
        CHECK(!joined && calls == 3);
    }
}

void checkRebuild(const ItemSet& set, Rng& rng, Tally& t)
{
    const std::size_t n = set.boxes.size();
    if (n == 0)
        return;
    BoxTree tree;
    long bad = 0;
    if (tree.holds(set.boxes))
        ++bad;                                               // an empty tree holds no boxes
    tree.build(set.boxes);
    if (!tree.holds(set.boxes))
        ++bad;
    {
        std::vector<Box> fewer(set.boxes.begin(), set.boxes.end() - 1);
        if (tree.holds(fewer))
            ++bad;
    }
    ItemSet changed = set;
    Box& b = changed.boxes[static_cast<std::size_t>(rng.range(0, static_cast<int>(n) - 1))];
    // One bit: the next double up of xmax (or of -0.0 versus 0.0 where xmax is 0).
    b.xmax = b.xmax == 0.0 ? (std::signbit(b.xmax) ? 0.0 : -0.0) : std::nextafter(b.xmax, HUGE_VAL);
    if (b.xmax < b.xmin)
        b.xmax = b.xmin;
    if (tree.holds(changed.boxes) != (std::memcmp(changed.boxes.data(), set.boxes.data(), n * sizeof(Box)) == 0))
        ++bad;
    tree.build(changed.boxes);
    if (!tree.holds(changed.boxes))
        ++bad;
    for (std::size_t i = 0; i < n; ++i)
        if (std::memcmp(&tree.box(static_cast<std::int32_t>(i)), &changed.boxes[i], sizeof(Box)) != 0)
            ++bad;
    BoxTree fresh;
    fresh.build(changed.boxes);
    std::vector<std::int32_t> o1, o2;
    const Box u = unionOf(changed.boxes);
    tree.overlaps(u, [&](std::int32_t i) { o1.push_back(i); });
    fresh.overlaps(u, [&](std::int32_t i) { o2.push_back(i); });
    if (o1 != o2)
        ++bad;
    // And the same boxes again: the same tree.
    tree.build(changed.boxes);
    if (!tree.holds(changed.boxes))
        ++bad;
    o1.clear();
    tree.overlaps(u, [&](std::int32_t i) { o1.push_back(i); });
    if (o1 != o2)
        ++bad;
    t.mismatches += bad;
    ++t.cases;
}

// ---------------------------------------------------------------- B3.4, B3.5

void checkNearest(const ItemSet& set, const BoxTree& tree, Rng& rng, int queries, Tally& t,
                  long& ties)
{
    const std::size_t n = set.boxes.size();
    const Box all = unionOf(set.boxes);
    for (int q = 0; q < queries; ++q) {
        Point p = randomPointNear(rng, all);
        if (q % 5 == 0 && !set.segs.empty()) {
            // On a vertex: two segments at distance 0, the smaller item must win.
            p = set.segs[static_cast<std::size_t>(rng.range(0, static_cast<int>(n) - 1))].a;
        }
        double cutoff = -1.0;
        if (q % 3 == 1)
            cutoff = (all.xmax - all.xmin) * std::pow(10.0, rng.uniform(-5.0, -1.0));
        std::int32_t want = -1;
        double wantD = HUGE_VAL;
        int equal = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const double d = itemDistance(set, static_cast<std::int32_t>(i), p);
            if (cutoff >= 0.0 && d > cutoff)
                continue;
            if (d < wantD) {
                want = static_cast<std::int32_t>(i);
                wantD = d;
                equal = 1;
            } else if (d == wantD) {
                ++equal;
            }
        }
        if (equal > 1)
            ++ties;
        if (cutoff >= 0.0 && q % 6 == 1 && want >= 0)
            cutoff = wantD;                                  // a cutoff exactly at the answer
        const BoxTree::Hit hit = tree.nearest(p, cutoff, [&](std::int32_t item) {
            return itemDistance(set, item, p);
        });
        const bool same = hit.item == want && (want < 0 || hit.distance == wantD);
        if (!same)
            ++t.mismatches;
        ++t.cases;

        // B3.5 at limits below, at and above the answer, with hints.
        const double limits[4] = {wantD, std::nextafter(wantD, HUGE_VAL),
                                  0.5 * wantD, wantD * 1.5 + 1e-300};
        for (double limit : limits) {
            if (!(limit < HUGE_VAL))
                continue;
            bool brute = false;
            for (std::size_t i = 0; i < n && !brute; ++i)
                brute = itemDistance(set, static_cast<std::int32_t>(i), p) < limit;
            // Hints: none, an item or one past the last, and the largest int32_t, whose
            // neighbour hint + 1 does not exist (it once overflowed).
            const int kind = q % 4;
            const std::int32_t hint =
                kind == 0 ? -1
                : kind == 2 ? std::numeric_limits<std::int32_t>::max()
                : kind == 3 ? std::numeric_limits<std::int32_t>::max() - 1
                            : static_cast<std::int32_t>(rng.range(0, static_cast<int>(n)));
            const bool got = tree.anyCloser(p, limit, hint, [&](std::int32_t item) {
                return itemDistance(set, item, p);
            });
            if (got != brute)
                ++t.mismatches;
            ++t.cases;
        }
    }
}

// ---------------------------------------------------------------- B3.6, B3.7

void checkStops(const ItemSet& set, const BoxTree& tree)
{
    if (set.boxes.size() < 3)
        return;
    const Box all = unionOf(set.boxes);
    int calls = 0;
    const bool completed = tree.overlaps(all, [&](std::int32_t) { return ++calls < 2; });
    CHECK(!completed && calls == 2);
    calls = 0;
    const bool joined = tree.selfJoin(HUGE_VAL, [&](std::int32_t, std::int32_t) { return ++calls < 3; });
    CHECK(!joined && calls == 3);
    calls = 0;
    const bool col = tree.column(0.5 * all.xmin + 0.5 * all.xmax, [&](std::int32_t) {
        ++calls;
        return false;
    });
    CHECK(calls <= 1 && (col == (calls == 0)));
}

std::uint32_t refHilbert(std::uint32_t x, std::uint32_t y)
{
    // The curve by its recursive definition: the quadrant, then the rotated sub-curve.
    std::uint32_t d = 0;
    for (std::uint32_t s = 32768u; s > 0; s >>= 1) {
        const bool rx = (x & s) != 0, ry = (y & s) != 0;
        const std::uint32_t quadrant = rx ? (ry ? 2u : 3u) : (ry ? 1u : 0u);
        d += s * s * quadrant;
        if (!ry) {
            if (rx) {
                x = 65535u - x;
                y = 65535u - y;
            }
            std::swap(x, y);
        }
    }
    return d;
}

void checkStructure(const ItemSet& set, const BoxTree& tree)
{
    const std::size_t n = set.boxes.size();
    CHECK(tree.size() == n);
    if (n == 0) {
        CHECK(tree.empty() && tree.bounds().empty());
        return;
    }
    const Box u = unionOf(set.boxes), b = tree.bounds();
    CHECK(u.xmin == b.xmin && u.xmax == b.xmax && u.ymin == b.ymin && u.ymax == b.ymax);
    bool same = true;
    for (std::size_t i = 0; i < n; ++i) {
        const Box& q = tree.box(static_cast<std::int32_t>(i));
        same = same && q.xmin == set.boxes[i].xmin && q.xmax == set.boxes[i].xmax &&
               q.ymin == set.boxes[i].ymin && q.ymax == set.boxes[i].ymax;
    }
    CHECK_MSG(same, set.name);

    // Leaves in Hilbert order of the box centres: the order overlaps() reports a query that
    // meets everything, since every level is visited in order.
    std::vector<std::int32_t> order;
    tree.overlaps(u, [&](std::int32_t item) { order.push_back(item); });
    double xlo = HUGE_VAL, xhi = -HUGE_VAL, ylo = HUGE_VAL, yhi = -HUGE_VAL;
    std::vector<double> cx(n), cy(n);
    for (std::size_t i = 0; i < n; ++i) {
        cx[i] = 0.5 * set.boxes[i].xmin + 0.5 * set.boxes[i].xmax;
        cy[i] = 0.5 * set.boxes[i].ymin + 0.5 * set.boxes[i].ymax;
        xlo = std::min(xlo, cx[i]);
        xhi = std::max(xhi, cx[i]);
        ylo = std::min(ylo, cy[i]);
        yhi = std::max(yhi, cy[i]);
    }
    auto cellOf = [](double v, double lo, double hi) -> std::uint32_t {
        const double range = 0.5 * hi - 0.5 * lo;
        if (!(range > 0.0))
            return 0;
        double q = std::floor((0.5 * v - 0.5 * lo) / range * 65535.0);
        q = std::min(65535.0, std::max(0.0, q));
        return static_cast<std::uint32_t>(q);
    };
    bool sorted = order.size() == n;
    for (std::size_t k = 1; k < order.size() && sorted; ++k) {
        const std::size_t a = static_cast<std::size_t>(order[k - 1]), b2 = static_cast<std::size_t>(order[k]);
        const std::uint32_t ha = refHilbert(cellOf(cx[a], xlo, xhi), cellOf(cy[a], ylo, yhi));
        const std::uint32_t hb = refHilbert(cellOf(cx[b2], xlo, xhi), cellOf(cy[b2], ylo, yhi));
        sorted = ha < hb || (ha == hb && a < b2);
    }
    CHECK_MSG(sorted, set.name + ": leaves not in Hilbert order");

    BoxTree again;
    again.build(set.boxes);
    std::vector<std::int32_t> order2;
    again.overlaps(u, [&](std::int32_t item) { order2.push_back(item); });
    CHECK(order == order2);
}

// ---------------------------------------------------------------- one set

Tally g_join2, g_rebuild;

void runSet(const ItemSet& set, Rng& rng, int queries, Tally& ov, Tally& col, Tally& join,
            Tally& near, long& ties)
{
    BoxTree tree;
    tree.build(set.boxes);
    checkStructure(set, tree);
    if (set.boxes.empty()) {
        int calls = 0;
        CHECK(tree.overlaps(box(-1, -1, 1, 1), [&](std::int32_t) { ++calls; }));
        CHECK(tree.column(0.0, [&](std::int32_t) { ++calls; }));
        CHECK(tree.selfJoin(1.0, [&](std::int32_t, std::int32_t) { ++calls; }));
        CHECK(tree.join(tree, 1.0, [&](std::int32_t, std::int32_t) { ++calls; }));
        checkJoins(set, tree, rng, g_join2);
        CHECK(tree.nearest(pt(0, 0), -1.0, [&](std::int32_t) { ++calls; return 0.0; }).item == -1);
        CHECK(!tree.anyCloser(pt(0, 0), 1.0, 0, [&](std::int32_t) { ++calls; return 0.0; }));
        CHECK(calls == 0);
        return;
    }
    checkOverlaps(set, tree, rng, queries, ov);
    checkColumn(set, tree, rng, queries, col);
    if (set.boxes.size() <= 3000) {
        const Box all = set.boxes.empty() ? Box() : unionOf(set.boxes);
        const double ext = set.boxes.empty() ? 1.0 : (all.xmax - all.xmin) + (all.ymax - all.ymin);
        checkSelfJoin(set, tree, 0.0, join);
        checkSelfJoin(set, tree, ext * 1e-3, join);
        checkSelfJoin(set, tree, -ext * 1e-4, join);
    }
    if (!set.boxes.empty())
        checkNearest(set, tree, rng, queries, near, ties);
    checkStops(set, tree);
    checkJoins(set, tree, rng, g_join2);
    checkRebuild(set, rng, g_rebuild);
}

// ---------------------------------------------------------------- B3.8

double ms(std::chrono::steady_clock::duration d)
{
    return std::chrono::duration<double, std::milli>(d).count();
}

// The reference loop and kReferenceMs are those of timing.h: the fastest reference loop of the
// rounds of a measurement says whether the host was the quiet reference PC. It is not
// part of the measure (see ChunkMeasure).

// The measure of a timed piece of work. The work is
// cut into chunks of a millisecond or so, each timed on its own, and run in rounds: a round
// runs every chunk once, in order, as one run of the work does. The measure is the sum over
// the chunks of the fastest time of each,
//
//     S = sum_c min_k t(k, c).
//
// Let q_c be the least time chunk c takes on the reference PC with nothing else running.
// Load (other processes, preemption, shared cores and caches, a lower clock) only ever makes
// a run longer, so t(k, c) >= q_c in every round, and S >= sum_c q_c whatever the load and
// however many rounds are run. S within the budget therefore shows that the code meets it.
// No other time enters S: the reference loop is timed too, but only to report how loaded
// the machine was; dividing by it let a burst of load on the reference lower the
// measure under sum_c q_c (B3.9). More rounds can only lower S towards sum_c q_c, so the
// rounds go on past minRounds while S is over the budget, until maxSeconds. A chunk is short
// against a time slice of the scheduler, so most of its runs are not preempted.
struct ChunkMeasure {
    std::vector<double> fastest;     // per chunk, HUGE_VAL before its first run
    int rounds = 0;

    explicit ChunkMeasure(std::size_t chunks) : fastest(chunks, HUGE_VAL) {}
    void add(std::size_t chunk, double t) { fastest[chunk] = std::min(fastest[chunk], t); }
    double value() const
    {
        double s = 0.0;
        for (double t : fastest)
            s += t;
        return s;
    }
};

struct Timed {
    double measure = HUGE_VAL;       // S above
    int rounds = 0;
    double slowdown = 0.0;           // fastest reference loop of the rounds / kReferenceMs
};

// runChunk(c) runs chunk c of the work and returns its time in ms.
template <class RunChunk>
Timed timeChunks(std::size_t chunks, int minRounds, double budget, RunChunk&& runChunk)
{
    using clock = std::chrono::steady_clock;
    const double maxSeconds = 30.0;
    const auto start = clock::now();
    ChunkMeasure m(chunks);
    double reference = HUGE_VAL;
    for (;;) {
        reference = std::min(reference, referenceLoop());
        for (std::size_t c = 0; c < chunks; ++c)
            m.add(c, runChunk(c));
        ++m.rounds;
        if (m.rounds >= minRounds &&
            (m.value() <= budget || ms(clock::now() - start) > 1000.0 * maxSeconds))
            break;
    }
    Timed out;
    out.measure = m.value();
    out.rounds = m.rounds;
    out.slowdown = reference / kReferenceMs;
    return out;
}

// B3.9: the measure is never below the intrinsic cost sum_c q_c, under any load. Runs are
// simulated (no clock): 100 chunks of known cost q_c, seven rounds, and a load that adds to
// every run of a chunk and of the reference loop: none, a steady slowdown, preemption of
// random chunks, bursts on the reference loop only (the case where a plain minimum fails:
// the reference 3.4 times slower, the work hardly), and random mixtures of all of these.
// The plain measure, min over rounds of min(T, T kReferenceMs / r) for the whole work T
// with the mean r of the reference loops around it, is printed beside it on the same runs.
void measureUnderLoad(Rng& rng)
{
    const std::size_t chunks = 100;
    const int rounds = 7;
    double worstNew = HUGE_VAL, worstOld = HUGE_VAL;
    int cases = 0;
    for (int pattern = 0; pattern < 5; ++pattern) {
        for (int trial = 0; trial < 200; ++trial) {
            std::vector<double> q(chunks);
            double intrinsic = 0.0;
            for (double& x : q)
                x = rng.uniform(0.2, 3.0);
            for (double x : q)
                intrinsic += x;
            ChunkMeasure m(chunks);
            double oldMeasure = HUGE_VAL;
            double referenceBefore = kReferenceMs * (pattern == 3 ? 3.4 : 1.0);
            for (int k = 0; k < rounds; ++k) {
                const double steady = pattern == 1 || pattern == 4 ? rng.uniform(1.0, 3.0) : 1.0;
                double whole = 0.0;
                for (std::size_t c = 0; c < chunks; ++c) {
                    double t = q[c] * steady;
                    if ((pattern == 2 || pattern == 4) && rng.coin(0.3))
                        t += rng.uniform(0.0, 20.0);                 // preempted
                    if (pattern == 3)
                        t = q[c] * rng.uniform(1.0, 1.05);           // the work hardly slowed
                    if (pattern == 4 && rng.coin(0.05))
                        t *= rng.uniform(1.0, 50.0);                 // a long stall
                    m.add(c, t);
                    whole += t;
                }
                double referenceAfter = kReferenceMs * steady;
                if (pattern == 3)
                    referenceAfter = kReferenceMs * 3.4;             // bursts on the reference
                else if (pattern == 4 && rng.coin(0.5))
                    referenceAfter *= rng.uniform(1.0, 5.0);
                const double r = 0.5 * (referenceBefore + referenceAfter);
                oldMeasure = std::min(oldMeasure, std::min(whole, whole * (kReferenceMs / r)));
                referenceBefore = referenceAfter;
            }
            worstNew = std::min(worstNew, m.value() / intrinsic);
            worstOld = std::min(worstOld, oldMeasure / intrinsic);
            ++cases;
        }
    }
    std::printf("B3.9: %d simulated loads; the measure is at least %.4f of the intrinsic cost "
                "(the plain measure on the same runs: %.4f)\n",
                cases, worstNew, worstOld);
    GUARANTEE_AT_LEAST("B3.9 measure / intrinsic cost, under load", worstNew, 1.0);
}

// B3.12: the verdict of a timing gate (timing.h), without a clock. With the gates on, a time
// within its budget is decided (it passes) on any host; a time over it fails on a host whose fastest
// reference loop is at most kQuietSlowdown times its quiet time (the quiet reference PC),
// and is not decided (a skip) on a slower or loaded host: a slower x86 host under load, 4.4
// times slower, B3.8 at 283 ms of 200. With the gates off nothing is decided. The report's figures,
// the edges, and the gate itself run on a copy of the harness state.
void timingVerdicts()
{
    long faults = 0;
    struct Row {
        bool on;
        double slowdown, measured;
        TimingVerdict want;
    };
    const double over = 283.0, within = 150.0, budget = 200.0;
    const double nan = std::nan("");
    // The cores of the quiet reference PC: a performance core reads 1.02 to 1.08, an
    // efficiency core 2.514 to 2.554; over its budget on either the gate fails (with a bound of 1.5
    // a C4.6 time of 21 us of 20 on an efficiency core, read 2.52, would not be decided).
    const Row rows[] = {{true, 1.0, over, TimingVerdict::Decide},
                        {true, 1.04, over, TimingVerdict::Decide},
                        {true, 1.08, over, TimingVerdict::Decide},
                        {true, 2.52, over, TimingVerdict::Decide},
                        {true, 2.554, over, TimingVerdict::Decide},
                        {true, kQuietSlowdown, over, TimingVerdict::Decide},
                        {true, std::nextafter(kQuietSlowdown, HUGE_VAL), over, TimingVerdict::Loaded},
                        {true, 4.4, over, TimingVerdict::Loaded},
                        {true, HUGE_VAL, over, TimingVerdict::Loaded},
                        {true, nan, over, TimingVerdict::Loaded},
                        {true, 4.4, within, TimingVerdict::Decide},
                        {true, 4.4, budget, TimingVerdict::Decide},
                        {true, 4.4, std::nextafter(budget, 300.0), TimingVerdict::Loaded},
                        {true, 4.4, nan, TimingVerdict::Decide},
                        {false, 1.0, over, TimingVerdict::GatesOff},
                        {false, 4.4, within, TimingVerdict::GatesOff}};
    for (const Row& r : rows)
        if (timingVerdict(r.on, r.slowdown, r.measured, budget) != r.want)
            ++faults;
    if (timingVerdict(true, 2.52, 21.0, 20.0) != TimingVerdict::Decide)   // C4.6 on an efficiency core
        ++faults;
    // The probe of the slowdown next to a measurement keeps its fastest sample; with no sample
    // the host is not known to be quiet.
    {
        SlowdownProbe p;
        if (!(p.slowdown() == HUGE_VAL))
            ++faults;
        p.best = 1.2 * kReferenceMs;
        p.sample(1);
        if (!(p.slowdown() <= 1.2))
            ++faults;
    }
    const State saved = state();
    auto run = [&](double slowdown, double measured, long& failures, long& skips, long& cases) {
        state() = saved;
        state().printed = maxPrintedFailures + 1;   // a planted failure is not printed
        timingGateAs(timingVerdict(true, slowdown, measured, budget), "B3.12 probe", measured, budget, slowdown, __FILE__,
                     __LINE__);
        failures = state().failures - saved.failures;
        skips = state().skips - saved.skips;
        const auto it = state().guarantees.find("B3.12 probe");
        cases = it == state().guarantees.end() ? 0 : it->second.cases;
    };
    long f1, s1, c1, f2, s2, c2, f3, s3, c3, f4, s4, c4;
    run(4.4, over, f1, s1, c1);     // loaded, over: not decided
    run(1.0, over, f2, s2, c2);     // quiet, over: fails
    run(4.4, within, f3, s3, c3);   // loaded, within: passes
    run(2.52, over, f4, s4, c4);    // an efficiency core of the quiet PC, over: fails
    state() = saved;
    const bool loadedSkips = f1 == 0 && s1 == 1 && c1 == 0;
    const bool quietFails = f2 == 1 && s2 == 0 && c2 == 1 && f4 == 1 && s4 == 0 && c4 == 1;
    const bool loadedPasses = f3 == 0 && s3 == 0 && c3 == 1;
    if (!loadedSkips || !quietFails || !loadedPasses)
        ++faults;
    std::printf("B3.12: kQuietSlowdown %.2f; 283 ms of 200 on a host 4.4 times slower: %s; on a quiet host: %s; 150 ms "
                "of 200 on the loaded host: %s\n",
                kQuietSlowdown, loadedSkips ? "not decided (skip)" : "WRONG", quietFails ? "fails" : "WRONG",
                loadedPasses ? "passes" : "WRONG");
    GUARANTEE("B3.12 timing gate verdict faults", static_cast<double>(faults), 0.0);
}

void timing(const ItemSet& set, const char* id)
{
    using clock = std::chrono::steady_clock;
    // Budgets: about 3 ms for the pieces and the tree of 28,000
    // pieces (scaled to the segment count), and 28,000 anyCloser queries in 15 ms (0.54
    // microseconds each). Section 10 gives no figure for nearest; the budget of this stage is
    // 2 microseconds per query.
    const double buildBudget = 3.0 * static_cast<double>(set.boxes.size()) / 28000.0;
    const double nearestBudget = 200.0;
    const double anyBudget = 100000.0 * 15.0 / 28000.0;

    BoxTree tree;
    // The build is one chunk of about a millisecond.
    const Timed build = timeChunks(1, 15, buildBudget, [&](std::size_t) {
        const auto t0 = clock::now();
        tree.build(set.boxes);
        return ms(clock::now() - t0);
    });
    const Box all = unionOf(set.boxes);
    const double ext = std::max(all.xmax - all.xmin, all.ymax - all.ymin);
    Rng rng(77);
    std::vector<Point> pts(100000);
    for (Point& p : pts) {
        // Near the outline, where the queries of an offset and of a lead test are.
        const detail::Seg& g = set.segs[static_cast<std::size_t>(rng.range(0, static_cast<int>(set.segs.size()) - 1))];
        p = pt(g.a.x + rng.uniform(-0.02, 0.02) * ext, g.a.y + rng.uniform(-0.02, 0.02) * ext);
    }
    // 100,000 queries in 100 chunks of 1,000, at least seven rounds (timeChunks).
    const std::size_t chunks = 100, perChunk = pts.size() / chunks;
    std::vector<long> found(chunks, 0), closer(chunks, 0);
    // anyCloser at a distance of the size of a tool radius (3 mm on a part of 350 mm).
    const double d = ext * (3.0 / 350.0);
    const Timed nearestMs = timeChunks(chunks, 7, nearestBudget, [&](std::size_t c) {
        long n = 0;
        const auto t1 = clock::now();
        for (std::size_t i = c * perChunk; i < (c + 1) * perChunk; ++i) {
            const Point& p = pts[i];
            const BoxTree::Hit h =
                tree.nearest(p, -1.0, [&](std::int32_t item) { return itemDistance(set, item, p); });
            n += h.item >= 0 ? 1 : 0;
        }
        const double t = ms(clock::now() - t1);
        found[c] = n;
        return t;
    });
    const Timed anyMs = timeChunks(chunks, 7, anyBudget, [&](std::size_t c) {
        long n = 0;
        const auto t1 = clock::now();
        for (std::size_t i = c * perChunk; i < (c + 1) * perChunk; ++i) {
            const Point& p = pts[i];
            n += tree.anyCloser(p, d, -1, [&](std::int32_t item) { return itemDistance(set, item, p); }) ? 1 : 0;
        }
        const double t = ms(clock::now() - t1);
        closer[c] = n;
        return t;
    });
    long foundAll = 0, closerAll = 0;
    for (std::size_t c = 0; c < chunks; ++c) {
        foundAll += found[c];
        closerAll += closer[c];
    }
    CHECK(foundAll == 100000);
    std::printf("%s: %zu segments, build %.3f ms, 100000 nearest %.2f ms, 100000 anyCloser %.2f ms (%ld true)\n",
                set.name.c_str(), set.boxes.size(), build.measure, nearestMs.measure, anyMs.measure, closerAll);
    std::printf("%s: rounds %d, %d, %d; the machine was %.2f, %.2f, %.2f times slower than quiet "
                "(fastest reference loop; not part of the measure, it says only whether the host was quiet)\n",
                set.name.c_str(), build.rounds, nearestMs.rounds, anyMs.rounds, build.slowdown,
                nearestMs.slowdown, anyMs.slowdown);
    const std::string base(id);
    // The budgets are those of the quiet reference PC (CAMCLIP_TIMING_GATES; timing.h):
    // a time within its budget passes; one over it fails there, and is printed against it on a host
    // whose every reference loop of the rounds was over kQuietSlowdown times its quiet time, as with
    // the gates off (Debug, paranoid, other hosts).
    TIMING_GATE(base + " build [ms]", build.measure, buildBudget, build.slowdown);
    TIMING_GATE(base + " 1e5 nearest [ms]", nearestMs.measure, nearestBudget, nearestMs.slowdown);
    TIMING_GATE(base + " 1e5 anyCloser [ms]", anyMs.measure, anyBudget, anyMs.slowdown);
}

// The reference loop on its own, so that kReferenceMs can be read off on a quiet machine:
// t_boxtree 0 0 calibrate.
void calibrate()
{
    double best = HUGE_VAL;
    for (int k = 0; k < 200; ++k)
        best = std::min(best, referenceLoop());
    std::printf("reference loop: fastest of 200 runs %.4f ms (kReferenceMs = %.4f)\n", best, kReferenceMs);
}

ItemSet drawingSet(const char* file, bool& ok)
{
    ItemSet s;
    const std::string path = std::string(sampleDir()) + "/" + file;
    ok = false;
    if (!fileExists(path.c_str()))
        return s;
    DxfDrawing d;
    std::string error;
    if (!readDxf(path, d, &error))
        return s;
    Paths paths;
    for (const DxfContour& c : d.contours)
        paths.push_back(c.path);
    s = segmentSet(file, paths);
    ok = true;
    return s;
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 3, 1);
    if (argc > 3 && std::string(argv[3]) == "calibrate") {
        calibrate();
        return 0;
    }
    Rng rng(args.seed);
    const int scale = static_cast<int>(std::max(1L, args.count));

    std::vector<ItemSet> sets;
    const int sizes[] = {0, 1, 2, 15, 16, 17, 255, 256, 257, 1000, 4097};
    for (int n : sizes)
        sets.push_back(randomBoxes(rng, n, 1000.0));
    {
        ItemSet s;
        s.name = "all equal";
        for (int i = 0; i < 300; ++i)
            s.boxes.push_back(box(1.0, 2.0, 3.0, 4.0));
        sets.push_back(s);
        ItemSet pts;
        pts.name = "one point, repeated";
        for (int i = 0; i < 40; ++i)
            pts.boxes.push_back(box(-5.0, 7.0, -5.0, 7.0));
        sets.push_back(pts);
    }
    {
        // The boxes of segments at the upper edge of the input domain (options.h); the
        // tiny boxes stand for small segments of a path inside it.
        ItemSet big = randomBoxes(rng, 500, 0x1p+250);
        big.name = "boxes at 2^250";
        sets.push_back(big);
        ItemSet tiny = randomBoxes(rng, 500, 1e-300);
        tiny.name = "boxes at 1e-300";
        sets.push_back(tiny);
    }
    {
        // A grid of unit squares: many equal distances (ties) and shared edges and corners.
        ItemSet grid;
        grid.name = "unit grid";
        for (int i = 0; i < 30; ++i)
            for (int j = 0; j < 30; ++j)
                grid.boxes.push_back(box(i, j, i + 1, j + 1));
        sets.push_back(grid);
    }
    for (int k = 0; k < 6; ++k) {
        Paths loops;
        for (int j = 0; j < 4; ++j) {
            const Paths w = randomLoopWithHoles(rng, rng.range(3, 200), pt(rng.uniform(-50, 50), rng.uniform(-50, 50)),
                                                5.0, 40.0, 0.4, 3);
            loops.insert(loops.end(), w.begin(), w.end());
        }
        sets.push_back(segmentSet("line-arc loops " + std::to_string(k), loops));
    }
    sets.push_back(segmentSet("crossing loop", Paths(1, randomCrossingLoop(rng, 400, box(-10, -10, 10, 10), 0.5))));
    {
        ItemSet outline = segmentSet("digitised outline", Paths(1, genDigitisedOutline(5, 4000)));
        sets.push_back(outline);
    }

    Tally ov, col, join, near;
    long ties = 0;
    for (const ItemSet& set : sets)
        runSet(set, rng, 120 * scale, ov, col, join, near, ties);

    bool haveBird1 = false, haveBird2 = false;
    const ItemSet bird1 = drawingSet("bird1.dxf", haveBird1);
    const ItemSet bird2 = drawingSet("bird2.dxf", haveBird2);
    if (haveBird1) {
        CHECK(bird1.boxes.size() == 18684);
        runSet(bird1, rng, 60 * scale, ov, col, join, near, ties);
    } else {
        SKIP("bird1.dxf is missing from the sample directory; the stand-in is timed instead");
    }
    if (haveBird2)
        runSet(bird2, rng, 30 * scale, ov, col, join, near, ties);
    else
        SKIP("bird2.dxf is missing from the sample directory");

    std::printf("B3.4: %ld queries with equal nearest distances (ties)\n", ties);
    CHECK(ties > 0);
    GUARANTEE("B3.1 overlaps mismatches", static_cast<double>(ov.mismatches), 0.0);
    GUARANTEE("B3.2 selfJoin mismatches", static_cast<double>(join.mismatches), 0.0);
    GUARANTEE("B3.3 column mismatches", static_cast<double>(col.mismatches), 0.0);
    GUARANTEE("B3.4/5 nearest, anyCloser mismatches", static_cast<double>(near.mismatches), 0.0);
    GUARANTEE("B3.10 join mismatches", static_cast<double>(g_join2.mismatches), 0.0);
    GUARANTEE("B3.11 rebuild mismatches", static_cast<double>(g_rebuild.mismatches), 0.0);
    std::printf("cases: join %ld, rebuild %ld\n", g_join2.cases, g_rebuild.cases);
    std::printf("cases: overlaps %ld, selfJoin %ld, column %ld, nearest and anyCloser %ld\n", ov.cases,
                join.cases, col.cases, near.cases);

    measureUnderLoad(rng);
    timingVerdicts();
    if (haveBird1)
        timing(bird1, "B3.8 bird1");
    timing(segmentSet("stand-in outline", Paths(1, genDigitisedOutline(1))), "B3.8 stand-in");
    return finish();
}
