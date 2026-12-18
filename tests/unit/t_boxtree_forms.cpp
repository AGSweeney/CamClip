// CamClip v1. SPDX-License-Identifier: MIT
//
// The template forms of the box tree contract (src/index/boxtree.h). Every kind of
// callable must compile and reach the query: a lambda (named, const, temporary), an object
// with state (which must not be copied), a std::function, a pointer to a function, a function
// given by its name, and callbacks that return void, bool or something that converts to bool.
//
//   B0.1  the items each form reports against the comparisons written out in the header
//
// The function-pointer members are implemented by the index module in boxtree.cpp.
// Until that file exists this test supplies the brute-force definitions of the contract, so
// that the forms can be run now; once it exists the real tree is linked and the same checks
// run against it (t_boxtree is the test of the tree itself).

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <initializer_list>
#include <limits>
#include <vector>

#include "check.h"
#include "gen.h"
#include "index/boxtree.h"

using namespace camclip;
using camclip::detail::BoxTree;
using camclip::test::Rng;

#if !__has_include("index/boxtree.cpp")

// The contract by brute force: items in the order given, every comparison as in the header.
namespace camclip {
namespace detail {

void BoxTree::build(const Box* boxes, std::size_t count)
{
    clear();
    m_box.assign(boxes, boxes + count);
    for (std::size_t i = 0; i < count; ++i) {
        m_item.push_back(static_cast<std::int32_t>(i));
        m_slot.push_back(static_cast<std::int32_t>(i));
    }
}

void BoxTree::clear()
{
    m_box.clear();
    m_level.clear();
    m_item.clear();
    m_slot.clear();
}

Box BoxTree::bounds() const
{
    Box b;
    for (std::size_t i = 0; i < m_box.size(); ++i) {
        const Box& q = m_box[i];
        if (i == 0) {
            b = q;
            continue;
        }
        b.xmin = std::min(b.xmin, q.xmin);
        b.ymin = std::min(b.ymin, q.ymin);
        b.xmax = std::max(b.xmax, q.xmax);
        b.ymax = std::max(b.ymax, q.ymax);
    }
    return b;
}

bool BoxTree::overlaps(const Box& query, ItemFn f, void* ctx) const
{
    for (std::size_t i = 0; i < m_box.size(); ++i)
        if (meet(m_box[i], query) && !f(ctx, static_cast<std::int32_t>(i)))
            return false;
    return true;
}

bool BoxTree::selfJoin(double grow, PairFn f, void* ctx) const
{
    for (std::size_t a = 0; a < m_box.size(); ++a)
        for (std::size_t b = a + 1; b < m_box.size(); ++b)
            if (meet(grown(m_box[a], grow), grown(m_box[b], grow))
                && !f(ctx, static_cast<std::int32_t>(a), static_cast<std::int32_t>(b)))
                return false;
    return true;
}

bool BoxTree::column(double x, ItemFn f, void* ctx) const
{
    for (std::size_t i = 0; i < m_box.size(); ++i)
        if (m_box[i].xmin <= x && x <= m_box[i].xmax && !f(ctx, static_cast<std::int32_t>(i)))
            return false;
    return true;
}

BoxTree::Hit BoxTree::nearest(Point, double cutoff, DistFn dist, void* ctx) const
{
    Hit hit;
    for (std::size_t i = 0; i < m_box.size(); ++i) {
        const double d = dist(ctx, static_cast<std::int32_t>(i));
        if (cutoff >= 0.0 && d > cutoff)
            continue;
        if (d < hit.distance) {
            hit.item = static_cast<std::int32_t>(i);
            hit.distance = d;
        }
    }
    return hit;
}

bool BoxTree::anyCloser(Point, double limit, std::int32_t, DistFn dist, void* ctx) const
{
    for (std::size_t i = 0; i < m_box.size(); ++i)
        if (dist(ctx, static_cast<std::int32_t>(i)) < limit)
            return true;
    return false;
}

} // namespace detail
} // namespace camclip

#endif

namespace {

std::vector<Box> g_boxes;
Box g_query;
Point g_point;
std::vector<std::int32_t> g_seen;
std::vector<std::int64_t> g_pairs;
long g_calls = 0;

std::int64_t pairKey(std::int32_t a, std::int32_t b)
{
    return static_cast<std::int64_t>(a) * 1000000 + b;
}

// Distance from g_point to the centre of the box plus half its diagonal: never below the
// distance to the box, as the contract asks of a distance callback.
double centreDistance(std::int32_t item)
{
    const Box& b = g_boxes[static_cast<std::size_t>(item)];
    return std::hypot(0.5 * (b.xmin + b.xmax) - g_point.x, 0.5 * (b.ymin + b.ymax) - g_point.y)
           + 0.5 * std::hypot(b.xmax - b.xmin, b.ymax - b.ymin);
}

// Functions passed by name and by pointer, of every return kind.
bool freeItem(std::int32_t item)
{
    g_seen.push_back(item);
    return true;
}
void freeItemVoid(std::int32_t item)
{
    g_seen.push_back(item);
}
int freeItemInt(std::int32_t item)
{
    g_seen.push_back(item);
    return 7;                                   // not 0: go on
}
bool freeItemNoexcept(std::int32_t item) noexcept
{
    g_seen.push_back(item);
    return true;
}
int freeItemStopAtThird(std::int32_t item)
{
    g_seen.push_back(item);
    return g_seen.size() < 3 ? 1 : 0;           // 0 stops the query
}
bool freePair(std::int32_t a, std::int32_t b)
{
    g_pairs.push_back(pairKey(a, b));
    return true;
}
void freePairVoid(std::int32_t a, std::int32_t b)
{
    g_pairs.push_back(pairKey(a, b));
}
long freePairLong(std::int32_t a, std::int32_t b)
{
    g_pairs.push_back(pairKey(a, b));
    return 1L;
}
double freeDist(std::int32_t item)
{
    ++g_calls;
    return centreDistance(item);
}

// An object with state and a non-const call operator: it must be used where it is.
struct Collector {
    std::vector<std::int32_t> seen;
    bool operator()(std::int32_t item)
    {
        seen.push_back(item);
        return true;
    }
    Collector() = default;
    Collector(const Collector&) = delete;
    Collector& operator=(const Collector&) = delete;
};

// A result that converts to bool only explicitly.
struct Verdict {
    bool go;
    explicit operator bool() const { return go; }
};

std::vector<std::int32_t> sorted(std::vector<std::int32_t> v)
{
    std::sort(v.begin(), v.end());
    return v;
}
std::vector<std::int64_t> sorted(std::vector<std::int64_t> v)
{
    std::sort(v.begin(), v.end());
    return v;
}

double mismatch(const std::vector<std::int32_t>& got, const std::vector<std::int32_t>& want)
{
    return sorted(got) == want ? 0.0 : 1.0;
}
double mismatch(const std::vector<std::int64_t>& got, const std::vector<std::int64_t>& want)
{
    return sorted(got) == want ? 0.0 : 1.0;
}

void forms(std::uint64_t seed, long count)
{
    Rng master(seed);
    for (long round = 0; round < count; ++round) {
        Rng rng = master.fork(static_cast<std::uint64_t>(round));
        const int n = rng.range(0, 60);
        g_boxes.clear();
        for (int i = 0; i < n; ++i) {
            // Whole coordinates, so that shared edges and corners occur.
            Box b;
            b.xmin = rng.range(-10, 10);
            b.ymin = rng.range(-10, 10);
            b.xmax = b.xmin + rng.range(0, 4);
            b.ymax = b.ymin + rng.range(0, 4);
            g_boxes.push_back(b);
        }
        g_query.xmin = rng.range(-10, 10);
        g_query.ymin = rng.range(-10, 10);
        g_query.xmax = g_query.xmin + rng.range(0, 8);
        g_query.ymax = g_query.ymin + rng.range(0, 8);
        g_point.x = rng.uniform(-12, 12);
        g_point.y = rng.uniform(-12, 12);
        const double x = rng.range(-10, 10);
        const double grow = 0.5 * rng.range(0, 2);

        BoxTree tree;
        tree.build(g_boxes);
        const BoxTree& t = tree;

        // What the header says each query reports.
        std::vector<std::int32_t> wantOverlap, wantColumn;
        std::vector<std::int64_t> wantPairs;
        std::int32_t wantNearest = -1;
        double wantDistance = std::numeric_limits<double>::infinity();
        for (int i = 0; i < n; ++i) {
            const Box& b = g_boxes[static_cast<std::size_t>(i)];
            if (BoxTree::meet(b, g_query))
                wantOverlap.push_back(i);
            if (b.xmin <= x && x <= b.xmax)
                wantColumn.push_back(i);
            for (int j = i + 1; j < n; ++j)
                if (BoxTree::meet(BoxTree::grown(b, grow),
                                  BoxTree::grown(g_boxes[static_cast<std::size_t>(j)], grow)))
                    wantPairs.push_back(pairKey(i, j));
            const double d = centreDistance(i);
            if (d < wantDistance) {
                wantDistance = d;
                wantNearest = i;
            }
        }
        const char* const id = "B0.1 template forms that report other items than the contract";

        // ---- overlaps and column: one argument.
        // A function by its name, and a pointer to it.
        g_seen.clear();
        CHECK(t.overlaps(g_query, freeItem));
        GUARANTEE(id, mismatch(g_seen, wantOverlap), 0.0);
        g_seen.clear();
        CHECK(t.overlaps(g_query, &freeItem));
        GUARANTEE(id, mismatch(g_seen, wantOverlap), 0.0);
        g_seen.clear();
        CHECK(t.column(x, freeItem));
        GUARANTEE(id, mismatch(g_seen, wantColumn), 0.0);
        bool (*pointer)(std::int32_t) = freeItem;
        g_seen.clear();
        CHECK(t.overlaps(g_query, pointer));
        GUARANTEE(id, mismatch(g_seen, wantOverlap), 0.0);
        bool (&reference)(std::int32_t) = freeItem;
        g_seen.clear();
        CHECK(t.column(x, reference));
        GUARANTEE(id, mismatch(g_seen, wantColumn), 0.0);
        // Returning void, int, and with noexcept in its type.
        g_seen.clear();
        CHECK(t.overlaps(g_query, freeItemVoid));
        GUARANTEE(id, mismatch(g_seen, wantOverlap), 0.0);
        g_seen.clear();
        CHECK(t.overlaps(g_query, freeItemInt));
        GUARANTEE(id, mismatch(g_seen, wantOverlap), 0.0);
        g_seen.clear();
        CHECK(t.column(x, &freeItemInt));
        GUARANTEE(id, mismatch(g_seen, wantColumn), 0.0);
        g_seen.clear();
        CHECK(t.overlaps(g_query, freeItemNoexcept));
        GUARANTEE(id, mismatch(g_seen, wantOverlap), 0.0);
        // A result of 0 stops the query, and the query says so.
        g_seen.clear();
        const bool finished = t.overlaps(g_query, freeItemStopAtThird);
        CHECK(finished == (wantOverlap.size() < 3));
        CHECK(g_seen.size() == std::min<std::size_t>(wantOverlap.size(), 3));
        // Lambdas: named, const, temporary; returning bool, void, int, an explicit bool.
        std::vector<std::int32_t> seen;
        auto named = [&seen](std::int32_t item) {
            seen.push_back(item);
            return true;
        };
        CHECK(t.overlaps(g_query, named));
        GUARANTEE(id, mismatch(seen, wantOverlap), 0.0);
        seen.clear();
        const auto constant = [&seen](std::int32_t item) { seen.push_back(item); };
        CHECK(t.column(x, constant));
        GUARANTEE(id, mismatch(seen, wantColumn), 0.0);
        seen.clear();
        CHECK(t.overlaps(g_query, [&seen](std::int32_t item) {
            seen.push_back(item);
            return 1;
        }));
        GUARANTEE(id, mismatch(seen, wantOverlap), 0.0);
        seen.clear();
        CHECK(t.column(x, [&seen](std::int32_t item) {
            seen.push_back(item);
            return Verdict{true};
        }));
        GUARANTEE(id, mismatch(seen, wantColumn), 0.0);
        seen.clear();
        // A lambda that keeps its own count: mutable, so its call operator is not const.
        long own = 0;
        auto counting = [own, &seen](std::int32_t item) mutable {
            ++own;
            seen.push_back(item);
            return own < 1000000;
        };
        CHECK(t.overlaps(g_query, counting));
        GUARANTEE(id, mismatch(seen, wantOverlap), 0.0);
        // An object with state that cannot be copied: the hits are in the caller's object.
        Collector collector;
        CHECK(t.overlaps(g_query, collector));
        GUARANTEE(id, mismatch(collector.seen, wantOverlap), 0.0);
        // std::function, of a function and of a lambda.
        std::function<bool(std::int32_t)> wrapped = freeItem;
        g_seen.clear();
        CHECK(t.column(x, wrapped));
        GUARANTEE(id, mismatch(g_seen, wantColumn), 0.0);
        seen.clear();
        const std::function<void(std::int32_t)> wrappedVoid = [&seen](std::int32_t item) {
            seen.push_back(item);
        };
        CHECK(t.overlaps(g_query, wrappedVoid));
        GUARANTEE(id, mismatch(seen, wantOverlap), 0.0);

        // ---- selfJoin: two arguments.
        g_pairs.clear();
        CHECK(t.selfJoin(grow, freePair));
        GUARANTEE(id, mismatch(g_pairs, wantPairs), 0.0);
        g_pairs.clear();
        CHECK(t.selfJoin(grow, &freePair));
        GUARANTEE(id, mismatch(g_pairs, wantPairs), 0.0);
        g_pairs.clear();
        CHECK(t.selfJoin(grow, freePairVoid));
        GUARANTEE(id, mismatch(g_pairs, wantPairs), 0.0);
        g_pairs.clear();
        CHECK(t.selfJoin(grow, freePairLong));
        GUARANTEE(id, mismatch(g_pairs, wantPairs), 0.0);
        std::vector<std::int64_t> pairs;
        CHECK(t.selfJoin(grow, [&pairs](std::int32_t a, std::int32_t b) {
            pairs.push_back(pairKey(a, b));
        }));
        GUARANTEE(id, mismatch(pairs, wantPairs), 0.0);
        pairs.clear();
        const bool joined = t.selfJoin(grow, [&pairs](std::int32_t a, std::int32_t b) {
            pairs.push_back(pairKey(a, b));
            return false;                        // stop at the first pair
        });
        CHECK(joined == wantPairs.empty() && pairs.size() == (wantPairs.empty() ? 0u : 1u));

        // ---- nearest and anyCloser: a distance.
        const BoxTree::Hit byName = t.nearest(g_point, -1.0, freeDist);
        const BoxTree::Hit byPointer = t.nearest(g_point, -1.0, &freeDist);
        const BoxTree::Hit byLambda =
            t.nearest(g_point, -1.0, [](std::int32_t item) { return centreDistance(item); });
        const std::function<double(std::int32_t)> wrappedDist = freeDist;
        const BoxTree::Hit byFunction = t.nearest(g_point, -1.0, wrappedDist);
        for (const BoxTree::Hit& hit : {byName, byPointer, byLambda, byFunction})
            GUARANTEE(id, hit.item == wantNearest && (n == 0 || hit.distance == wantDistance) ? 0.0 : 1.0,
                      0.0);
        if (n > 0) {
            const double above = std::nextafter(wantDistance, 1e300);
            CHECK(t.anyCloser(g_point, above, -1, freeDist));
            CHECK(t.anyCloser(g_point, above, 0, &freeDist));
            CHECK(!t.anyCloser(g_point, wantDistance, -1, freeDist));
            CHECK(!t.anyCloser(g_point, wantDistance, n - 1,
                               [](std::int32_t item) { return centreDistance(item); }));
            CHECK(t.anyCloser(g_point, above, -1, wrappedDist));
        } else {
            CHECK(!t.anyCloser(g_point, 1e300, -1, freeDist));
        }
    }
    CHECK(g_calls > 0 || count == 0);
}

} // namespace

int main(int argc, char** argv)
{
    const camclip::test::Args args = camclip::test::parseArgs(argc, argv, 20261129, 2000);
    forms(args.seed, args.count);
    return camclip::test::finish();
}
