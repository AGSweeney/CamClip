// CamClip v1. SPDX-License-Identifier: MIT
//
// The packed Hilbert R-tree. The contract, and the comparisons every
// result is defined by, are in boxtree.h.
//
// Pruning is exact, not approximate:
//
//   - The box of a node is the union of the boxes below it, formed with min and max, which
//     round nothing. meet() and the column test are monotone under containment, and so is
//     grown(): x - g and x + g are monotone in x under rounding. A subtree is therefore
//     skipped only when no item in it can pass the test of the header.
//   - nearest() and anyCloser() skip a subtree on a lower bound of the distance from the
//     query point to its box that is rounded down (lowerSquare below), and the callback
//     promises a distance that is never below the distance to the box of the item.

#include "index/boxtree.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>

namespace camclip {
namespace detail {

namespace {

constexpr int kMaxLevels = 10;               // count < 2^31 gives at most 9
constexpr int kItemStack = BoxTree::FanOut * kMaxLevels;
constexpr int kPairStack = BoxTree::FanOut * BoxTree::FanOut * kMaxLevels;

// The Hilbert index of (x, y) on a grid of 2^16 by 2^16 cells, the textbook form bit for bit:
//
//   d = 0; for s = 2^15 down to 1: rx = bit s of x, ry = bit s of y; d += s^2 ((3 rx) ^ ry);
//   if ry == 0 { if rx == 1 { x = n - 1 - x; y = n - 1 - y; } swap x and y; }
//
// The reflections and exchanges made so far act on the bits still to come as one of four maps:
// both coordinates complemented or not (c), exchanged or not (w); a reflection toggles c, an
// exchange w, and the two commute. So the code is read off a table, four bits of x and y at a
// time: for each state (c, w) and each 4-bit pair, the 8 bits of d and the
// state after them, made by the loop above on those bits. Checked against the loop on every
// (x, y) of the grid.
struct HilbertTable {
    std::uint8_t digits[4][16][16];
    std::uint8_t next[4][16][16];
};

constexpr HilbertTable makeHilbertTable()
{
    HilbertTable t{};
    for (unsigned st = 0; st < 4; ++st)
        for (unsigned xn = 0; xn < 16; ++xn)
            for (unsigned yn = 0; yn < 16; ++yn) {
                unsigned c = st & 1u, w = (st >> 1) & 1u, d = 0;
                for (int b = 3; b >= 0; --b) {
                    const unsigned bx = (xn >> b) & 1u, by = (yn >> b) & 1u;
                    const unsigned rx = (w ? by : bx) ^ c, ry = (w ? bx : by) ^ c;
                    d = (d << 2) | ((3u * rx) ^ ry);
                    if (ry == 0) {
                        if (rx == 1)
                            c ^= 1u;
                        w ^= 1u;
                    }
                }
                t.digits[st][xn][yn] = static_cast<std::uint8_t>(d);
                t.next[st][xn][yn] = static_cast<std::uint8_t>(c | (w << 1));
            }
    return t;
}

constexpr HilbertTable kHilbert = makeHilbertTable();

std::uint32_t hilbert(std::uint32_t x, std::uint32_t y)
{
    std::uint32_t d = 0, st = 0;
    for (int shift = 12; shift >= 0; shift -= 4) {
        const std::uint32_t xn = (x >> shift) & 15u, yn = (y >> shift) & 15u;
        d = (d << 8) | kHilbert.digits[st][xn][yn];
        st = kHilbert.next[st][xn][yn];
    }
    return d;
}

// The cell of v in [lo, hi] on 2^16 cells. Halves are used so that no difference of two
// finite doubles overflows.
std::uint32_t cell(double v, double lo, double hi)
{
    const double range = 0.5 * hi - 0.5 * lo;
    if (!(range > 0.0))
        return 0;
    const double f = (0.5 * v - 0.5 * lo) / range;
    double q = std::floor(f * 65535.0);
    if (!(q >= 0.0))
        q = 0.0;
    if (q > 65535.0)
        q = 65535.0;
    return static_cast<std::uint32_t>(q);
}

Box unite(const Box& a, const Box& b)
{
    Box r;
    r.xmin = std::min(a.xmin, b.xmin);
    r.ymin = std::min(a.ymin, b.ymin);
    r.xmax = std::max(a.xmax, b.xmax);
    r.ymax = std::max(a.ymax, b.ymax);
    return r;
}

// Distances are compared squared, so that a node costs no root. With D the exact distance
// from p to a box:
//
//   lowerSquare(p, box) <= D^2         each gap is off by half a unit relative, its square
//                                      and the sum by under 4.1 units: lowered by 2^-48 (32
//                                      units); an underflowing square is off by half the
//                                      smallest subnormal at most, which upperSquare absorbs
//   upperSquare(d) >= d^2              raised by 2^-48 relative and 8 smallest subnormals
//
// so lowerSquare(p, box) > upperSquare(d) proves D > d, and lowerSquare >= upperSquare
// proves D >= d. An overflowing square is infinite: it proves D > d for every d whose upper
// square is finite, and nothing is concluded against an infinite upper square.
constexpr double kDenormMin = 4.9406564584124654e-324;

inline double lowerSquare(Point p, const Box& b)
{
    // Without branches: at most one of the two differences of an axis is positive.
    const double dx = std::max(std::max(b.xmin - p.x, p.x - b.xmax), 0.0);
    const double dy = std::max(std::max(b.ymin - p.y, p.y - b.ymax), 0.0);
    return (dx * dx + dy * dy) * (1.0 - 0x1p-48);
}

double upperSquare(double d)
{
    if (!(d >= 0.0))
        return d != d ? HUGE_VAL : 0.0;      // NaN: nothing is pruned
    return d * d * (1.0 + 0x1p-48) + 8.0 * kDenormMin;
}

// The node can hold nothing at distance d or below.
bool beyond(double lower, double upper)
{
    return upper < HUGE_VAL && lower > upper;
}

// The node can hold nothing below distance d.
bool notBelow(double lower, double upper)
{
    return upper < HUGE_VAL && lower >= upper;
}

struct Node {
    std::int32_t  level;
    std::uint32_t index;
};

// Some boxes of one group, by coordinate, for the joins of two groups.
struct Group {
    double        xmin[BoxTree::FanOut], ymin[BoxTree::FanOut], xmax[BoxTree::FanOut], ymax[BoxTree::FanOut];
    std::uint32_t at[BoxTree::FanOut];
    int           n = 0;

    // b, the box with index i, is kept when it meets all. Without a branch on the answer: which of the
    // boxes of a group do is hard to predict.
    void add(const Box& b, std::uint32_t i, const Box& all)
    {
        xmin[n] = b.xmin;
        ymin[n] = b.ymin;
        xmax[n] = b.xmax;
        ymax[n] = b.ymax;
        at[n] = i;
        n += static_cast<int>(b.xmin <= all.xmax) & static_cast<int>(all.xmin <= b.xmax) &
             static_cast<int>(b.ymin <= all.ymax) & static_cast<int>(all.ymin <= b.ymax);
    }
    // The places from first on of the boxes that meet b, in their order; how many.
    int meeting(const Box& b, int first, std::uint32_t* out) const
    {
        int m = 0;
        for (int k = first; k < n; ++k) {
            out[m] = at[k];
            m += static_cast<int>(b.xmin <= xmax[k]) & static_cast<int>(xmin[k] <= b.xmax) &
                 static_cast<int>(b.ymin <= ymax[k]) & static_cast<int>(ymin[k] <= b.ymax);
        }
        return m;
    }
    Box box(int k) const { return Box{xmin[k], ymin[k], xmax[k], ymax[k]}; }
};

struct PairNode {
    std::int32_t  level;
    std::uint32_t a, b;     // a <= b, both in that level
};

struct BoundNode {
    std::int32_t  level;
    std::uint32_t index;
    double        bound;
};

} // namespace

void BoxTree::clear()
{
    m_box.clear();
    m_level.clear();
    m_item.clear();
    m_slot.clear();
}

bool BoxTree::holds(const Box* boxes, std::size_t count) const
{
    if (count != m_slot.size())
        return false;
    for (std::size_t i = 0; i < count; ++i)
        if (std::memcmp(&boxes[i], &m_box[static_cast<std::size_t>(m_slot[i])], sizeof(Box)) != 0)
            return false;
    return true;
}

void BoxTree::build(const Box* boxes, std::size_t count)
{
    clear();
    if (count == 0)
        return;

    // Hilbert codes of the box centres, on the box of the centres.
    std::vector<double>& cx = m_cx;
    std::vector<double>& cy = m_cy;
    cx.assign(count, 0.0);
    cy.assign(count, 0.0);
    double xlo = HUGE_VAL, xhi = -HUGE_VAL, ylo = HUGE_VAL, yhi = -HUGE_VAL;
    for (std::size_t i = 0; i < count; ++i) {
        cx[i] = 0.5 * boxes[i].xmin + 0.5 * boxes[i].xmax;
        cy[i] = 0.5 * boxes[i].ymin + 0.5 * boxes[i].ymax;
        xlo = std::min(xlo, cx[i]);
        xhi = std::max(xhi, cx[i]);
        ylo = std::min(ylo, cy[i]);
        yhi = std::max(yhi, cy[i]);
    }
    std::vector<std::uint32_t>& key = m_key;
    key.assign(count, 0u);
    for (std::size_t i = 0; i < count; ++i)
        key[i] = hilbert(cell(cx[i], xlo, xhi), cell(cy[i], ylo, yhi));

    // Stable least-significant-digit radix sort, four passes of 8 bits: equal codes keep the
    // order of their items, so the tree depends on nothing but the boxes and their order.
    std::vector<std::int32_t>& order = m_order;
    std::vector<std::int32_t>& other = m_other;
    order.assign(count, 0);
    other.assign(count, 0);
    for (std::size_t i = 0; i < count; ++i)
        order[i] = static_cast<std::int32_t>(i);
    // A few boxes: a stable insertion sort, the same order without the passes over 256 digits.
    const std::size_t kInsertionSort = 64;
    for (int pass = 0; pass < 4 && count > kInsertionSort; ++pass) {
        const int shift = 8 * pass;
        std::size_t start[257] = {};
        for (std::size_t i = 0; i < count; ++i)
            ++start[((key[i] >> shift) & 0xffu) + 1];
        for (int d = 0; d < 256; ++d)
            start[d + 1] += start[d];
        for (std::size_t i = 0; i < count; ++i) {
            const std::int32_t item = order[i];
            const std::uint32_t digit = (key[static_cast<std::size_t>(item)] >> shift) & 0xffu;
            other[start[digit]++] = item;
        }
        order.swap(other);
    }
    if (count <= kInsertionSort)
        for (std::size_t i = 1; i < count; ++i) {
            const std::int32_t item = order[i];
            const std::uint32_t k = key[static_cast<std::size_t>(item)];
            std::size_t j = i;
            for (; j > 0 && key[static_cast<std::size_t>(order[j - 1])] > k; --j)
                order[j] = order[j - 1];
            order[j] = item;
        }

    // Level 0: the leaves in Hilbert order. Level k: one box per group of FanOut boxes of
    // level k - 1. The top level has one box.
    std::size_t total = count, n = count;
    while (n > 1) {
        n = (n + FanOut - 1) / FanOut;
        total += n;
    }
    m_box.reserve(total);
    m_item = order;
    m_slot.assign(count, 0);
    for (std::size_t i = 0; i < count; ++i) {
        const std::int32_t item = order[i];
        m_box.push_back(boxes[static_cast<std::size_t>(item)]);
        m_slot[static_cast<std::size_t>(item)] = static_cast<std::int32_t>(i);
    }
    m_level.push_back(0);
    m_level.push_back(static_cast<std::uint32_t>(count));
    std::size_t first = 0;
    n = count;
    while (n > 1) {
        const std::size_t groups = (n + FanOut - 1) / FanOut;
        for (std::size_t g = 0; g < groups; ++g) {
            const std::size_t lo = first + g * FanOut;
            const std::size_t hi = std::min(first + n, lo + FanOut);
            Box b = m_box[lo];
            for (std::size_t j = lo + 1; j < hi; ++j)
                b = unite(b, m_box[j]);
            m_box.push_back(b);
        }
        first += n;
        n = groups;
        m_level.push_back(static_cast<std::uint32_t>(m_box.size()));
    }
}

Box BoxTree::bounds() const
{
    if (m_box.empty())
        return Box();
    return m_box.back();
}

bool BoxTree::overlaps(const Box& query, ItemFn f, void* ctx) const
{
    if (m_box.empty())
        return true;
    Node stack[kItemStack];
    int sp = 0;
    const std::int32_t top = static_cast<std::int32_t>(m_level.size()) - 2;
    if (meet(m_box.back(), query))
        stack[sp++] = Node{top, 0};
    while (sp > 0) {
        const Node node = stack[--sp];
        if (node.level == 0) {
            if (!f(ctx, m_item[node.index]))
                return false;
            continue;
        }
        const std::size_t below = static_cast<std::size_t>(node.level - 1);
        const std::uint32_t base = m_level[below];
        const std::uint32_t countBelow = m_level[below + 1] - base;
        const std::uint32_t lo = node.index * FanOut;
        const std::uint32_t hi = std::min(countBelow, lo + FanOut);
        if (node.level == 1) {
            // The leaves, reported here in the order the stack would give them.
            for (std::uint32_t c = lo; c < hi; ++c)
                if (meet(m_box[base + c], query) && !f(ctx, m_item[base + c]))
                    return false;
            continue;
        }
        for (std::uint32_t c = hi; c-- > lo;)          // pushed backwards: visited in order
            if (meet(m_box[base + c], query))
                stack[sp++] = Node{node.level - 1, c};
    }
    return true;
}

bool BoxTree::join(const BoxTree& other, double grow, PairFn f, void* ctx) const
{
    if (m_box.empty() || other.m_box.empty())
        return true;
    // A pair of nodes, one of each tree, stands for the pairs of items below them. One side is
    // opened at a time (the higher one; this tree on a tie), so the stack holds at most FanOut
    // entries per level of the two trees. The test of a node pair, meet(grown(A, grow), B), holds
    // for every pair of items below it that passes (grown and meet are monotone, see the head of
    // this file): a pair is skipped only when no pair of items below it can pass.
    struct JoinNode {
        std::int32_t  la, lb;
        std::uint32_t a, b;
    };
    constexpr int kJoinStack = BoxTree::FanOut * 2 * kMaxLevels;
    JoinNode stack[kJoinStack];
    int sp = 0;
    const std::int32_t topA = static_cast<std::int32_t>(m_level.size()) - 2;
    const std::int32_t topB = static_cast<std::int32_t>(other.m_level.size()) - 2;
    if (meet(grown(m_box.back(), grow), other.m_box.back()))
        stack[sp++] = JoinNode{topA, topB, 0, 0};
    while (sp > 0) {
        const JoinNode node = stack[--sp];
        const Box ga = grown(m_box[m_level[static_cast<std::size_t>(node.la)] + node.a], grow);
        if (node.la == 0 && node.lb == 0) {
            if (!f(ctx, m_item[node.a], other.m_item[node.b]))
                return false;
            continue;
        }
        if (node.la == 1 && node.lb == 1) {
            // Two groups of leaves: every pair tested here, without the stack.
            const std::uint32_t countA = m_level[1], countB = other.m_level[1];
            const std::uint32_t loA = node.a * FanOut, hiA = std::min(countA, loA + FanOut);
            const std::uint32_t loB = node.b * FanOut, hiB = std::min(countB, loB + FanOut);
            // Only the leaves that meet the box of the other group can be in a pair.
            const Box& allB = other.m_box[other.m_level[1] + node.b];
            Group A, B;
            for (std::uint32_t ca = loA; ca < hiA; ++ca)
                A.add(grown(m_box[ca], grow), ca, allB);
            if (A.n == 0)
                continue;
            for (std::uint32_t cb = loB; cb < hiB; ++cb)
                B.add(other.m_box[cb], cb, ga);
            std::uint32_t hit[FanOut];
            for (int i = 0; i < A.n; ++i) {
                const int m = B.meeting(A.box(i), 0, hit);
                for (int k = 0; k < m; ++k)
                    if (!f(ctx, m_item[A.at[i]], other.m_item[hit[k]]))
                        return false;
            }
            continue;
        }
        if (node.la >= node.lb) {
            const std::size_t below = static_cast<std::size_t>(node.la - 1);
            const std::uint32_t base = m_level[below];
            const std::uint32_t countBelow = m_level[below + 1] - base;
            const std::uint32_t lo = node.a * FanOut;
            const std::uint32_t hi = std::min(countBelow, lo + FanOut);
            const Box& gb = other.m_box[other.m_level[static_cast<std::size_t>(node.lb)] + node.b];
            for (std::uint32_t c = hi; c-- > lo;)
                if (meet(grown(m_box[base + c], grow), gb))
                    stack[sp++] = JoinNode{node.la - 1, node.lb, c, node.b};
        } else {
            const std::size_t below = static_cast<std::size_t>(node.lb - 1);
            const std::uint32_t base = other.m_level[below];
            const std::uint32_t countBelow = other.m_level[below + 1] - base;
            const std::uint32_t lo = node.b * FanOut;
            const std::uint32_t hi = std::min(countBelow, lo + FanOut);
            for (std::uint32_t c = hi; c-- > lo;)
                if (meet(ga, other.m_box[base + c]))
                    stack[sp++] = JoinNode{node.la, node.lb - 1, node.a, c};
        }
    }
    return true;
}

bool BoxTree::column(double x, ItemFn f, void* ctx) const
{
    if (m_box.empty())
        return true;
    Node stack[kItemStack];
    int sp = 0;
    const std::int32_t top = static_cast<std::int32_t>(m_level.size()) - 2;
    const Box& all = m_box.back();
    if (all.xmin <= x && x <= all.xmax)
        stack[sp++] = Node{top, 0};
    while (sp > 0) {
        const Node node = stack[--sp];
        if (node.level == 0) {
            if (!f(ctx, m_item[node.index]))
                return false;
            continue;
        }
        const std::size_t below = static_cast<std::size_t>(node.level - 1);
        const std::uint32_t base = m_level[below];
        const std::uint32_t countBelow = m_level[below + 1] - base;
        const std::uint32_t lo = node.index * FanOut;
        const std::uint32_t hi = std::min(countBelow, lo + FanOut);
        for (std::uint32_t c = hi; c-- > lo;) {
            const Box& b = m_box[base + c];
            if (b.xmin <= x && x <= b.xmax)
                stack[sp++] = Node{node.level - 1, c};
        }
    }
    return true;
}

bool BoxTree::selfJoin(double grow, PairFn f, void* ctx) const
{
    if (m_box.empty())
        return true;
    // Pairs of nodes of one level, a <= b. A pair of one node stands for the pairs of items
    // below it; a pair of two nodes for the pairs with one item below each. Every pair of
    // items is therefore reached through exactly one chain of node pairs.
    PairNode stack[kPairStack];
    int sp = 0;
    const std::int32_t top = static_cast<std::int32_t>(m_level.size()) - 2;
    {
        const Box g = grown(m_box.back(), grow);
        if (meet(g, g))
            stack[sp++] = PairNode{top, 0, 0};
    }
    while (sp > 0) {
        const PairNode node = stack[--sp];
        if (node.level == 0) {
            if (node.a == node.b)
                continue;
            const std::int32_t ia = m_item[node.a], ib = m_item[node.b];
            const bool more = ia < ib ? f(ctx, ia, ib) : f(ctx, ib, ia);
            if (!more)
                return false;
            continue;
        }
        const std::size_t below = static_cast<std::size_t>(node.level - 1);
        const std::uint32_t base = m_level[below];
        const std::uint32_t countBelow = m_level[below + 1] - base;
        const std::uint32_t loA = node.a * FanOut, hiA = std::min(countBelow, loA + FanOut);
        const std::uint32_t loB = node.b * FanOut, hiB = std::min(countBelow, loB + FanOut);
        const bool same = node.a == node.b;
        if (node.level == 1) {
            // The leaves, tested and reported here in the order the stack would give them
            // (ascending ca, then cb), without pushing them.
            // Of two groups, only the leaves that meet the box of the other one can be in a pair.
            const Box allA = grown(m_box[m_level[1] + node.a], grow), allB = grown(m_box[m_level[1] + node.b], grow);
            Group A, B;
            for (std::uint32_t ca = loA; ca < hiA; ++ca)
                A.add(grown(m_box[base + ca], grow), base + ca, allB);
            if (A.n == 0)
                continue;
            if (!same)
                for (std::uint32_t cb = loB; cb < hiB; ++cb)
                    B.add(grown(m_box[base + cb], grow), base + cb, allA);
            std::uint32_t hit[FanOut];
            for (int k = 0; k < A.n; ++k) {
                const int m = (same ? A : B).meeting(A.box(k), same ? k + 1 : 0, hit);
                const std::int32_t ia = m_item[A.at[k]];
                for (int h = 0; h < m; ++h) {
                    const std::int32_t ib = m_item[hit[h]];
                    if (!(ia < ib ? f(ctx, ia, ib) : f(ctx, ib, ia)))
                        return false;
                }
            }
            continue;
        }
        for (std::uint32_t ca = hiA; ca-- > loA;) {
            const Box ga = grown(m_box[base + ca], grow);
            const std::uint32_t firstB = same ? ca : loB;
            for (std::uint32_t cb = hiB; cb-- > firstB;) {
                if (meet(ga, grown(m_box[base + cb], grow)))
                    stack[sp++] = PairNode{node.level - 1, ca, cb};
            }
        }
    }
    return true;
}

BoxTree::Hit BoxTree::nearest(Point p, double cutoff, DistFn dist, void* ctx) const
{
    Hit hit;
    if (m_box.empty())
        return hit;
    const bool limited = cutoff >= 0.0;
    const double cutoffSquare = limited ? upperSquare(cutoff) : HUGE_VAL;
    double bestSquare = HUGE_VAL;                 // upperSquare(hit.distance)
    const std::int32_t top = static_cast<std::int32_t>(m_level.size()) - 2;

    // Takes item into the result: the smallest distance, ties to the smallest item number.
    auto consider = [&](std::int32_t item) {
        const double d = dist(ctx, item);
        if (limited && d > cutoff)
            return;
        if (d < hit.distance || (d == hit.distance && hit.item >= 0 && item < hit.item)) {
            hit.item = item;
            hit.distance = d;
            bestSquare = upperSquare(d);
        }
    };

    BoundNode stack[kItemStack];
    int sp = 0;
    {
        const double lb = lowerSquare(p, m_box.back());
        if (!beyond(lb, cutoffSquare))
            stack[sp++] = BoundNode{top, 0, lb};
    }
    double lb[FanOut];
    while (sp > 0) {
        const BoundNode node = stack[--sp];
        // A subtree is skipped only when it is proven farther than the best so far: an equal
        // distance may still belong to a smaller item number.
        if (beyond(node.bound, bestSquare))
            continue;
        if (node.level == 0) {
            consider(m_item[node.index]);
            continue;
        }
        const std::size_t below = static_cast<std::size_t>(node.level - 1);
        const std::uint32_t base = m_level[below];
        const std::uint32_t countBelow = m_level[below + 1] - base;
        const std::uint32_t lo = node.index * FanOut;
        const int n = static_cast<int>(std::min(countBelow, lo + FanOut) - lo);
        const Box* boxes = &m_box[base + lo];
        for (int c = 0; c < n; ++c)
            lb[c] = lowerSquare(p, boxes[c]);
        if (node.level == 1) {
            // The leaves of this node are tested here, nearest box first, rather than pushed;
            // the first one proven beyond the best ends the node. Taken leaves are marked NaN,
            // which no comparison selects; a bound of +inf is never selected either, and is
            // left to the loop after this one.
            int taken = 0;
            for (; taken < n; ++taken) {
                int m = -1;
                double v = HUGE_VAL;
                for (int c = 0; c < n; ++c) {
                    const bool less = lb[c] < v;
                    m = less ? c : m;
                    v = less ? lb[c] : v;
                }
                if (m < 0 || beyond(v, bestSquare) || beyond(v, cutoffSquare))
                    break;
                lb[m] = std::numeric_limits<double>::quiet_NaN();
                consider(m_item[base + lo + static_cast<std::uint32_t>(m)]);
            }
            if (taken < n && !(bestSquare < HUGE_VAL) && !(cutoffSquare < HUGE_VAL)) {
                // Nothing proves these beyond: leaves whose bound overflowed, with no finite
                // best or cutoff to compare it with.
                for (int c = 0; c < n; ++c)
                    if (lb[c] == HUGE_VAL)
                        consider(m_item[base + lo + static_cast<std::uint32_t>(c)]);
            }
            continue;
        }
        // The children, nearest last so that it is popped first; the others keep their order.
        // Written without branches on the bounds: a child is stored, and kept when not proven
        // beyond the best or the cutoff.
        int m = 0;
        for (int c = 1; c < n; ++c)
            m = lb[c] < lb[m] ? c : m;
        const std::int32_t level = node.level - 1;
        for (int c = n; c-- > 0;) {
            stack[sp] = BoundNode{level, lo + static_cast<std::uint32_t>(c), lb[c]};
            sp += static_cast<int>(c != m) & static_cast<int>(!beyond(lb[c], bestSquare)) &
                  static_cast<int>(!beyond(lb[c], cutoffSquare));
        }
        stack[sp] = BoundNode{level, lo + static_cast<std::uint32_t>(m), lb[m]};
        sp += static_cast<int>(!beyond(lb[m], bestSquare)) & static_cast<int>(!beyond(lb[m], cutoffSquare));
    }
    return hit;
}

bool BoxTree::anyCloser(Point p, double limit, std::int32_t hint, DistFn dist, void* ctx) const
{
    if (m_box.empty())
        return false;
    const double limitSquare = upperSquare(limit);
    const std::int64_t count = static_cast<std::int64_t>(m_slot.size());
    // The neighbours of hint in 64 bits: hint + 1 of the largest int32_t must not overflow.
    const std::int64_t first = static_cast<std::int64_t>(hint) - 1;
    const std::int64_t last = static_cast<std::int64_t>(hint) + 1;
    if (hint >= 0) {
        for (std::int64_t wide = first; wide <= last; ++wide) {
            if (wide < 0 || wide >= count)
                continue;
            const std::int32_t item = static_cast<std::int32_t>(wide);
            if (notBelow(lowerSquare(p, box(item)), limitSquare))
                continue;
            if (dist(ctx, item) < limit)
                return true;
        }
    }
    BoundNode stack[kItemStack];
    int sp = 0;
    const std::int32_t top = static_cast<std::int32_t>(m_level.size()) - 2;
    {
        const double lb = lowerSquare(p, m_box.back());
        if (!notBelow(lb, limitSquare))
            stack[sp++] = BoundNode{top, 0, lb};
    }
    // As in nearest(): the leaves of a node of level 1 are tried here, and the children of a
    // higher node are pushed without branches on their bounds. The answer does not depend on
    // the order.
    double lb[FanOut];
    while (sp > 0) {
        const BoundNode node = stack[--sp];
        if (node.level == 0) {
            const std::int32_t item = m_item[node.index];
            if (hint >= 0 && item >= first && item <= last)
                continue;                                  // tried above
            if (dist(ctx, item) < limit)
                return true;
            continue;
        }
        const std::size_t below = static_cast<std::size_t>(node.level - 1);
        const std::uint32_t base = m_level[below];
        const std::uint32_t countBelow = m_level[below + 1] - base;
        const std::uint32_t lo = node.index * FanOut;
        const int n = static_cast<int>(std::min(countBelow, lo + FanOut) - lo);
        const Box* boxes = &m_box[base + lo];
        if (node.level == 1) {
            // Any leaf will do: they are tried in their order, those not proven at the limit
            // or beyond it.
            for (int c = 0; c < n; ++c) {
                if (notBelow(lowerSquare(p, boxes[c]), limitSquare))
                    continue;
                const std::int32_t item = m_item[base + lo + static_cast<std::uint32_t>(c)];
                if (hint >= 0 && item >= first && item <= last)
                    continue;                              // tried above
                if (dist(ctx, item) < limit)
                    return true;
            }
            continue;
        }
        // The children are kept in their order (the first is popped first): finding the
        // nearest one first cost more than it saved here.
        for (int c = 0; c < n; ++c)
            lb[c] = lowerSquare(p, boxes[c]);
        const std::int32_t level = node.level - 1;
        for (int c = n; c-- > 0;) {
            stack[sp] = BoundNode{level, lo + static_cast<std::uint32_t>(c), lb[c]};
            sp += !notBelow(lb[c], limitSquare) ? 1 : 0;
        }
    }
    return false;
}

} // namespace detail
} // namespace camclip
