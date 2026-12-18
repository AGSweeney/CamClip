// CamClip v1. SPDX-License-Identifier: MIT
//
// Internal contract of the box tree, implemented by the index module in boxtree.cpp.
//
// A static packed R-tree with fan-out 16 over axis-aligned boxes. Leaves are ordered by the
// Hilbert code (16 bits per axis, radix sorted) of the box centre and every level is a flat
// array of boxes. Build is O(n) after the sort; there is no insertion. Queries are iterative
// with a fixed stack and allocate nothing.
//
// The tree stores boxes only. An item is a number 0 .. size() - 1, the position of its box in
// the array given to build(); what the item is (a piece, a segment of a path) is the business
// of the caller. Queries that need the geometry of an item take a callback for it. The box of
// an arc must include its axis extremes, so that an item lies inside its box.
//
// Results are defined by the comparisons written out below, in doubles, so that every query
// can be checked against brute force bit for bit:
//
//   meet(A, B)    A.xmin <= B.xmax && B.xmin <= A.xmax && A.ymin <= B.ymax && B.ymin <= A.ymax
//   grown(A, g)   { A.xmin - g, A.ymin - g, A.xmax + g, A.ymax + g }
//
// Every query reports each item (or pair) at most once. The order of the reports is fixed for
// a given tree (determinism) but is not otherwise specified.
#pragma once

#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <vector>

#include "camclip/types.h"

namespace camclip {
namespace detail {

class BoxTree {
public:
    static constexpr int FanOut = 16;

    struct Hit {
        std::int32_t item = -1;       // -1: nothing found
        double       distance = std::numeric_limits<double>::infinity();
    };

    // Callbacks. ctx belongs to the caller. ItemFn and PairFn return false to stop the query.
    using ItemFn = bool (*)(void* ctx, std::int32_t item);
    using PairFn = bool (*)(void* ctx, std::int32_t a, std::int32_t b);
    // Exact distance from the query point to the item. It is never below the distance from
    // the point to the box of the item.
    using DistFn = double (*)(void* ctx, std::int32_t item);

    BoxTree() = default;

    // Replaces the content. Every box must be finite and not empty. count < 2^31.
    void build(const Box* boxes, std::size_t count);
    void build(const std::vector<Box>& boxes) { build(boxes.data(), boxes.size()); }
    // Whether the tree is the one build() makes of these boxes: the boxes of its last build are
    // these, bit for bit and in order (the build depends on nothing else). A caller with the
    // boxes of a tree built earlier keeps it instead of building it again.
    bool holds(const Box* boxes, std::size_t count) const;
    bool holds(const std::vector<Box>& boxes) const { return holds(boxes.data(), boxes.size()); }
    void clear();

    std::size_t size() const { return m_slot.size(); }
    bool        empty() const { return m_slot.empty(); }
    Box         bounds() const;                       // of everything; an empty box if empty()
    const Box&  box(std::int32_t item) const {
        return m_box[static_cast<std::size_t>(m_slot[static_cast<std::size_t>(item)])];
    }

    // Every item with meet(box(item), query). Returns false if the callback stopped it.
    bool overlaps(const Box& query, ItemFn f, void* ctx) const;

    // Every pair a < b with meet(grown(box(a), grow), grown(box(b), grow)), each pair once.
    // Returns false if the callback stopped it.
    bool selfJoin(double grow, PairFn f, void* ctx) const;

    // Every pair (a, b), a an item of this tree and b one of `other`, with
    // meet(grown(box(a), grow), other.box(b)): the pairs that other.overlaps(grown(box(a), grow))
    // finds for every a, by one walk of the two trees, each pair once, in
    // no stated order. `other` may be this tree. Returns false if the callback stopped it.
    bool join(const BoxTree& other, double grow, PairFn f, void* ctx) const;

    // Every item with box(item).xmin <= x && x <= box(item).xmax, for ray crossing sums.
    bool column(double x, ItemFn f, void* ctx) const;

    // The item with the smallest dist(item), ties to the smallest item number. Items at a
    // distance above cutoff are not reported (cutoff < 0: no cutoff). The result equals the
    // brute-force minimum over all items: a subtree may be skipped only when a lower bound of
    // the distance from p to its box, rounded down, exceeds the best distance found so far.
    Hit nearest(Point p, double cutoff, DistFn dist, void* ctx) const;

    // True as soon as one item has dist(item) < limit. The items hint - 1, hint and hint + 1
    // are tried first (callers number the segments of a path consecutively, so these are the
    // neighbours of hint along its path); hint < 0: none. The answer does not depend on hint.
    bool anyCloser(Point p, double limit, std::int32_t hint, DistFn dist, void* ctx) const;

    // The same queries with a callable instead of a function pointer and a context: a lambda,
    // an object with operator() (const or not, temporary or not), a std::function, a pointer
    // to a function, or a function given by its name. The callable is not copied.
    //   overlaps, column:   f(std::int32_t item)              returning void, or a value that
    //   selfJoin, join:     f(std::int32_t a, std::int32_t b) converts to bool: false stops
    //   nearest, anyCloser: dist(std::int32_t item)           returning double
    template <class F> bool overlaps(const Box& query, F&& f) const {
        Callable<F> c(f);
        return overlaps(query, &BoxTree::itemThunk<typename Callable<F>::Type>, c.context());
    }
    template <class F> bool selfJoin(double grow, F&& f) const {
        Callable<F> c(f);
        return selfJoin(grow, &BoxTree::pairThunk<typename Callable<F>::Type>, c.context());
    }
    template <class F> bool join(const BoxTree& other, double grow, F&& f) const {
        Callable<F> c(f);
        return join(other, grow, &BoxTree::pairThunk<typename Callable<F>::Type>, c.context());
    }
    template <class F> bool column(double x, F&& f) const {
        Callable<F> c(f);
        return column(x, &BoxTree::itemThunk<typename Callable<F>::Type>, c.context());
    }
    template <class F> Hit nearest(Point p, double cutoff, F&& dist) const {
        Callable<F> c(dist);
        return nearest(p, cutoff, &BoxTree::distThunk<typename Callable<F>::Type>, c.context());
    }
    template <class F> bool anyCloser(Point p, double limit, std::int32_t hint, F&& dist) const {
        Callable<F> c(dist);
        return anyCloser(p, limit, hint, &BoxTree::distThunk<typename Callable<F>::Type>,
                         c.context());
    }

    // The two predicates above, for callers that test all pairs themselves (under 48 pieces
    // the kernel skips the tree) and for brute-force checks.
    static bool meet(const Box& a, const Box& b) {
        return a.xmin <= b.xmax && b.xmin <= a.xmax && a.ymin <= b.ymax && b.ymin <= a.ymax;
    }
    static Box grown(const Box& a, double g) {
        Box r;
        r.xmin = a.xmin - g;
        r.ymin = a.ymin - g;
        r.xmax = a.xmax + g;
        r.ymax = a.ymax + g;
        return r;
    }

private:
    // What the context pointer of a template form points to. Type is the type the thunk casts
    // it back to. An object is used where it is. A function given by its name has no address
    // that converts to void*, so a pointer to it is kept here for the length of the call.
    template <class F,
              bool IsFunction = std::is_function<typename std::remove_reference<F>::type>::value>
    struct Callable {
        using Type = typename std::remove_reference<F>::type;        // may be const
        explicit Callable(Type& f) : m_object(&f) {}
        void* context() const { return const_cast<void*>(static_cast<const void*>(m_object)); }
    private:
        Type* m_object;
    };
    template <class F> struct Callable<F, true> {
        using Type = typename std::remove_reference<F>::type*;       // pointer to function
        explicit Callable(typename std::remove_reference<F>::type& f) : m_pointer(&f) {}
        void* context() { return static_cast<void*>(&m_pointer); }
    private:
        Type m_pointer;
    };

    // A callback returning void never stops the query; any other result is taken as bool.
    template <class F, class... A> static bool call(std::true_type, F& f, A... a) {
        f(a...);
        return true;
    }
    template <class F, class... A> static bool call(std::false_type, F& f, A... a) {
        return static_cast<bool>(f(a...));
    }
    // Fn is Callable<F>::Type.
    template <class Fn> static bool itemThunk(void* ctx, std::int32_t item) {
        Fn& f = *static_cast<Fn*>(ctx);
        return call(typename std::is_void<decltype(f(item))>::type(), f, item);
    }
    template <class Fn> static bool pairThunk(void* ctx, std::int32_t a, std::int32_t b) {
        Fn& f = *static_cast<Fn*>(ctx);
        return call(typename std::is_void<decltype(f(a, b))>::type(), f, a, b);
    }
    template <class Fn> static double distThunk(void* ctx, std::int32_t item) {
        Fn& f = *static_cast<Fn*>(ctx);
        return f(item);
    }

    // Level 0 holds the leaf boxes in Hilbert order, level k the boxes of groups of FanOut
    // boxes of level k - 1. m_level[k] is the index of the first box of level k in m_box and
    // the last entry is m_box.size(). The top level has one box.
    std::vector<Box>           m_box;
    std::vector<std::uint32_t> m_level;
    std::vector<std::int32_t>  m_item;    // leaf position -> item
    std::vector<std::int32_t>  m_slot;    // item -> leaf position
    // Scratch of build(), kept with its capacity so that a warm rebuild allocates nothing.
    std::vector<double>        m_cx, m_cy;
    std::vector<std::uint32_t> m_key;
    std::vector<std::int32_t>  m_order, m_other;
};

} // namespace detail
} // namespace camclip
