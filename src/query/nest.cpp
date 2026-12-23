// CamClip v1. SPDX-License-Identifier: MIT
//
// nest: the containment tree of
// closed loops as given. Nothing is resolved: duplicates are kept, loops may touch or cross.
//
// The relation R(i, j) says where loop i stands against loop j. The contacts
// (kernel/contacts.h, at the tolerance tol) between the two loops cut every segment of i into
// pieces that do not meet j except at their ends. Each such piece lies within tol of j along
// its whole length (an overlap) or on one side of j, so its middle point, when it is farther
// than tol from j, is a witness whose winding number about j says on which side the piece is;
// the vertices of i are witnesses on the same terms. A loop of no length (one point, or only
// segments of no length) has its first vertex as its one witness. R(i, j) is
//
//   both     witnesses inside j (winding number other than 0) and outside it;
//   in       witnesses inside only;
//   out      witnesses outside only;
//   none     no witness: i lies within tol of j everywhere.
//
// A pair without any contact needs one witness, the first vertex of i: nothing of i is within
// tol of j. Every decision is made on points farther than tol from the other loop, where the
// winding number (locator_impl.h) is exact.
//
// The order: |area|, largest first, ties by index. For every pair of loops whose boxes (grown
// by tol) meet, both R(i, j) and R(j, i) are found; i before j in the order:
//
//   R(i, j) or R(j, i) is both      the loops cross: crossing is set for both;
//   both are none                   duplicateOf[j] = i (the first such i in the order);
//   R(j, i) is in                   j is inside i;
//   R(i, j) is in, R(j, i) is not   i is inside j.
//
// Testing both ways matters: a loop that crosses itself can have a small |area| (lobes of
// opposite sign cancel) and still hold larger loops. The containers of a loop are the loops
// it is inside that are not duplicates. Loops are then taken by the number of their
// containers, then by the order; the parent of a loop is its container taken last before it
// (for loops that nest properly, the smallest one), and its depth one more than the parent's.
// A duplicate takes the parent and depth of the loop it duplicates.
//
// Exact duplicates. Loops with the same vertices and bulges bit for bit are one point set, so
// R(i, j) depends only on the geometries of i and j: it is found once for every pair of
// geometries and looked up for the others, and two loops of one geometry are none both ways
// without a look. Every pair is still visited in the order above, so the result is the same
// as with every relation found again; n identical loops cost n, not n^2 relations.
// Only pairs of groups of which one has more than one loop are kept,
// and only until their last pair is visited.
//
// Scale. The loops are worked on scaled by a power of two (exact) so that the largest
// coordinate is about 1 when it is outside [2^-400, 2^400], and |area| is compared as the
// mantissa and exponent of pathAreaScaled (the exact area rounded to 53 bits), so that no
// area overflows, underflows or becomes NaN, also for a loop of area under 2^-1074.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <utility>
#include <vector>

#include "camclip/measure.h"
#include "camclip/options.h"
#include "core/pathops.h"
#include "geom/arcmath.h"
#include "geom/curve.h"
#include "kernel/contacts.h"
#include "query/locator_impl.h"
#include "core/fpenv.h"

namespace camclip {

namespace {

// A piece for the contact kernel: one segment, or one half of an arc over half a turn.
struct Piece {
    Point        a, b;
    double       bulge = 0.0;
    double       length = 0.0;
    std::int32_t loop = 0;
    std::int32_t index = 0;        // its position in the table: the id given to contacts
    Box          box;
};

struct Loops {
    std::vector<Piece>            piece;
    std::vector<detail::Curve>    curve;          // one per piece
    std::vector<std::size_t>      firstPiece;     // per loop, and one past the last
    std::vector<detail::BoxTree>  pieceTree;      // per loop where its pieces are not its segments
    std::vector<const detail::BoxTree*> treeOf;   // per loop: the tree of its pieces, item k is
                                                  // piece firstPiece + k
    std::vector<detail::SegTable> seg;            // per loop: its segments, for distances and windings
    Paths                         loops;          // closed copies of the paths given
};

// box: queryBox of the piece where it is known (the segment table's box of the same segment).
void addPiece(Loops& L, std::int32_t loop, Point a, Point b, double bulge, const Box* box = nullptr)
{
    Piece p;
    p.a = a;
    p.b = b;
    p.bulge = bulge;
    p.length = detail::segLength(a, b, bulge);
    p.loop = loop;
    p.index = static_cast<std::int32_t>(L.piece.size());
    if (box != nullptr) {
        p.box = *box;
    } else {
        detail::QuerySeg q;
        q.a = a;
        q.b = b;
        q.bulge = bulge;
        p.box = detail::queryBox(q);
    }
    L.piece.push_back(p);
    L.curve.push_back(detail::makeCurve(a, b, bulge));
}

// The pieces, the segment table and the tree of the pieces of every loop. A loop whose pieces
// are its segments one for one (no segment of no length, no arc over half a turn) has the boxes
// of its segment table (queryBox of the same segment) and so the same tree: that one is used.
void build(Loops& L)
{
    const std::size_t n = L.loops.size();
    L.pieceTree.resize(n);
    L.seg.resize(n);
    L.treeOf.assign(n, nullptr);
    std::vector<Box> boxes;
    for (std::size_t i = 0; i < n; ++i) {
        const Path& path = L.loops[i];
        detail::SegTable& table = L.seg[i];
        table.seg.clear();
        table.box.clear();
        detail::collectSegments(path, 0, table.seg);      // as table.build(Paths(1, path))
        table.box.reserve(table.seg.size());
        for (const detail::QuerySeg& q : table.seg)
            table.box.push_back(detail::queryBox(q));
        table.tree.build(table.box);

        L.firstPiece.push_back(L.piece.size());
        const std::size_t count = detail::segCount(path);
        const bool tableBoxes = count == table.seg.size();   // table.seg[s] is segment s
        bool oneForOne = tableBoxes;
        const std::int32_t loop = static_cast<std::int32_t>(i);
        for (std::size_t s = 0; s < count; ++s) {
            const detail::Seg g = detail::segOf(path, s);
            if (detail::same(g.a, g.b)) {
                oneForOne = false;
                continue;
            }
            if (std::fabs(g.bulge) <= 1.0) {
                addPiece(L, loop, g.a, g.b, g.bulge, tableBoxes ? &table.box[s] : nullptr);
            } else {
                oneForOne = false;
                const Point apex = detail::arcApex(g.a, g.b, g.bulge);
                const double half = detail::halfBulge(g.bulge);
                addPiece(L, loop, g.a, apex, half);
                addPiece(L, loop, apex, g.b, half);
            }
        }
        if (oneForOne) {
            L.treeOf[i] = &table.tree;
        } else {
            boxes.clear();
            for (std::size_t k = L.firstPiece[i]; k < L.piece.size(); ++k)
                boxes.push_back(L.piece[k].box);
            L.pieceTree[i].build(boxes);
            L.treeOf[i] = &L.pieceTree[i];
        }
    }
    L.firstPiece.push_back(L.piece.size());
}

// Is w farther than tol from loop j?
bool farFrom(const Loops& L, std::int32_t j, Point w, double tol)
{
    const detail::SegTable& t = L.seg[static_cast<std::size_t>(j)];
    return t.tree.overlaps(detail::nearBox(w, tol), [&](std::int32_t item) {
        return !(detail::distanceTo(t.seg[static_cast<std::size_t>(item)], w) <= tol);
    });
}

// The winding number of loop j about w, w not on j.
int windingAbout(const Loops& L, std::int32_t j, Point w)
{
    const detail::SegTable& t = L.seg[static_cast<std::size_t>(j)];
    int sum = 0;
    t.tree.column(w.x, [&](std::int32_t item) {
        const std::size_t k = static_cast<std::size_t>(item);
        sum += detail::windingOf(t.seg[k], t.box[k], w);
    });
    return sum;
}

struct Relation {
    bool in = false, out = false;
    bool both() const { return in && out; }
    bool none() const { return !in && !out; }
    bool inOnly() const { return in && !out; }
};

// Records a witness; true when both sides have been seen.
bool witness(const Loops& L, std::int32_t j, Point w, double tol, Relation& r)
{
    if (!farFrom(L, j, w, tol))
        return false;
    if (windingAbout(L, j, w) != 0)
        r.in = true;
    else
        r.out = true;
    return r.in && r.out;
}

detail::ContactPiece contactPiece(const Loops& L, const Piece& p)
{
    return detail::pieceOfSegment(L.curve[static_cast<std::size_t>(p.index)], p.a, p.b, p.length, p.index);
}

// R(i, j): where loop i stands against loop j.
Relation relate(const Loops& L, std::int32_t i, std::int32_t j, double tol)
{
    Relation r;
    const std::size_t ui = static_cast<std::size_t>(i), uj = static_cast<std::size_t>(j);
    const std::size_t lo = L.firstPiece[ui];
    const std::size_t hi = L.firstPiece[ui + 1];
    if (lo == hi) {
        // No length: the loop is its points, all at its first vertex.
        if (!L.loops[ui].v.empty())
            witness(L, j, L.loops[ui].v[0].p, tol, r);
        return r;
    }

    // The cuts of every piece of i by j, as arc lengths along the piece.
    const std::size_t base = L.firstPiece[uj];
    std::vector<std::vector<double>> cuts(hi - lo);
    bool any = false;
    for (std::size_t k = lo; k < hi; ++k) {
        const Piece& A = L.piece[k];
        const detail::ContactPiece ca = contactPiece(L, A);
        std::vector<double>& cut = cuts[k - lo];
        L.treeOf[uj]->overlaps(detail::BoxTree::grown(A.box, tol), [&](std::int32_t item) {
            const Piece& B = L.piece[base + static_cast<std::size_t>(item)];
            const detail::ContactResult res = detail::contacts(ca, contactPiece(L, B), tol);
            for (int c = 0; c < res.count; ++c)
                cut.push_back(res.c[c].tA);
            for (int o = 0; o < res.overlaps; ++o) {
                cut.push_back(res.o[o].tA0);
                cut.push_back(res.o[o].tA1);
            }
            if (res.count > 0 || res.overlaps > 0)
                any = true;
        });
    }

    if (!any) {
        // Nothing of i comes within tol of j: one point decides. The test of the distance is
        // kept, so that a point the kernel did not see as a contact is never used.
        witness(L, j, L.piece[lo].a, tol, r);
        if (!r.none())
            return r;
    }

    for (std::size_t k = lo; k < hi; ++k) {
        const Piece& A = L.piece[k];
        if (witness(L, j, A.a, tol, r))
            return r;
        std::vector<double>& cut = cuts[k - lo];
        cut.push_back(0.0);
        cut.push_back(A.length);
        std::sort(cut.begin(), cut.end());
        const detail::Curve& cv = L.curve[k];
        for (std::size_t c = 0; c + 1 < cut.size(); ++c) {
            const double u = std::max(0.0, cut[c]), v = std::min(A.length, cut[c + 1]);
            if (!(v > u))
                continue;
            const Point mid = detail::pointAtParam(cv, 0.5 * u + 0.5 * v);
            if (witness(L, j, mid, tol, r))
                return r;
        }
    }
    return r;
}

// The group of every loop: the smallest index of a loop with the same geometry bit for bit.
// Points and bulges are compared as numbers (0 and -0 are the same point).
std::vector<int> exactGroups(const Paths& loops)
{
    auto less = [&](int a, int b) {
        const Path& p = loops[static_cast<std::size_t>(a)];
        const Path& q = loops[static_cast<std::size_t>(b)];
        if (p.v.size() != q.v.size())
            return p.v.size() < q.v.size();
        for (std::size_t k = 0; k < p.v.size(); ++k) {
            const Vertex& u = p.v[k];
            const Vertex& w = q.v[k];
            if (u.p.x != w.p.x) return u.p.x < w.p.x;
            if (u.p.y != w.p.y) return u.p.y < w.p.y;
            if (u.bulge != w.bulge) return u.bulge < w.bulge;
        }
        return false;
    };
    const std::size_t n = loops.size();
    std::vector<int> byShape(n);
    for (std::size_t i = 0; i < n; ++i)
        byShape[i] = static_cast<int>(i);
    std::stable_sort(byShape.begin(), byShape.end(), less);
    std::vector<int> group(n);
    for (std::size_t k = 0; k < n; ++k) {
        const int i = byShape[k];
        const bool same = k > 0 && !less(byShape[k - 1], i);
        group[static_cast<std::size_t>(i)] = same ? group[static_cast<std::size_t>(byShape[k - 1])] : i;
    }
    return group;
}

// The relations of a pair of groups, and how many pairs of their loops are still to visit.
struct Cached {
    Relation    first, second;
    std::size_t visitsLeft = 0;
};

using Cache = std::map<std::pair<int, int>, Cached>;

thread_local std::size_t t_cachePeak = 0;

// R(i, j) and R(j, i). Two loops of one group are the same point set: no witness either way.
// Two loops that are alone in their groups are related directly: their pair is visited once,
// and a cache entry would only cost memory (one per pair, n^2 / 2 for loops that all meet) and
// time. Otherwise the relations of the two groups are found once (relate() looks only at the
// geometry, which is the same for every loop of a group) and kept while pairs of the two
// groups remain to be visited: loops of one geometry have one box, so either every one of the
// size(gi) size(gj) pairs is visited or none is, and the entry goes with the last visit.
void relation(const Loops& L, const std::vector<int>& group, const std::vector<std::size_t>& groupSize,
              int i, int j, double tol, Cache& cache, Relation& ij, Relation& ji)
{
    const int gi = group[static_cast<std::size_t>(i)], gj = group[static_cast<std::size_t>(j)];
    ij = Relation();
    ji = Relation();
    if (gi == gj)
        return;
    const std::size_t si = groupSize[static_cast<std::size_t>(gi)];
    const std::size_t sj = groupSize[static_cast<std::size_t>(gj)];
    if (si == 1 && sj == 1) {
        ij = relate(L, i, j, tol);
        ji = relate(L, j, i, tol);
        return;
    }
    const bool flip = gj < gi;
    const std::pair<int, int> key = flip ? std::make_pair(gj, gi) : std::make_pair(gi, gj);
    auto it = cache.find(key);
    if (it == cache.end()) {
        Cached r;
        r.first = relate(L, key.first, key.second, tol);
        r.second = relate(L, key.second, key.first, tol);
        r.visitsLeft = si * sj;
        it = cache.emplace(key, r).first;
        if (cache.size() > t_cachePeak)
            t_cachePeak = cache.size();
    }
    ij = flip ? it->second.second : it->second.first;
    ji = flip ? it->second.first : it->second.second;
    if (--it->second.visitsLeft == 0)
        cache.erase(it);
}

double largestCoordinate(const Box& b)
{
    return std::fmax(std::fmax(std::fabs(b.xmin), std::fabs(b.xmax)),
                     std::fmax(std::fabs(b.ymin), std::fabs(b.ymax)));
}

// The power of two to scale by, 2^-e, for coordinates up to m; 0 within [2^-400, 2^400].
int scaleExponent(double m)
{
    if ((m >= 0x1p-400 && m <= 0x1p+400) || !(m > 0.0) || !(m < HUGE_VAL))
        return 0;
    return std::ilogb(m);
}

Path scaledPath(const Path& p, int e)
{
    Path out = p;
    for (Vertex& v : out.v) {
        v.p.x = std::scalbn(v.p.x, e);
        v.p.y = std::scalbn(v.p.y, e);
    }
    return out;
}

// |area| as m 2^x, m in [0.5, 1) (0 for no area), compared without overflow or underflow.
struct Size {
    double m = 0.0;
    int    x = 0;
};

// The area in units of its own size (pathAreaScaled): never below or beyond the doubles, so
// that a thin loop whose area is under 2^-1074 still has its size.
Size sizeOf(const Path& loop, const Box&)
{
    int x = 0;
    const double a = std::fabs(detail::pathAreaScaled(loop, x));
    Size s;
    if (!(a > 0.0) || !(a < HUGE_VAL))
        return s;                                    // no area (a NaN is taken as none)
    s.m = a;
    s.x = x;
    return s;
}

Box boundsOf(const Paths& paths)
{
    Box box;
    for (const Path& p : paths)
        detail::extendBox(box, detail::pathBounds(p));
    return box;
}

// Bounds lo <= |area| <= hi of a loop of lines from the area in doubles, with room for the
// rounding of the exact area to 53 bits: where lo of one loop is above hi of another, their
// Sizes compare the same way. False for a loop with an arc, under three vertices, or terms
// outside [2^-900, 2^900] (NaN and infinities included): its Size is needed.
bool areaBounds(const Path& loop, double& lo, double& hi)
{
    const std::size_t n = loop.v.size();
    if (n < 3)
        return false;
    double sum = 0.0, mag = 0.0;
    for (std::size_t k = 0; k < n; ++k) {
        if (loop.v[k].bulge != 0.0)
            return false;
        const Point p = loop.v[k].p, q = loop.v[k + 1 == n ? 0 : k + 1].p;
        const double u = p.x * q.y, w = q.x * p.y;
        sum += u - w;
        mag += std::fabs(u) + std::fabs(w);
    }
    if (!(mag >= 0x1p-900 && mag <= 0x1p+900))
        return false;
    // The error of the sum is at most (n + 2) 2^-53 mag (each product, difference and addition
    // rounded once); twice that is taken, then 2^-50 relative on each side.
    const double a = 0.5 * std::fabs(sum);
    const double err = 0.5 * mag * static_cast<double>(n + 4) * 0x1p-52;
    lo = (a - err) * (1.0 - 0x1p-50);
    hi = (a + err) * (1.0 + 0x1p-50);
    return true;
}

bool larger(const Size& a, const Size& b)
{
    if (a.m == 0.0 || b.m == 0.0)
        return a.m > b.m;
    if (a.x != b.x)
        return a.x > b.x;
    return a.m > b.m;
}

} // namespace

namespace detail {

std::size_t nestCachePeak()
{
    return t_cachePeak;
}

} // namespace detail

Nesting nest(const Paths& closedPaths, double tol)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    // Input outside the domain, the loops taken as closed, and a tol outside it (0 is the
    // automatic eps), are refused with the result of no loops (options.h).
    Paths closed = closedPaths;
    for (Path& p : closed)
        p.closed = true;
    Options asked;
    asked.eps = tol;
    if (!inDomain(closed) || !inDomain(asked)) {
        t_cachePeak = 0;
        return Nesting();
    }
    return detail::nestLoops(closed, tol);
}

namespace detail {

// The work of nest() without its domain check: the library's own loops
// (the output loops of an operation) are parts of work inside the domain, and the eps of that
// work follows the rule of 4.1, which goes down to 2^-282 for a box of half diagonal 2^-250 and
// to the floor of the doubles' terms below. Neither is a caller's number, so neither is judged
// by the domain of a caller's tol or of a caller's path.
Nesting nestLoops(const Paths& closedPaths, double tol)
{
    t_cachePeak = 0;
    const std::size_t n = closedPaths.size();
    Nesting out;
    out.parent.assign(n, -1);
    out.depth.assign(n, 0);
    out.duplicateOf.assign(n, -1);
    out.crossing.assign(n, false);
    // One loop has no other to lie in, repeat or cross: top level, depth 0.
    if (n <= 1)
        return out;

    Loops L;
    L.loops = closedPaths;
    for (Path& p : L.loops)
        p.closed = true;
    // 0 asks for the automatic eps; a tolerance under the floor of 4.1 is raised to it. Below
    // the floor a witness would be decided at distances under the rounding of sd and of the
    // pieces, where its winding number is no longer certain, and the same loop split into
    // other segments could turn from a duplicate into a crossing.
    if (!(tol > 0.0))
        tol = tolerance(boundsOf(L.loops));
    const double floorTol = minTolerance(boundsOf(L.loops));
    if (tol < floorTol)
        tol = floorTol;

    // The order: |area|, largest first; ties by index. Each loop on its own scale.
    // Each Size (an exact area) is found only where the bounds of the areas in doubles do not
    // decide a comparison: the order is the same.
    std::vector<Size> size(n);
    std::vector<std::uint8_t> sized(n, 0), bounded(n, 0);
    std::vector<double> lo(n, 0.0), hi(n, 0.0);
    std::vector<Box> box(n);
    for (std::size_t i = 0; i < n; ++i) {
        box[i] = detail::pathBounds(L.loops[i]);
        bounded[i] = !box[i].empty() && areaBounds(L.loops[i], lo[i], hi[i]) ? 1 : 0;
    }
    auto sizeAt = [&](std::size_t i) -> const Size& {
        if (!sized[i]) {
            size[i] = box[i].empty() ? Size() : sizeOf(L.loops[i], box[i]);
            sized[i] = 1;
        }
        return size[i];
    };
    std::vector<int> order(n);
    for (std::size_t i = 0; i < n; ++i)
        order[i] = static_cast<int>(i);
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
        const std::size_t ua = static_cast<std::size_t>(a), ub = static_cast<std::size_t>(b);
        if (bounded[ua] && bounded[ub]) {
            if (lo[ua] > hi[ub])
                return true;
            if (lo[ub] > hi[ua])
                return false;
        }
        return larger(sizeAt(ua), sizeAt(ub));
    });
    std::vector<int> rank(n);
    for (std::size_t k = 0; k < n; ++k)
        rank[static_cast<std::size_t>(order[k])] = static_cast<int>(k);

    // The work, scaled by a power of two where the coordinates are far from 1.
    const int e = scaleExponent(largestCoordinate(boundsOf(L.loops)));
    if (e != 0) {
        for (std::size_t i = 0; i < n; ++i) {
            L.loops[i] = scaledPath(L.loops[i], -e);
            box[i] = detail::pathBounds(L.loops[i]);
        }
        tol = std::scalbn(tol, -e);
    }
    build(L);

    // The loops whose boxes can meet, by a tree over the loop boxes.
    std::vector<Box> grownBox(n);
    std::vector<bool> usable(n);
    for (std::size_t i = 0; i < n; ++i) {
        usable[i] = !box[i].empty();
        grownBox[i] = usable[i] ? detail::BoxTree::grown(box[i], tol) : Box();
    }
    std::vector<Box> treeBox;
    std::vector<int> treeLoop;
    for (std::size_t i = 0; i < n; ++i)
        if (usable[i]) {
            treeBox.push_back(grownBox[i]);
            treeLoop.push_back(static_cast<int>(i));
        }
    detail::BoxTree loopTree;
    loopTree.build(treeBox);

    // Exact duplicates (the same vertices, bulges and closure, bit for bit) stand in the same
    // relations to every loop; each relation is found once per pair of groups.
    const std::vector<int> group = exactGroups(L.loops);
    std::vector<std::size_t> groupSize(n, 0);
    for (std::size_t i = 0; i < n; ++i)
        ++groupSize[static_cast<std::size_t>(group[i])];
    Cache cache;

    // Every pair, the earlier loop i against the later loop j.
    std::vector<std::vector<int>> inside(n);       // inside[j]: the loops j is inside
    std::vector<int> later;
    for (std::size_t k = 0; k < n; ++k) {
        const int i = order[k];
        const std::size_t ui = static_cast<std::size_t>(i);
        if (!usable[ui])
            continue;
        later.clear();
        loopTree.overlaps(grownBox[ui], [&](std::int32_t item) {
            const int j = treeLoop[static_cast<std::size_t>(item)];
            if (rank[static_cast<std::size_t>(j)] > static_cast<int>(k))
                later.push_back(j);
        });
        std::sort(later.begin(), later.end(),
                  [&](int a, int b) { return rank[static_cast<std::size_t>(a)] < rank[static_cast<std::size_t>(b)]; });
        for (int j : later) {
            const std::size_t uj = static_cast<std::size_t>(j);
            Relation ij, ji;
            relation(L, group, groupSize, i, j, tol, cache, ij, ji);
            if (ij.both() || ji.both()) {
                out.crossing[ui] = true;
                out.crossing[uj] = true;
            }
            if (ij.none() && ji.none()) {
                if (out.duplicateOf[uj] < 0)
                    out.duplicateOf[uj] = i;           // the first in the order
                continue;
            }
            if (ji.inOnly())
                inside[uj].push_back(i);
            else if (ij.inOnly())
                inside[ui].push_back(j);
        }
    }

    // Parents: loops by the number of their containers (duplicates are not containers), then
    // by the order; the parent is the container taken last before the loop.
    std::vector<int> containers(n, 0);
    for (std::size_t i = 0; i < n; ++i)
        for (int j : inside[i])
            if (out.duplicateOf[static_cast<std::size_t>(j)] < 0)
                ++containers[i];
    std::vector<int> byCount(order);
    std::stable_sort(byCount.begin(), byCount.end(), [&](int a, int b) {
        return containers[static_cast<std::size_t>(a)] < containers[static_cast<std::size_t>(b)];
    });
    std::vector<int> taken(n);
    for (std::size_t k = 0; k < n; ++k)
        taken[static_cast<std::size_t>(byCount[k])] = static_cast<int>(k);
    for (int i : byCount) {
        const std::size_t ui = static_cast<std::size_t>(i);
        if (out.duplicateOf[ui] >= 0)
            continue;
        int parent = -1;
        for (int j : inside[ui]) {
            const std::size_t uj = static_cast<std::size_t>(j);
            if (out.duplicateOf[uj] >= 0 || taken[uj] > taken[ui])
                continue;
            if (parent < 0 || taken[uj] > taken[static_cast<std::size_t>(parent)])
                parent = j;
        }
        out.parent[ui] = parent;
        out.depth[ui] = parent < 0 ? 0 : out.depth[static_cast<std::size_t>(parent)] + 1;
    }
    // Duplicates, in the order: the loop duplicated comes first and is settled.
    for (int i : order) {
        const std::size_t ui = static_cast<std::size_t>(i);
        if (out.duplicateOf[ui] < 0)
            continue;
        const std::size_t d = static_cast<std::size_t>(out.duplicateOf[ui]);
        out.parent[ui] = out.parent[d];
        out.depth[ui] = out.depth[d];
    }
    return out;
}

} // namespace detail
} // namespace camclip
