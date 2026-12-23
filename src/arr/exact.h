// CamClip v1. SPDX-License-Identifier: MIT
//
// The exact kernel of the noding method (the manual: "The Exact Kernel of Noding"). A drawing is
// made of the exact objects below (XPrim), and nothing about it is rounded.
#pragma once

#include <algorithm>
#include <cstdint>
#include <iterator>
#include <utility>

#include "arr/longdouble.h"
#include "camclip/types.h"

namespace camclip {
namespace detail {

// =============================================================================================
// The kernel.
//
// Numbers. Every input is a double, eps is a double, and every constant is an integer times a
// power of two (the radii of noding are integers times 2^k times eps, a weight is an
// integer j times q = eps^2 2^-96). Every curve and every point below is defined from them by a
// fixed formula without division: a curve is
//
//     E(X) = W |X|^2 + G.X + K,   W >= 0 (W = 0: a line),
//
// and a point is ((px + qx sqrt(D)) / den, (py + qy sqrt(D)) / den) with den > 0 and D >= 0,
// where W, G, K, p, q, D and den are polynomials in the inputs with integer coefficients (times
// powers of two). Every decision is the sign of such a polynomial, of P + Q sqrt(D), or of an
// element of Q(sqrt(D1), sqrt(D2)), and is exact. It is taken in up to three stages, each of
// which answers only when its error bound proves the sign:
//
//   stage 0  doubles, with the a-priori bound gamma_c * m of each value (m bounds the sum of the
//            absolute values of its terms, c counts its operations; no underflow or overflow,
//            else the stage abstains);
//   stage 1  long double, with a running error bound;
//   stage 2  integers of any length times powers of two: exact.
//
// The answer never depends on the stage that gave it. Gate G1 (t_exact_kernel) checks every
// family against an independent oracle, stage by stage.
//
// Preconditions (the callers establish them on entry, before any of this is called):
// every input double is finite (a non-finite one makes every function return at once with an
// unspecified answer, xRound NaN, never loop); and the curve of a Segment has a != b, since a
// segment of length 0 has no line or circle (E = 0 everywhere). The exceptions are the
// functions that take S as a point set: xSegmentDistanceCompare measures to the point a, and
// xFootInterior is false (a point has no interior).

// A length n 2^shift eps (the radii of noding: rho = 11 2^-4, 1/2 = 1 2^-1, delta_M =
// 3 2^-1, R = 1 2^2, and so on).
struct XLen {
    std::int32_t num = 0;
    std::int32_t shift = 0;
};

// An exact curve.
//
//   Segment   the curve of the normalised segment (a, b, bulge): the line through a and b
//             (bulge 0) or the circle through a and b with that bulge (0 < |bulge| <= 1; the
//             arc from a to b turns counter-clockwise for bulge > 0). E is cross(b - a, X - a)
//             for a line (positive left of a -> b) and 4 |bulge| (|X - c|^2 - r^2) for a circle
//             (negative inside).
//   Disc      the circle |X - a| = r (r an XLen of eps): E = |X - a|^2 - r^2.
//   Bisector  the power bisector of the vertices a (weight ja q) and b (weight jb q), q =
//             eps^2 2^-96: E = pi_a(X) - pi_b(X), pi_v(X) = |X - v|^2 - w_v. E <= 0 where a is
//             at least as near in power as b. Any two int64 weights are taken exactly (noding
//             keeps |ja - jb| below 2^48, Lemma W, but the kernel does not rely on it).
//
// The direction of a line: a -> b for a Segment line; for a Bisector, b - a turned clockwise.
// In general it is (Gy, -Gx).
struct XCurve {
    enum class Kind : std::uint8_t { Segment, Disc, Bisector };
    Kind         kind = Kind::Segment;
    Point        a, b;
    double       bulge = 0.0;
    double       eps = 0.0;
    std::int64_t ja = 0, jb = 0;
    XLen         r;

    static XCurve segment(Point a, Point b, double bulge);
    static XCurve disc(Point centre, XLen radius, double eps);
    static XCurve bisector(Point v, std::int64_t jv, Point u, std::int64_t ju, double eps);
    bool circle() const;     // Segment with bulge != 0, or Disc
};

// An exact point, given by how it is made.
//
//   Double   the double point p.
//   Meet     common point `index` of the curves c1 and c2 (from xCurvesMeet). Two lines meet in
//            one point (index 0). A line and a circle, or two circles, meet in the points
//            ordered along the line, first index 0: for two circles the line is their radical
//            axis directed to the right of the line from the centre of c1 to that of c2. A
//            tangency is one point, index 0.
//   Extreme  the leftmost (side -1) or rightmost (side +1) point of the circle c1.
//   Foot     for a circle c1: the point of c1 nearest to (side +1) or farthest from (side -1)
//            the double point p, which must not be its centre. For a line c1: the foot of p.
struct XPoint {
    enum class Kind : std::uint8_t { Double, Meet, Extreme, Foot };
    Kind        kind = Kind::Double;
    std::int8_t index = 0;   // Meet: the root; Extreme, Foot: the side
    Point       p;
    XCurve      c1, c2;

    static XPoint at(Point p);
    static XPoint meet(const XCurve& c1, const XCurve& c2, int index);
    static XPoint extreme(const XCurve& circle, int side);
    static XPoint foot(const XCurve& curve, Point p, int side);
};

// A piece: the part of a Segment curve from s to e that is strictly monotone in x
// (on a circle: inside one half, half = +1 for y >= cy, -1 for y <= cy) or a vertical segment.
// For a line, half is 0. s and e lie on the curve.
struct XPiece {
    XCurve      curve;
    std::int8_t half = 0;
    XPoint      s, e;
};

// A primitive of a drawing, or an output edge.
//
//   Spoke   the segment from the double point v to the point b (b may be a Double: then it is
//           a segment between two doubles).
//   Part    a curve part: the closed part of piece.curve from piece.s to piece.e, inside the
//           piece (monotone, or vertical).
//   Arc     the arc of the Segment curve arc (its ends arc.a and arc.b, at most half a turn);
//           with bulge 0 the line segment from arc.a to arc.b, with length 0 the point arc.a.
struct XPrim {
    enum class Kind : std::uint8_t { Spoke, Part, Arc };
    Kind   kind = Kind::Spoke;
    Point  v;
    XPoint b;
    XPiece piece;
    XCurve arc;

    static XPrim spoke(Point v, const XPoint& b);
    static XPrim part(const XPiece& piece);
    static XPrim arcOf(const XCurve& segmentCurve);
};

// X1. The common points of two curves: -1 if they are the same curve, else their number (0, 1
// or 2), written to out[0 .. n) in the order of XPoint::Meet.
int xCurvesMeet(const XCurve& c1, const XCurve& c2, XPoint out[2]);
// Whether meet k of the n points X that xCurvesMeet gave for the Segment curves c1 and c2 is shown to be a common
// stored end u of both; false where it is not shown.
bool xMeetIsEnd(const XCurve& c1, const XCurve& c2, const XPoint X[2], int n, int k, Point& u);

// X1, X7. Whether the point X, which lies on piece.curve, lies on the closed piece.
bool xOnPiece(const XPiece& piece, const XPoint& X);

// X2. The double nearest to the x (axis 0) or y (axis 1) coordinate of X, ties to even; +0.0
// where the coordinate is below eps 2^-600 in magnitude (0 included). Every result other than
// 0 is then a normal double at every power-of-two scale of the domain (eps >= 2^-286), so the
// rounding commutes with the scaling; the flush moves
// a point by less than eps 2^-600, far inside eta = eps / 45. At the top the rounding is that
// of IEEE 754: a magnitude of at least DBL_MAX + 2^970 gives +-infinity (a meet of two nearly
// parallel lines can lie there although every input is in the domain; node() never rounds
// such a point, Theorem 14), and the commuting with 2^k holds wherever both
// roundings are finite. NaN if X does not exist (a Meet index beyond the roots) or an input is
// not finite.
double xRound(const XPoint& X, int axis, double eps);
// Both coordinates, with one evaluation of the point: {xRound(X, 0, eps), xRound(X, 1, eps)}.
Point xRoundPoint(const XPoint& X, double eps);

// X3. The sign of |p - v|^2 - (eps/2)^2.
int xWeldCompare(Point p, Point v, double eps);

// X4, X5, X6, X11. The sign of E(X) for the curve (for a Bisector: the power comparison
// pi_a(X) - pi_b(X); for a Disc: |X - a|^2 - r^2; for a Segment: the side of X).
int xConditionSign(const XCurve& curve, const XPoint& X);

// X5. The sign of |X - Y|^2 - (r eps)^2.
int xDistanceCompare(const XPoint& X, const XPoint& Y, XLen r, double eps);

// X6. The points of the closed piece on the curve cond, as xCurvesMeet: -1 if cond contains
// the piece's curve, else their number, in out[0 .. n).
int xPieceMeets(const XPiece& piece, const XCurve& cond, XPoint out[2]);

// X7. The order of A and B along the piece (from s to e): -1 if A comes first, 0 equal, 1.
int xComparePosition(const XPiece& piece, const XPoint& A, const XPoint& B);
// The same with the piece's direction given: dir is the sign of the piece's key coordinate (x,
// or y on a vertical line) at e minus that at s, as the caller decided it exactly (an X7 of the
// coordinates of e and s); 0 makes the decision find it itself, as the form above does.
int xComparePosition(const XPiece& piece, const XPoint& A, const XPoint& B, int dir);
// X7. The direction of the piece on its key coordinate: the sign of that coordinate at e minus
// that at s (0 only after a kernel error).
int xPieceDirection(const XPiece& piece);
// X7. The sign of coordinate `axis` of the end a (end 0) or b (end 1) of the arc c (a Segment with
// a bulge) minus that of its centre.
int xEndFromCentre(const XCurve& c, int end, int axis);

// For the tests only (per thread): the identities of X7 beyond equal descriptions (a meet with
// the bisector of v and u against the same meet with that of u and v) on (default) or off. No
// answer depends on it.
void setKernelIdentityShortcutsForTest(bool enabled);

// The coordinate X7 orders a piece by: 1 (y) for a vertical line, else 0 (x).
inline int xPieceAxis(const XPiece& piece)
{
    return (!piece.curve.circle() && piece.curve.a.x == piece.curve.b.x) ? 1 : 0;
}

// X8. The order of the directions b1 - v and b2 - v by angle counter-clockwise from (1, 0) in
// [0, 2 pi): -1 if b1 - v comes first, 0 if they are the same direction, 1. Neither may be v.
int xAngleCompare(Point v, const XPoint& b1, const XPoint& b2);
// The same against the direction d (a double vector, not zero).
int xAngleCompareDirection(Point v, const XPoint& b, Point d);

// X9. For a primitive that is not vertical, is x-monotone (an Arc: in one half of its circle,
// so not with a vertical chord) and whose closed x range holds y.x: the sign of y.y minus the
// y of the primitive at abscissa y.x (+1: the primitive passes below y). Spoke, Part and Arc
// are all answered.
int xBelow(const XPrim& prim, Point y);

// X10. Whether the primitive lies in N(S, r eps), the closed set of points within r eps of the
// Segment S (an arc of at most half a turn).
bool xInside(const XPrim& prim, const XCurve& S, XLen r, double eps);

// X11. Whether the point of S nearest to p is interior to S (and, for an arc, p is not its
// centre): for a line, 0 < (p - a).(b - a) < |b - a|^2; for an arc, p strictly inside the
// cone of the arc from its centre.
bool xFootInterior(const XCurve& S, Point p);
// X11. The sign of dist(X, S) - d eps, S a Segment (its ends included).
int xSegmentDistanceCompare(const XCurve& S, const XPoint& X, XLen d, double eps);

// ---- Counters, per family, over the life of the thread.

enum class XFamily : std::uint8_t { X1, X2, X3, X4, X5, X6, X7, X8, X9, X10, X11, Count };

struct XFamilyStats {
    long long stage0 = 0;     // decisions taken in stage 0
    long long stage1 = 0;     // in stage 1
    long long exact = 0;      // in stage 2
    long long maxBits = 0;    // the longest integer of stage 2, in bits
    long long maxDegree = 0;  // the largest degree of a value of stage 2 in the inputs
    // The largest bits - (1378 degree + log2(coefficient sum) + 32) of a value of stage 2: at
    // most 0 (exact.cpp, struct Ex), and the largest log2(coefficient sum) / degree.
    double maxExcess = -1e300;
    double maxLcPerDegree = 0.0;
};

XFamilyStats* xKernelStats();     // XFamily::Count entries
// Whether stage 2 records maxBits, maxDegree, maxExcess and maxLcPerDegree (process-wide, off by
// default; gate G1 turns it on). No answer depends on it.
void xKernelSetExactStats(bool on);
void xKernelResetStats();

// Kernel errors, over the life of the thread: the decisions that met a
// point that does not exist (a Meet index beyond the roots, the extreme of a line, the foot of a
// circle's centre) or a value that is not finite. Each such decision answers as the function above
// says (0 points, sign 0, false, NaN), which is not an answer about the input: a caller that can
// meet one reads this counter and fails (node() and construct() return Status::InvalidInput with
// NodingStats::kernelErrors set). Inside the domain it stays 0 (Theorem 14). Not reset by xKernelResetStats.
long long xKernelErrors();
// The times this thread came to stage 1, or to a decision in long double before the stages, with
// the x87 precision control below 64 bits: the bounds of both assume 64 bits, which every public
// entry sets for its call (core/fpenv.h). The decisions before the stages are then not tried. 0 unless a path into the kernel misses its guard. Not reset by
// xKernelResetStats.
long long xKernelLowPrecision();
// For the regression of the kernel errors only: after `after` further decisions of `family`, the
// next one fails as a kernel error (once); after < 0 turns it off. Per thread.
void xKernelFailForTest(XFamily family, long long after);
// Whether an injected error is armed (xKernelFailForTest) or a stage runs alone (xKernelSetStage).
bool xKernelTestHooksOn();

// For gate G1 only: run one stage alone. A stage that cannot decide makes the call return an
// arbitrary value and sets the flag that xKernelUndecided() reads and clears.
enum class XStage : std::uint8_t { All, Stage0, Stage1, Exact };
void xKernelSetStage(XStage stage);
bool xKernelUndecided();
// For the tests (per thread): whether the filters work in the frame of an anchor near the points
// of each decision (on by default). Off, they take the coordinates as they
// are. No result depends on it; the tests prove that on their corpora.
void xKernelSetFilterFrame(bool on);
// A decision a caller takes without the stages: counted in stage 0 of the
// family and subject to xKernelFailForTest; false when an injected error fires (counted).
bool xKernelShortcut(XFamily family);

// The calling thread's kernel state, found once for a pass that takes many decisions (with
// MinGW's emulated thread-local storage every access to it takes a lock, about 10 ns,
// and noding bird1 takes 2.6e5 shortcuts). The forms below are the ones above with the state
// given; a handle is used only on the thread that made it, while that thread runs.
struct XKernel {
    void* state = nullptr;
};
XKernel xKernelOfThread();
bool xKernelShortcut(XKernel k, XFamily family);
int xDistanceCompare(XKernel k, const XPoint& X, const XPoint& Y, XLen r, double eps);

// X8 for the many rays of one fan: the ray from v to b in long double, found once (the filter of
// xAngleCompare: b - v within e in each coordinate, and its half when that is decided), and the
// order of two such rays where it is clear of their errors. ok is false where the filters may not
// be used (not all stages on, or not the x87 precision; nothing is counted) or b is not known
// closely enough. xAngleOrderOfRays returns kRayOrderUnknown where it does not decide; its other
// answers are those of xAngleCompare, and a caller counts each as a decision of X8
// (xKernelShortcut).
struct XRay {
    Ld x = Ld(0.0), y = Ld(0.0), e = Ld(0.0);
    int half = 0;
    bool ok = false;
};
const int kRayOrderUnknown = 2;
void xRayOf(XKernel k, Point v, const XPoint& b, XRay& out);
int xAngleOrderOfRays(const XRay& a, const XRay& b);

// ---- Sorting by the kernel.
//
// The sort of every range whose order is decided by the kernel (X7 along a piece, X8 about a
// vertex). A comparator that meets a kernel error is not a strict weak order: the decision that
// failed answers 0 ("equal") and the tie-break then answers what the other decisions contradict.
// std::sort is undefined for such a comparator, and libstdc++'s unguarded insertion then reads
// and writes past the range. This sort, whatever the comparator answers,
// reads and writes only inside [first, last), makes O(n log n) comparisons and leaves a
// permutation of the range, so the run goes on to the check of xKernelErrors() and fails there.
// For a strict weak order in which no two elements are equivalent (every
// comparator that uses it breaks its ties) the result is the one sorted order, the result of
// std::sort. It allocates nothing: a guarded insertion sort up to 16 elements, a heap sort
// above.
template <class It, class Less>
void xSort(It first, It last, Less less)
{
    using D = typename std::iterator_traits<It>::difference_type;
    const D n = last - first;
    if (n < 2)
        return;
    if (n <= 16) {
        for (D i = 1; i < n; ++i) {
            auto x = std::move(first[i]);
            D j = i;
            for (; j > 0 && less(x, first[j - 1]); --j)
                first[j] = std::move(first[j - 1]);
            first[j] = std::move(x);
        }
        return;
    }
    // Every index below is checked against the heap's size m <= n before it is read.
    auto sift = [&first, &less](D i, D m) {
        for (;;) {
            D c = 2 * i + 1;
            if (c >= m)
                return;
            if (c + 1 < m && less(first[c], first[c + 1]))
                ++c;
            if (!less(first[i], first[c]))
                return;
            std::iter_swap(first + i, first + c);
            i = c;
        }
    };
    for (D i = n / 2; i-- > 0;)
        sift(i, n);
    for (D m = n - 1; m > 0; --m) {
        std::iter_swap(first, first + m);
        sift(0, m);
    }
}

} // namespace detail
} // namespace camclip
