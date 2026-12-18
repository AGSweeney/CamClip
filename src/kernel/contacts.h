// CamClip v1. SPDX-License-Identifier: MIT
//
// The contact kernel: where two pieces meet, within the tolerance eps of
// one operation. A piece is a line segment or an arc of at most half a turn, the part of an
// immutable supporting curve (4.2) between two end points. contacts() is evaluated once per
// pair; it is symmetric: the pair is put in a fixed order (by id, then by the data) before any
// arithmetic, so contacts(B, A) is contacts(A, B) with the roles exchanged, bit for bit.
//
// What is reported, in this order of decision:
//
//   1. End contacts. An end point e of one piece with |sd(e)| <= eps against the other
//      piece's curve that is on the other piece (rule 4 below). The point is e itself, bit
//      for bit; nothing new is made. Two ends with the same coordinates are one contact. An
//      end that the caller names as shared (the same vertex id on both pieces, consecutive
//      segments of one path) is known and is not reported; it still bounds overlaps.
//   2. Overlaps. The known points of step 1 (with the shared ones), in order along A: two
//      consecutive ones more than eps apart bound a stretch of A. Its middle must be on B,
//      and the stretch within eps of B's curve at every point: the distance from B along it
//      has its extremes at the ends (known points, within eps) and at the critical points
//      of the two curves (where the normal of A passes through B's centre, or is parallel to
//      B's normal), so the middle and the critical points inside the stretch are tested.
//      Such a stretch is an overlap, reported with its two ends on both pieces, and no
//      interior point is looked for inside it. Centres and radii are never compared to decide
//      coincidence.
//   3. Interior points: crossings of the two curves (line/line, line/arc, arc/arc), and
//      touches where the curves come within eps of each other without crossing by more than
//      eps. A touch is placed at the middle of the closest pair of points of the two curves.
//      Lines closer to parallel than eps over the longer piece, and arcs of one circle (each
//      within eps of the other everywhere: centre distance plus radius difference at most
//      eps), have no interior point: the ends decide. A point is kept if it is within the
//      extent of both pieces (rule 4 without its allowance at the ends), outside every
//      overlap, and not the meeting a point of step 1 already stands for: more than eps / 2
//      from it, and between the two at least one piece leaves the eps band of the other
//      curve (tested as in step 2). Near a shallow meeting a computed point lies anywhere
//      within eps / sin(phi) of it along the curves. A crossing just beyond the end of a piece
//      is not a contact of this pair: either that end is within eps of the other curve and is
//      already an end contact, or the pieces do not come within eps of each other there.
//   4. On a piece: within eps of one of its end points, or within its extent: the
//      projection onto the curve lies in the piece's range [s0, s1]. (The side of the chord,
//      which 4.4 names, is not enough for a point that is near the circle but not on it: for
//      a flat arc such a point beyond an end can lie on the chord's line.)
//   5. Residual check (C1, section 4.6). Every interior point is measured against both
//      curves with sd. A crossing must be within eps / 8 of both; a touch, whose curves are
//      g apart (g <= eps), within g / 2 + eps / 8 of both. A point above its bound is moved
//      onto the curves (a crossing: projected onto each curve in turn, twice; a touch: to the
//      middle of its two projections, twice) and measured again. A point still above the
//      bound is kept, marked, and counted in residualFailures (Report::kernelResiduals).
//
// Parameters are arc lengths along the supporting curve, as in Edge::t0 and Edge::t1. The
// parameter of a point on a piece is that of its projection onto the curve, limited to the
// piece's range [s0, s1]; an end of the piece itself has exactly s0 or s1.
//
// Contacts and overlaps are listed in order along the piece that comes first in the fixed
// order of the pair (smaller id), so that the two calls give the same list.
#pragma once

#include <cstdint>

#include "arr/arrangement.h"

namespace camclip {
namespace detail {

struct ContactPiece {
    const Curve* curves = nullptr;  // the curve table; sd goes through bases (4.2)
    std::int32_t curve = 0;         // the supporting curve: curves[curve]
    Point  p0, p1;                  // end points: p0 at s0, p1 at s1
    double s0 = 0.0, s1 = 0.0;      // arc lengths along the curve, s0 < s1, at most half a turn
    std::int32_t v0 = -1, v1 = -1;  // vertex ids of the ends; -1: not known
    std::int32_t id = 0;            // orders the pair
};

// A piece that is a whole segment on its own curve (anchor at a): s0 = 0, s1 = length. The
// curve must outlive the piece.
ContactPiece pieceOfSegment(const Curve& curve, Point a, Point b, double length,
                            std::int32_t id = 0);

enum class ContactKind : std::uint8_t {
    End,        // an end point of a piece (endA or endB says which)
    Cross,      // a computed crossing of the two curves
    Touch       // a computed point where the curves touch (or meet within eps)
};

struct Contact {
    Point       p;               // the point
    double      tA = 0.0;        // parameter on A
    double      tB = 0.0;        // parameter on B
    double      residual = 0.0;  // largest |sd| of p from the two curves
    double      gap = 0.0;       // touches: the distance of the two curves there (<= eps)
    ContactKind kind = ContactKind::End;
    std::int8_t endA = -1;       // 0 or 1 if p is that end of A, else -1
    std::int8_t endB = -1;       // the same for B
    bool        failed = false;  // the residual check failed (counted in residualFailures)
};

struct ContactOverlap {
    double tA0 = 0.0, tA1 = 0.0;    // the stretch of A, tA0 < tA1
    double tB0 = 0.0, tB1 = 0.0;    // its ends on B: tB0 belongs to tA0 (either order)
};

struct ContactResult {
    static constexpr int maxContacts = 6;   // four ends and two interior points
    static constexpr int maxOverlaps = 3;
    int            count = 0;
    Contact        c[maxContacts];          // in order along the first piece of the fixed order
    int            overlaps = 0;
    ContactOverlap o[maxOverlaps];          // the same order
    int            residualFailures = 0;
};

ContactResult contacts(const ContactPiece& A, const ContactPiece& B, double eps);

// The transversal crossings of the two whole curves (two lines that are not parallel; a line
// and a circle whose centre is nearer the line than the radius; two circles with |r1 - r2| < D
// < r1 + r2), placed by the formulas of step 3 and corrected as in step 5, and kept if then
// within eps / 8 of both curves (the bound of step 5; near a tangency the formulas can lose
// a point altogether); at most 2, in no
// particular order. None of the shortcuts of step 3 apply: two nearly parallel lines, two
// nearly equal circles and a near tangency have their crossings too. Symmetric like
// contacts(). For noding's crossing pass (arr/noding.h).
int curveCrossings(const ContactPiece& A, const ContactPiece& B, double eps, Point* out);

// The rule of step 4, exposed for the callers that classify points themselves.
bool onPiece(const ContactPiece& piece, Point p, double eps);
// The parameter of p on the piece: that of its projection, limited to [s0, s1].
double paramOnPiece(const ContactPiece& piece, Point p);

} // namespace detail
} // namespace camclip
