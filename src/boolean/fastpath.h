// CamClip v1. SPDX-License-Identifier: MIT
//
// The fast path of booleans on regions: which
// top-level subtrees of the operands stay out of the arrangement, and how a result is assembled
// from the arrangement's region and the subtrees copied past it.
//
// A top-level subtree is an outer loop at depth 0 with everything nested in it; its box is the
// box of that loop. With g = 4 eps, the subtree S of operand i ENTERS the arrangement when
//
//   (a) grown(box(S), g) meets grown(box(T), g) for a subtree T of another operand, or
//   (b) the same holds for a subtree T of operand i that enters,
//
// and is BYPASSED otherwise (the least fixpoint: the entering subtrees are the components, under
// "grown boxes meet within one operand", that hold a subtree meeting another operand). A
// bypassed subtree is then more than 8 eps - (rounding of the box test, under eps / 16) from
// every point of every entering input loop, in each coordinate. Why that is enough:
//
//   1. Membership. No loop of another operand comes near the subtree, so every point of it is
//      outside every other operand (each operand's loops are disjoint from it and none of them
//      surrounds it: a loop that surrounds it has a box that contains its box). So the subtree
//      is in the result exactly as the operation says: copied for a union, an xor, and
//      the subject of a difference; dropped for an intersection and the clip of a difference.
//   2. I1. Every point of a loop the arrangement outputs is within 4 eps of an entering input
//      segment (G3), so inside the union of the entering boxes grown by 4 eps; a bypassed loop
//      lies in its own box, which is farther than that. Bypassed loops of one operand are as
//      disjoint as they were in it (I1 of the operand), and bypassed loops of two operands are
//      in boxes that do not meet.
//   3. Nesting. A point of a bypassed loop is farther than 4 eps from every entering input and
//      lies outside every entering subtree (of its own operand: two top-level subtrees of a
//      region are disjoint; of the others: by 1), so its winding is 0 in every channel and G3
//      puts it outside the arrangement's result. The innermost result loop that holds it is
//      therefore a hole (or there is none), and the copied subtree becomes a child of that hole,
//      not a top-level loop: the top level is wrong inside a frame of entering
//      loops).
//   4. The eps of the copied geometry. A copied loop is stored bit for bit,
//      so the rules of the result that depend on eps (G12 / I4: |area| > eps * length; the
//      strict form of 3.2: no chord of eps / 2 or less, no arc of sagitta under eps, no radius
//      above Rmax = eps 2^44) hold for it at the result's eps only if they held at that eps in
//      its operand. An operand holds them at its own eps (G16), and nothing else is known: at a
//      larger eps a thin loop is a sliver and a short segment breaks the chord rule; at a smaller
//      one an arc can be above the cap. So a subtree may be bypassed only if its operand is not a
//      Fallback (which holds G12 only) and either its operand's eps is the operation's eps, bit
//      for bit, or each of its loops holds those rules at the operation's eps, checked: the
//      strict form of 3.2 holds for a loop at eps exactly when normalizePath at eps (which is
//      that rule) returns it bit for bit; G12 by |area| (stored exact, rounded once) >
//      eps * length (1 + 2^-30), the margin covering the rounding of the length. Otherwise
//      the subtree enters (and is read again by the extraction at the operation's eps, as
//      without the fast path).
//   5. The attempt. Items 2 and 3 use G3 at 4 eps of the eps g is taken
//      from. Attempts 0 and 1 of the driver node at that eps; attempts 2 and 3 node at 16 eps,
//      where the arrangement's output is only within 64 eps of its input, and the result's eps
//      is 16 eps (item 4 again). So a region operation that bypassed something and whose
//      arrangement needed attempt 2 or 3 is run again with every subtree entering (none = true
//      below): the result is then the driver's own, which holds G1 to G15 at the eps it reports.
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "camclip/region.h"

namespace camclip {
namespace detail {

// One top-level subtree of an operand: contours [first, last) of the operand's region.
struct Subtree {
    std::int32_t operand = 0;
    std::int32_t first = 0, last = 0;
};

// Whether the subtree [first, last) of `operand` may be copied into a result of eps `eps`
// (item 4): the operand is not a Fallback, and its eps is `eps` bit for bit or every loop of the
// subtree holds the rules at `eps` (normalizePath at eps leaves it bit for bit; G12 with a margin).
bool mayBypass(const Region& operand, std::int32_t first, std::int32_t last, double eps);

// The top-level subtrees of every operand and, per subtree, whether it enters (1) or is
// bypassed (0), by (a) and (b) above with g = 4 eps, every subtree of an operand that may not be
// bypassed (item 4) entering; with `none`, every subtree enters (item 5).
void bypassPartition(const Region* const* operands, std::size_t count, double eps, bool none,
                     std::vector<Subtree>& subtrees, std::vector<std::uint8_t>& enters);

// The region of `arrangement` with the subtrees `copy` of the operands added, each under the
// innermost loop of `arrangement` that holds its first vertex (or at the top), the whole put in
// the order of 3.4. The status and eps are those of `arrangement`.
Region withCopiedSubtrees(const Region& arrangement, const Region* const* operands,
                          const std::vector<Subtree>& copy);

// SEPARATED OPERANDS. When no segment of an operand comes within 8 eps of a segment of another
// operand, the result needs no arrangement:
//
//   1. The gap. distSegSeg is exact to the last places of the size of the work (primdist.h), and
//      eps is at least 32 ulp of it (options.h), so a computed gap above 8 eps is a true gap
//      above 7 eps. Pairs are tested where the boxes of the two segments, grown by 8 eps, meet;
//      other pairs are farther apart than that.
//   2. Membership. Every loop of an operand then lies, all of it, inside or outside each other
//      operand: it is connected and meets no boundary of the other. So the windings of the other
//      channels are constant along it, those at its first vertex (located with tol 0: the
//      vertex is farther than 7 eps from every other operand's loop). In its own channel the
//      winding is 1 on its left and 0 on its right (a region's material lies left of each of
//      its loops; loops of one operand do not overlap). The loop is a boundary of the result
//      exactly when the selection differs on its two sides, which is the exact result: a
//      point on no loop has the windings of the loops round it.
//   3. I1 and G3. The result's loops are input loops bit for bit (G3 at 0). Loops of one
//      operand are as disjoint as they were in it; loops of two operands are more than 7 eps
//      apart. Their nesting is found again (nestLoops) and each is turned by its depth.
//   4. The eps of the copied geometry: as item 4 above, every operand passes mayBypass at the
//      operation's eps.
//   5. The form of the loops. Loops of an operand that touch at a vertex (or a loop through one
//      vertex twice) are written by the arrangement as the side of the material decides (two
//      touching discs, one pinched hole); an operand with a vertex twice is left to it.
// False where any of this does not hold (then nothing is made); else out is the result, at eps.
bool separatedOperands(const Region* const* operands, const std::uint8_t* channelOf, std::size_t count, double eps,
                       bool (*select)(const std::int32_t* w, const void* ctx), const void* ctx, Region& out);
// For the tests only (per thread): false makes every operation without it; the count is of the
// operations made with it.
void setSeparatedForTest(bool enabled);
bool separatedEnabled();
long& separatedCount();

} // namespace detail
} // namespace camclip
