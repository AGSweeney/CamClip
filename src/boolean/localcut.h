// CamClip v1. SPDX-License-Identifier: MIT
//
// The local difference: inside the top-level subtrees of the subject that enter the arrangement
// (fastpath.h), the loops that the clip does not come near stay out of it as well, so that a cut
// in a stock with many holes costs the loops beside the cut and not all of them.
//
// Let K be the box of every entering loop of the clip and c = 32 eps. Every loop of the entering
// subtrees of the subject is of one of three kinds:
//
//   entering   it goes into the arrangement;
//   enclosing  it stays out, and it holds K and every entering loop of the subject inside it;
//   far        it stays out, and neither K nor an entering loop of the subject is inside it.
//
// A loop enters when the box of one of its segments meets K grown by c, or when it may not be
// copied (fastpath.h item 4); the rest follows as the least fixpoint of three rules:
//
//   (a) a loop that stays out and does not hold K, but holds an entering loop, enters;
//   (b) a loop that holds K, but not every entering loop, enters;
//   (c) a loop with a segment whose box grown by c meets the box of a segment of an entering loop
//       enters.
//
// (For a loop that enters by its place, (a) and (b) follow from (c); a loop that may not be copied
// can be anywhere.)
//
// No segment of a loop that stays out meets K, so the loop holds all of K or none of it, and the
// enclosing loops are a chain of the tree from the top level down to the innermost one, I. Why the
// result is that of the whole difference:
//
//   1. Membership. A far loop holds neither a point of the clip nor of an entering loop, and it is
//      disjoint from K: the material or the space inside it, down its subtree (which is far as a
//      whole, by (a)), is the subject's. Outside I the result is the subject's for the same reason.
//   2. Windings. Every entering loop and K lie inside every enclosing loop, so in the subject's
//      channel the enclosing loops add one number everywhere near them: 1 where I is an outer loop,
//      0 where it is a hole or there is none. The 1 is given by a stand-in, a rectangle round K and
//      the entering loops, at least 16 eps from them and inside the box of I. Its own loop in the
//      result is the one at the top level; it is taken out and I put in its place.
//   3. I1. An output loop is within 4 eps of entering input (G3), a loop that stays out more than
//      c - eps / 16 from all of it, so no two of them meet.
//   4. Nesting. What the arrangement has at its top level (inside the stand-in) is inside I. A far
//      loop keeps its parent where that is an enclosing loop other than I. Otherwise its parent is
//      the innermost output loop that holds it, or where none does, I if the loop was in I (a cut
//      that opens a ring leaves what was in it to the loop round the ring). A copied loop
//      keeps its side (outer or hole); a tree that would change it is refused, as is a result in
//      which the stand-in did not come back as it went in, and the operation is run whole.
//   5. The eps. The stand-in lies inside the box of I, so the arrangement's floor is at most that of
//      the operation. Items 4 and 5 of fastpath.h hold for the loops as they do for subtrees.
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "boolean/fastpath.h"
#include "camclip/region.h"

namespace camclip {
namespace detail {

struct LocalCut {
    bool active = false;                  // false: the subtrees enter whole
    std::vector<std::uint8_t> kind;       // per contour of the subject: LocalKind
    std::int32_t innermost = -1;          // I, or -1
    bool standIn = false;                 // I is an outer loop: frame goes in with the subject
    Path frame;
    int kept = 0;                         // loops of entering subtrees that stay out
};

enum LocalKind : std::uint8_t { LocalEnters, LocalEncloses, LocalFar, LocalOther };   // LocalOther: of a
                                                                                       // bypassed subtree

// Sorts the loops of the subject. Left inactive when little would stay out.
void planLocalCut(const Region& subject, const Region& clip, const std::vector<Subtree>& subtrees,
                  const std::vector<std::uint8_t>& enters, double eps, LocalCut& plan);

// The difference from the arrangement's region, the loops that stayed out, and the bypassed
// subtrees of the subject. False when item 4 refuses it.
bool assembleLocalCut(const Region& arrangement, const Region& subject, const std::vector<Subtree>& copied,
                      const LocalCut& plan, Region& out);

// For the tests only (per thread): false runs every difference without it; the counts are the
// differences made with it and the ones refused by item 4 since the last call of the reset.
struct LocalCutCounts {
    long made = 0, refused = 0;
};
void setLocalCutForTest(bool enabled);
bool localCutEnabled();
LocalCutCounts& localCutCounts();

} // namespace detail
} // namespace camclip
