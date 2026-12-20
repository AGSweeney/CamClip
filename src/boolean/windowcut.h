// CamClip v1. SPDX-License-Identifier: MIT
//
// The difference in a window: the segments of the subject that the clip does not come near stay
// out of the arrangement, also where they belong to a loop that the clip cuts, so that a cut in a
// long outline costs the stretch beside the cut and not the whole outline.
//
// Let B be the part of the clip that enters (fastpath.h), K its box, m = 32 eps, and R a rectangle
// that holds K grown by m, chosen so that every segment of the subject is of one of three kinds:
//
//   inside    it lies in R shrunk by m;
//   outside   no point of it is in R grown by m;
//   crossing  each of its ends is inside or outside in that sense, not both inside, and it crosses
//             the sides of R once for each end outside, more than m from the corners. The crossings
//             are the ports; two ports are more than m apart. One that comes within m of K is a
//             line along an axis, which a trim leaves on itself exactly.
//
// The subject in the window, A', is the subject's part in R: the loops that lie inside, and the
// stretches of the others between two ports, each joined to the next by the sides of R (with the
// material on the left a stretch ends at a port and the next along R counter-clockwise begins one).
// Where there is no port and R lies in the material, the loop of R itself is added. The crossing
// segments go in trimmed at their ports. The arrangement gives A' - B. From it the result is read:
// the sides of R are taken out, and each stretch that ends at a port goes on with the subject's own
// segments outside R, bit for bit, up to the port where the subject comes back. What makes that the
// difference is checked on the result, not assumed of the subject:
//
//   1. The sides of R come back as they went in, bit for bit, between the same ports, and every port
//      once. So in R the boundary of A' - B without the sides of R is that of A - B (B is inside R,
//      more than m from its sides), and outside R the boundary of A - B is that of A.
//   2. A crossing segment whose part in R came back with its own end is the subject's, bit for bit.
//      One that was cut, a line, becomes the part of it from the cut to its end outside. The kernel
//      shows that it lies within 3/2 eps of the segment (xInside).
//   3. I1. Everything else in the result inside R is within 4 eps of A' and B (G3), so inside R
//      grown by 8 eps (checked), and everything outside R is farther than m: they do not meet. The
//      crossing segments are few. Each is tested against every segment of the result inside R, and
//      each that was cut also against every segment outside and the other crossing ones, by the
//      exact test of the output (no common point but a shared end).
//   4. Nesting. The loops do not meet, so the innermost loop that holds a point of a loop is its
//      parent; only a loop that the cut changed can have become or stopped being one. Where
//      one loop of the subject crosses R and one loop comes of it, the two differ by a cycle in R,
//      so that they hold the same loops outside it and lie in the same ones. Every loop
//      must end on its own side (outer or hole), by the sign of its area. Stretches that touch at a
//      vertex can join into a walk that passes it twice; it is cut there into loops that do not.
//      A piece that hangs on the rest by points alone is a loop of its own in a result. Seen from
//      the window it can be joined to the rest, where the loops touch outside R. It is there exactly
//      if an outer loop and holes of it touch in a ring (checked).
//   5. G12: a loop put together from stretches is not a sliver (checked).
//   6. The eps. The loops that stay out must hold the rules at the eps of the operation (fastpath.h
//      item 4), and the arrangement must be of attempt 0 or 1 at that eps (item 5).
//
// Where no R is found, where little would stay out, where a check fails, or where the arrangement's
// output had to be repaired beside a tangency (the form of the result, one loop or two that touch,
// can then depend on what the stretches are joined to), the difference is made without the window.
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "camclip/region.h"

namespace camclip {
namespace detail {

struct WindowPort {
    Point        p;                   // on the side of R, rounded
    double       at = 0.0;            // its place round R, from the lower left corner: side + fraction
    std::int32_t loop = 0, seg = 0;   // the crossing segment of the subject
    bool         out = false;         // the subject leaves R here
    std::int32_t nextInLoop = -1;     // the next port along the subject's loop
    std::int32_t nextOnR = -1;        // the next port round R, counter-clockwise
    std::int32_t corners = 0;         // of R between this port and that one
};

struct WindowCut {
    enum Kind : std::uint8_t { Outside, Inside, Crossing };
    Box R;
    std::vector<std::uint8_t> kind;   // per contour of the subject
    std::vector<WindowPort> ports;    // by loop, then along it
    Paths paths;                      // of A', besides the loops that lie inside
    bool whole = false;               // no port, and R lies in the material: paths is R itself
    std::size_t kept = 0;             // segments that stay out
    int keptLoops = 0;
};

// Chooses R for a clip whose entering part has the box K. False when the difference is to be made
// without the window.
bool planWindowCut(const Region& subject, const Box& K, double eps, WindowCut& plan);

// The difference from the region of the arrangement of A' and B. False when a check fails.
bool assembleWindowCut(const Region& arrangement, const Region& subject, const WindowCut& plan, double eps,
                       Region& out);

// For the tests only (per thread): false runs every difference without the window; the counts are
// the differences made in a window and the ones that a check refused.
struct WindowCutCounts {
    long made = 0, refused = 0;
    int  reason = 0;                  // the check that refused last
};
void setWindowCutForTest(bool enabled);
bool windowCutEnabled();
WindowCutCounts& windowCutCounts();

} // namespace detail
} // namespace camclip
