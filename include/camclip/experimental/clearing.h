// CamClip v1. SPDX-License-Identifier: MIT
//
// EXPERIMENTAL: paths that clear a pocket with a limited load on a round tool. Not part of the supported API:
// camclip/camclip.h does not include this header, and its names and results may change.
//
// The engagement is the angle of the tool's rim that cuts. A straight side cut of depth e with a tool of radius r engages
// acos(1 - e / r): sideCutEngagement. Paths of constant step-over engage more wherever they turn into the stock; these
// limit the engagement itself.
//
// The tool starts in the widest place of the pocket, on a circle of radius r / 2 (Entry: the caller brings the tool
// to depth there), grows it by a spiral, and then follows the medial axis by arcs of the largest disks. Each step along the
// axis is the longest found for which the engagement stays within the limit, against all that is cleared before.
#pragma once

#include <vector>

#include "camclip/region.h"

namespace camclip {
namespace experimental {

enum class ClearingReason {
    None,
    Upstream,         // the pocket came with Repaired, Fallback or InvalidInput, or its offset has a Fallback
    OutsideDomain,    // a coordinate or the size of the pocket (options.h)
    BadOption,        // a radius or an engagement outside its range, a negative or not finite number
    NoAxis,           // the part has no medial axis (medial.h)
    WorkLimit         // ClearingOptions::maxCuts reached
};
const char* reasonText(ClearingReason reason);

struct ClearingOptions {
    double toolRadius = 0.0;        // > 0
    double engagement = 0.0;        // the limit in radians: over 0, at most 2 pi / 3
    bool   bothDirections = false;  // false: every cut counter-clockwise about what is cleared, a climb cut with a
                                    // clockwise spindle. true: each cut from its nearer end, so about half are
                                    // conventional, with much shorter links
    double wallCusp = 0.0;          // the largest height left on the walls between two cuts. 0: 0.01 toolRadius
    bool   proveEngagement = false; // false: the engagement of each step is checked at samples of its circle, which can miss
                                    // a peak by a few hundredths of a degree. true: each step is also proved within the
                                    // limit by bounds over the whole circle, and shortened where it is not; a cut whose step
                                    // cannot be shortened further and is not proved within 1.02 times the limit is counted
                                    // in `over`. About 1.5 to 3.5 times the time
    int    maxCuts = 100000;        // for each part
    double linkRadius = -1.0;       // the largest radius of the arcs of a link. Below 0: toolRadius / 2. 0: a link is a
                                    // straight line where that is free, else straight lines between the cleared disks
    bool   leads = false;           // true: the head and the tail of each cut where the tool reaches at most half of
                                    // wallCusp into material not cut yet (against all that is cut so far, together) are
                                    // moves of their own, of kind Lead: the same path, to be fed like links
};

// The engagement of a straight side cut: acos(1 - stepOver / toolRadius), stepOver in 0 .. 2 toolRadius.
double sideCutEngagement(double toolRadius, double stepOver);

enum class ClearMoveKind {
    Entry,            // the full circle at the start (one point in a pocket no wider than the tool, or on cleared ground):
                      // the whole rim cuts
    Cut,
    Link,             // inside what is cleared: cuts nothing
    Lead              // with ClearingOptions::leads: the head or tail of a cut, on the same circle and joined to it without
                      // a corner, where the tool reaches at most half of wallCusp into material. At depth; its length counts
                      // in cutLength
};

struct ClearMove {
    ClearMoveKind kind = ClearMoveKind::Cut;
    Path          path;             // of the tool centre; open, lines and true arcs. Starts where the move before ends
    double        engagement = 0.0; // Cut: the largest found on it, at the sampled places, or with proveEngagement a bound
                                    // over the limit where it was not proved
    bool          smooth = true;    // Link: leaves, runs and arrives without a corner
};

// One connected part of where the tool centre can be.
struct ClearingPart {
    Status         status = Status::Ok;             // Fallback: no moves, and the other parts are not affected
    ClearingReason reason = ClearingReason::None;
    int            outer = -1;                      // contour of ClearingResult::centres
    std::vector<ClearMove> moves;
    double         engagement = 0.0;                // the largest of the cuts
    int            over = 0;                        // cuts over the limit by more than 2 %: at sharp corners and in places
                                                    // hardly wider than the tool, where no step is short enough
    double         cutLength = 0.0, linkLength = 0.0;
};

struct ClearingResult {
    Status         status = Status::Ok;             // the worst of the parts
    ClearingReason reason = ClearingReason::None;
    Region         centres;                         // the pocket shrunk by the tool radius: no move leaves it
    Region         material;                        // with `cleared`: the material to cut (below); else empty
    std::vector<ClearingPart> parts;                // empty where the tool does not fit
};

// The walls are left with cusps of at most wallCusp; a pass along the boundary of `centres` takes them. Corners of the
// pocket sharper than the tool stay uncut.
ClearingResult clearingPaths(const Region& pocket, const ClearingOptions& opt);

// The same, where `cleared` holds no material at this depth: what an earlier tool cleared, or where the stock does not
// reach (open sides, the stock left by an earlier setup). Only its part within the pocket counts. The material to cut,
// ClearingResult::material, is the pocket less `cleared`, less what lies within wallCusp of the pocket's boundary (that is
// left to the pass along the walls, like the cusps).
//  - The engagement counts the rim inside `cleared` as cut (by disks inside it: it can read high, never low).
//  - Wherever the tool would touch no material, it does not go: those stretches are passed over, and links may cross
//    them. A part with no material to cut has no moves.
//  - Where some of a part is cleared, the tool starts there: the Entry is one point, in the widest cleared place, and
//    the caller brings the tool to depth there without cutting.
// cleared may be empty; with a Fallback or InvalidInput status: Upstream.
ClearingResult clearingPaths(const Region& pocket, const ClearingOptions& opt, const Region& cleared);

} // namespace experimental
} // namespace camclip
