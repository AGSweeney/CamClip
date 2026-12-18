// G-code Trim: trimming a program to a region. SPDX-License-Identifier: MIT
#pragma once

#include <set>
#include <string>
#include <utility>
#include <vector>

#include "camclip/camclip.h"
#include "gcode.h"

namespace gt {

struct Settings {
    bool   outside = false;        // keep the cuts outside the region (keep-out zone)
    bool   cutZSet = false;        // false: cutting depth is Z < 0
    double cutZ = 0.0;             // true: cutting depth is Z <= cutZ
    double safeZ = 5.0;
    double plungeFeed = 100.0;
    std::set<int> passThrough;     // block indices never clipped (the boundary chain)
    std::string boundaryName;      // for the header
    std::string date;              // for the header, YYYY-MM-DD

    bool atDepth(double z) const { return cutZSet ? z <= cutZ : z < 0.0; }
};

enum class OutKind { Header, Verbatim, Extras, Split, Retract, Rapid, Plunge, FeedRestore, Mode };

struct OutLine {
    std::string text;
    OutKind     kind = OutKind::Verbatim;
    int         srcLine = 0;       // line of the original program it comes from, 0 if none
};

struct TrimWarning {
    int           line = 0;
    std::string   message;
    camclip::Path geom;            // XY geometry to highlight (may be empty)
};

struct Stats {
    int    cutMoves = 0;           // XY feed moves at cutting depth that were clipped
    int    movesKept = 0;          // kept whole
    int    movesRemoved = 0;       // removed whole
    int    movesSplit = 0;
    int    arcsIn = 0;             // cut moves that are arcs (G2/G3)
    int    arcLinesOut = 0;        // G2/G3 lines among the kept cut lines written
    int    lineLinesOut = 0;       // G1 lines among the kept cut lines written
    int    arcsAsLines = 0;        // split arcs written as G1 because rounding would flip them
    double cutLength = 0.0;        // sum of length() of the cut moves
    double keptLength = 0.0;       // sum of s1 - s0 of kept pieces
    double removedLength = 0.0;    // sum of s1 - s0 of removed pieces
    double keptGeomLength = 0.0;   // sum of length() of kept pieces
    double removedGeomLength = 0.0;
    int    retracts = 0;           // retract, rapid, plunge (or rejoin) sequences added
    int    rejoins = 0;            // of which ended by a non-cutting line of the program
    int    rampsWhole = 0;         // ramps/helices that leave the kept side, kept whole
    int    passedThrough = 0;      // moves excluded from clipping (the boundary chain)
    int    plungesRemoved = 0;     // the program's own plunges on the removed side, left out
    int    rapidsAcross = 0;       // outside mode: rapids below safe Z over a keep-out zone
};

struct Preview {
    camclip::Paths originalFeed, originalRapid;
    camclip::Paths keptLines, keptArcs;        // one segment each
    std::vector<std::pair<camclip::Point, camclip::Point>> newRapids;
    std::vector<camclip::Point> retracts, plunges;
};

struct TrimResult {
    std::string error;             // not empty: nothing was trimmed
    std::vector<OutLine> out;
    Stats stats;
    std::vector<TrimWarning> warnings;
    Preview preview;
    std::string text(const std::string& eol) const;
};

TrimResult trimProgram(const Program& prog, const camclip::Region& region, const Settings& s);

// Preview of a program alone (no boundary yet).
Preview previewOf(const Program& prog);

} // namespace gt
