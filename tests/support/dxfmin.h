// CamClip v1. SPDX-License-Identifier: MIT
//
// A minimal ASCII DXF reader for the replay tests. It reads LINE, ARC,
// CIRCLE, LWPOLYLINE and POLYLINE from the ENTITIES section, keeps true arcs as bulges, and
// chains open pieces of one layer whose end points match. It is test input, not a product:
// blocks, splines, ellipses and everything else are counted and skipped. A 3D POLYLINE is
// read when all its vertices have one z, and skipped otherwise.
#pragma once

#include <map>
#include <string>
#include <vector>

#include "camclip/types.h"

namespace camclip {
namespace test {

struct DxfContour {
    Path        path;                // closed loop or open chain; Tag::user = entity number
    std::string layer;
    // A whole circle from one entity, as two half arcs, counter-clockwise, starting leftmost:
    // a CIRCLE, or an ARC of a full turn (equal start and end angle), which is read as the
    // circle it draws and counted under DxfCounts::arc.
    bool        fromCircle = false;
    int         firstEntity = 0;     // number of its first entity in the ENTITIES section
    int         pieces = 1;          // entities chained into it
};

struct DxfCounts {                   // model-space entities that were read
    int line = 0, arc = 0, circle = 0, lwpolyline = 0, polyline = 0, vertex = 0, point = 0;
};

struct DxfDrawing {
    std::vector<DxfContour>    contours;     // ordered by firstEntity
    DxfCounts                  counts;
    std::map<std::string, int> skipped;      // entity type -> count (unsupported or tilted)
    int                        paperSpace = 0;   // entities left out because of group 67
    int                        insunits = 0;     // raw $INSUNITS
    bool                       unitsStated = false;
    double                     toMm = 25.4;      // drawing unit in mm; 25.4 when not stated
    std::vector<std::string>   warnings;

    std::size_t closedCount() const;
    std::size_t openCount() const;
};

// Piece ends closer than this are one point (the join tolerance of the reader): no two open
// chains of one layer are left with free ends that close. Where more than two ends are that
// close, a path passes the point once: two of them are joined, and a third stays a free end
// next to the joint (a T of three pieces is not a loop). A chain whose
// two ends are that close is closed into a loop if it has three segments, or two with an arc,
// or is one arc, and if it leaves its start by more than the tolerance (or its ends are
// exactly one point): one short arc, or a few short pieces that never leave the tolerance,
// stay an open chain.
constexpr double dxfJoinTolMm = 0.06;

// False with a message in *error for a binary DXF, text that is not a DXF, an empty file, a
// file without an ENTITIES section or a file that cannot be opened. joinTol is in drawing
// units; < 0 means dxfJoinTolMm converted with the units of the file.
bool readDxfText(const std::string& data, DxfDrawing& out, std::string* error,
                 double joinTol = -1.0);
bool readDxf(const std::string& fileName, DxfDrawing& out, std::string* error,
             double joinTol = -1.0);

} // namespace test
} // namespace camclip
