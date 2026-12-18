// CamClip v1. SPDX-License-Identifier: MIT
#pragma once
#include "offset.h"

namespace camclip {

// The region within halfWidth of the paths. The ends of open paths are always round (caps);
// the corners at interior vertices follow opt.join: round, or the miter (within
// opt.miterLimit) and square corners of offset(). A closed path gives a band on both sides of
// it, a one-point path a disc. Paths may cross themselves and each other. Same distance
// guarantee as offset(). halfWidth >= 0; a negative one is InvalidInput.
Region offsetOpen(const Paths& paths, double halfWidth,
                  const OffsetOptions& opt = OffsetOptions(), Report* report = nullptr);
Region offsetOpen(const Path& path, double halfWidth,
                  const OffsetOptions& opt = OffsetOptions(), Report* report = nullptr);

// One side of an open path: delta > 0 left of its direction, delta < 0 right. Pieces are open
// paths in the order and direction of the source, never closer to it than |delta|; each piece is
// a maximal run of the valid offset. The joins are always round (opt.join is not used). Status:
// InvalidInput for a closed path or input outside the domain; Repaired when a stretch failed the
// exact distance measure and was left out (Report::rejectedEdges counts the parts); Ok otherwise.
struct SideOffset {
    Paths            pieces;
    std::vector<Tag> dropped;      // source segments with no surviving offset
    Status           status = Status::Ok;
};
SideOffset offsetSide(const Path& openPath, double delta,
                      const OffsetOptions& opt = OffsetOptions(), Report* report = nullptr);

} // namespace camclip
