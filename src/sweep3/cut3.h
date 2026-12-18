// CamClip 1.1. SPDX-License-Identifier: MIT
//
// Inside the cutter sweeps (camclip/sweep3.h): the planar centreline of a move and the fault hook
// of the tests (V21, V23).
#pragma once

#include <cstdint>

#include "camclip/sweep3.h"

namespace camclip {
namespace detail3 {

// The planar path in the local (x, y) along which the cutter disc is swept for a supported
// cutting move other than a plunge (docs/geometry3d.md section 2.5): a line's projected ends; an
// arc without whole turns as n = ceil(|theta| / (pi / 2)) arcs (n <= 4) through pointAt(j / n),
// each of bulge tan(theta / (4 n)), or the chord when two of those points coincide; an arc with
// whole turns as the full circle through pointAt(0) about the centre (two half arcs). A path of
// one vertex (the points coincide) stands for a stationary cutter there. False when a point
// cannot be evaluated.
bool centreline(const Segment3& move, Path& out);

// For the tests only (per thread): while move >= 0, the footprint of the cutting move with that
// index (the planar sweep, or the disc of a plunge) is treated as if its planar operation had
// reported status, or std::bad_alloc is thrown there when badAlloc is set.
struct SweepFaultForTest {
    std::int64_t move = -1;
    Status       status = Status::Ok;
    bool         badAlloc = false;
};
void setSweepFaultForTest(const SweepFaultForTest& fault);
SweepFaultForTest sweepFaultForTest();   // the calling thread's

} // namespace detail3
} // namespace camclip
