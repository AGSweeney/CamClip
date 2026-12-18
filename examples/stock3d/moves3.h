// CamClip 1.1. SPDX-License-Identifier: MIT
//
// Plain numeric moves replayed into a Path3 and its cutting flags (docs/geometry3d.md section
// 5.5, V25). This is the mapping a CAM program owns: the library never reads a program, never
// classifies a move from its geometry and never chooses a tool. Header only; it uses the
// public headers alone.
//
// The rules:
//
//   - The start position is explicit. A replay without one is refused (NoStart): the position
//     before the first move is never assumed.
//   - A feed move is a line from the position before it to its end point.
//   - An arc is rebuilt from the position before it, its end point and its absolute XY centre
//     (centre form, as G2 and G3 with absolute I and J), clockwise or counter-clockwise as
//     given, about the local z axis. A change of Z along it is kept: the segment is a helix,
//     never flattened. The radius mismatch | |end - centre| - |start - centre| | is measured by
//     arc3; above the caller's limit the move is refused (Mismatch).
//   - Turns are explicit when they are ambiguous. The turn word P counts turns (P absent: 0
//     here). The planar ends of an arc are near when their distance in the plane is at most
//     the caller's mismatch limit: within the resolution the caller states, the end may be the
//     start, and the arc may be no turn or a whole one (controllers differ here: some cut a
//     full circle, some almost nothing, and an end one unit in the last place to either side
//     flips the answer). For near ends P must be given (MissingTurns), whether or not the ends
//     are equal bit for bit. P > 0 then means P turns: the sweep is the one nearest P whole
//     turns (P extra turns when the arc without extra turns sweeps at most a half turn,
//     P - 1 otherwise; equal ends: P). For ends that are not near, whole extra turns are P - 1
//     (P absent or 1: none).
//   - Rapid motion is kept apart: a rapid is a segment of the path (so the path stays
//     continuous) that never cuts. A rapid that says it cuts is refused (RapidCut).
//   - Cutting intent comes from the caller's flag alone. A feed move not flagged as cutting
//     removes nothing, wherever it goes; a flagged move above the stock removes nothing either,
//     because nothing is there.
//   - A move whose end equals the position before it, bit for bit, with no turns, has no
//     length: it is skipped and listed.
#pragma once

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "camclip/camclip3d.h"

namespace stock3d {

enum class MoveKind { Rapid, Feed, ArcCW, ArcCCW };

struct Move {
    MoveKind kind = MoveKind::Rapid;
    double x = 0.0, y = 0.0, z = 0.0;   // the end point, absolute, in the stock's frame
    double i = 0.0, j = 0.0;            // an arc's centre, absolute XY
    int    turns = 0;                   // an arc's turn word P; 0: absent
    bool   cut = false;                 // the caller's statement that the move removes material
};

enum class ReplayError { None, NoStart, RapidCut, MissingTurns, BadTurns, Mismatch, Refused };

inline const char* errorText(ReplayError e) noexcept
{
    switch (e) {
    case ReplayError::None: return "none";
    case ReplayError::NoStart: return "no start position";
    case ReplayError::RapidCut: return "a rapid flagged as cutting";
    case ReplayError::MissingTurns: return "an arc with near planar ends and no turn word";
    case ReplayError::BadTurns: return "a negative turn word";
    case ReplayError::Mismatch: return "an arc whose radius mismatch exceeds the limit";
    case ReplayError::Refused: return "refused by the library";
    }
    return "?";
}

struct Replay {
    ReplayError error = ReplayError::None;
    std::size_t move = 0;                            // the move the error concerns
    camclip::Status3 status = camclip::Status3::Ok;   // the library's answer (Refused)
    camclip::Reason3 reason = camclip::Reason3::None;
    camclip::Path3 path;                             // in the caller's frame
    std::vector<bool> cutting;                       // one flag per segment of path
    std::vector<std::size_t> source;                 // the move of each segment
    std::vector<std::size_t> rapids;                 // the rapid moves
    std::vector<std::size_t> skipped;                // moves without length
    double worstMismatch = 0.0;                      // the largest radius mismatch of an arc

    bool ok() const noexcept { return error == ReplayError::None; }
};

// The moves from start (when hasStart) in frame. maxMismatch: the largest radius mismatch
// accepted (a length; the caller's choice, as for the planar Path::arcTo).
inline Replay replay(const camclip::Frame3& frame, bool hasStart, camclip::Point3 start,
                     const std::vector<Move>& moves, double maxMismatch)
{
    using namespace camclip;
    Replay out;
    // A refusal carries the error alone: no path, flags or lists of the moves before it.
    auto fail = [](ReplayError e, std::size_t m, Status3 s = Status3::Ok, Reason3 r = Reason3::None) {
        Replay refused;
        refused.error = e;
        refused.move = m;
        refused.status = s;
        refused.reason = r;
        return refused;
    };
    if (!hasStart)
        return fail(ReplayError::NoStart, 0);
    std::vector<Segment3> segments;
    Point3 at = start;
    for (std::size_t m = 0; m < moves.size(); ++m) {
        const Move& mv = moves[m];
        const Point3 end{mv.x, mv.y, mv.z};
        const bool arc = mv.kind == MoveKind::ArcCW || mv.kind == MoveKind::ArcCCW;
        if (mv.kind == MoveKind::Rapid && mv.cut)
            return fail(ReplayError::RapidCut, m);
        if (mv.turns < 0)
            return fail(ReplayError::BadTurns, m);
        Result3<Segment3> seg;
        if (!arc) {
            if (end.x == at.x && end.y == at.y && end.z == at.z) {
                out.skipped.push_back(m);
                continue;
            }
            seg = line3(at, end);
        } else {
            const bool clockwise = mv.kind == MoveKind::ArcCW;
            const Point3 centre{mv.i, mv.j, at.z};
            const bool samePlanar = end.x == at.x && end.y == at.y;
            const bool nearEnds = samePlanar || std::hypot(end.x - at.x, end.y - at.y) <= maxMismatch;
            if (nearEnds && mv.turns == 0)
                return fail(ReplayError::MissingTurns, m);
            std::int32_t extra = mv.turns == 0 ? 0 : mv.turns - 1;
            if (samePlanar) {
                extra = mv.turns;
            } else if (nearEnds) {
                // The arc without extra turns decides, exactly, on which side of the start the
                // end lies: a sweep of at most a half turn (or none: the end on the start's ray)
                // takes P extra turns, a longer one P - 1.
                const Result3<Segment3> base = arc3(at, end, centre, clockwise, 0);
                if (!base.hasValue())
                    return fail(ReplayError::Refused, m, base.status, base.reason);
                bool shortBase = base.value->kind() == SegmentKind3::Line;
                if (!shortBase) {
                    const Result3<HelixForm3> f = helixForm(*base.value);
                    if (!f.hasValue())
                        return fail(ReplayError::Refused, m, f.status, f.reason);
                    shortBase = std::fabs(f.value->sweep) <= 3.14159265358979323846;
                }
                extra = shortBase ? mv.turns : mv.turns - 1;
            }
            double mismatch = 0.0;
            seg = arc3(at, end, centre, clockwise, extra, Axis3::Z, Tag(), &mismatch);
            if (seg.hasValue()) {
                if (!(mismatch <= maxMismatch))
                    return fail(ReplayError::Mismatch, m);
                if (mismatch > out.worstMismatch)
                    out.worstMismatch = mismatch;
            }
        }
        if (!seg.hasValue())
            return fail(ReplayError::Refused, m, seg.status, seg.reason);
        segments.push_back(*seg.value);
        out.cutting.push_back(mv.kind != MoveKind::Rapid && mv.cut);
        out.source.push_back(m);
        if (mv.kind == MoveKind::Rapid)
            out.rapids.push_back(m);
        at = end;
    }
    Result3<Path3> path = makePath3(frame, segments);
    if (!path.hasValue())
        return fail(ReplayError::Refused, path.segment >= 0 ? out.source[static_cast<std::size_t>(path.segment)] : 0,
                    path.status, path.reason);
    out.path = std::move(*path.value);
    return out;
}

} // namespace stock3d
