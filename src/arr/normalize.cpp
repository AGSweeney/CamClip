// CamClip v1. SPDX-License-Identifier: MIT
//
// Step 1 of noding: the frame of one operation. Every path is checked, the joint bounding box
// of all of them (arc extremes included) gives M and eps, every path is normalised at
// that eps, and the origin is the centre of the box. The points of the normalised
// paths are the original points of the operation: they are kept as given, and a vertex whose
// representative is one of them remembers its row (the output copies it back bit for bit).

#include <algorithm>
#include <cmath>
#include <utility>

#include "arr/noding.h"
#include "core/pathops.h"
#include "geom/arcmath.h"

namespace camclip {
namespace detail {

namespace {

bool finitePath(const Path& path)
{
    const std::size_t n = path.v.size();
    const std::size_t count = segCount(path);
    for (std::size_t i = 0; i < n; ++i) {
        if (!finite(path.v[i].p))
            return false;
        if (i < count && !std::isfinite(path.v[i].bulge))
            return false;
    }
    return true;
}

} // namespace

Status prepareInput(const NodingPath* paths, std::size_t count, const NodingOptions& options,
                    Workspace& ws)
{
    // The options: a caller's eps that is not finite or is negative (0 is the automatic eps),
    // and a scale that is not a finite positive power of two, are refused.
    if (!std::isfinite(options.eps) || options.eps < 0.0 || !std::isfinite(options.epsScale) ||
        !(options.epsScale > 0.0))
        return Status::InvalidInput;
    // The scale must be a power of two: eps times the scale then scales with the input
    // exactly (G14).
    {
        int e2 = 0;
        if (std::frexp(options.epsScale, &e2) != 0.5)
            return Status::InvalidInput;
    }
    for (std::size_t i = 0; i < count; ++i) {
        if (paths[i].path && !finitePath(*paths[i].path))
            return Status::InvalidInput;
        // A loop of a region was checked with its region.
        if (paths[i].path && !paths[i].loopOfRegion && !inDomain(*paths[i].path)) return Status::InvalidInput;
    }

    Box box;
    for (std::size_t i = 0; i < count; ++i) {
        if (paths[i].path && !paths[i].path->v.empty())
            extendBox(box, pathBounds(*paths[i].path));
    }
    // Input whose points are all one point has no extent; its eps is that of the box about
    // the point with the smallest extent of the domain, half diagonal 2^-250 (options.h):
    // never 0, so that every path collapses under a positive eps
    // and every measure in eps is defined.
    // (The box about the point is formed at the origin, where its extent is exact, and the
    // term of the coordinates, 32 ulp(X), is added as tolerance() would.)
    const bool point = !box.empty() && box.xmin == box.xmax && box.ymin == box.ymax;
    double autoEps = 0.0, floorEps = 0.0;
    if (point) {
        const double h = std::ldexp(1.0, -kDomainExponent - 1);
        Box b0;
        b0.xmin = b0.ymin = -h;
        b0.xmax = b0.ymax = h;
        const double X = std::max(std::fabs(box.xmin), std::fabs(box.ymin));
        const double ulp32 = X > 0.0 ? 32.0 * (std::nextafter(X, HUGE_VAL) - X) : 0.0;
        autoEps = std::max(tolerance(b0), ulp32);
        floorEps = std::max(minTolerance(b0), ulp32);
    } else if (!box.empty()) {
        autoEps = tolerance(box);
        floorEps = minTolerance(box);
    }
    // The eps of the call (the caller's, or the automatic one of the joint box) times the scale
    // of the attempt (4.6), then raised to the floor of the box (4.1): the floor is the
    // smallest eps at which rounding stays small against eps, whatever produced the value.
    double eps = options.eps != 0.0 ? options.eps : autoEps;
    eps *= options.epsScale;
    if (!box.empty() && !(eps >= floorEps))
        eps = floorEps;
    if (!std::isfinite(eps))
        return Status::InvalidInput;         // a finite eps times a finite scale beyond DBL_MAX
    ws.stats.eps = eps;
    ws.arr.eps = eps;
    ws.arr.origin = box.empty() ? Point()
                                : pt(0.5 * box.xmin + 0.5 * box.xmax, 0.5 * box.ymin + 0.5 * box.ymax);

    // Paths from the pool keep the capacity of earlier calls.
    while (ws.normalized.size() < count) {
        if (ws.pathPool.empty()) {
            ws.normalized.emplace_back();
        } else {
            ws.normalized.push_back(std::move(ws.pathPool.back()));
            ws.pathPool.pop_back();
        }
    }
    while (ws.normalized.size() > count) {
        ws.normalized.back().v.clear();
        ws.pathPool.push_back(std::move(ws.normalized.back()));
        ws.normalized.pop_back();
    }
    ws.inputChannel.resize(count);
    ws.inputRole.resize(count);
    ws.firstPathVertex.resize(count + 1);
    std::int32_t rows = 0;
    for (std::size_t i = 0; i < count; ++i) {
        ws.inputChannel[i] = paths[i].channel;
        ws.inputRole[i] = paths[i].role;
        Path& out = ws.normalized[i];
        out.v.clear();
        out.closed = paths[i].path ? paths[i].path->closed : false;
        ws.firstPathVertex[i] = rows;
        if (!paths[i].path || paths[i].path->v.empty() || !(eps > 0.0))
            continue;
        int chorded = 0;
        if (normalizePath(*paths[i].path, eps, out, &chorded, nullptr, ws.normSplit, ws.normKept) != Status::Ok) {
            out.v.clear();
            return Status::InvalidInput;
        }
        ws.stats.chordedArcs += chorded;
        // A path with segments that normalisation leaves without one vanished under eps: counted
        // (to Report::droppedSlivers), as merge.cpp counts a path whose segments keep
        // no sub-edge.
        if (segCount(*paths[i].path) > 0 && segCount(out) == 0)
            ++ws.stats.collapsedPaths;
        for (const camclip::Vertex& v : out.v)
            ws.arr.original.push_back(v.p);
        rows += static_cast<std::int32_t>(out.v.size());
    }
    ws.firstPathVertex[count] = rows;
    return Status::Ok;
}

} // namespace detail
} // namespace camclip
