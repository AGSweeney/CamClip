// CamClip 1.1. SPDX-License-Identifier: MIT
//
// The 3D result: texts and nested reports (camclip/geometry3.h, geometry3/nested3.h).

#include <cmath>

#include "camclip/geometry3.h"
#include "geometry3/nested3.h"

namespace camclip {

const char* statusText(Status3 s) noexcept
{
    switch (s) {
    case Status3::Ok: return "Ok";
    case Status3::Repaired: return "Repaired";
    case Status3::Unsupported: return "Unsupported";
    case Status3::InvalidInput: return "InvalidInput";
    case Status3::NumericFailure: return "NumericFailure";
    case Status3::ResourceLimit: return "ResourceLimit";
    }
    return "?";
}

const char* reasonText(Reason3 r) noexcept
{
    switch (r) {
    case Reason3::None: return "none";
    case Reason3::NonFinite: return "a coordinate or number is not finite";
    case Reason3::OutsideDomain: return "outside the 3D domain";
    case Reason3::ZeroVector: return "a direction is the zero vector";
    case Reason3::CollinearAxes: return "collinear axes";
    case Reason3::LeftHanded: return "left-handed axes";
    case Reason3::NotOrthonormal: return "axes not orthonormal within the angular tolerance";
    case Reason3::PlanarDomain: return "a planar input is outside the planar domain";
    case Reason3::NestedFallback: return "a nested planar operation fell back";
    case Reason3::NestedInvalidInput: return "a nested planar operation refused its input";
    case Reason3::ZeroLength: return "a segment of zero length";
    case Reason3::ZeroRadius: return "an arc or helix of zero radius";
    case Reason3::TooManyTurns: return "a turn count outside [0, 2^14)";
    case Reason3::Discontinuous: return "a segment does not start where the one before it ends";
    case Reason3::BadParameter: return "a parameter, length or level outside its range";
    case Reason3::NotCoplanar: return "not in the plane of the planar path";
    case Reason3::NotRepresentable: return "the target form cannot hold the curve";
    case Reason3::NotJoinable: return "the segments are not pieces of one segment";
    case Reason3::UnresolvedContact: return "a contact the error bound cannot decide";
    case Reason3::FrameMismatch: return "operands in different frames";
    case Reason3::NotSorted: return "slabs not sorted by level, or overlapping";
    case Reason3::UnusableRegion: return "a region whose status is Fallback or InvalidInput";
    case Reason3::NotConstantLevel: return "a cutting move whose tip level changes along it";
    case Reason3::UnsupportedProfile: return "a cutter profile other than a flat end";
    case Reason3::TiltedAxis: return "a cutter axis other than the +z axis of the frame";
    case Reason3::CutterBelowTolerance: return "a cutter radius at most twice the length tolerance";
    }
    return "?";
}

namespace detail3 {

namespace {

int rank(Status s)
{
    switch (s) {
    case Status::Ok: return 0;
    case Status::Repaired: return 1;
    case Status::Fallback: return 2;
    case Status::InvalidInput: return 3;
    }
    return 3;
}

void fail(Result3Info& res, Status3 status, Reason3 reason, std::int64_t slab, std::int64_t operation)
{
    if (res.status == Status3::Ok || res.status == Status3::Repaired) {
        res.status = status;
        res.reason = reason;
        res.slab = slab;
        res.operation = operation;
    }
}

} // namespace

void addToTotals(Report& t, const Report& r)
{
    if (rank(r.status) > rank(t.status))
        t.status = r.status;
    t.eps = std::fmax(t.eps, r.eps);
    t.bias = std::fmax(t.bias, r.bias);
    t.attempt = t.attempt > r.attempt ? t.attempt : r.attempt;
    t.maxWeld = std::fmax(t.maxWeld, r.maxWeld);
    t.chordedArcs += r.chordedArcs;
    t.chordEdges += r.chordEdges;
    t.fanTies += r.fanTies;
    t.kernelResiduals += r.kernelResiduals;
    t.droppedSlivers += r.droppedSlivers;
    t.bypassedContours += r.bypassedContours;
    t.doubtfulFaces += r.doubtfulFaces;
    t.rejectedEdges += r.rejectedEdges;
}

bool absorbReport(Result3Info& res, const Report& r, std::int64_t slab, std::int64_t operation)
{
    NestedReport n;
    n.report = r;
    n.slab = slab;
    n.operation = operation;
    res.nested.push_back(n);
    addToTotals(res.totals, r);
    switch (r.status) {
    case Status::Ok:
        return true;
    case Status::Repaired:
        if (res.status == Status3::Ok)
            res.status = Status3::Repaired;
        return res.status == Status3::Ok || res.status == Status3::Repaired;
    case Status::Fallback:
        fail(res, Status3::NumericFailure, Reason3::NestedFallback, slab, operation);
        return false;
    case Status::InvalidInput:
        fail(res, Status3::NumericFailure, Reason3::NestedInvalidInput, slab, operation);
        return false;
    }
    return false;
}

void refusePlanarInput(Result3Info& res, std::int64_t slab, std::int64_t operation)
{
    fail(res, Status3::InvalidInput, Reason3::PlanarDomain, slab, operation);
}

} // namespace detail3
} // namespace camclip
