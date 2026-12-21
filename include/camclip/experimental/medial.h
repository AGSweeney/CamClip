// CamClip v1. SPDX-License-Identifier: MIT
//
// EXPERIMENTAL: clearance queries of a planar region. Not part of the supported API:
// camclip/camclip.h does not include this header, and its names and results may change.
// docs/medial-axis.md states the contract, the error bounds and what is not supported.
//
// The clearance d(p) of a point p inside a region is its distance to the whole boundary, holes
// included. largestInscribedCircle bounds the largest clearance from both sides and gives a
// centre that reaches the lower bound.
#pragma once

#include <vector>

#include "camclip/region.h"

namespace camclip {
namespace experimental {

enum class MedialReason {
    None,
    Upstream,         // the region came with Repaired, Fallback or InvalidInput
    OutsideDomain,    // a coordinate or the size of the region (options.h)
    BadOption,        // not finite, negative, or a work limit under 1
    ToleranceFloor,   // a valid request finer than the arithmetic can decide here
    WorkLimit,        // MedialOptions::maxCells reached
    Unsupported,      // medialAxis: loops that touch, or an arc of a radius over 2^10 times the region
    Unresolved,       // medialAxis: an edge without its counterpart on the other side
    CheckFailed       // medialAxis: the finished graph failed a check
};
const char* reasonText(MedialReason reason);

struct MedialOptions {
    double radiusTol = 0.0;   // the largest upper - lower radius, in user units. 0: 0.5 % of the
                              // upper radius
    int    maxCells = 200000; // the cells a search may look at
};

enum class ContactKind {
    Interior,         // a point inside the segment
    Start, End,       // an end of the segment
    WholeArc          // every point of the arc, to the precision of the radius: point is one of them
};

// A point of the boundary at the clearance of a centre. contour and seg are indices into the region
// that was given; the tag is a copy of the caller's and need not be unique.
struct Contact {
    int         contour = -1;
    int         seg = -1;
    Tag         tag;
    double      t = 0.0;      // 0..1 along the segment, by arc length
    ContactKind kind = ContactKind::Interior;
    Point       point;
    double      distance = 0.0;   // from the centre, rounded
};

struct DiskResult {
    Status       status = Status::Ok;          // Fallback and InvalidInput: there is no disk
    MedialReason reason = MedialReason::None;
    bool         found = false;                // false also for an empty region, with status Ok
    int          component = -1;               // index of the outer contour that holds the disk
    Point        centre;
    double       radius = 0.0;       // the disk of this radius about centre lies in the region
    double       radiusUpper = 0.0;  // no disk in the region is larger
    std::vector<Contact> contacts;   // every segment within radiusUpper of the centre, one entry
                                     // for each distinct point, by contour and segment
    int          cells = 0;          // the work done
    int          queries = 0;
};

// The largest circle inside the region, over all its components. The same input gives the same
// result on one build. Where many centres reach the radius (a slot) it gives one of them, and a small
// gap between the two radii does not bound the distance of the centre from another best centre.
DiskResult largestInscribedCircle(const Region& region, const MedialOptions& opt = MedialOptions());

// ---- The medial axis.

// What an edge keeps its distance from: a segment of the region, or the vertex at its start where the
// boundary turns into the region.
struct MedialSite {
    int  contour = -1;
    int  seg = -1;
    bool vertex = false;
};

enum class MedialNodeKind {
    Corner,        // a convex corner: clearance 0, one edge
    ArcCentre,     // the centre of curvature of an arc that touches the disk along its length, one edge
    SiteChange,    // two edges: the axis goes on with another site
    Junction,      // three edges or more
    Isolated       // a component that is a disk: no edge
};

struct MedialNode {
    Point            centre;
    double           radius = 0.0;
    double           error = 0.0;     // how far the ends of the edges that meet here lie apart when each is computed
                                      // by itself: large where two sites meet at a small angle
    MedialNodeKind   kind = MedialNodeKind::Junction;
    std::vector<int> edges;           // in order around the node; a closed curve of one edge is there twice
};

// A point of an edge.
struct MedialSample {
    Point  centre;
    double radius = 0.0;
    Point  onA, onB;                  // the contacts
};

// Where the clearance along an edge turns, between the edge's ends: the contacts face each other across the disk.
// The smallest clearance is a neck, the largest a wide place. Edges of constant clearance have none.
struct MedialExtremum {
    double       a = 0.0;             // the contact on MedialEdge::a, between a0 and a1
    MedialSample at;
    bool         maximum = false;
};

struct MedialEdge {
    int        from = -1, to = -1;    // nodes
    MedialSite a, b;                  // a on the right of the direction from -> to, b on the left
    double     a0 = 0.0, a1 = 0.0;    // the contact on a at from and at to: 0..1 along the segment by arc
                                      // length, or along the turn of the normal at a vertex
    double     b0 = 0.0, b1 = 0.0;    // the same on b
    std::vector<MedialExtremum> extrema;   // in order; at most two
};

// One outer loop with its holes. Fallback: no graph, and the other components are not affected.
struct MedialComponent {
    int          outer = -1;          // contour
    Status       status = Status::Ok;
    MedialReason reason = MedialReason::None;
    Point        where;               // Fallback: a place of the trouble
    std::vector<MedialNode> nodes;
    std::vector<MedialEdge> edges;
    int          cycles = 0;          // independent closed curves: the number of holes
};

struct MedialResult {
    Status       status = Status::Ok; // the worst of the components
    MedialReason reason = MedialReason::None;
    std::vector<MedialComponent> components;   // by outer contour
};

// The whole medial axis, nothing pruned.
MedialResult medialAxis(const Region& region);

// Points along an edge, from node to node. Between two of them the axis is within tol of the straight line
// and the clearance within tol of the linear one. The extrema of the edge are among the points. A tol under four
// times the tolerance of the component is raised to that.
std::vector<MedialSample> sampleEdge(const Region& region, const MedialComponent& component, int edge,
                                     double tol);

// ---- Corners. Each convex corner has a branch, however small its bend is: also the joins that are smooth but for the fit of
// an arc or the digits of a file. The graph keeps them all. These figures tell the caller what each is worth.

struct MedialCorner {
    int        node = -1;              // the Corner
    MedialSite at;                     // the segment that starts there
    double     bend = 0.0;             // the turn of the boundary there, in radians: 0 is smooth, pi a cusp
    int        end = -1;               // the node where the branch meets the rest of the axis
    std::vector<int> edges;            // the branch, from the corner to that node
    double     uncovered = 0.0;        // without the branch no point of the region there is farther from the disk of that
                                       // node. Infinite where nothing would be left: the axis is one line
                                       // between two corners
};

// One for each Corner node, in the order of the nodes.
std::vector<MedialCorner> cornerBranches(const Region& region, const MedialComponent& component);

// Per edge: false for the branches with less than `limit` uncovered. The nodes at their ends stay, also one that keeps no edge.
std::vector<bool> edgesWithout(const MedialComponent& component, const std::vector<MedialCorner>& corners, double limit);

// ---- Clearance along the axis. For a round tool of radius r the parts of the axis with a clearance of at least r are
// where its centre can be, and its reach falls apart where they do.

enum class ClearanceEventKind {
    Maximum,       // going down from here, a part starts
    Neck,          // two parts join: a larger tool does not pass
    Loop           // a part closes around a hole: a larger tool does not get all the way around
};

struct ClearanceEvent {
    ClearanceEventKind kind = ClearanceEventKind::Maximum;
    Point  centre;
    double radius = 0.0;
    double uncertainty = 0.0;          // of radius; parts that last for less are left out
    int    node = -1;                  // at this node,
    int    edge = -1, extremum = -1;   // or at this extremum of this edge
    int    maximum = -1;               // Neck, Loop: the index of the Maximum of the part; of a Neck the wider part
    int    other = -1;                 // Neck: the index of the Maximum of the part that ends here
};

// By descending radius. As many loops as the component has holes, and one neck less than maxima. Empty for a component
// without a graph.
std::vector<ClearanceEvent> clearanceEvents(const Region& region, const MedialComponent& component);

struct MedialRange {
    int    edge = -1;
    double a0 = 0.0, a1 = 0.0;         // contacts on MedialEdge::a
};

struct ClearancePart {
    Point  centre;                     // a place of its largest clearance
    double radius = 0.0;
    int    loops = 0;                  // independent closed curves
    std::vector<int>         nodes;
    std::vector<MedialRange> ranges;
};

struct ClearanceParts {
    bool ambiguous = false;            // the radius is within the uncertainty of an event: the parts may or may not
                                       // be joined. Also for a component without a graph
    std::vector<ClearancePart> parts;
};

// The connected parts of the axis with a clearance of at least radius.
ClearanceParts clearanceParts(const Region& region, const MedialComponent& component, double radius);

} // namespace experimental
} // namespace camclip
