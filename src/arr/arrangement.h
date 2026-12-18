// CamClip v1. SPDX-License-Identifier: MIT
//
// Internal contract of the arrangement kernel (the manual: "How CamClip Works: The
// Arrangement"). The modules
// arr-noding, arr-topology, boolean, offset, openoffset, sweep and clip_ref build on these types.
// Everything here is in the local frame of one operation. What noding
// guarantees about them is written in arr/noding.h (K1 to K12).
//
// The drawing of an edge is exact and is not stored: it is the spoke [v0, b], the part of the
// edge's piece from the joint b to the joint a (empty when b = a), and the spoke [a, v1]
// (arr/noding.h, edgePrims). Nothing about it is rounded; Edge has no parameters, no chord flag
// and no shape, and Arrangement has no drawings of doubles.
#pragma once

#include <cstdint>
#include <vector>

#include "camclip/types.h"

namespace camclip {
namespace detail {

// An immutable supporting curve for measuring: the curvature form used by the
// geometry (geom/curve.h) and the contact kernel. Noding decides nothing with it and does not
// fill Arrangement::curve; offsets and copies keep their base here.
struct Curve {
    Point  a, t;             // anchor and unit tangent, local frame
    double k;                // signed curvature, 0 for a line
    Point  c;  double r;     // centre and radius, arcs only
    std::int32_t base;       // curve this one is an offset or copy of, -1 if none
    double off;              // signed offset from base
    std::int32_t srcPath, srcSeg;   // input segment, for copying untouched segments back
};

// Strut: a zero-weight line segment of the construction, direction 0, in no
// channel; it contributes to no dw.
enum Role : std::uint8_t { Boundary, Open, OffsetPiece, Connector, Strut };

struct Owner {               // one input segment (or strut) that an edge lies on
    Tag          tag;
    std::int32_t next;       // next owner of the edge, -1 at the end
    std::uint8_t channel;    // operand index, 0 or 1
    std::int8_t  dir;        // +1 if the input runs from v0 to v1 along the edge, else -1
    Role         role;
    std::uint8_t nearAbove;  // OffsetPiece: 1 if its source element lies on the edge's left
};

struct Vertex {
    Point        p;          // local frame; fixed once created
    std::int64_t j;          // weight index: the vertex's weight is j eps^2 2^-96 (step 7
                             // step 7); its power at X is |X - p|^2 - j eps^2 2^-96
    std::int32_t orig;       // row in the table of original input points, -1 if computed
    std::uint8_t cls;        // 0 input point, 1 constructed, 2 computed intersection, 3 strut end
};

// Values of Vertex::cls.
enum VertexClass : std::uint8_t { VertexInput = 0, VertexConstructed = 1, VertexComputed = 2, VertexStrut = 3 };

// An exact point of a piece on the boundary of a cell, as a reference:
// the piece's start (XBreakStart) or end (XBreakEnd), or root `index` (in the order of
// XPoint::meet, arr/exact.h) of the piece's curve with a condition of the cell C(v) of the vertex
// v it belongs to: the disc of radius rho = 11/16 eps about v (XBreakDisc), or the weighted power
// bisector of v and the vertex u (XBreakBisector). arr/noding.h, xBreakPoint, makes the point.
// The joints of an edge, and the ends of the visits of a walk, are such references.
enum XBreakKind : std::int8_t { XBreakStart = 0, XBreakEnd = 1, XBreakDisc = 2, XBreakBisector = 3 };

struct XBreak {
    std::int32_t u = -1;              // XBreakBisector: the other vertex
    std::int8_t  kind = XBreakStart;
    std::int8_t  index = 0;
};

// An edge: a sub-edge of a walk, from v0 to v1 along its piece (v0 != v1). Its
// drawing is the spoke [v0, b], the part of the piece from b to a, and the spoke [a, v1]: b is a
// point of the boundary of the cell C(v0) (a reference to a condition of C(v0)), a one of C(v1).
struct Edge {
    std::int32_t v0, v1;
    std::int32_t curve;      // its curve class (Workspace::xclass)
    std::int32_t piece;      // its piece (Workspace::xpiece), which carries its curve part
    XBreak       b, a;       // the joints
    std::int32_t key;        // the least rank of its owners that are not struts,
                             // and the least key of its strut owners
    std::int32_t owner;      // head of the owner list
    std::int16_t dw[2];      // winding delta per channel when crossing the edge from its right
                             // to its left (its direction is v0 -> v1)
    std::uint8_t flags;      // EdgeRemoved
};

// Bits of Edge::flags.
enum EdgeFlag : std::uint8_t {
    EdgeRemoved = 1          // removed by the clean-up or by a move;
                             // skipped by every later step
};

// Bits of Arrangement::mark.
enum FaceMark : std::uint8_t {
    FaceSelected    = 1,
    FaceClearVote   = 2,
    FaceCoveredVote = 4
};

// Side index of an edge in Arrangement::face (2 * edge + side). Right and left are taken along
// the edge's direction v0 -> v1. Crossing the edge from its right to its left adds dw to the
// winding number.
enum EdgeSide : int { SideRight = 0, SideLeft = 1 };

struct Arrangement {
    double eps = 0.0;  Point origin;
    std::vector<Point>   original;    // input points as given
    std::vector<Vertex>  vertex;
    std::vector<Curve>   curve;       // see Curve; not filled by noding
    std::vector<Owner>   owner;
    std::vector<Edge>    edge;
    // The rotation system: the ends of the live edges at vertex v,
    // fan[fanStart[v] .. fanStart[v + 1]), in counter-clockwise order of their spokes, each as
    // 2 * edge + end (end 0: the edge's v0, 1: its v1). Empty until computeRotation (noding.h).
    std::vector<std::int32_t> fanStart;
    std::vector<std::int32_t> fan;
    std::vector<std::int32_t> face;   // per edge side (2 * edge + side): face id
    std::vector<std::int16_t> wind;   // per face: 2 channels
    std::vector<std::uint8_t> mark;   // per face: selected, clearVote, coveredVote
};

// dw[c] is the sum of dir over the owners in channel c whose role is neither Open nor Strut (an
// open path bounds nothing). The region of a counter-clockwise
// loop is on the left of its direction, so wind_left = wind_right + dw.

} // namespace detail
} // namespace camclip
