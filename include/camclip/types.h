// CamClip v1. SPDX-License-Identifier: MIT
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace camclip {

// Conventions of the whole API (frozen for version 1).
//
// Everything is in user units and doubles; there is no precision argument and no global state.
// Every function is re-entrant and thread-safe (the working memory is thread-local). No function
// throws, except std::bad_alloc when memory runs out; noexcept marks the members that cannot
// even do that. An operation that builds a region takes its input first, then its own scalars,
// then `const Options&` (or `const OffsetOptions&`) and an optional `Report*` last; its status is
// also stored in the returned Region. Functions whose result carries no status (measures,
// queries, clips, flatten, fitArcs, simplify of a path, tidy) answer input outside the domain
// with the empty answer (options.h).
//
// The input domain (options.h): coordinates are finite with
// |x| <= 2^250, bulges are finite, and a path or region with an extent has a box (arc
// extremes included) whose half diagonal is in [2^-250, 2^250]. Every guarantee is stated and
// checked inside it; every public function refuses input outside it (inDomain(), options.h).
// The domain bounds the box, not what lies inside it: a segment, a gap or the thickness of a
// loop may be as small as a double allows, and an area can be below the doubles (options.h
// states the guarantee of an area there).

struct Point {
    double x = 0.0;
    double y = 0.0;
};

struct Box {                         // empty when xmax < xmin
    double xmin = 0.0, ymin = 0.0, xmax = -1.0, ymax = -1.0;
    bool empty() const noexcept { return xmax < xmin || ymax < ymin; }
};

struct Interval {
    double lo = 0.0, hi = 0.0;
};

enum class SegKind : std::uint8_t {
    Source,         // a piece of an input segment
    Offset,         // the offset of the tagged segment
    Join,           // a round join about the end vertex of the tagged segment
    Cap,            // a round end of an open path
    SweepShape,     // sweep: a translated copy of the tagged shape segment
    SweepPath,      // sweep: a translated copy of the tagged path segment
    SweepEnvelope,  // sweep: an envelope arc belonging to the tagged path segment
    Generated       // made by the library with no single source (corners, fallback results)
};

// path, seg and user are the caller's. The library copies them to every piece derived from the
// segment and never interprets or renumbers them.
struct Tag {
    static constexpr std::uint8_t Shared = 1;   // lies on more than one input segment

    std::int32_t  path = -1;
    std::int32_t  seg  = -1;
    std::int32_t  user = -1;
    SegKind       kind = SegKind::Source;
    std::uint8_t  flags = 0;
    std::uint16_t reserved = 0;
};

// Vertex i is the start of segment i. bulge = tan(sweep / 4): 0 line, > 0 counter-clockwise.
struct Vertex {
    Point  p;
    double bulge = 0.0;
    Tag    tag;
};

// An arc in centre form, for G-code and drawing. Angles in radians, sweep signed (ccw > 0),
// |sweep| <= 2 pi.
struct ArcInfo {
    Point  start, end, centre;
    double radius = 0.0;
    double startAngle = 0.0;
    double sweep = 0.0;
};

struct Path {
    std::vector<Vertex> v;
    bool closed = false;

    bool        empty() const noexcept { return v.empty(); }
    std::size_t segmentCount() const;                 // v.size() if closed, else v.size() - 1
    bool        isArc(std::size_t seg) const;
    Point       start(std::size_t seg) const;
    Point       end(std::size_t seg) const;
    const Tag&  tag(std::size_t seg) const noexcept { return v[seg].tag; }   // seg < v.size()

    // Builders. All return *this. The tag is that of the segment being added.
    Path& moveTo(Point p);
    Path& lineTo(Point end, Tag tag = Tag());
    Path& bulgeTo(Point end, double bulge, Tag tag = Tag());
    // End, centre, direction (G2/G3, DXF, Prim, Segment). End equal to the current point: a
    // full circle, as two half arcs. The end point is kept; radius = mean of the two centre
    // distances. If mismatch is given it receives | |start - centre| - |end - centre| |.
    Path& arcTo(Point end, Point centre, bool clockwise, Tag tag = Tag(),
                double* mismatch = nullptr);
    Path& close();                                    // drops a repeated closing point
};

using Paths = std::vector<Path>;

// Centre form of segment seg. False for a line.
bool arcOf(const Path& path, std::size_t seg, ArcInfo& out);

// Shapes. Counter-clockwise.
Path circle(Point centre, double radius, Tag tag = Tag());         // two half arcs, starts leftmost
Path rect(double xmin, double ymin, double xmax, double ymax);
Path roundedRect(Point centre, double halfX, double halfY, double cornerRadius,
                 double rotation = 0.0);
Path polyline(const std::vector<Point>& points, bool closed);

// Similarity transforms: p -> s * R * p + t, optionally mirrored first. Arcs stay arcs; a
// mirror flips the sign of every bulge.
struct Transform {
    double a = 1.0, b = 0.0, tx = 0.0, ty = 0.0;      // x' = a x - b y + tx, y' = b x + a y + ty
    bool   mirror = false;                             // applied first: y -> -y
    static Transform translate(double dx, double dy);
    static Transform rotate(double radians, Point about = Point());
    static Transform scale(double factor, Point about = Point());
    static Transform mirrorX();                        // y -> -y
    static Transform mirrorY();                        // x -> -x
    static Transform swapXY();                         // (x, y) -> (y, x)
};

Path  transformed(const Path& path, const Transform& t);
Path  translated(const Path& path, double dx, double dy);
Path  reversed(const Path& path);                      // tags stay with their segments
Path  stamped(const Path& path, std::int32_t pathId);  // tag.path = pathId, tag.seg = index
Path  normalized(const Path& path, double eps = 0.0);  // the input rules (manual: Paths, Contours, and Regions)
Path  splitArcs(const Path& path, double maxSweep);    // no arc over maxSweep radians

} // namespace camclip
