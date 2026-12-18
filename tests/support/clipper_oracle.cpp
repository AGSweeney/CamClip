// CamClip v1. SPDX-License-Identifier: MIT

#include "clipper_oracle.h"

#include <cmath>

#include <clipper2/clipper.h>
#include <clipper2/clipper.minkowski.h>
#include <clipper2/clipper.version.h>

namespace camclip {
namespace test {

namespace {

Clipper2Lib::PathD toC2(const Ring& r)
{
    Clipper2Lib::PathD out;
    out.reserve(r.size());
    for (const Point& p : r)
        out.emplace_back(p.x, p.y);
    return out;
}

Clipper2Lib::PathsD toC2(const Rings& r)
{
    Clipper2Lib::PathsD out;
    out.reserve(r.size());
    for (const Ring& ring : r)
        out.push_back(toC2(ring));
    return out;
}

Ring fromC2(const Clipper2Lib::PathD& p)
{
    Ring out;
    out.reserve(p.size());
    for (const Clipper2Lib::PointD& q : p) {
        Point t;
        t.x = q.x;
        t.y = q.y;
        out.push_back(t);
    }
    return out;
}

Rings fromC2(const Clipper2Lib::PathsD& p)
{
    Rings out;
    out.reserve(p.size());
    for (const Clipper2Lib::PathD& path : p)
        out.push_back(fromC2(path));
    return out;
}

Clipper2Lib::ClipType clipType(C2Op op)
{
    switch (op) {
    case C2Op::Union: return Clipper2Lib::ClipType::Union;
    case C2Op::Intersection: return Clipper2Lib::ClipType::Intersection;
    case C2Op::Difference: return Clipper2Lib::ClipType::Difference;
    case C2Op::Xor: return Clipper2Lib::ClipType::Xor;
    }
    return Clipper2Lib::ClipType::NoClip;
}

Clipper2Lib::FillRule fillRule(C2Fill fill)
{
    switch (fill) {
    case C2Fill::NonZero: return Clipper2Lib::FillRule::NonZero;
    case C2Fill::EvenOdd: return Clipper2Lib::FillRule::EvenOdd;
    case C2Fill::Positive: return Clipper2Lib::FillRule::Positive;
    case C2Fill::Negative: return Clipper2Lib::FillRule::Negative;
    }
    return Clipper2Lib::FillRule::NonZero;
}

Clipper2Lib::JoinType joinType(C2Join join)
{
    switch (join) {
    case C2Join::Round: return Clipper2Lib::JoinType::Round;
    case C2Join::Miter: return Clipper2Lib::JoinType::Miter;
    case C2Join::Square: return Clipper2Lib::JoinType::Square;
    case C2Join::Bevel: return Clipper2Lib::JoinType::Bevel;
    }
    return Clipper2Lib::JoinType::Round;
}

Clipper2Lib::EndType endType(C2End end)
{
    switch (end) {
    case C2End::Polygon: return Clipper2Lib::EndType::Polygon;
    case C2End::Joined: return Clipper2Lib::EndType::Joined;
    case C2End::Butt: return Clipper2Lib::EndType::Butt;
    case C2End::Square: return Clipper2Lib::EndType::Square;
    case C2End::Round: return Clipper2Lib::EndType::Round;
    }
    return Clipper2Lib::EndType::Polygon;
}

void collect(const Clipper2Lib::PolyPathD& node, int parent, int depth, std::vector<C2Node>& out)
{
    for (const auto& child : node) {
        C2Node n;
        n.ring = fromC2(child->Polygon());
        n.parent = parent;
        n.depth = depth;
        const int self = static_cast<int>(out.size());
        out.push_back(n);
        collect(*child, self, depth + 1, out);
    }
}

} // namespace

const char* c2Version()
{
    return CLIPPER2_VERSION;
}

double c2Grid(int precision)
{
    return std::pow(10.0, -precision);
}

Rings c2Boolean(C2Op op, const Rings& subject, const Rings& clip, C2Fill fill, int precision)
{
    return fromC2(Clipper2Lib::BooleanOp(clipType(op), fillRule(fill), toC2(subject), toC2(clip),
                                         precision));
}

Rings c2Union(const Rings& subject, C2Fill fill, int precision)
{
    return fromC2(Clipper2Lib::Union(toC2(subject), fillRule(fill), precision));
}

std::vector<C2Node> c2Tree(C2Op op, const Rings& subject, const Rings& clip, C2Fill fill,
                           int precision)
{
    Clipper2Lib::ClipperD engine(precision);
    engine.AddSubject(toC2(subject));
    engine.AddClip(toC2(clip));
    Clipper2Lib::PolyTreeD tree;
    engine.Execute(clipType(op), fillRule(fill), tree);
    std::vector<C2Node> out;
    collect(tree, -1, 0, out);
    return out;
}

Rings c2ClipOpen(C2Op op, const Rings& openSubject, const Rings& clip, C2Fill fill, int precision)
{
    Clipper2Lib::ClipperD engine(precision);
    engine.AddOpenSubject(toC2(openSubject));
    engine.AddClip(toC2(clip));
    Clipper2Lib::PathsD closed, open;
    engine.Execute(clipType(op), fillRule(fill), closed, open);
    return fromC2(open);
}

Rings c2Inflate(const Rings& paths, double delta, C2Join join, C2End end, double miterLimit,
                int precision, double arcTolerance)
{
    return fromC2(Clipper2Lib::InflatePaths(toC2(paths), delta, joinType(join), endType(end),
                                            miterLimit, precision, arcTolerance));
}

Rings c2MinkowskiSum(const Ring& pattern, const Ring& path, bool pathIsClosed, int precision)
{
    return fromC2(Clipper2Lib::MinkowskiSum(toC2(pattern), toC2(path), pathIsClosed, precision));
}

double c2Area(const Ring& ring)
{
    return Clipper2Lib::Area(toC2(ring));
}

double c2Area(const Rings& rings)
{
    return Clipper2Lib::Area(toC2(rings));
}

double c2Perimeter(const Rings& rings)
{
    double sum = 0.0;
    for (const Ring& r : rings) {
        const std::size_t n = r.size();
        for (std::size_t i = 0; i < n; ++i) {
            const Point& a = r[i];
            const Point& b = r[(i + 1) % n];
            sum += std::hypot(b.x - a.x, b.y - a.y);
        }
    }
    return sum;
}

int c2PointInRing(Point p, const Ring& ring)
{
    switch (Clipper2Lib::PointInPolygon(Clipper2Lib::PointD(p.x, p.y), toC2(ring))) {
    case Clipper2Lib::PointInPolygonResult::IsOn: return 0;
    case Clipper2Lib::PointInPolygonResult::IsInside: return 1;
    case Clipper2Lib::PointInPolygonResult::IsOutside: return -1;
    }
    return -1;
}

int c2PointInRings(Point p, const Rings& rings)
{
    int inside = 0;
    for (const Ring& r : rings) {
        const int s = c2PointInRing(p, r);
        if (s == 0)
            return 0;
        if (s > 0)
            ++inside;
    }
    return (inside & 1) ? 1 : -1;
}

} // namespace test
} // namespace camclip
