// CamClip v1. SPDX-License-Identifier: MIT
//
// Similarity transforms of points and paths. A bulge is a ratio of two lengths of one arc,
// so a similarity leaves it unchanged and a mirror changes its sign: arcs stay arcs, exactly.

#include "camclip/types.h"

#include "camclip/options.h"
#include "core/pathops.h"

#include <cmath>

namespace camclip {

namespace {

Point apply(const Transform& t, Point p)
{
    const double y = t.mirror ? -p.y : p.y;
    Point q;
    q.x = t.a * p.x - t.b * y + t.tx;
    q.y = t.b * p.x + t.a * y + t.ty;
    return q;
}

} // namespace

Transform Transform::translate(double dx, double dy)
{
    Transform t;
    t.tx = dx;
    t.ty = dy;
    return t;
}

Transform Transform::rotate(double radians, Point about)
{
    Transform t;
    t.a = std::cos(radians);
    t.b = std::sin(radians);
    // A multiple of a quarter turn given as a double is off by less than one unit in the last
    // place of the angle; its cosine or sine is then about 1e-16 where 0 is meant. With an
    // exact 0 such a rotation only swaps and negates coordinates.
    const double tiny = 2.220446049250313e-16;   // 2^-52
    if (std::fabs(t.a) < tiny) {
        t.a = 0.0;
        t.b = t.b < 0.0 ? -1.0 : 1.0;
    } else if (std::fabs(t.b) < tiny) {
        t.b = 0.0;
        t.a = t.a < 0.0 ? -1.0 : 1.0;
    }
    t.tx = about.x - (t.a * about.x - t.b * about.y);
    t.ty = about.y - (t.b * about.x + t.a * about.y);
    return t;
}

Transform Transform::scale(double factor, Point about)
{
    Transform t;
    t.a = factor;
    t.tx = about.x - factor * about.x;
    t.ty = about.y - factor * about.y;
    return t;
}

Transform Transform::mirrorX()
{
    Transform t;
    t.mirror = true;
    return t;
}

Transform Transform::mirrorY()
{
    Transform t;
    t.mirror = true;                             // (x, y) -> (x, -y) -> (-x, y)
    t.a = -1.0;
    return t;
}

Transform Transform::swapXY()
{
    Transform t;
    t.mirror = true;                             // (x, y) -> (x, -y) -> (y, x)
    t.a = 0.0;
    t.b = 1.0;
    return t;
}

namespace detail {

Path transformedPath(const Path& path, const Transform& t)
{
    Path out = path;
    for (Vertex& vx : out.v) {
        vx.p = apply(t, vx.p);
        if (t.mirror)
            vx.bulge = -vx.bulge;
    }
    return out;
}

} // namespace detail

// The input and the result are both in the domain, or the result is empty (options.h): a
// transform that takes a path out of the domain is refused like input outside it.
Path transformed(const Path& path, const Transform& t)
{
    if (!inDomain(path))
        return Path();
    Path out = detail::transformedPath(path, t);
    return inDomain(out) ? out : Path();
}

Path translated(const Path& path, double dx, double dy)
{
    if (!inDomain(path))
        return Path();
    Path out = path;
    for (Vertex& vx : out.v) {
        vx.p.x += dx;
        vx.p.y += dy;
    }
    return inDomain(out) ? out : Path();
}

} // namespace camclip
