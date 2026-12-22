// CamClip v1. SPDX-License-Identifier: MIT
//
// The public headers and the two internal contracts
// (arr/arrangement.h, index/boxtree.h) as they are written. That every header
// compiles alone is checked by the build itself (one translation unit per header). This test
// checks what the headers define inline: layouts, defaults and the documented constants.

#include <cstring>
#include <type_traits>

#include "arr/arrangement.h"
#include "camclip/camclip.h"
#include "check.h"
#include "index/boxtree.h"

using namespace camclip;

namespace {

void publicTypes()
{
    // 3.3: a tag is 16 bytes.
    CHECK(sizeof(Tag) == 16);
    CHECK(std::is_trivially_copyable<Tag>::value);
    const Tag t;
    CHECK(t.path == -1 && t.seg == -1 && t.user == -1);
    CHECK(t.kind == SegKind::Source && t.flags == 0 && t.reserved == 0);
    CHECK(Tag::Shared == 1);
    CHECK(static_cast<int>(SegKind::Source) == 0 && static_cast<int>(SegKind::Generated) == 7);

    const Point p;
    CHECK(p.x == 0.0 && p.y == 0.0);
    const Box b;
    CHECK(b.empty());
    Box one;
    one.xmin = one.xmax = 3.0;
    one.ymin = one.ymax = -2.0;
    CHECK(!one.empty());                       // a box of one point is not empty
    Box flipped = one;
    flipped.ymax = -3.0;
    CHECK(flipped.empty());

    const Vertex v;
    CHECK(v.bulge == 0.0 && v.tag.path == -1);
    const Path path;
    CHECK(path.empty() && !path.closed);
    const ArcInfo arc;
    CHECK(arc.radius == 0.0 && arc.sweep == 0.0);
    const Transform tr;
    CHECK(tr.a == 1.0 && tr.b == 0.0 && tr.tx == 0.0 && tr.ty == 0.0 && !tr.mirror);
    const Interval iv;
    CHECK(iv.lo == 0.0 && iv.hi == 0.0);
}

void optionsAndRegion()
{
    const Options o;
    CHECK(o.eps == 0.0);
    const Report r;
    CHECK(r.status == Status::Ok && r.attempt == 0 && r.eps == 0.0 && r.bias == 0.0);
    CHECK(r.maxWeld == 0.0 && r.chordedArcs == 0 && r.chordEdges == 0 && r.fanTies == 0);
    CHECK(r.kernelResiduals == 0 && r.droppedSlivers == 0 && r.bypassedContours == 0);
    CHECK(r.doubtfulFaces == 0 && r.rejectedEdges == 0);

    const OffsetOptions oo;
    CHECK(oo.join == JoinType::Round && oo.miterLimit == 2.0 && oo.safeSide);
    CHECK(oo.check == OffsetCheck::Samples && oo.eps == 0.0);
    CHECK((std::is_base_of<Options, OffsetOptions>::value));

    const Region region;
    CHECK(region.empty() && region.size() == 0 && region.contours().empty());
    CHECK(region.status() == Status::Ok && region.tolerance() == 0.0);
    CHECK(std::is_copy_constructible<Region>::value && std::is_move_constructible<Region>::value);

    Contour c;
    CHECK(c.parent == -1 && c.depth == 0 && !c.isHole() && c.bounds.empty() && c.area == 0.0);
    c.depth = 1;
    CHECK(c.isHole());
    c.depth = 2;
    CHECK(!c.isHole());

    const ClipPiece piece;
    CHECK(piece.side == Side::Outside && piece.source == 0 && piece.s0 == 0.0 && piece.s1 == 0.0);
    const PathSides sides;
    CHECK(!sides.inside && !sides.outside && !sides.boundary);
    const Nearest n;
    CHECK(n.path == -1 && n.seg == -1 && n.distance == 0.0 && n.t == 0.0);
    const SideOffset so;
    CHECK(so.pieces.empty() && so.dropped.empty() && so.status == Status::Ok);
    const Nesting nest;
    CHECK(nest.parent.empty() && nest.crossing.empty());

    // The Locator owns its implementation: movable, not copyable.
    CHECK(!std::is_copy_constructible<Locator>::value && !std::is_copy_assignable<Locator>::value);
    CHECK(std::is_nothrow_move_constructible<Locator>::value);
    CHECK(std::is_nothrow_move_assignable<Locator>::value);

    CHECK(versionMajor == 1 && versionMinor == 4 && versionPatch == 0);
    CHECK(std::strcmp(versionPreRelease, "") == 0);
    CHECK(std::strcmp(versionString(), "1.4.0") == 0);
    CHECK(noexcept(versionString()));

    // The frozen API: the accessors that cannot fail are noexcept.
    const Region emptyRegion;
    const Path emptyPath;
    CHECK(noexcept(emptyRegion.empty()) && noexcept(emptyRegion.size()) && noexcept(emptyRegion.contours()));
    CHECK(noexcept(emptyRegion.status()) && noexcept(emptyRegion.tolerance()) && noexcept(emptyRegion[0]));
    CHECK(noexcept(emptyPath.empty()) && noexcept(Box().empty()) && noexcept(Contour().isHole()));
    CHECK(emptyRegion.empty() && emptyRegion.status() == Status::Ok && emptyRegion.tolerance() == 0.0);
}

void arrangementContract()
{
    using namespace camclip::detail;
    CHECK(Boundary == 0 && Open == 1 && OffsetPiece == 2 && Connector == 3 && Strut == 4);
    CHECK(sizeof(Role) == 1);
    CHECK(VertexInput == 0 && VertexConstructed == 1 && VertexComputed == 2 && VertexStrut == 3);
    CHECK(XBreakStart == 0 && XBreakEnd == 1 && XBreakDisc == 2 && XBreakBisector == 3);
    CHECK(EdgeRemoved == 1);
    CHECK((FaceSelected & FaceClearVote) == 0 && (FaceSelected & FaceCoveredVote) == 0
          && (FaceClearVote & FaceCoveredVote) == 0);
    CHECK(SideRight == 0 && SideLeft == 1);

    // Aggregates that can be bulk-copied: the workspace keeps them in flat arrays.
    CHECK(std::is_trivially_copyable<Curve>::value);
    CHECK(std::is_trivially_copyable<Owner>::value);
    CHECK(std::is_trivially_copyable<detail::Vertex>::value);
    CHECK(std::is_trivially_copyable<Edge>::value);
    CHECK(std::is_trivially_copyable<XBreak>::value);
    CHECK(sizeof(Owner) == 24);                 // a 16-byte tag, next, and four bytes
    CHECK(sizeof(detail::Vertex) == 32);        // a point, the weight index, the row, the class
    CHECK(sizeof(XBreak) == 8);
    CHECK(sizeof(Edge) == 48);                  // vertices, class, piece, joints, key
    CHECK((std::is_same<decltype(Edge().dw), std::int16_t[2]>::value));

    const Arrangement a;
    CHECK(a.eps == 0.0 && a.origin.x == 0.0 && a.origin.y == 0.0);
    CHECK(a.vertex.empty() && a.curve.empty() && a.owner.empty() && a.edge.empty());
    CHECK(a.original.empty() && a.face.empty() && a.wind.empty() && a.mark.empty());
    CHECK(a.fanStart.empty() && a.fan.empty());
}

Box box(double x0, double y0, double x1, double y1)
{
    Box b;
    b.xmin = x0;
    b.ymin = y0;
    b.xmax = x1;
    b.ymax = y1;
    return b;
}

void boxTreeContract()
{
    using camclip::detail::BoxTree;
    CHECK(BoxTree::FanOut == 16);
    const BoxTree tree;
    CHECK(tree.empty() && tree.size() == 0);
    const BoxTree::Hit hit;
    CHECK(hit.item == -1 && hit.distance > 1e308);

    // The two predicates that define every query result.
    const Box a = box(0, 0, 1, 1);
    CHECK(BoxTree::meet(a, a));
    CHECK(BoxTree::meet(a, box(1, 1, 2, 2)));            // closed: a shared corner meets
    CHECK(BoxTree::meet(a, box(1, 0.25, 2, 0.5)));       // a shared edge meets
    CHECK(!BoxTree::meet(a, box(1.0000000000000002, 0, 2, 1)));
    CHECK(!BoxTree::meet(a, box(0, -2, 1, -0.0000001)));
    CHECK(BoxTree::meet(a, box(0.25, 0.25, 0.5, 0.5)) && BoxTree::meet(box(0.25, 0.25, 0.5, 0.5), a));
    const Box g = BoxTree::grown(a, 0.5);
    CHECK(g.xmin == -0.5 && g.ymin == -0.5 && g.xmax == 1.5 && g.ymax == 1.5);
    // Two boxes 1 apart meet when each is grown by 0.5, not when grown by less.
    const Box far = box(2, 0, 3, 1);
    CHECK(BoxTree::meet(BoxTree::grown(a, 0.5), BoxTree::grown(far, 0.5)));
    CHECK(!BoxTree::meet(BoxTree::grown(a, 0.4999), BoxTree::grown(far, 0.4999)));
}

} // namespace

int main(int argc, char** argv)
{
    camclip::test::parseArgs(argc, argv, 1, 0);
    publicTypes();
    optionsAndRegion();
    arrangementContract();
    boxTreeContract();
    return camclip::test::finish();
}
