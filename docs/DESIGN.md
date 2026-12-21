# The design of CamClip

This document explains how CamClip works and why it is built the way it is. It is written for
people who use the library and want to understand what stands behind its results. The manual
(`docs/manual/camclip-manual.pdf`) has the full detail: every function, every guarantee with its
proof or its measurement, and every limit. Each section below names the chapter to read next.

## 1. What CamClip is

CamClip is a 2D geometry library for CAM: booleans, offsets, sweeps, clipping of open paths,
point and distance queries, and polyline fitting, on paths made of **lines and true circular
arcs**. It is written in C++17, has no dependencies, and replaces Clipper2 in mill and lathe
CAM programs. Opt-in 3D geometry sits on top of the planar operations: frames, 3D paths of
lines, arcs and helices, layered prismatic solids, and the stock a vertical cutter removes
(section 12).

Four ideas shape it:

1. **Arcs stay arcs.** An arc is a segment type of its own in the input, inside every
   operation, and in the output. Nothing is flattened to chords unless you ask for chords.
2. **One tolerance, derived from the work.** Each operation has one length tolerance `eps`,
   computed from the size of its input. There is no decimal precision, no arc tolerance and no
   error margin for the caller to choose or to add.
3. **Exact topology.** Every topological decision (do two curves cross, which side of a curve
   is a point on, in what order do edges leave a vertex) is the sign of an exact expression.
   Nothing topological rests on a rounded value compared against a margin.
4. **Failures are detected, never silent.** Each operation checks its own work, retries in a
   fixed order when a check fails, and as a last resort returns a documented *safe* result.
   Every result carries its status.

Manual: chapter 1 (Introduction).

## 2. Why not polygons on a grid

A polygon library on an integer grid makes the caller pay for every arc, and does so in ways
that add up:

- Each arc is flattened to chords before the call, so the input is already wrong by the chord
  sagitta.
- Each round join of an offset is flattened again, at an arc tolerance.
- Each point is rounded to the grid, on the way in and on the way out.
- The result is refitted to arcs afterwards, with a fit tolerance.

A program that must never cut into a wall therefore adds an error budget to every offset: the
sum of the chord, thinning, join, fit and grid errors. A typical budget is several microns, and
the wall is left proud by most of it. The program also fixes orientation, filters rings without
area, and removes the inverted remnants of an over-shrink.

CamClip removes the causes instead of budgeting for them. An offset of an arc is an arc on the
same centre; a round join is one exact arc about the vertex; coordinates are doubles. The only
allowance a program keeps is the rounding step of its own G-code.

Manual: chapter 1 (Why CamClip Exists), chapter 8 (Moving from Clipper2).

## 3. The data model

### 3.1 Paths and the bulge

A `Path` is a list of vertices. Vertex `i` holds the start point of segment `i`, the shape of
that segment as a **bulge**, and a tag. A line has bulge 0. An arc has
`bulge = tan(sweep / 4)`, positive counter-clockwise.

The bulge form is used because:

- It has exactly the five degrees of freedom of an arc. The form "end, centre and direction"
  has seven numbers and is over-determined: after any rounding its two end radii differ, and
  every consumer needs a rule for that.
- Both ends are at the same distance from the derived centre by construction (guarantee G2),
  which is what a machine controller checks.
- Neighbouring segments share a stored point, so a closed path is closed by construction (G1).

`Path::arcTo(end, centre, clockwise)` accepts the centre form with one rule for inconsistent
input (the end points are kept, the radius is the mean of the two centre distances) and
reports the mismatch, so a program can refuse it. `arcOf` converts back.

### 3.2 Normalisation

Input is accepted liberally and put in a strict form on entry to every operation. For example:

- an arc over half a turn is split into equal arcs of at most half a turn;
- a closed arc whose end equals its start is a full circle, stored as two half arcs;
- a segment with a chord of `eps / 2` or less is removed and its neighbours joined;
- an arc whose sagitta is below `eps` becomes a line;
- an arc with a radius above the radius cap (section 4.4) becomes chords;
- a coordinate that is not finite, or is outside the input domain, gives `InvalidInput`.

Output is always in the strict form: `|bulge| <= 1`, no chord of `eps / 2` or less, and a full
circle as two half arcs.

### 3.3 Tags

Each segment carries a 16-byte `Tag`: three integers that belong to the caller (`path`, `seg`,
`user`), a `kind`, and a `Shared` flag. The library copies the caller's integers to every piece
derived from a segment and never changes them, so they survive a chain of operations. The
`kind` says how a piece was made: `Source`, `Offset`, `Join`, `Cap`, `SweepShape`, `SweepPath`,
`SweepEnvelope`, or `Generated` for segments with no single source (miter corners, fallbacks).

Tags answer the question "which source segment is this result edge from?" exactly. Without
them a program must guess the source from distances.

### 3.4 Regions

A `Region` is a set of simple closed loops with a containment tree. Only the library makes one,
so its invariants always hold:

- **I1** every loop is simple; two loops may touch at isolated shared vertices but never cross;
- **I2** loops at even depth are outer loops (counter-clockwise, positive area), loops at odd
  depth are holes (clockwise, negative area);
- **I3** the filled set is the points with winding number 1;
- **I4** no loop has `|area| <= eps * length`;
- **I5** each loop stores its parent, depth, exact bounds and exact signed area;
- **I6** every loop is in the strict form of 3.2.

The order is fixed by the geometry alone: loops in depth-first pre-order, siblings by their
start vertex, each loop starting at its lexicographically smallest vertex. The same geometry
gives the same region whatever order the input came in.

Loose loops from a caller become a region through `makeRegion(paths, fillRule)`. Offsets,
sweeps and queries take regions, so the orientation of a caller's loops never changes the
meaning of an offset.

Every region stores the `Status` and the `eps` of the operation that made it. A program that
passes no `Report` still cannot lose the status.

Manual: chapter 3 (Paths, Contours, and Regions).

## 4. The numeric model

### 4.1 The size of the work and `eps`

An operation first finds the joint box of its input (arc extremes included, plus the offset
distance or the shape radius where those apply). From that box:

- `M` is half the diagonal, rounded up to a power of two;
- `eps = M * 2^-32` near the origin (and at least 32 units in the last place of the largest
  coordinate far from it). That is 1.5e-8 mm for a lathe half-section up to 64 mm,
  2.4e-7 mm for work up to 1024 mm, 9.5e-7 mm for a 4 m sheet;
- the work is moved to a **local frame** centred on the box, so results do not depend on where
  the drawing sits.

A caller may set `Options::eps`. Larger values are honoured as given; smaller values are
honoured down to a floor below which rounding would no longer be small against `eps`.

`eps` is a power of two. Scaling the input by a power of two therefore scales every result
exactly (G14).

Input points are never round-tripped through the local frame: the operation keeps a table of
the original points, and an output vertex that is an input point gets the input coordinates
bit for bit (G15). Only points the library computed are translated back.

### 4.2 The input domain

Coordinates, radii and distances must lie within `2^250` in magnitude, and the work must not
be so small that `eps` falls below `2^-250`. Inside this domain no intermediate value can
overflow or underflow in a way that changes a decision. `inDomain()` tells a caller up front.
Input outside is refused with `InvalidInput`, never processed.

### 4.3 Supporting curves and the signed distance

Each input segment gets one immutable supporting curve per operation. For measuring, CamClip
uses the curvature form (anchor point, unit tangent, signed curvature) and the signed distance

    d = p - a;   f = k |d|^2 / 2 - d.n;   sd(p) = 2 f / (1 + sqrt(1 + 2 k f))

All quantities in it are of the size of the work, whatever the radius, so it keeps its digits
where `| |p - c| - r |` loses them for large radii.

A curve made from another (the offset of a segment, a translated copy in a sweep) refers to its
base curve and stores its offset. Concentric curves are concentric by definition and cannot
drift apart.

For topology, CamClip uses the **exact curve** of each segment: the line through its two end
points, or the circle through them with its bulge, whose centre and squared radius are rational
in the three doubles.

### 4.4 The radius cap

An arc with a radius above `eps * 2^44` (4096 `M` at the automatic `eps`) is nearly straight
compared with the work. It is replaced by chords with sagitta at most `eps / 2`, all carrying the
arc's tag; at most about 1,000 chords for a chord as long as the work. This keeps every centre
small enough that the arithmetic of the kernels stays accurate.

### 4.5 Floating point rules

Results are deterministic and do not depend on the compiler's freedom to fuse or reorder:
`-ffp-contract=off`, no `-ffast-math`, SSE2 doubles on x86-64. There are no threads inside an
operation, no iteration over hash containers that reaches the output, and no dependence on
addresses. The same input gives the same output bit for bit on the same build.

Manual: chapter 4 (The Numeric Model), chapter 10 (Numerical Methods).

## 5. One machine for every region operation

Every region operation (`makeRegion`, the booleans, offsets, open-path offsets, sweeps) runs on
one machine, a **planar arrangement** of line and arc edges, in three steps:

1. **Build** the arrangement: cut every curve at every point where it meets another, weld
   nearby points to one vertex, and merge near-coincident edges. Each edge carries the sum of
   the winding contributions of the input segments it stands for.
2. **Label** every face with integer winding numbers, one per operand.
3. **Select** faces with a predicate on the labels, and read the result off the arrangement:
   the edges between a selected and an unselected face, chained into simple loops, with the
   hole tree from the adjacency of the faces.

Only two things change from one operation to the next:

| Operation | Edges put in | Faces kept |
|---|---|---|
| `makeRegion`, booleans | the loops of the operands, each with its winding delta | the fill rule on each winding number, then the set operation |
| Round offset | one closed raw curve per source loop: an offset piece per segment, a join arc per convex vertex, trims and covered chords at concave vertices | the faces voted "clear" (section 7.2) |
| Miter and square offset | the round result plus one corner polygon per convex vertex | union (grow) or difference (shrink) |
| Open-path offset | the raw pieces of both sides and half-turn caps | as for an offset |
| Sweep | the shape at the start of the path plus the front-facing patches of each pair of a shape segment and a path segment | winding number at least 1 |

So there is one intersection machinery, one tolerance, one noding routine and one output
routine. A defect fixed there is fixed for every operation, and a test that hammers coincident
arcs through a boolean also hardens offsets and sweeps, which make coincident arcs by
construction.

Open paths against a region (`clipOpen`) do not need an arrangement: each path segment is cut at
its contacts with the region's boundary and each piece is located (section 7.6).

Manual: chapter 9 (How CamClip Works: The Arrangement).

## 6. Inside the arrangement

### 6.1 The exact kernel

Noding decides every topological question with the eleven predicates X1 to X11 of
`src/arr/exact.h`: among them the common points of two curves, the correct rounding of a
coordinate, distance comparisons against the fixed radii of noding, the angular order of edges
at a vertex, the crossings of a vertical ray, and the "within a distance of a segment" test of
the output.

Every input of the kernel is a double; every constant is an integer times a power of two. A
curve is `W|X|^2 + G.X + K`, and a point has coordinates of the form `(p + q sqrt(D)) / d`,
with all of `W, G, K, p, q, D, d` polynomials with integer coefficients in the inputs. No
formula divides. Every decision is therefore the sign of a polynomial, or of an element with
one or two square roots, which reduces to signs of polynomials.

Each sign is taken in up to three stages, each answering only when its error bound proves the
sign:

1. doubles, with an a-priori error bound;
2. extended precision (`long double` where the platform has more bits than a double), with a
   running error bound whose constants are derived from the type at compile time;
3. exact integers of any length times powers of two.

The answer never depends on which stage gave it. The tests run each family of predicates with
each stage alone and with all of them, and require identical answers.

A coordinate of an exact point is rounded to the nearest double (ties to even) by `xRound`, so
a computed vertex is the correctly rounded value of the true point.

### 6.2 Noding

Noding turns the input paths into edges whose drawings are planar. It runs once, in a fixed
order; no step is repeated and no vertex moves after it is made. Its constants are fixed
multiples of `eps`: the weld radius `eps / 2`, the cell radius `11 eps / 16`, the strut reach
`3 eps / 2`, the move radius `4 eps`.

1. **Input.** Check the domain, compute `eps` and the frame, normalise every path, record the
   original points.
2. **Input weld.** Distinct input points within `eps / 2` become one vertex.
3. **Struts.** Short connecting segments are added where an input point lies within
   `3 eps / 2` of another input point or segment. They carry no winding; they give
   near-coincident inputs a common skeleton to merge onto.
4. **Curve classes and pieces.** Segments on the same exact curve form one class. Each curve is
   cut into x-monotone pieces at its x-extremes, which become vertices.
5. **Crossings.** Candidate pairs come from a packed Hilbert R-tree (all pairs below 48
   pieces). Every common point of two pieces is computed exactly, rounded correctly, and
   welded.
6. **Cells.** Each vertex gets a weight (an integer times `eps^2 * 2^-96`); the weights make the
   power cells of the vertices, and exact ties on cell borders are broken by the weights.
7. **Walks.** Each piece is followed through the cells it visits. Consecutive visits make an
   edge, with exact joints where the piece enters and leaves a cell.
8. **Owner moves.** An input segment within reach of a chain of lower-rank segments that have
   not moved rides on their edges instead of making its own. This merges near-coincident copies
   (an offset that runs along a wall, two arcs of nearly the same circle) within `3 eps / 2`.
9. **Clean-up.** Edges that carry no winding and no open path are removed.

Noding hands over an arrangement with a twelve-item contract, K1 to K12, each proven and each
checked by the tests. The main items: drawings of two edges meet only at a common end vertex
(K1, planarity); at each vertex the edges leave in strictly different directions (K5); every
vertex is at least `eps / 4` from every edge that does not end at it (K6); at each point farther
than `4 eps` from the input, the winding number of the edges equals that of the input (K9); the
output is a function of the input doubles alone, and scales exactly (K12).

Noding has no loop, no repair and no fallback. Its status is `Ok` or `InvalidInput`.

Why cells and weights instead of "snap to a grid" or "weld within a margin": welding by a
margin chains (point A welds to B, B to C, C has moved far from A), and snapping to a grid can
make curves cross that did not cross before. A vertex that owns a cell, with ties broken by
exact weights, gives each curve one exact path through the vertices it passes near, and the
proofs of planarity follow from that.

Most questions of steps 6 and 7 have an answer that a few `long double` operations prove, and
noding takes these shortcuts before it asks the kernel. Each one answers only where a stated
error bound proves the answer, and otherwise abstains, so the arrangement is the same, bit for
bit, with the shortcuts on and off:

- **A clear cell.** A vertex whose near vertices are all farther than `2 rho` (the cell radius)
  has no bisector root inside its disc, so its cell is the disc there. A piece whose ends lie in
  two such cells has a walk of two runs, and a line piece in such a cell has one run (or none),
  both found from the distances of its ends and of the line. The ends of an arc piece may be the
  x-extremes of its circle, known within a bound that each test adds to its margin.
- **Orders by coordinates.** Two runs of vertices whose key coordinates are more than `2 rho`
  apart are ordered by the vertices; the direction of a piece is decided once per piece; and the
  grouping of breakpoints reuses the answers of the sort.
- **Identities of the order along a piece.** An extreme of the piece's own circle against a
  point of that circle is ordered by signs that do not cancel; two meets of one curve with the
  same bisector, given in either order of its vertices, are the same point. The premises come
  from the descriptions of the points.
- **Two arcs that leave a common end apart** meet only there: the angle between their
  directions exceeds their half sweeps, or the bounds by the second common point of their
  circles (any sweeps for tangent circles).

The test `t_cell_shortcuts` compares every vertex, walk, edge, owner and the rotation system with
the shortcuts on and off; `t_shared_end` and `t_exact_kernel` compare the other shortcuts with
the exact kernel.

### 6.3 Faces and labels

The **fan** of a vertex is the order of the edges around it, sorted by the exact angular
predicate on their joints. The fans give the faces directly ("next edge clockwise at the
head"). No probe point and no pseudo-angle is used.

Labels come from exact integer sums:

- **Ray sum.** The winding number below a vertex is the sum of `+/- dw` over the edges that
  pass below it, with a half-open rule on x, decided by the exact kernel.
- **Propagation** (the primary labeller). The ray sum at the least vertex of each component
  labels one face; crossing an edge from its right to its left adds its `dw`.
- **Ray sums everywhere** (the second labeller). Every vertex labels its own lower face by its
  own ray sum.

### 6.4 The checks

These checks run in every operation, in release builds:

| Check | Test | Finds |
|---|---|---|
| C1 | contact residual of the clip kernel | a crossing formula outside its accuracy |
| C2 | every edge: `wind(left) = wind(right) + dw` in each channel | an inconsistent label or rotation |
| C3 | the ray sums below and above the least vertex of a component agree | a wrong reference value |
| C4 | Euler's formula for each component | a rotation system that is not planar |
| C5 | every traced loop closes; depth parity matches the sign of the area; no two loops cross or are equal; the exact I1 check of the output passes | an inconsistent selection; output segments that cross |
| C6, C7, C8 | offsets only (section 7.2) | a doubtful face; a clear face with the wrong winding; a result edge too close to the source |

By the noding theorems, C2 to C4 never fire on what noding hands over; they exist to turn a
defect into a detected failure.

### 6.5 Reading a result

Extraction (`src/arr/extract.cpp`) turns a face selection into a `Region`:

1. **Loops.** The boundary darts (selected face on the left, unselected on the right) are
   chained at each vertex by the fan. A loop that comes back to a vertex it passed is cut
   there, so every loop is simple.
2. **Runs.** Consecutive edges that carry the same input segment in the same direction become
   one output segment again, undoing the cuts that noding made.
3. **Geometry.** A vertex that is an input point gets its input coordinates. A run that is a
   whole input segment gets its input bulge (G15). Any other arc is written from its exact
   joints and checked exactly to lie within `3 eps / 2` of its input segment; if it does not,
   it is split until it does.
4. **Short chords.** Written vertices closer than `eps / 2` (which can happen after the one
   rounding back to the caller's coordinates) are welded.
5. **Slivers.** A loop with `|area| <= eps * length` is dropped unless a kept loop lies inside
   it. This is the only place where anything small is removed.
6. **I1, exactly.** Every pair of output segments whose boxes meet is tested with the exact
   kernel on the stored doubles. A pair that meets badly is repaired by choosing chords near
   their common vertex, cutting off the tip of a thin spike, or joining two loops at a horn,
   each choice accepted only if the exact check of the whole output passes. If no repair
   passes, C5 fires. So a region with status `Ok` or `Repaired` holds I1 by an exact check,
   not by an argument.
   Pairs that a line separates, or whose circles do not meet, by a margin far above the rounding, and
   pairs with the same two ends (one segment, or two that meet there only) need no exact arithmetic.
7. **Tree.** `nest` builds the containment tree, and C5 checks it.

Manual: chapter 9.

## 7. The operations

### 7.1 `makeRegion` and booleans

`makeRegion(paths, fillRule)` puts the loops into one channel and keeps the faces the fill rule
selects (`NonZero`, `EvenOdd`, `Positive`, `Negative`). The booleans (`unite`, `subtract`,
`intersect`, `exclusiveOr`) put each operand in its own channel and select by the set
operation on the two winding numbers. `unite` of a list, `intersectionArea` and `overlaps` use
the same machine.

A **fast path** keeps parts of the operands out of the arrangement. A top-level subtree (an
outer loop with everything nested in it) whose box, grown by `4 eps`, meets no box of another
operand's entering subtrees is copied into the result or dropped, as the operation says: copied
for a union, an xor and the subject of a difference; dropped for an intersection and the clip of
a difference. Such a subtree is far enough from everything else that its membership, I1 and its
place in the tree follow without computing; `src/boolean/fastpath.h` gives the argument.

Where boxes meet but no segment of an operand comes within `8 eps` of a segment of another (a
band between two offsets, an island in a hole), no arrangement is made at all: each loop lies
wholly inside or outside every other operand, so it is kept or dropped by the selection on its two
sides, and the kept loops are nested again. The result is the same, bit for bit, as the
arrangement's; `src/boolean/fastpath.h` gives the argument and `t_separated` compares the two.

In a difference the same holds loop by loop. A loop of the subject that comes within `32 eps`
neither of the box of the clip nor of a loop that enters stays out, so a cut in a plate with a
thousand holes costs the holes beside the cut. Where the plate's own outline stays out, a rectangle
round the cut stands in for it. `src/boolean/localcut.h` gives the rules and the argument; the test
`t_localcut` compares each result with that of the whole difference.

A loop that the clip cuts is itself long in most stocks. Where enough of it is out of reach, the
difference is made in a **window**: a rectangle round the clip, into which go the stretches of the
subject inside it, closed along its sides. The sides are taken out of the result again and the
stretches joined to the subject's own segments outside, bit for bit. So the arrangement costs what
lies beside the cut, not the length of the outline. The argument (`src/boolean/windowcut.h`) rests on
checks of the result: the sides must come back as they went in, and the few segments that cross them
pass the exact I1 test against everything that they could meet. Where a check fails, the difference
is made without the window.

Guarantee G3: each point of a result boundary is within `4 eps` of an input curve, and a point
farther than `4 eps` from all input curves is inside the result exactly when the fill rule and
the operation say so.

### 7.2 Round offsets

**Definition.** For a region `R` and a distance `d`, build on the outside of `R` a *strip* for
each boundary segment (a rectangle for a line, an annular sector for an arc) and a *sector* of
radius `d` at each convex vertex. Their union `U` gives `grow(R, d) = R ∪ U`, the Minkowski sum
with a disc of radius `d`; the same on the inside gives `shrink(R, d) = R \ U'`. Every piece of
that boundary is a line or an arc: the offset of an arc is an arc on the same centre, and a join
is an arc about the source vertex.

**Distance used.** With `safeSide` (the default), the operation uses `d = |delta| + 4 eps`. The
bias is the position budget of the kernel, added by the library so the caller never has to. The
result is then never closer to the source than `|delta|` (G4) and at most `|delta| + 6 eps`
farther (G5).

**Method.** A point is *clear* if it is outside `R` and farther than `d` from it (for a shrink,
exchange inside and outside); every other point is *covered*. The border between the two lies on
the raw offset pieces, so every face of an arrangement that contains those pieces is entirely
clear or entirely covered. The operation:

1. **Raw curve.** Walks each loop and makes the raw pieces: an offset piece per segment, a join
   arc per convex vertex, a trim or a connecting chord at each concave vertex. At a convex vertex
   whose turn is so small that the join's sagitta is at most `eps / 16`, the two pieces meet in one
   point and there is no join: a join that flat would become a line with a corner at each end, and
   the pieces would double with every offset of an offset. A run of line
   trims keeps a stack, so a densely flattened arc offset by about its radius does not become a
   pencil of near-concurrent chords.
2. **Covered runs.** A run of raw pieces that lies within `d - eps` of the source is covered on
   both sides and is shortened to a detour or one chord. This keeps dense outlines near linear.
3. **Arrangement.** The raw pieces go through noding and labelling in one channel.
4. **Votes.** An offset piece or join covers the side its source lies on. A side no piece
   covers asks one distance query at the middle of the edge. A face is clear if it has a clear
   vote, no covered vote (C6), and the winding number of the source (C7).
5. **Result.** A grow keeps the faces that are not clear; a shrink keeps the clear faces.
6. **Distance check** (C8). The result edges are measured against the source, independently
   of the votes (sampled by default, exact with `OffsetCheck::Exact`). An edge closer than the
   limit makes its clear face covered.
   Each source segment is prepared once (direction and length, or centre, radius and end directions),
   and a question is answered from that where the distance is not close to the limit; the full
   distance function decides the others.

Covered is the safe side: a grown region can only become larger, a shrunk region smaller. A face
that fails C6 to C8 is made covered and counted, and the status becomes `Repaired`.

Consequences of the method, with no special case for any of them:

- **An over-shrink is empty** (G8): no piece of an over-shrunk loop is clear.
- **Holes and islands** all go into one arrangement: a hole that closes, two loops that merge,
  a neck that pinches off are ordinary faces.
- **No spike at concave vertices**, so dense polylines cost time near linear in their size, and
  no thinning pass is needed.
- **Tags**: each result segment is the offset of one source segment or the join at one source
  vertex.

**Miter and square joins** take the round result and add (grow) or remove (shrink) one corner
polygon per convex vertex. **Ladders** (`offsetRings`) compute each ring from the region, not
from the ring before, so the error does not grow ring by ring. `isThickerThan`, `erodedArea`
and `sourceCoverage` are built on the same offset.

### 7.3 Open paths

`offsetOpen(path, halfWidth)` is the band around an open path: the raw pieces of both sides,
joined by half-turn caps, through the same votes. `offsetSide(path, delta)` is the offset of one
side of an open profile; it removes the self-intersections of the whole chain and lists the
segments too small to follow in `SideOffset::dropped`.

### 7.4 Sweeps

`sweep(shape, path)` is the area a region covers while its origin moves along a path without
turning: the Minkowski sum of the shape and the path. It is the shape at the start of the path
plus one *patch* for each pair of a shape segment and a path segment (the set of sums of a point
of each). Only the front-facing parts of each patch are needed: a point the shape leaves can only
be left through a boundary point whose outward normal points along the motion. Each patch is cut
where the two tangents are parallel, so each kept part is a simple, positively oriented piece
bounded by translated copies of the two segments and by envelope arcs of radius `rs + rg` or
`|rs - rg|`. Shared copies are split identically, so they match bit for bit. A segment that is
there once in each direction adds nothing to any winding number, so such pairs are taken out
(`cancelSharedSides`) and the rest joined into closed loops again. These go into one channel and
the faces with winding number at least 1 are kept.

A circular shape (a lathe nose, a round tool) takes a shortcut: the sweep is the band of the
path at the circle's radius, with the tags changed to the kinds of a sweep.

### 7.5 Queries

- `locate(region, p, tol)` gives `Inside`, `Outside` or `OnBoundary`: `OnBoundary` exactly when
  the distance to the boundary is at most `tol`, otherwise the exact winding answer (G10). It
  works in doubles everywhere in the domain and answers for the whole region, not one ring.
- A `Locator` builds a box tree of a region once for many queries: `locate`, `nearest`,
  `within`, `avoids`, `pathsWithin`.
- `nest` builds the containment tree of loose loops. Each decision uses a witness point farther
  than `tol` from the other loop, so it is exact where a vote of sample points can be wrong.
- `area`, `length`, `bounds`, `windingNumber` and the distance functions work on true arcs:
  bounds include the arc extremes, and the area of a loop adds the exact segment term of each
  arc (G11).

### 7.6 Clipping open paths

`clipOpen(paths, region)` cuts open paths at the region's boundary and gives each piece a side
(`Inside`, `Outside`, `Boundary`), without an arrangement:

1. Each path segment is paired with the region segments near it (box tree), and the contact
   kernel gives the crossings, touches and overlaps as cut positions.
2. Cuts within `eps / 2` of a path vertex or of each other are merged.
3. Each stretch between cuts gets its side from a *witness*: the first of its middle and dyadic
   points that is farther than `eps` from the boundary, located exactly. A stretch with no
   witness goes to a cover test against the bands around the region segments. A short run of
   stretches that stay within `2 eps` of the boundary stands for one meeting point.

Between two contacts a path does not cross the boundary, so one point farther than `eps` from it
decides the whole stretch. `levelIntervalsX/Y` (the intervals of a line inside a region) and
`boundsInWindow` (the box of a region inside a window, without building the intersection) answer
the questions lathe and mill programs ask most often.

### 7.7 Polylines

- `flatten` gives chords within `chordTol` of each arc, on the side asked. The chord count uses
  the arcsine form, which keeps its accuracy where the usual arccosine form loses it.
- `fitArcs` fits lines and arcs to a point sequence within a tolerance.
- `simplify` removes vertices of a path within a tolerance; for a region it can be held to one
  side.
- `tidy` removes flat arcs and short segments, as a drawing importer needs.

Manual: chapters 5 (Measure, Flatten, and Query), 6 (Open Paths against a Region), 7 (Booleans,
Offsets, and Sweeps).

## 8. When something goes wrong

The **driver** (`src/arr/driver.cpp`) is the only place that knows about retries. When checks
C2 to C5 fail, the operation is repeated in a fixed order:

| Attempt | Noding | Labelling | Why it is a different try |
|---|---|---|---|
| 0 | at `eps` | propagation | |
| 1 | reused | ray sum at each vertex | uses no propagation |
| 2 | at `16 eps` | propagation | welds and merges what was near at `eps` |
| 3 | reused | ray sum at each vertex | |

`Report::attempt` records how far it went. If attempt 3 fails, the operation returns its **safe
result** with `Status::Fallback`. Each safe result is chosen so that using it without reading
the status does no harm:

| Operation | Safe result | Why it is safe |
|---|---|---|
| booleans on regions | the first operand, unchanged | a stock that a cut failed to reduce keeps its material |
| `unite` of a list | the union of the leading regions that could be united | nothing already merged is lost |
| `makeRegion` | empty | an empty material region makes no tool path |
| `offset` (shrink), `offsetRings`, `offsetSide` | empty | no path is cut; the material stays, visibly |
| `offset` (grow), `offsetOpen` | the source box grown by `d`, round corners | a superset: as a keep-out it forbids more, as a tool path it stays farther away |
| `sweep` | the path box grown by the shape radius | a superset of the swept area |
| `intersectionArea`, `overlaps` | the smaller area; `true` | reports a collision rather than hiding one |

A result with `Ok` or `Repaired` holds all the guarantees in the reported `eps`. A `Fallback`
result holds only G1, G2 and G12. A program that must not use a fallback tests
`region.status()`.

Manual: chapter 4 (The Status of a Result), chapter 7 (What All the Region Operations Share).

## 9. The guarantees

Each guarantee holds for input inside the domain, in the `eps` the operation used:

| No. | Guarantee | Bound |
|---|---|---|
| G1 | each result loop is closed: neighbouring segments share one stored point | exact |
| G2 | both ends of an output arc are at the same distance from its centre | 2 ulp(r) + 4 ulp(x) |
| G3 | booleans, `makeRegion`, `clipOpen`, `sweep`: result boundaries lie near the input, and membership is exact away from it | 4 eps |
| G4 | offset with `safeSide`: never closer to the source than asked | >= abs(delta) |
| G5 | offset with `safeSide`: never farther than the bound | abs(delta) + 6 eps |
| G6 | offset as sets, against the exact grow and shrink, up to slivers | as stated in the manual |
| G7 | the offset of an arc is an arc on the same centre; a join is an arc about the vertex | 1.5 eps |
| G8 | an offset that must be empty is empty | exact |
| G9 | identities such as "a slot passes a tool only if wider than 2 abs(delta) + 8 eps" | as stated |
| G10 | `locate`: `OnBoundary` exactly within `tol`, otherwise the exact winding answer | under eps / 16 |
| G11 | `area`, `length`, `bounds` | 1e-13 relative; 8 ulp |
| G12 | no result loop has `abs(area) <= eps * length` unless a loop lies inside it | exact |
| G13 | `flatten`, `fitArcs`, `simplify`, `tidy` stay within the caller's tolerance | as given |
| G14 | same input, same output bit for bit; scaling by a power of two scales exactly | exact |
| G15 | input points and whole input segments come out bit for bit | exact |
| G16 | `Ok` and `Repaired` hold G1 to G15; `Fallback` holds G1, G2, G12 | — |

Manual: chapter 4 (The Guarantees), with measured worst cases.

## 10. How the guarantees are checked

The tests are built to find wrong answers, not to confirm expected ones:

- **Exact oracles.** An independent exact arithmetic (rationals with square roots, in
  `tests/unit/planarity_oracle.h`) shares no code with the library's kernel. It checks the
  kernel's predicates, the planarity of noding, and the output of regions.
- **Property checks** (P1 to P27, B, L, O, Q, T families) measure each guarantee on random and
  constructed inputs: distances by brute force, membership against an exact winding number,
  invariants of every region returned.
- **A degenerate catalogue**: coincident and nearly coincident arcs, tangencies, pencils of
  near-concurrent lines, slivers, far-from-origin copies, extreme scales. Each must finish at
  attempt 0.
- **Differential tests** against Clipper2 2.0.1 where both libraries answer the same question,
  with the comparison allowing for Clipper2's grid and chords. Clipper2 is a test oracle only;
  no Clipper2 code is in the library.
- **Fuzzing** with a fixed seed, and a long suite that runs on several platforms.
- **A public benchmark** (`tools/bench_workload.cpp`) of generated sweeps, booleans, offsets,
  ladders and pencils, which fails on a wrong result and gives a digest of every result, so two
  builds can be compared bit for bit as well as for time (the manual's chapter Guarantees,
  chapter 12).
- **Captured cases**: any random case that needs a retry is written out as a `.ccl` file and
  replayed by the default suite.
- **The guarantee report** (`docs/guarantees.md`) lists every numbered check of one run of the
  default suite: its bound, the measured worst case, and the fraction of the bound used. That run
  includes Clipper2 and the optional sample drawings (bird1, bird2, Breakme), which are not
  distributed with CamClip. A clean clone runs 91 tests; the differential tests and the checks
  and timings of the sample drawings run only when that optional data is set up.

The default suite passes on Windows x86-64 MinGW-w64 GCC 13.1, Windows x86-64 MSVC 2022, Linux
x86-64 glibc GCC 15.3 and GCC 11.4, Alpine Linux x86-64 musl GCC 13.2, Linux ARM64 GCC 13.3 and
macOS ARM64 Apple Clang 21.

Manual: the chapter Guarantees (chapter 12), and the chapter Platforms (chapter 11).

## 11. Limits

The manual's section "Limits and Open Items" lists each open item with its evidence. The main
ones:

- **Speed.** Correctness comes first. Several timing targets are not met: one sweep move takes
  about 0.3 to 18 ms, a pocket ladder of 14 rings about 7 ms, and a closed pencil of 1,000
  lines meeting within `eps` takes minutes. `makeRegion` and noding of an ordinary drawing
  meet their targets.
- **Miter and square joins** are several times slower than round joins.
- **Three or more circles tangent at one point** with radii a few `eps` apart: attempt 0 is
  proven for part of that family only, so read the status of such results.
- **`simplify` of a region** holds its tolerance in one direction only.
- Not in scope: Voronoi or medial-axis offsets, splines and ellipses as segment types (fit them
  with `fitArcs`, or the experimental `fitCurve`; the experimental `medial.h` gives the medial axis), exact coordinates of results, threads inside an operation, butt and square
  ends on open paths.

## 12. The 3D geometry

The 3D headers are opt-in: `camclip/camclip.h` does not include them, and `camclip/camclip3d.h`
includes the planar API and the four 3D headers. The planar API is unchanged. The contracts,
with every bound, its reasoning and its measured worst case (V1 to V28), are in
[`geometry3d.md`](geometry3d.md); this section gives the design.

- **Frames and transforms** (`geometry3.h`). A `Frame3` is an origin and three orthonormal
  right-handed axes derived once from the caller's doubles. The planar operations work in a
  frame's local `(x, y)`; `lift` and `project` carry points between local and world coordinates.
  Predicates on caller doubles (the side of a plane, parallel and coincident planes, handedness)
  are exact, as the planar kernel is.
- **One result type.** Every 3D call that can refuse its input returns a `Result3<T>`: a status
  (`Ok`, `Repaired`, `Unsupported`, `InvalidInput`, `NumericFailure`, `ResourceLimit`), a reason,
  the tolerances used, the failing segment, slab or operation, and every planar `Report` of the
  work. A value is present only with `Ok` or `Repaired`. A planar `Fallback` inside a 3D call is
  refused before its geometry is used: a safe planar substitute (a box in place of a sweep)
  could remove stock that the cutter never reached.
- **One tolerance per call.** The rule of the planar API (section 4.1) on the 3D box of the work,
  or on the XY box for a solid or a cut (levels do not enter).
- **Paths** (`path3.h`). A segment is a line, a circular arc or a constant-pitch helix about one
  axis of its path's frame, stored as its ends, centre, radius point, direction and an integer
  count of whole turns. The exact curve of those doubles is the reference of every bound. Turns
  are explicit: equal end points never imply a full circle. Splits share their point bit for
  bit, and `join` of the pieces gives the original back bit for bit.
- **Layered solids** (`layered_solid.h`). A solid is a sorted list of half-open slabs
  `[zLow, zHigh)`, each a planar region, in one frame. Levels are stored doubles compared
  exactly: no midpoint, no rounding, no merging of near levels. A boolean works on the common
  refinement of the two level lists, one planar boolean per interval where both operands have
  material; everything else is decided without a planar call. Results are built whole and
  published only when every slab passes (the strong guarantee).
- **Cuts** (`sweep3.h`). The solid knows no tool: `removePrism` subtracts a planar footprint
  over a level range. The cutter layer gives the removal volume of a vertical flat-ended cutter
  along a move: the planar sweep of its disc along the projected centreline, over the levels
  from its tip to its tip plus its cutting length. Only moves at one level, arcs about the axis
  and plunges are removal volumes; a ramp, a helix with rise or another profile is refused,
  never flattened. A move cuts only when the caller flags it.
- **Bounds where the arithmetic is inexact.** Every planar result lies within `4 eps` of its
  input curves (G3), so a chain of `m` operations stays within `4 m eps` of the exact curves and
  an area differs from the exact one by at most the area of that tube, `2 rho P + pi rho^2 C`.
  A cut adds `9 eps` per cutting move. Volumes are exact sums of the stored areas times the
  thicknesses, rounded once.

Manual: Part IV, 3D Geometry for Tool Paths and Stock (chapters 13 to 18).

## 13. Where the code is

| Directory | Content |
|---|---|
| `include/camclip/` | the public headers; `camclip.h` includes the planar ones, `camclip3d.h` the 3D ones too |
| `src/core/` | paths, regions, the domain, options, transforms, the floating-point environment |
| `src/geom/` | supporting curves, arc formulas, distances between primitives, exact boxes |
| `src/kernel/` | the contact kernel of the clip |
| `src/index/` | the packed Hilbert R-tree |
| `src/arr/` | the arrangement: exact kernel, noding, rotation, faces, labels, extraction, driver |
| `src/boolean/` | `makeRegion`, the booleans and their fast path |
| `src/offset/`, `src/openoffset/` | offsets of regions and of open paths |
| `src/sweep/` | sweeps and their patches |
| `src/clip/` | clipping of open paths, level intervals, windows |
| `src/query/`, `src/measure/` | point location, the `Locator`, nearest points, nesting, measures |
| `src/polyline/` | flatten, fit, simplify, tidy |
| `src/geometry3/` | frames, transforms, exact 3D predicates, the 3D result and tolerances, nested reports |
| `src/path3/` | 3D segments and paths: evaluation, split and join, bounds, contacts, planar paths |
| `src/layered/` | layered solids: building, queries, volumes, booleans |
| `src/sweep3/` | `removePrism`, removal volumes of a cutter, `cutStock` |
| `tests/`, `tools/` | the test suites, oracles, benchmarks and the guarantee report |

Manual: chapter 2 (Building and Integrating), appendix A (API Reference).
