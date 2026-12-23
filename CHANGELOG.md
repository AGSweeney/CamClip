# Changelog

All notable changes to CamClip are listed here. Versions follow
[Semantic Versioning](https://semver.org/).

## 1.4.1

Faster offsets of dense drawings and a cheaper nesting check, with the same results, bit for
bit.

### Speed

- An offset puts each clean stretch of its raw curve into the arrangement as one chord (long
  elements that turn little, with nothing else near them) and writes the stretch's own elements
  back at extraction. The attempt with chords is kept only where nothing irregular happens in it;
  otherwise the offset is made again without them. The results are the same, bit for bit (test
  `t_offset` O25). On bird1 at 3 mm, chords stand for about 60% of the raw elements, and an
  offset takes 106 to 119 ms instead of 152 to 166 ms on one core of an Intel Xeon W-2255;
  `makeRegion` of bird1 with an outside and an inside 3 mm offset takes 286 ms instead of 386 ms
  (`bench 3 0 targets`), within the requirement of 300 ms.
- The nesting check of every region operation's output (C5) reuses the segment table's tree for
  a loop whose pieces are its segments, and computes the exact areas that order the loops only
  where bounds in doubles do not decide the order. The results are the same, bit for bit. On one
  core of an Intel Xeon W-2255 the check of bird1 and its 3 mm offsets takes 17.7 ms instead of
  24.6 ms.

## 1.4.0

An experimental header for the faces of a loose sketch, with trim and extend; faster noding,
offsets and sweeps with the same results, bit for bit, except where stated.

### Experimental

- `camclip/experimental/sketch.h`: `sketchFaces`, every bounded face of a loose sketch of crossing
  lines and arcs (strokes in any order and direction, with dangling ends and overshoots), each a
  region of one outer loop and its holes, and the free ends of the strokes; `faceAt`, the face
  that holds a point. `SketchOptions::snap` closes gaps up to a distance with lines from the free
  ends (returned in `closures`). The faces are extracted in time linear in the sketch (a grid of
  6,241 faces in 71 ms on one core of an Intel Xeon W-2255). `trimStroke` removes the stretch of a
  stroke between its cuts on either side of a picked point; `extendStroke` grows a stroke's end
  along its line or circle to the first stroke it meets. Test `t_sketch`; design note
  `docs/sketch.md`.

### Fixed

- `src/arr/exact.cpp` builds again with MSVC under `/W4 /WX` (a test on a constant).

### Speed

- `sweep` of a shape of one convex loop along one line builds the convex hull of the shape at the
  two ends directly, without the arrangement (test `t_sweep` SW13). On one core of an Intel Xeon
  W-2255 an 8-segment insert along a line takes 0.007 ms instead of 0.060, its 60-edge polygon
  0.015 ms instead of 0.168. The vertices of such a sweep are points of the shape plus the ends of
  the line; they can differ in their last bits from those of the arrangement.
- Noding decides more cases without exact arithmetic, with the same results bit for bit: a
  point and a segment that are certainly far apart need no strut test, and a computed point is
  rounded from its long-mantissa value where that value's error bound decides (x87 builds). The
  table of evaluated points of each thread grows to 4096 entries (about 1 MB). On one core of an
  Intel Xeon W-2255, an offset of 312 segments takes 12.9 ms instead of 17.3, and the 88
  workloads of `bench_workload` take 0.62 to 1.00 of their earlier times (median 0.90).
- The cells of noding take the runs of an arc piece through a vertex with no near neighbour
  from long double tests with proved error bounds, as they already did for line pieces; results
  the same bit for bit. Round offsets of arc-rich regions take about 0.75 to 0.85 of their
  earlier times (the drawing offsets at +-3 mm, `offsetRings` of the drawing, sweeps of round
  tools along arcs).
- Rounding a computed point tries the filters first and then the long-mantissa value with a
  tighter proved bound before any exact comparison, and the order of the edges about a vertex is
  decided from rays found once per edge end. Results the same bit for bit; `offsetRings` and round
  offsets of arc-rich regions about 8 % faster again.

### Tools

- `bench_workload`: a row's digest folds the Reports of one call, not of every timed repeat, so it
  no longer depends on the time of the run.

## 1.3.0

### Speed

The results are the same as those of 1.2.0, bit for bit, except where stated.

- `makeRegion` takes a segment and its exact reverse out before the noding (faces of a CAD section that
  share an edge, a loop given both ways) when the bounds of the rest are those of the input, and links
  the rest into loops again. A table of segment fingerprints decides first whether any such pair may be
  there. On such input a vertex of the result can move by about one eps, since the rest is welded
  without the pairs; the region is that of the input without the pairs (test `t_pairs`, under every fill
  rule). A meet of two curves that is shown to be a common stored end is taken as that point
  without the exact stage.
- A boolean whose operands come nowhere within 8 eps of each other (a band between two offsets, an island
  in a hole) keeps or drops each loop by the selection on its two sides and nests the kept loops again,
  without an arrangement (test `t_separated` compares the two).
- Less fixed cost per operation: two arcs on one circle are found from their ends, a single output loop
  is nested without the order and containment work, the integers of an exact box and the terms of an
  exact area are kept inline for small inputs, and the filter stages scale by powers of two without a
  library call.
- On one core of an Intel Xeon W-2255 (medians of three runs of `bench 3 0 targets`, against 1.2.0
  on the same host): the `sweep` of an 8-segment insert takes 0.060 ms along a line instead of 0.077,
  0.166 ms along an arc instead of 0.239, and its 60-edge polygon along an arc 1.98 ms instead of 2.90;
  `intersectionArea` of that sweep with a part it does not reach 0.012 ms instead of 0.240; a back-plot
  frame 2.68 ms instead of 3.00; a pocket ladder of 14 rings 9.53 ms instead of 10.65; `poolOffsets` of
  8 parts 2.50 ms instead of 4.46; bird1 as a pocket of 29 rings 2.29 s instead of 2.38. Miter and
  square offsets of bird1 and bird2 take 5.1 to 6.2 and 8.0 to 10.2 times the round offset, instead of
  6.9 to 8.3 and 10.5 to 12.9. bird1 with an outside and an inside 3 mm offset takes 398 ms instead of
  403; the same calls on bird1 with every 18th vertex (1,040 lines) take 20 ms. On an AMD EPYC
  4124P, `makeRegion` of the closed pencil of 1,000 lines takes 327 s instead of 380 to 391.

### Experimental

None of these headers is part of the supported API or included by `camclip/camclip.h`; their names
and results may change. Each has a design note in `docs` and chapter 19 of the manual (Part V).

- `camclip/experimental/medial.h`: `largestInscribedCircle`, bounded from both sides; `medialAxis` of
  a region of lines and arcs, every component checked (equal distances at the nodes, the boundary
  covered by the contacts, connected, one cycle for each hole) or `Fallback`; `sampleEdge`;
  `cornerBranches` and `edgesWithout`; `clearanceEvents` and `clearanceParts`, where a round tool fits.
  The case runner has the operations `inscribed_circle` and `medial_axis`; the example
  `examples/medial_axis` draws a graph. Tests `t_medial_disk`, `t_medial_axis`, `medial_letters`.
- `camclip/experimental/clearing.h`: `clearingPaths`, the paths of a round tool that clear a pocket at
  one depth with the engagement held to a limit, following the medial axis; both directions, a
  cusp limit on the walls, `proveEngagement`, link radius, leads, and rest machining after an earlier
  tool (`cleared`). Test `t_clearing` (six parts) checks every result with an independent meter.
- `camclip/experimental/curves.h`: `fitCurve`, rational B-splines (Bezier, DXF and STEP splines,
  NURBS) and exact ellipse arcs (`ellipseArc`) to lines and biarcs within a tolerance proved by
  Bernstein bounds, tangent continuous where the curve is, or with fewer segments (`smooth = false`);
  `splineThrough` for splines given by fit points. Test `t_curves`.

## 1.2.0

### Fixed

- `offset` of an offset no longer multiplies tiny segments. Where a convex vertex turns so little that
  its join is at most `eps / 16` from its chord, the two pieces meet in one point instead. Before,
  outlines grown many times by a small step could double their segments with every step (a region grown
  by 0.05 in a pocket passed 4,000 segments, and one offset took 26 s; now at most 1,601, and 35 ms).
  Test `t_offset` O23.

### Speed

- A difference of two regions keeps the loops of the subject that the clip does not come near out
  of the arrangement, also inside one top-level piece (`src/boolean/localcut.h`, test
  `t_localcut`). `cutStock` of 100 separate slots in one slab takes 34 ms instead of 12.8 s, of 300
  slots 0.16 s instead of 104 s.
- A difference of two regions also keeps the segments of a loop that the clip cuts out of the
  arrangement where the clip does not come near them (`src/boolean/windowcut.h`, test `t_localcut`
  L4). A cut beside 79 edges of a stock of 1,964 takes 0.68 ms instead of 5.8 ms; 1,235 moves
  subtracted one by one from a growing outline take 0.61 s instead of 3.2 s. Points that the cut
  makes can differ in their last bits from those of the arrangement of the whole outline.
- The distance check of `offset` prepares each source segment once, and the check of every output loop
  (no two segments meet but at a shared end) answers for segments that are clearly apart, or share both
  ends, without exact arithmetic. The results are the same bit for bit. Offsets of outlines of about 50 segments take
  17 % less time, intersections of such outlines 6 % (tests `t_offset` O24, `t_shared_end` E4).
- `sweep` takes the sides that two of its patches share out of the arrangement. A lathe insert of 8
  segments along a 90 degree arc takes 0.63 ms instead of 4.2 ms, along a line 0.13 ms instead of
  0.30 ms; its polygon of 60 segments 4.1 ms instead of 13.3 ms and 0.20 ms instead of 0.72 ms.
- A line and an arc that share an end are found to meet only there by the angle between them and the sweep
  of the arc, for corners of any angle, without exact arithmetic. A difference from a stock of 1,964
  short lines and arcs takes 6.4 ms instead of 36 ms; offsets of 18,688 lines take 4 to 10 % less time.
- The exact kernel decides nearly coincident arcs and lines from distances and intervals near the points of
  each decision, and keeps those points for the next passes; exact arithmetic remains for the cases
  too close to tell. The results are the same bit for bit. A pocket ladder of 14 rings takes 7.3 ms instead
  of 26.5 ms, `poolOffsets` of 8 parts 3.3 ms instead of 8.8 ms, `sweep` along an arc a third to half of
  the time (test `t_clear_decisions`).
- The search for pairs of edges whose boxes meet tests the boxes of two groups without branches:
  7 to 9 % less time for a finishing raster with a ball (`ramp3.h`).

### Experimental

- `camclip/experimental/ramp3.h` (not part of the supported API, not included by
  `camclip/camclip3d.h`): inner and outer slab bounds of the volume swept by ramps, helices with
  rise and plunges, with flat-end, ball, bull-nose and drill tools; `cutRamp` and
  `cutPathBounded` subtract only the inner bounds (the stock keeps everything the exact cut
  would keep), with width, step and volume budgets, the unresolved and uncertain volumes
  reported, and one transaction per call. `cutPathBounded` sweeps flat-end moves that follow one
  another, and level moves of the other tools, as one path in each slab, and gives the moves of
  these tools common slab levels. Line moves of these tools that follow one another at any tip levels,
  such as the rows of a finishing raster, are bounded by one loop per slab. Arcs and helices about x or y
  (vertical planes, G18 and G19) are bounded with every tool, and join these chains. The last argument
  of `cutPathBounded`, `outerBounds`, gives the union of the outer bounds. Checked by `t_ramp3` and the consumer fixtures
  `r_ramp3` (docs/geometry3d.md section 10); measured by `tools/bench_ramp3.cpp`.

## 1.1.0

The first public release.

3D geometry for spatial tool paths and prismatic stock, in opt-in headers. The planar API of
version 1 is unchanged: `camclip/camclip.h` does not include the new headers, and a program that
uses only the planar API builds and links as before. `find_package(CamClip 1.0)` finds 1.1.0.

### The library

- `camclip/geometry3.h`: points, vectors, boxes, planes, frames and rigid transforms; lifting
  and projection between a frame and the world; exact predicates on caller doubles (the side of
  a plane, parallel and coincident planes, a line against a plane, handedness); the result type
  `Result3` with a status, a reason, the tolerances used and every planar report of the work;
  `Options3`, `Limits3` and the 3D tolerances.
- `camclip/path3.h`: 3D paths of lines, circular arcs and constant-pitch helices about an axis of
  their frame, built from the previous position, the end point and the absolute centre with
  explicit turns; evaluation, tangents, length and arc-length lookup, reversal, split (at a
  parameter or a level), trim and join (bit for bit), tight bounds, rigid transforms, contacts
  with a plane (exact for lines, arcs and helices against perpendicular and parallel planes;
  bracketed, never guessed, against oblique planes), planar paths lifted into a frame and
  recovered, and opt-in tessellation.
- `camclip/layered_solid.h`: layered prismatic solids of half-open slabs on exact levels:
  building, extrusion, `sectionAt`, `sectionBelow`, `materialAbove`, `airAbove`, the volume as an
  exact sum rounded once, and the four booleans with regularised results, caps and the strong
  guarantee.
- `camclip/sweep3.h`: `removePrism` (a planar footprint over a level range, knowing no tool);
  the removal volume of a vertical flat-ended cutter along a line at one level, an arc about the
  axis with any whole turns, or a plunge; `cutStock`, which removes the moves the caller flags
  as cutting as one transaction. Ramps, helices with rise, other profiles and tilted axes are
  refused with the move's index.
- `camclip/camclip3d.h`: the planar API and the four 3D headers.

### Verification

- The guarantees V1 to V28 of [`docs/geometry3d.md`](docs/geometry3d.md), each with a numbered
  check that prints its measured worst case: unit tests and long parts for every header
  (`t_geometry3`, `t_path3`, `t_layered`, `t_sweep3`), the release fixtures and seeded random
  invariants (`r_release3`: concentric and offset cuts against closed forms, rigid motions,
  subdivision, the volume identity, monotonic removal), and the 3D benchmark `tools/bench3d`.

### Documentation and examples

- Part IV of the manual, 3D Geometry for Tool Paths and Stock (chapters 13 to 18), whose
  listings the tests `t_manual3d_*` compile and run, `docs/geometry3d.md`, and the 3D section of
  `docs/DESIGN.md`.
- Two examples: `helix_split` and `stock3d` (plain numeric moves replayed into 3D paths and cut
  from a disc of stock, with closed forms and the failure handling).

## 1.0.0-rc1

The first release candidate. The API of `include/camclip` is frozen for 1.0.

### The library

- Paths of lines and true circular arcs (bulge form, with G2/G3 centre form in and out), tags
  that follow every input segment through every operation, and regions: closed loops resolved
  by a fill rule (non-zero, even-odd, positive, negative) into a tree of outer loops, holes and
  islands.
- Booleans: union, intersection, difference, exclusive or, the union of many, the area of an
  intersection, an overlap test.
- Offsets of regions with round, miter and square joins, a gouge-safe side by default
  (`safeSide`), concentric pocket rings, a thickness test and source coverage; offsets of open
  paths with round ends, and one side of an open path.
- Sweeps: the area a tool shape covers moving along a path of lines and arcs (Minkowski sum,
  no rotation).
- Clipping of open paths against a region (inside, outside and boundary pieces with their source
  and arc-length range), raster level intervals and bounds inside a window.
- Queries (point location, winding numbers, nearest points, distances, a reusable `Locator`,
  loop nesting) and measures (area, length, exact bounds, points along a path, splitting).
- Polylines: flattening, fitting lines and arcs to polylines, simplification (also one-sided),
  tidying.
- One automatic tolerance chosen from the size of the work, a status and a `Report` with every
  result, and a documented safe fallback for each operation.
- C++17 and the standard library only; a static library with a CMake package
  (`find_package(CamClip)`) and `add_subdirectory` support.

### Verification

- Sixteen numbered guarantees (G1 to G16), each checked by the test suite with its measured
  worst case; the [guarantee report](docs/guarantees.md) lists them.
- Unit, property, replay and captured-case (`.ccl`) tests, differential tests against Clipper2
  2.0.1 (optional), and a long suite.
- Tested with GCC and Clang on x86-64 (Windows with MinGW-w64, Linux) and 64-bit ARM (macOS,
  Linux), and with MSVC (Visual Studio 2022) on x86-64 Windows.

### Documentation and examples

- The manual (`docs/manual/camclip-manual.pdf`), `docs/DESIGN.md`, and a chapter on moving a
  program from Clipper2.
- Four examples: `clip_vs_clipper2`, `fit_arcs`, `profile_lines` and `gcode_trim` (Qt 6).

### Known limits

Speed: most timing targets of the manual are not met. See
[ROADMAP.md](ROADMAP.md) and the manual's open items.
