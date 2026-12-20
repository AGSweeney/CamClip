# Changelog

All notable changes to CamClip are listed here. Versions follow
[Semantic Versioning](https://semver.org/).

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
