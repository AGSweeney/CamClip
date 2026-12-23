# Roadmap

CamClip 1.4.1 is complete in function: every operation of the planar API is built, the opt-in 3D
geometry (`camclip/camclip3d.h`) provides frames, 3D paths, layered solids and cutter sweeps, and
every correctness check of the default suite passes. What remains is mostly speed, wider testing,
and reproducible public numbers. The manual's table of open items (chapter 1) gives each item
with its evidence; this page is the short version. Nothing here changes the frozen planar API.

## Speed

Most timing targets of the manual are not met. Each time below is from one core and names the
machine it came from; the times are indicative, not gated. The manual's table of timing targets
(chapter 1) and the public benchmark in the chapter Guarantees (chapter 12) list every workload.

- **Offsets of dense drawings.** `makeRegion` of an 18,684-segment drawing with an outside and
  an inside 3 mm offset takes 286 ms on an Intel Xeon W-2255 (Linux x86-64 GCC 15,
  Release): within the requirement of 300 ms, against a target of 150 ms. One 3 mm offset
  of the dense drawing of the public benchmark (16,000 vertices, many features under 3 mm)
  takes about 4 s there; its jitter leaves few stretches clean enough to go into the
  arrangement as chords.
- **Sweeps.** A line move of a convex lathe insert takes 0.007 to 0.015 ms on the Xeon W-2255
  and meets the target of 0.03 ms; an arc move takes 0.14 to 1.1 ms. The subtract and area steps that
  follow take 0.30 to 0.51 ms and 0.004 to 0.13 ms, against 0.15 and 0.1 ms. The cost is the
  fixed cost of a region operation on a few dozen segments; a direct path for small input is a
  candidate.
- **Long toolpaths.** The sweep of a whole toolpath is slow: on the Xeon W-2255 the round tool
  along 1,000 moves takes 0.27 to 0.36 s, and the insert along 100 moves 0.02 to 0.13 s.
- **Pocket ladders.** `offsetRings` computes every ring from the region itself: on the Xeon
  W-2255 14 rings take 6.4 ms (target 3 ms), and a 29-ring pocket of a large drawing 1.7 s
  (target 1 s). An incremental ladder is the planned optimisation.
- **Pencil noding.** `makeRegion` of a closed pencil of 1,000 lines meeting within `eps` takes
  323 s on an AMD EPYC 4124P, against a target of 2 s for its noding.
- **Miter and square joins.** On the two sample drawings they take 6.5 to 13.7 times as long as round joins; building the
  corners into the raw offset curve would remove the corner booleans.
- **A chain-level bypass in booleans.** Differences leave out the contours and stretches that the cut does not come
  near; unions and intersections do not yet.

## Testing and platforms

- **The guarantee report and the timing targets from a clean clone.** The public benchmark
  workload (`bench_workload`) runs from a clean clone, but the timing targets of the manual and
  part of the guarantee report use the large sample drawings, which are not distributed.
- **A head-to-head benchmark of booleans and offsets against Clipper2.**
- **The long suite on Windows and on every platform.** All 582 long tests, the F8 gate among
  them, pass on version 1.4.1, each on one of five platforms; none runs on Windows.
- **Wider fuzzing**: scales outside 1 mm to 1 m, and brute-force checks of each interval and cut
  point.
- **Proofs** for the cases that are measured but not proven: three or more arcs tangent at one
  point with near-equal radii, and the success of the output repairs.

## 3D geometry

The contracts and measured guarantees are in `docs/geometry3d.md`; the benchmark is
`tools/bench3d` (the manual's chapter 3D Geometry, chapter 13).

- **Many levels made by cutting.** `n` cuts at `n` distinct depths each meet every slab above
  their tip: 100 and 300 levels take 1.5 and 13.5 s on one core of an Intel Core i9-14900T.
- **Sloped floors, ramps and helices with rise, ball, bull-nose and drill profiles, tilted
  axes.** `cutStock` refuses them (`Unsupported`): a slab model cannot hold a sloped floor exactly. The experimental
  `camclip/experimental/ramp3.h` bounds ramps, helices and these profiles from both sides; a written derivation
  of its margins must come before it can be supported. Tilted axes are not planned yet.
- **Accuracy of the Microsoft runtime.** The 3D tests pass with MSVC 2022 (`/W4 /WX`), and
  `t_path3` measures the accuracy that the 3D bounds assume of `sin`, `cos` and `sqrt` (A1 to
  A3) there; that runtime documents no bound of its own.
- **Sanitizers over the long parts and with Clang.** AddressSanitizer and
  UndefinedBehaviorSanitizer cover, with GCC, the default 3D tests and the main planar unit
  tests.

## Sketches

- **Faces of a loose sketch.** The experimental `sketchFaces` (`docs/sketch.md`) gives every
  closed area of a sketch of crossing strokes, with a snap distance for gaps, and the edits
  `trimStroke` and `extendStroke`. Open: a snap that extends strokes along their own direction
  (`extendStroke` does it one stroke at a time).

## Fitting and simplification

- `fitArcs` tries only the arc through the first, middle and last point of a stretch; a better
  search would fit more arcs, and a tangent-continuous (biarc) mode is a candidate.
- A one-sided `simplify` thins little on convex stretches, and arcs are not merged across the
  start of a closed path.
- The one-sided bound for regions (G13) holds in one direction only.

## Not planned for version 1

Voronoi or medial-axis offsets, splines and ellipses as segment types (fit them with `fitArcs`, or the
experimental `fitCurve`; the experimental `medial.h` gives the medial axis),
exact arithmetic for result coordinates, threads inside an operation, butt and square ends on
open paths, bevel joins, and triangulation.
