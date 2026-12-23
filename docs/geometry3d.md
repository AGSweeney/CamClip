# CamClip 3D geometry: contracts

CamClip has geometry for spatial tool paths and prismatic stock beside the planar library.
This page holds the contracts of that geometry: its conventions, its limits, its result type and
failure handling, its numeric model, the guarantees V1 to V28 with their measured worst cases,
which decisions are exact and which carry a stated bound, the claims not verified, the
benchmarks, the open derivations, the platforms each test passes on, and what the tests cover.

Every bound on this page is **derived**: the reasoning column of its row proves it from the
stated conventions and the library assumptions of section 4.6. Every guarantee is **verified**:
a numbered check measures it on the platforms of section 8, and the column "Verified" of its
row gives the worst observed value and a reproducing input. Nothing on this page weakens or
changes a guarantee of the planar API (G1 to G16, `docs/DESIGN.md` section 9).

## 1. Scope

In scope:

| Header (opt-in) | Contents |
|---|---|
| `camclip/geometry3.h` | `Point3`, `Vector3`, `Line3` (a finite segment), `Box3`, `Plane3`, `Frame3`, `RigidTransform3`; `dot`, `cross`, `norm`, `distance`, `unitVector`; `lift` and `project` (local to world and back), `signedDistance`; `translation3`, `rotation3`, `rigidTransform3` (a caller matrix), `compose`, `inverse`, `apply`; the exact predicates `sideOf`, `parallel`, `handedness`, `relation` (two planes; a line and a plane); `bounds3`; the 3D result type, `Options3`, `Limits3` and the 3D tolerances (`tolerance3`, `minTolerance3`, `tolerances3`) |
| `camclip/path3.h` | `Segment3` (line, circular arc, constant-pitch helix, each with a planar `Tag`) and `Path3` (one frame, open or closed); evaluation, tangent, length, arc-length lookup, reversal, split (at a parameter or a level), trim, join, tight bounds, rigid transforms, intersections with a plane, lifting a planar path into a frame and recovering it, opt-in tessellation |
| `camclip/layered_solid.h` | `Slab3` and `LayeredSolid`: sorted, disjoint, nonempty half-open slabs `[zLow, zHigh)`, each with a planar `Region` in one shared frame; `makeLayeredSolid`, `extrude`, `sectionAt`, `sectionBelow`, `materialAbove`, `airAbove`, `volume`, `boolean` (`unite`, `intersect`, `subtract`, `exclusiveOr`), `applyBoolean` (in place, strong guarantee), `equalRegions`, `storedBytes` |
| `camclip/sweep3.h` | `removePrism` (a planar footprint over `[low, high)` subtracted from a solid, in place, knowing no tool); `Cutter3` (a vertical flat-ended cutter of finite cutting length), `Removal3`, `removal` (the removal volume of one move or of a standing cutter) and `cutStock` (the caller's cutting moves of a path, at constant tip Z or along the cutter axis, removed from the stock as one transaction) |
| `camclip/camclip3d.h` | Includes `camclip/camclip.h` and the four 3D headers |

Out of scope: STEP, B-rep topology, NURBS and general solid modelling; tool selection, feeds,
strategies, machine limits, collision policy, G-code and visualisation (the application's);
non-cutting tool body and holder checks; shear, reflection and nonuniform scaling; ellipses as
a segment type; arcs whose axis is not an axis of their path's frame; sloped floors, ramps and
helices with rise as removal volumes, and drill, ball and bull profiles (a slab model cannot
represent a continuously sloped floor exactly, and any approximation there must be a proven
inner bound, never presented as an analytical solid).

### 1.1 Relation to the planar API

- The planar API (`camclip/camclip.h` and the headers it includes) is independent of the 3D
  geometry: no planar type has a 3D member, and `Status` and `Report` are those of the planar
  API, with their values and fields. The version is 1.4.1: `versionMajor` 1, `versionMinor`
  4, `versionPatch` 1, `versionPreRelease` empty, `versionString()` "1.4.1" (`t_headers`),
  CMake `project(CamClip VERSION 1.4.1)` and the package version file made from it.
- `camclip/camclip.h` does **not** include the 3D headers. A program that uses only the planar
  API sees none of the 3D names and calls none of the 3D code. A program that wants the
  3D geometry includes `camclip/camclip3d.h` (or one of the four headers).
- The 3D names live in namespace `camclip` and end in `3` (`Point3`, `Status3`, `Result3`) or are
  words of their own (`LayeredSolid`); none of them shadows a planar name.
- The CMake package keeps `SameMajorVersion` compatibility, so `find_package(CamClip 1.0)`
  finds the 1.4.1 package. The install consumer check (`config_install`) builds a planar
  consumer that includes only `camclip/camclip.h` and a second one that includes
  `camclip/camclip3d.h`, makes, projects and lifts through a frame, splits a helix at a level
  and joins the pieces back, subtracts a pocket from a prism and checks its volume, and cuts a
  slot with a flat-ended cutter (`cutStock`) and checks the volume left; both
  run.
- Each 3D header compiles alone and included twice (the header-isolation check of the build
  globs `include/`), each 3D test file under `tests/<kind>/` is its own executable and CTest
  entry, and each 3D source directory is in `CAMCLIP_MODULE_DIRS`.
- Where the planar API answers input outside its domain with an empty answer (measures,
  queries), every 3D function that can refuse its input returns a `Result3` instead, so an
  invalid request is never an empty value. This includes `tolerance3`, `minTolerance3` and
  `Frame3::toLocal`. Bare values are returned only by accessors of stored data (among them
  `Frame3::toWorld`, which copies the stored axes and origin) and by the vector arithmetic (the
  operators of `Point3` and `Vector3`, `dot`, `cross`, `norm`, `distance`): these are defined
  for all finite input, with the bounds of V4 inside the domain, and refuse nothing.
- An arc given in centre form follows the rule of the planar `Path::arcTo`: the end points are
  kept, the radius mismatch is reported, and the caller decides whether to refuse it
  (section 2.3).

### 1.2 Rules shared with the planar API

Doubles in caller units; C++17 and its standard library only; no mutable global state (working
memory may be thread-local, as in the planar library); every function re-entrant and safe to
call from several threads at once on shared `const` inputs; no exception except
`std::bad_alloc`; the same input gives the same output bit for bit on the same build
(`-ffp-contract=off`, no `-ffast-math`, SSE2 doubles on x86-64); warnings are errors on GCC,
Clang and MSVC. Results may differ between platforms in the last bits where they depend on
`std::sin`, `std::cos`, `std::tan`, `std::atan`, `std::atan2`, `std::acos` or `std::hypot`;
every bound on this page holds on every platform under the library assumptions of section 4.6,
which a numbered check measures on each platform.

### 1.3 Limits

- **Removal volumes.** Only a vertical flat-ended cutter (axis `+z` of the stock's frame,
  exactly) at one tip level along a line or an arc about `z`, or moving along its own axis (a
  plunge or a retract), is a removal volume. Ramps, helices with rise, arcs about `x` or `y`,
  ball, bull-nose and drill profiles and tilted axes are refused (`Unsupported`), never
  approximated. A layered solid cannot hold a continuously sloped floor exactly.
- **Arcs.** Arcs and helices turn about an axis of their path's frame; an arc about another
  axis needs a frame of its own. Ellipses are not a segment type. Whole turns are at most
  `2^14 - 1` per segment.
- **Transforms.** Rigid motions only: no shear, reflection or nonuniform scale.
- **One tolerance per call.** Every planar operation of a call uses the tolerance of the call's
  whole box of work (section 4.1). One large cutter, or one move or stock far from the origin,
  coarsens every footprint of the call within the bounds of V21 and V22; a cutter of radius at
  most `2 eps` is accepted with `CutterBelowTolerance` (section 2.5).
- **Domain.** Coordinates, levels and boxes of work inside `2^250` (section 4.5); a planar
  region inside the planar domain.
- **Cost.** A query or a Boolean of solids costs one planar operation per interval where both
  operands have material; `materialAbove` grows with the distinct regions above the level
  (grouped unions, section 2.4); a cut costs each slab it meets one planar subtraction, in which
  the contours of the stock that the cut does not come near take no part (section 5.6). The byte caps of `Limits3` do not include memory a planar
  operation allocates inside itself.
- **Not in the library.** Tool selection, feeds, strategies, machine limits, collision checks
  of non-cutting parts and holders, and the reading of programs belong to the application
  (section 5.5 shows one replay of plain numeric moves).

## 2. Conventions

### 2.1 Frames and the right-hand rule

- A `Frame3` is an origin `o` and three orthonormal axes `x`, `y`, `z` with `z = x × y`
  (right-handed). It is built by `makeFrame` from caller doubles (`origin`, `normal`, `xHint`) or
  from three caller axes. The unit axes are derived once and stored:
  - `z = n / |n|`, `n` first scaled by a power of two to its largest component (V4);
  - `x`: the component of the hint perpendicular to the normal, `h (n·n) - n (n·h)`, is formed
    exactly from the caller's doubles (integers, section 4.5) and rounded once per component at
    a common scale, then normalised; its part along the stored `z` is removed once
    (Gram–Schmidt) and it is normalised again;
  - `y = z × x`, normalised.

  The derived axes are orthonormal within `8u` per entry of `AᵀA - I` (the diagonal entries
  are `|a|² - 1`, twice the `4u` of a normalised length), and `x` is within `12u` radians of the
  exact perpendicular part of the hint, whatever the angle between hint and normal (V1.3).
- Refused (`InvalidInput`): a zero or non-finite normal or hint (`ZeroVector`, `NonFinite`), an
  origin outside the domain, a hint collinear with the normal (`CollinearAxes`; exact predicate
  on the caller doubles), and for three caller axes a coplanar set (`CollinearAxes`) or a
  left-handed set (`LeftHanded`; both the exact sign of the determinant of the caller doubles)
  or axes whose pairwise cosines exceed `2^-32` (`NotOrthonormal`; the angular tolerance of
  section 4.2 at the automatic tolerance, for frames and caller matrices, which have no box of
  work). An accepted three-axis set is built as `(normal = z, xHint = x)`: the caller's `y` only
  decides acceptance.
- Two frames are equal when their origins and derived unit axes are equal as doubles (frames
  built from `(0, 0, 1)` and `(0, 0, 2)` are equal; frames with the same axes and origins one
  ulp apart are not).
- Local to world (lifting): `p = o + (px x + py y + pz z)`, the offset vector summed first and
  added to the origin once. World to local (projection): `pl = (xᵀ(p - o), yᵀ(p - o), zᵀ(p - o))`.
  A vector lifts and projects with the rotation alone: translation applies to points only.
- The planar API's XY of a frame is its `(x, y)`; an orientation that the planar API calls
  counter-clockwise is counter-clockwise seen from `+z` looking toward the origin of the frame.
- A positive rotation about a unit axis `a` turns `x` toward `y` when `a = z`: counter-clockwise
  seen from the tip of `a` (the right-hand rule). All angles are radians.
- The exact predicates of section 6 use stored caller doubles (points, normals, local
  coordinates), never derived unit axes.

### 2.2 Rigid transforms and composition

- `RigidTransform3` is `T(p) = R p + t` with `R` a rotation (orthonormal, determinant +1) and
  `t` a translation. `T(v) = R v` for a vector.
- `compose(A, B)` is `A ∘ B`: `B` first, then `A`, so `compose(A, B)(p) = A(B(p))`, the order of
  matrix products. The rotation of the result is re-orthonormalised (two Gram–Schmidt passes on
  its columns), so orthonormality does not drift along a chain; the translation does accumulate
  rounding, linearly in the length of the chain (V2).
- `inverse(T)` is `p ↦ Rᵀ(p - t)`, formed as `Rᵀ p - Rᵀ t`: the rotation is the exact transpose
  (not re-orthonormalised), the translation `-Rᵀ t` is rounded.
- `translation3(t)`; `rotation3(axis, angle, about)`: Rodrigues' form with the unit axis,
  `cos`, `sin` and `1 - cos = 2 sin²(angle / 2)` (no cancellation for small angles),
  re-orthonormalised, translation `about - R about`. An angle with `|angle| <= 8π` is realised
  within V2.6; a larger one is reduced by `std::sin` and `std::cos`, which bound nothing there.
- A frame is the transform from its local coordinates to the world: `frame.toWorld()` is
  `R = [x y z]`, `t = o` (the stored doubles, no arithmetic); `frame.toLocal()` is
  `inverse(frame.toWorld())` bit for bit, a `Result3`: its translation `-Rᵀ o` is rounded and
  can leave the domain for an origin near `2^250` off the axes (up to `sqrt(3) 2^250`), which is
  refused with `OutsideDomain`. `apply(toWorld(), q)` is `lift(frame, q)` bit for bit, and the
  vector forms of `lift` and `project` are the rotations of `toWorld()` and `toLocal()` bit for
  bit (V1.6).
- A caller matrix (`rigidTransform3`, row-major, and a translation) is accepted when its
  determinant is positive (exact sign; 0 is `CollinearAxes`, negative `LeftHanded`) and
  `max |RᵀR - I| <= 2^-32` computed in doubles (`NotOrthonormal` otherwise); the
  orthonormalised matrix is used and the deviation is reported through an optional pointer, as
  the planar `arcTo` reports its mismatch, also when the matrix is refused. For any finite
  matrix the computed deviation is within `4u + 5u dev + 2^-1072` of the exact deviation `dev`
  (V2.5): absolute near an orthonormal matrix, relative for a large deviation. Entries beyond
  `2^500` are scaled by a power of two before the column products, so a deviation beyond the
  doubles is reported as `+infinity`, never NaN; NaN is reported only for a matrix or
  translation that is not finite. The decision is therefore exact except within about `4u` of
  the threshold `2^-32`.
- Results that leave the domain (a composed translation, an applied point beyond `2^250`) are
  refused with `OutsideDomain`, never rounded into it.
  Shear, reflection and nonuniform scaling are not rigid motions: a matrix outside that test is
  `InvalidInput`, and there is no API that applies them.
- A rigid transform of a `Path3` composes the transform with the path's frame and leaves the
  stored local data of every segment unchanged bit for bit; world coordinates of the path move
  within V2.

### 2.3 Segments of a 3D path

A `Path3` has one `Frame3`, a closed flag, and segments whose data are doubles in that frame's
local coordinates. The world curve is the lift of the local curve (V1). The data of a segment
are its local start `S` and end `E` (3D points, stored doubles), its kind (`Line`, `Arc`,
`Helix`), a planar `Tag`, and for an arc or helix:

- `axis`: one of the local axes `x`, `y`, `z`. Below, `(u, v, w)` are the coordinates in the
  cyclic order of the axis (`z`: `(x, y, z)`; `x`: `(y, z, x)`; `y`: `(z, x, y)`): exact
  permutations, so the arcs of the three principal planes of a program are all exact, and
  `w` is the axial coordinate;
- `dir`: +1 counter-clockwise about `+axis`, -1 clockwise;
- `k`: the number of whole extra turns, an integer in `[0, 2^14)`;
- `c = (cu, cv)`: the centre in the plane perpendicular to the axis;
- `a = (au, av)`: the radius point, a point of that plane whose distance from `c` is the radius;
- for an arc lifted from a planar path, its planar bulge (Planar paths, below).

The exact curve (the reference of every bound) is defined from those doubles alone:

```text
R = |a - c|                      the radius
X = (S_uv - c) / |S_uv - c|      the unit vector toward the start
Y = dir J X                      J the quarter turn counter-clockwise about +axis
β in [0, 2π)                     the angle from S_uv - c to E_uv - c turning in dir;
                                 0 exactly when they point the same way
Θ = β + 2π k,  h = E.w - S.w
P*(t) = (c + R (cos(Θ t) X + sin(Θ t) Y),  S.w + t h),   t in [0, 1]
length = hypot(R Θ, h)
```

In the helix form of `helixForm`: `origin = (c, S.w)`, `N = +axis`, `X` as above, `Y = N × X`,
the signed sweep `θ = dir Θ`, `P*(t) = origin + R cos(θt) X + R sin(θt) Y + h t N`; the accessors
return these exact values rounded.

- **Ends.** The exact curve starts on the ray from `c` through `S_uv` at radius `R` and ends on
  the ray through `E_uv`; it passes through a stored end exactly when that end's distance from
  `c` is `R`. The builders store `a = S`, so the curve starts at `S`; the end's radial mismatch
  `| |E_uv - c| - R |` is reported (below). A split point is rounded, so a piece's end lies off
  the circle by at most the evaluation bound (V6). The parameter is proportional to the turning
  angle (constant speed).
- **Builders.** `line3(S, E, tag)`. `arc3(S, E, centre, clockwise, turns, axis, tag,
  &mismatch)`: the previous position, the end point, the absolute centre (its axial coordinate
  not read), the direction and the whole extra turns; it stores `c` from the centre and `a = S`,
  and reports `| |S - c| - |E - c| |` in the plane through `mismatch` (within `8u` of the
  exact value plus `2^-1060`, V6.6; 0 exactly when the two distances are equal; NaN when a
  coordinate is refused as not finite or beyond `2^250`). As the
  planar `Path::arcTo`, the end points are kept and the caller decides whether to refuse a
  mismatch; the guarantees hold for the stored curve at any mismatch.
- **Turns.** Turns are explicit and exact: `k` is an integer. Equal end points never imply a
  number of turns: `S == E` with `k = 0` is a zero-length segment, `S_uv == E_uv` with `k = 0`
  and different `w` is a straight line along the axis. For a program whose turn word `P` counts
  turns (RS274 convention), `k = P - 1` when the planar ends differ and `k = P` when they are
  equal (`P` absent means 1). The mapping is the caller's.
- **Canonical forms**, decided exactly on the stored doubles: `k == 0` with `β == 0` (the two
  radius vectors point the same way, an exact sign test) is a `Line` from `S` to `E` (any rise);
  otherwise `S.w == E.w` (bit for bit) is an `Arc` (`h = 0`), and anything else a `Helix`. A
  small nonzero rise stays a helix.
- **Refusals** (`InvalidInput`): a coordinate that is not finite (`NonFinite`) or beyond `2^250`
  (`OutsideDomain`); `S_uv` or `E_uv` at the centre (`ZeroRadius`); `k` outside `[0, 2^14)`
  (`TooManyTurns`); a segment of zero length (`ZeroLength`).
- **Zero length.** A segment has zero length exactly when it is a line with `S == E` bit for
  bit. The builders refuse it, and every operation that returns a `Result3` refuses one (a
  default `Segment3` among them); `reversed(Segment3)`, which returns a plain `Segment3`,
  validates nothing. A segment of positive length, however short, is kept.
- **Continuity.** A path's continuity is the bitwise equality of each local end with the next
  local start (and, closed, of the last end with the first start); a gap is `InvalidInput`
  (`Discontinuous`, with the segment index), never bridged: no link is inserted. The exact curves
  of consecutive segments meet at the joint when the end mismatch is 0, and are within it
  otherwise.
- **Reversal** maps `(S, E, dir, c, a, k, tag, bulge)` to `(E, S, -dir, c, a, k, tag, -bulge)`:
  the same exact curve backward (the angle from `E` to `S` turning in `-dir` is `β`), exact.
- **Split and join.** A split at `t` evaluates the point `P` once (V6) and makes the pieces
  `(S, P)` and `(P, E)` with the same `c`, `a`, `dir`, `axis` and tag. The first piece's turns
  `k1` come from its computed turning angle; the second's are `k2 = k - k1 - carry`, where
  `carry` is 1 exactly when the angle from `S` to `P` exceeds the angle from `S` to `E` (an exact
  comparison of the rays). The angles between the rays add up exactly (`β1 + β2 = β + 2π carry`),
  so the turning angles of the pieces add up to `Θ` exactly as real numbers, and `join` of the
  pieces gives the original bit for bit. A split at a level sets the split point's axial
  coordinate to the level bit for bit. Pieces carry no planar bulge, so a lifted arc comes back
  from `join` without it. Both pieces of an arc or helix are arcs or helices: a split point that
  rounds onto the ray of an end with no whole turn between (a piece of zero sweep, which would
  be a line) is refused as `BadParameter`, as one beyond the end; this happens only within the
  evaluation bound of the end in turning angle, `E / R` radians, which a small radius far from
  the origin makes large. `join(a, b)` builds the segment from `a`'s start to `b`'s end with the
  exact sum of the turns and accepts the joint when it lies on that segment within
  `epsL + 8 E` (`epsL` of the two pieces' boxes, `E` the joined segment's evaluation bound at
  the joint): for a helix, the joint's axial misfit at its own turning angle times `R Θ / L`,
  which is its distance across the pitch; for lines, its distance from the joined line segment.
  A split point lies within `E` of the curve (V6), a split at a level within `2E` (the level
  replaces an axial coordinate that errs by `3u |h|`); its turning angle is then within
  `π E / R` of the curve point's (`2π E / R` when `2E >= R`), which moves the axial
  expectation by `|h| / Θ` times that. Across the pitch the misfit is at most
  `2E R Θ / L + 2π E |h| / L <= sqrt(4 + 4π²) E < 8E`, and `epsL` holds the rounding of the
  misfit itself, so every split joins back.
- **Planar paths.** `liftPath(planar, frame, level)` makes each planar segment a line or an arc
  about `+z` at local `z = level`: an arc's centre is the chord's midpoint moved along its left
  normal by `(1 - b)(1 + b) / (4 b)` times the chord (`b` the bulge), the radius point its start,
  and the arc keeps its bulge, so `planarPath` in the same frame gives the planar path back bit
  for bit. The closed flag is kept (an empty closed path stays closed). The last vertex of an
  open path starts no segment: only its point is lifted, its bulge and tag are not (the planar
  builders leave them 0), and a path of one vertex has no segment, so it comes back empty. An
  arc whose rounded centre would lie beyond `2^250` (a bulge near 0 on a long chord) or on an
  end of its chord (a chord of a few ulps) is `Unsupported` (`NotRepresentable`, with the
  segment). `planarPath` accepts ends within `epsL` of the level in any frame; a segment in the
  path's own frame with both ends at the level exactly returns its stored bulge, others
  `tan(Θ/4)`.

### 2.4 Half-open slabs and levels

- A `LayeredSolid` lives in one setup frame; its levels are local `z` values and its regions
  planar `Region`s in the frame's local `(x, y)`. Slabs are sorted, pairwise disjoint and
  nonempty: `zLow < zHigh` as doubles, `zHigh` of a slab `<=` `zLow` of the next, every region
  nonempty with status `Ok` or `Repaired`. Gaps between slabs are allowed; several material
  intervals can lie over one XY point. A solid can only be made by the library
  (`makeLayeredSolid`, `extrude`, the Booleans), so every solid holds these invariants (V15).
- A point at level `z` belongs to the slab with `zLow <= z < zHigh` (half-open). The top level of
  the solid therefore belongs to no slab, and a floor at level `f` belongs to the slab above it.
- `sectionAt(z)`: the region of the slab with `zLow <= z < zHigh`, or empty; `sectionAt(top)` is
  empty. `sectionBelow(z)`: the region of the slab with `zLow < z <= zHigh` (the material just
  below `z`), or empty; `sectionBelow(top)` is the top face, `sectionBelow(f)` at a floor `f` is
  the material of the floor. Both return the stored region bit for bit; both find the slab by
  binary search on the levels.
- `materialAbove(z)`: the union of the regions of every slab with `zHigh > z` (the XY shadow of
  all material at levels `>= z`), including a slab suspended above a gap. Regions equal in the
  sense below are taken once; one distinct region is returned bit for bit. `d > 1` distinct
  regions are united in `L = ceil(log16 d)` rounds of planar unions of at most 16 regions each
  (`L = 1` for `d <= 16`): one planar union of many regions whose edges overlap costs about the
  cube of their number, and groups of 16 keep each union small. `airAbove(z, window)`: `window`
  minus `materialAbove(z)`, for a caller region `window` (inside the planar domain, status `Ok`
  or `Repaired`); `window` bit for bit where nothing lies above `z`. Both report `Repaired` when
  a selected region's status is `Repaired`. The planar reports of a query are kept with slab
  `-1` and the index of the planar call (in order) as the operation.
- Levels are compared as doubles, exactly. No level is ever computed as a midpoint, rounded or
  merged with a near level: two distinct doubles are two levels however close they are. Every
  level of a Boolean's result is a stored level of an operand (V15.3). A level that an operation
  computes (the top of a cut, section 2.5) is formed by a stated rounding direction, never to
  nearest by accident.
- Two regions are **equal** (`equalRegions`) when their contours are equal in order, with equal
  closed flags and equal vertices: points and bulges equal as doubles, tags equal in every field
  (parents and depths follow from these in a region). Status and tolerance are not compared.
  Equality implies the same point set; equal geometry stored differently (other tags, another
  start) is not equal, and is then kept as two slabs. Adjacent slabs (`zHigh` of one equal to
  `zLow` of the next) are one slab exactly when their regions are equal and have the same status
  (so a `Repaired` region is never hidden in an `Ok` one, or the reverse); the merged slab holds
  the lower region, its tolerance included. Building and every Boolean merge them, and no
  published solid holds two touching equal regions of the same status. The algebraic cases of a
  Boolean use equality alone.
- A Boolean works on the common refinement of the operands' levels: every level of both, sorted,
  equal doubles once; interval `k` runs from level `k` to level `k + 1`, and over it each
  operand is either one of its slabs or nothing. Its region there is decided algebraically where
  it can be (no planar call): an empty side gives the other region bit for bit or nothing, as the
  operation says; equal regions give the region (union, intersection) or nothing (difference,
  exclusive or). Otherwise the planar Boolean of the two regions is computed with the
  operation's tolerance, its report kept with the interval's index, and a `Fallback` or
  `InvalidInput` refused before its region is used. Empty results are dropped and touching
  equal regions merged, so the result is regularised: a shared face or edge (a zero-volume
  contact) leaves nothing behind.
- A failure of a Boolean names the interval of the refinement in `Result3Info::slab`; a failure
  of `makeLayeredSolid` or `extrude` names the caller's slab (a cap: the first slab beyond it),
  except a refusal of the tolerance of the whole XY box (two regions inside the planar domain
  whose combined box leaves the 3D domain), which names none (`-1`); a query names none.
- Operations between solids of different frames are refused (`InvalidInput`, `FrameMismatch`),
  frames compared as in section 2.1; an empty solid has a frame too, so an empty operand in
  another frame is refused as well.
- Caps (`Limits3`): `slabs` is the number of slabs of the result, checked before a slab is
  stored (and by `makeLayeredSolid` on the merged result before anything is copied); `bytes` is
  `storedBytes` of the result (`sizeof(Slab3)` per slab, `sizeof(Contour)` per contour,
  `sizeof(Vertex)` per vertex), checked after each slab is stored, so the temporary result
  exceeds it by at most one slab and a published result never does. Both refuse with
  `ResourceLimit` and the interval. For `materialAbove` and `airAbove`, `slabs` caps the slabs
  selected and `bytes` the regions (`sizeof(Contour)` per contour, `sizeof(Vertex)` per vertex)
  of the distinct selected regions before any planar work, of the union, and for `airAbove` of
  the window and of the result; the memory of the planar work in between is that of the planar
  operations on those inputs.
- `applyBoolean(solid, op, other)` builds `op(solid, other)` whole and swaps it into `solid`
  only after every slab has passed; the swap does not allocate. Any failure, an exception
  `std::bad_alloc` included, leaves `solid` unchanged bit for bit.

### 2.5 Cuts

Two layers, so that the solid model needs no tool vocabulary:

- **The tool-free primitive.** `removePrism(stock, footprint, low, high)` subtracts the prism of
  a planar region over `[low, high)` from the stock, in place, with the strong guarantee (the
  `subtract` and `applyBoolean` of section 2.4; levels refused as for `extrude`). A caller with
  its own footprints (a profile, a drill pattern, a footprint of its own tool model) uses it
  directly.
- **The cutter layer.** A `Cutter3` is a profile, a radius `r`, a cutting length `H` and an
  axis, all caller doubles. Only the flat end is supported: `BallEnd`, `BullNose` and `Drill`
  are `Unsupported` (`UnsupportedProfile`). The axis (from the tip toward the shank, in the
  local coordinates of the stock's frame, any positive length) must be `+z` exactly
  (`x == 0`, `y == 0`, `z > 0` as doubles); any other direction, however close, is `Unsupported`
  (`TiltedAxis`): a vertical cutter is vertical in the setup frame, decided exactly. The numbers
  are checked first: `r` and `H` finite (`NonFinite`), positive (`BadParameter`) and at most
  `2^250` (`OutsideDomain`), the axis finite and not zero (`ZeroVector`), all `InvalidInput`.
- **Moves.** `cutStock(stock, path, cutting, cutter)` takes a `Path3` in the stock's frame
  (frames equal as in section 2.1, else `FrameMismatch`) and one flag per segment
  (`BadParameter` for another count). A move cuts only if the caller flags it; the library never
  classifies a move from its geometry, never treats a rapid as a cut, and chooses no tool.
  Non-cutting moves are neither checked nor swept, a ramp among them.
- **Supported cutting moves**, decided exactly on the stored doubles: a line with `S.z == E.z`;
  an arc about the local `z` axis (`Axis3::Z`, either direction; its ends share `z` by the
  canonical form of section 2.3), with any number of whole turns; a line with `S.x == E.x` and
  `S.y == E.y` (a plunge or a retract: the cutter moves along its own axis). Every other cutting
  move, a ramp, a helix with rise or an arc about `x` or `y`, is `Unsupported`
  (`NotConstantLevel`) with `segment` and `operation` the move's index. No move is flattened to
  a level it does not keep: a ramp one ulp deep is refused like any other.
- **The removal volume** of a move with tip levels `zmin <= zmax` (equal except for a plunge)
  is its footprint extruded over `[zmin, top)`. `top` is the smallest double not below the exact
  `zmax + H` (the exact sum by TwoSum, rounded upward): rounding upward never leaves a sliver of
  material that the exact cutter removes at the top of its cutting length, and adds at most one
  unit in the last place of the level. A top beyond `2^250` is refused (`OutsideDomain`).
- **The footprint** is the planar `sweep` (planar API, G3) of the cutter disc, a circle of two
  half arcs about the origin (`circle(0, r)`, exact), along the projected centreline, with
  `Options::eps` the operation's length tolerance (section 4.1; below `2^-250`, 0: the planar
  automatic tolerance of the sweep's own box). The centreline of a line is its
  projected stored ends (exact). That of an arc without whole turns is `n = ceil(|θ| / (π/2))`
  planar arcs (`n <= 4`) through the projections of `pointAt(j / n)`, each of bulge
  `tan(θ / 4n)` (`θ` from `helixForm`), or its chord when two of those points coincide (an arc
  within rounding of its chord). An arc with whole turns removes what one full turn removes (the
  same point set): its centreline is the full circle through `pointAt(0)` about the centre, two
  half arcs (`Path::arcTo` with the end at the start). A plunge, a cutter standing still
  (`removal(tip, cutter)`) and a centreline of one point have the disc about that point as
  footprint (`circle(c, r)`, one rounding per coordinate). The planar centreline lies within
  `δ = 4E` of the projected exact curve, and a centreline collapsed to its chord or to one point
  (an arc a few ulp in radius) within `2R + E < 7E` (V21.5; `E` the evaluation bound of section
  5.2, exact for lines); `δ <= eps` in both cases.
- **One transaction per call.** Every cutting move is checked (its kind, its top, its box grown
  by `r` inside the domain) before any planar work. The moves are then applied in order to a
  copy of the stock: the disc once, then per move its footprint and one `subtract` of its prism
  (caps of `Limits3` as there, on the stock after each move). The copy is swapped in only after
  the last move; any failure (a nested `Fallback` or `InvalidInput`, a cap, `std::bad_alloc`)
  leaves the stock unchanged bit for bit and applies no move. A failure names the move in
  `segment` and `operation` and, inside a subtraction, its interval in `slab`. Every planar
  report is kept: the disc's with operation `-1`, a footprint's with the move and slab `-1`, a
  subtraction's with the move and its interval.
- `removal(move, cutter)` gives the removal volume of one move (`Removal3`: footprint, `low`,
  `high`) without a stock, with the tolerance of the move's grown box; the caller can apply it
  with `removePrism`.
- **Small cutters.** A cutter radius at most twice the reported length tolerance is accepted:
  a disc of radius `r <= 2 eps` has `|area| <= eps` times its length, the planar sliver rule,
  so its footprint may be coarsened or empty. A successful `removal` or `cutStock` says so with
  status `Ok` (or `Repaired`) and reason `CutterBelowTolerance` (an exact comparison: `2 eps` is
  a power of two). The tolerance of a call is that of its whole box of work: one large cutter,
  or one move or stock far from the origin, coarsens every footprint of the call within the
  bounds of V21 and V22 against that tolerance. A caller with small features beside them reads
  `tolerance.length`, or cuts them in a separate call.

## 3. The 3D result

```cpp
enum class Status3 {
    Ok,              // every check passed; value present
    Repaired,        // value present and holds its guarantees; a nested operation repaired
    Unsupported,     // valid input the representation cannot hold (an ellipse, a ramp cut)
    InvalidInput,    // outside the domain (section 4.5), or violating a stated precondition
    NumericFailure,  // a decision could not be made within its error bound (an unresolved
                     // contact), or a nested operation fell back
    ResourceLimit    // a caller's cap on segments, turns, contacts, slabs or memory
};

enum class Reason3 {
    None, NonFinite, OutsideDomain, ZeroVector, CollinearAxes, LeftHanded, NotOrthonormal,
    PlanarDomain, NestedFallback, NestedInvalidInput,
    // paths (path3.h)
    ZeroLength, ZeroRadius, TooManyTurns, Discontinuous, BadParameter, NotCoplanar,
    NotRepresentable, NotJoinable, UnresolvedContact,
    // layered solids (layered_solid.h)
    FrameMismatch, NotSorted, UnusableRegion,
    // cutter sweeps (sweep3.h)
    NotConstantLevel, UnsupportedProfile, TiltedAxis,
    CutterBelowTolerance           // with Ok or Repaired: a successful cut of a cutter of radius
                                   // at most twice the reported length tolerance (section 2.5)
};   // statusText() and reasonText() give text

struct NestedReport {
    Report report;                 // the planar Report, unchanged
    std::int64_t slab = -1;        // the slab it belongs to, or -1
    std::int64_t operation = -1;   // the operation of a batch it belongs to, or -1
};

struct Result3Info {               // everything but the value
    Status3 status = Status3::InvalidInput;   // a default Result3 holds no value
    Reason3 reason = Reason3::None;
    Tolerance3 tolerance;          // the effective tolerances (section 4)
    std::int64_t segment = -1;     // the failing segment of a path, or -1
    std::int64_t slab = -1;        // the failing slab of a solid, or -1
    std::int64_t operation = -1;   // the failing operation of a batch, or -1
    double tLow = 0, tHigh = 0;    // NumericFailure of a contact: the unresolved parameters
    Report totals;                 // the counters of every nested Report summed (status: the worst)
    std::vector<NestedReport> nested;   // every planar Report of the work, in order
};

template <class T> struct Result3 : Result3Info {
    std::optional<T> value;        // present if and only if status is Ok or Repaired
    bool hasValue() const noexcept;
};
```

`totals` sums the counters of the nested reports; its `status` is the worst of theirs (in the
order `Ok`, `Repaired`, `Fallback`, `InvalidInput`), and its `eps`, `bias`, `attempt` and
`maxWeld` are the largest. The library applies rules 2 to 5 through one internal routine
(`src/geometry3/nested3.h`), which every 3D operation that calls a planar one uses.

Rules:

1. A failure never carries a value. A valid empty result (a plane that misses a path, a section
   above the top) is `Ok` with an empty value; an invalid request is `InvalidInput` with no
   value. The two are distinguishable by `status` alone. A result with a value has reason
   `None`, except `CutterBelowTolerance` (section 2.5).
2. Every planar operation called by a 3D one has its `Report` kept in `nested`, with the slab and
   operation it belongs to; repair details, attempts and chord counts (`chordedArcs`,
   `chordEdges`) are kept, and `totals` sums the counters.
3. A nested `Ok` or `Repaired` result is used; a nested `Repaired` makes the 3D status
   `Repaired`.
4. A nested `Fallback` is rejected **before its geometry is used**: a planar safe result (a box
   grown by the shape radius in place of a sweep) could remove stock that a cut never reached.
   The 3D status is `NumericFailure` with reason `NestedFallback` and the slab or operation
   index.
5. A nested `InvalidInput` is rejected before use. Before each planar call the 3D operation
   checks the planar inputs it formed with the planar `inDomain()`; one outside (for example a
   slab region reduced below the planar floor of `2^-250` by earlier cuts) gives `InvalidInput`
   with reason `PlanarDomain` and the slab index. A nested `InvalidInput` after that check is a
   library defect, reported as `NumericFailure` with reason `NestedInvalidInput` (V5.4). The
   first failure keeps its reason, slab and operation; later reports are still recorded.
6. An operation that changes a solid builds a complete temporary result and publishes it only
   when every slab passes: a failed update, including one ended by `std::bad_alloc`, leaves the
   prior solid unchanged bit for bit (the strong guarantee), names the failing operation and
   slab, and stops the dependent batch.
7. Caps (`Limits3`: segments, turns, contacts, slabs, bytes) give `ResourceLimit`. Count caps are
   checked before allocation. The byte cap of a solid is checked against `storedBytes` of the
   temporary result after each slab (section 2.4), so no published result exceeds it; the byte
   cap of a query (`materialAbove`, `airAbove`) on its inputs before any planar work and on its
   results. Memory a planar operation allocates inside itself is not capped. Domain limits (section 4.5) give
   `InvalidInput`; they are not caps.

### 3.1 Failure handling

Each failure below leaves the operands unchanged (a stock bit for bit) and carries no value. The
cases are those of `examples/stock3d` and of the tests named.

| Call | Result | What the caller does |
|---|---|---|
| `cutStock` with a cutting plunge at index 0 and a descending helix flagged as cutting at index 1 (`r_release3` V25.4, `stock3d`) | `Unsupported`, `NotConstantLevel`, `segment` 1, `operation` 1; the plunge removes nothing either (one transaction) | Remove it with an inner bound of its own (`removePrism`), or do not flag it |
| `cutStock` with a ball-end or tilted cutter (`t_sweep3` V20.1) | `Unsupported`, `UnsupportedProfile` or `TiltedAxis` | Use a flat end along `+z`, or a footprint of its own with `removePrism` |
| `cutStock` with a path in another frame (V20.4) | `InvalidInput`, `FrameMismatch` | Build the path in the stock's frame |
| `cutStock` whose move `i` reaches beyond `2^250` with its top or grown box (V20.4) | `InvalidInput`, `OutsideDomain`, `segment` `i` | Keep the work inside the domain |
| A planar `Fallback` in the footprint or subtraction of move `i` (V23.1, injected) | `NumericFailure`, `NestedFallback`, `operation` `i`, the report in `nested` | Report a defect with the input |
| A cap of `Limits3` exceeded by the stock after move `i` (V23.2) | `ResourceLimit`, `operation` `i` | Raise the cap or split the batch |
| `intersect` of an oblique helix with a plane where a contact cannot be decided (V12) | `NumericFailure`, `UnresolvedContact`, the interval in `tLow`, `tHigh` | Treat the interval as a possible contact |
| `arc3` with the centre at the start (V6.4) | `InvalidInput`, `ZeroRadius` | Fix the input |
| `makeLayeredSolid` with overlapping slabs (V15.2) | `InvalidInput`, `NotSorted`, `slab` the caller's index | Fix the input |

A replay of a program (section 5.5) refuses with the error, the move and the library's status
alone (no partial path, flags or lists): no start position, near planar ends of an arc (equal,
or apart by at most the caller's mismatch limit) without a turn word, a rapid flagged as
cutting, a negative turn word, or an arc whose radius mismatch exceeds the caller's limit. A move that the caller does not flag
removes nothing wherever it goes, and a flagged move above the stock removes nothing because
nothing is there (V25.4).

## 4. Tolerances and the numeric domain

`u = 2^-53` is the unit roundoff of a double; `ulp(X) = 2^(ilogb(X) - 52)`.

### 4.1 Length tolerance

For a box of work let `M` be half its diagonal rounded up to a power of two and `X` its largest
coordinate size. The rule of the planar API applies unchanged:

```text
epsL    = max(M 2^-32, 32 ulp(X), 2^-1018)    automatic
epsLmin = max(M 2^-36, 32 ulp(X), 2^-1022)    the smallest caller value honoured
```

The box of work is:

- for a path or primitive operation: the 3D world box of the work (arc and helix extremes
  included) together with its local box in the path's frame;
- for a solid or cut operation: the XY box of the operands in the setup frame (levels are exact
  and do not enter), grown by the cutter radius where one applies. For a Boolean the operands
  are every region of both solids; for `materialAbove` the regions of the selected slabs; for
  `airAbove` those and the window; for `makeLayeredSolid` and `extrude` the caller's regions;
  for `cutStock` the stock's regions and the XY box of every cutting move (`bounds3`, arc
  extremes included) grown by the cutter radius, one tolerance for the whole call; for
  `removal` the move's grown box; for `removePrism` the stock's regions and the footprint.
  The solid operations report this tolerance (`tolerances3` of the box at `z = 0`) in
  `Result3::tolerance`; `sectionAt`, `sectionBelow` and `volume` report none (0). `cutStock`
  passes its tolerance to each subtraction as a caller `eps`; a sweep or subtraction whose own
  box reaches a larger `32 ulp(X)` (a footprint beyond the grown box across a power of two, the
  fixture of V20.6) uses that larger value, and `removal` and `cutStock` then report the largest
  length tolerance their operations used (never less than the `eps` of any nested report).

The local box and the world box are in different coordinate systems: when a frame's origin is
far from the work (or the work far from a frame's origin), the larger coordinates decide `X`,
so a small feature gets the tolerance of those coordinates. That loosens `epsT`, the oblique
brackets (V12), the joint test of `join` (V8) and the smallest deviation `tessellate` accepts
(V14) for such work; the bounds stay as stated.

`32 ulp(X)` is the scale-aware lower bound from input precision: a point computed with one final
rounding per coordinate at the size of the coordinates errs by up to `sqrt(3)/2 ulp(X)`, and by
`sqrt(3) ulp(X)` if the sum crosses into the next binade, inside `epsL / 16`. A small local
feature far from the origin therefore gets a tolerance that the doubles there can honour, and
near the origin `epsL` does not depend on where the work sits.

Every planar operation inside one 3D operation is called with `Options::eps = epsL` of that 3D
operation, so all slabs of one operation share one `eps` (it is at least the planar
`minTolerance` of each planar input, whose box lies inside the box of work). The same holds for
a nested 3D operation (`Options3::eps`: the segments of `intersect(path, plane)`, the
subtractions of `cutStock`). One exception: a caller `eps` of the planar API and of
`Options3` is at least `2^-250`, and the automatic `epsL = M 2^-32` is below that for a box of
work whose half diagonal is under `2^-218` (the domain goes down to `2^-250`, where `epsL` is
`2^-282`). Such an `epsL` is handed on as 0 (automatic): the nested operation applies the same
rule to its own box, which lies inside the box of work (the box of a sweep is its centreline's
box plus the disc's, within the grown box but for the rounding of `δ`), so its `eps` is at
most `epsL`, and the reported tolerance is the largest any nested operation used. The bounds
of the 3D guarantees are stated against the reported tolerance and hold for any smaller one.
V10.5, V18.3 and V20.5 measure the lower end of the domain (scales `2^-250` to
`2^-196`).

### 4.2 Angular tolerance

`epsA = min(e / M, 2^-16)` radians, where `e` is `M 2^-32` (automatic) or the caller's length
tolerance; it is `2^-32` at the automatic tolerance and at least `2^-36`. The `32 ulp(X)` term
does not enter: an angular decision does not loosen because the work sits far from the origin.
An angle error `epsA` about a pivot inside the box moves a point of the box by at most
`2 epsL`. Two directions are parallel within `epsA` only where this page says so (planar
recovery, the three-axis frame and matrix checks); every exact predicate of section 6 decides
parallelism exactly instead.

### 4.3 Parameter tolerance

For a segment of length `L`: `epsT = epsL / L` rounded down to a power of two (dimensionless).
Lines, arcs and helices have constant speed `L`, so a parameter error `epsT` is a position error
of at most `epsL`. `L < 2^17 M`: if `|θ| <= π` the planar part is at most `π/2` times its chord,
at most `πM`, and `|h| <= 2M`; if `|θ| > π` the arc holds two opposite points of its circle, so
`r <= M`, and `L <= hypot(2^15 π M, 2M) < 2^16.7 M`. Hence `epsT >= 2^-49`: a parameter in
[0, 1] is resolved 16 times finer than `epsT` by the doubles.

### 4.4 Effective tolerances

`Tolerance3 { double length, angle, parameter; }`: the values an operation used, returned in
every `Result3`. A caller's `Options3::eps` (0: automatic) is honoured down to `epsLmin`, as in
the planar API; the angular and parameter tolerances follow from it.

- `tolerance3(box)` and `minTolerance3(box)` return a `Result3<double>`: the rule of section 4.1
  for a 3D box, `M` decided exactly (the half diagonal against a power of two as the sign of the
  sum of squared extents minus `2^(2k+2)`, in integers next to a power of two), both powers of
  two. A valid box without an extent (an empty box, a box of one point) gives `Ok` with 0. A
  box with a coordinate that is not finite (`NonFinite`) or beyond `2^250` (`OutsideDomain`),
  an empty box included, or whose half diagonal is outside `[2^-250, 2^250]` (`OutsideDomain`)
  is `InvalidInput` with no value: an invalid request is never a 0.
- `tolerances3(box, options)` gives all three for a caller's options: the length as above, the
  angle `min(e / M, 2^-16)` with `e = M 2^-32` (automatic) or `max(eps, M 2^-36)`, the
  parameter 0 (no segment). The box is checked as for `tolerance3` before anything else, and an
  `eps` outside the domain is `InvalidInput`. A valid box without an extent (empty or one point)
  gives `Ok` with the length the caller's `eps` (0 when automatic) and the angle and parameter
  0.
- The primitives of `geometry3.h` report, in `Result3::tolerance`, the length rule of section
  4.1 applied to the box of the points they read and write, in every coordinate system involved
  (with the frame origin or the translation; 0 for a single point, and the rule's value also
  for a box outside the domain of boxes of work, such as a box of subnormal extent), and the
  parameter 0. The angle is `2^-32` where a unit vector, a frame or a matrix is involved
  (`makeFrame`, `lift`, `project`, `toLocal`, the transforms, `apply`, `signedDistance`,
  `unitVector`; frames and matrices have no box of work) and 0 for the exact decisions and
  `bounds3` (`sideOf`, `relation`, `parallel`, `handedness`; `parallel` and `handedness` also
  report the length 0). V5.8 checks each. Their bounds (V1 to V4) are stated absolutely, in
  `u`, `D`, `ulp(X)` and `2^-1074`, and imply the `epsL` forms of section 5.1.

### 4.5 The 3D domain

Inside the domain every guarantee holds; input outside it is refused with `InvalidInput`:

- every stored coordinate (points, local segment data, whole-turn centres, frame origins,
  levels, the translation of a transform) is finite with `|x| <= 2^250`; a path, a solid or
  other work with an extent has a box of work (section 4.1) whose half diagonal is in
  `[2^-250, 2^250]`;
- a direction (normal, axis, hint) is finite and nonzero; it is scaled by a power of two before
  any product, so a direction of any finite size, subnormal components included, is accepted;
- a bulge is finite; a turn count is in `[0, 2^14)`;
- a cutter radius and cutting length are finite and positive (no lower bound: a radius below
  the tolerance is accepted and flagged, section 2.5), and the work grown by the radius, and
  every computed top level, stays inside the domain;
- every planar input a 3D operation forms is inside the planar domain (rule 5 of section 3);
- a caller tolerance is 0 or in `[2^-250, 2^250]`; a parameter is in `[0, 1]`; a caller
  deviation for tessellation is in `[epsL, 2^250]`.

Overflow and underflow:

- **Exact predicates.** Every exact decision is the sign of a polynomial (or of an expression
  with square roots that reduces to signs of polynomials) in stored doubles, taken in stages as
  the planar exact kernel: doubles and extended precision answer only when an error bound that
  includes an absolute underflow term proves the sign; the last stage is exact integers times
  powers of two, where nothing overflows or underflows. The predicates of `geometry3.h` are sums
  of up to 32 products of up to three doubles of any finite size (`src/geometry3/exact3.h`): a
  double filter that answers only when every partial product is a normal double in
  `[2^-960, 2^960]` and the sum exceeds its bound `(factors + terms) u Σ|p|`, then exact
  integers (every double is `m 2^e`, `m < 2^53`; at most 6,600 bits). The same evaluator forms
  values exactly and rounds them once (the perpendicular part of a frame hint, volumes). The degree is not small: an arc of the
  planar exact curve against a plane is of degree up to 8 in the doubles. Coordinates are
  translated to the box of work before the floating stages (the differences kept exactly as
  two-term expansions) so that their magnitudes are of the size of the box.
- **Underflow in lifting, projection and transforms.** Every point of the domain is accepted,
  subnormal coordinates included. A product of two doubles errs by at most `u` relatively plus
  `2^-1075` absolutely (gradual underflow; a sum or difference whose result is subnormal is
  exact). A three-term row of a matrix–vector product (a lift, a projection, an application of a
  rotation, the translation `-Rᵀ t` of an inverse, the translation `R_A t_B` of a composition)
  therefore adds at most `3 · 2^-1075` per component, `sqrt(3) · 3 · 2^-1075 < 2^-1072` in norm,
  to its relative error. V1.1, V1.4, V1.5, V2.1 to V2.3 and V2.7 carry this term once per such
  product (`2^-1072` for one, `2^-1071` for two, `3 · 2^-1072` for three, `2^-1070` for four);
  it matters only for points, origins and translations within about `2^-1000` of one another,
  and is measured there (sections `t1Tiny` and `t2Tiny` of `t_geometry3`).
- **Lengths.** The diameter of a box of work is at most `2^251`; the length of one segment is at
  most `2^17 M <= 2^267`; the length of a path is a sum over its segments and is finite for any
  path that fits in memory.
- **Areas and volumes.** An area of a region inside the domain is at most `2^502` and a level at
  most `2^250` in size, so a product is at most `2^752`. A volume is the sum over the slabs of
  `A_i zHigh_i - A_i zLow_i` (`A_i` the stored area, `Region::area`), which is `A_i (zHigh_i -
  zLow_i)` exactly: every product of two doubles is formed exactly as an integer times a power
  of two, the sum of any number of them is formed exactly, and the result is rounded once. The
  only rounding is the last one, at the size of the volume: as for the planar area, a volume
  below the normal doubles is the exact sum of its terms rounded at its own size. The evaluator
  of `src/geometry3/exact3.h` does this (`roundedSumAny`: an exact integer sum of up to `2^40`
  terms with bit 0 at their smallest exponent, rounded once to nearest, ties to even: at 53
  bits for a normal volume, and on the grid of `2^-1074` below `2^-1022`): within `2^-53 |V|`
  for a normal volume and `2^-1075` below (correctly rounded in both), measured for solids as
  V17.1 and V17.3. The fixed-size `roundedSum` forms the same exact sum and rounds it at 53 bits,
  a result below `2^-1022` once more at its own size (within `2^-53 |V| + 2^-1075`), measured
  as V4.6 at areas up to `2^502` times thicknesses up to `2^251`, subnormal areas, slabs one ulp
  thick and volumes below `2^-1022`.

### 4.6 Library assumptions

Bounds that involve transcendental functions rest on these assumptions about the platform's
library, for the arguments the domain allows; `t_path3` V6.0 measures each on every platform of
the test matrix and prints its worst case against the assumption:

- **A1.** `std::sin` and `std::cos` err by at most `2u` absolutely for `|x| <= 8π`, and by at
  most `2u` relatively for `|x| <= 2`.
- **A2.** `std::atan`, `std::atan2`, `std::acos` and `std::hypot` err by at most 2 ulp of their
  result.
- **A3.** `std::tan` errs by at most 4 ulp of its result on `[0, π/2)` (the macOS library
  exceeds 2 ulp there; the bulge of a recovered arc, V13, is its only use).
- `std::sqrt` and the four operations are correctly rounded (IEEE 754).

### 4.7 Chains of planar operations

G3 bounds every planar boolean, region and sweep result: each point of a result boundary is
within `4 eps` of an input curve, and a point farther than `4 eps` from every input curve has
the exact membership. Two consequences are used below:

- **Chains.** After `m` planar operations with tolerances `eps_1 ... eps_m`, each using results
  of the earlier ones, membership is exact for every point farther than `ρ = 4 (eps_1 + ... +
  eps_m)` from every exact input curve (stock, cut envelopes): by induction, a computed boundary
  lies within `4 Σ eps` of the exact curves, so a point farther than `ρ` from them is farther
  than `4 eps_j` from every computed input of step `j`.
- **Areas.** The set where a computed region and the exact one differ lies in the `ρ`-tube of the
  exact input curves, whose area is at most `2ρP + πρ²C` (P their total length, C their number
  of connected components). Area bounds on this page are of that form plus G11 for measuring
  the computed region.

## 5. The guarantees

Each row: identifier, statement, domain, units, bound with its kind, reasoning, the test and
numbered check, and under "Verified" the worst observed value with a reproducing input. The
test prints the measured worst case against the bound (`GUARANTEE V<n>.<k> ...`) and the
guarantee report records it. Section 8 lists the platforms each test passes on.

The identifiers V1 to V28 are separate from the planar G1 to G16 and from the planar tests'
module-local check ids. The 3D tests (`t_geometry3`, `t_path3`, `t_layered` and `t_sweep3` with
their long parts, `r_release3`) carry only the ids of this page. Each 3D
test checks its own functions from eight threads at once (V5.6 for `geometry3.h`).

`D = |p - o|` below is the distance of a point from the origin of the frame it is lifted from or
projected into.

### 5.1 Frames, primitives and numeric behaviour (`geometry3.h`)

Every row of this section is **verified**: `t_geometry3` measured it, in the default suite
(4,000 random cases of each section) and in the long parts `t_geometry3_long` and `_1` to `_7`
(1,000,000 random cases of each section, seeds 20261217 to 20261224, label `long`,
configuration Long), with no violation: the long parts on Linux x86-64 glibc GCC 15.3, Linux
x86-64 glibc GCC 11.4, Alpine Linux x86-64 musl GCC 13.2, Linux ARM64 glibc GCC 13.3 and macOS
ARM64 Apple Clang 21, the default suite on every platform of section 8. "Worst" is the largest
fraction of the bound over the long parts, with the case that reached it; every value below is
the same on all five of those platforms, except two that follow each platform's `sin` and
`cos` through random rotations: the orthonormality of chains of `2^10` rotations (V2.4, 0.2143
of the bound at most) and the deviation of perturbed rotations (V2.5, 0.6582 on macOS ARM64).
A case is named by its
section, the section's seed and the case number; the section seed is the run's seed plus the
section's offset (t1Frames +0, t1AxisAligned +1, t1Axes +2, t2Transforms +3, t2Chains +4,
t2Matrices +5, t2RotationAccuracy +6, t3Predicates +7, t4Norms +8, t4Volumes +9,
t5Determinism +10, t5Threads +11, t5Tolerances +12, t1Tiny +13, t1FrameTransforms +14,
t2Tiny +15, t2Deviation +16, t5Reported +17; negative case numbers are the fixed inputs that
open a section), so `t_geometry3 <run seed> 1000000` reproduces it; the test prints the
doubles of each worst case in hexadecimal (`WORST` lines). References are double-double (106
bits) at normal scales and, for the exact predicates, exact values, subnormal-scale lifts and
projections and caller-matrix deviations, an independent big-integer oracle in the test.
Errors at subnormal scale are measured in units of `2^-1074`, every difference of doubles
formed exactly.

`D` is the distance of the point from the frame's origin (for a transform, `|p|`), `X` the
largest coordinate size of every point involved (inputs, intermediates, results, the origin
or translation), `ulp(X) = 2^(ilogb(X) - 52)`.

| Id | Guarantee | Domain, units | Bound (kind) | Reasoning | Check | Verified: worst, case |
|---|---|---|---|---|---|---|
| V1.1 | Round trips: `|lift(project(p)) - p|`, `|project(lift(q)) - q|` | frames and points inside the domain, subnormal coordinates included; length | derived: `36 u D + 2 ulp(X) + 2^-1071`; hence `epsL / 8` when `D <= 2^11 M`, otherwise `epsL / 16 + 36 u D`, for any box of work (inside the domain) holding the point in both coordinate systems | The derived axes have `|AᵀA - I|` entries `<= 8u`, so `‖AAᵀ - I‖ <= 16u`; a projection errs by `<= 6.2 u D` (one rounded difference, three-term dot products), a lift by `<= 5.2 u D` before its last addition, which rounds once at the size of the coordinates (`<= sqrt(3)/2 ulp(X)` per rounding at `X`): `28 u D + sqrt(3) ulp(X)`. Each of the two matrix–vector products adds `< 2^-1072` of underflow (section 4.5). `36 u D <= 2^-36 M <= epsL / 16` when `D <= 2^11 M`, and `2 ulp(X) + 2^-1071 <= epsL / 16` | `t_geometry3` V1.1: random frames with wild normals and hints (components `2^-1074` to `2^1020`), origins near and at `2^40`, features of `2^-10` at `2^40`, scales `2^-200` to `2^200` (t1Frames); origins, points and offsets of subnormal size, `k 2^(-1074 + s)` with `|k| < 2^30`, `s <= 40`, normals and hints of any size, errors in units of `2^-1074` (t1Tiny, with two fixed inputs as cases -1 and -2) | `project(lift(q))` 0.4275 (2.09e-4, the final rounding at `X = 2^40` with `D` near `2^-10`): t1Frames seed 20261217 case 772502; `lift(project(p))` 0.3464 (subnormal scale, 2.8 units of `2^-1074`): t1Tiny seed 20261234 case 160575; at normal scales `lift(project(p))` 0.1694: t1Frames seed 20261217 case 935491; `epsL` forms 0.0011; the fixed frame of subnormal normal (t1Tiny case -2): 0.3000 (3 units of `2^-1074` against 10) |
| V1.2 | Axis-aligned frames (normal and hint along signed axes, any power-of-two lengths): axes exactly the signed unit axes; lift and project exact; round trips bit for bit with origin 0, or with origin and points integers below `2^40` | as stated; count | derived: exact (0 inexact) | Products by 0 and ±1 and sums with zeros are exact; with integers below `2^40` every sum is exact | V1.2: 24 axis pairs, 40 scales each per run | 0 inexact |
| V1.3 | Derived axes: `max |AᵀA - I|`; `det A > 0`; `z` along the normal; `x` along the exact perpendicular part of the hint | normals and hints finite, non-zero, not collinear; any sizes; dimensionless, radians | derived: `8u` per entry; `z` within `2u`; `x` within `12u` (whatever the angle between hint and normal) | `z` by V4. The perpendicular part is exact before one rounding per component (`<= 1.8u` in direction), normalised (`2u`), its part along `z` (`<= 6u`) removed once and normalised again (`2u`): `<= 12u`. Diagonal entries `|a|² - 1` are twice the `4u` of V4.2; off-diagonal entries are the rounding of the Gram–Schmidt step and of `z × x` | V1.3: hints at angles `2^-1` to `2^-60` from the normal, one ulp off it, a power-of-two multiple plus one ulp, wild components | `AᵀA - I`: 0.6215 (4.97u): t1Axes seed 20261224 case 966184; `x`: 0.1748 (2.10u): t1Axes seed 20261221 case 516616; `z`: 0.4140 (0.83u): t1Axes seed 20261221 case 612062 |
| V1.4 | Lift against the exact `o + Aq` of the stored axes; a vector against the exact `A v` | as V1.1; length | derived: `6 u D + ulp(X) + 2^-1072`; a vector `6 u |v| + 2^-1072` (no translation) | Three-term dot products `<= 5.2 u D` and `< 2^-1072` of underflow; one final addition `<= sqrt(3)/2 ulp(X)`; a vector has no addition | V1.4 (t1Frames, double-double reference; t1Tiny, big-integer reference) | 0.8550 (the final rounding at `X = 2^40`): t1Frames seed 20261217 case 772502; a vector 0.4310: t1Frames seed 20261220 case 911254 |
| V1.5 | Projection against the exact `Aᵀ(p - o)`; a vector against the exact `Aᵀ w` | as V1.1; length | derived: `7 u D + 2^-1072`; a vector `6 u |w| + 2^-1072` (the origin not subtracted) | One rounded difference (`u D`; exact where it is subnormal), three-term dot products (`5.2 u D`) and `< 2^-1072` of underflow | V1.5 (as V1.4) | 0.5457 (subnormal scale): t1Tiny seed 20261235 case 407567; at normal scales 0.2748: t1Frames seed 20261222 case 548921; the fixed inputs at `p = (1, 0, -1) 2^-1074`: 0.3282 with the subnormal normal (t1Tiny case -2), less with the normal (1, 2, 3) (case -1); a vector 0.4453: t1Frames seed 20261218 case 513823 |
| V1.6 | Frame transforms (section 2.2): `toWorld()` is `R = [x y z]`, `t = o` bit for bit; `toLocal()` is `inverse(toWorld())` bit for bit, its translation the projection of the world origin, and `OutsideDomain` when that translation leaves the domain; `apply(toWorld(), q)` is `lift(q)` bit for bit and `toLocal()` takes it back within V2.2; the vector forms of `lift` and `project` are the rotations of `toWorld()` and `toLocal()` bit for bit; frame equality (section 2.1) compares origins and axes | frames inside the domain; count | derived: exact (0 wrong) | The same products in the same order; `inverse` forms the transpose and `-Rᵀ t` as `toLocal` does | V1.6: random frames (t1FrameTransforms), the vector forms over every frame of t1Frames, a frame at `(2^250, 2^250, 2^250)` refused and one at `(2^250, 0, 0)` accepted, frames one ulp apart in origin and with the hint reversed | 0 wrong |
| V2.1 | `|compose(A, B)(p) - A(B(p))|` | transforms and points inside the domain, subnormal coordinates included; length | derived: `64 u (|p| + |tA| + |tB|) + 2 ulp(X) + 2^-1070` | The product of the rotations errs by `<= 3u` per entry, its re-orthonormalisation moves it by at most its deviation (`<= 16u` in norm); each application `<= 5.2u` times the size of the point plus one final rounding; the composed translation `5.2 u |tB| + u |t|`. Summed: `< 60 u (|p| + |tA| + |tB|) + sqrt(3) ulp(X)`; four matrix–vector products (two applications on each side, the composed translation counted with the composed application) add `< 4 · 2^-1072.6 < 2^-1070` of underflow | V2.1: random axes and angles `|θ| <= 8π`, translations and points at `2^-100` to `2^205` (t2Transforms); rotations about subnormal points applied to subnormal points (t2Tiny, with a fixed input as case -1) | 0.2833 (subnormal scale): t2Tiny seed 20261235 case 812011; at normal scales 0.1027: t2Transforms seed 20261225 case 638847 |
| V2.2 | `|inverse(T)(T(p)) - p|` | as V2.1; length | derived: `64 u (|p| + |t|) + 2 ulp(X) + 3 · 2^-1072` | `RᵀR - I <= 16u` in norm, two applications, the rounded `-Rᵀ t`: three matrix–vector products | V2.2 (t2Transforms, t2Tiny, and `toLocal()` after `toWorld()` in t1FrameTransforms) | 0.5449 (subnormal scale): t2Tiny seed 20261237 case 976657; the fixed input (t2Tiny case -1, `sqrt(5)` units of `2^-1074` against 8.0): 0.2795; at normal scales 0.0900: t2Transforms seed 20261223 case 908142 |
| V2.3 | A chain of `n` compositions against the `n` transforms applied one at a time | as V2.1; length | derived: `n (64 u (P + 2 Σ|t_i|) + 2 ulp(X) + 2^-1070)`, `P` the largest point along the chain | Each step adds one V2.1 error and carries the earlier ones through a rotation (norm `1 + 8u`): linear growth | V2.3: chains of `2^10` at three scales, 8 points each | 2.6e-5 of the bound: t2Chains seed 20261220 case 4 |
| V2.4 | Every transform made (`rotation3`, `compose`, `inverse`, chains of `2^10`, caller matrices): `max |RᵀR - I|`; `det R > 0` | dimensionless | derived: `16u` per entry, after any number of compositions | Two Gram–Schmidt passes on the columns as V1.3 (`8u`); the transpose of an inverse keeps the entries; composition re-orthonormalises, so nothing accumulates | V2.4 | 0.3229 (5.17u, an inverse): t2Transforms seed 20261220 case 813538 |
| V2.5 | Caller matrices: accepted at deviations near `2^-34`; refused beyond `2^-32` (`NotOrthonormal`), when reflected (`LeftHanded`) or singular (`CollinearAxes`); the reported deviation of any finite matrix within the bound of the exact one, `+infinity` only where the exact deviation is beyond the doubles, never NaN | caller doubles, any finite size; count, dimensionless | derived: exact decisions (the determinant sign); the deviation within `4u + 5u dev + 2^-1072` (`dev` the exact deviation), so the deviation test is exact except within about `4u` of `2^-32` | A three-term dot product of columns errs by `<= 3.0001u Σ|c_ik c_jk| <= 3.0001u (1 + dev)` (`Σ|c_ik c_jk| <= |c_i||c_j| <= max(|c_i|², |c_j|²) = 1 + d_ii`), the subtraction of `δ_ij` adds `u` of its result: `<= 3.01u + 4.01u dev`; underflow `3 · 2^-1075`. Entries beyond `2^500` are scaled by `2^-e` (`e` the exponent of the largest) and the dot products by `2^2e` back, exact or overflowing to `+infinity`; underflow of the scaled small entries costs `<= 3 · 2^-1075 2^2e <= 2^-1072 (1 + dev)` since `dev >= 2^2e - 1` | V2.5: perturbed rotations against the integer determinant oracle and a double-double deviation (t2Matrices); rotations scaled by `2^-600` to `2^600`, perturbed in one entry, entries of every size `2^-1074` to `2^1023` with zeros, columns whose products overflow (the matrix `(1e300, -1e300, 0; 1e300, 1e300, 0; 0, 0, 1)` as case 4) against the exact deviation in big integers (t2Deviation) | 0 wrong decisions (t2Matrices; t2Deviation, about 3.1 million of its 8 million matrices with a deviation beyond the doubles, each reported `+infinity`, none NaN); deviation 0.6717 (2.7u): t2Deviation seed 20261238 case 265346 |
| V2.6 | `rotation3(axis, θ)` against the exact rotation of the exact unit axis; the right-hand rule | `|θ| <= 8π`, any finite non-zero axis; dimensionless | derived under A1 (section 4.6): `32u` per entry | Unit axis by V4; `cos`, `sin`, `sin(θ/2)` within `2u` (A1); Rodrigues' entries `<= 12u`; re-orthonormalisation moves them by at most their deviation (`<= 16u`) | V2.6: random and wild axes, angles to `8π` and down to `2^-60` | 0.2056 (6.6u): t2RotationAccuracy seed 20261223 case 31231 (axis `-0x1.bb249ba5f782cp+19 -0x1.5b106472f9bep+19 0x1.3314b2ee255ep+18`, angle `-0x1.628cdf4015bc5p+4`) |
| V2.7 | Distances: `| |T(p) - T(q)| - |p - q| |` | as V2.1; length | derived: `8 u |p - q| + 6 u (|p| + |q|) + 2 ulp(X) + 2^-1071` | `R` preserves lengths within `8u`; each application errs by `5.2u` times the size of its point plus its final rounding and `< 2^-1072` of underflow: the rounding is relative to `|p|` and `|q|`, not to `|p - q|` | V2.7: close pairs (`2^-30` apart relative) and far pairs (t2Transforms); subnormal pairs (t2Tiny) | 0.7015: t2Transforms seed 20261223 case 864456 |
| V3 | Exact predicates on caller doubles: V3.1 side of a point against a plane (and each stage of the evaluator alone), V3.2 crossing, parallel, anti-parallel, coincident and opposite coincident planes, V3.3 a line against a plane (crossing, missing, parallel, in the plane), V3.4 a hint collinear with the normal (`makeFrame`, `parallel`), V3.5 handedness of three axes (`handedness`, the three-axis `makeFrame`), V3.6 zero and non-finite vectors refused | any finite doubles of the domain (normals of any finite size, subnormal components included); count | derived: exact (0 wrong answers) | Each is the sign of a sum of at most six products of two or three caller doubles (section 4.5): the double filter answers only on a proven sign, the integers otherwise | V3.1 to V3.6 against an independent big-integer oracle in the test, with coordinates from a pool of exact-zero makers and extremes (`2^±250`, `2^±1000`, `2^-1074`), points constructed exactly on planes and one ulp off, exactly coplanar triples, power-of-two and threefold multiples of normals | 0 wrong answers in 160,080,000 cases of each check on the five platforms of the long parts (section 5.1), among them 49,002,950 points exactly on a plane, 116,254,276 parallel pairs of planes (39,196,055 coincident), 13,563,511 lines in a plane, 59,097,354 collinear hints and 4,472,263 coplanar triples |
| V4.1 | `norm(v)` against `|v|` | any finite non-zero vector, components `2^-1074` to `2^1023`; dimensionless, length | derived: `3u |v|` relative where `|v| >= 2^-1022`; `3u |v| + 2^-1075` below | Scaling by a power of two to the largest component is exact; three squares and two sums `<= 3u` relatively, the square root halves it and adds `u`: `2.5u`; below `2^-1022` the result is rounded once more at its own size | V4.1: wild and random vectors | normal: 0.7186 (2.16u): t4Norms seed 20261228 case 27221 (v `0x1.b2de25971099ap+120 0x1.1ae545ba40dbcp+120 -0x1.b28ed3ae5876p+116`); below `2^-1022`: 0.99998 (the final rounding of a subnormal norm): t4Norms seed 20261230 case 236775 (v `0x0.0000097e81217p-1022 0x0.000039f4ea4bap-1022 0x0.000010781b2e2p-1022`) |
| V4.2 | `| |unitVector(v)| - 1 |` | as V4.1; dimensionless | derived: `4u` | `2.5u` from the length, `u` per quotient | V4.2 | 0.6409 (2.56u): t4Norms seed 20261225 case 6183 |
| V4.3 | Direction of `unitVector(v)` | as V4.1; radians | derived: `2u` | The common factor does not turn the vector; each quotient rounds by `u` | V4.3 | 0.4142 (0.83u): t4Norms seed 20261225 case 184187 |
| V4.4 | `distance(a, b)` against `|a - b|` | points inside the domain; length | derived: `4u |a - b|`; `+ 2^-1075` below `2^-1022` | One rounded difference per component (`u`), then V4.1 | V4.4: near and far pairs, differences down to subnormal | normal: 0.6431 (2.57u): t4Norms seed 20261226 case 589388; below `2^-1022`: 0.9999: t4Norms seed 20261228 case 858618 |
| V4.5 | `signedDistance(plane, q)` against `n·(q - point) / |n|` | plane and point inside the domain, normal of any finite size; length | derived: `11 u |q - point| + 2^-1070` | Unit normal within `6u` (V4.2, V4.3), the difference `u`, the dot product `3u`; subnormal products | V4.5; its sign agrees with the exact `sideOf` wherever the distance exceeds the bound | 0.3281: t4Norms seed 20261230 case 382247 |
| V4.6 | Exact sums of products formed and rounded once (the volume of section 4.5): areas to `2^502` times thicknesses to `2^251`, subnormal areas, slabs one ulp thick, volumes below `2^-1022`, holes cancelling material; correct rounding where only bits far below the 64 kept decide a tie | up to 32 products of up to three doubles; length³ | derived: `2^-53 |V|`; `2^-53 |V| + 2^-1075` below `2^-1022`; correctly rounded | Integer sum, its top 64 bits with a sticky bit for every bit below them (so the conversion to 53 bits rounds as the exact value would), scaled; a subnormal result rounds once more | V4.6 against the big-integer oracle; ties `m + ulp(m)/2 ± d` with `m` of even last bit and `d` 12 to 500 bits below the 64 kept, which must round to the next double and to `m` | normal: 0.99997 (correct rounding reaches half a unit, `2^-53 |V|` in the limit): t4Volumes seed 20261229 case 468965; below `2^-1022`: 0.99999: t4Volumes seed 20261231 case 301214; ties broken below the kept bits: 0 wrong |
| V5.1 | An invalid request and a valid empty result differ: `bounds3` of no points is `Ok` with an empty box, of a NaN or of `2^251` `InvalidInput` without a value; every entry point refuses NaN, infinities, coordinates beyond `2^250` (the next double after `2^250`) and results that would leave the domain (`toLocal` of a frame at `(2^250, 2^250, 2^250)` among them); `tolerance3`, `minTolerance3` and `tolerances3` refuse a box holding a NaN or an infinity also when it is empty (V5.7); a default `Result3` holds no value and is not `Ok`; a line that misses a plane is `Ok`, `Missing` | every entry point of `geometry3.h`; count | derived: exact | Structural | V5.1 | 0 wrong statuses |
| V5.2 | Determinism: the same calls twice give the same bits | count | derived: exact | No state; `-ffp-contract=off` | V5.2 | 0 differing bits |
| V5.3 | Nested reports (section 3, rules 2 to 4): every report kept with its slab and operation, every counter summed (`chordedArcs`, `chordEdges`, `fanTies`, `kernelResiduals`, `droppedSlivers`, `bypassedContours`, `doubtfulFaces`, `rejectedEdges`) and `eps`, `bias`, `attempt`, `maxWeld` the largest, `Repaired` carried, `Fallback` refused before use (`NumericFailure`, `NestedFallback`, slab and operation named, value removed), the first failure kept | count | derived: exact | Structural (`src/geometry3/nested3.h`) | V5.3 with the report of a real planar union and injected `Repaired`, `Fallback`, `InvalidInput` reports, every counter of the injected reports distinct and nonzero | 0 wrong |
| V5.4 | The planar domain is checked first (`PlanarDomain`, a rectangle `2^251` wide); a nested `InvalidInput` after the check is `NumericFailure`, `NestedInvalidInput` | count | derived: exact | Rule 5 | V5.4 | 0 wrong |
| V5.5 | Power-of-two scaling by `2^k`, `k` in {-300, -37, 1, 13, 200}: lengths scale exactly; axes, rotations and sides do not change | inputs and results normal doubles inside the domain; count | derived: exact | Every rounding commutes with scaling by `2^k` while no result is subnormal or beyond the domain; unit vectors and the exact perpendicular part do not depend on the scale of the origin | V5.5: frames, projections, lifts, rotations about points, compositions, inverses, signed distances, sides | 0 inexact outputs |
| V5.6 | Eight threads at once give the results of one, bit for bit | count | derived: exact | No mutable global state | V5.6: 8 threads, 5 repetitions each, of a workload that includes decisions only the exact integer stage makes (a point exactly on a plane of integer data, two coincident planes) | 0 differing bits |
| V5.7 | The tolerances (section 4): `tolerance3` and `minTolerance3` are the rule with the exact `M`; `tolerances3` gives the length, the angle (automatic and with a caller `eps`) and parameter 0; boxes at a power of two decided exactly; a valid box without an extent (one point, empty) is `Ok` with 0, and `tolerances3` gives it the caller's `eps` as length; a box with a NaN or an infinity (an empty one included), a coordinate beyond `2^250`, a half diagonal beyond `2^250` or below `2^-250`, and an `eps` outside the domain refused with no value | boxes `2^-240` to `2^248`; count | derived: exact | The rule; `M` in integers next to a power of two; the coordinates checked before emptiness | V5.7 | 0 wrong |
| V5.8 | The tolerances each primitive reports (section 4.4): the length `tolerance3` of the box of the points read and written, the angle `2^-32` or 0 as listed there, the parameter 0 | primitives inside the domain; count | derived: exact | Structural | V5.8: every entry point of `geometry3.h` at scales `2^-40` to `2^40` | 0 wrong |

### 5.2 Analytical paths (`path3.h`)

Every row of this section is **verified**: `t_path3` measured it, in the default suite (2,000
random cases of the evaluation, split and assumption sections, fewer of the costlier ones) and in
the long parts `t_path3_long` and `_1` to `_7` (50 times the cases, seeds 20261317 + 100 i for
part i, label `long`, configuration Long), with no violation, on the platforms of section 8.
The sections t6Assumptions, t6Evaluate, t6Mismatch, t9Bounds, t10Lines, t10Circular, t13Planar
and t14Tessellate pass their eight long parts on Linux x86-64 glibc GCC 15.3, Linux x86-64
glibc GCC 11.4, Alpine Linux x86-64 musl GCC 13.2, Linux ARM64 glibc GCC 13.3 and macOS ARM64
Apple Clang 21; their "Worst" is the largest fraction of the bound over those five platforms,
with the platform and the case. The rows of split, join, paths, contacts at the ends and the
oblique helix (V8, V8.5, V11, V12) report the eight long parts on Windows x86-64 MinGW-w64
GCC 13.1. Counts are per platform (the platforms draw slightly different cases where the generator calls `cos` and
`sin`). A case is named by its section, the section's seed and the case number; the section
seed is the run's seed plus the section's offset (t6Assumptions +0, t6Evaluate +1, t8Split +2,
t9Bounds and t9Circles +3, t10Lines and t10Circular +4, t12Oblique +5, t13Planar +6,
t14Tessellate +7, t6Threads +8, t8Paths +9, t6Mismatch +10, t11Ends +11; the fixed sections
t8Fixed, t11Fixed and t13Fixed have no seed), so `t_path3 <run seed> 100000` reproduces it; the test prints the doubles of each worst case in hexadecimal (`WORST` lines).
References are double-double (106 bits) evaluated from the stored doubles, and an independent
integer oracle for the exact contacts of V10.

`u = 2^-53`. For a segment, `R`, `Θ`, `h`, `β`, `k` are those of section 2.3, `L` its exact
length, `μS = R - |S_uv - c|` (0 for the builders), `X` the largest coordinate size of the point
and the stored ends, `D` the distance of the local point from the frame's origin, `epsL`, `epsA`
and `epsT` the tolerances the operation reports (section 4: the box of work is the segment's
local box united with its world box; `epsT` is `epsL / L` rounded down to a power of two), and

```text
E_loc = 256 u (|μS| + R min(Θ, 2) + |h|) + ulp(X) + 2^-1060     arcs and helices
E_loc = 4 u |E - S| + ulp(X) + 2^-1060                          lines
E     = (1 + 2^-40) E_loc + 6 u D + ulp(X) + 2^-1072            world (the V1.4 lift; E_loc in the
                                                                 world frame itself)
```

the evaluation bound. Since `R`, `|h|`, `|μS| <= 2M` and `epsL >= max(M 2^-32, 32 ulp(X))`,
`E <= epsL / 4 + 36 u D` (and `E <= epsL / 8 + 6 u D` when `D <= 2^11 M`).

| Id | Guarantee | Domain, units | Bound (kind) | Reasoning | Check | Verified: worst, case |
|---|---|---|---|---|---|---|
| V6 | Evaluation `pointAt`: `|P(t) - P*(t)|` against the exact curve of section 2.3 lifted through the stored axes; the stored ends returned bit for bit where the exact curve passes through them; unit tangent `tangentAt` against the direction of `P*'(t)` | t in [0, 1], segments and frames inside the domain; length; radians | derived under A1, A2: `E` (above), hence `epsL / 4 + 36 u D`; ends exact (`S` at 0 when `μS = 0`, `E` at 1 when `|E_uv - c| = R`, both ends of a line); tangent `256 u` radians | Local form relative to the start, `P = S + (μS - 2R sin²(ψ/2)) X + R sin ψ Y`, `w` from the nearer end: the turning angle `ψ = Θ t` is formed as `2π̃ frac(k t) + β t` with `k t` split exactly (TwoProduct) and its fraction exact, so `|ψ| < 4π` errs by at most `16u ψ + 4u`; `β` is the `atan2` of the correctly rounded cross and dot products of the exact radius vectors, its quadrant decided exactly (relative error `<= 8u`); `X` is one exact difference rounded and normalised (V4: `2u` in direction); `μS` is the correctly rounded `|a - c|² - |S - c|²` over `R + |S - c|`. Each of `sin ψ`, `sin(ψ/2)` errs by `2u` relatively for small arguments and `2u` absolutely otherwise (A1), so every term errs by at most `64u` times `|μS| + R min(|ψ|, 2)` (the terms `R sin ψ`, `2R sin²(ψ/2)` are at most `R min(|ψ|, 2)`) and the axial part by `2u |h|`; the final sums with `S` round at the size of the coordinates (`ulp(X)`); the factor 4 in 256 is margin. Lines: one product and one sum from the nearer end. The lift adds V1.4. The tangent is `R Θ (-sin ψ X + cos ψ Y) + h N`: the same angle errors, `<= 64u` in direction | `t_path3` V6.0 (A1 to A3 on this platform: `sin`, `cos`, `atan2`, `acos`, `hypot`, `tan`), V6.1 (double-double reference evaluated from the stored doubles, independent of the library: random lines, arcs, helices, near-full turns, whole turns with a small extra turn, flat arcs of radius up to `2^30` times their chord, up to 16,383 turns, split pieces whose ends lie off the circle, offsets up to `2^20` times the curve, random and far frames), V6.2, V6.3 | V6.1 0.8660 (Linux x86-64 glibc GCC 11.4; the final rounding at `X` dominates for a curve far from the origin): t6Evaluate seed 20261718 case 95781; within `epsL / 4 + 36 u D` 0.0198: t6Evaluate seed 20261918 case 24163; V6.3 0.0954 (24u): t6Evaluate seed 20262018 case 94794; V6.2 0 wrong in 856,106 ends; V6.0 worst on any platform A1 `sin` relative 1.13u (macOS ARM64), absolute 0.87u (macOS ARM64 `cos`); A2 `atan2` 1.46 ulp (Alpine Linux x86-64 musl), `hypot` 1.18 ulp (macOS ARM64), `acos` 0.92 ulp (macOS ARM64); A3 `tan` 2.69 ulp (macOS ARM64), at most 0.81 ulp elsewhere |
| V6.4 | An invalid request and a valid empty result differ: non-finite and out-of-domain points, zero length (equal ends without a turn among them), a centre at an end (`ZeroRadius`), turn counts `-1` and `2^14` (`TooManyTurns`), parameters outside `[0, 1]` and NaN, a split at 0, a trim of no length, a negative arc length, a zero plane normal are `InvalidInput` without a value; a plane that misses is `Ok` and empty; a gap in a path is `Discontinuous` with its index; caps on segments, turns, contacts and tessellation chords give `ResourceLimit` before allocation (contacts against the most the case can have: 1 for a line or a plane perpendicular to the axis, `2(k + 1)` for an arc or a plane parallel to the axis, `2(k + 3) + 1` for an oblique plane; a path's chords counted as chords, its closing chord included, and its contacts as reported, each count accepted at the cap); the centre's axial coordinate not read by `arc3`; canonical forms (a line for zero sweep with rise, an arc for zero rise, a helix for a rise of `2^-1000`, a line along the axis for equal planar ends without a turn) | every entry point of `path3.h`; count | derived: exact | Structural | `t_path3` V6.4, with a helix of 1,000 turns (2,000 crossings with a plane through its axis; one contact with a perpendicular plane under a cap of 1), an arc under a cap of 2, a path whose cap is used up exactly by its first segment, a circle of two arcs (8 chords) and ten lines under chord caps 1 to 12 | 0 wrong |
| V6.5 | Determinism, and eight threads at once give the results of one bit for bit | count | derived: exact | No mutable state | `t_path3` V6.5: 8 threads, 3 repetitions each, of evaluation, bounds, contacts and splits | 0 differing |
| V6.6 | The end mismatch `arc3` reports, `| |S_uv - c| - |E_uv - c| |`, against the exact value | builders inside the domain; length | derived: `8 u` of the exact value `+ 2^-1060`; 0 exactly when the distances are equal | The difference of the squared distances is an exact sum of products rounded once; each distance is one rounded difference per coordinate and a norm (V4); the quotient rounds once | `t_path3` V6.6: random ends with mismatches down to `2^-40` relative; ends on one circle of integer data at scales `2^-30` to `2^30` | 0.4997 (4.0u, Linux ARM64 glibc GCC 13.3): t6Mismatch seed 20261627 case 96307; 0 nonzero on 52,586 circles of integer data |
| V7 | Length: `|length - hypot(R Θ, h)|`; arc-length lookup `parameterAt(d)`: `|L* t - d|` | segments inside the domain; length | derived under A2: `32 u L` (lines `8 u L`); lookup `34 u L` | `R` is a rounded difference and a norm (`4u`), `Θ` within `16u` (as V6), their product `u`, `hypot` 2 ulp: `< 24u`; a line is one norm (V4.4). The speed is constant: `t = d / length`, one division more | `t_path3` V7.1, V7.2; V7.3 the first demonstration: each half of `R = 10`, `θ = 6π`, `h = -12` split at `Z = -6` has length `hypot(30π, 6) = 94.43857242133863` | V7.1 0.1802 (Alpine Linux x86-64 musl GCC 13.2): t6Evaluate seed 20261618 case 97484, lines 0.2500: t6Evaluate seed 20261818 case 46247; V7.2 0.1696: the same case; V7.3: 94.43857242133862 for both halves (0.0146 of the bound) |
| V8 | Split, trim, join and reverse (section 2.3): the split point is `pointAt(t)` and shared by the pieces bit for bit; `split == (trim(0, t), trim(t, 1))`; a split at a level has that axial coordinate bit for bit; the pieces of an arc or helix are arcs or helices; each piece's exact curve within `E (1 + |h| / (R Θ))` of the original's at the same turning angle; the turning angles add up exactly, and the joint lies within `8E` of the original across its pitch, so every accepted split and split at a level joins back: `join(split(s)) == s` bit for bit (a planar bulge, which the pieces do not carry, excepted); `reversed(reversed(s)) == s`, `reversed` negates a planar bulge, and the reversed segment's exact curve is the original backward; a split refused only within rounding of an end in turning angle (`InvalidInput`: a line's point rounds onto the end, `ZeroLength`, or the point onto the end's ray with no whole turn between or beyond it, `BadParameter`), its shorter piece then shorter than `π E (1 + |h| / (R Θ))` (a split at a level: `2π E (1 + |h| / (R Θ))`), and the trims refused with it; for `R` below `E` (`2E` at a level) the point can round onto the axis, `NumericFailure` (`ZeroRadius`) | t in (0, 1); levels strictly between the ends; length; count | derived: exact (shared point, level, turns, join, reversal); pieces `E (1 + |h| / (R Θ))`; refused pieces `π E (1 + |h| / (R Θ))`, at a level `2π`; joint across the pitch `8E` (`join` accepts `epsL + 8E`) | The split point is one V6 evaluation, within `E` of the curve (a split at a level within `2E`): its angle from the start differs from `Θ t` by at most `(π / 2) E / R`, and by at most `π <= π E / R` when `E >= R` (at a level `π E / R` and `2π E / R`), which moves the piece's axial interpolation by the slope `|h| / (R Θ)` times that; a refused piece turns at most that angle, so its length is at most `R sqrt(1 + slope²)` times it. The pieces keep `c`, `a`, `dir`; the carry is an exact comparison of rays (section 2.3). The joint's misfit across the pitch is at most `sqrt(4 + 4π²) E` (section 2.3), independent of the slope, so steep helices of small radius far from the origin join back. First demonstration: the `Z = -6` split of `R = 10`, `θ = 6π` (`k = 3`), `h = -12` from (10, 0, 0) about +Z is at `t = 1/2`, the point (-10, 1.2246e-15, -6), each piece one and a half turns (`k = 1`, `β = π - ε` and `β = π + ε` with the carry), and `join` gives the original bit for bit | `t_path3` V8.1 to V8.3 (random segments of every family, a quarter of them `2^1` to `2^30` times their size from the origin, steep helices of radius `2^-30` to `2^-7` of their rise, lifted planar arcs with their bulges; parameters down to `2^-70` from either end, splits at random levels; the joint's exact misfit across the pitch against `8E`), V8 fixed (two helices of radius `10^-3` and `10^-4` at `10^5` and `10^4` from the origin, rise 10, one turn, split at 999 parameters and 999 levels each and joined back; a split point that rounds onto the ray of the end; the reversed bulge of a lifted circle), V8.4 (the first demonstration; also `examples/helix_split`, the test `example_helix_split`) | V8.2 0.6716: t8Split seed 20261819 case 97989, lines 0.8120: t8Split seed 20261319 case 54513; refused pieces 0.2009 of `π E (1 + slope)`: t8Split seed 20261519 case 81387 (48,922 refusals), at a level 0.0963 of `2π E (1 + slope)`: t8Split seed 20261619 case 34756; a point on the axis for a radius at most 0.5000 of `E` (29 cases; at a level 0.2500 of `2E`, 14); the joint across the pitch 0.0959 of `8E`: t8Split seed 20261619 case 58205 (1,054,712 joints); 0 wrong in 751,049 splits, 398,140 splits at a level and 15,984 fixed splits (every one joined back); the demonstration point 1.22e-15 from (-10, 0, -6) |
| V8.5 | Paths: `length` within `(n + 1) u` of the sum of the segments' lengths; `bounds3`, `pointAt`, `intersect` (with the path's tolerance) and `tessellate` equal to the segments' results bit for bit (contacts in order with their segment index, a contact at a joint once from each segment that has it; the polylines joined, a shared joint point once); the contacts cap and the chord cap accept the count itself and refuse one below; `reversed` reverses order and segments, twice the path; `transformed` keeps every segment's data bit for bit and composes the frame, its points within `E` of the exact curve in the composed frame and within `64 u D + E + E'` of the transformed points | continuous paths of up to 6 segments, closed and open; count, length | derived: exact (structure), V6 and V2.1 (points) | The path operations call the segment operations with the path's tolerance; `transformed` changes only the frame | `t_path3` V8.5 (with both caps at the count and one below) | transformed paths against the exact curve 0.8353: t8Paths seed 20261326 case 11576; against the transformed points 0.0526; 200,008 paths, 598,197 contacts, 400,016 cap checks; 0 wrong |
| V9 | Bounds `bounds3`: the box contains the exact curve; each face within `epsL / 2 + 12 u D` of an exact extremum | segments and frames inside the domain; length | derived under A1, A2: containment exact; faces `epsL / 2 + 12 u D`; a line in its own frame: the box of its ends, exact | A world coordinate along the curve is `C + ρ cos(ψ + φ) + e ψ` (a sinusoid plus a linear drift from the rise): its stationary angles are `-φ ± acos(-e/ρ) + 2πj`; values at successive stationary angles of one family differ by `2π e`, so only the first and last of each family can be extreme. Each computed stationary angle is enclosed within `δψ` of its error (A1, A2, the errors of `ρ`, `φ`, `e`); the coordinate there is evaluated (V6) and widened by `E` and by `min(ρ δψ² / 2, 2.5 ρ δψ)` (the value at a computed stationary point is second order in its error); the ends likewise; then one step outward. A face is therefore at most `2E` plus that allowance from an exact extremum | `t_path3` V9.1 (double-double extrema of every world coordinate, found on a grid and bisected on the derivative, and dense samples), V9.2, V9.3 (known extrema: circles in tilted frames, whose extent in a world coordinate `i` is `R sqrt(1 - n_i²)` about the origin; the demonstration helix, box `[-10, 10]² × [-12, 0]`) | 0 outside; V9.2 0.0758: t9Bounds seed 20261720 case 1524; V9.3 circles 0.0003, the demonstration box 0.0005 |
| V10 | Exact contacts with a plane given in the path's local coordinates by caller doubles: lines; arcs against any plane; helices against a plane perpendicular to the axis (the normal along it exactly) or parallel to it (no axial component exactly): classification (crossing, tangent, coincident, none), the number of contacts (one per visit, over the `k` turns), contacts at the ends at `t = 0` or 1 exactly, and `t = 0` or 1 only for those | count | derived: exact | Line: the exact signs of the plane function at the ends. Perpendicular plane: `w(t)` is linear, so the level is compared with `S.w` and `E.w`. Arcs and parallel planes: the plane meets the circle's plane in a line; with `D0` the plane function at the centre, `m` the normal's planar part and `Δ = R²|m|² - D0²` (exact), the roots are the directions `-D0 m ± sqrt(Δ) J m`, and their positions against the ends' rays are signs of `x + y sqrt(Δ)` with `x`, `y` exact (dyadic arithmetic); `Δ = 0` is a tangency; an arc in a perpendicular plane through it is coincident | `t_path3` V10.1 to V10.4: small-integer data scaled by `2^-30` to `2^30` against an integer oracle in the test, with Pythagorean radii, planes through an end, tangent planes (the normal along a radius), whole turns; V10.5: a path of a line and a quarter arc at scales `2^-250` to `2^-196` (automatic tolerance below `2^-250`, handed to the segments as 0, section 4.1) against `x = 2 S`: one contact each, the line's at `t = 1/2` | V10.5 0 wrong (55 scales); V10.1 to V10.4 0 wrong in 3,188,086 cases (3,532,004 contacts, 274,914 tangent, 1,042,118 at an end, 2,165 coincident, 869,425 whole-turn segments) |
| V11 | Contact parameters of V10: `|t - t*|`; the reported interval `[tLow, tHigh]` holds `t*`; a contact that is not exact at an end reports `t` strictly inside (0, 1) (a computed parameter that rounds to 0 or 1 is moved to the nearest double inside, `tLow` below 1 or `tHigh` above 0), so `t = 0` or 1 always means an exact contact at that end with `tLow = tHigh = t`; parameters nondecreasing; the point is `pointAt(t)` | count, dimensionless | derived: lines `5 u t*` (the exact signs, then `f0 / (f0 - f1)` of correctly rounded values), perpendicular planes `4 u t*`, arcs and parallel planes `40 u t*` (an `atan2` of the root direction, A2, over `Θ`); the point then within `L |t - t*| + E` of the exact contact | One rounding of each exact quantity, then the quotient; a root within `rel t*` of 1 has `t* < 1` exactly (the exact sign at the end is not 0), and `1 - 2^-53` is within `u <= rel t*` of it | `t_path3` V11.1 (with V10), V11.2 (lines against planes through their point at `2^-90` to `2^-1` from an end, and next to it; helices against perpendicular planes at such levels and one ulp past an end; the double-double exact parameter; fixed roots `2^-80` from the end of a line, an arc and a helix) | lines 0 (the quotients of the integer data are correctly rounded); perpendicular 0 (likewise); sinusoid 0.1452 (5.8u): t10Circular seed 20261421 case 349773; 0 wrong intervals and orders; V11.2 0 wrong in 714,020 contacts (227,484 exact at an end, 187,374 inside and within `2^-40` of an end) |
| V12 | Helix against an oblique plane (transcendental): every exact root lies in a reported crossing's bracket `[tLow, tHigh]`; every bracket is at most `epsT / 4` wide and holds a sign change of the exact plane function; where the error bound cannot decide (a tangency, two crossings too close to bracket), the result is `NumericFailure` (`UnresolvedContact`) with the first undecided interval in `tLow`, `tHigh` and no contacts; work capped (`Limits3`) | helices inside the domain, the plane in the path's local coordinates, any frame; dimensionless | derived under A1, A2: no missed root (exact); bracket `epsT / 4` | `f(t) = D0 + a cos ψ + b sin ψ + l t` (`ψ = Θ t`), evaluated within `E_f = 256 u (|a| + |b|) + 16 u (|D0| + |l|) + 2^-1060`; the signs at the ends exact (signs of sums with two square roots). Its stationary points `ψ = -φ ± acos(q) + 2πj`, `q = -l / (Θ A)`, `A = hypot(a, b)`, are enclosed within `δψ = 32u + 4uπ + 2.3 sqrt(dq) + 20u|ψ|` (`dq = 40u|q|`, the error of `q`; the square root from `acos` near ±1). Between enclosures `f` is monotone: a proven sign change is bisected to `epsT / 4`, stopping only on proven signs. On an enclosure of span `d` holding a stationary point, `f` stays within `min(F' r, Θ² A d² + 4 dq F' d)` of its value at the centre (`F' = Θ A + |l|`, first order; second order about the stationary point, or about the least `|f'|` when the computed `q` is within `dq` of ±1): a centre value beyond `E_f` plus that proves no root; a single stationary point with proven opposite signs at the ends of its enclosure holds exactly one root, bisected; anything else is unresolved. An unresolved interval holds a point where `|f|` is at most `2 E_f` (an unproven sign) or a stationary enclosure whose centre value is within `E_f` plus the change, so `|f|` at its middle is at most `2 E_f + F' w / 2` (`w` its width). Work: at most `2(k + 3)` enclosures and 200 bisection steps each | `t_path3` V12.1 to V12.5: both directions, ascending and descending, up to 24 turns, near-full turns, random frames, planes through the curve or near it (a fifth at an end or `2^-50` to `2^-20` from one), tangent planes (rounded) and near-tangent planes (moved `R 2^-8` to `R 2^-30` along the normal, or `R 2^-40` to `R 2^-60`, inside the enclosure of the stationary point); the reference roots in double-double on 256 cells per turn split at the zeros of `f'`; V12.4 the exact `|f|` at the middle of every unresolved interval against `2 E_f + F' w / 2`; V12.5 the library's `f` against the exact one (double-double, from the stored doubles) at random parameters, near both ends and at every reference root, against `E_f` | 0 missed in 1,645,825 reference roots; brackets at most `epsT / 4` (1.0000 of it); 0 without a sign change in 1,371,005 brackets; 76,674 of 400,008 results unresolved, `|f|` at their middles at most 0.0029 of the bound: t12Oblique seed 20261422 case 46641; the planes included 49,943 rounded tangent planes and 49,902 near-tangent planes, 26,681 of them unresolved (of the 25,049 moved `R 2^-40` to `R 2^-60`, 22,495 unresolved, with 86,771 reference roots); V12.5 0.1270 of `E_f`: t12Oblique seed 20261922 case 33304 (4,045,873 values) |
| V13 | Planar paths (section 2.3): lifted and recovered in the same frame, the planar path bit for bit (points, bulges, tags, closed flag) for a path of at least two vertices whose open end vertex carries no bulge or tag (as the planar builders make it; otherwise those two are not carried, and one vertex comes back as none); the lifted arc's exact curve within `6 min(β, 2)(2u M_c + 7u λ w + ulp(X)) + 4u w + 2 ulp(X)` of the planar arc (`M_c` the chord midpoint's size, `λ = |1 - b²| / |4b|`, `w` the chord); recovered in another frame of the same plane: every vertex and every arc within `epsL / 4` of the exact curve; a whole turn as two half arcs (bulge ±1, the second vertex half way round); several whole turns, and an arc whose rounded centre lands beyond `2^250` or on an end of its chord, `Unsupported` (`NotRepresentable`); a helix or an arc about another axis `NotCoplanar`; ends within `epsL` of the level accepted in any frame | planar paths inside the planar domain; length; count | derived: exact (same frame, orientation, whole turn); stated bounds as listed (another frame under A1 to A3) | Same frame: the stored bulge and tag are returned. The lifted centre is the chord midpoint plus `λ` times the perpendicular chord, each rounded (`2u` and `7u` of their sizes); the curve about the rounded centre through `S` deviates by at most a few times the centre error times the turned angle. Another frame: every stored point is carried (V1.4, V1.5) and must lie within `epsL` of the plane, every axis parallel within `epsA`; the bulge is `tan(Θ/4)` | `t_path3` V13.1 to V13.4: random planar paths of lines, half arcs and arcs of bulge up to 2, open and closed, random frames and levels, the other frame of the same plane with its origin moved and its axes turned; fixed: a half circle on the chord from 1 to `1 + 2^-52` (centre rounded onto an end), a level `10^-300` off in the path's own frame, an empty closed path | 0.0453: t13Planar seed 20261923 case 14535; another frame 0.0002: t13Planar seed 20261523 case 12668; 0 wrong |
| V14 | Tessellation (opt-in): every chord within the caller's deviation `δ` of the exact curve at the same parameters (so the curve and the polyline are within `δ` of each other); the ends kept; `n = ceil(Θ / Δ)` chords per arc or helix, `Δ = min(π/2, sqrt(8 (δ - E) / R)) (1 - 2^-40)`, one per line; `InvalidInput` for `δ` outside `[epsL, 2^250]` or not above `2E`; `ResourceLimit` above `Limits3::segments` or `2^30` chords (a path: its chords, a closing chord and a chord at a joint whose ends differ included; the count itself accepted) | caller deviation; length | derived: `δ` | A chord at equal parameters deviates from the curve by at most `R Δ² / 8` (the axial part is linear in the parameter), plus `E` at its vertices | `t_path3` V14.1 (5 points per chord against the double-double curve), V14.2 (the count against the rule with `E <= epsL / 2`), and the deviation reached against the circular sagitta | 1.0000 of the deviation, never above (about 700 million chord points per part; the sagitta reaches the deviation, as designed); counts within the rule |

### 5.3 Layered prismatic solids (`layered_solid.h`)

Every row of this section is **verified**: `t_layered` measured it, in the default suite (400
random cases of each random section) and in the long parts `t_layered_long` and `_1` to `_3`
(10,000 random cases of each random section, seeds 20261417 + 100 i for part i, label `long`,
configuration Long), with no violation, on the platforms of section 8. "Worst" is the largest
fraction of the bound over the long parts on Windows x86-64 MinGW-w64 GCC 13.1, with the case; a case is named by its section, the section's seed and the case number,
the section seed being the run's seed plus the section's offset (t16Queries +0, t17Volume +1,
t17InclusionExclusion +2, t18Random +3, t26Threads +4; the fixed sections t15Build,
t16Separated, t18Fixed, t19Transactions and t27Discipline have no seed), so
`t_layered <run seed> 10000` reproduces it. A random solid stacks up to 14 slabs on levels drawn
from integers, halves and adjacent doubles (`nextafter` of 0, 1 and 3, and two consecutive
subnormal levels above 0), with gaps, touching equal regions and regions of general position
(rectangles, discs and turned polygons of random doubles, discs with an off-centre hole) beside
fixed ones with holes, islands and an island in a hole.

`eps` below is the length tolerance of the operation (section 4.1, the XY box of its operands
at about 10 units: `2^-29`); `P_k` and `C_k` the total length and the number of contours of the
operands' regions over interval `k` of the refinement, `t_k` its thickness.

| Id | Guarantee | Domain, units | Bound (kind) | Reasoning | Check | Verified: worst, case |
|---|---|---|---|---|---|---|
| V15 | Slab invariants of every published solid (section 2.4): sorted, disjoint, `zLow < zHigh`, every region nonempty with status `Ok` or `Repaired`, no two touching slabs with equal regions of the same status; building drops empty regions and merges touching equal ones of the same status only, a run of any length into one slab (levels one ulp apart stay two slabs, equal regions across a gap stay two slabs; regions with the points of one square that differ only in bulges, only in tags, or only in status stay two slabs and take the planar path of every Boolean), and refuses unsorted or overlapping slabs (`NotSorted`, with the slab) and `zLow >= zHigh` (`BadParameter`); every level of a Boolean's result is a stored level of an operand | every operation; count | derived: exact | Levels are stored doubles compared exactly; the refinement merges the two sorted level lists and keeps each value once; a result slab is an interval of it, extended only by merging, so every level comes from an operand; equality is a comparison of stored data, each compared field checked by a pair differing only in it | `t_layered` V15.1 (every solid the test sees: 20,109 per long part), V15.2 (fixed slabs at `1` and `nextafter(1, 2)`, a slab one ulp thick, a gap, an empty region, a run of three, the bulge, tag and status distinctions, refusals), V15.3 (every random Boolean) | 0 wrong |
| V16 | Queries (section 2.4): `sectionAt` and `sectionBelow` select the slab of the half-open rule and return its region bit for bit, also immediately below, at and above every level (`nextafter`); the separated-slab fixture (footprints on [0, 1) and [2, 3): `sectionAt(1.5)` empty, `materialAbove(1.5)` the footprint bit for bit, `sectionAt(3)` empty, `sectionBelow(3)` the footprint); `materialAbove(z)`: the slabs with `zHigh > z`, one distinct region bit for bit, otherwise every point farther than `4 eps` from the selected regions' curves classified exactly and every boundary point within `4 eps` of one of them; `airAbove`: likewise against `window` minus the selection with `8 eps`; for `d > 16` distinct selected regions (V16.5) `4 L eps` and `4 (L + 1) eps`, `L = ceil(log16 d)` | levels inside the domain; count, length | derived: selection exact; `materialAbove` `4 L eps` (`4 eps` for `d <= 16`), `airAbove` `4 (L + 1) eps` (section 4.7) | Selection compares doubles (binary search; the test scans linearly); `materialAbove` is `L` rounds of planar unions (G3 each): a round's boundary lies within `4 eps` of its inputs' curves, so after `k` rounds within `4k eps` of the selected curves, and a point farther than `4L eps` from them is farther than `4 eps` from every intermediate curve and is classified exactly in every round; `airAbove` one more planar difference, `ρ = 4 (L + 1) eps` | `t_layered` V16.1 (every level of 10,000 random solids per long part, below, at and above), V16.2 (the fixture), V16.3, V16.4 (four random levels of each solid, 60 random points each, the window a rectangle around the work; boundary points 16 per contour), V16.5 (40 stacks per long part of 17 to 32 or 257 to 400 random distinct regions, `L` 2 or 3; 400 random points each) | V16.1, V16.2 and the classifications 0 wrong; V16.3 boundary 4.3e-6 eps (1.1e-6 of the bound): t16Queries seed 20261417 case 5917; V16.4 0.0857 eps (0.0107 of the bound): t16Queries seed 20261617 case 4667; V16.5 classifications 0 wrong, `materialAbove` boundary at most 1.2e-6 eps against 8 or 12 eps, `airAbove` 1.9e-6 eps against 12 or 16 eps (below 1e-6 of the bound), t16Grouped seeds 20261422 + 100 i |
| V17 | Volume: `|volume - V|`, `V = Σ A_i* t_i` with `A_i*` the exact region areas and `t_i = zHigh_i - zLow_i` exact; and the sum itself: `volume` is `Σ (A_i zHigh_i - A_i zLow_i)` of the stored areas `A_i` formed exactly and rounded once | solids inside the domain, any number of slabs; length³ | derived: `Σ t_i (1e-13 (|A_i*| + S_i) + 2^-1075) + 2^-53 |V| + 2^-1075` (`S_i` the arc terms of G11); the sum within `2^-53 |V| + 2^-1075` of the exact sum of the stored terms (correctly rounded, ties to even, below `2^-1022` included: V17.3) | Each stored area carries G11 with its allowance; everything after is exact up to one final rounding (section 4.5). Inclusion–exclusion (V17.2): the planar union and intersection of each interval differ from the exact ones only in the `4 eps`-tube of the operands' curves (section 4.7), so `|V(A∪B) + V(A∩B) - V(A) - V(B)| <= Σ_k t_k (16 eps P_k + 32π eps² C_k)` plus the V17 bounds of the four volumes | `t_layered` V17.1 (integer prisms, a cylinder, a ring, a slab one ulp thick, a volume below `2^-1022` (area `3 · 2^-400` times a thickness near `2^-660`), the empty solid, 3,000 slabs with areas `2^-100` to `2^100` and levels one ulp apart; random solids; the exact sum by an independent big-integer oracle in the test, the exact areas of discs in double-double; twice the error against twice the bound, since `2^-1075` is no double), V17.2 (random pairs), V17.3 (sums below `2^-1022`: just above and below half a unit, ties to even at 0 and at 2 units, a sum of `(2^53 - 1) 2^-1075` rounding up to `2^-1022`, terms far below 2^-1075, cancellation into the subnormals; `volume` of slabs holding `2^-1075` and `3 · 2^-1076`) | the sum 0.9999 of `2^-53 |V| + 2^-1075` (correct rounding reaches half a unit): t17Volume seed 20261618 case 1702; against the exact geometry 0.0002 of the bound (the cylinder, 5.3e-14 of 1539.38); integer prisms, the slab one ulp thick and the subnormal volume exact; V17.3 0 wrong; V17.2 at most 1.7e-13 against bounds of 4e-6 to 1e-5 (below 1e-7 of the bound: the planar results reuse the input curves) |
| V18 | Booleans of solids (section 2.4): at every level, every point farther than `4 eps` from the operands' curves at that level has the Boolean of the operands' memberships; every boundary point of a result slab within `4 eps` of an operand curve at its level; regularised (no empty slab, no slab of zero thickness, touching faces and edges leave nothing; touching equal regions one slab); empty operands and equal regions decided algebraically (the other operand's region bit for bit, no planar call) | solids in one frame; length; count | derived: exact away from `4 eps` (G3, one planar operation per interval) | Levels merged exactly from both lists, active regions by interval membership (no midpoint), the planar Boolean per interval (G3, G12); intervals covered by one operand kept bit for bit | `t_layered` V18.1, V18.2 (15 fixed pairs under all four operations: disjoint in XY and in Z, touching faces in Z and in XY, touching edges, nested, overlapping, coincident, coincident built twice, a through hole, a thin floor one subnormal ulp thick, empty operands, adjacent doubles; 10,000 random pairs per long part; points at random and just beyond `4 eps` of the operands' curves on both sides, at levels below, at and above every event), V18.3 (closed-form volumes, empty intersections of touching solids, the through hole's section, the thin floor's two slabs, algebraic results bit for bit; t18Small: two overlapping square prisms at scales `2^-250` to `2^-196`, where the automatic tolerance is below `2^-250`, under all four operations, `materialAbove` and `airAbove`, volumes and areas exact) | V18.3 t18Small 0 wrong (55 scales, 6 calls each); 0 wrong in about 6.1 million classified points per long part; V18.2 1.9e-6 eps (4.8e-7 of the bound): t18Random seed 20261420 case 464; closed forms 0 wrong, the through hole's volume `500 - 20π` within rounding |
| V19 | Transactions (section 2.4): a failure in any interval (an injected `Fallback` or `InvalidInput` report, in a planar call or in an interval decided algebraically) publishes nothing, names the interval and keeps the reports before it and its own; `applyBoolean` leaves the solid unchanged bit for bit, also after an injected `std::bad_alloc` in a middle interval; an injected `Repaired` gives the result with status `Repaired`; caps on slabs and bytes refuse one below the result's count (`ResourceLimit`, with the interval; for `makeLayeredSolid` the caller's slab) and accept the count itself, also for results merged from runs of three; every planar report is kept with its interval; `materialAbove` and `airAbove` (V19.5): an injected `Fallback` or `InvalidInput` in any planar call gives `NumericFailure` without a value and keeps that call's report, an injected `Repaired` the value with status `Repaired`, an injected `std::bad_alloc` propagates, and caps on the selected slabs and on bytes refuse one below and accept the count | every Boolean and query; count | derived: exact | The result is built in a temporary and published only after every interval passes; `applyBoolean` swaps it in, which does not allocate; the hook of the test (`detail3::setLayeredFaultForTest`, per thread, as the planar kernel's fault injection) replaces the report of one interval | `t_layered` V19.1 (60 injections: four operations, five intervals, three statuses), V19.2 (four operations), V19.3 (slab and byte caps of every operation, `makeLayeredSolid` and `extrude`), V19.4 (the union of two solids: planar reports for the two intervals covered by both, each with its index and the operation's `eps`), V19.5 (24 injections over three distinct regions and a stepped pocket of 20, one to four planar calls; allocation failure in the middle call; both caps) | 0 wrong |
| V26 | Determinism: the same calls twice give the same bits, and eight threads at once give the results of one bit for bit (Booleans of all four kinds, volumes, `materialAbove`) | count | derived: exact | No mutable global state (the test hook is thread-local and off) | `t_layered` V26: 8 threads, 2 repetitions each, of 12 random pairs | 0 differing |
| V27 | An invalid request and a valid empty result differ: levels NaN, infinite or beyond `2^250`, `low >= high`, a region of status `InvalidInput` (`UnusableRegion`), a caller `eps` outside the domain, operands in different frames (an empty operand included; `FrameMismatch`) are refused without a value; an empty region extruded, a section in a gap or above the top, `materialAbove` at the top, `airAbove` of an empty window, the intersection of disjoint solids and the volume of the empty solid are `Ok`; solids in equal frames built from different caller doubles combine; texts for the reasons of this header | every entry point of `layered_solid.h`; count | derived: exact | Structural | `t_layered` V27 | 0 wrong |

Repeated queries, measured without a cache (`t_layered`, the lines `BENCH`, on an Intel Core
i9-14900T, Windows x86-64 MinGW-w64 GCC 13.1, Release):
on a solid of 64 slabs over nine distinct regions `sectionAt` 0.07 to 0.09 µs (binary search
and one region copy), `materialAbove` 2.4 to 3.5 ms (one planar union of the distinct regions),
`volume` 37 to 56 µs; on a stepped pocket of `n` distinct rectangles sharing three edges,
`materialAbove` 8.7 ms at 256 slabs, 43 ms at 1024 and 228 ms at 4096 (one planar union of all
of them took 0.13 s, 7.1 s and 498 s: about the cube of the count, hence the rounds of 16). The
cost of a query grows with the distinct regions above `z` and with their arrangement; a caller
bounds it with `Limits3` and, when it queries one level repeatedly, keeps the region. No cache
is kept inside the solid.

### 5.4 Constant-depth cutter sweeps (`sweep3.h`)

Every row of this section is **verified**: `t_sweep3` measured it, in the default suite (300
random cases of t21Closed and t22Random, 3,000 each of t21Centreline and t21Collapsed) and in
the long parts `t_sweep3_long` and `_1` to `_3` (10,000 random cases, 100,000 each of
t21Centreline and t21Collapsed, seeds
20261517 + 100 i for part i, label `long`, configuration Long), with no violation, on the
platforms of section 8. "Worst" is the largest fraction of the bound over the long parts on
Windows x86-64 MinGW-w64 GCC 13.1, with the case; a case is named by its section, the section's
seed and the case number, the section seed being the run's seed plus the section's offset
(t21Closed +0, t21Centreline +1, t22Random +2, t23Threads +3, t21Collapsed +4; case -1 of
t21Closed is the fixed case; the fixed sections t20Validation, t20Scale, t20Tolerance,
t20Small, t22Fixed and t23Transactions have no seed; t20Scale names its scale exponent), so
`t_sweep3 <run seed> 10000` reproduces it. A random batch of t22Random cuts a stock of one to
three slabs (rectangles, discs, a ring, a union and a frame with a hole, levels on integers and
halves, gaps) with a continuous path of one to three moves (lines at one level, plunges and
retracts, arcs about `z` of any sweep with up to two whole turns, non-cutting ramps; 85 % of
the other moves cut), a cutter of radius 0.2 to 3 and cutting length 0.3 to 4, at the tip
levels of the stock, between them and above it. t21Closed draws radii, lengths and centreline
radii on a grid of `2^-12` of a scale `2^-20` to `2^20`, up to `2^24` scales from the origin.

`eps` below is the length tolerance the call reports (section 4.1: at least the `eps` of every
nested operation); `E` the evaluation bound of section 5.2 of the move in its own frame
(`E <= epsL / 4`); `m` the number of cutting moves of a batch; `ρ = 4 eps + δ` the distance of
the computed footprint boundary from the exact one, `δ = 0` for lines and standing cutters and
`δ <= eps` for arcs (V21.5).

The bounds of V21 and V22 are chain bounds and are not sharp: the measured worst cases are
about a tenth of them (V22.2 0.11, V21.5 0.08), and independent probes of the same kind found
wrong memberships only within 0.05 eps of an exact boundary and footprint boundary points
within 1.5 eps. A regression of a few eps stays inside the bounds; the WORST lines of
`t_sweep3` (the measured fraction and its case) are what such a regression changes.

| Id | Guarantee | Domain, units | Bound (kind) | Reasoning | Check | Verified: worst, case |
|---|---|---|---|---|---|---|
| V20 | Validation (section 2.5): the cutter's numbers (`NonFinite`, `BadParameter`, `OutsideDomain`, `ZeroVector`; `InvalidInput`), then its profile (`UnsupportedProfile`) and axis (`TiltedAxis`, `Unsupported`; an axis `2^-1074` off `+z` included, any positive length along `+z` accepted); cutting moves: lines at one level, arcs about `z` with any turns and plunges or retracts accepted, ramps (one ulp deep included), helices with rise (whole turns included) and arcs about `x` or `y` `Unsupported` (`NotConstantLevel`) with segment and operation the move's index, in `cutStock` and `removal`; non-cutting moves of every kind neither checked nor swept (no planar report); a refused batch, its ramp first, in the middle or last, leaves the stock unchanged bit for bit and calls nothing planar; frames (`FrameMismatch`), flag counts (`BadParameter`), a top beyond `2^250` and a grown box beyond it, of a move and of a standing cutter (`OutsideDomain`, with the move), a standing cutter not finite; a batch without moves and a cut of an empty stock `Ok`; reason texts (V20.1 to V20.4). The lower end of the domain: `removal` of a line, a full circle and a standing cutter, `cutStock` of a slot and `removePrism` with boxes of work of half diagonal down to `sqrt(2) 2^-250`, whose automatic tolerance is below `2^-250` (the smallest caller `eps`), give `Ok` (V20.5). The reported tolerance: `cutStock` reports `tolerances3` of the XY box of the stock and of every grown cutting move (a stock `2^21` wide decides it for a small cut, `removal` of the same move reports its own box), raised to the largest `eps` of a nested operation, and never less than any nested `eps` (V20.6). A cutter of radius at most `2 eps` is accepted with reason `CutterBelowTolerance`, one a double above `2 eps` is not flagged, and a radius of `1e-9` in a stock `2e6` wide is `Ok` and flagged (V20.7) | caller cutters and moves; count | derived: exact | Comparisons of stored doubles and of the exact sum of the top; nothing planar before every cutting move has passed. Lower end: below `2^-250` the tolerance is handed on as 0, and each nested operation's automatic tolerance for its own box is at most the call's (section 4.1). Tolerance: the box is formed from the stored regions and the grown boxes; each nested report's `eps` is folded in by a maximum. Small cutter: `r <= 2 eps` with `2 eps` a power of two | `t_sweep3` V20.1 (the cutter), V20.2 (14 moves, each cutting and not; an arc about `x` with its ends at one level among the refused), V20.3 (three batches), V20.4, V20.5 (t20Scale: 55 scales `2^-250` to `2^-196`, five calls each), V20.6 (t20Tolerance; the crossing fixture: a stock `[2^20 - 16, 2^20 - 4] × [-8, 8]` and one line whose grown box ends below `2^20` while its footprint's box reaches it: box tolerance `2^-28`, the subtraction's `2^-27`; and every t22Random batch), V20.7 (t20Small) | 0 wrong |
| V21 | Removal volume (section 2.5): the footprint against closed forms: a straight move of length `L` `πr² + 2rL` (V21.1); a full circle of centreline radius `R`, by one and by two whole turns, `4πRr` for `R > r` and `π(R + r)²` for `R <= r`, a quarter arc of `R >= 2r` `πr² + πRr` (V21.2); a standing cutter and a plunge `πr²`, the plunge spanning its lower tip level (V21.3); `top` the smallest double not below the exact `zmax + H`, and the volume of the footprint over `[low, top)` against the closed area times `top - low` (V21.4); the planar centreline of an arc within `4E` of the projected exact curve, and a centreline collapsed to its chord or to one point within `2R + E < 7E` of the projected exact arc (Hausdorff distance) and within the reported `eps` (V21.5) | cutters and moves inside the domain; length², length³, length | derived: area `2ρP + πρ²C + 1e-13 (A + S)` (`P`, `C` the length and components of the exact footprint boundary, `A` its area, `S` its arc terms; section 4.7 and G11); volume that times `top - low` plus `2^-53 V` (V17); top exact; centreline `4E` | G3 of the planar sweep puts the computed boundary within `4 eps` of the sweep of the exact disc along the computed centreline, and that sweep is within `δ` of the exact footprint (the Minkowski sum with a disc moves by at most the Hausdorff distance of the centrelines), so the difference lies in the `ρ`-tube of the exact boundary. Centreline: the ends of each piece are `pointAt` values, within `E` of the curve (V6); a piece of sweep `φ <= π/2` is `a (1 - z) + b z` with `|z|, |1 - z| <= 1` over its points, so its ends move it by at most `2E`; the sweep error of `θ` (`16u|Θ| + 4u`, V6) and the rounding of `tan` move its sagitta by at most `0.15 w dφ <= E`; a full circle is the circle through `pointAt(0)` and the rounded opposite point with bulges `±1`, within `E + ulp(X)`. Collapsed: two computed points of the `n >= 2` pieces coincide (with `n = 1` the points are the distinct stored ends), so the exact chord of a piece, `2R sin(φ/2)` with `φ > π/4`, is at most `2E`, and `R < E / sin(π/8) < 2.62E`; every point of the chord (its ends within `E` of the circle) and of the exact arc is within `R + E` of the centre, so each set is within `2R + E < 6.3E` of the other. There `R` is a few ulp, `E <= 2 ulp(X) (1 + 2^-40)` plus terms below `2^-40 ulp(X)`, and `X` at most twice the box's (`eps >= 32 ulp(X)`), so `δ < 0.8 eps` | `t_sweep3` V21.1 to V21.4 (t21Closed: exact data, references in double-double), V21.5 (t21Centreline: random arcs of radius `2^-30` to `2^30` times 0.01 to 10, sweeps `2^-40` to `2π`, whole turns, 30 % up to `2^30` radii from the origin; nine points of each planar arc formed in double-double by halving its bulge, against the exact circle; t21Collapsed: arcs of radius 0.5 to 3 ulp about a centre at a power of two `2^-20` to `2^40`, sweeps 0.2 to 6.2, where about 1 % collapse; 65 points of the exact arc and 17 of the chord in double-double, the Hausdorff distance overestimated by at most the spacing; collapsed centreline of t21Centreline measured the same way); V21.1 to V21.3 also at scales `2^-250` to `2^-196` (t20Scale) | V21.1 0.0031: t21Closed seed 20261517 case 7169; V21.2 and V21.3 below 5e-5; V21.4 0.0031 (the same case); top 0 wrong; V21.5 0.0852: t21Centreline seed 20261718 case 87288 (about 100,000 arcs per long part); collapsed (about 600 of t21Collapsed and 10 of t21Centreline per long part) 0.0610 of `7E`: t21Collapsed seed 20261521 case 296, and 0.0267 of `eps` (the same case) |
| V22 | Stock updates: (1) at every level inside a cut, every point farther than `9 m eps` from the exact footprint boundaries of the cutting moves and from the stock's curves at that level has the exact membership: in the stock and outside every footprint whose levels hold it (V22.1); (2) every boundary point of a slab of the result at such a level lies within `9 m eps` of a stock curve or of an exact footprint boundary, at every level of the refinement inside the slab (V22.2); (3) every level outside every cut keeps its region bit for bit (V22.3); (4) closed forms: a slot half over the stock's edge (partial overlap in XY), its tip below the stock's bottom (in Z, through), a cut beside the stock and one whose levels start at the stock's top (bit for bit), a cut repeated in one batch and in two, a standing cutter applied by `removePrism`, a plunge from above the stock, a plunge then a level move, a full circle, non-cutting moves (bit for bit), a retract that is the only cutting move, and a slot through a stock `16 S` square at scales `S = 2^-250` to `2^-196` (V22.4) | stock and paths in one frame; length; length³ | derived: membership exact beyond `9 m eps`; boundary `9 m eps`; levels outside cuts exact; closed forms within the tube bound of section 4.7 (`9 m eps` over the stock and footprint curves, times the thickness) plus G11 and V17 | Per move: the footprint is within `ρ <= 5 eps` of the exact one (V21), the subtraction adds `4 eps` (G3), so a point farther than `9 eps` from both is decided exactly; over `m` moves the chain of section 4.7 sums them. Levels outside a cut: the refinement interval holds the stock alone, which the Boolean keeps bit for bit, and merging keeps an equal region | `t_sweep3` V22.1 to V22.3 (t22Random: 40 points per level per batch, half of them within 30 eps of a footprint edge; every level of both solids and of the cuts, with their neighbours, and six random levels; the exact footprint distance from the stored doubles; vertices and arc middles of every contour of every cut slab), V22.4 (t22Fixed, stock 10 × 10 × 5; t20Scale) | V22.1 0 wrong (about 4.2 million classified points per long part, 15,000 cutting moves); V22.2 0.1102 (0.99 eps against 9 eps): t22Random seed 20261619 case 8239; V22.3 0 wrong; V22.4 every volume equal to its closed form in double (error 0) |
| V23 | Transactions and reports: an injected `Fallback` or `InvalidInput` in the footprint of the first, a middle or the last cutting move gives `NumericFailure` (`NestedFallback`, `NestedInvalidInput`) with segment and operation the move, keeps that report, and leaves the stock unchanged bit for bit; an injected `Repaired` gives the clean result with status `Repaired`; an injected `std::bad_alloc` there propagates and leaves the stock unchanged (V23.1); a failure in any of the first three intervals of the first subtraction names the move and the interval; a cap on slabs or bytes at the largest count over the batch is accepted and one below refused (`ResourceLimit`, stock unchanged); one footprint report per cutting move, none for the others, every report carrying a cutting move or `-1` (the disc) (V23.2); `removePrism` refuses levels not finite, beyond the domain or not ordered and an unusable footprint, removes nothing for an empty footprint, equals `subtract` of the extruded prism, and is transactional (V23.3); the same calls twice and from eight threads at once give the same bits (V23.4) | every entry point of `sweep3.h`; count | derived: exact | The batch works on a copy published by a swap that does not allocate (as `applyBoolean`); the test hooks (`detail3::setSweepFaultForTest` per thread for the footprints, the layered hook of V19 for the subtractions) replace one report; no mutable global state | `t_sweep3` V23.1 (9 injections and 3 allocation failures over a batch of five moves, three of them cutting), V23.2, V23.3, V23.4 (8 threads, 2 repetitions, 6 random batches) | 0 wrong |

### 5.5 Consumer fixtures and release (`examples/stock3d`, `tests/replay/r_release3.cpp`)

Plain numeric fixtures in millimetres; the expected values below are computed independently of
CamClip from closed forms. The moves of the cut programs are replayed into a `Path3` and its
cutting flags by `examples/stock3d/moves3.h`, a mapping of the kind a CAM program owns, which
uses only the public headers:

- the start position is explicit (a replay without one is refused);
- an arc is rebuilt from the position before it, its end point and its absolute XY centre, in
  the direction given; a change of Z along it is kept (a helix, never flattened); the radius
  mismatch is measured by `arc3` and refused above the caller's limit;
- the planar ends of an arc are near when they are equal or apart in the plane by at most the
  caller's mismatch limit; then the turn word must be given. Within the resolution the caller
  states the end may be the start, so the arc may be no turn or a whole one, and controllers
  differ there (some add a whole turn when the angular travel is about 0 or not positive, so an
  end one unit in the last place to either side of the start, or radially off on its ray, flips
  between almost nothing and a full circle). With `P` given, near ends take the sweep nearest
  `P` whole turns: `P` extra turns when the arc without extra turns sweeps at most a half turn
  (or is a line: the end on the start's ray), `P - 1` otherwise (decided by `arc3` itself, on
  the exact data); equal ends `P`. Ends that are not near take `P - 1` extra turns (`P` absent
  or 1: none);
- a rapid is a segment of the path that never cuts (a rapid flagged as cutting is refused);
- cutting intent comes from the move's flag alone; a move without length is skipped and listed.

Concentric fixture: stock radius 20 about (0, 0) over Z [-10, 0); cut A radius 10 about (0, 0)
over [-4, 0); cut B radius 5 about (0, 0) over [-7, 0). Cut A is a cutter of radius 6 that
plunges at (4, 0) to Z -4 and goes once around the circle of radius 4 about (0, 0)
(counter-clockwise, P1; the band of a full turn of centreline radius `R <= r` is the disc of
radius `R + r`); cut B a cutter of radius 5 plunging at (0, 0) to Z -7. Both have cutting length
20, start at an explicit position above the stock and retract with a move they do not flag.

| Quantity | Exact | Value |
|---|---|---|
| Stock volume | 4000π | 12566.370614359172 |
| After A | 3600π | 11309.733552923255 |
| After A and B (either order) | 3525π | 11074.114103904021 |
| Section at Z = -8, -5, -2 | 400π, 375π, 300π | 1256.6370614359173, 1178.0972450961724, 942.4777960769379 |

Offset fixture: as above with B about (8, 0), made by a cutter of radius 3 that plunges at
(10, 0) and goes once around the circle of radius 2 about (8, 0) (clockwise, P1). B's circle
meets A's circle at `(139/16, ±sqrt(6279)/16)` = (8.6875, ±4.952508833914383); the lens of the
two discs (r1 = 10, r2 = 5, d = 8) is `r1² acos(139/160) + r2² acos(-11/80) - ½ sqrt(7 · 13 ·
3 · 23)` = 54.91062185967077.

| Quantity | Exact | Value |
|---|---|---|
| After A and B (either order) | 3425π + 4 lens | 10979.597325983725 |
| Section at Z = -8 | 400π | 1256.6370614359173 |
| Section at Z = -5 | 375π | 1178.0972450961724 |
| Section at Z = -2 | 275π + lens | 918.8486015968639 |

Every row of this section is **verified**: `r_release3` measured it, in the default suite (the
fixtures and 40 random cases of each random section) and in the long parts `r_release3_long`
and `_1` to `_3` (2,000 random cases of each random section, seeds 20261817 + 100 i for part i,
label `long`, configuration Long), with no violation, on the platforms of section 8. "Worst" is
the largest fraction of the bound over the long parts on Windows x86-64 MinGW-w64 GCC 13.1,
with the case; a case of a random section is named by its section, the section's seed and the case
number, the section seed being the run's seed plus the section's offset (t28Rigid +0,
t28Subdivide +1, t28Identity +2, t28Monotone +3, t28Rotate +4; the fixtures, t25Grid, t24Separated,
t25Replay and t25Refusals have no seed), so `r_release3 <run seed> 2000` reproduces it.

`eps` is the length tolerance the cuts report (`2^-27` for the fixtures, whose XY box of work
has a half diagonal below 32); `m` the cutting moves of the chain (3 concentric, 4 offset);
`ρ = 9 m eps` (V22). The bound of a section at level `z` is the tube of section 4.7 about the
exact circles present there, `2ρP + πρ²C`, plus G11 of the measured area (`1e-13` of the area
and of the arc terms, the arc terms at most the discs of those circles); the bound of a volume
is that of each band of constant geometry times its thickness, plus `2^-52 V` (V17). A random
case of V28 cuts a rectangle of stock (coordinates on a grid of `2^-6`, levels of `2^-2`) with
one to three continuous moves (lines at one level, arcs about `z` with up to one whole turn,
the turn word given whenever the ends are near, plunges and retracts; 85 % flagged, the first
always), a cutter of radius 0.25 to 3 and length
0.5 to 6; its bound is the tube over the stock's rectangle and every exact footprint boundary
(a line `2L + 2πr`; an arc of radius `R` and sweep `φ` `(R + r)φ + |R - r|φ + 2πr`, two
components; a plunge `2πr`) times the stock's thickness, plus G11 and V17, summed over the two
computations compared.

| Id | Guarantee | Domain, units | Bound (kind) | Reasoning | Check | Verified: worst, case |
|---|---|---|---|---|---|---|
| V24 | Concentric fixture: the volume after A and after both cuts in both orders (V24.1) and the sections at Z -8, -5, -2 (V24.2) against their closed forms; the two orders give the same solid: the volume of their exclusive or (V24.3); every boundary edge of every slab is an arc, and every vertex and arc middle lies within `ρ` of one of the fixture's circles (V24.4); the separated-slab fixture made by a cut (`removePrism` of a window over [1, 2) from a square over [0, 3)): `sectionAt(1.5)` empty, `materialAbove(1.5)` the square bit for bit, `sectionAt(3)` empty, `sectionBelow(3)` the square, volume 200 (V24.5); every cut `Ok` with every planar report `Ok` (V24.6) | the fixture; mm³, mm², mm; count | derived: volume and section tube bounds above (about `7e-4` mm³ and `5e-5` to `9e-5` mm²); the exclusive or within the sum of the two orders' volume bounds with `4 eps` more for its own planar operations (`1.6e-3` mm³); boundary `ρ`; the rest exact | G3 per planar operation, chained (section 4.7; V22); the closed forms are independent of the library; the half-open rule of section 2.4 | `r_release3` V24.1 to V24.6 (t24Concentric, t24Separated) | volumes and sections: error 0 in double, both orders (relative 0); exclusive or 0, and the two orders' slabs equal bit for bit; boundary 6.6e-9 of `ρ` (1.8e-15 mm against 2.7e-7): t25Offset case 0; 0 lines (2, 4 and 4 arcs retained at Z -8, -5, -2); V24.5, V24.6 0 wrong |
| V25 | Offset fixture: volumes and sections against the lens formula, both orders (V25.1); a refined grid of cell centres over the section at Z -2 (64² to 1024² cells over [-20.5, 20.5]²) within its own sampling bound (V25.2, a secondary check, not an oracle); the replay (V25.3): counter-clockwise and clockwise full circles with P1 (one turn, sweep ±2π), P2 with distinct ends (one extra turn, sweep 5π/2), a clockwise arc with a Z change a helix with its rise (sweep -π/2, rise -1 exactly), P1 with equal planar ends and a Z change one turn of a helix, near ends with P (the end one ulp out on the start's ray in both directions, `1e-6` out with P2, `1e-300` ahead of and behind the start in both directions, `1e-4` ahead and behind with P3) the sweep within `1e-3` of `2πP` in the direction given, the mismatch `| |E - c| - |S - c| |` reported (0.001 within `1e-15`), zero-length moves skipped and listed, rapids listed and never cutting, the move index of each segment; refusals (V25.4): no start, equal planar ends without P (with and without a Z change), near ends without P (one ulp out on the start's ray, `1e-6` out, `1e-300` behind clockwise and ahead counter-clockwise, `1e-3` apart at the limit with a Z change), ends `2e-3` apart (twice the limit) accepted without P as the short arc, a rapid flagged as cutting after two moves (the refusal carries no path, flags or lists), a negative P, a mismatch above the limit, a centre at the start (`arc3`: `ZeroRadius`); a cutting plunge then a cutting helix refused by `cutStock` (`Unsupported`, `NotConstantLevel`, segment and operation 1) with the stock unchanged bit for bit, the plunge included; unflagged moves through the stock and a flagged move with its tip at the stock's top remove nothing (bit for bit) | the fixture; mm², mm³; count | derived: as V24 (about `9e-4` mm³, `1.2e-4` mm² at Z -2); grid `2√2 h P + 2π h² C` (`P` the three circles, `C` = 2; cell centres misclassified lie within `h/√2` of the boundary, so their cells lie in the tube of width `2 h/√2`); lens formula in double within `1e-14` relative (the `acos` arguments 0.86875 and -0.1375 are far from ±1); replay exact | Closed forms; the builder rule of section 2.3 | `r_release3` V25.1 to V25.4 (t25Offset, t25Grid, t25Replay, t25Refusals); `examples/stock3d` (the test `example_stock3d`) | volume error 0, both orders; section at Z -2 1.1e-13 mm² (9.6e-10 of the bound) with A first, 0 with B first; 6 arcs retained at Z -2; exclusive or of the orders 0 (the slabs differ in their stored arcs, not in their point sets); grid errors 2.09, 2.01, 0.089, 0.038, 0.052 mm² at 64² to 1024² cells, at most 0.0100 of the sampling bound (t25Grid case 128); V25.3, V25.4 0 wrong |
| V28 | Seeded random invariants of cuts: the same local data in a random frame (origin to `10^3`, random axes) give the same slabs bit for bit (V28.1); exact rigid motions of the data (quarter turns about `z`, integer translations in x, y and z) give remaining volumes within the sum of their bounds (V28.2); subdivision: each cutting move split at `t = 1/2` (`split`), and the moves cut one call at a time, give solids whose exclusive or with the whole batch is within the bounds (V28.3); the volume identity `V(stock) - V(cut) = V(stock ∩ ∪ removals)` (the union of `extrude` of each `removal()` footprint) within the bounds (V28.4); monotonic removal: after each move, `subtract(after, before)` holds no material beyond the bound and the volume never grows beyond it (V28.5); arbitrary rigid motions: the data rotated by a random angle about the origin and translated by up to `10^4` in x and y (an integer up to 100 in z), every coordinate rounded, the stock a rotated quadrilateral, give remaining volumes within the two tubes widened by `8δ` (V28.6) | random cases as above; mm³; count | derived: the tube bounds above, `ρ = 9 m eps` per computation; split pieces `9 · 2m eps + eps` (a piece's exact curve within `E <= eps/4` of the original, V8); the removals `9 m eps`; an exclusive or or a difference `4 eps` more; V28.1 exact; V28.6: `δ = 8 · 2^-52 (|x| + |y| + |t_x| + |t_y|)` (largest over the data) bounds the displacement of a rounded rotated point from an exact similarity (the rounded `(cos a, sin a)` is a rotation scaled by `k`, `|k - 1| <= 2^-52`), a line's footprint and the stock's edges move by at most `δ`, an arc's bands by `3δ` (centre `δ`, radius `|S - c|` `2δ`) and its end cap by `3δ + 4δ R / |E - c| <= 7.2δ` (`R >= 0.5`, `| |E - c| - R | <= 1/64` in these cases), so every boundary within `8δ`, plus `2^-50 V` for the scale; the replay's limit grows by `4δ` so that near ends stay near | Every computation is within its chain bound of the same exact solid (V22, V8), so two computations differ by at most the sum; local coordinates do not depend on the frame and the tolerance depends only on the local XY box (section 4.1), so V28.1 is bit for bit | `r_release3` V28.1 to V28.6 (t28Rigid, t28Subdivide, t28Identity, t28Monotone, t28Rotate) | V28.1 0 wrong (8,000 frames per long run); V28.2 3.5e-8 of the bound (1.7e-12 mm³): t28Rigid seed 20261817 case 719; V28.3 0 (every exclusive or empty, 8,000 cases each); V28.4 5.7e-8 of the bound (5.2e-13 mm³): t28Identity seed 20261819 case 1591; V28.5 0 (about 14,800 cuts); V28.6 5.4e-6 of the bound: t28Rotate seed 20262021 case 1614, at most 2.3e-11 mm³ (8,000 cases) |

The bounds of V24, V25 and V28 are chain bounds, as those of V21 and V22, and are not sharp:
the measured errors are 0 or near the rounding of the result, since the planar results reuse
the input arcs. A regression of a few `eps` stays inside them; the `WORST` lines of
`r_release3` (fractions printed to three digits) show it.

The fixtures take 5 to 12 ms each on an Intel Core i9-14900T (Windows x86-64 MinGW-w64 GCC
13.1, Release; a cut of A 3.9 ms, of B 0.8 to 7.9 ms), the whole
default run of `r_release3` about 2 s and a long part about 55 s.

### 5.6 Benchmarks

`tools/bench3d` (the test `t_bench3d` runs `bench3d --quick` in the default suite; `ctest -C
Bench -R "^bench3d$" -V` runs the table). Every input is generated and has a closed form; a run
fails on a wrong result only, never on time. Hardware: one core of an Intel Core i9-14900T
(Windows 11, the computer running other work, so the times are indicative); build: Release,
MinGW-w64 GCC 13.1, `-O2 -ffp-contract=off`, CamClip 1.1.0. "Peak" is the peak working set of
the process so far (sizes run in increasing order, so it is that of the largest size); every row
had status `Ok`, 0 repaired planar reports and 0 fallbacks; "Error" is the deviation from the
closed form against its stated bound (section 4.7 and V17).

| Family | Size | Time | Peak | Slabs | Planar reports | Error (bound) |
|---|---|---|---|---|---|---|
| segments: `cutStock` of `n` separate slots in one batch | 10 | 3.0 ms | 5.0 MB | 2 | 21 | 0 (3.5e-3 mm³) |
| | 30 | 8.0 ms | 5.1 MB | 2 | 61 | 0 (0.059) |
| | 100 | 34 ms | 5.5 MB | 2 | 201 | 0 (1.28) |
| | 300 | 0.16 s | 6.0 MB | 2 | 601 | 0 (45.7) |
| turns: a helix of `k` turns (length, a split at a level, 2k contacts with a plane through the axis) and `removal()` of a full circle of `k` turns | 1 | 2.0 ms | 12.2 MB | – | 2 | length 0 (4e-15 relative) |
| | 100 | 2.0 ms | 12.2 MB | – | 2 | 1.5e-16 |
| | 1,000 | 2.2 ms | 12.3 MB | – | 2 | 1.2e-16 |
| | 10,000 | 4.9 ms | 15.3 MB | – | 2 | 1.9e-16 |
| slabs: `makeLayeredSolid` of `n` levels / one slot through every level / `volume` / `sectionAt` at every level / `materialAbove` of the bottom | 100 | 0.01 / 12.9 / 0.11 / 0.02 / 6.1 ms | 15.3 MB | 100 | 102 / 8 | 0 (0.023 mm³; 2e-4 mm²) |
| | 1,000 | 0.10 / 121 / 1.1 / 0.17 / 61 ms | 15.3 MB | 1,000 | 1,002 / 68 | 0 (0.23; 3e-4) |
| | 4,000 | 0.44 / 481 / 4.8 / 0.71 / 261 ms | 20.2 MB | 4,000 | 4,002 / 267 | 2.2e-8 (0.92); 0 (3e-4) |
| repeated: one slot cut `n` times in one batch | 10 | 2.8 ms | 20.2 MB | 2 | 21 | 0 (3.9e-4) |
| | 100 | 25 ms | 20.2 MB | 2 | 201 | 0 (3.9e-3) |
| | 1,000 | 0.25 s | 20.2 MB | 2 | 2,001 | 0 (0.039) |
| levels: `n` slots at `n` distinct depths, one call each | 10 | 18 ms | 20.2 MB | 11 | 75 | 0 (8.2e-4) |
| | 100 | 1.5 s | 20.2 MB | 101 | 5,250 | 0 (0.73) |
| | 300 | 13.5 s | 20.2 MB | 301 | 45,750 | 0 (19.6) |
| | 1,000 | 149 s | 20.2 MB | 1,001 | 502,500 | 3.6e-12 (724) |

Readings: the length of a helix and its contacts cost little more with `10^4` turns than with
one (the contacts are counted exactly per turn); a removal of a whole-turn arc is that of one
turn. A slab costs one planar operation per cut it meets, so a cut through 4,000 levels takes
0.48 s, and a staircase of `n` levels made by `n` cuts `n²/2` planar operations. A batch of `n`
separate features in one slab costs little more than `n` single cuts (34 ms at 100 slots, 0.16 s
at 300): the contours that a cut does not come near stay out of the arrangement (section 7.1 of
`docs/DESIGN.md`) and are copied, so only that copy grows with the features cut before.
Repeated cuts of one slot cost linearly and leave the solid of one cut.

### 5.7 The measured guarantee table

One row per group of guarantees; sections 5.1 to 5.5 give each check, its case and its
platforms. "Worst" is the largest measured fraction of the bound (or the count of wrong
answers for an exact guarantee).

| Ids | Kind of bound | Worst | Measured on |
|---|---|---|---|
| V1, V2 (frames, transforms) | derived | 0.8550 (V1.4, the final rounding at `2^40`) | the five Linux and macOS platforms (long parts); Windows MinGW-w64 and MSVC |
| V3 (exact predicates) | exact | 0 wrong in 160,080,000 cases of each check | the five Linux and macOS platforms (long parts) |
| V4 (norms, volumes of products) | derived | 0.99999 (V4.6, a volume below `2^-1022`; correct rounding) | the five Linux and macOS platforms (long parts) |
| V5 (structure, determinism, threads, tolerances) | exact | 0 wrong | the five Linux and macOS platforms (long parts); Windows MinGW-w64 and MSVC |
| V6 to V9 (evaluation, length, split, join, bounds) | derived under A1, A2 | 0.8660 (V6.1); joins 0 wrong | long parts on Windows MinGW-w64 and the five Linux and macOS platforms (section 5.2); MSVC |
| V10, V11 (exact contacts, parameters) | exact; derived | 0 wrong; 0.1452 | as V6 to V9 |
| V12 (oblique helices) | derived under A1, A2 | 0 missed roots; unresolved intervals 0.0029 | as V6 to V9 |
| V13, V14 (planar paths, tessellation) | derived; the deviation | 0.0453; 1.0000 (the sagitta reaches the deviation by design) | as V6 to V9 |
| V15 to V19, V26, V27 (layered solids) | exact; derived | 0 wrong; boundaries at most 0.0107 of the bound (V16.4); volume sums 0.9999 (correct rounding) | long parts on Windows MinGW-w64 and the five Linux and macOS platforms; MSVC |
| V20 to V23 (cuts) | exact; derived | 0 wrong; 0.1102 (V22.2); closed forms exact | long parts on Windows MinGW-w64 and the five Linux and macOS platforms; MSVC |
| V24, V25 (release fixtures) | derived chain bounds; exact | 9.6e-10 (sections), 6.6e-9 (boundary), grid 0.0100 | Windows MinGW-w64, MSVC, Alpine Linux musl, Linux ARM64, macOS ARM64; Linux x86-64 GCC 15.3 and macOS ARM64 under sanitizers |
| V28 (random invariants) | derived chain bounds | 5.7e-8 (V28.1 to V28.5), 5.4e-6 (V28.6); 0 wrong | long parts on Windows MinGW-w64, Alpine Linux musl, Linux ARM64 and macOS ARM64; the default cases on MSVC and MinGW-w64 Debug |

### 5.8 Claims not verified

These claims are stated on this page or in the headers and are **not** measured by a check:

- The library assumptions A1 to A3 (section 4.6) on the Microsoft runtime: its library
  documents no accuracy; V6.0 measures them there and passes (MSVC 2022, `t_path3`), and
  `t_geometry3` (V1 to V5) passes, but the bound rests on the measurement only (section 7).
- Sharpness: the chain bounds of V21, V22, V24, V25 and V28 are upper bounds; no check shows
  that they are tight, and the measured values are far below them (sections 5.4, 5.5).
- The removal volume of a cut along a sloped path, a ball, bull-nose or drill profile, or a
  tilted axis: refused, not modelled.
- Memory: the byte caps of `Limits3` count stored slabs and query inputs and results, not the
  memory of planar operations; the peak memory of section 5.6 is that of one process on one
  platform.
- Speed: no time budget is stated or checked for the 3D calls; section 5.6 records the times.
- The grid of V25.2 is a sampled secondary check, not an oracle.
- Sanitizers: AddressSanitizer and UndefinedBehaviorSanitizer run with GCC 15.3 on Linux
  x86-64 and Apple Clang 21 on macOS ARM64 over the 3D tests, the release test, the examples
  and the main planar unit tests (section 8), not over the long parts or the whole planar
  suite, and not with MSVC.


## 6. Exact decisions and stated bounds

Exact (the sign of a polynomial in stored doubles, evaluated in stages like the planar exact
kernel; the answer never depends on the stage):

- the side of a point against a plane given by caller doubles; zero vectors; parallel,
  anti-parallel and coincident planes; collinear frame axes; handedness of three axes; a line
  parallel to a plane (V3);
- line against a plane, an arc against a plane, a helix against a plane perpendicular or parallel
  to its axis, all with the plane in the path's local coordinates: classification and count
  (V10); the signs of the plane function at the ends of an oblique helix (V12);
- canonical forms (the zero sweep of `β = 0` among them), zero length, turn counts, path
  continuity, constant tip Z, the axis of an arc being `z`, a cutter axis being `+z`, frame
  equality (comparisons of stored doubles and integers and signs of products of differences);
- the turn counts of split pieces (the carry: an exact comparison of rays) and of joined
  pieces, so that `join(split(s)) == s` (V8);
- level order, slab membership, `sectionAt`, `sectionBelow` and `materialAbove` selection, the
  common refinement of two solids' levels and the regions active over each of its intervals,
  the equality of regions that decides merging and the algebraic Boolean cases (V15, V16,
  V18); the top of a cut (an exact sum rounded upward); a cutter radius against twice the
  reported length tolerance (`CutterBelowTolerance`, V20.7);
- the axial coordinate of a split at a level perpendicular to the axis (V8);
- planar decisions inside each slab, as the planar API (G3, G10).

With a stated bound:

- every computed coordinate: lifting, projection, composition (V1, V2), evaluation, split
  points, bounds (V6, V8, V9), contact points and parameters (V11);
- lengths and arc-length lookup (V7), volumes (V17), areas (G11, V21, section 4.7);
- a plane given in another frame than the path: it is transformed into the path's frame (V2
  error), and the classification is exact for the transformed plane;
- the three-axis frame check, the matrix check and planar recovery: parallel within `epsA` (V13,
  section 2.2);
- the joint test of `join`: the joint within `epsL + 8E` of the joined segment across its pitch
  (V8), which every split meets;
- the oblique helix against a plane: transcendental; roots bracketed to `epsT / 4`, stationary
  contacts decided only outside the evaluation error bound, and otherwise an explicit
  `NumericFailure` naming the unresolved parameter interval (V12). The result is never a guess.

## 7. Open derivations

The bounds of V6 to V14 are derived in their rows (section 5.2); the constants carry a margin
(the error terms of V6 sum to `64u` of the sizes, stated as `256u`). Open:

- A1 to A3 on the Microsoft runtime, whose library documents no bound: V6.0 measures them and
  passes with MSVC 2022 (17.14), as on MinGW-w64 and the five Linux and macOS platforms (section 5.2); no
  documented bound backs the measurement.

## 8. Verification record

The default suite is `ctest -E "t_noding_long_f8|bench_offset"` on a Release build (`-O2`;
`-Wall -Wextra -Wpedantic -Wconversion -ffp-contract=off -Werror` on GCC and Clang, `/W4 /WX`
on MSVC). With the Clipper2 oracle (the differential tests `d_*`) it has 105 tests (the sample
drawings add checks inside tests, not tests); a clean clone, without Clipper2, has 91. Six of them,
`t_manual3d_overview` to `t_manual3d_guarantees`, compile and run the listings of Part IV of the
manual and compare their printed output with the manual. With Clipper2, CTest discovers 693 tests
(`ctest -N`, `ctest --show-only=json-v1`); outside their configuration these are disabled: 582
with label `long` (configuration Long), 4 with label `bench` (configuration Bench) and
`d_open_replay` (configuration Replay). No test has a skip property. `t_noding_long_f8` and
the benchmarks are excluded from every run below.

| Platform | Default suite | Long parts of the 3D tests | Other runs |
|---|---|---|---|
| Windows 11 x86-64, MinGW-w64 GCC 13.1 | 105 of 105 (Clipper2) | – | – |
| Windows x86-64, MSVC 2022 (17.14, `/W4 /WX`) | 105 of 105 (Clipper2; the configuration tests in a Ninja build) | – | – |
| Linux x86-64, glibc, GCC 15.3 | 106 of 106 (Clipper2); the guarantee report `docs/guarantees.md` comes from this run (1,672 lines from 78 tests, 0 violated) | `t_geometry3` 7, `t_path3` 4, `t_layered` 4, `t_sweep3` 2, `t_ramp3` 3 | sanitizers (below) |
| Linux x86-64, glibc, GCC 11.4 | 105 of 105 | `t_path3` 2, `t_ramp3` 1, `r_release3` 1 | – |
| Alpine Linux x86-64, musl, GCC 13.2 | 105 of 105 | `t_ramp3` 2 | – |
| Linux ARM64, glibc, GCC 13.3 | 105 of 105 | `r_release3` 2 | – |
| macOS ARM64 (long double = double), Apple Clang 21 | 105 of 105 (Clipper2) | `t_geometry3` 1, `t_path3` 2, `t_sweep3` 2, `r_release3` 1 | sanitizers (below) |

On an Intel Core i9-14900T (Windows 11, MinGW-w64 GCC 13.1, Release) the default suite (105 tests)
takes 464 s at `-j8` beside other work. On the GCC 11.4, Alpine, ARM64 and macOS platforms the
suite ran one commit before the final version check of `t_headers`; `t_headers` ran again on the
final commit there and passes.

- **Long suite.** All 582 long tests ran for this release and pass, the 400 parts of the F8 gate
  (`t_noding_long_f8`) among them, each on one of five platforms: the two Linux x86-64 glibc
  platforms, Alpine Linux, Linux ARM64 and macOS ARM64 (section 12.5 of the manual gives the
  share of each). The table gives the long parts of the 3D tests that ran on each platform;
  together they are all of them (`t_geometry3` 8, `t_path3` 8, `t_layered` 4, `t_sweep3` 4,
  `t_ramp3` 6, `r_release3` 4).
- **Skips inside tests**, on every platform: the timing gates (`CAMCLIP_TIMING_GATES` off), the
  B3.12 probe (not decided), and the platform-specific checks of `t_threads` (T5 runs on Windows
  only; T4 needs an x87 unit and is skipped on ARM64). Every platform reports the intended skip
  and the intended violated lines of `t_check`, the self-test of the test harness; no other
  guarantee line is violated.
- **Sanitizers.** AddressSanitizer and UndefinedBehaviorSanitizer
  (`-fsanitize=address,undefined -fno-sanitize-recover=all`) over 46 tests: the 3D unit tests with
  `t_ramp3`, `r_release3`, `r_ramp3`, the examples, `t_headers`, `t_bench3d`, the main planar unit
  tests and the tests of the experimental planar headers (`t_medial_disk`, `t_medial_axis`,
  `medial_letters`, the six parts of `t_clearing`, `t_curves`). Apple Clang 21 on macOS ARM64 and GCC 15.3 on Linux x86-64 (leak detection on) give no report in
  CamClip code. Two tests need other flags. `t_domain` checks that an output no memory holds (`splitArcs`
  with about `6e15` vertices) fails with `bad_alloc`, which AddressSanitizer reports as an error before
  any exception, so it runs under UndefinedBehaviorSanitizer alone and passes. On macOS `t_threads`
  stops on an alignment report inside libc++'s `<regex>` (the test's own scan of the sources,
  `basic_regex::__parse`) and passes with `-fno-sanitize=alignment`. `t_cells` takes longer under the
  sanitizers on Linux than its timeout of 900 s and runs there without one.
- **Compilers**: GCC 11.4, 13.1, 13.2, 13.3 and 15.3, Apple Clang 21 and MSVC 2022 (17.14).
- **Not run**: the long parts under sanitizers; MSVC sanitizers; the long tests on
  Windows. No random case has failed, so no failing case is minimised.

## 9. Test coverage

- `geometry3.h`, `camclip3d.h`, `src/geometry3/`, `tests/unit/t_geometry3.cpp` and its long
  parts: V1 to V5 (section 5.1), subnormal scales included; frame round trips, frame
  transforms, inverse composition, parallel and coincident planes, invalid vectors and boxes,
  extreme scales, concurrent calls through the exact stage; an invalid request and a valid
  empty result tested separately; the installed 3D headers used by a consumer
  (`config_install`).
- `path3.h`, `src/path3/`, `tests/unit/t_path3.cpp` and its long parts: A1 to A3 measured on
  every platform (V6.0); V6 to V14 (section 5.2); both directions, ascending and descending,
  tilted frames, tangencies and near-tangencies, near-full turns, multi-turn intersections,
  split, trim, join and reverse invariants, paths, planar round trips, tessellation; the first
  demonstration as a runnable example (`examples/helix_split`, the test `example_helix_split`)
  and in the installed consumer (`config_install`).
- `layered_solid.h`, `src/layered/`, `tests/unit/t_layered.cpp` and its long parts: V15 to
  V19, V26 and V27 (section 5.3); disjoint, touching, nested, overlapping and coincident
  solids, through holes, thin floors and empty operands; queries below, at and above every
  level, adjacent doubles included; the separated-slab fixture; volumes exact up to one
  rounding and inclusion–exclusion; injected failures in every interval and an injected
  allocation failure leave no partial result; caps on slabs and bytes; concurrent calls;
  failure paths and caps of the queries; repeated queries measured (no cache; grouped unions
  for many distinct regions); the lower end of the domain (t18Small); the installed consumer
  cuts a prism (`config_install`).
- `sweep3.h`, `src/sweep3/`, `tests/unit/t_sweep3.cpp` and its long parts: V20 to V23 (section
  5.4); the tool-free `removePrism` and the cutter layer (`removal`, `cutStock`); straight and
  circular swept areas and volumes against closed forms, stationary cutters, plunges,
  repeated, partial (in XY and in Z) and no-contact cuts; ramps, helices with rise, arcs about
  another axis, other profiles and tilted axes refused explicitly with the move's index; a
  rejected ramp first, in the middle or last, and an injected failure in any move, leave the
  stock unchanged; non-cutting moves remove nothing; the lower end of the domain (automatic
  tolerances below `2^-250` handed on as 0, also in `layered_solid.h` and
  `intersect(path, plane)`), the reported tolerance (the box of the stock and the grown moves,
  never below a nested `eps`), small cutters flagged `CutterBelowTolerance`, collapsed
  centrelines measured; the installed consumer cuts a slot (`config_install`).
- `tests/replay/r_release3.cpp`, `examples/stock3d`: V24, V25 and V28 (section 5.5); plain
  numeric fixtures only; the replay rules (near planar ends without a turn word refused,
  refusals without partial data) and the failure handling of section 3.1; seeded random
  invariants (exact and arbitrary rigid motions, subdivision, the volume identity, monotonic
  removal) with their seeds saved (default 20261817, long parts 20261817 + 100 i); every
  failure prints its section, seed and case.
- Benchmarks of segment, turn and slab counts, repeated cuts and 1,000 levels (`tools/bench3d`,
  section 5.6; `t_bench3d` in the default suite).
- The version constants: `version.h`, `versionString()`, CMake `project()` and the package
  version file; `t_headers` checks them.
- Install and subdirectory consumers: `config_install` (the installed package, a planar
  consumer with `find_package(CamClip 1.0)`, a 3D consumer) and `config_subdirectory_config`
  in the default suite, `config_subdirectory` in the Long suite, `config_noclipper` and
  `config_long_label`.

## 10. Experimental: sloped and curved cuts

`camclip/experimental/ramp3.h` bounds the cuts that `cutStock` refuses: ramps and helices with
rise (any tip level change along a line or an arc about the local z axis), arcs and helices about the
local x or y axis, and tools with a
curved end. It is **not part of the supported API**: `camclip/camclip3d.h` does not include it,
its names and results may change, and none of the guarantees V1 to V28 covers it. Its checks
are listed below; they are measured, not derived.

### 10.1 What it computes

The swept volume of such a cut has sloped or curved faces, which a layered solid cannot hold
with finitely many slabs. The layer therefore bounds it slab by slab:

- **inner**: points the tool removes at every level of the slab, removed for certain;
- **outer**: points the tool reaches at some level of the slab; nothing outside is removed.

`cutRamp` (one move) and `cutPathBounded` (the cutting moves of a path, as one transaction)
subtract only the inner bounds. The stock they leave holds every point the exact cut would leave,
plus a staircase along the sloped and curved faces. On any failure the stock is unchanged bit
for bit. `rampBounds` returns the bounds without cutting, and the last argument of
`cutPathBounded`, `outerBounds`, receives the union of the outer bounds of the path, for showing
the material that may or may not remain.

**Tools.** `Tool3` is a vertical tool along +z of the stock's frame whose tip is the lowest
point on its axis. At height `u` above the tip (`0 <= u < length`) it cuts the disc of radius
`rho(u)`:

| Profile | `rho(u)` | Curved height `hc` |
|---|---|---|
| `FlatEnd` | `r` | 0 |
| `BallEnd` | `sqrt(u (2r - u))` below `r`, then `r` | `r` |
| `BullNose` (corner `c`, `0 < c <= r`) | `r - c + sqrt(u (2c - u))` below `c`, then `r` | `c` |
| `Drill` (point angle `a`, `0 < a < pi`) | `u tan(a / 2)` below `hc`, then `r` | `r / tan(a / 2)` |

`hc` must be below the cutting length. `rho` is nondecreasing and concave in `u`.

**Slabs and budgets.** Slabs crossed by the floor of the cut, by the curved part of the tool, or
by the top of the cutting length are made thin. Three budgets set them:

- a width budget `W`: the unresolved band, measured along and across the path, is at most `W`;
- a step budget: the thickest slab (the height of one step of the staircase);
- a volume budget: the width or step is halved until the unresolved volume is within it.

Other levels are one slab. The cutter at tip level `z` cuts up to `z + length` rounded up to a
double, as in `cutStock`, so the two layers give a level move with a flat end the same levels. A
plunge needs fine slabs only over the tool's curved height. A level
move with a flat end is one slab. The slab count is known before any planar work, and a count
above `Limits3::slabs` (or `2^20`) is refused with `ResourceLimit`.

**Construction.** For a line move the cutter's centres are collinear and the radius at a slab
level is concave in the tip level. So:

- the convex hull of the discs at a grid of tip levels lies inside the exact section;
- the hull of discs carrying each grid interval's largest radius holds the exact section.

The hulls are built directly, with no planar sweep. A rising arc or helix with a curved tool is
handled in two parts:

- the tips that cut at the full radius: one planar sweep of a disc;
- the tips in the tool's curved band: hulls along chords of the helix, with the arcs of each hull
  replaced by straight edges.

A chord of angle `D` lies within `R (D^2 / 8 + D^3 / 48)` of the helix at every tip level, and
the discs shrink (inner) or grow (outer) by that much. The edges are inscribed for an inner
bound and circumscribed for an outer one. Other arcs and helices take one planar sweep per run
of tip levels of equal (quantised) radius; a piece of a full turn or more is the annulus about
the axis. The radius quantum is the finest that the width and the step budget ask for. The pieces of one slab are united in one `makeRegion`.

`cutPathBounded` bounds cutting moves that follow one another together when there is no volume
budget: any moves of a flat end, and level moves at one tip level of a curved tool (in each slab
these have one inner and one outer radius). The slabs of such a run are cut at the levels of all its moves. In
each slab the tips of a move that matter are one piece of it, and pieces that join end to start
are swept as one path, by one planar sweep in place of one per move and their unions. (A ramp, the
level arc it leads into and the ramp out of it are pieces of one ring; a union of two such pieces
compares circles that are equal to within rounding, the slowest case of the planar kernel.) Ends
within `eps / 16` count as joined. A run has at most 16 moves, and a move joins only when the
extra slabs cost less than the unions saved.

Line moves of a curved tool that follow one another at any tip levels (short moves over a curved
surface, for example) are bounded as a chain of at most 256 moves, up to the next four level moves at one tip level (a run
as above). In a slab the chain is a row of
discs along the path, each with its own radius, and the bound is the union of the hulls of
neighbouring discs. That union is one loop under the non-zero rule: down one side of the chain and
up the other along the common tangents, with an arc of the shared disc at each join. As a cycle the loop is the
sum of the hulls less the shared discs, and a point of a shared disc lies in both of its hulls: so
the winding number is at least 1 in the union and 0 outside.

- Inner: discs at tip levels at most `hc / 32` apart, with the radius at the bottom of the slab. This
  radius is concave along a move, so the hulls lie inside the section.
- Outer: each disc has the larger radius, at the top of the slab, of the lowest tips of the two
  intervals that it ends.
- The loop has straight edges only: chords (inner) or tangents (outer) in place of arcs. With every radius
  `t` smaller (inner) or larger (outer), discs that lie within `t` of the hull of their neighbours are
  left out. `t` is the least of `r / 2048`, 1/64 of the step and 1/1024 of the width
  budget; the reported width holds `4 t` for it.

An arc or helix about `x` or `y` (a move in a vertical plane) is bounded, with any tool, by the chain of
its chords. The chords have equal turns `d`, so at equal parameters the curve and its chord are at
most `R d^2 / 8` apart (`R` the radius of the arc). With `e` at least this, the disc of a tip `p` of
the curve holds the disc at the matching chord point with its radius smaller by `e` and its tip level
taken `e` higher, and lies in the one with both changed the other way. So the bounds of the chords with
these margins are bounds of the curve.

- `e` and the `t` of a chain with such arcs are `r / 512`, at most 1/16 of the step. Under a width budget `W` they are
  the `t` of line moves, and `e` is also at most about `W^2 / (64 max(r, R))`, as the tip level counts
  for a width of about `2 sqrt(R e)` where the curve is level.
- All chords have the slab levels of the whole arc: those of one sloped move from its lowest to its highest
  point.
- The arcs of a curved tool join the chain of the line moves and arcs around them. An arc of a flat end is bounded alone.

Other moves are bounded one by one.

With a curved tool the moves of a path share their slab levels: equal steps from the lowest tip in
the stock (or the floor of the stock) to the top of the stock, and halves of these steps for a move
that needs thinner slabs. A union of sloped moves then has about as many slabs as one of them, not
the levels of every move. The floor of a level move or plunge and the top of every move are levels
as well. The lowest tip of a sloped move is none: the slab around it has no inner bound from that
tip, at most one step of height.

The bounds of neighbouring runs are united in pairs, then the pairs, and so on, so each bound
passes through about `log2(n)` unions for `n` runs. Slabs above or below the stock are not made.

**Margins.** The inner discs shrink by `delta = 16 eps` and the outer ones grow by it. `eps` is
the length tolerance of the XY box of the move grown by `2r`; `cutPathBounded` uses one `eps` for
the whole call, that of the box of the stock and of every cutting move so grown. Tip levels at a cut piece are
narrowed (inner) or widened (outer) by `2 eps`; a plunge needs no level margin.

**Report** (`RampReport3`):

- the slab count;
- the bound on the unresolved width;
- the thickest band slab;
- the unresolved volume: the sum of (outer area minus inner area) times thickness;
- the margins used;
- `uncertainVolume`: the stock the cut keeps that the outer bounds still cover, that is,
  `volume(stock - inner) - volume(stock - outer)`, with the bounds of every cutting move of a
  path united first.

### 10.2 Checks

`tests/unit/t_ramp3.cpp` has a default part and six long parts (count 40, seeds 20261818 + 100
`i`). Its oracles are independent of the library: an exact one for a flat end along a line
(an interval of parameters per condition) and a sampled one otherwise. A sample is a real cutter
position, so it proves a removal; a point counts as kept only when no sample comes within the
sampling step of covering it.

- **R1, containment.** Every point the cut removes is removed by the exact cut. This includes
  points just inside every inner bound, at the bottom of its slab and just below its top. Without
  the inner rule's level limit, the test fails 1,696 of these points.
- **R2, completeness.** Every point the exact cut removes lies in the outer bound of its slab,
  and a point the cut keeps lies outside the inner bound.
- **R3, refinement.** The width stays within the budget, and halving the budget about halves the
  unresolved volume.
- **R4, symmetry and special moves.** A move and its reverse give the same stock bit for bit. A
  level flat move and a flat plunge are each one slab.
- **R5, budgets.** A budget that needs more slabs than the cap is refused with the stock
  unchanged; a width or step the margins cannot meet is refused.
- **R6, refusals.**
- **R7, closed forms.** Ball, bull-nose and drill plunges and a ball-end slot satisfy
  removed ≤ exact ≤ removed + unresolved, with the missing volume shrinking with the step.
- **R8, volume budget.**
- **R9, paths.** A path is one transaction.
- **R12, moves that follow one another.** Random chains of 3 to 10 moves and passes of ramp, level
  arc and ramp on rings of one centre, with a flat end; random chains, and chains of level moves and
  plunges, with a ball, bull nose or drill. The path removes only points that some move removes, and
  every point that the exact cut removes lies in its outer bounds. Its removed and uncertain volumes
  together hold the volume removed with a step four times finer. With a flat end it removes all that
  the same moves remove one call at a time. With a curved tool it removes all that slabs of the step
  must reach: what a flat end removes that lies inside the tool, one step above its place.
- **R13, chains.** Short line moves over a wavy surface (rows, spirals, walks with sharp turns and moves
  back along the last one) with a ball, bull nose or drill. Every corner and every middle of an edge of
  the inner bound lies in the exact section at the bottom of its slab (the distance to the cutter is
  convex along a line move, so its minimum is found by a search). Points of the cutter's rim at
  positions on the path, mostly just below the top of a slab, lie in the outer bound. For a short chain
  the whole rim is checked against both bounds: the inner one reaches it within 2 % of the radius.
- **R14, arcs about x or y.** Random arcs and helices about `x` or `y` (whole turns included) with every
  tool, and rows of arcs and lines over domes and through dishes in one call, against the exact curve.
  Every corner and middle of an edge of the inner bound lies in the exact section at both ends of its
  slab. The outer bound holds the cutter's rim at the top of each slab, and the inner one reaches the rim at the
  bottom within 3 % of the radius. For one arc the slabs also cover the whole height of the cut, and every corner of the
  outer bound is within the reported width of the inner one (but in slabs where a part of the arc begins or ends). Flat ends
  over the top of wide domes have a slab level between the top chord and the curve.
- **R10, tool conventions.** Each profile is checked against independent references:
  - the standard drill point lengths (0.300 D at 118 degrees, 0.207 D at 135, 0.5 D at 90);
  - the sphere of a ball and the torus of a bull nose;
  - the tip at the bottom;
  - the mapping from `Cutter3`.
- **R11, levels.** At 2,000 tip levels (400 in the default part), whose tops round up, down or not at all, a flat end's
  level line, level arc and plunge are one slab with the levels of `cutStock` and the full radius
  (less `delta`) in the inner bound. Above its curved band a plunging drill, ball or bull nose has
  the full radius at every step budget. At 200 levels (80) the reported width and step of a ramp are
  within their budgets.

`tests/replay/r_ramp3.cpp` holds the consumer fixtures:

- helical bores with a flat end (helix radius below and above the tool's) and with a bull nose;
- a zig-zag ramp entry into a slot with a bull nose;
- a ball-end slot entered by a ramp.

Each fixture's exact removal has a closed form. Each satisfies removed ≤ exact ≤ removed +
uncertain, and the uncertain volume halves with the step. `cutStock` refuses every fixture with
the stock unchanged.

`tools/bench_ramp3.cpp` measures `rampBounds` over decreasing steps for a ramp and a helix with
each profile, and a drill plunge, and `cutPathBounded` for three passes of ramp, level arc and
ramp on neighbouring rings (flat end) and for a level zigzag (bull nose) a raster of short lines over a wavy surface (ball) and rows of arcs in vertical planes (ball). Each row gives the time, peak memory, slab count, unresolved
volume and width. It fails only on a failed call or an unresolved volume that does not about
halve with the step. The default suite runs it as `t_bench_ramp3` (`--quick`); the table runs in
the Bench configuration (`ctest -C Bench -R "^bench_ramp3$" -V`).

### 10.3 Promotion gate

The layer becomes supported only when three conditions hold:

1. its containment argument (the margins of section 10.1 against V6, V8, V21.5 and the planar
   bounds of `sweep()` and `makeRegion()`) is written as a derivation;
2. its checks pass on every platform of section 8;
3. a consumer's fixtures show that the bounded cut is useful.

Until then a program keeps its own simulation for sloped and curved cuts.
