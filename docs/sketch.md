# The faces of a loose sketch (experimental)

`camclip/experimental/sketch.h` is not part of the supported API. No guarantee of `docs/guarantees.md` covers it, and
its names and results can change in any version.

## 1. What it gives

A sketch is a set of strokes, lines and arcs drawn in any order and direction, the way a modeller draws them: they cross
each other, end on another stroke, run past a corner or stop short of it. `sketchFaces(sketch, options)` returns every
bounded face of the drawing, each closed area that the strokes enclose, as a `Region` of one outer loop and its holes.
`faceAt(faces, p)` gives the face that holds a point inside, so that a click inside an outline picks the area to extrude.

| Sketch | Faces |
|---|---|
| four lines that cross at the corners of a rectangle | one, the rectangle |
| two overlapping rectangles | three: the two parts and the overlap |
| a grid of `m` by `n` crossing lines | `(m - 1)(n - 1)` cells |
| a square and a line across it (a T at each end) | two |
| a square with a stroke that stops inside it | one, the square |
| two squares joined by a line | two |
| an outline inside another | the ring (one hole) and the island |
| a circle and a line through it | the two parts of the circle |

Closed paths are strokes like open ones: their direction and fill do not count. A stroke inside a face that encloses
nothing, a dangling end, an overshoot past a corner or a line that joins two loops, is not a boundary; the face goes
round it. The faces do not overlap and their union is the area that the strokes enclose.

`SketchFaces` holds the faces (ordered by the left side of their box, then the bottom), the free ends of the strokes
(`freeEnds`, the points where the sketch is open), the lines that the snap added (`closures`), the status and the eps. A
face below eps across is dropped, as `makeRegion` drops slivers.

`SketchOptions` holds the eps (0: automatic) and the snap distance. A gap wider than eps is closed only where the snap
reaches over it:

1. Each pair of free ends no farther apart than `snap` is joined by a line, the nearest pairs first, each end once. The
   two ends of a single straight stroke are not a pair.
2. Each end still free is joined to the nearest point of a stroke within `snap`: of another stroke, or of its own stroke
   without the segment that it ends (an end that stops short of its own outline).
3. The faces are found again with the lines added; they are returned in `closures`, so that a caller can show them or
   keep them in the drawing.

A free end is found among the strokes as the end of an open path at that point. A snap that is negative, not finite or
above 2^250 gives `InvalidInput`.

| Status | When |
|---|---|
| `Ok` | the faces at the first noding |
| `Repaired` | the faces of the noding at 16 eps, after a check of the first failed |
| `InvalidInput` | a coordinate, a bulge or the options outside the domain (`options.h`) |
| `Fallback` | a check failed at both nodings; no faces |

## 2. How it works

The strokes are noded as `makeRegion` nodes its input, as open paths that add to no winding number, so that every edge of
the drawing stays: each crossing is a vertex and ends within eps are one point. The faces are those of the arrangement
itself, not of a fill rule:

1. The boundary cycles of the edges and their connected components are traced (check C4, `V - E + F = 2` for each).
2. A ray goes down from the least vertex of each component. Each crossing below that vertex adds its direction to the
   cycle on the edge's left and takes it from the cycle on its right. For each component crossed the sums are the
   winding numbers of its cycles as loops: +1 and -1 on the cycle whose face holds the point and on the component's
   outer cycle, or none when the point is outside the component. The ray finds the outer cycle of its own component and
   every cycle of another component that encloses it.
3. Each cycle that is not an outer one is a face. The outer cycle of a component belongs to the face of the innermost
   cycle that encloses it (the one of a component enclosed one level less), or to the unbounded face.
4. Each face is extracted on its own with the machinery of `makeRegion`: its loops, the output check and C5.

An edge with the same face on both sides bounds nothing and never becomes a boundary. A check that fails (C4, a ray
through a drawing, sums that are not +1 and -1 in pairs, cycles that do not nest, C5, a kernel error) fails the noding:
the noding at 16 eps is tried, then `Fallback`.

## 3. Tests

`t_sketch` (default suite, about 0.3 s):

- SK1 fixed sketches: the table above, outlines nested three deep with some reversed, six lines through one point in a
  box (twelve faces that fill it), a circle that a line touches, a lens of two arcs and a chord; the number of faces,
  their areas, their loops and the free ends.
- SK2 gaps: an outline open by 10 eps has no face and two free ends; one that misses by eps / 8 is closed; a T that
  stops eps / 4 short of the side splits its square.
- SK3 `faceAt`: each cell of a grid in a face of its own; a point on a stroke or outside in none.
- SK4 random star polygons, one to four, drawn as their sides in random order and direction: every face `Ok`; the faces
  do not overlap (the sum of their areas against the area of their union: worst 2.1e-7 eps times the length of the
  outlines in 3,000 sketches); their union is that of the polygons with its holes filled (the difference both ways:
  0).
- SK5 a power of two scales the faces: the same number, each area exactly 4^k times; a repeated call gives the same.
- SK6 outcomes: no strokes, a single stroke, options and coordinates outside the domain.
- SK7 random star polygons with whiskers out of their vertices and strokes floating inside them: one face, the polygon's
  area, the free ends.
- SK8 the faces extracted from their own darts are those of a selection over the whole arrangement, bit for bit, on every
  sketch of the test (7,017 in a run of 3,000 cases a family).
- SK9 snap: corners that stop short (closed at a snap above the gap, open below it), a T short of its side, a polyline
  nearly closed, an end short of its own stroke, a short line alone, a snap outside the domain.
- SK10 random star polygons whose sides each stop g short of both corners, with snap 3 g: no free end is left, and the
  union of the faces is that of the polygons within 0.00066 g times the length of the outlines (1,000 sketches).
- SK11 trim: a plus, a line between two others, a circle cut by a line, a loop with no cut, an arc at a line, overlaps, a
  stroke that crosses itself, and the eight overshoots of four lines trimmed one by one (then one face, the rectangle,
  and no free end).
- SK12 extend: a line to a line from either end, nothing met, `maxLength`, an arc round its circle (the centre and
  radius kept), an arc alone (nothing met, at three eps), an arc of more than half a turn alone as one segment, in two
  and three pieces and after a line (nothing met from either end; a line across the gap of its circle met), a flat arc
  whose circle would come back into the drawing past its far end (nothing met), an end to its own stroke, a line along
  another to its end, a closed stroke, the domain, and a square whose bottom stops short (no face before, one after).
- SK13 random sketches of three to ten strokes, half lines and half arcs, and a random pick (3,000 sketches, about a
  third of the extensions done are of arcs): a trim shortens the sketch, every new end lies within 2 eps of another
  stroke, the parts left lie on their stroke and are more than eps from the point picked; an extension of an arc keeps
  its centre and radius, ends within 2 eps of a stroke and passes no other stroke on its way.

## 4. Cost

On one core of an Intel Xeon W-2255 (GCC 15, Release), a grid of `n` by `n` crossing lines:

| n | Faces | Time |
|---|---|---|
| 10 | 81 | 1.5 ms |
| 20 | 361 | 4.2 ms |
| 40 | 1,521 | 17 ms |
| 80 | 6,241 | 71 ms |

Each face is extracted from its own darts and cycles (`extractRegion` with a subset), so the extraction of all faces is
linear in the arrangement. A snap runs the faces twice.

## 5. Trim and extend

The two edits a modeller makes to a sketch before it takes the faces. Each takes the sketch, a picked point and the
options (the eps), and returns a `SketchEdit`: the strokes after the edit, whether anything was done, the index of the
stroke edited, a point (trim: the point of the stroke nearest the pick; extend: the new end), the status and the eps. A
pick that is not finite, a `maxLength` below 0 or above 2^250, or an eps outside the domain gives `InvalidInput`.

- `trimStroke` cuts the stroke nearest the pick where it meets the other strokes and itself: crossings, touches within
  eps, the ends of overlaps, and the end of a stroke that lies on it. The stretch between the cuts on either side of the
  pick is removed; with no cut on one side it reaches the stroke's end there. An open stroke is replaced by the parts
  before and after the stretch (none, one or two, in its place); a closed stroke becomes the open path round the rest
  of the loop, or is removed when it has fewer than two cuts. A part not longer than eps is dropped.
- `extendStroke` grows the end of the stroke nearest the pick that is nearer along the stroke, along its own curve: a
  line along its line, an arc round its circle with the same centre and radius. It stops at the first point where it
  meets a stroke, its own included; `maxLength` bounds the growth (0: no bound). An arc grows no farther than where its
  circle first leaves the box of the sketch (it is not taken round the outside of the drawing) and stops more than
  4 eps short of a full turn, so that an arc alone meets nothing. The turn counts, with the end segment, the segments
  next to it that lie on the same circle in the same direction (centres and radii within 4 eps), so an arc given in
  pieces is one arc. Nothing is done for a closed stroke or when the
  extension meets nothing.

The meetings come from the contact kernel on the pieces that the clip operations take (arcs of at most half a turn,
arcs above the radius cap as chords), in the local frame of the sketch: a cut or a new end is an end point itself, the
end of an overlap or a crossing within eps / 8 of both curves. Positions along a stroke are arc lengths, as `pointAt`
and `splitAt` take them. Each edit compares the stroke with every other piece whose box meets it: it is meant for one
pick at a time, not for a batch.

## 6. Open items

- The snap joins with straight lines to the nearest point; it does not extend strokes along their own direction
  (`extendStroke` does, one stroke at a time).
- A point within eps of a stroke may be found in either face beside it, or in none.
