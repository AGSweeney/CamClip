# helix_split

A three-turn descending helix split at a level, both pieces measured, and the original recovered
from the pieces without tessellation (`camclip/path3.h`, `docs/geometry3d.md` V7 and V8).

The helix has radius 10 about +Z, starts at (10, 0, 0), turns three times counter-clockwise
(sweep 6π) and descends 12. Its end is the start 12 lower, so the three turns are given
explicitly (`arc3(start, end, centre, clockwise, turns)`); equal end points never imply a turn.

```sh
helix_split          # split at Z = -6
helix_split -2.5     # split at another level
```

At Z = -6 the split point is half the sweep from the start, (-10, 0, -6), and each piece has
length hypot(30π, 6) = 94.43857242133863. The pieces share the split point bit for bit, the
split point has the level as its Z bit for bit, and `join` gives the original segment back bit
for bit: the pieces keep the centre, the radius point and the direction, and their turn counts
add up exactly.

The example runs in the default test suite as `example_helix_split`; its exit status is 0 when
every check passes.
