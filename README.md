# Sliding 15-Puzzle Blitz — Folded Pattern Tables

[![make.fun](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![rank](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/IqbalRebel21/musecloe-sliding15-20261227/rank.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![reward](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/IqbalRebel21/musecloe-sliding15-20261227/reward.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)

Exact fastest solver for the 4x4 sliding 15-puzzle: reads every board in
`/input/<id>.in` and writes the minimum number of single-tile slides for
each board, one per line, to `/output/<id>.out`.

## Method

Additive (disjoint) pattern databases with the blank folded away, searched
with A*:

- The 15 tiles are split into groups of 6, 6 and 3. For a 6-tile group the
  table stores, for every arrangement of its tiles, the fewest moves of
  those tiles that bring them home (and the blank home), minimised over
  the blank's starting cell. In the abstract space the blank moves for
  free through cells of other groups, so only the connected component of
  the blank matters; the table was built by breadth-first search over
  those folded states (see `build_table.py`, which regenerates it).
- One 6-tile table serves both 6-tile groups: the second group is the
  vertical mirror of the first, so its tile positions are mirrored before
  lookup. The 3-tile group uses a small exact table that includes the
  blank. A second, rotated division of the tiles into 6/6/3 reuses the
  same tables, and the heuristic is the larger of the two divisions'
  sums.
- Each table value is a lower bound on the moves its group's tiles must
  make, the groups are disjoint, so each division's sum never overshoots
  the true optimum. A* therefore proves every answer minimal: it stops
  only when no open board can lead to a shorter solution.

The tables are kept in `table.txt` as base64 of zlib-compressed bytes
(text, well inside the 1 MiB repository limit) and decoded once at start.

## Run

```sh
python3 -P -s main.py   # reads /input/<id>.in, writes /output/<id>.out
```
