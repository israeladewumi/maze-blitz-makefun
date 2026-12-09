# 64-Maze Blitz solver

Entry for the [64-Maze Blitz: Fastest Python Solver Wins](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142) bounty on make.fun.

[![Bounty](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![Rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/israeladewumi/maze-blitz-makefun/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![Reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/israeladewumi/maze-blitz-makefun/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

Fastest-path solver for batches of grid mazes: for each maze, the fewest
4-directional steps from `S` to `E`, or `-1` when `E` is unreachable.

## How it works

The solver reads the batch from the single file in `/input` and writes one
answer per line to the matching file in `/output` (falling back to
stdin/stdout when `/input` is absent). Each maze is solved by the cheapest
exact engine for its structure, chosen deterministically from the input:

- **Monotone shortcut** — a greedy walk and a capped depth-first search
  over moves that reduce the Manhattan distance. A path found this way
  has length equal to the Manhattan distance, so it is optimal. The
  attempt is gated on a sampled wall fraction, and the DFS only runs
  when the greedy walk made real progress or the sample is dense, so
  mazes it cannot settle cost almost nothing.
- **Bit-parallel BFS** — the grid is packed into a Python integer (one
  bit per cell, plus its 180-degree rotation) and frontiers expand with
  a handful of big-integer shifts and masks per layer. The search runs
  from whichever endpoint sits closer to its coordinate origin, so the
  frontier integers stay small while they grow. After six layers, a
  wide frontier triggers a short expansion from the far endpoint in
  rotated coordinates: a walled pocket exhausts there immediately, and
  otherwise its visited set shortens the main search. If the frontier
  stays narrow on a winding maze, the search hands over to the
  bidirectional cell BFS below.
- **Cell BFS** — flat padded-grid breadth-first searches sharing one
  state bytearray: a bidirectional version that expands the smaller
  frontier (first contact between the two visited sets is the exact
  distance) and a one-sided version for corridor-heavy mazes.
- **Corridor A\*** — for near-pure corridor mazes (serpentine and spiral
  layouts), degree-2 chains are walked lazily as weighted edges between
  junction cells and searched with A\*. Long straight runs are finished
  with byte searches instead of step-by-step walking.

Engine selection uses the packed mask's degree statistics (the fraction
of degree-2 corridor cells), computed with bit-parallel neighbor masks;
a cheap degree-3 prefilter skips the full statistics whenever they
cannot change the routing.

## Properties

- Python 3.13, standard library only, no network.
- Deterministic: no clocks, no randomness; repeated runs are byte-identical.
- Handles non-square grids, edge and wrap traps, unreachable pockets, and
  answers well beyond 1000 steps.
