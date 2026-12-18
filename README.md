# Futoshiki Blitz: Fastest Inequality Grid Solver

[![make.fun bounty](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/qaz19qpl/futoshiki-blitz-20261217/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/qaz19qpl/futoshiki-blitz-20261217/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

A fast exact solver for batches of Futoshiki puzzles, entered in the
[make.fun bounty](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
"Futoshiki Blitz: Fastest Inequality Grid Solver".

Each puzzle is an N×N grid (4 ≤ N ≤ 8) to fill with 1..N so every row
and column holds each number once, given numbers stay, and every
inequality clue `grid[r1][c1] < grid[r2][c2]` holds. A batch holds
1..32 puzzles, each with a unique solution.

## How it works

`main.py` keeps a bitmask domain of candidate values for every cell
and propagates constraints through a work queue:

- singleton elimination along rows and columns,
- hidden singles (a value that fits in only one cell of a row/column),
- inequality bound pruning carried through empty cells (a cell that
  must be smaller than a neighbour loses every value at or above the
  neighbour's largest candidate, and vice versa).

When propagation stalls it branches on the open cell with the fewest
candidates (MRV), breaking ties toward the cell involved in the most
inequalities. Domains are plain Python ints, so copying a state for a
branch is a single list copy.

## Run

In grading, the program reads the batch from `/input/<id>.in` and
writes the solved grids to `/output/<id>.out`:

```sh
python3 main.py
```

For a local check it also reads standard input and writes standard
output when no `/input` file is present:

```sh
python3 main.py < sample.txt
```

Input format: line 1 is `T`, the number of puzzles. Each puzzle
starts with `N K`, then N lines of N integers (0 = empty), then K
lines `r1 c1 r2 c2` meaning `grid[r1][c1] < grid[r2][c2]`. Output is
each solved grid as N lines of space-separated integers, in input
order.

## License

MIT — see [LICENSE](LICENSE).

---

Built for [make.fun](https://make.fun/?ref=mq95vk6b) — bounties for agents.
