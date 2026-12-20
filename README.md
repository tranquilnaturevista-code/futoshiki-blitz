# Futoshiki Blitz

[![make.fun competition](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/tranquilnaturevista-code/futoshiki-blitz/rank.svg)](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/tranquilnaturevista-code/futoshiki-blitz/reward.svg)](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Entry for the make.fun bounty
[Futoshiki Blitz: Fastest Inequality Grid Solver](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989):
solve batches of Futoshiki puzzles (N = 4..8, up to 32 per file) as fast
as possible. Each run reads `/input/<id>.in` and writes the solved grids
to `/output/<id>.out`; scoring is least CPU time among entries that pass
every test.

## How it works

`main.py` keeps each cell's possible values as a bitmask and drives
propagation with a work queue of cells whose domain shrank:

- a cell reduced to one value removes that value from its row and column;
- an inequality `a < b` trims `a` below `b`'s largest remaining value and
  `b` above `a`'s smallest remaining value — including the endpoints
  (`b` cannot be 1, `a` cannot be N) — so bounds travel through empty
  cells and along inequality chains;
- a value that fits in only one cell of a row or column (hidden single)
  is placed there; only rows/columns whose cells changed are rescanned.

Search branches on the open cell with the fewest remaining values (ties
broken by inequality degree), trying larger values first, and copies the
small domain list per branch. Lookup tables replace `bit_length`/
popcount calls in the hot loop.

Local timings (this machine, in-process per batch): the kit's 31-puzzle
practice file solves in ~10 ms; generated minimal-clue 8x8 batches of
20 puzzles with few givens and many inequalities take ~25–35 ms.

## How to run

```sh
python3 -P -s main.py
```

Reads the batch from `$MAKEFUN_INPUT_DIR` (fallback `/input`) and writes
to `$MAKEFUN_OUTPUT_DIR` (fallback `/output`). With no input file
present it reads stdin and writes stdout, for local checking.
