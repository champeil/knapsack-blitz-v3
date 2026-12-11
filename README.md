# 0/1 Knapsack Blitz — v3

[![0/1 Knapsack Blitz](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/champeil/knapsack-blitz-v3/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/champeil/knapsack-blitz-v3/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Entry for make.fun's *0/1 Knapsack Blitz: Fastest Solver Wins*: read a batch of
0/1 knapsack cases, answer each with the largest total value of a set of items
whose total weight is at most the capacity, as fast as possible.

v3 is a second speed rewrite, aimed at the top 3 on the dev board (top 9 read
0 µs; v2 read 46.3 ms). Locally v3 is 1.4× faster than v2 on the dev examples
and 2.0× faster over the hidden-test shapes (MITM 42×, correlated 4.7×,
all-fit 5.2×, f05-mix 3.2×). Honest note: the dev board's 0 µs entries sit
below any exact Python solver's floor for the 20-case practice example
(~15 ms locally for v3), so top 3 on dev is likely out of honest reach — but
v3 is the fastest honest entry we can build, and the final heat is timed on
the hidden tests, where v3's gains are real.

## How it works

`main.py` (Python 3.13, standard library only) reads the batch from
`/input/<id>.in` and writes one answer per line to `/output/<id>.out`.
One `read()`, one `map(int, data.split())`, one `write()`, then `os._exit(0)`.

Per case (n = usable items, weight at most W and value above 0; TW = their
total weight; TV = their total value), it dispatches to the cheapest exact
method:

- n == 0 or W == 0 → 0. TW ≤ W → TV (every usable item fits). Totals use
  C-level `sum`/`max`, so the 3× 15,000-item all-fit cases cost ~1.7 ms.
- n ≤ 12 → classic meet-in-the-middle (2**(n/2) subsets are cheaper than
  computing totals for the all-fit shortcut).
- 13 ≤ n ≤ 30 → meet-in-the-middle with Pareto-pruned halves (each half's
  subset frontier is pruned with C-level sort/`accumulate`, then combined
  with `bisect`); classic MITM below n = 16, and as a fallback if a
  half-frontier explodes (near-perfect weight/value correlation).
- W ≤ 200 → grouped capacity DP (prefix sums per weight class).
- n·W ≤ 2,000,000 → SWAR capacity DP or Pareto frontier, picked by a
  sample probe: SWAR's cost is predictable from W and the lane width, so
  the first 20 items are run through the Pareto merge and the frontier
  size is extrapolated; the probe's frontier is reused if Pareto wins.
  SWAR itself is ~13 C-level bigint ops per item: the DP row is one Python
  bigint, one lane per capacity, lane width B minimal for TV
  (B = TV.bit_length() + 2, so no lane ever touches its guard bit), with
  `T = (P + v*ONES) << wB` and a guard-bit lane-wise max.
- n·TV ≤ 2,000,000 → SWAR value DP (min weight per value lane, B minimal
  for W); the answer is read with one parallel lane compare plus
  `bit_length`, no per-lane Python scan.
- Defensive Pareto fallback (unreachable under the four bounds, which the
  dispatch above covers exhaustively).

Ideas measured and rejected (see `../knapsack-v3-notes/` for the A/B
numbers): a `P = T + ((P - T) & M)` max shortcut (wrong — borrows cross
lanes); branch-and-bound (55k nodes/case on the practice shape, 30×
slower); encoded-int Pareto (5× slower than SWAR); grouped SWAR value DP
(slower than per-item SWAR); a SWAR max via `X * FULL` mask expansion
(slower than the classic `(H - (H >> sh)) | H`).

## Verification

- `makefun grade-local` (process driver): 4/4, score 100 (log in
  `../knapsack-v3-grade-final/`).
- Differential tests: 865 cases, 0 mismatches — 400 small vs brute force,
  120 medium vs a plain reference capacity DP, 80 small-value vs a
  reference value DP, 60 duplicate-weight, 60 duplicate-value, 40
  correlated-value, 60 MITM-shape, 30 MITM-correlated, 15 hand-made edges.
- Benchmark (local, Python 3.12, best of 7, ms): dev examples v2 21.7 →
  v3 15.6 (1.40×); hidden mimics v2 323.7 → v3 161.7 (2.00×). Per shape:
  1,500 tiny 7.7 → 7.9; practice-20 22.2 → 16.0; MITM 72.5 → 1.7;
  MITM-correlated 89.3 → 75.4; N=500 values 1–4 (×2) 37.4 → 26.2;
  correlated N=150 W=8000 41.4 → 8.8; N=20,000 W=60 8.8 → 7.8;
  N=20,000 W=4000 (250 usable) 7.0 → 7.4; 3× all-fit 8.7 → 1.7;
  f05-mix (40 cases) 28.7 → 9.0.
