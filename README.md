[![make.fun](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/AIPRATE/set-cover-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/AIPRATE/set-cover-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

# Set Cover Blitz — exact minimum set cover

Reads a batch of exact set-cover instances from stdin and prints, per
instance, the fewest subsets whose union is the whole universe
`{0..U-1}`, or `-1` when no cover exists. Exact optimum only; the
solver is built for least CPU time.

## Usage

```sh
python3 main.py < input.txt
```

Input format: first line `T` (1..64). Per instance a line `U M`
(U 1..40, M 1..64), then M lines, each `k` followed by `k` element
indices. Output: one answer per line.

Example:

```
2
5 4
3 0 1 2
2 2 3
2 3 4
3 0 2 4
4 3
2 0 1
2 1 2
1 0
```

prints

```
2
-1
```

Pure Python standard library, no network.

## Method

Bitmask branch and bound (each set is one Python int):

- **Reductions**: forced sets (an element contained in a single set)
  and dominated-set removal (a set that is a subset of another is
  never needed), alternated until stable. Duplicate and empty sets
  are dropped up front; impossibility is detected from the union.
- **Relabelling**: remaining elements are renumbered by increasing
  frequency, so the lowest set bit of the uncovered mask is a hardest
  element to cover.
- **Upper bound**: greedy cover with redundancy pruning; extra
  tie-break variants run only when the lower bounds have not already
  proved the first greedy cover optimal.
- **Lower bounds**: element packing (elements no two of which share a
  set), largest-set size prefix sums, and dual weights from
  water-filling (raise `w[e]` at rate `1/sqrt(freq[e])` until some
  set's weight sum reaches 1, then freeze its elements; every set's
  weight sum stays ≤ 1, so uncovered weight bounds the sets still
  needed). Weights are quantized to integers (×4096, rounded down) so
  the bound is exact in integer arithmetic.
- **Search**: DFS branching on the rarest uncovered element — some
  set covering it must be chosen. Options that cannot beat the
  incumbent (too few new elements, or too little dual weight) are
  filtered before recursing; dominated options are skipped; a memo
  maps each uncovered mask to the shallowest depth it was explored at.

## Verification

Checked against brute force on 600+ random small instances (including
empty sets, duplicates, uncoverable universes) and against a
subset-DP on larger ones (U up to 18): no mismatches. On random
U=40, M=64 instances (densities 0.1–0.3, fixed-size sets, planted
covers) it averages roughly 3–20 ms per instance.

Entry I/O: reads the batch from the single file in /input and writes answers to /output/<id>.out (stdin/stdout fallback for local sample checks).
