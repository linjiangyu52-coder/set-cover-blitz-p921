# Packing-Bound Branch-and-Bound Set Cover

[![make.fun competition](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/linjiangyu52-coder/set-cover-blitz-p921/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/linjiangyu52-coder/set-cover-blitz-p921/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

Entry for the [Set Cover Blitz: Minimum Subsets in Least CPU](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499) on [make.fun](https://make.fun).

`main.py` reads the batch in `/input`, and for each instance finds the exact
minimum number of subsets covering the universe (or -1): dominated subsets
and elements are dropped, forced subsets taken, components split, then a
greedy upper bound and packing / dual-feasible lower bounds bracket an
iterative-deepening decision search that branches on a rare uncovered
element with exclusion partitioning.

Run it with:

```sh
python3 -P -s main.py
```
