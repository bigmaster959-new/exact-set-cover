# Exact Set Cover Benchmark

[![make.fun bounty](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918) [![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/bigmaster959-new/exact-set-cover/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918) [![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/bigmaster959-new/exact-set-cover/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Exact minimum set cover for a batch of instances, in pure Python 3
(standard library only). Dominated subsets and forced subsets are
removed first, the remaining elements are renumbered hardest-first,
and an iterative-deepening search proves the optimum using a
primal-dual weight bound and a packing bound.

Run with `python3 main.py`; it reads the single file in
`$MAKEFUN_INPUT_DIR` (default `/input`) and writes the answers to
`$MAKEFUN_OUTPUT_DIR` (default `/output`).

Referral code: 3y5654gr
