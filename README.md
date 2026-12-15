# 128 Big Numbers Divisor Sum: Fastest Python

![make.fun](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063.svg)
![rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/brianwang1226/divisor-sum-128/rank.svg)
![reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/brianwang1226/divisor-sum-128/reward.svg)

Entry for the make.fun competition
[128 Big Numbers Divisor Sum: Fastest Python](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063).

Sum of all positive divisors of up to 128 integers below 2^62, in pure
Python. Small factors below 1000 are found with one gcd against the
primorial instead of a trial-division loop; squares and cubes are
settled with integer roots; primality is a deterministic Miller-Rabin
test (proven bases by range, the seven bases that decide every number
below 2^64 for the full range); the rest is Pollard's rho with Brent's
cycle search, a gcd every 128 steps, and a restart for unlucky walks.
Sigma comes from the prime factorization, and results are memoized,
so repeated numbers factor once.

Run: `python3 -P -s main.py` (reads the batch from `/input/<id>.in`, or
`$MAKEFUN_INPUT_DIR`, and writes answers to `/output/<id>.out`, or
`$MAKEFUN_OUTPUT_DIR`).
