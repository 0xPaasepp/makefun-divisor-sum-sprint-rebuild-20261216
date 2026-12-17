# Divisor Sum Sprint: Fastest Python

![make.fun](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)
![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/0xPaasepp/makefun-divisor-sum-sprint-rebuild-20261216/rank.svg)
![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/0xPaasepp/makefun-divisor-sum-sprint-rebuild-20261216/reward.svg)

Entry for the make.fun bounty
[Divisor Sum Sprint: Fastest Python](https://make.fun/competitions/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3):
exact sum of divisors sigma(X) for up to 128 integers below 2^62,
in pure-stdlib Python (`main.py`).

How it goes fast:

- One batch gcd against the primorial of all primes up to 4000 finds
  every small prime factor at once; per-chunk gcds identify them.
- Leftover perfect squares and cubes are factored through their root,
  so prime squares never reach Pollard rho.
- Deterministic Miller-Rabin for < 2^64 (seven-base set), with a
  cheaper tier below 4,759,123,141; base 2 runs first so most
  composites die in a single powmod.
- Pollard rho in Brent's form: gcd batched every 128 steps, the
  product of differences accumulated four steps at a time before
  reducing mod n, starting from x^2 - 1 and retrying with fresh
  constants whenever a cycle closes without a factor.
- Repeated inputs are answered from a cache.
