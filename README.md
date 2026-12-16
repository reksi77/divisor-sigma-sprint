# Divisor Sum Sprint: Fastest Python

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/reksi77/divisor-sigma-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/reksi77/divisor-sigma-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Exact sum of divisors sigma(X) for up to 128 integers X with
2 <= X <= 2^62 - 1, in pure Python 3.13 (standard library only), tuned for
least CPU time: every hidden case must pass, then the fastest entry wins.

## How it works

Per number, cheapest test first:

1. **Small-factor strip by primorial gcd.** One `math.gcd` against the
   product of all primes below 1000 replaces 168 trial divisions. The gcd
   is then factored by trial division that stops early as the gcd shrinks,
   and the full power of each small prime is divided out (smooth numbers
   and prime powers finish here).
2. **Perfect-square shortcut** via `math.isqrt`, so squares of large
   primes never reach Pollard rho.
3. **Deterministic Miller-Rabin** with size-tiered base sets: `(2, 7, 61)`
   below 4,759,123,141, `(2, 3, 5, 7, 11)` below 2,152,302,898,747, and
   Sinclair's 7-base set above that, which decides every n < 2^64. The
   strong pseudoprimes and Carmichael numbers in the tests fool weaker
   sets, so each set is used only inside its proven bound.
4. **Perfect-power probe** for odd exponents (prime cubes and friends): a
   floating-point root estimate, always verified exactly with integer
   powers; a miss just falls through to Pollard rho.
5. **Pollard rho with Brent cycle search**, a gcd every 128 steps, and a
   polynomial constant derived deterministically from n — never 1, since
   x^2 + 1 from 2 is a constructed failure case. A failed constant retries
   with the next one.

Repeated inputs are answered from a cache, and sigma is assembled as the
product of (p^(e+1) - 1) / (p - 1) in exact integer arithmetic (answers
can pass 2^64).

## Run

The program reads the only `*.in` file in `MAKEFUN_INPUT_DIR` (fallback
`/input`): line 1 is N, then N lines each holding one X. It writes one
sigma(X) per line to the matching `*.out` file in `MAKEFUN_OUTPUT_DIR`
(fallback `/output`).

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 -P -s main.py
```

Entered on make.fun with ref t3nmdwvx.
