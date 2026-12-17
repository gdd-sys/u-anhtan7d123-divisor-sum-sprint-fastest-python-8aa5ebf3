# Divisor Sum Sprint: Fastest Python

[![u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![Rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/gdd-sys/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![Reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/gdd-sys/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Bounty: https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3

`main.py` reads the single case file in `/input` (first line N, 1 to 128, then N
integers X with 2 <= X <= 2^62 - 1) and writes one line per X to
`/output/<id>.out`: sigma(X), the exact sum of all positive divisors of X.
Each case has a 1.4 second cap; among entries passing every hidden case, the
least CPU time wins.

## Approach

Factor each X, then sigma is the product over prime powers of
(p^(e+1) - 1) / (p - 1), computed in exact integer arithmetic (answers can
pass 2^64). Duplicate values are answered from a cache. The factorisation is
tuned so the common cases never reach the expensive machinery:

1. **Small factors in one gcd.** `gcd(X, primorial)` against the product of
   the 168 primes below 1000 (a hex literal, so import is one parse) reveals
   every distinct small prime factor at once. Factoring that gcd by trial
   division — stopping as soon as the remainder must be prime — and dividing
   each prime out of X completely gives the small exponents. A large prime
   pays one gcd (~2 µs) instead of 168 trial divisions.
2. **Exact square check.** `isqrt` catches squares and prime squares
   (including squares of semiprimes) before any primality test; the root is
   factored with doubled exponents.
3. **Deterministic Miller-Rabin.** Tiered bases: 2, 3, 5, 7 below
   3,215,031,751; adding 11 below 2,152,302,898,747; above that the seven
   bases 2, 325, 9375, 28178, 450775, 9780504, 1795265022, which decide
   every integer below 2^64 — so strong pseudoprimes to small prime bases
   and Carmichael numbers are still judged composite. At most 7 modular
   exponentiations, all in C via built-in `pow`.
4. **Short Fermat scan, then Brent's Pollard rho.** Sixteen Fermat steps
   split products of two close primes immediately. The rest goes to Brent's
   rho with the gcd batched every 128 steps and the polynomial constant
   derived from the number itself, so a number built to stall x^2 + 1 from 2
   does not stall this; any stall or double-catch retries with the next
   constant after a step-by-step replay of the batch.

Batch size and rho shape were A/B tested on random 31-bit semiprimes
(batch 64/128/256/512; two-phase Brent vs single-pass teleport anchors):
batch 128 two-phase Brent was kept. The Fermat scan length was likewise
checked to cost nothing measurable on hard semiprimes.

## Test results

Local machine: shared-CPU VM, Python 3.12 (grader runs Python 3.13); times
are whole-process wall time including interpreter startup, best of 5.

- Public examples, exact byte-for-byte match with the reference outputs:
  ex1-example (7 numbers) 64 ms, ex2-edges (23) 110 ms, p1-practice (49)
  165 ms, p2-full (128) 116 ms — all far under the 1.4 s cap. File mode
  (`/input/<id>.in` -> `/output/<id>.out`, stdin closed) verified on p2-full.
- Brute force: sigma checked against direct divisor enumeration for every
  X in 2..1999 plus 300 random X up to 300,000 — all match.
- Constructed cases checked against sigma computed from the known
  factorisation: 12 random products of two 31-bit primes, 6 random 62-bit
  primes, p^2 q forms, prime powers (2^61, 3^39, 1009^4, 999999937^2,
  (2^31 - 1)^2), strong pseudoprimes 2047, 3215031751, 341550071728321 and
  3825123056546413051, Carmichael numbers 561, 1105, 1729, 41041, the
  rho-stall case 2789 x 1277, and 2^62 - 1 / 2^62 - 2 — all match.
- Timing at hidden-test scale (in-process): a worst-shaped case of 7 hard
  31-bit semiprimes plus 121 random 62-bit primes takes ~0.14 s; 128 random
  62-bit primes take ~0.02 s. (128 hard semiprimes would take ~3.4 s, but
  the rules cap each hidden case at about 7 such numbers.)

## License

MIT, see `LICENSE`.
