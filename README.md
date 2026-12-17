# Divisor Sum Sprint: Fastest Python

[![u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![Rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/gdd-sys/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![Reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/gdd-sys/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Bounty: https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3

`main.py` reads the single case file in the input directory
(`MAKEFUN_INPUT_DIR`, else `/input`; first line N, 1 to 128, then N integers
X with 2 <= X <= 2^62 - 1) and writes one line per X to the matching file in
the output directory (`MAKEFUN_OUTPUT_DIR`, else `/output`): sigma(X), the
exact sum of all positive divisors of X. Each case has a 1.4 second cap;
among entries passing every hidden case, the least CPU time wins.

## Approach

Factor each X, then sigma is the product over prime powers of
(p^(e+1) - 1) / (p - 1), computed in exact integer arithmetic (answers can
pass 2^64). Duplicate values are answered from a cache, and two inputs that
share a composite residual split it once. The factorisation is tuned so the
common cases never reach the expensive machinery, cheapest test first:

1. **Small factors in one gcd.** `gcd(X, primorial)` against the product of
   the 168 primes below 1000 (a hex literal, so import is one parse) reveals
   every distinct small prime factor at once. Factoring that gcd by trial
   division — stopping as soon as the remainder must be prime — and dividing
   each prime out of X completely gives the small exponents (powers of two
   are counted from the low set bit). A large prime pays one gcd (~1 µs)
   instead of 168 trial divisions.
2. **Exact square check.** `isqrt` catches squares and prime squares
   (including squares of semiprimes and fourth powers) before any primality
   test; the root is factored with doubled exponents.
3. **Deterministic Miller-Rabin, tiered by size.** A residual below 1009^2
   that is coprime to the primes below 1000 is prime outright. Above that:
   bases 2, 7, 61 below 4,759,123,141; 2, 3, 5, 7, 11 below
   2,152,302,898,747; above that the seven bases 2, 325, 9375, 28178,
   450775, 9780504, 1795265022, which decide every integer below 2^64 — so
   strong pseudoprimes to small prime bases and Carmichael numbers are
   still judged composite. All exponentiations are C `pow` calls.
4. **Exact cube check.** A composite residual that is a perfect cube (prime
   cubes in particular) is unwrapped with tripled exponents instead of
   costing a rho run. The float cube root is only a candidate; equality is
   verified in integers, so it can never misjudge.
5. **Short Fermat scan.** Sixteen steps split products of two close primes
   immediately; they never reach rho.
6. **Batched Pollard rho.** The remaining composite residuals, sorted by
   size, are split up to eight at a time by one Brent sequence modulo their
   product: reduced modulo each residual it is exactly that residual's own
   rho sequence, so one Python loop advances all eight, and a gcd batched
   every 128 steps against the product reveals whichever residual collided
   first. Split residuals leave the product, so it shrinks as the easy ones
   peel off. If a batch catches both factors of one residual, that batch is
   replayed step by step modulo the residual alone; if the sequence stalls
   on a residual (or runs far past the expected collision distance), that
   residual falls back at once to a scalar Brent rho with its own polynomial
   constant, derived from the number itself so a number built to stall
   x^2 + 1 from 2 does not stall this. No randomness anywhere: every run
   writes the same bytes.

Group size and sorting were A/B tested against the previous scalar-rho
version on hard 31-bit semiprimes, medium 24x38-bit semiprimes, and mixed
128-number cases shaped like the hidden tests (at most about 7 hard and 11
medium numbers per case): groups of eight sorted residuals won in aggregate.

## Test results

Local machine: shared-CPU VM, Python 3.12 (grader runs Python 3.13); times
are best-of or totals as labelled and vary with machine load.

- Public examples, exact byte-for-byte match with the reference outputs,
  run in file mode via `MAKEFUN_INPUT_DIR`/`MAKEFUN_OUTPUT_DIR` with stdin
  closed, whole-process wall time including interpreter startup, best of 5:
  ex1-example (7 numbers) 50 ms, ex2-edges (23) 84 ms, p1-practice (49)
  90 ms, p2-full (128) 116 ms — all far under the 1.4 s cap. Two runs of
  p2-full write identical bytes.
- Brute force: sigma checked against direct divisor enumeration for every
  X in 2..1999 plus 300 random X up to 300,000, and against a sieve for
  every X in 2..50,000 — all match.
- Constructed cases checked against sigma computed from the known
  factorisation (68 numbers): 14 products of two 31-bit primes, 8 of
  24x38-bit primes, 6 random 62-bit primes, prime cubes, prime squares,
  fourth powers, p^2 q forms, four-prime products, smooth numbers, a
  close-prime product, 2^61, 3^39, 1009^4, 999999937^2, (2^31 - 1)^2,
  (1009 x 1013)^2 and (1009 x 1013)^3 — all match.
- Adversarial cases checked against the previous version: strong
  pseudoprimes 2047, 3215031751, 341550071728321, 3825123056546413051,
  585226005592931977 and the tier-boundary pseudoprimes 4759123141 and
  2152302898747, Carmichael numbers 561, 1105, 1729, 41041, the rho-stall
  case 2789 x 1277, 2^62 - 1 / 2^62 - 2, and 160 uniform random numbers
  below 2^62 — all match. Duplicates, inputs sharing a residual, X = 0/1
  guards, CRLF/extra-whitespace input, and the stdin local fallback were
  also exercised.
- Timing at hidden-test scale (in-process, totals over 4 fresh sets each,
  previous scalar version -> this version): 7 hard semiprimes + 121 random
  62-bit primes 967 -> 684 ms; 7 hard + 11 medium + 60 primes + 50 uniform
  1304 -> 894 ms; 128 smooth/prime-power numbers 1438 -> 282 ms. On the
  public cases in-process (best of 5): ex2-edges 57 -> 28 ms, p1-practice
  127 -> 34 ms, p2-full 89 -> 62 ms.

## License

MIT, see `LICENSE`.
