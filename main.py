"""Divisor Sum Sprint: sigma(X) for up to 128 integers below 2^62.

Reads the single file in the input directory (MAKEFUN_INPUT_DIR, else
/input) and writes the matching file in the output directory
(MAKEFUN_OUTPUT_DIR, else /output).

Method, cheapest test first for every X:
  * one gcd against the primorial of the primes below 1000 strips every
    small factor at once;
  * an exact square check handles squares and prime squares;
  * a deterministic Miller-Rabin test decides primality (tiered bases,
    exact below 2^64, so strong pseudoprimes and Carmichael numbers are
    still judged composite);
  * an exact cube check handles prime cubes;
  * a short Fermat scan splits products of two close primes;
  * the remaining composite residuals are split together by a batched
    Pollard rho: one Brent sequence modulo the product of up to eight
    residuals advances all of them at once (the sequence reduced modulo
    each residual is exactly that residual's own rho sequence), and a
    batched gcd against the product reveals whichever residual collided
    first.  Split residuals leave the product, so it shrinks as the
    easy ones peel off.  Any residual the batched sequence stalls on
    falls back to a scalar Brent rho with its own polynomial constant.

Sigma is accumulated multiplicatively from the factorisation, so the
answer stays exact even when it exceeds 2^64; repeated inputs are
answered from a cache.  Only the standard library is used and no
randomness is involved: polynomial constants are derived from the
numbers being split, so every run writes the same bytes.
"""

import os
from math import gcd, isqrt

# Primes below 1000 and their product (primorial), as a hex literal so
# importing it is a single fast parse instead of 168 multiplications.
_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199,
    211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277,
    281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359,
    367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439,
    443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521,
    523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607,
    613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683,
    691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773,
    787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859, 863,
    877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953, 967,
    971, 977, 983, 991, 997,
)
_PRIMORIAL = 0xbe0f0c31d0243c3e18b15e7eb8fd4a97f3ae4a5a61753efe596658ed204dbc89152cce4f6d45ff31e75e47af0d9ee0769cc2359ed51b3d07670fa3841bfb1ab25c81a32286bc76a00d1099cda6579441ac501c02fc26f0af5f8cc3be08a0bf94463ca1907448cce8674a9e295c0ae0e69e87c82733ac3152cbb92ef1bcbd031323b19855bf71377f659746fb77fab5061f6f26bf8cac3eb81bfac313af73f48414820594f2bbfa1772ed42696

# Deterministic Miller-Rabin bases, tiered by size.  Bases 2, 7, 61
# decide every integer below 4,759,123,141 (the smallest strong
# pseudoprime to those three); 2, 3, 5, 7, 11 decide below
# 2,152,302,898,747; the seven bases in the third tuple decide every
# integer below 2^64.  Above 2^64 (outside the stated input range) the
# first twelve primes are used, exact below 3.19e23.
_BASES_32 = (2, 7, 61)
_BASES_MID = (2, 3, 5, 7, 11)
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_BASES_BIG = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def _is_prime(n):
    """Exact primality for n < 2^64.  Precondition: n > 1 and coprime
    to every prime below 1000 (callers strip those factors first, and
    factors/roots of a stripped residual stay coprime to them)."""
    if n < 1018081:
        # A composite coprime to the primes below 1000 has both
        # factors at least 1009, so it is at least 1009^2.
        return True
    if n < 4759123141:
        bases = _BASES_32
    elif n < 2152302898747:
        bases = _BASES_MID
    elif n < 18446744073709551616:
        bases = _BASES_64
    else:
        bases = _BASES_BIG
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def _fermat(n):
    """Split n = p*q with p, q close, or return None.  Sixteen steps
    cover prime gaps up to about 11 * sqrt(p); the scan costs almost
    nothing on numbers it cannot split."""
    a = isqrt(n) + 1
    b2 = a * a - n
    for _ in range(16):
        b = isqrt(b2)
        if b * b == b2 and b:
            f = a - b
            if 1 < f < n:
                return f
        b2 += 2 * a + 1
        a += 1
    return None


def _rho_scalar(n):
    """Return a nontrivial factor of composite n via Brent's rho with
    the gcd batched every 128 steps.  The polynomial constant is
    derived from n, so a number built to stall x^2 + 1 from 2 does not
    stall this; any stall retries with the next constant."""
    c = (n >> 16) % 1009 + 1
    while True:
        y = 2
        r = 1
        g = 1
        ys = y
        x = y
        while g == 1 and r <= 1 << 21:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                lim = 128 if r - k > 128 else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            # The batch caught both factors at once: replay it step by
            # step to isolate one.
            g = 1
            steps = 0
            while g == 1 and steps <= 130:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                steps += 1
        if 1 < g < n:
            return g
        c += 1


def _replay(n, x, ys, c, lim):
    """Replay one gcd batch modulo a single n to isolate the factor
    the batch product caught, or return None if the sequence cycled
    modulo n itself (a stall: the caller falls back to scalar rho)."""
    for _ in range(lim):
        ys = (ys * ys + c) % n
        g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        if g == n:
            return None
    return None


def _batch_split(ns):
    """Map each composite in ns (distinct, no factor below 1000) to a
    nontrivial factor, splitting up to eight at a time with one Brent
    sequence modulo their product."""
    result = {}
    for start in range(0, len(ns), 8):
        pending = ns[start:start + 8]
        c = (pending[0] >> 16) % 1009 + 1
        big = 1
        for n in pending:
            big *= n
        y = 2
        r = 1
        while pending:
            if r > 1 << 17:
                # Far past the expected collision distance for a
                # factor below 2^31: treat as a stall and finish the
                # rest scalar, each with its own constant.
                for n in pending:
                    result[n] = _rho_scalar(n)
                break
            x = y
            for _ in range(r):
                y = (y * y + c) % big
            k = 0
            while k < r and pending:
                ys = y
                q = 1
                lim = 128 if r - k > 128 else r - k
                for _ in range(lim):
                    y = (y * y + c) % big
                    q = q * (x - y) % big
                g = gcd(q, big)
                if g > 1:
                    still = []
                    for n in pending:
                        gi = gcd(g, n)
                        if 1 < gi < n:
                            result[n] = gi
                        elif gi == n:
                            f = _replay(n, x % n, ys % n, c, lim)
                            # A stall under this constant goes scalar
                            # at once instead of blocking the group.
                            result[n] = f if f is not None else _rho_scalar(n)
                        else:
                            still.append(n)
                    pending = still
                    if pending:
                        big = 1
                        for n in pending:
                            big *= n
                        x %= big
                        y %= big
                k += 128
            r <<= 1
    return result


def _classify(n, mult, factors, queue):
    """Dispose of a residual n (coprime to the primes below 1000):
    record it in factors if prime, unwrap squares/cubes with scaled
    exponents, or queue it as a composite still to split."""
    while n > 1:
        root = isqrt(n)
        if root * root == n:
            mult *= 2
            n = root
            continue
        if _is_prime(n):
            factors[n] = factors.get(n, 0) + mult
            return
        if n < 1 << 63:
            # Exact cube check (prime cubes would otherwise cost a
            # rho run).  The float root is only a candidate; equality
            # is verified in integers, so it can never misjudge.
            cand = round(n ** (1 / 3))
            for r in (cand - 1, cand, cand + 1):
                if r > 1 and r * r * r == n:
                    mult *= 3
                    n = r
                    break
            else:
                queue.append((n, mult, factors))
                return
            continue
        queue.append((n, mult, factors))
        return


def _strip_power(n, p):
    """Divide every factor p out of n (p is known to divide n);
    return (reduced n, exponent)."""
    if p == 2:
        e = (n & -n).bit_length() - 1
        return n >> e, e
    n //= p
    e = 1
    while n % p == 0:
        n //= p
        e += 1
    return n, e


def _sigma_all(xs):
    """sigma(x) for each x in xs, in order."""
    cache = {}
    pending = []   # (x, factors) awaiting residual splits
    queue = []     # (residual, exponent multiplier, factors dict)
    seen = set()
    for x in xs:
        if x in seen:
            continue
        seen.add(x)
        if x < 2:
            # Outside the stated range; never crash on it.
            cache[x] = 1 if x == 1 else 0
            continue
        factors = {}
        n = x
        g = gcd(n, _PRIMORIAL)
        if g > 1:
            # g holds each distinct small prime factor of x once.
            # Factor g by trial division, stopping as soon as what is
            # left of g must be prime; then divide each prime out of
            # n completely to count its exponent.
            rest = g
            for p in _PRIMES:
                if p * p > rest:
                    break
                if rest % p == 0:
                    while rest % p == 0:
                        rest //= p
                    n, e = _strip_power(n, p)
                    factors[p] = e
                    if rest == 1:
                        break
            if rest > 1:
                # rest is a prime below 1000.
                n, e = _strip_power(n, rest)
                factors[rest] = e
        if n > 1:
            _classify(n, 1, factors, queue)
        pending.append((x, factors))
    while queue:
        jobs = queue
        queue = []
        # Fermat first: close-prime products split immediately and
        # never inflate the batched product.
        todo = []
        for n, mult, factors in jobs:
            f = _fermat(n)
            if f is None:
                todo.append((n, mult, factors))
            else:
                _classify(f, mult, factors, queue)
                _classify(n // f, mult, factors, queue)
        if todo:
            # Distinct residuals only (two inputs can share one),
            # sorted so each batched group holds residuals of similar
            # size: small ones peel off together, hard ones share.
            splits = _batch_split(sorted({n for n, _, _ in todo}))
            for n, mult, factors in todo:
                f = splits[n]
                _classify(f, mult, factors, queue)
                _classify(n // f, mult, factors, queue)
    for x, factors in pending:
        total = 1
        for p, e in factors.items():
            total *= p + 1 if e == 1 else (pow(p, e + 1) - 1) // (p - 1)
        cache[x] = total
    return [cache[x] for x in xs]


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    try:
        names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
    else:
        # Local fallback only; the grader always provides the file.
        import sys
        data = sys.stdin.buffer.read()
    nums = data.split()
    count = int(nums[0]) if nums else 0
    xs = [int(tok) for tok in nums[1:1 + count]] if count > 0 else []
    lines = [str(v) for v in _sigma_all(xs)]
    text = "\n".join(lines)
    if text:
        text += "\n"
    if name is not None:
        os.makedirs(out_dir, exist_ok=True)
        out_path = os.path.join(out_dir, name[:-3] + ".out")
        with open(out_path, "w") as fh:
            fh.write(text)
    else:
        import sys
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
