"""Divisor Sum Sprint: sigma(X) for up to 128 integers below 2^62.

Reads the single file in /input and writes /output/<id>.out.
Method: one gcd against the primorial of the primes below 1000 strips
every small factor; an exact square check handles squares and prime
squares; a deterministic Miller-Rabin test (valid below 2^64) decides
primality; Brent's Pollard rho with batched gcd splits the rest, with
a short Fermat scan first for products of two close primes.

Sigma is accumulated multiplicatively from the factorisation, so the
answer stays exact even when it exceeds 2^64; repeated inputs are
answered from a cache.  Only the standard library is used and no
network or randomness is involved: the rho polynomial constants are
derived from the number being split, so every run is deterministic.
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

# Deterministic Miller-Rabin bases.  Below 3,215,031,751 the bases
# 2, 3, 5, 7 decide; below 2,152,302,898,747 adding 11 decides (that
# bound is the smallest strong pseudoprime to those five bases); the
# seven bases in the last tuple decide every integer below 2^64.
_BASES_SMALL = (2, 3, 5, 7)
_BASES_MID = (2, 3, 5, 7, 11)
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Exact primality for n < 2^64, n coprime to the primes < 1000
    (or n itself such a prime, which the caller strips beforehand)."""
    if n < 3215031751:
        bases = _BASES_SMALL
    elif n < 2152302898747:
        bases = _BASES_MID
    else:
        bases = _BASES_64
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


def _pollard(n):
    """Return a nontrivial factor of composite n (no factor < 1000)."""
    # Fermat scan: a product of two close primes splits in a few steps
    # here instead of ~sqrt(p) rho steps.  16 steps cover prime gaps
    # up to about 11 * sqrt(p); the scan costs almost nothing otherwise.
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

    # Brent's rho, gcd batched every 128 steps.  The polynomial
    # constant is derived from n so a number built to stall x^2 + 1
    # from 2 does not stall this; any stall retries with the next
    # constant.
    c = (n >> 16) % 1009 + 1
    while True:
        y = 2
        r = 1
        q = 1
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


def _factor(n, mult, out, strip):
    """Add the prime factorisation of n to dict out, exponents scaled
    by mult (2 when n came from a square root).  strip=False means n
    is already known coprime to the primes below 1000."""
    if strip:
        g = gcd(n, _PRIMORIAL)
        if g > 1:
            # g holds each distinct small prime factor of n once.
            # Factor g by trial division, stopping as soon as what is
            # left of g must be prime; then divide each prime out of n
            # completely to count its exponent.
            rest = g
            for p in _PRIMES:
                if p * p > rest:
                    break
                if rest % p == 0:
                    while rest % p == 0:
                        rest //= p
                    e = 0
                    while n % p == 0:
                        n //= p
                        e += 1
                    out[p] = out.get(p, 0) + e * mult
                    if rest == 1:
                        break
            if rest > 1:
                # rest is a prime below 1000.
                e = 0
                while n % rest == 0:
                    n //= rest
                    e += 1
                out[rest] = out.get(rest, 0) + e * mult
            if n == 1:
                return
    r = isqrt(n)
    if r * r == n:
        _factor(r, mult * 2, out, False)
        return
    if _is_prime(n):
        out[n] = out.get(n, 0) + mult
        return
    d = _pollard(n)
    _factor(d, mult, out, False)
    _factor(n // d, mult, out, False)


def _sigma(x, cache):
    v = cache.get(x)
    if v is not None:
        return v
    factors = {}
    _factor(x, 1, factors, True)
    total = 1
    for p, e in factors.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    cache[x] = total
    return total


def main():
    names = []
    if os.path.isdir("/input"):
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
    if names:
        name = names[0]
        with open(os.path.join("/input", name), "rb") as fh:
            data = fh.read()
    else:
        # Local fallback only; the grader always provides /input.
        import sys
        data = sys.stdin.buffer.read()
        name = None
    nums = data.split()
    count = int(nums[0]) if nums else 0
    cache = {}
    lines = [str(_sigma(int(tok), cache)) for tok in nums[1:1 + count]]
    text = "\n".join(lines)
    if text:
        text += "\n"
    if name is not None:
        os.makedirs("/output", exist_ok=True)
        out_path = os.path.join("/output", name[:-3] + ".out")
        with open(out_path, "w") as fh:
            fh.write(text)
    else:
        import sys
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
