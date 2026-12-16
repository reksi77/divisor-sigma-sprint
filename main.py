"""Sum of divisors sigma(X) for up to 128 integers X < 2^62, as fast as possible.

Strategy, per number:
  1. Strip every prime factor below 1000 with a single gcd against the
     primorial of those primes (one C-level gcd instead of 168 trial
     divisions); the gcd itself is then factored by trial division, which
     stops early because the gcd shrinks as factors are removed.
  2. A perfect-square shortcut via math.isqrt (squares of large primes are
     a named test kind; Pollard rho would need ~sqrt(p) steps for p^2).
  3. Deterministic Miller-Rabin: size-tiered base sets, ending with the
     Sinclair 7-base set that decides every n < 2^64.  Weak sets (first
     primes, {2,7,61} beyond its bound, ...) are fooled by the strong
     pseudoprimes the tests deliberately include, so the bounds matter.
  4. A perfect-power shortcut for odd exponents (prime cubes etc.) using a
     floating-point root estimate that is always verified exactly; a miss
     only falls through to Pollard rho, never to a wrong answer.
  5. Pollard rho with Brent cycle search and a gcd every 128 steps.  The
     polynomial constant is derived deterministically from n and is never
     1: the tests include numbers on which x^2 + 1 from 2 closes its cycle
     without a factor.  If a constant still fails, the next one is tried.

Identical inputs are answered from a cache.  Input is the only *.in file in
MAKEFUN_INPUT_DIR (fallback /input); output goes to the matching *.out file
in MAKEFUN_OUTPUT_DIR (fallback /output).
"""

import os
from math import gcd, isqrt

# Primes below 1000 and their product (the primorial).  Written out as
# literals so no sieve runs at start-up: start-up CPU counts.
PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67,
    71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139,
    149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223,
    227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293,
    307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383,
    389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463,
    467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569,
    571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647,
    653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743,
    751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829, 839,
    853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941,
    947, 953, 967, 971, 977, 983, 991, 997,
)
PRIMORIAL = 1
for _p in PRIMES:
    PRIMORIAL *= _p
del _p

# Odd prime exponents worth a perfect-power probe (even exponents are
# handled by the square shortcut, recursively).  61 is the largest possible
# exponent below 2^62 (2^61); base 2 is stripped as a small factor anyway.
ODD_EXPONENTS = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61)


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64 (n odd, no factor < 1000,
    or n itself below 1000 handled by the caller's small-factor strip)."""
    if n < 4759123141:
        bases = (2, 7, 61)            # decides n < 4,759,123,141
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)      # decides n < 2,152,302,898,747
    else:
        # Sinclair's set: decides every n < 2^64.
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1      # exponent of 2 in n - 1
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


def pollard_brent(n):
    """Return a nontrivial factor of composite n (odd, no factor < 1000)."""
    # Deterministic constant derived from n, never 1 (x^2 + 1 from 2 is a
    # constructed failure case in the tests) and never n - 2.
    c = 2 + (n % 89)
    while True:
        y = 2
        r = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                steps = r - k
                if steps > 128:
                    steps = 128
                for _ in range(steps):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            # The batch caught both factors at once (or the cycle closed
            # with none): replay the last batch step by step.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # this polynomial failed on n; try the next constant


def factor(n, out):
    """Add the prime factorisation of n into dict out {prime: exponent}."""
    g = gcd(n, PRIMORIAL)
    if g > 1:
        # Factor g (all prime factors < 1000, each to the first power) and
        # divide the full power of each such prime out of n.
        for p in PRIMES:
            if p * p > g:
                break
            if g % p == 0:
                g //= p
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                out[p] = out.get(p, 0) + e
                if g == 1:
                    break
        if g > 1:
            # What is left of g is a single prime below 1000.
            p = g
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            out[p] = out.get(p, 0) + e
    if n == 1:
        return
    r = isqrt(n)
    if r * r == n:
        sub = {}
        factor(r, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    # Perfect-power probe for odd exponents: float root, verified exactly.
    for e in ODD_EXPONENTS:
        if (1 << e) > n:
            break
        root = round(n ** (1.0 / e))
        for cand in (root - 1, root, root + 1):
            if cand > 1 and pow(cand, e) == n:
                sub = {}
                factor(cand, sub)
                for p, k in sub.items():
                    out[p] = out.get(p, 0) + e * k
                return
    d = pollard_brent(n)
    factor(d, out)
    factor(n // d, out)


def sigma(n):
    out = {}
    factor(n, out)
    total = 1
    for p, e in out.items():
        if e == 1:
            total *= p + 1
        else:
            total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    cache = {}
    lines = []
    for token in data[1:]:
        x = int(token)
        ans = cache.get(x)
        if ans is None:
            ans = sigma(x)
            cache[x] = ans
        lines.append(str(ans))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as fh:
        fh.write(("\n".join(lines) + "\n").encode())


main()
