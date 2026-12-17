"""Divisor Sum Sprint: exact sigma(X) for up to 128 integers below 2^62.

Strategy, fastest first:
  1. One batch gcd against the primorial of all primes up to 4000 finds
     every small prime factor at once; chunk gcds then identify them.
  2. A leftover perfect square (or cube) is factored through its root,
     so prime squares never reach Pollard rho.
  3. Deterministic Miller-Rabin for < 2^64 (the seven-base set), with
     a cheaper tier for leftovers below 4,759,123,141.
  4. Pollard rho in Brent's form, gcd batched every 128 steps, the
     product of differences accumulated four steps at a time before
     reducing mod n.  Starts with x^2 - 1 from 2 (not the x^2 + 1
     from 2 that some inputs are built to defeat) and retries with
     fresh constants whenever a cycle closes without a factor.
Results are cached, so a repeated X is answered from the cache.
"""

import os
from math import gcd, isqrt

# --- small primes, their primorial, and identification chunks -----------
_LIMIT = 4000
_sieve = bytearray(b"\x01") * (_LIMIT + 1)
_sieve[0:2] = b"\x00\x00"
for _i in range(2, isqrt(_LIMIT) + 1):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\x00" * len(_sieve[_i * _i :: _i])
_PRIMES = [i for i in range(2, _LIMIT + 1) if _sieve[i]]
del _sieve, _i

_CHUNKS = []          # (product of the chunk's primes, [primes])
_chunk_prod = 1
_chunk = []
for _p in _PRIMES:
    _chunk_prod *= _p
    _chunk.append(_p)
    if _chunk_prod.bit_length() > 256:
        _CHUNKS.append((_chunk_prod, _chunk))
        _chunk_prod = 1
        _chunk = []
if _chunk:
    _CHUNKS.append((_chunk_prod, _chunk))
_PRIMORIAL = 1
for _prod, _ in _CHUNKS:
    _PRIMORIAL *= _prod
del _chunk_prod, _chunk, _p, _prod

# --- deterministic Miller-Rabin -----------------------------------------
# Bases that decide every n < 2^64 (Jaeschke / Sorenson-Webster set).
_BASES_64 = (325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Exact primality for n < 2^64; n is odd, > 4000^2, not a square."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    # Base 2 first: almost every composite dies here, one powmod.
    x = pow(2, d, n)
    if x != 1 and x != n - 1:
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    if n < 4759123141:
        bases = (7, 61)          # with base 2, decides n < 4,759,123,141
    else:
        bases = _BASES_64
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


# --- Pollard-Brent -------------------------------------------------------
def _rho(n, c, y):
    """A nontrivial factor of composite n, or None if this polynomial
    closed its cycle without splitting n (caller retries)."""
    r = 1
    q = 1
    g = 1
    x = y
    ys = y
    while g == 1:
        x = y
        a = r
        while a >= 8:
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            a -= 8
        for _ in range(a):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            lim = 128 if r - k > 128 else r - k
            a = lim
            while a >= 4:
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                q %= n
                a -= 4
            for _ in range(a):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            k += lim
        r <<= 1
        if r > 1 << 21:          # far past any factor below 2^31
            return None
    if g == n:
        # The batch swallowed both factors: replay it step by step.
        g = 1
        for _ in range(256):
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g != 1:
                break
        else:
            return None
    return g if 1 < g < n else None


def _split(n):
    for c, y in ((-1, 2), (3, 2), (5, 3), (7, 2), (11, 3), (13, 2)):
        g = _rho(n, c, y)
        if g is not None:
            return g
    c = 17
    while True:                  # practically unreachable
        g = _rho(n, c, 2)
        if g is not None:
            return g
        c += 2


# --- factorisation -------------------------------------------------------
_cache = {}


def _factor(n):
    """Dict {prime: exponent} for n >= 2.  Cached; callers never mutate."""
    hit = _cache.get(n)
    if hit is not None:
        return hit
    orig = n
    out = {}
    # Every prime factor up to 4000, found by one batch gcd.
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        rest = n
        for chunk_prod, plist in _CHUNKS:
            if g == 1:
                break
            if gcd(g, chunk_prod) == 1:
                continue
            for p in plist:
                if p > g:
                    break
                if g % p == 0:
                    g //= p
                    rest //= p
                    e = 1
                    while rest % p == 0:
                        rest //= p
                        e += 1
                    out[p] = e
                    if g == 1:
                        break
        n = rest
    if n > 1:
        if n < _LIMIT * _LIMIT:
            out[n] = out.get(n, 0) + 1        # no factor <= 4000: prime
        else:
            root = isqrt(n)
            if root * root == n:
                for p, e in _factor(root).items():
                    out[p] = out.get(p, 0) + 2 * e
            elif _is_prime(n):
                out[n] = out.get(n, 0) + 1
            else:
                # Prime cubes are cheap here, dear in rho.
                r = int(n ** (1.0 / 3.0))
                cube = 0
                for cand in (r - 2, r - 1, r, r + 1, r + 2):
                    if cand > 1 and cand * cand * cand == n:
                        cube = cand
                        break
                if cube:
                    for p, e in _factor(cube).items():
                        out[p] = out.get(p, 0) + 3 * e
                else:
                    d = _split(n)
                    for p, e in _factor(d).items():
                        out[p] = out.get(p, 0) + e
                    for p, e in _factor(n // d).items():
                        out[p] = out.get(p, 0) + e
    _cache[orig] = out
    return out


def _sigma(x, seen):
    ans = seen.get(x)
    if ans is None:
        total = 1
        for p, e in _factor(x).items():
            total *= (p ** (e + 1) - 1) // (p - 1)
        ans = total
        seen[x] = ans
    return ans


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    seen = {}
    lines = [str(_sigma(int(tok), seen)) for tok in data[1:1 + count]]
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
