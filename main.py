"""Sum of all positive divisors of up to 128 62-bit integers.

Reads /input/<id>.in (line 1: N, then N integers X) and writes
/output/<id>.out with sigma(X) on one line each.

Factorization: trial division by small primes, deterministic Miller-Rabin
(seven bases, exact below 2^64) and Brent's cycle-search Pollard rho with a
fresh quadratic constant whenever a run fails to split a composite.  Perfect
squares are factored through their root, and repeated inputs reuse their
answer.
"""
import math
import os

INPUT_DIR = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
OUTPUT_DIR = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")

_SIEVE_LIMIT = 100000
_SMALL = []


def _build_small():
    sieve = bytearray(b"\x01") * (_SIEVE_LIMIT + 1)
    sieve[0] = 0
    sieve[1] = 0
    for i in range(2, int(_SIEVE_LIMIT ** 0.5) + 1):
        if sieve[i]:
            for j in range(i * i, _SIEVE_LIMIT + 1, i):
                sieve[j] = 0
    return [i for i in range(2, _SIEVE_LIMIT + 1) if sieve[i]]


_SMALL = _build_small()

_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    if n < 2:
        return False
    for p in _SMALL:
        if p * p > n:
            return True
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        s += 1
        d //= 2
    for a in _BASES:
        if a % n == 0:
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


def _brent(n):
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        m = 128
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if r - k > m else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = (q * abs(x - y)) % n
                g = math.gcd(q, n)
                k += lim
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = math.gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def _factor(n, out):
    if n == 1:
        return
    if _is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    d = _brent(n)
    _factor(d, out)
    _factor(n // d, out)


def _sigma_from_factors(f):
    total = 1
    for p, e in f.items():
        total *= (p ** (e + 1) - 1) // (p - 1)
    return total


_CACHE = {}


def _collect(m, out, mult):
    """Multiply the exponents of m's factorization into out by mult."""
    for p in _SMALL:
        if p * p > m:
            break
        if m % p == 0:
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            out[p] = out.get(p, 0) + e * mult
    if m > 1:
        if _is_prime(m):
            out[m] = out.get(m, 0) + mult
        else:
            root = math.isqrt(m)
            if root * root == m:
                tmp = {}
                _collect(root, tmp, mult * 2)
                for p, e in tmp.items():
                    out[p] = out.get(p, 0) + e
            else:
                _factor(m, out, mult)


def _factor(n, out, mult=1):
    if n == 1:
        return
    if _is_prime(n):
        out[n] = out.get(n, 0) + mult
        return
    d = _brent(n)
    _factor(d, out, mult)
    _factor(n // d, out, mult)


def sigma(n):
    v = _CACHE.get(n)
    if v is not None:
        return v
    f = {}
    r = math.isqrt(n)
    if r * r == n and r > 1:
        _collect(r, f, 2)
    else:
        _collect(n, f, 1)
    v = _sigma_from_factors(f)
    _CACHE[n] = v
    return v


def main():
    try:
        names = sorted(os.listdir(INPUT_DIR))
    except OSError:
        names = []
    for name in names:
        if not name.endswith(".in"):
            continue
        with open(os.path.join(INPUT_DIR, name), "rb") as fh:
            data = fh.read().split()
        if not data:
            continue
        n = int(data[0])
        nums = [int(v) for v in data[1:1 + n]]
        lines = [str(sigma(x)) for x in nums]
        out_name = name[:-3] + ".out"
        with open(os.path.join(OUTPUT_DIR, out_name), "w") as fh:
            fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()