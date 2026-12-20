"""Sum of divisors (sigma) for up to 128 integers below 2^62.

Each X is factored with trial division, a deterministic Miller-Rabin test
and Pollard's rho (Brent's cycle search); sigma is then the product of
(p^(e+1) - 1) / (p - 1) over the prime powers.
"""
import math
import os
import sys

_SMALL = [
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211,
    223, 227, 229, 233, 239, 241, 251,
]

# The seven bases that decide every n < 2^64.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

_gcd = math.gcd


def is_prime(n):
    for p in _SMALL:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while not d & 1:
        d >>= 1
        s += 1
    for a in _BASES:
        a %= n
        if a < 2:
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


def rho(n):
    """One non-trivial factor of the odd composite n."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 256:
                    lim = 256
                for _ in range(lim):
                    y = (y * y + c) % n
                    d = x - y
                    if d < 0:
                        d = -d
                    q = q * d % n
                g = _gcd(q, n)
                k += lim
            r <<= 1
        if g == n:
            while True:
                ys = (ys * ys + c) % n
                d = x - ys
                if d < 0:
                    d = -d
                g = _gcd(d, n)
                if g > 1:
                    break
        if g != n:
            return g
        c += 1


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    # a perfect square of a prime would loop in rho otherwise
    r = math.isqrt(n)
    if r * r == n:
        factor(r, out)
        factor(r, out)
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    n = x
    res = 1
    for p in _SMALL:
        if n % p == 0:
            e = 1
            pk = p
            n //= p
            while n % p == 0:
                n //= p
                e += 1
                pk *= p
            res *= (pk * p - 1) // (p - 1)
            if n == 1:
                return res
    if n == 1:
        return res
    if is_prime(n):
        return res * (n + 1)
    parts = []
    factor(n, parts)
    parts.sort()
    i = 0
    ln = len(parts)
    while i < ln:
        p = parts[i]
        j = i + 1
        pk = p
        while j < ln and parts[j] == p:
            pk *= p
            j += 1
        res *= (pk * p - 1) // (p - 1)
        i = j
    return res


def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = next(f for f in os.listdir(indir) if f.endswith(".in"))
    with open(os.path.join(indir, name), "r") as f:
        data = f.read().split()
    n = int(data[0])
    cache = {}
    lines = []
    for i in range(n):
        x = int(data[i + 1])
        s = cache.get(x)
        if s is None:
            s = sigma(x)
            cache[x] = s
        lines.append(str(s))
    with open(os.path.join(outdir, os.path.splitext(name)[0] + ".out"), "w") as f:
        f.write("\n".join(lines))
        f.write("\n")


if __name__ == "__main__":
    main()
