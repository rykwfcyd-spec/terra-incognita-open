"""Exact maxima in ALL-SUPPORT-MAX.md. Python 3.10+, no dependencies.

Examples:
    python -B support_max.py 2 6 2 4
    python -B support_max.py 3 24 2 19
    python -B support_max.py 2 12 3 14
The four arguments are q, n, ambient vector dimension h, and F-rank k.
"""
from functools import cache
from math import gcd, isqrt, prod
import argparse


@cache
def divisors(n):
    return tuple(sorted({j for i in range(1, isqrt(n)+1) if n % i == 0
                         for j in (i, n//i)}))


@cache
def factors(n):
    out = []
    j = 2
    while j*j <= n:
        while n % j == 0:
            n //= j
            out.append(j)
        j += 1
    if n > 1:
        out.append(n)
    return tuple(out)


def full(n):
    primes = set(factors(n))
    phi = n
    for p in primes:
        phi = phi//p*(p-1)
    return 2*phi if 2 in primes and len(primes) > 1 else phi


def residue(k, d):
    return (k-1) % d + 1


def line_options(n, k):
    """The lower bound realized by each construction in the recursion."""
    if not 1 <= k <= n:
        raise ValueError((n, k))
    if k == n:
        yield ("full", n), full(n)
        return
    yield ("one",), 1
    for d in divisors(n):
        m = n//d
        if 3 <= d < m and gcd(d, m) == 1 and d+m == k:
            yield ("product", d, m), 2
        t = residue(k, d)
        if m == 1 or t == 1:
            continue
        changes = len(factors(m)) if k > n-d else 0
        yield ("quotient", d, t, changes), (1 << changes)*line(d, t)


@cache
def line(n, k):
    """q-independent maximum, with 1 as a formal rank-one value."""
    return max(size for _, size in line_options(n, k))


def witness(n, k):
    step, _ = max(line_options(n, k), key=lambda item: item[1])
    if step[0] == "quotient":
        return [step] + witness(step[1], step[2])
    return [step]


def gaussian(q, n, k):
    if not 0 <= k <= n:
        return 0
    k = min(k, n-k)
    return prod(q**(n-i)-1 for i in range(k))//prod(q**(i+1)-1 for i in range(k))


@cache
def exact_degree(q, j):
    return q**j-1-sum(exact_degree(q, i) for i in divisors(j) if i < j)


def orbits(q, s, d, k):
    if s % d or not s < k <= s+d:
        raise ValueError((q, s, d, k))
    total = sum(exact_degree(q, i)*gaussian(q**i, (s+d)//i, k//i)
                for i in divisors(gcd(d, k)))
    count, rem = divmod(total, q**d-1)
    assert not rem
    return count


def options(q, n, h, k):
    """Yield (maximum field degree, floor log_q |L|, multiplier, classes)."""
    if q < 2 or n < 1 or h < 2 or not 2 <= k <= n*h:
        raise ValueError((q, n, h, k))
    for d in divisors(n):
        s = ((k-1)//d)*d
        if s <= 0 or s > (h-1)*n - (0 if d == n else d):
            continue
        base = 1 if d == n else line(n//d, residue(s//d+1, n//d))
        yield d, s, orbits(q, s, d, k), base


def maximum(q, n, h, k):
    return max(scale*base for _, _, scale, base in options(q, n, h, k))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for label in ("q", "n", "h", "k"):
        parser.add_argument(label, type=int)
    a = parser.parse_args()
    q, n, h, k = a.q, a.n, a.h, a.k
    if q < 2 or len(set(factors(q))) != 1:
        parser.error("q must be a prime power")
    if n < 1 or h < 2 or not 2 <= k <= n*h:
        parser.error("require n >= 1, h >= 2 and 2 <= k <= n*h")
    for d, s, scale, base in options(q, n, h, k):
        steps = [] if d == n else witness(n//d, residue(s//d+1, n//d))
        print("degree", d, "floor_log", s, "orbits", scale, "base", base,
              "maximum", scale*base, "construction", steps)
    print("maximum over all fields", maximum(q, n, h, k))


if __name__ == "__main__":
    main()
