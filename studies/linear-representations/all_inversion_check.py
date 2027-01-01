"""Full independent enumeration across ranks for UNWEIGHTED-INVERSION.md.
Python 3.10+, assertions enabled, no additional packages.
"""
from collections import Counter
from itertools import combinations, product
from math import prod
from operator import xor

from gamma_check import Field


def arithmetic(q, n):
    """Return addition, primitive powers indexed by exponents, and their inverse."""
    if q in (2, 4):
        f = Field((q.bit_length() - 1) * n)
        return xor, f.exp[:f.mask], f.log
    assert q == 3 and n == 6

    def add(x, y):
        s, place = 0, 1
        for _ in range(n):
            s += (x % 3 + y % 3) % 3 * place
            x //= 3
            y //= 3
            place *= 3
        return s

    # K = F_3[t]/(t^6-t-1), tested by the full orbit below.
    exp, log = [], [-1] * (3**n)
    x = 1
    for i in range(3**n - 1):
        assert x and log[x] < 0
        log[x] = i
        exp.append(x)
        x = add((3 * x) % (3**n), 4 * (x // (3**(n - 1))))
    assert x == 1
    return add, exp, log


def gaussian(n, k, q):
    return prod(q**n - q**i for i in range(k)) // prod(
        q**k - q**i for i in range(k))


def all_ranks(q, n, b):
    add, exp, log = arithmetic(q, n)
    N = q**n - 1
    step = N // (q - 1)
    scalars = range(0, N, step)  # nonzero F_q multipliers
    period = N // (q**b - 1)
    bit = [0] + [1 << (log[x] % period) for x in range(1, N + 1)]
    inverse = [1 << (-j % period) for j in range(period)]
    recorded, ranks = {}, []
    for k in range(1, n + 1):
        raw = 0
        for pivots in combinations(range(1, n), k - 1):
            slots = [(i, j) for i, p in enumerate(pivots)
                     for j in range(p + 1, n) if j not in pivots]
            for digits in product(range(q), repeat=len(slots)):
                rows = [exp[p] for p in pivots]
                for (i, j), d in zip(slots, digits):
                    if d:
                        rows[i] = add(rows[i], exp[j + (d - 1) * step])
                space = [0] + [exp[c] for c in scalars]
                for x in rows:
                    new = [add(v, exp[(log[x] + c) % N])
                           for c in scalars for v in space]
                    space += new
                key = 0
                for v in space:
                    key |= bit[v]
                recorded[key] = recorded.get(key, 0) | (1 << k)
                raw += 1
        assert raw == gaussian(n - 1, k - 1, q)
        ranks.append(raw)

    # No field or incidence condition has been used to shortlist supports.
    subfields = {sum(1 << j for j in {i % period
                 for i in range(0, N, N // (q**d - 1))})
                 for d in range(1, n + 1) if n % d == 0}
    quad = 0 if n % (2 * b) else sum(
        1 << j for j in range(0, period, N // (q**(2 * b) - 1)))
    hits, unequal = Counter(), 0
    for support, mask in recorded.items():
        if support == 1:
            continue
        x, rev = support, 0
        while x:
            rev |= inverse[(x & -x).bit_length() - 1]
            x &= x - 1
        present = rev in recorded
        predicted = support in subfields or support & ~quad == 0
        assert present == predicted, (q, n, b, support, rev)
        if present:
            hits[support.bit_count()] += 1
            unequal += mask.bit_count() * recorded[rev].bit_count()
            unequal -= (mask & recorded[rev]).bit_count()
    print((q, n, b), "counts by rank", ranks, "total", sum(ranks))
    print("supports >= 2", len(recorded) - 1,
          "reciprocals by size", sorted(hits.items()),
          "ordered unequal-rank cases", unequal, flush=True)


if __name__ == "__main__":
    for case in [(2, 6, 2), (2, 8, 2), (2, 9, 3), (3, 6, 2), (4, 6, 2)]:
        all_ranks(*case)
