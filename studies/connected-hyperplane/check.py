"""Connected hyperplane searches over small prime fields.

A configuration is required to contain the coordinate basis. Linear systems
are solved over the prime field. Separation means separation over its closure.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import comb


def points(p, r):
    for j in reversed(range(r)):
        for end in product(range(p), repeat=r-j-1):
            yield (0,)*j + (1,) + end


def solve(p, r, forms):
    # D(X_i)=X_i sum_j a_ij X_j. Subtract a multiple of the Euler derivation
    # so a_ii=0. The square terms determine g_j for every occupied coordinate,
    # and the cross terms with the pivot determine the others.
    variables = {(i, j): k for k, (i, j) in enumerate(
        (i, j) for i in range(r) for j in range(r) if i != j)}
    width = len(variables)
    rows, symbols = [], []
    for x in forms:
        h = next(i for i, a in enumerate(x) if a)
        symbols.append([None if v else variables[h, j] for j, v in enumerate(x)])
        for i, j in combinations(range(r), 2):
            if not x[i] and not x[j]:
                continue
            row = [0]*width
            row[variables[i, j]] += x[i]
            row[variables[j, i]] += x[j]
            if not x[i]:
                row[variables[h, i]] -= x[j]
            if not x[j]:
                row[variables[h, j]] -= x[i]
            if any(row):
                rows.append(row)

    pivots = {}
    for row in rows:
        for j, x in enumerate(row):
            if not (x % p):
                continue
            if j not in pivots:
                inv = pow(x, -1, p)
                pivots[j] = [v*inv % p for v in row]
                break
            for k in range(j, width):
                row[k] = (row[k] - x*pivots[j][k]) % p
    basis = []
    for j in range(width):
        if j in pivots:
            continue
        sol = [0]*width
        sol[j] = 1
        for i in sorted(pivots, reverse=True):
            sol[i] = -sum(a*b for a, b in zip(sol, pivots[i])) % p
        basis.append(sol)
    signature = [tuple(0 if v is None else sol[v] for sol in basis for v in g)
                 for g in symbols]
    return len(basis), len(set(signature)) == len(forms)


def search(p, r, extras):
    basis = [tuple(int(i == j) for i in range(r)) for j in range(r)]
    rest = [v for v in points(p, r) if v not in basis]
    forms = basis + rest
    n = len(forms)
    orth = [sum(1 << i for i, y in enumerate(forms)
                if sum(a*b for a, b in zip(x, y)) % p == 0) for x in forms]
    rank_by_size = {(p**i - 1)//(p-1): r-i for i in range(r+1)}

    @lru_cache(maxsize=100000)
    def rank(mask):
        annihilator = (1 << n)-1
        while mask:
            x = mask & -mask
            annihilator &= orth[x.bit_length()-1]
            mask ^= x
        return rank_by_size[annihilator.bit_count()]

    @lru_cache(maxsize=50000)
    def connected(mask):
        # A basis and the supports of the other elements on it determine
        # direct decomposability, independently of the quadratic equations.
        b, x = 0, mask
        while x:
            e = x & -x
            if rank(b | e) > b.bit_count():
                b |= e
            x ^= e
        if b.bit_count() > 1 and b == mask:
            return False
        pieces = [1 << i for i in range(b.bit_length()) if b >> i & 1]
        x = mask ^ b
        while x and len(pieces) > 1:
            e = x & -x
            keep, merged = [], 0
            for u in pieces:
                if rank((b ^ u) | e) > (b ^ u).bit_count():
                    merged |= u
                else:
                    keep.append(u)
            pieces = keep + [merged]
            x ^= e
        return len(pieces) == 1

    counts = Counter()
    for size in extras:
        for chosen in combinations(range(r, n), size):
            counts["all"] += 1
            indices = list(range(r)) + list(chosen)
            mask = ((1 << r)-1) + sum(1 << i for i in chosen)
            if not connected(mask):
                continue
            counts["connected"] += 1
            dim, distinct = solve(p, r, [forms[i] for i in indices])
            no_series = all((mask ^ (mask & s)).bit_count() >= 3 for s in orth)
            found = any((h := mask & s).bit_count() >= r and rank(h) == r-1
                        and connected(h) for s in orth)
            if no_series:
                counts["cosimple"] += 1
                if distinct:
                    counts["hypotheses"] += 1
                    assert found, (p, r, indices)
                if not found:
                    counts["no connected hyperplane"] += 1
                    if dim:
                        counts["non-Euler but repeated"] += 1
            elif distinct and not found:
                counts["failure if series allowed"] += 1

    assert counts["all"] == sum(comb(n-r, j) for j in extras)
    expected = {(2,4):(1640,1), (3,3):(16,4), (5,3):(64,16), (3,4):(1080,8)}
    assert (counts["hypotheses"], counts["failure if series allowed"]) == expected[p,r]
    if (p,r) == (3,4):
        assert counts["non-Euler but repeated"] == counts["no connected hyperplane"] == 72
    print("p,rank,extra forms", p, r, extras, dict(counts), flush=True)


if __name__ == "__main__":
    search(2, 4, range(12))
    search(3, 3, range(11))
    search(5, 3, range(5))
    search(3, 4, range(5))
