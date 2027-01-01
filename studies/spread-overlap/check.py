"""Verify the PG(7,3) counterexample to Dover Lemma 2 and recovery from point sets over GF(16) and GF(64)."""

from collections import Counter, defaultdict
from itertools import product


def dover_counterexample():
    def add(x, y):
        return sum((x // p + y // p) % 3 * p for p in (1, 3, 9, 27))

    def mul(x, y):
        # t^4 + t + 2 = 0 => t^4 = 1 + 2t (encoded as 7).
        z = 0
        for p in (27, 9, 3, 1):
            z = add(3 * (z % 27), (0, 7, 5)[z // 27])
            for _ in range(y // p % 3):
                z = add(z, x)
        return z

    K = range(81)
    A = [[add(x, y) for y in K] for x in K]
    M = [[mul(x, y) for y in K] for x in K]
    assert all(set(row) == set(K) for row in M[1:])

    def power(x, k):
        y = 1
        for _ in range(k):
            y = M[y][x]
        return y

    def graph(z, i):
        return frozenset((x, M[z][power(x, 3**i)]) for x in K)

    norm = [power(x, 40) for x in K]
    assert norm[3] == 2 and set(norm[1:]) == {1, 2}
    small = {x for x in K if power(x, 9) == x}
    assert len(small) == 9 and all(norm[x] == 1 for x in small if x)
    g = [A[x][M[3][power(x, 9)]] for x in K]
    assert set(g) == set(K)
    assert all(g[M[c][x]] == M[c][g[x]] for x in K for c in small)

    vertical = frozenset((0, y) for y in K)
    ordinary = [{graph(z, i) for z in K} | {vertical} for i in range(4)]
    switched = {graph(z, int(norm[z] == 2)) for z in K} | {vertical}
    extra = {frozenset((g[x], g[y]) for x, y in col) for col in ordinary[0]}

    all_vecs = set(product(K, repeat=2))
    assert len(all_vecs) == 6561
    for family in [*ordinary, switched, extra]:
        assert len(family) == 82 and all(len(col) == 81 for col in family)
        assert set().union(*family) == all_vecs

    actual = [len(extra & fam) for fam in ordinary]
    sw_ord = [len(switched & fam) for fam in ordinary]
    assert actual == [10, 2, 2, 2]
    assert sw_ord == [42, 42, 2, 2]
    assert extra & switched == {graph(c, 0) for c in small} | {vertical}
    print(f"PG(7,3) spreads cover {len(all_vecs)} vectors in 82 subspaces")
    print(f"extra with D0..D3: {actual}, switched with D0..D3: {sw_ord}")
    print(f"extra with switched A_I: {len(extra & switched)} (published threshold {3**2})")


def compare_binary(n, modulus):
    q = 1 << n
    m = q - 1
    powers = []
    a = 1
    while a not in powers:
        powers.append(a)
        a = (a << 1) ^ (modulus if a >> (n - 1) else 0)
    assert len(powers) == m and a == 1
    log = [m] + [powers.index(x) for x in range(1, q)]
    mul = [[powers[(log[x] + log[y]) % m] if x * y else 0 for y in range(q)]
           for x in range(q)]

    def trace(i):
        v = 0
        for k in range(n):
            v ^= powers[(i << k) % m]
        return v

    H = [i for i in range(m) if trace(i) == 0]
    assert len(H) == q // 2 - 1
    terms = [[[mul[c][powers[((1 << j) - 1) * i % m]] for i in H]
              for c in range(q)] for j in range(1, n - 1)]
    mask = (1 << m) - 1
    bit = [1 << i for i in log]

    def canonical(b):
        vals = [0] * len(H)
        for t, c in zip(terms, b):
            vals = [a ^ v for a, v in zip(vals, t[c])]
        w = 0
        for s in vals:
            w |= bit[s]
        zero = w & ~mask
        z = w & mask
        assert z
        low = z
        best = 0
        last = z
        for k in range(1, m + 1):
            last = (last >> 1) | ((last & 1) << (m - 1))
            if last == z:
                assert m % k == 0
                return zero | low, best, m // k
            if last < low:
                low = last
                best = k
        raise ArithmeticError

    def intermediate(b):
        coeffs = (0,) + b + (0,)
        return tuple(d for d in range(2, n) if n % d == 0 and
                     all(len(set(coeffs[j::d])) == 1 for j in range(1, d)))

    group = defaultdict(list)
    for j in range(1, n - 1):
        for start in product(range(q), repeat=j - 1):
            b = start + (1,) + (0,) * (n - 2 - j)
            key, shift, stabilizer = canonical(b)
            group[key].append((b, shift, stabilizer))

    histogram = Counter()
    collision = None
    reducible_collisions = 0
    for key, reps in group.items():
        size = sum(z for _, _, z in reps)
        types = tuple(sorted(set(intermediate(b) for b, _, _ in reps)))
        histogram[key.bit_count(), size, types] += 1
        if size > 1:
            if () in types and collision is None:
                collision = (key, reps)
            else:
                reducible_collisions += 1

    total_norm = sum(map(len, group.values()))
    assert collision is None
    print(f"GF({q}) n={n}: normalized={total_norm}, supports={len(group)}, "
          f"irreducible collisions=0, reducible collision orbits={reducible_collisions}")
    return total_norm, len(group)


def even_support():
    n4, s4 = compare_binary(4, 19)
    n6, s6 = compare_binary(6, 67)
    assert (n4, s4) == (17, 17)
    assert (n6, s6) == (266305, 266215)


def main():
    dover_counterexample()
    even_support()


if __name__ == "__main__":
    main()

if __name__ == '__main__':
    import runpy
    from pathlib import Path
    for script in ('sharp_check.py', 'odd_check.py'):
        runpy.run_path(str(Path(__file__).with_name(script)), run_name='__main__')

def cubic_sums():
    from itertools import combinations
    def mul(x, y):
        z = 0
        while y:
            if y & 1:
                z ^= x
            x <<= 1
            if x >= 256:
                x ^= 285
            y >>= 1
        return z

    def trace(x,j):
        s = 0
        for i in range(8):
            if i % j == 0:
                s ^= x
            x = mul(x,x)
        return s

    def slopes(subspace, values, shifts):
        image = {0: 0}
        for x in subspace:
            if x not in image:
                y = (values >> (8*(len(image).bit_length()-1))) & 255
                image.update({u^x: v^y for u,v in image.items()})
        assert sorted(image) == subspace
        return {z for z in range(256) if any(mul(z,x)^y in shifts for x,y in image.items() if x)}

    a = slopes([x for x in range(256) if not trace(x,2)],98191990444,{0,1})
    b = slopes([x for x in range(256) if not any(trace(mul(x,d),1) for d in (1,6,34))],
               566969936558,{0,28,77,28^77})
    assert len(a^b) == 122
    for k in range(4):
        for indices in combinations(range(8),k):
            mask = sum(1<<i for i in indices)
            assert sum(z & mask == mask for z in a^b) % 2 == 0
    print('binary degree eight: symmetric difference',len(a^b))


if __name__ == '__main__':
    cubic_sums()
