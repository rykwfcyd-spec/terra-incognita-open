"""Verify all dyadic partitions over GF(q), translate pair disjointness, coin enumeration, and overlap control."""

from collections import Counter
from itertools import combinations, product

MOD = {2: 0b11, 4: 0b111, 8: 0b1011, 16: 0b10011,
       32: 0b100101, 64: 0b1000011, 128: 0b10000011}


def field(q):
    def mul(x, y):
        z = 0
        while y:
            if y & 1:
                z ^= x
            y >>= 1
            x <<= 1
            if x >= q:
                x ^= MOD[q]
        return z

    table = [[mul(x, y) for y in range(q)] for x in range(q)]
    for row in table[1:]:
        assert len(set(row)) == q
    return table


def shapes(n, largest):
    if not n:
        yield ()
        return
    h = largest
    while h:
        if h <= n:
            for tail in shapes(n - h, h):
                yield (h,) + tail
        h //= 2


def space(t, h, b, a):
    q = len(t)
    return [q * t[a][u] + t[a][t[u][u] ^ t[b][u]] for u in range(h)]


def translates(q, subspace):
    unseen = set(range(q * q))
    while unseen:
        origin = min(unseen)
        block = [origin ^ point for point in subspace]
        assert unseen.issuperset(block)
        unseen.difference_update(block)
        yield block


def check_shapes():
    total_pairs = 0
    for q in (2, 4, 8, 16, 32):
        t = field(q)
        total = pairs = 0
        for shape in shapes(q, q):
            total += 1
            used = set()
            edges = set()
            b = 0
            for h in shape:
                assert b % h == 0
                actual = set()
                for a in range(1, q):
                    sub = space(t, h, b, a)
                    assert sub[0] == 0 and len(set(sub)) == h
                    assert actual.isdisjoint(sub[1:])
                    actual.update(sub[1:])
                    if q <= 16:
                        for block in translates(q, sub):
                            for edge in combinations(sorted(block), 2):
                                assert edge not in edges
                                edges.add(edge)
                expected = {q * x + t[x][slope] for x in range(1, q)
                            for slope in range(b + 1, b + h)}
                assert actual == expected and used.isdisjoint(actual)
                used.update(actual)
                b += h
            if q <= 16:
                assert len(edges) * 2 == len(used) * q * q
                pairs += len(edges)
        total_pairs += pairs
        print(f"q={q} shapes={total} pairs={pairs if q <= 16 else 'differences only'}")
    assert total_pairs == 545586
    print(f"cumulative translate pairs verified for q<=16: {total_pairs}")


def check_coins():
    counts = (2, 3, 4, 5, 7, 9, 17, 34, 65)
    q = 128
    t = field(q)
    for s in (2, 4):
        capacities = {}
        for i, count in enumerate(counts):
            u = s
            while u * u < count:
                u *= 2
            capacities.setdefault(s * u, []).append((i, count))

        players = []
        owner = {}
        b = 0
        for h in sorted(capacities, reverse=True):
            assert b % h == 0 and b + h <= q
            blocks = translates(q, space(t, h, b, q - 1 - b))
            u = h // s
            inner = field(u)
            for i, count in capacities[h]:
                block = next(blocks)
                for edge in combinations(sorted(block), 2):
                    assert edge not in owner
                    owner[edge] = i
                for person in range(count):
                    slope, intercept = divmod(person, u)
                    messages = [block[u * x + (inner[slope][x] ^ intercept)]
                                for x in range(s)]
                    players.append((i, messages))
            b += h

        errors = Counter()
        for (i, xs), (j, ys) in combinations(players, 2):
            truth = i if i == j else -1
            failures = 0
            for x, y in product(xs, ys):
                guess = (-1, owner.get((min(x, y), max(x, y))))
                failures += truth not in guess
            assert failures <= 1 and (i == j or failures == 0)
            errors[failures] += 1
        assert errors[1] > 0
        total_pairs = errors[0] + errors[1]
        assert total_pairs == 10585
        print(f"s={s} n={len(players)} pairs={total_pairs} zero={errors[0]} one={errors[1]}")


def negative_control():
    t = field(8)
    first = set(space(t, 4, 0, 1))
    second = set(space(t, 2, 0, 1))
    assert len(first & second) == 2
    print("overlap control: repeated pair found")


def main():
    check_shapes()
    check_coins()
    negative_control()


if __name__ == "__main__":
    main()
