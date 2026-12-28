"""Verify the 82-point and 244-point partitions, the PG(1,729) two-block witness, the 16,956-orbit census table, and two-step Andre slice counts."""

import csv
import lzma
from collections import Counter
from itertools import combinations, product
from math import comb, gcd, lcm
from pathlib import Path


def partition82():
    # E = GF(3)[t] / (t^4 + t + 2), so t^4 = 2t + 1.
    q = 81

    def add(a, b):
        return sum(((a // 3**i + b // 3**i) % 3) * 3**i for i in range(4))

    def mul(a, b):
        c = [0] * 7
        for i, j in product(range(4), repeat=2):
            c[i + j] += (a // 3**i % 3) * (b // 3**j % 3)
        for k in range(6, 3, -1):
            c[k - 4] += c[k]
            c[k - 3] += 2 * c[k]
        return sum((c[k] % 3) * 3**k for k in range(4))

    inv = [None] + [next(y for y in range(1, q) if mul(x, y) == 1) for x in range(1, q)]

    def block_slopes(xs, ys):
        cnt = Counter()
        for cs in product(range(3), repeat=3):
            if not any(cs):
                continue
            u = v = 0
            for x, y, k in zip(xs, ys, cs):
                u = add(u, mul(x, k))
                v = add(v, mul(y, k))
            assert u != 0
            cnt[mul(v, inv[u])] += 1
        assert len(cnt) == 13 and set(cnt.values()) == {2}
        return set(cnt)

    u_set = block_slopes([55, 1, 17], [35, 14, 38])
    v_set = block_slopes([61, 1, 8], [8, 27, 9])
    blocks = [{add(z, c) for z in base} for base in (u_set, v_set) for c in range(3)]
    assert Counter(z for blk in blocks for z in blk) == Counter(range(3, q))
    print("PG(1,81): 6 disjoint 13-point blocks + 4-point subline cover all 82 points")


def certificate243():
    # E = GF(3)[t] / (t^5 - t - 1).
    q = 243

    def add(a, b):
        return sum(((a // 3**i + b // 3**i) % 3) * 3**i for i in range(5))

    def mul(a, b):
        c = [0] * 9
        for i, j in product(range(5), repeat=2):
            c[i + j] += (a // 3**i % 3) * (b // 3**j % 3)
        for k in range(8, 4, -1):
            c[k - 5] += c[k]
            c[k - 4] += c[k]
        return sum((c[k] % 3) * 3**k for k in range(5))

    inv = [None] + [next(y for y in range(1, q) if mul(x, y) == 1) for x in range(1, q)]

    def slopes(xs, ys):
        cnt = Counter()
        for cs in product(range(3), repeat=len(xs)):
            if not any(cs):
                continue
            u = v = 0
            for x, y, k in zip(xs, ys, cs):
                u = add(u, mul(x, k))
                v = add(v, mul(y, k))
            assert u or v
            cnt[mul(v, inv[u]) if u else q] += 1
        assert set(cnt.values()) == {2}
        return set(cnt)

    base = slopes([15, 145, 179, 59], [1, 164, 225, 139])
    assert len(base) == 40
    blocks = [{add(mul(a, z), b) for z in base} for a, b in product((1, 2), range(3))]
    assert Counter(z for blk in blocks for z in blk) == Counter(range(3, q))
    assert all({mul(mul(z, z), z) for z in blk} == blk for blk in blocks)
    assert all({inv[z] for z in blk} in blocks for blk in blocks)
    print("PG(1,243): single affine orbit gives 6 disjoint 40-point blocks + 4-point subline (244 points)")


def ternary_six_pair():
    # E = GF(3)[t] / (t^6 - t - 1). Verify two disjoint 121-point blocks (x, x^3) and (x, t*x^3).
    q = 729

    def add(a, b):
        return sum(((a // 3**i + b // 3**i) % 3) * 3**i for i in range(6))

    def mul(a, b):
        c = [0] * 11
        for i, j in product(range(6), repeat=2):
            c[i + j] += (a // 3**i % 3) * (b // 3**j % 3)
        for k in range(10, 5, -1):
            c[k - 6] += c[k]
            c[k - 5] += c[k]
        return sum((c[k] % 3) * 3**k for k in range(6))

    # Check t (= 3) is primitive of order 728.
    cur = 1
    seen = set()
    for _ in range(728):
        seen.add(cur)
        cur = mul(cur, 3)
    assert cur == 1 and len(seen) == 728

    # X = span_F(1, t, t^2, t^3, t^4) = {0, ..., 242}.
    b1, b2 = Counter(), Counter()
    for x in range(1, 243):
        sq = mul(x, x)
        b1[sq] += 1
        b2[mul(3, sq)] += 1
    assert len(b1) == 121 and set(b1.values()) == {2}
    assert len(b2) == 121 and set(b2.values()) == {2}
    assert set(b1).isdisjoint(b2)
    print("PG(1,729): two disjoint 121-point blocks verified directly")


def verify_ternary_six():
    n_orbits = 16956
    group = 6 * 730 * 729 * 728
    expected_header = (
        "id,c,d,e,stabilizer,first2,first3,raw1,low2,raw2,"
        "one,two,three,four,five,subline"
    ).split(",")
    path = Path(__file__).with_name("counts.csv.xz")
    with lzma.open(path, "rt", encoding="ascii", newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == expected_header
        rows = [tuple(map(int, r)) for r in reader]
    assert len(rows) == n_orbits
    assert all(len(r) == len(expected_header) and r[0] == i and min(r) >= 0 for i, r in enumerate(rows))

    stab = Counter(r[4] for r in rows)
    assert stab == {1: 16940, 2: 6, 3: 8, 6: 2}
    norm_total = sum(3654 // r[4] for r in rows)
    assert norm_total == 61920684

    degrees = [r[10] for r in rows]
    triples = [r[11] for r in rows]
    assert sum(triples) == 0
    assert all(r[12] == 0 and r[13] == 0 and r[14] == 0 and r[15] == 0 for r in rows)

    weights = [group // r[4] for r in rows]
    total_blocks = sum(weights)
    pair_inc = sum(w * d for w, d in zip(weights, degrees))
    assert pair_inc % 2 == 0
    total_pairs = pair_inc // 2
    tested_pairs = sum(comb(d, 2) for d in degrees)

    assert total_blocks == 39391291517760
    assert total_pairs == 28435737914700480
    assert sum(degrees) == 24481059
    assert tested_pairs == 17675404736
    assert min(degrees) == 1292 and max(degrees) == 2048
    print(f"PG(1,729) census: {n_orbits} orbits, {norm_total} normalized presentations")
    print(f"stabilizers: 1:{stab[1]}, 2:{stab[2]}, 3:{stab[3]}, 6:{stab[6]}")
    print(f"neighbours: {sum(degrees)} (range {min(degrees)}..{max(degrees)}), pairs tested: {tested_pairs}, triples: 0")
    print(f"distinct blocks: {total_blocks}, disjoint pairs: {total_pairs}")


def orbit_count(p, f, degree, lo, hi):
    assert degree % hi == hi % lo == 0
    q = p**f
    n = q**lo - 1
    colors = degree // hi
    step = n // (q - 1) * gcd(q - 1, degree // lo)
    total = terms = 0
    for shift, sign, i in product(range(0, n, step), (1, -1), range(f * lo)):
        factor = sign * pow(p, i, n)
        done = bytearray(n)
        cycles = Counter()
        for j in range(n):
            if done[j]:
                continue
            z = j
            length = 0
            while not done[z]:
                done[z] = 1
                z = (factor * z + shift) % n
                length += 1
            assert z == j
            cycles[length] += 1
        for c in range(colors):
            ways = 1
            for length, multiplicity in cycles.items():
                if sign == 1:
                    fixed = colors if c * length % colors == 0 else 0
                elif length % 2 == 0:
                    fixed = colors
                else:
                    k = gcd(colors, 2)
                    fixed = k if c % k == 0 else 0
                ways *= fixed**multiplicity
            terms += 1
            total += ways
    assert total % terms == 0
    return total // terms


def cross_counts():
    for p, expected_union in ((2, 17), (3, 5594257)):
        degree = 6
        ds = [d for d in range(2, degree) if degree % d == 0]
        result = 0
        for size in range(1, len(ds) + 1):
            for subset in combinations(ds, size):
                k = orbit_count(p, 1, degree, gcd(*subset), lcm(*subset))
                print(f"p={p} D={degree} degrees={subset} classes={k}")
                result += k if size % 2 else -k
        assert result == expected_union
        if p == 3:
            print(f"p=3 D=6 union={result}, plus 2 unswitched = {result + 2}")
        else:
            print(f"p=2 D=6 union={result}")


def main():
    partition82()
    certificate243()
    ternary_six_pair()
    verify_ternary_six()
    cross_counts()


if __name__ == "__main__":
    main()
