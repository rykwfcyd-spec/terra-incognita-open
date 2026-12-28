"""Verify the 82-point construction & affine obstruction, both 244-point packing types, PG(1,729) two-block witness & orbit census, and Burnside slice counts."""

import csv
import lzma
from collections import Counter
from itertools import combinations, product
from math import comb, gcd, lcm
from pathlib import Path


def partition82():
    # E = GF(3)[t] / (t^4 + t + 2), so t^4 = 1 + 2t.
    def plus(x, y):
        return sum((x // 3**i % 3 + y // 3**i % 3) % 3 * 3**i for i in range(4))

    def times(x, y):
        z = 0
        for _ in range(4):
            for _ in range(y % 3):
                z = plus(z, x)
            top = x // 27
            x = plus(3 * (x % 27), top + 3 * ((2 * top) % 3))
            y //= 3
        return z

    inf = 81
    A = [[plus(i, j) for j in range(81)] + [inf] for i in range(81)]
    M = [[times(i, j) for j in range(81)] + [inf] for i in range(81)]
    assert all(len(set(row)) == 82 for row in M[1:])
    inv = [inf] + [row.index(1) for row in M[1:]] + [0]
    minus = M[2]

    def slopes(basis):
        cnt = Counter()
        for coeffs in product(range(3), repeat=len(basis)):
            if not any(coeffs):
                continue
            x = y = 0
            for (u, v), c in zip(basis, coeffs):
                x = A[x][M[u][c]]
                y = A[y][M[v][c]]
            assert x or y
            cnt[M[y][inv[x]] if x else inf] += 1
        assert set(cnt.values()) == {2}
        return set(cnt)

    # 1. Explicit 2-orbit partition of PG(1, 81).
    pieces = [slopes([(1, 0), (0, 1)])]
    for basis in ([(55, 35), (1, 14), (17, 38)], [(61, 8), (1, 27), (8, 9)]):
        for c in range(3):
            part = slopes([(x, A[y][M[c][x]]) for x, y in basis])
            assert len(part) == 13
            pieces.append(part)
    assert Counter(z for part in pieces for z in part) == Counter(range(82))

    # 2. Exhaustive PGL(2, 81) check: no single affine orbit partitions E \ GF(3).
    base = slopes([(1, 0), (0, 1), (3, 9)])
    orbit = [min(x, minus[x]) // 3 for x in range(81)]
    total = affine = 0
    for c in range(82):
        pts = base if c == inf else [inv[A[minus[c]][x]] for x in base]
        for a in range(1, 81):
            scaled = [M[a][x] for x in pts]
            for b in range(81):
                total += 1
                img = [A[b][x] for x in scaled]
                if inf in img or min(img) < 3:
                    continue
                affine += len({orbit[x] for x in img}) == 13
    assert total == 82 * 81 * 80 == 531360 and affine == 0
    print(f"PG(1,81): 6 disjoint 13-point blocks + 4-point subline cover all 82 points; "
          f"{total} PGL(2,81) maps checked, single affine orbits={affine}")


def _gf243():
    Q = 243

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

    inv = [None] + [next(y for y in range(1, Q) if mul(x, y) == 1) for x in range(1, Q)]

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
            cnt[mul(v, inv[u]) if u else Q] += 1
        assert set(cnt.values()) == {2}
        return set(cnt)

    return Q, add, mul, inv, slopes


def certificate243():
    Q, add, mul, inv, slopes = _gf243()
    base = slopes([15, 145, 179, 59], [1, 164, 225, 139])
    assert len(base) == 40
    blocks = [{add(mul(a, z), b) for z in base} for a, b in product((1, 2), range(3))]
    assert Counter(z for blk in blocks for z in blk) == Counter(range(3, Q))
    assert all({mul(mul(z, z), z) for z in blk} == blk for blk in blocks)
    assert all({inv[z] for z in blk} in blocks for blk in blocks)
    print("PG(1,243): single affine orbit gives 6 disjoint 40-point blocks + 4-point subline (244 points)")


def two_packings_243():
    # Rebuild both maximal 244-point packing types (Type A and Type B) and verify their PGL(2,3) stabilizers.
    Q, add, mul, inv, slopes = _gf243()
    FIRST = [(73, 191, 103, 29), (126, 47, 158, 17), (152, 65, 203, 165),
             (163, 241, 61, 22), (176, 17, 181, 73)]
    SECOND = [(48, 174, 127, 86), (61, 113, 197, 127), (76, 156, 50, 63),
              (194, 112, 52, 228), (197, 190, 52, 106)]

    def pack(labels):
        xs = [1, 3, 9, 27]
        out = [slopes([0, 3, 1, 207], xs)]
        for c, d, a, b in labels:
            ys = [add(mul(a, y), mul(b, x)) for x, y in zip(xs, [0, 3, c, d])]
            out.append(slopes(xs, ys))
        hits = Counter(z for block in out for z in block)
        holes = sorted(set(range(244)) - set(hits))
        assert set(hits.values()) == {1} and holes == [108, 145, 147, 174]
        u, v, w, h = holes
        scale = mul(add(w, mul(2, v)), inv[add(w, mul(2, u))])

        def norm(z):
            if z == Q:
                return scale
            return mul(mul(scale, add(z, mul(2, u))), inv[add(z, mul(2, v))])

        assert norm(h) == 2
        blocks = [{norm(z) for z in block} for block in out]
        assert Counter(z for block in blocks for z in block) == Counter(range(3, Q))
        return blocks

    def stab_order(blocks):
        count = 0
        for a, b, c in product((1, 2), range(3), range(4)):
            def tf(z):
                t = z if c == 3 else inv[add(z, mul(2, c))]
                return add(mul(a, t), b)
            moved = [{tf(z) for z in block} for block in blocks]
            count += all(blk in blocks for blk in moved)
        return count

    first, second = pack(FIRST), pack(SECOND)
    assert first[0] == second[0]
    assert all(len(a & b) == 8 for a in first[1:] for b in second[1:])
    # Both preserved by cubing (order 5).
    for cfg in (first, second):
        assert all({mul(z, mul(z, z)) for z in blk} in cfg for blk in cfg)
    s1, s2 = stab_order(first), stab_order(second)
    assert (s1, s2) == (24, 4)
    aut1, aut2 = 59049 * 242 * 5 * s1, 59049 * 242 * 5 * s2
    assert (aut1, aut2) == (1714782960, 285797160)
    print(f"PG(1,243) maximal types: stabilizers=({s1}, {s2}), OA aut orders=({aut1}, {aut2})")


def _gf729():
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

    # Build exp/log tables using primitive t = 3 (t^6 = t + 1).
    exp_tbl = [1]
    for _ in range(727):
        exp_tbl.append(mul(exp_tbl[-1], 3))
    assert mul(exp_tbl[-1], 3) == 1 and len(set(exp_tbl)) == 728
    log_tbl = [None] * q
    for i, v in enumerate(exp_tbl):
        log_tbl[v] = i

    def fast_mul(a, b):
        if a == 0 or b == 0:
            return 0
        return exp_tbl[(log_tbl[a] + log_tbl[b]) % 728]

    inv = [None] + [exp_tbl[(728 - log_tbl[x]) % 728] for x in range(1, q)]
    return q, add, fast_mul, inv


def ternary_six_pair():
    q, add, mul, inv = _gf729()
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
    assert all(max(r[1], r[2], r[3]) < 729 for r in rows)
    reps = [r[1:4] for r in rows]
    assert reps == sorted(set(reps))
    assert all(min(r[7], r[9]) >= r[10] and r[14] >= r[15] for r in rows)

    stab = Counter(r[4] for r in rows)
    assert stab == {1: 16940, 2: 6, 3: 8, 6: 2}
    norm_total = sum(3654 // r[4] for r in rows)
    assert norm_total == 61920684

    degrees = [r[10] for r in rows]
    triples = [r[11] for r in rows]
    assert sum(triples) == 0
    assert all(r[12] == 0 and r[13] == 0 and r[14] == 0 and r[15] == 0 for r in rows)

    # Spot-verify 36 rows directly from scratch in GF(729): all 16 nontrivial-stabilizer rows + 20 others.
    q, add, mul, inv = _gf729()
    sample = [r for r in rows if r[4] > 1] + [rows[i * 800] for i in range(20)]
    assert len(sample) == 36
    # Basis values on (1, t, t^2, t^3, t^4) are (0, 3, c, d, e).
    for r in sample:
        _, c, d, e = r[:4]
        vals = (0, 3, c, d, e)
        seen_slopes = Counter()
        for x in range(1, 243):
            y = 0
            tmp = x
            for k in range(5):
                digit = tmp % 3
                tmp //= 3
                if digit:
                    y = add(y, mul(digit, vals[k]))
            seen_slopes[mul(y, inv[x])] += 1
        assert len(seen_slopes) == 121 and set(seen_slopes.values()) == {2}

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
    print(f"PG(1,729) census: {n_orbits} orbits, {norm_total} normalized presentations, 36 sampled anchors rebuilt")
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
    two_packings_243()
    ternary_six_pair()
    verify_ternary_six()
    cross_counts()


if __name__ == "__main__":
    main()
