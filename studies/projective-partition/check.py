"""Verify the 82-point construction & affine obstruction, both 244-point packing types, PG(1,729) two-block witness & orbit census, and the counts of sliced arrays."""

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
    orders = [3**10 * (3**5 - 1) * 5 * s for s in (s1, s2)]
    assert orders == [1714782960, 285797160]
    print("array automorphisms", orders)
    print(f"PG(1,243) six-block packings A and B: stabilizers=({s1}, {s2})")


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


def slice_geometry():
    # Slice Andre spreads of GF(3^6)^2 by H^2, H = ker(trace to GF(3)), for switching functions of both norms.
    q, add, mul, inv = _gf729()

    def power(x, k):
        y = 1
        while k:
            if k & 1:
                y = mul(y, x)
            x = mul(x, x)
            k >>= 1
        return y

    def trace(x):
        s = 0
        for i in range(6):
            s = add(s, power(x, 3**i))
        return s

    H = [x for x in range(q) if trace(x) == 0]
    assert len(H) == 243
    for d in (2, 3):
        r, Q = 6 // d, 3**d
        norm_exp = (q - 1) // (Q - 1)
        norms = sorted({power(x, norm_exp) for x in range(1, q)})
        assert len(norms) == Q - 1
        inv_norm = {x: power(inv[x], norm_exp) for x in H if x}
        norm = {y: power(y, norm_exp) for y in H if y}
        frob = [{x: inv[power(x, Q**i)] for x in H if x} for i in range(r)]
        for step in (0, 1, 2):
            index = {s: (step * k * k + k // 3 * step) % r for k, s in enumerate(norms)}
            sizes = Counter()
            for x in H:
                if x:
                    for y in H:
                        if y:
                            i = index[mul(norm[y], inv_norm[x])]
                            sizes[mul(y, frob[i][x])] += 1
            # 726 graphs meet H^2 in 80 nonzero vectors, z = 1 and z = 2 in 242.
            assert len(sizes) == 728 and sizes[1] == sizes[2] == 242
            assert Counter(sizes.values()) == {80: 726, 242: 2}
            assert sum(sizes.values()) + 2 * 242 == 59048
        print(f"d={d}: sliced columns 4 x 243 levels and 726 x 81 levels, 59048 nonzero vectors covered once")


def cross_counts():
    # Norm to GF(9): enumerate the orbits of all 3^8 functions directly, and compare with Burnside's lemma.
    seen = set()
    orbits = 0
    for f in product(range(3), repeat=8):
        if f in seen:
            continue
        orbits += 1
        for shift, sign, i, c in product((0, 4), (1, -1), range(2), range(3)):
            g = [0] * 8
            for j in range(8):
                g[(sign * 3**i * j + shift) % 8] = (c + sign * f[j]) % 3
            seen.add(tuple(g))
    assert orbits == 306 and len(seen) == 3**8

    result = 0
    for size in (1, 2):
        for subset in combinations((2, 3), size):
            k = orbit_count(3, 1, 6, gcd(*subset), lcm(*subset))
            print(f"degrees={subset} classes={k}")
            result += k if size % 2 else -k
            if subset == (2,):
                assert k == orbits
            if subset == (3,):
                assert k == (2**25 + 2 * 2**9 + 2**13 + 2 * 2**5) // 6 == 5593952
    assert result == 5594257
    print(f"sliced arrays: {result} classes; with A and B at least {result + 2}")


def main():
    partition82()
    certificate243()
    two_packings_243()
    ternary_six_pair()
    verify_ternary_six()
    slice_geometry()
    cross_counts()


if __name__ == "__main__":
    main()
