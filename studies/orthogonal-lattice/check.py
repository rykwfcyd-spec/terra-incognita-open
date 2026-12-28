"""Verify the explicit 256-run array, dual-atom search, growth constants, batching lemma and impossible row moments."""

from collections import Counter
from itertools import combinations, combinations_with_replacement
from math import e, isqrt, log, sqrt


def explicit_array():
    # GF(16) via primitive polynomial x^4 + x + 1.
    powers = [1]
    for _ in range(14):
        y = 2 * powers[-1]
        powers.append(y if y < 16 else y ^ 19)
    assert sorted(powers) == list(range(1, 16))

    def mul(u, v):
        if not u or not v:
            return 0
        return powers[(powers.index(u) + powers.index(v)) % 15]

    bases = [[16 * x + mul(x, b) for x in (1, 2, 4, 8)]
             for b in [0, *range(8, 16)]]
    bases.append([1, 2, 4, 8])
    for a in powers:
        bases.append([16 * mul(a, u) + mul(a, mul(u, u)) for u in (1, 2, 4)])

    def project(row, basis):
        return sum(((row & z).bit_count() % 2) << i for i, z in enumerate(basis))

    columns = [[project(row, basis) for row in range(256)] for basis in bases]
    levels = [len(set(c)) for c in columns]
    assert Counter(levels) == {16: 10, 8: 15}
    assert sum(s - 1 for s in levels) == 255
    checked = 0
    for i, j in combinations(range(len(columns)), 2):
        hist = Counter(zip(columns[i], columns[j]))
        assert len(hist) == levels[i] * levels[j] and len(set(hist.values())) == 1
        checked += 1
    print(f"256 runs, 10 columns at 16, 15 at 8: {checked} balanced column pairs")


def can_cover(target, options):
    if target < 0:
        return False
    if target == 0:
        return True
    if sum(w * c for w, c in options) < target:
        return False
    reachable = 1
    mask = (1 << (target + 1)) - 1
    for weight, count in options:
        step = 1
        while count:
            take = min(count, step)
            reachable |= (reachable << (take * weight)) & mask
            count -= take
            step *= 2
    return (reachable >> target) & 1


def parent(n, counts):
    assert sum(((1 << j) - 1) * c for j, c in counts.items()) == (1 << n) - 1
    for ell in range(2, n):
        for largest in counts:
            if largest >= ell or not counts[largest]:
                continue
            target = (1 << ell) - (1 << largest)
            options = []
            for j, c in counts.items():
                count = c - (j == largest)
                if not count:
                    continue
                forced = j + ell > n
                eligible = j <= min(largest, ell - largest)
                if forced and not eligible:
                    break
                if forced:
                    target -= ((1 << j) - 1) * count
                elif eligible:
                    options.append(((1 << j) - 1, count))
            else:
                if can_cover(target, options):
                    return ell
    return None


def profiles(m, j, budget):
    if j == m:
        yield {}
        return
    for mult in range((budget >> j) + 1):
        for tail in profiles(m, j + 1, budget - (mult << j)):
            if mult:
                tail[j] = mult
            yield tail


def dual_atoms():
    grand_total = 0
    for m in range(3, 15):
        q = 1 << m
        total = 0
        for profile in profiles(m, 1 + m // 2, q // 2):
            counts = {j: (q - 1) * a for j, a in profile.items()}
            counts[m] = q + 1 - sum(((1 << j) - 1) * a for j, a in profile.items())
            assert parent(2 * m, counts) is None
            total += 1
        grand_total += total
        print(f"m={m} no proper parent for {total} profiles")
    assert grand_total == 4164
    print(f"total dual-atom profiles verified: {grand_total}")
    assert parent(8, {4: 16, 2: 5}) == 4
    print("control: proper 16-level parent detected")


def constants():
    exact_limsup = log(2) / 2
    sketch_const = 1 / (2 * e)
    upper_thresh = sqrt(2) - 0.5
    assert exact_limsup > sketch_const
    print(f"exact limsup (ln 2)/2 = {exact_limsup:.6f}")
    print(f"proof-sketch constant 1/(2e) = {sketch_const:.6f}")
    print(f"upper threshold sqrt(2)-1/2 = {upper_thresh:.9f} ({upper_thresh:.6f})")


def batch_excess(items, size, unit):
    price = min(t * unit + size * sum(items[t::size])
                for t in range(min(size, len(items) + 1)))
    return price - sum(items)


def batch_check():
    unit = 16
    tests = 0
    for length in range(17):
        for items in combinations_with_replacement((16, 8, 4, 2, 1), length):
            for b in range(1, 12):
                assert 3 * batch_excess(items, b, unit) <= b * unit
                tests += 1
    assert tests == 223839
    print("batched lists checked:", tests)
    for bits in (4, 8, 12):
        b = 1 << bits
        items = [w for j in range(bits) for w in [b >> j] * (b >> (j + 1))]
        items.append(1)
        excess = batch_excess(items, b, b)
        assert 3 * excess == b * b - 1
        print(f"b={b} excess={excess}/{b * b}")


def moment_check():
    for m in (4, 5, 6, 8, 12, 16, 24):
        q = 1 << m
        r = q - 1 - isqrt(q * q // 2)
        a = (2 * r * (q - 2) - 3 * r * (r - 1) - 1) // (2 * (q - 1 - r))
        big = q + 1 - a
        free = big * (q - 1) + r * (q // 2 - 1)
        assert 0 < free < q * q
        rows = q * q - 1 - big * (q - 1)
        hits = r * (2 * q - 1) - big * r
        u, high = divmod(hits, rows)
        minimum = rows * u * (u - 1) + 2 * u * high
        available = 3 * r * (r - 1)
        assert minimum > available
        print(f"q={q} levels=({big},{r}) freedom={free / q**2:.9f} "
              f"pair budget shortfall={minimum - available}")


def main():
    explicit_array()
    dual_atoms()
    constants()
    batch_check()
    moment_check()


if __name__ == "__main__":
    main()
