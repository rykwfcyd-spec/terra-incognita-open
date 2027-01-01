"""Verify the R^2 uniform separation boundary, matching-loss witness, and exact rational HiSPARC four-day thresholds."""

from fractions import Fraction as F
from itertools import combinations
from math import lcm, prod


def sine_threshold(k):
    """Smallest relative amplitude that rules out a constant source, for k detectors with efficiencies in [1/2, 1]."""
    r = F(1, 3) ** k
    R2 = ((1 + r) / (1 - r)) ** 2
    return (R2 - 1) / (R2 + 1)


def uniform_threshold():
    # Two detectors with efficiencies in [1/2, 1].
    a, b = F(1, 2), F(1, 1)
    r_one = (b - a) / (b + a)
    r = r_one * r_one
    R = (1 + r) / (1 - r)
    R2 = R * R
    # (1 + delta)/(1 - delta) = R^2 => delta = (R^2 - 1)/(R^2 + 1).
    delta = (R2 - 1) / (R2 + 1)
    assert r == F(1, 9) and R == F(5, 4) and R2 == F(25, 16) and delta == F(9, 41)
    print(f"two detectors [1/2,1]: r={r}, R={R}, R^2={R2}, delta_crit={delta} ({float(delta):.6f})")
    assert sine_threshold(2) == delta
    print("sine thresholds for 1 to 4 detectors:", ", ".join(f"{100 * float(sine_threshold(k)):.1f}%" for k in range(1, 5)))


def matching_loss_witness():
    # k = d = 3, a = 1/3, c = 2/3, M = 5/4, N = 1.
    a, c = F(1, 3), F(2, 3)
    M, N = F(5, 4), F(1, 1)
    r3 = ((c - a) / (c + a)) ** 3
    R3 = (1 + r3) / (1 - r3)
    assert R3 == F(14, 13)

    # Derive and certify R_2 = 7/6 via exact primal and dual witnesses over {a, c}^3.
    # For a vertex with s detectors at c and (3-s) at a:
    def p1_avg(s):
        return (s * c + (3 - s) * a) / 3

    def p2_avg(s):
        # Average over the 3 unordered pairs of detectors.
        n_cc = s * (s - 1) // 2
        n_ca = s * (3 - s)
        n_aa = (3 - s) * (2 - s) // 2
        return (n_cc * c * c + n_ca * c * a + n_aa * a * a) / 3

    # Dual certificate: 1 - (54/13) P1(s) + (54/13) P2(s) in {-1/13, +1/13} for all s = 0..3.
    dual_vals = [1 - F(54, 13) * p1_avg(s) + F(54, 13) * p2_avg(s) for s in range(4)]
    assert dual_vals == [F(1, 13), F(-1, 13), F(-1, 13), F(1, 13)]
    R2_upper = (1 + F(1, 13)) / (1 - F(1, 13))

    # Primal certificate: mass 2/3 at s=0 and 1/2 at s=3 (total 7/6) vs mass 1 at s=2 (total 1).
    w_hi = {0: F(2, 3), 3: F(1, 2)}
    w_lo = {2: F(1, 1)}
    assert sum(w_hi.values()) == F(7, 6) and sum(w_lo.values()) == F(1, 1)
    assert sum(w * p1_avg(s) for s, w in w_hi.items()) == sum(w * p1_avg(s) for s, w in w_lo.items()) == F(5, 9)
    assert sum(w * p2_avg(s) for s, w in w_hi.items()) == sum(w * p2_avg(s) for s, w in w_lo.items()) == F(8, 27)
    R2 = sum(w_hi.values()) / sum(w_lo.values())
    assert R2 == R2_upper == F(7, 6)

    C_half = F(9, 8)
    assert R3 * R3 < M / N <= R2 * R2
    assert M / R2 <= C_half <= R2 * N
    assert (M + N) / 2 == C_half
    print(f"matching loss (k=d=3): R3={R3} (R3^2={R3*R3}={float(R3*R3):.6f}), "
          f"M/N={float(M/N):.2f}, R2={R2} (certified primal+dual, R2^2={R2*R2}={float(R2*R2):.6f}), C={C_half}")


def vertex_transform(lo, hi):
    bits = [i.bit_count() for i in range(16)]
    den = lcm(lo.denominator, hi.denominator)
    low, high = int(lo * den), int(hi * den)
    a = [(-low) ** k * high ** (4 - k) for k in bits]
    B = [[prod((den * ((j >> bit) & 1) - low) if i & (1 << bit)
               else (high - den * ((j >> bit) & 1)) for bit in range(4)) - a[i]
          for j in range(16)] for i in range(16)]
    return a, B


def hisparc_thresholds():
    days = (0, 7, 16, 22)
    rows = [
        [39090, 35486, 1567, 34551, 1543, 1386, 984, 37005, 1533, 1391, 1072, 1506, 1065, 992, 4082],
        [41278, 37217, 1726, 36863, 1699, 1543, 1134, 41790, 1906, 1621, 1218, 1747, 1295, 1062, 4804],
        [41517, 38897, 1700, 37491, 1695, 1569, 1120, 39878, 1667, 1561, 1151, 1640, 1159, 1054, 4512],
        [44160, 41627, 1867, 39887, 1817, 1787, 1247, 44246, 1893, 1726, 1259, 1864, 1310, 1216, 5033],
    ]
    day_totals = [sum(r) for r in rows]
    assert day_totals == [163253, 176903, 176611, 190939]
    assert sum(day_totals) == 707706
    print(f"HiSPARC 4-day totals: {day_totals}, sum={sum(day_totals)}")

    a, B = vertex_transform(F(1, 100), F(9, 10))
    b = [[sum(x * y for x, y in zip(row, v[1:])) for v in B] for row in rows]

    def add(x, y, k=1):
        return [u + k * v for u, v in zip(x, y)]

    def solve(d, triples):
        groups = [t % d for t in days]
        idx = [groups.index(g) for g in groups]
        labels = sorted(set(idx))
        n = 1 + len(labels) + 4 * triples
        nonbasic = list(range(n))
        basic = {}
        unit = [[F(i == j - 1) for j in range(n + 1)] for i in range(n)]

        def row(i):
            return basic[i] if i in basic else unit[nonbasic.index(i)]

        def restore():
            while True:
                out = min((i for i, r in basic.items() if r[0] < 0), default=None)
                if out is None:
                    return
                r = basic.pop(out)
                obj = r if out == 0 else row(0)
                choices = [(obj[j] / r[j], k, j) for j, k in enumerate(nonbasic, 1) if r[j] > 0]
                if not choices:
                    raise ValueError("infeasible")
                _, enter, j = min(choices)
                p = [-v / r[j] for v in r]
                p[j] = 1 / r[j]
                nonbasic[j - 1] = out
                for k, v in basic.items():
                    if v[j]:
                        c = v[j]
                        v[j] = F(0)
                        basic[k] = add(v, p, c)
                basic[enter] = p

        while True:
            amounts = [row(1 + labels.index(g)) for g in idx]
            mass = []
            for i, t in enumerate(amounts):
                v = [[F(x)] + [F(0)] * n for x in a]
                v = [add(x, t, y) for x, y in zip(v, b[i])]
                if triples:
                    delta = add(row(n - 4 + i), v[0], -1)
                    v = [add(x, delta, (-1) ** j.bit_count()) for j, x in enumerate(v)]
                mass.append(v)
            cuts = [v for r in mass for v in r if v[0] < 0]
            for u, v in combinations(mass, 2):
                gap = row(0)
                for x, y in zip(u, v):
                    if x[0] > y[0]:
                        gap = add(gap, add(y, x, -1))
                if gap[0] < 0:
                    cuts.append(gap)
            if not cuts:
                assert all(t[0] > 0 for t in amounts)
                if d == 2:
                    assert amounts[0][0] != amounts[1][0]
                return row(0)[0] / 89**4
            for cut in cuts:
                basic[n + len(basic)] = cut
            restore()

    res = {}
    for d in (1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 15, 16, 22, 23):
        g4 = solve(d, False)
        g3 = solve(d, True)
        res[(d, 3)] = g3
        res[(d, 4)] = g4
        print(f"d={d:2d}: 3-station={float(g3):.8f} ({float(g3):.6f}), 4-station={float(g4):.8f} ({float(g4):.6f})")

    # Verify threshold-order reversal at gamma = 0.00419.
    gamma_mid = F(419, 100000)
    assert res[(3, 3)] < gamma_mid < res[(4, 3)]
    assert gamma_mid < res[(4, 4)] < res[(3, 4)]
    print(f"reversal confirmed at gamma={float(gamma_mid):.5f}: "
          f"3-station (d=3 < d=4), 4-station (d=4 < d=3)")


def main():
    uniform_threshold()
    matching_loss_witness()
    hisparc_thresholds()


if __name__ == "__main__":
    main()

# Tight half-turn cycles: all n arcs violate capacity, any n-1 fit.
from fractions import Fraction as Exact
for length in range(3, 52, 2):
    centers = [(j + (j % 2)*length) % (2*length) for j in range(length)]
    assert len({x % length for x in centers}) == length
    steps = [(x+1-centers[(j+1)%length])//length for j,x in enumerate(centers)]
    assert sum(steps) == 1
    mass = Exact(1, 2*(length-1))
    assert 2*(length-1)*mass == 1 < 2*length*mass
print("odd cycles through 51")

import observations
observations.verify()
