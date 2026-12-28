"""Verify the two-person 1/13 minimax TV, the equal-mean 1/sqrt(n) TV gap, and the 98-digit global turn interval bounds."""

from fractions import Fraction as F
from functools import lru_cache
from math import exp, isqrt, pi, sqrt


def two_person_minimax():
    # Two individuals with retention rates 3/4 and 1/4, fair redraw (p = 1/2).
    r1, r2 = F(3, 4), F(1, 4)
    p1 = r1 + (1 - r1) * F(1, 2)  # 7/8
    p2 = r2 + (1 - r2) * F(1, 2)  # 5/8
    q1, q2 = 1 - p1, 1 - p2       # 1/8, 3/8

    # Given S(0) = 2 and S(1) = 1:
    w10 = p1 * q2  # (1, 0)
    w01 = q1 * p2  # (0, 1)
    post10 = w10 / (w10 + w01)
    post01 = w01 / (w10 + w01)
    assert post10 == F(21, 26) and post01 == F(5, 26)

    # Next-step distribution from (1, 0): P(X1'=1)=p1, P(X2'=1)=q2.
    dist10 = (q1 * p2, p1 * p2 + q1 * q2, p1 * q2)
    dist01 = (p1 * q2, p1 * p2 + q1 * q2, q1 * p2)
    p_plus = tuple(post10 * a + post01 * b for a, b in zip(dist10, dist01))
    p_minus = tuple(reversed(p_plus))
    assert p_plus == (F(105, 832), F(494, 832), F(233, 832))
    assert p_minus == (F(233, 832), F(494, 832), F(105, 832))

    mean_plus = sum(k * p for k, p in enumerate(p_plus))
    mean_minus = sum(k * p for k, p in enumerate(p_minus))
    tv = sum(abs(a - b) for a, b in zip(p_plus, p_minus)) / 2
    minimax_tv = tv / 2
    assert mean_plus == F(15, 13) and mean_minus == F(11, 13)
    assert tv == F(2, 13) and minimax_tv == F(1, 13)
    print(f"two-person exact: post=(21/26, 5/26), means=({mean_plus}, {mean_minus}), TV={tv}, minimax={minimax_tv}")


def equal_mean_gap():
    y_star = (-95 + sqrt(3649)) / 48
    # Verify root of g(y) = sum_{s in {1/4, 3/4}} s^2 (y + s)/(1 + y*s) = 0.
    g_val = sum((s**2) * (y_star + s) / (1 + y_star * s) for s in (0.25, 0.75))
    assert abs(g_val) < 1e-15
    yest_frac = (1 + y_star) / 2
    d_val = sum((s**2) * (s * (y_star + s) / (1 + y_star * s))**2 for s in (0.25, 0.75))
    phi1 = exp(-0.5) / sqrt(2 * pi)
    tv_coeff = phi1 * d_val
    assert abs(y_star - (-0.7206884741)) < 1e-9
    assert abs(yest_frac - 0.139655763) < 1e-8
    assert abs(d_val - 0.00257520489743) < 1e-12
    assert abs(tv_coeff - 0.000623124195) < 1e-11
    print(f"y_* = {y_star:.10f}, yesterday_frac = {yest_frac:.9f}")
    print(f"D = {d_val:.14f}, phi(1) = {phi1:.12f}, sqrt(n)*TV -> {tv_coeff:.12f}")


def interval_turn_bounds():
    G = 10000
    B = 10**98
    ERR = 10**30
    TAIL = 14 * G

    def index(a):
        i, _, f = str(a).partition(".")
        return (-1 if i.startswith("-") else 1) * (abs(int(i)) * G + int(f.ljust(4, "0")))

    def arctan(q):
        return sum((-1)**i * (B // ((2 * i + 1) * q**(2 * i + 1))) for i in range(100))

    PI = 16 * arctan(5) - 4 * arctan(239)
    DENS = [isqrt(B**3 // (2 * PI))]
    RIGHT = [B // 2]
    for j in range(TAIL):
        z, y = 0, DENS[-1]
        new, step = y, y // G
        for k in range(1, 23):
            z, y = y, -(j * y + z) // (k * G * G)
            new += y
            step += y // (G * (k + 1))
        DENS.append(new)
        RIGHT.append(RIGHT[-1] - step)

    def pdf(i):
        return DENS[abs(i)]

    def q(i):
        return RIGHT[i] if i >= 0 else B - RIGHT[-i]

    def bin_mass(i, j):
        return q(i) - q(j)

    def flo(a, b):
        return a * B // b

    def cei(a, b):
        return -((-a * B) // b)

    def times(a, b):
        return a * b // B

    def uptimes(a, b):
        return -((-a * b) // B)

    def frac(s):
        return index(s) * (B // G)

    def jlo(i):
        return flo((pdf(i) - ERR)**2, (q(i) + ERR) * (B - q(i) + ERR))

    def jhi(i):
        return cei((pdf(i) + ERR)**2, (q(i) - ERR) * (B - q(i) - ERR))

    def uhigh(d):
        return min(jhi(0), B - flo((pdf(d) - ERR)**2 * G**2, (pdf(0) + ERR)**2 * (G**2 + d * d)))

    def radius(s, d):
        lo, hi = s, s + G
        target = RIGHT[s]
        assert RIGHT[hi] + RIGHT[hi + 2 * d] < target - 3 * ERR
        while hi - lo > 1:
            v = (lo + hi) // 2
            a = RIGHT[v] + RIGHT[v + 2 * d] - target
            if a > 3 * ERR:
                lo = v
            elif a < -3 * ERR:
                hi = v
            else:
                assert RIGHT[v - 1] + RIGHT[v - 1 + 2 * d] >= target + 3 * ERR
                assert RIGHT[v + 1] + RIGHT[v + 1 + 2 * d] <= target - 3 * ERR
                return v - 1, v + 1
        return lo, hi

    def gap(s, d):
        if d == 0:
            return jlo(s)
        lo, hi = radius(s, d)
        rem = DENS[s] - DENS[lo] + DENS[hi + 2 * d] - 3 * ERR
        return max(0, flo((DENS[s] - ERR) * rem, (RIGHT[s] + ERR) * (B - RIGHT[s] + ERR)))

    @lru_cache(None)
    def cap(m, h):
        return sum(uptimes(uhigh(i + h), bin_mass(m + i, m + i + h) + 2 * ERR)
                   for i in range(0, G, h)) + uptimes(jhi(0), q(m + G) + ERR)

    @lru_cache(None)
    def loss(a, m, h):
        return sum(times(gap(a + i + h, max(m - i, 0)), bin_mass(i, i + h) - 2 * ERR)
                   for i in range(0, 4 * G, h))

    def shift(a):
        return times(frac("0.32"), B - cei(pdf(1000 * a // 1415) + ERR, pdf(0) - ERR))

    def check_coarse(a0, a1, m0, m1, limit, h=100):
        target = shift(a0) * 100 // 216 if limit is None else limit
        if cap(m0, h) < target or cap(m0, h) - loss(a1, m1, h) < target:
            return 1
        if max(a1 - a0, m1 - m0) > 2 * h:
            if a1 - a0 >= m1 - m0:
                a = (a0 + a1) // 2
                return check_coarse(a0, a, m0, m1, limit, h) + check_coarse(a, a1, m0, m1, limit, h)
            m = (m0 + m1) // 2
            return check_coarse(a0, a1, m0, m, limit, h) + check_coarse(a0, a1, m, m1, limit, h)
        assert h > 1
        return check_coarse(a0, a1, m0, m1, limit, {100: 25, 25: 5, 5: 1}[h])

    # Small turn
    h, M = 50, 7400
    upper = [uhigh(i) for i in range(7 * G + 1)]
    low = [jlo(i) for i in range(6 * G + 1)]
    small_vals = []
    for t in range(0, G, h):
        d = -2 * uptimes(upper[0] + B, q(6 * G) + ERR)
        for w in range(0, 6 * G, h):
            x = t * w // G
            y = ((t + h) * (w + h) + G - 1) // G
            p = bin_mass(w, w + h)
            d += 2 * times(p - 2 * ERR, low[y])
            d -= uptimes(p + 2 * ERR, upper[y + M] + upper[max(abs(x - M), abs(y - M))])
        small_vals.append(d)
    st = min(small_vals)
    assert st > 0

    # Large center
    h2 = 100
    lc = -2 * (q(6 * G) + ERR)
    for w in range(0, 6 * G, h2):
        p = bin_mass(w, w + h2)
        lc += 2 * times(p - 2 * ERR, jlo(w + h2))
        lc -= 2 * uptimes(p + 2 * ERR, jhi(max(2 * G - w - h2, 0)))
    assert lc > 0 and q(40000) + ERR < frac("0.0001")

    # Front
    fr = 0
    for i in range(5000, 18000, 50):
        s0, s = 1200 + i, 1200 + i + 50
        d = 20000 - i - 50
        lo, hi = radius(s0, d)
        eta = flo(pdf(hi) - pdf(lo + 2 * d) - 2 * ERR, pdf(s0) + ERR)
        fr += times(times(times(bin_mass(i, i + 50) - 2 * ERR, jlo(s)), eta), B * i // G)
    assert fr > frac("0.09")

    c_shift = check_coarse(1200, 20000, 7400, 40000, None)
    c_later = check_coarse(0, 1200, 20000, 40000, frac("0.0006"))
    c_early = check_coarse(0, 1200, 7400, 20000, -frac("0.0008"))
    assert (c_shift, c_later, c_early) == (490, 51, 16)
    print(f"interval bounds: small_turn={st * 10**8 // B / 1e8:.8f}, large_center={lc * 10**8 // B / 1e8:.8f}, front={fr * 10**8 // B / 1e8:.8f}")
    print(f"certified cells: shift={c_shift}, later={c_later}, early={c_early}")


def main():
    two_person_minimax()
    equal_mean_gap()
    interval_turn_bounds()


if __name__ == "__main__":
    main()
