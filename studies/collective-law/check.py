"""Verify the two-person 1/13 minimax TV, the equal-mean asymptotic constant, and exact finite-n DP/FFT distributions."""

from fractions import Fraction as F
from math import exp, lgamma, log, pi, sqrt
import numpy as np


def two_person_minimax():
    r1, r2 = F(3, 4), F(1, 4)
    p1 = r1 + (1 - r1) * F(1, 2)  # 7/8
    p2 = r2 + (1 - r2) * F(1, 2)  # 5/8
    q1, q2 = 1 - p1, 1 - p2       # 1/8, 3/8

    w10 = p1 * q2
    w01 = q1 * p2
    post10 = w10 / (w10 + w01)
    post01 = w01 / (w10 + w01)
    assert post10 == F(21, 26) and post01 == F(5, 26)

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
    return tv_coeff


def _log_binom_pmf(m, p):
    lg_m = lgamma(m + 1)
    lp, lq = log(p), log(1.0 - p)
    return np.array([lg_m - lgamma(i + 1) - lgamma(m - i + 1) + i * lp + (m - i) * lq for i in range(m + 1)])


def _group_joint_marginal(m, s, start_all_one, tilt=0.0):
    p_stay = (1.0 + s) / 2.0
    p_flip = (1.0 - s) / 2.0
    if start_all_one:
        p11, p10 = p_stay * p_stay, p_stay * p_flip
        p01, p00 = p_flip * p_flip, p_flip * p_stay
    else:
        p11, p10 = 0.5 * p_stay, 0.5 * p_flip
        p01, p00 = 0.5 * p_flip, 0.5 * p_stay
    eh = exp(tilt)
    z_norm = p00 + p01 + eh * (p10 + p11)
    sz = 1
    while sz <= m:
        sz *= 2
    g = np.zeros((sz, sz), dtype=float)
    g[0, 0] = p00 / z_norm
    g[0, 1] = p01 / z_norm
    g[1, 0] = (eh * p10) / z_norm
    g[1, 1] = (eh * p11) / z_norm
    G = np.fft.rfft2(g)
    out = np.fft.irfft2(G ** m, s=(sz, sz))[:m + 1, :m + 1]
    return np.maximum(out, 0.0)


def _posterior_k1_k2(L, k_prev_target, start_all_one, log_b0_now):
    """Exact posterior P(k1, k2 | S(-1) = k_prev_target, S(0) = n/2)."""
    n = 16 * L * L
    m = 4 * L
    m0 = n - 2 * m
    half = n // 2
    q_prev = k_prev_target / n
    tilt = log(q_prev / (1.0 - q_prev))
    log_b0_prev = _log_binom_pmf(m0, q_prev)

    J1 = _group_joint_marginal(m, 0.25, start_all_one, tilt=tilt)
    J2 = _group_joint_marginal(m, 0.75, start_all_one, tilt=tilt)

    idx = k_prev_target - np.arange(m + 1)[:, None] - np.arange(m + 1)[None, :]
    valid = (idx >= 0) & (idx <= m0)
    lb_prev = np.where(valid, log_b0_prev[np.clip(idx, 0, m0)], -np.inf)
    B_prev = np.where(valid, np.exp(lb_prev - np.max(lb_prev)), 0.0)

    idx0 = half - np.arange(m + 1)[:, None] - np.arange(m + 1)[None, :]
    valid0 = (idx0 >= 0) & (idx0 <= m0)
    lb_now = np.where(valid0, log_b0_now[np.clip(idx0, 0, m0)], -np.inf)
    B_now = np.where(valid0, np.exp(lb_now - np.max(lb_now)), 0.0)

    post = (J1.T @ B_prev @ J2) * B_now
    post = np.maximum(post, 0.0)
    post /= post.sum()
    ks = np.arange(m + 1, dtype=float)
    mean_shift = 0.25 * (float(post.sum(axis=1) @ ks) - m / 2.0) + 0.75 * (float(post.sum(axis=0) @ ks) - m / 2.0)
    return post, mean_shift


def _pmf_from_posterior(L, post):
    n = 16 * L * L
    m = 4 * L
    m0 = n - 2 * m
    fft_n = 1
    while fft_n <= n:
        fft_n *= 2
    freqs = np.arange(fft_n // 2 + 1, dtype=float)
    z = np.exp(-2j * np.pi * freqs / fft_n)
    c0 = (0.5 + 0.5 * z) ** m0
    a1 = 0.625 + 0.375 * z
    a2 = 0.875 + 0.125 * z
    active = np.abs(c0) > 1e-18
    cf = np.zeros(len(z), dtype=complex)
    za = z[active]
    r1 = (0.375 + 0.625 * za) / (0.625 + 0.375 * za)
    r2 = (0.125 + 0.875 * za) / (0.875 + 0.125 * za)
    ks = np.arange(m + 1)[:, None]
    V1 = r1[None, :] ** ks
    V2 = r2[None, :] ** ks
    mix = np.sum(V1 * (post @ V2), axis=0)
    cf[active] = c0[active] * (a1[active] ** m) * (a2[active] ** m) * mix
    pmf = np.fft.irfft(cf, n=fft_n)[:n + 1]
    pmf = np.maximum(pmf, 0.0)
    pmf /= pmf.sum()
    return pmf


def finite_n_dp():
    y_star = (-95 + sqrt(3649)) / 48
    tv_limit = (exp(-0.5) / sqrt(2 * pi)) * sum(
        (s**2) * (s * (y_star + s) / (1 + y_star * s))**2 for s in (0.25, 0.75)
    )
    results = {}
    for L in (16, 32, 64):
        n = 16 * L * L
        m = 4 * L
        log_b0_now = _log_binom_pmf(n - 2 * m, 0.5)
        post_A, shift_A = _posterior_k1_k2(L, n // 2, False, log_b0_now)
        assert abs(shift_A) < 1e-11
        pmf_A = _pmf_from_posterior(L, post_A)

        # Bisection on k_prev in [0.05*n, 0.35*n] to find adjacent integers bracketing mean_shift = 0.
        lo, hi = int(0.05 * n), int(0.35 * n)
        p_lo, s_lo = _posterior_k1_k2(L, lo, True, log_b0_now)
        p_hi, s_hi = _posterior_k1_k2(L, hi, True, log_b0_now)
        assert s_lo < 0 < s_hi
        while hi - lo > 1:
            mid = (lo + hi) // 2
            p_mid, s_mid = _posterior_k1_k2(L, mid, True, log_b0_now)
            if s_mid <= 0:
                lo, p_lo, s_lo = mid, p_mid, s_mid
            else:
                hi, p_hi, s_hi = mid, p_mid, s_mid

        alpha = -s_lo / (s_hi - s_lo)
        post_B = (1.0 - alpha) * p_lo + alpha * p_hi
        pmf_B = _pmf_from_posterior(L, post_B)
        mean_B = float(np.dot(np.arange(n + 1), pmf_B))
        assert abs(mean_B - n / 2) < 1e-9

        tv = 0.5 * float(np.sum(np.abs(pmf_A - pmf_B)))
        scaled_tv = sqrt(n) * tv
        xs = np.arange(n + 1) - n / 2
        var_A = float(np.dot(xs**2, pmf_A))
        var_B = float(np.dot(xs**2, pmf_B))
        scaled_dvar = 4.0 * (var_A - var_B) / sqrt(n)
        results[L] = (scaled_tv, scaled_dvar)
        print(f"L={L:2d} (n={n:5d}): k_prev={lo}/{hi}, sqrt(n)*TV={scaled_tv:.7f}, sqrt(n)*dVar={scaled_dvar:.7f}")

    assert results[16][0] > results[32][0] > results[64][0] > tv_limit
    rich = 2 * results[64][0] - results[32][0]
    assert abs(rich - tv_limit) / tv_limit < 0.05
    print(f"Richardson extrapolation (L=32,64): {rich:.7f} (theoretical limit {tv_limit:.7f})")


def main():
    two_person_minimax()
    equal_mean_gap()
    finite_n_dp()


if __name__ == "__main__":
    main()


from math import erf, sqrt
from statistics import NormalDist


def partition_example():
    steps = 2048
    dr = .8/steps
    terms = [(125/(1-r*r)**4,100/(1-r*r)**3)
             for r in (.1+(i+.5)*dr for i in range(steps))]
    def densities(c):
        for a,b in terms:
            x = (4*a/c)**.2 + (3*b/c)**.25
            for _ in range(9):
                x -= (c*x**5-3*b*x-4*a)/(5*c*x**4-3*b)
            yield x
    lo,hi = 1,10000
    for _ in range(46):
        c = (lo+hi)/2
        if dr*sum(densities(c)) > 1:
            lo = c
        else:
            hi = c
    for grid,expected in [(densities(c),.655319),([1.25]*steps,.931603)]:
        I = dr*sum(a/x**4+b/x**3 for (a,b),x in zip(terms,grid))/144
        error = erf(sqrt(I/8))
        print(c,I,error)
        assert abs(error-expected) < 2e-6


def coverage_example():
    p = 1
    for expected in (.065095,.074068,.077568):
        if expected == .077568:
            p = (sqrt(17745)-105)/32
        else:
            p = p/4+11/16-(p/8-1/4)**2/(p/16+11/16)
        radius = NormalDist().inv_cdf(.975)*sqrt((1-p)/(11+p))
        d = erf(radius/sqrt(2))/2
        print(p,d)
        assert abs(d-expected)<1e-6


partition_example()
coverage_example()
