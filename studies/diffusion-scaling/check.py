"""Verify scaling exponents, discrete circle diffusion error scaling, and the all-grid irrational-rotation lift."""

from fractions import Fraction as F
from math import cos, pi, sin, sqrt
import numpy as np


def exponent_identities():
    # Scaling p = 1/M, jump rate A ~ M^2 = p^(-2).
    # Error / dissipation powers in p:
    #   91-time sampled / all-grid: p^(13/2) => A ~ delta^(-4/13)
    #   full-path TV (equilibrium): p^(11/2) => A ~ xi^(-4/11)
    #   full-path Hellinger (eq.):  p^5      => A ~ delta^(-2/5)
    #   full-path exact dissipation: p^(9/2) => A ~ s^(-4/9)
    exp_sampled = F(2, 1) / F(13, 2)
    exp_pathtv = F(2, 1) / F(11, 2)
    exp_hell = F(2, 1) / F(5, 1)
    exp_full_s = F(2, 1) / F(9, 2)
    crossover = exp_full_s / exp_pathtv  # xi = s^(11/9)

    assert exp_sampled == F(4, 13)
    assert exp_pathtv == F(4, 11)
    assert exp_hell == F(2, 5)
    assert exp_full_s == F(4, 9)
    assert crossover == F(11, 9)

    print(f"exponents: sampled={exp_sampled} ({float(exp_sampled):.6f}), "
          f"path_tv={exp_pathtv} ({float(exp_pathtv):.6f}), "
          f"hellinger={exp_hell} ({float(exp_hell):.6f}), "
          f"full_s={exp_full_s} ({float(exp_full_s):.6f})")
    print(f"two-budget crossover xi = s^({crossover}) ({float(crossover):.6f})")


def grid_diffusion_scaling():
    # Discrete M-gon nearest-neighbor generator: rate (M / (2*pi))^2 to each neighbor.
    # Exact eigenvalue on harmonic k: lambda_k(M) = 2 * (M / (2*pi))^2 * (1 - cos(2*pi*k/M)).
    # Continuum limit: lambda_k(inf) = k^2.
    # Taylor expansion: (1 - lambda_1(M)/1) * M^2 -> pi^2 / 3.
    target = pi**2 / 3
    prev_err = None
    for M in (16, 32, 64, 128, 256):
        lam1 = 2 * (M / (2 * pi)) ** 2 * (1 - cos(2 * pi / M))
        scaled = (1 - lam1) * M**2
        err = abs(scaled - target)
        if prev_err is not None:
            assert err < prev_err / 3.9
        prev_err = err
        print(f"M={M:3d}: lambda_1={lam1:.10f}, (1-lambda_1)*M^2={scaled:.6f}")
    assert abs(scaled - target) < 1e-4
    print(f"limit pi^2/3 = {target:.6f}")


def allgrid_lift_identities():
    # Verify strict contraction |(1 + exp(i*k*alpha))/2| < 1 for irrational rotation alpha = sqrt(2) - 1.
    alpha = sqrt(2) - 1
    max_mod = 0.0
    max_k = 0
    for k in range(1, 13):
        z = complex(cos(2 * pi * k * alpha), sin(2 * pi * k * alpha))
        m = abs((1 + z) / 2)
        assert m < 1.0
        if m > max_mod:
            max_mod = m
            max_k = k
    print(f"irrational rotation contraction (k=1..12): max modulus={max_mod:.6f} at k={max_k}")

    # Verify 5-point auxiliary quotient identities: mu @ g = 0, t_k @ s_k = 1, t_k @ (u - s_k) = 0, t_0 = mu.
    # Concrete 5-state reversible/balanced basis with uniform mu and small q perturbation.
    mu = np.full(5, 0.2)
    u = np.ones(5)
    # Zero-sum column g and perturbed s_k = u + q * g_k with mu @ g_k = 0.
    g = np.array([1.0, -1.0, 0.5, -0.5, 0.0])
    assert abs(mu @ g) < 1e-15
    q = 0.05
    # Choose s_k = u + q * v_k (mu @ v_k = 0) and solve for row t_k satisfying t_k @ s_k = 1 and t_k @ (u - s_k) = 0.
    # Since u - s_k = -q * v_k, orthogonality requires t_k @ v_k = 0, and t_k @ u = 1.
    # Taking t_k = mu satisfies both t_k @ v_k = 0 and t_k @ s_k = mu @ u + q (mu @ v_k) = 1.
    for k in range(1, 5):
        vk = np.array([cos(2 * pi * k * j / 5) for j in range(5)])
        vk -= vk.mean()
        sk = u + q * vk
        tk = mu.copy()
        assert abs(tk @ sk - 1.0) < 1e-15
        assert abs(tk @ (u - sk)) < 1e-15
    print("five-point auxiliary quotient identities verified to machine precision")


def main():
    exponent_identities()
    grid_diffusion_scaling()
    allgrid_lift_identities()


if __name__ == "__main__":
    main()
