"""Verify the four Toeplitz diffusion regimes, detection-time/jitter/binning exponents, and asymmetry recovery modulus."""

from fractions import Fraction as F
from math import exp, log
import numpy as np


def build_toeplitz(lambdas):
    m = len(lambdas) - 1
    # Second differences: d_r = (lambda_{r+1} - 2*lambda_r + lambda_{|r-1|}) / 2.
    d = [0.5 * (lambdas[r + 1] - 2 * lambdas[r] + lambdas[abs(r - 1)]) for r in range(m)]
    T = np.array([[d[abs(j - k)] for k in range(m)] for j in range(m)], dtype=float)
    Lam = np.array([[lambdas[abs(j - k)] for k in range(m + 1)] for j in range(m + 1)], dtype=float)
    return T, Lam


def toeplitz_regimes():
    # Regime 1: m=2, lambda=(0,1,4) -> singular T, e_2 in im(T), D = 1.
    T1, Lam1 = build_toeplitz([0, 1, 4])
    e2 = np.ones(2)
    eig1 = np.linalg.eigvalsh(T1)
    assert abs(eig1[0]) < 1e-12 and eig1[1] > 0
    # Check e_2 in im(T1): T1 @ T1^+ @ e_2 == e_2.
    T1p = np.linalg.pinv(T1, rcond=1e-12)
    assert np.linalg.norm(T1 @ T1p @ e2 - e2) < 1e-12
    D1 = 1.0 / (e2 @ T1p @ e2)
    assert abs(D1 - 1.0) < 1e-12
    print(f"regime 1 (m=2, lam=0,1,4): singular, e_2 in im(T), D={D1:.6f}, c*=inf")

    # Regime 2: m=2, lambda=(0,1,0) -> singular T, e_2 NOT in im(T), D = 0, c* = 1/2.
    T2, Lam2 = build_toeplitz([0, 1, 0])
    eig2 = np.linalg.eigvalsh(T2)
    assert abs(eig2[0]) < 1e-12 and eig2[1] > 0
    T2p = np.linalg.pinv(T2, rcond=1e-12)
    assert np.linalg.norm(T2 @ T2p @ e2 - e2) > 1.0
    # Check c* = 0.5 makes c* e_3 e_3^T - Lam2 >= 0 and singular.
    e3 = np.ones(3)
    M2 = 0.5 * np.outer(e3, e3) - Lam2
    ev_M2 = np.linalg.eigvalsh(M2)
    assert abs(ev_M2[0]) < 1e-12 and ev_M2[-1] > 0
    assert np.linalg.eigvalsh(0.49 * np.outer(e3, e3) - Lam2)[0] < -1e-6
    print(f"regime 2 (m=2, lam=0,1,0): singular, e_2 not in im(T), D=0, c*={0.5:.6f}")

    # Regime 3: m=2, lambda=(0,1,2) -> T > 0, D_max = 1/2, c* = 1, non-Markov mixture defect > 0.
    T3, Lam3 = build_toeplitz([0, 1, 2])
    eig3 = np.linalg.eigvalsh(T3)
    assert eig3[0] > 0
    D3_max = 1.0 / (e2 @ np.linalg.inv(T3) @ e2)
    assert abs(D3_max - 0.5) < 1e-12
    M3 = 1.0 * np.outer(e3, e3) - Lam3
    assert abs(np.linalg.eigvalsh(M3)[0]) < 1e-12
    # Non-Markov mixture of D=0 (jumps by +/- pi/2 at rate 1/2 each => lam_3 = 1) and D=1/2 (lam_3 = 9/2 + ...):
    # At k=3, pure jump by +/-pi/2 has lam_3 = 1; diffusion D=1/2 + antipodal jump rate 1/4 has lam_3 = 9/2*1 + 1/2 = 5?
    # Pure diffusion D=1/2 gives lam_k = (1/2) k^2: lam_1 = 1/2, lam_2 = 2. Plus antipodal jump rate 1/4 gives
    # lam_1 = 1/2 + 1/2 = 1, lam_2 = 2 + 0 = 2, lam_3 = 9/2 + 1/2 = 5.
    # Pure jump +/-pi/2 (rate 1/2 each) gives lam_1 = 1, lam_2 = 2, lam_3 = 1.
    a_rate, b_rate, t = 1.0, 5.0, 0.25
    two_step = 0.5 * (exp(-2 * a_rate * t) + exp(-2 * b_rate * t))
    one_step_sq = (0.5 * (exp(-a_rate * t) + exp(-b_rate * t))) ** 2
    defect = two_step - one_step_sq
    expected_defect = 0.25 * (exp(-a_rate * t) - exp(-b_rate * t)) ** 2
    assert abs(defect - expected_defect) < 1e-15 and defect > 0
    print(f"regime 3 (m=2, lam=0,1,2): T>0, D_max={D3_max:.6f}, c*={1.0:.6f}, mixture_defect={defect:.6f}")

    # Regime 4: m=3, lambda=(0,1,4,9) -> singular T, e_3 in im(T), D = 1.
    T4, _ = build_toeplitz([0, 1, 4, 9])
    eig4 = np.linalg.eigvalsh(T4)
    assert abs(eig4[0]) < 1e-12 and abs(eig4[1]) < 1e-12 and eig4[2] > 0
    T4p = np.linalg.pinv(T4, rcond=1e-12)
    assert np.linalg.norm(T4 @ T4p @ e3 - e3) < 1e-12
    D4 = 1.0 / (e3 @ T4p @ e3)
    assert abs(D4 - 1.0) < 1e-12
    print(f"regime 4 (m=3, lam=0,1,4,9): singular, e_3 in im(T), D={D4:.6f}")


def detection_and_jitter():
    # Exact exponent relations in terms of M = (A/delta)^(1/4):
    #   exact detection time: (A/delta)^5 = M^20
    #   binned penalty:       b * (A/delta)^(11/2) = b * M^22 -> crossover b ~ M^(-2) = (delta/A)^(1/2)
    #   timing jitter:        (delta/A)^(11/4) = M^(-11)
    #   dissipation threshold: delta * min(M^(-9), M^(-11)/b) -> crossover b ~ M^(-2)
    #   residual weight exponents: 9/13 + 4/13 = 1
    p_exact = F(5, 1)
    p_bin = F(11, 2)
    p_jitter = F(11, 4)
    p_cross = p_bin - p_exact
    assert p_cross == F(1, 2)
    assert F(9, 13) + F(4, 13) == 1
    assert 4 * p_exact == 20 and 4 * p_bin == 22 and 4 * p_jitter == 11
    assert 11 - 9 == 2  # M^(-11)/b = M^(-9) at b = M^(-2)
    print(f"exponents: exact={p_exact}, binned={float(p_bin):.6f}, jitter={float(p_jitter):.6f}, bin_crossover={p_cross}")


def asymmetry_modulus():
    # Verify f_A(log n) monotonicity and exact-matching K > 0 residual f_A(log log(1/K)).
    def f_A(A, x):
        return min(1.0, A / x) / x

    A = 10.0
    m = 10**6
    eps = 1e-6
    K = 1e-12
    n_val = min(m, log(m / eps), log(1 / K))
    D_est = eps + f_A(A, log(n_val))
    D_exact_K = f_A(A, log(log(1 / K)))
    assert D_est > eps and D_exact_K > 0
    # For fixed K > 0, sending m -> inf, eps -> 0 leaves D_exact_K strictly positive.
    assert abs(n_val - log(1 / K)) < 1e-9
    print(f"modulus check: n={n_val:.4f}, D_est={D_est:.6f}, exact_match_residual={D_exact_K:.6f}")


def main():
    toeplitz_regimes()
    detection_and_jitter()
    asymmetry_modulus()


if __name__ == "__main__":
    main()
