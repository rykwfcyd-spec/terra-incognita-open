"""Verify the r=18m+10 reference generators, the Toeplitz diffusion criterion & B^T(-Lambda)B=2T identity, Vandermonde support recovery, and non-Markov mixtures."""

from math import cos, exp, pi
import numpy as np


def verify_reference_family():
    # Construct the exact (18m+10)-dimensional finite-rank reference generator for m=2, 3, 4
    # (4 centers x (2m+1) Fourier modes + (m+1) leaves, each with a private waiting room).
    # Verify detailed balance and direct recovery of lambda_k from the color-projected block L.
    test_cases = [
        (2, [0.0, 1.0, 4.0]),
        (3, [0.0, 1.0, 3.0, 5.0]),
        (4, [0.0, 1.0, 3.0, 5.0, 8.0]),
    ]
    alpha = np.sqrt(2.0) - 1.0
    for m, lambdas in test_cases:
        n_leaves = m + 1
        # Leaf Fourier coefficients of b_j(x) = c_{j,0} + sum_{k=1}^m c_{j,k} cos(k x):
        #   b_1(x) = 1 - cos(x)
        #   b_k(x) = (k^2 - 1)/2 - (k^2/2) cos(x) + (1/2) cos(k x)  for 2 <= k <= m
        #   B = 2 + sum_{k=2}^m k^2,  b_{m+1}(x) = B - sum_{j=1}^m b_j(x).
        B_tot = 2.0 + sum(k * k for k in range(2, m + 1))
        # Check nonnegativity of all b_j on a dense grid of 1024 angles.
        xs = np.linspace(0, 2 * pi, 1024, endpoint=False)
        b_grid = np.zeros((n_leaves, len(xs)))
        b_grid[0] = 1.0 - np.cos(xs)
        for k in range(2, m + 1):
            b_grid[k - 1] = 0.5 * (k * k * (1.0 - np.cos(xs)) - (1.0 - np.cos(k * xs)))
        b_grid[m] = B_tot - b_grid[:m].sum(axis=0)
        assert b_grid.min() >= -1e-12

        # Exact Fourier averages (0-th mode) and cosine modes of b_j:
        # <b_j> = mean(b_j), <b_j cos(k x)> = (1/2) c_{j,k}.
        c0 = np.zeros(n_leaves)
        ck = np.zeros((n_leaves, m + 1))  # ck[j, k] = coefficient of cos(k x) for k>=1
        c0[0], ck[0, 1] = 1.0, -1.0
        for k in range(2, m + 1):
            c0[k - 1] = 0.5 * (k * k - 1.0)
            ck[k - 1, 1] = -0.5 * k * k
            ck[k - 1, k] = 0.5
        c0[m] = B_tot - c0[:m].sum()
        ck[m, 1:] = -ck[:m, 1:].sum(axis=0)
        assert abs(c0.sum() - B_tot) < 1e-12

        # Locations v = 0..3 (centers), v = 4..m+4 (leaves).
        # Original masses mu_v: 1/5 on centers, c0[j]/(5*B_tot) on leaves.
        # Original exit rates R_v: center 0 has 2 (neighbors) + 1 (leaves) = 3; centers 1,2,3 have 2; leaves have 1.
        R = [3.0, 2.0, 2.0, 2.0] + [1.0] * n_leaves
        mu = [0.2] * 4 + [c0[j] / (5.0 * B_tot) for j in range(n_leaves)]
        assert abs(sum(mu) - 1.0) < 1e-12

        # Clock scaling: d_v = (m^2)^(v+1), a_v = d_v / (2 * R_v).
        d = [float((m * m) ** (v + 1)) for v in range(4 + n_leaves)]
        a = [d[v] / (2.0 * R[v]) for v in range(4 + n_leaves)]
        # Verify spectral separation d_v + a_v * lambda_k < d_{v+1} (needed for non-circular extraction).
        for v in range(4 + n_leaves - 1):
            for k in range(1, m + 1):
                assert d[v] + a[v] * lambdas[k] < d[v + 1]

        # Build the exact r = 18m + 10 dimensional generator Q on the orthogonal basis:
        #   hosts: for each center i in 0..3: const, cos(k x), sin(k x) (k=1..m)  [4*(2m+1)]
        #          for each leaf j in 0..m: const                                [m+1]
        #   waits: identical copy of all host modes                              [4*(2m+1)+(m+1)]
        half = 4 * (2 * m + 1) + n_leaves
        r_dim = 2 * half
        assert r_dim == 18 * m + 10

        def c_idx(i, mode):  # mode 0=const, 2k-1=cos(kx), 2k=sin(kx)
            return i * (2 * m + 1) + mode

        def l_idx(j):
            return 4 * (2 * m + 1) + j

        # Stationary weights of the orthogonal basis vectors (normalized so ||1||^2 = 1):
        # Center host gets mass mu_i/(a_i * Z0), wait gets mu_i * R_i / Z0.
        # Cosine/sine modes have L^2 norm 1/2 relative to constant on their location.
        Z0 = sum(mu[v] * (1.0 / a[v] + R[v]) for v in range(4 + n_leaves))
        w = np.zeros(r_dim)
        colors = np.zeros(r_dim, dtype=int)  # 0 or 1
        for i in range(4):
            host_col = i % 2
            for mode in range(2 * m + 1):
                norm_fac = 1.0 if mode == 0 else 0.5
                w[c_idx(i, mode)] = (mu[i] / (a[i] * Z0)) * norm_fac
                w[half + c_idx(i, mode)] = (mu[i] * R[i] / Z0) * norm_fac
                colors[c_idx(i, mode)] = host_col
                colors[half + c_idx(i, mode)] = 1 - host_col
        for j in range(n_leaves):
            v = 4 + j
            w[l_idx(j)] = mu[v] / (a[v] * Z0)
            w[half + l_idx(j)] = mu[v] * R[v] / Z0
            colors[l_idx(j)] = 1  # opposite parent center 0 (color 0)
            colors[half + l_idx(j)] = 0

        Q = np.zeros((r_dim, r_dim))
        # 1. Host <-> Wait coupling: host enters wait at rate a_v * R_v = d_v / 2; wait returns at rate 1.
        for idx_h in range(half):
            v = idx_h // (2 * m + 1) if idx_h < 4 * (2 * m + 1) else 4 + (idx_h - 4 * (2 * m + 1))
            Q[idx_h, half + idx_h] += a[v] * R[v]
            Q[idx_h, idx_h] -= a[v] * R[v]
            Q[half + idx_h, idx_h] += 1.0
            Q[half + idx_h, half + idx_h] -= 1.0

        # 2. Within-center harmonic decay: mode k decays at rate a_i * lambda_k (same-color!).
        for i in range(4):
            for k in range(1, m + 1):
                Q[c_idx(i, 2 * k - 1), c_idx(i, 2 * k - 1)] -= a[i] * lambdas[k]
                Q[c_idx(i, 2 * k), c_idx(i, 2 * k)] -= a[i] * lambdas[k]

        # 3. Inter-center jumps along the 4-cycle: rate a_i * 1 to each neighbor; edge (0,1) shifts by 2*pi*alpha.
        for i in range(4):
            for nb in ((i + 1) % 4, (i - 1) % 4):
                shift = 2 * pi * alpha if (i, nb) == (0, 1) else (-2 * pi * alpha if (i, nb) == (1, 0) else 0.0)
                Q[c_idx(i, 0), c_idx(nb, 0)] += a[i]
                Q[c_idx(i, 0), c_idx(i, 0)] -= a[i]
                for k in range(1, m + 1):
                    cs, sn = cos(k * shift), np.sin(k * shift)
                    Q[c_idx(i, 2 * k - 1), c_idx(nb, 2 * k - 1)] += a[i] * cs
                    Q[c_idx(i, 2 * k - 1), c_idx(nb, 2 * k)] -= a[i] * sn
                    Q[c_idx(i, 2 * k), c_idx(nb, 2 * k - 1)] += a[i] * sn
                    Q[c_idx(i, 2 * k), c_idx(nb, 2 * k)] += a[i] * cs
                    Q[c_idx(i, 2 * k - 1), c_idx(i, 2 * k - 1)] -= a[i]
                    Q[c_idx(i, 2 * k), c_idx(i, 2 * k)] -= a[i]

        # 4. Center 0 <-> Leaves: center 0 exits to leaf j at rate a_0 * b_j(x)/B_tot; leaf j returns with density b_j/<b_j>.
        for j in range(n_leaves):
            v = 4 + j
            # Constant mode coupling:
            Q[c_idx(0, 0), l_idx(j)] += a[0] * c0[j] / B_tot
            Q[c_idx(0, 0), c_idx(0, 0)] -= a[0] * c0[j] / B_tot
            Q[l_idx(j), c_idx(0, 0)] += a[v]
            Q[l_idx(j), l_idx(j)] -= a[v]
            # Cosine modes k=1..m:
            # From center 0 cos(kx) to leaf j: integral cos(kx) * (b_j(x)/B_tot) / (1/2) = ck[j,k] / B_tot.
            #Wait: action on function f: (Q f)(0, x) includes a_0 * (b_j(x)/B_tot) * (f_leaf(j) - f(0, x)).
            # Projecting f_leaf(j) onto cos(kx) gives coefficient ck[j, k] / B_tot on center 0's cos(kx) row!
            for k in range(1, m + 1):
                Q[c_idx(0, 2 * k - 1), l_idx(j)] += a[0] * ck[j, k] / B_tot
                # Return from leaf j: (Q f)(leaf j) = a_v * (E_{b_j}[f(0, .)] - f_leaf(j)).
                # E_{b_j}[cos(kx)] = (1/2) * ck[j, k] / c0[j].
                Q[l_idx(j), c_idx(0, 2 * k - 1)] += a[v] * 0.5 * ck[j, k] / c0[j]
                # Outward rate from center 0 to all leaves sums to a_0 * 1 (constant in x!):
                Q[c_idx(0, 2 * k - 1), c_idx(0, 2 * k - 1)] -= a[0] * c0[j] / B_tot
                Q[c_idx(0, 2 * k), c_idx(0, 2 * k)] -= a[0] * c0[j] / B_tot

        # Verify self-adjointness in stationary L^2(w): diag(w) @ Q is symmetric!
        WQ = np.diag(w) @ Q
        sym_err = np.max(np.abs(WQ - WQ.T)) / np.max(np.abs(WQ))
        assert sym_err < 1e-12

        # Build same-color block L = E_0 Q E_0 + E_1 Q E_1 and recover every lambda_k!
        E0 = np.diag((colors == 0).astype(float))
        E1 = np.diag((colors == 1).astype(float))
        L_blk = E0 @ Q @ E0 + E1 @ Q @ E1
        for i in range(4):
            for k in range(1, m + 1):
                idx_k = c_idx(i, 2 * k - 1)
                fk = np.zeros(r_dim)
                fk[idx_k] = 1.0
                num = -float(fk @ (np.diag(w) @ (L_blk @ fk)))
                den = float(w[idx_k])
                rec = (num / den - d[i]) / a[i]
                assert abs(rec - lambdas[k]) < 1e-9
        print(f"m={m} (r={r_dim}): reversible sym_err={sym_err:.2e}, all lambda_k recovered exactly")


def build_toeplitz(lambdas):
    m = len(lambdas) - 1
    h = [0.5 * (lambdas[r + 1] - 2 * lambdas[r] + lambdas[abs(r - 1)]) for r in range(m)]
    T = np.array([[h[abs(j - k)] for k in range(m)] for j in range(m)], dtype=float)
    Lam = np.array([[lambdas[abs(j - k)] for k in range(m + 1)] for j in range(m + 1)], dtype=float)
    return T, Lam


def diff_basis(m):
    # (m+1) x m adjacent-difference matrix B spanning e_{m+1}^perp.
    B = np.zeros((m + 1, m), dtype=float)
    for j in range(m):
        B[j, j] = -1.0
        B[j + 1, j] = 1.0
    return B


def min_jump_rate(T, Lam):
    m = T.shape[0]
    e_m = np.ones(m)
    e_p = np.ones(m + 1)
    eigT = np.linalg.eigvalsh(T)
    assert eigT[0] >= -1e-12
    singular = eigT[0] < 1e-10
    Tp = np.linalg.pinv(T, rcond=1e-10)
    in_range = np.linalg.norm(T @ (Tp @ e_m) - e_m) < 1e-9
    D_val = (1.0 / float(e_m @ Tp @ e_m)) if in_range else 0.0

    # Check exact identity B^T (-Lam) B = 2 T.
    B = diff_basis(m)
    assert np.max(np.abs(B.T @ (-Lam) @ B - 2.0 * T)) < 1e-12

    if singular and in_range:
        return singular, in_range, D_val, float("inf")

    # For T > 0, exact closed-form Schur complement:
    # c* = (e^T Lam e + 0.5 * (e^T Lam B) T^{-1} (B^T Lam e)) / (m+1)^2.
    # For singular T with e_m not in im(T), compute c* via exact pseudoinverse on im(T):
    v = B.T @ (Lam @ e_p)
    # Check v in im(T) (always true when pure-jump measure exists).
    assert np.linalg.norm(T @ (Tp @ v) - v) < 1e-9
    c_star = (float(e_p @ Lam @ e_p) + 0.5 * float(v @ Tp @ v)) / ((m + 1) ** 2)
    # Verify c* e e^T - Lam is positive semidefinite and singular, and c* - 1e-4 fails.
    M_opt = c_star * np.outer(e_p, e_p) - Lam
    assert abs(np.linalg.eigvalsh(M_opt)[0]) < 1e-10
    assert np.linalg.eigvalsh((c_star - 1e-4) * np.outer(e_p, e_p) - Lam)[0] < -1e-7
    return singular, in_range, D_val, c_star


def verify_toeplitz_criterion():
    cases = [
        ([0, 1, 4], True, True, 1.0, float("inf")),
        ([0, 1, 0], True, False, 0.0, 0.5),
        ([0, 1, 2], False, True, 0.5, 1.0),
        ([0, 1, 3, 5], False, True, 0.5, 2.75),
        ([0, 1, 3, 5, 8], True, True, 0.5, float("inf")),
        ([0, 1, 2, 1], True, False, 0.0, 1.0),
    ]
    for lam, exp_sing, exp_in, exp_D, exp_c in cases:
        T, Lam = build_toeplitz(lam)
        sing, in_r, D_val, c_star = min_jump_rate(T, Lam)
        assert sing == exp_sing and in_r == exp_in
        assert abs(D_val - exp_D) < 1e-10
        if np.isinf(exp_c):
            assert np.isinf(c_star)
        else:
            assert abs(c_star - exp_c) < 1e-10
        c_str = "inf" if np.isinf(c_star) else f"{c_star:.6f}"
        print(f"lam={lam}: singular={sing}, e_m_in_im={in_r}, D={D_val:.6f}, c*={c_str}")

    # Vandermonde support check for singular m=4, lam=(0,1,3,5,8):
    # Kernel vector of T has roots on S^1 giving rho = (1/2) delta_1 + (1/4) delta_i + (1/4) delta_{-i}.
    # Verify moments h_j = (1/2)*1 + (1/4)*i^j + (1/4)*(-i)^j for j=0,1,2,3!
    T4, _ = build_toeplitz([0, 1, 3, 5, 8])
    h_recon = [0.5 + 0.25 * (1j ** j + (-1j) ** j).real for j in range(4)]
    assert np.max(np.abs(np.array(h_recon) - T4[0])) < 1e-12
    print("Vandermonde support for (0,1,3,5,8): D=1/2 at u=1, mass 1/4 each at u=+/-i verified")


def verify_non_markov_mixture():
    # m=2, lam=(0, 1, 2):
    # Model A (pure jump): +/-pi/2 jumps at rate 1/2 each => lam_k = 1 - cos(k*pi/2) -> (0, 1, 2, 1).
    # Model B (max diffusion): D=1/2 + antipodal jump at rate 1/4 => lam_k = (1/2)k^2 + (1/4)(1-(-1)^k) -> (0, 1, 2, 5).
    lam_A = [1.0 - cos(k * pi / 2) for k in range(4)]
    lam_B = [0.5 * k * k + 0.25 * (1.0 - (-1) ** k) for k in range(4)]
    assert np.allclose(lam_A[:3], [0.0, 1.0, 2.0]) and np.allclose(lam_B[:3], [0.0, 1.0, 2.0])
    assert abs(lam_A[3] - 1.0) < 1e-12 and abs(lam_B[3] - 5.0) < 1e-12

    t = 0.25
    two_step = 0.5 * (exp(-2 * lam_A[3] * t) + exp(-2 * lam_B[3] * t))
    one_step_sq = (0.5 * (exp(-lam_A[3] * t) + exp(-lam_B[3] * t))) ** 2
    defect = two_step - one_step_sq
    formula = 0.25 * (exp(-lam_A[3] * t) - exp(-lam_B[3] * t)) ** 2
    assert abs(defect - formula) < 1e-15 and defect > 0.06
    print(f"non-Markov mixture at t={t}: lam_3=({lam_A[3]:.0f}, {lam_B[3]:.0f}), defect={defect:.6f}")


def main():
    verify_reference_family()
    verify_toeplitz_criterion()
    verify_non_markov_mixture()


if __name__ == "__main__":
    main()
