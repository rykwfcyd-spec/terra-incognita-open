"""Proof for the compact four-site, two-particle parameter set.
Run with Python 3, NumPy and SciPy. Assertions must stay enabled.
For the proof and binary64 arithmetic bounds see four-cert.md.
"""

if not __debug__:
    raise RuntimeError("Assertions must stay enabled.")
import numpy as np
from math import pi
from itertools import combinations
from scipy.fft import dct
from functools import lru_cache

states = list(combinations(range(4), 2))
R = np.zeros((6, 6))
X = np.zeros((4, 6, 6))
J = np.zeros((4, 6))
for s, c in enumerate(states):
    R[s, states.index(tuple(sorted((a - 1) % 4 for a in c)))] = 1
    for a in c:
        for d in [-1, 1]:
            b = (a + d) % 4
            if b in c:
                continue
            t = states.index(tuple(sorted((set(c) - {a}) | {b})))
            X[a, s, t] += 1
            X[a, s, s] -= 1
            J[a, s] += d


def nodes(d):
    return -np.cos(pi * np.arange(d + 1) / d)


def coeffs(x, axis):
    y = dct(x, axis=axis, type=1) / (x.shape[axis] - 1)
    # values at -cos(pi*i/n), ascending.
    z = np.moveaxis(y, axis, 0)
    z[0] *= 0.5
    z[-1] *= 0.5
    z[1::2] *= -1
    return y


def points(A1, A2, x):
    return (A1 + A2) * 0.5 + (A2 - A1) * 0.5 * x


def coll(alo, ahi, ulo, uhi, na, nu, nt, nseg):
    a = points(alo, ahi, nodes(na))
    u = points(ulo, uhi, nodes(nu))
    A, U = np.meshgrid(a, u, indexing="ij")
    A = A.ravel()[:, None, None]
    U = U.ravel()[:, None, None]
    w = pi / (4 * nseg)
    x = nodes(nt)
    wt = (-1.0) ** np.arange(nt + 1)
    wt[0] = wt[-1] = 0.5
    D = (wt[None, :] / wt[:, None]) / (x[:, None] - x[None, :] + np.eye(nt + 1))
    D -= np.diag(D.sum(1))
    lhs = np.kron(D[1:, 1:], np.eye(5))
    # First 5 probs, last one eliminated.
    rhs = np.zeros((len(A), nt, 5, 6))
    rhs[:, :, :, :5] = -D[1:, 0, None, None] * np.eye(5)
    maps = []
    P = np.broadcast_to(np.eye(6), (len(A), 6, 6))
    for i in range(nseg):
        t = w * (2 * i + 1 + x[1:])
        h = np.stack((np.cos(t), np.sin(t), -np.cos(t), -np.sin(t)), axis=1)
        rate = w * np.exp(U + A * (h - 1))
        G = (rate @ X.reshape(4, 36)).reshape(len(A), nt, 6, 6)
        mat = np.broadcast_to(lhs, (len(A), 5 * nt, 5 * nt)).copy()
        mat5 = mat.reshape(len(A), nt, 5, nt, 5)
        H = G[:, :, :5, :5] - G[:, :, 5:, :5]
        for k in range(nt):
            mat5[:, k, :, k, :] -= H[:, k].transpose(0, 2, 1)
        rhs[:, :, :, 5] = G[:, :, 5, :5]
        T = np.linalg.solve(mat, rhs.reshape(len(A), 5 * nt, 6))
        maps.append(T.reshape(len(A), nt, 5, 6))
        P = np.concatenate((T[:, -5:, :] @ P, P[:, 5:, :]), axis=1)
    B = P.copy()
    B[:, 5, :] = np.eye(6)[-1] - P[:, :5, :].sum(1)
    B = (R.T @ B)[:, :5, :]
    p = np.linalg.solve(np.eye(5) - B[:, :, :5], B[:, :, 5:])
    p = np.concatenate((p, np.ones((len(A), 1, 1))), axis=1)
    vals = []
    for T in maps:
        sol = T @ p[:, None]
        vals.append(np.concatenate((p[:, None, :5, 0], sol[:, :, :, 0]), axis=1))
        p = np.concatenate((sol[:, -1], p[:, 5:]), axis=1)
    raw = np.stack(vals, axis=1).reshape(na + 1, nu + 1, nseg, nt + 1, 5)
    return coeffs(coeffs(coeffs(raw, 3), 1), 0)


# The collocation code above is untrusted. From here on, X is simply a tensor
# of arbitrary binary64 coefficients. Each parameter box has dyadic endpoints.
SCALE = 10**50
PIF = 314159265358979323846264338327950288419716939937510


def cosfixed(x):
    assert abs(x) <= 4 * SCALE
    s = y = SCALE
    for h in range(1, 43):
        y = -(y * x * x) // (SCALE * SCALE * (2 * h - 1) * (2 * h))
        s += y
    return s


@lru_cache(None)
def cosnode(j, n):
    i = j % (2 * n)
    return cosfixed((PIF * min(i, 2 * n - i)) // n)


def matcos(n, k):
    return np.array(
        [[cosnode(i * j, k) / SCALE for j in range(n + 1)] for i in range(k + 1)]
    )


@lru_cache(None)
def geometry(ns):
    # 16+16 = 32 in the local phase variable. DCT-I with 33 intervals
    # integrates squares exactly for the Chebyshev weight.
    nt, k = 16, 33
    T = matcos(nt, k)
    D = np.array(
        [
            [
                j * sum(cosnode((j - 1 - 2 * i) * r, k) for i in range(j)) / SCALE
                for j in range(nt + 1)
            ]
            for r in range(k + 1)
        ]
    )
    # Clenshaw-Curtis weights (k odd) and Chebyshev probability weights.
    W = np.array(
        [
            (
                SCALE
                + sum((2 * cosnode(i * j, k)) // (1 - j * j) for j in range(2, k, 2))
            )
            * (1 if i in [0, k] else 2)
            / (SCALE * k)
            for i in range(k + 1)
        ]
    )
    assert (W > 0).all() and W.sum() < 2.01
    W2 = np.ones(k + 1) / k
    W2[[0, -1]] *= 0.5
    phase = []
    for b in range(ns):
        t = [
            (PIF * ((2 * b + 1) * SCALE + cosnode(i, k))) // (4 * ns * SCALE)
            for i in range(k + 1)
        ]
        c = np.array([cosfixed(x) / SCALE for x in t])
        s = np.array([cosfixed(PIF // 2 - x) / SCALE for x in t])
        phase.append(np.array([c, s, -c, -s]))
    return T, D, W, W2, phase


def exp64(x):
    # Used only on [-52,19]. Degree 16 and 7 squarings.
    v = x / 128
    p = 1.0
    for j in range(16, 0, -1):
        p = 1.0 + (v / j) * p
    for j in range(7):
        p = p * p
    return p


def second(y, k):
    pad = [(1, 1) if j == k else (0, 0) for j in [0, 1]]
    return abs(np.diff(np.pad(y, pad, mode="reflect"), 2, axis=k)).max()


def jump_bound(X):
    # Sup norm of jumps bounded by sum of absolute parameter coefficients.
    right = X.sum(axis=3)
    left = (X * ((-1.0) ** np.arange(17))[None, None, None, :, None]).sum(axis=3)
    d = abs(right[:, :, :-1] - left[:, :, 1:]).sum() * 2

    def full(y):
        end = -y.sum(axis=2, keepdims=True)
        end[0, 0] += 1
        return np.concatenate([y, end], axis=2)

    return d + abs(full(right[:, :, -1]) @ R - full(left[:, :, 0])).sum()


def verify(alo, ahi, ulo, uhi, ns, X):
    # X with shape (9,12,ns,17,5); last probability defined by unit mass.
    assert X.shape == (9, 12, ns, 17, 5) and np.isfinite(X).all()
    assert abs(X).sum((0, 1, 3, 4)).max() < 3.99
    assert jump_bound(X) < 1.0e-8
    assert 0.125 <= alo < ahi <= 23 and ahi - alo <= 2
    assert -4.25 <= ulo < uhi <= 18.75 and uhi - ulo <= 3
    assert all(v * 8 == int(v * 8) for v in (alo, ahi, ulo, uhi))
    assert (
        4 <= ns <= 12
        and ahi * (exp64(6.284 / ns) + exp64(-6.284 / ns) - 2) * 0.5 < 7.99
    )
    ma, mu = 56, 54
    CA, CU = matcos(8, ma), matcos(11, mu)
    A = points(alo, ahi, CA[:, 1])
    U = points(ulo, uhi, CU[:, 1])
    T, D, W, W2, phase = geometry(ns)
    w = PIF / (4 * ns * SCALE)
    base = w * exp64(U)
    q = 0.0
    rms = 0.0
    for c, h in enumerate(phase):
        a = CA @ X[:, :, c].reshape(9, -1)
        coeff = (CU @ a.reshape(ma + 1, 12, -1)).reshape(ma + 1, mu + 1, 17, 5)
        p = T @ coeff
        d = D @ coeff
        mass = 1 - p.sum(axis=3)
        dp = -d.sum(axis=3)
        # All six probabilities have the same two parameter axes and phase axis.
        p = list(np.moveaxis(p, 3, 0)) + [mass]
        d = list(np.moveaxis(d, 3, 0)) + [dp]
        j = 0.0
        for site in range(4):
            factor = exp64(A[:, None] * (h[site] - 1))
            rate = factor[:, None, :] * base[None, :, None]
            for s in range(6):
                for t in range(6):
                    if Xg[site, s, t] > 0:
                        flux = rate * p[s]
                        d[s] += flux
                        d[t] -= flux
                        if J[site, s]:
                            j = j + flux * J[site, s]
        q = q + j @ W
        rms = rms + np.sqrt(sum(v * v for v in d) @ W2)
    error = 2.0e-7 + 5.0e-9 * exp64(uhi)
    upper = q.max() + 0.36 * (second(q, 0) + second(q, 1)) + 37 * rms.max() + error
    assert upper < -1.0e-9, (alo, ahi, ulo, uhi, ns, q.min(), q.max(), rms.max(), upper)
    return upper, upper / q.max()


Xg = X


def boxes():
    # Last two amplitude ranges use the moving-block estimates.
    aa = [0.125, 0.375, 1, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 23]
    top = [
        5,
        5.25,
        7,
        9.625,
        12,
        14.25,
        16.5,
        18.75,
        11.5,
        11.5,
        5.25,
        5.25,
        5.25,
        5.25,
    ]
    uu = [-4.25, -3, -1.5, 0, 2, 4.5, 7, 9.5, 12, 14.5, 17, 18.75]
    for a, b, u in zip(aa, aa[1:], top):
        ns = max(4, int(2 * np.sqrt(b) + 3))
        for l, v in zip(uu, uu[1:]):
            if l >= u:
                break
            yield a, b, l, min(v, u), ns


def main():
    worst = -np.inf
    factor = np.inf
    for n, (a, b, l, r, ns) in enumerate(boxes(), 1):
        trial = coll(a, b, l, r, 8, 11, 16, ns)
        val, frac = verify(a, b, l, r, ns, trial)
        worst = max(worst, val)
        factor = min(factor, frac)
        print(n, a, b, l, r, ns, "%.8g %.5f" % (val, frac), flush=True)
    print(
        "All boxes certified",
        n,
        "largest upper bound %.9g, minimum ratio %.6g" % (worst, factor),
    )


if __name__ == "__main__":
    main()
