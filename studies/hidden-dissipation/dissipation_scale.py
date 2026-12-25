"""Optimal-order finite generators for dissipation-scale.md."""

import numpy as np

from vanishing_dissipation import (ANGLE, N_LABEL, PROBES, binary, check,
                                   cost, regular_kernel, target_block)


DIM = 6 + len(PROBES)
C = 1 / 3


def hub_features(n):
    # Rows: n active phases of type 1, inactive 1, two copies of 2, type 3.
    X = np.zeros((n + 4, 6))
    X[:n+1, 0] = 1
    X[n+1:n+3, 1] = 1
    X[-1, 2] = 1
    x = np.arange(n) * (2 * np.pi / n)
    X[:n, 3:5] = np.sqrt(2) * np.column_stack((np.cos(x), np.sin(x)))
    X[:, 5] = np.r_[np.ones(n), -1., 2., -2., 0.]
    mass = np.r_[np.full(n, 1/(6*n)), 1/6, 1/6, 1/6, 1/3]
    return X, mass


def transition(X, delta, phase):
    n = len(phase)
    d1 = np.r_[np.ones(n), -1., 0., 0., 0.]
    d2 = np.r_[np.zeros(n+1), 1., -1., 0.]
    t1 = C + delta * X[:, 5]
    t2 = C - delta * X[:, 5]
    s1 = C * (d1 - d2/2) + delta * (X[:, 0] - X[:, 1])
    s2 = -s1/2
    T = np.empty((n + 4, n + 4))
    T[:, :n] = (t1 + s1)[:, None] / (2*n)
    T[:n, :n] = (C + delta) * phase
    T[:, n] = (t1 - s1) / 2
    T[:, n+1] = (t2 + s2) / 2
    T[:, n+2] = (t2 - s2) / 2
    T[:, n+3] = C
    return T


def build(n, alpha=ANGLE):
    delta, K = regular_kernel(n, alpha)
    X, mass = hub_features(n)
    size = n + 4 + len(PROBES)
    Q = np.zeros((4 * size, 4 * size))
    B = np.zeros((4 * DIM, 4 * DIM))
    J = np.zeros((4 * size, 4 * DIM))
    pi = np.tile(np.r_[mass, np.full(len(PROBES), 1/12)] / 8, 4)
    tags = np.repeat(np.arange(N_LABEL), np.tile([n + 4] + [1]*len(PROBES), 4))
    coords = np.repeat(np.arange(N_LABEL), np.tile([6] + [1]*len(PROBES), 4))
    hub = [slice(i * size, i * size + n + 4) for i in range(4)]
    basis = [slice(i * DIM, i * DIM + 6) for i in range(4)]
    for i in range(4):
        h, b = hub[i], basis[i]
        J[h, b] = X
        Q[h, h] = -3 * np.eye(n + 4)
        B[b, b] = -3 * np.eye(6)
        for j, sign in (((i+1) % 4, 1), ((i-1) % 4, -1)):
            rotation = K if sign == 1 else K.T
            turn = alpha if {i, j} == {3, 0} else 0.
            if not turn:
                rotation = (np.eye(n) + 3 * delta / n) / (1 + 3 * delta)
            Q[h, hub[j]] = transition(X, delta, rotation)
            block = np.zeros((6, 6))
            block[:5, :5] = target_block(sign * turn)
            block[5, :2] = delta, -delta
            B[b, basis[j]] = block
        for k, (g, sign) in enumerate(PROBES):
            a, c = h.stop + k, b.stop + k
            u = np.array([g[0] == 1, g[0] == 3], dtype=float)
            rate = np.r_[g, sign * u / 2, 0.] / 16
            Q[h, a] = X @ rate
            Q[a, h] = 12 * mass * Q[h, a]
            Q[a, a] = -1
            J[a, c] = 1
            B[b, c] = rate
            B[c, b] = np.r_[g / 4, sign * u / 16, 0.]
            B[c, c] = -1
    return Q, pi, B, J, tags, coords, delta


if __name__ == "__main__":
    for n in (29, 70, 169):
        Q, pi, B, J, tags, coords, delta = build(n)
        error = check(Q, pi, B, J, tags, coords)
        hidden = np.arange(B.shape[0]) % DIM == 5
        assert not np.any(B[np.ix_(~hidden, hidden)])
        assert np.max(abs((pi @ J)[hidden])) < 1e-14
        Q2, pi2, B2, J2, A, D, Z = binary(Q, pi, B, J, tags, coords)
        error = max(error, check(Q2, pi2, B2, J2, A, D))
        sigma = cost(Q2, pi2)
        assert abs(sigma * Z - cost(Q, pi)) < 1e-12
        print(f"n={n}, states={len(Q2)}, delta={delta:.9g}, "
              f"sigma={sigma:.9g}, n^6 sigma={n**6 * sigma:.7g}, "
              f"sigma/delta^2={sigma / delta**2:.7g}, residual={error:.2g}")
