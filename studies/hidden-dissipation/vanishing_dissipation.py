"""Exact finite models for vanishing-dissipation.md. Only NumPy is required."""

from itertools import permutations
import numpy as np


PROBES = [(np.array(g, dtype=float), s)
          for g in permutations((0, 1, 3)) for s in (-1, 1)]
N_GROUP = 1 + len(PROBES)
DIM = 5 + len(PROBES)
N_LABEL = 4 * N_GROUP
ANGLE = np.sqrt(2) - 1
UNIFORM = np.ones(3) / 3
HELPER = (4 - 5 * np.eye(3)) / 7


def regular_kernel(n, alpha):
    # Locate the intersection of the target ray with a side of the polygon.
    step = 2 * np.pi / n
    k = int(np.floor(n * alpha))
    a = n * alpha - k
    gap = min(a, 1 - a)
    delta = 8 * gap / n**2
    assert 0 < delta < 0.01
    left = np.sin((1 - a) * step)
    right = np.sin(a * step)
    weight = np.sin(step) / (left + right)
    # The two adjacent vertices give a mean of modulus weight.
    mix = 1 / ((1 + 3 * delta) * weight)
    assert 0 < mix <= 1
    I = np.eye(n)
    K = mix * (left * np.roll(I, k, axis=1) +
               right * np.roll(I, k+1, axis=1)) / (left + right)
    K += (1 - mix) / n
    return delta, K


def target_block(alpha):
    t = 2 * np.pi * alpha
    B = np.zeros((5, 5))
    B[:3, :3] = UNIFORM
    B[3:, 3:] = np.array([[np.cos(t), np.sin(t)],
                          [-np.sin(t), np.cos(t)]]) / 3
    return B


def features(n):
    V = np.zeros((n + 5, 5))
    V[:n, 0] = 1
    x = np.arange(n) * (2 * np.pi / n)
    V[:n, 3:] = np.column_stack((np.cos(x), np.sin(x)))
    V[n:n+2, :3] = np.eye(3)[1:]
    V[n+2:, :3] = HELPER
    return V


def distribute(n, p, z=(0., 0.)):
    """p gives masses on the three ordinary types and the three helpers."""
    x = features(n)[:n, 3:]
    return np.r_[(p[0] + 2 * x @ z) / n, p[1:]]


def base_chain(n, alpha=ANGLE):
    delta, K = regular_kernel(n, alpha)
    X = features(n)
    q = np.r_[UNIFORM + delta * np.array([1, -9, -9]),
              delta * np.array([15, 1, 1])]
    rbar = np.r_[UNIFORM - 10 * delta / 3, np.full(3, 10 * delta / 3)]
    mass = distribute(n, (2 * q + rbar) / 3)
    size = n + 5 + len(PROBES)
    Q = np.zeros((4 * size, 4 * size))
    B = np.zeros((4 * DIM, 4 * DIM))
    J = np.zeros((4 * size, 4 * DIM))
    pi = np.tile(np.r_[mass, np.full(len(PROBES), 1/12)] / 8, 4)
    tags = np.repeat(np.arange(N_LABEL), np.tile([n + 5] + [1]*len(PROBES), 4))
    coords = np.repeat(np.arange(N_LABEL), np.tile([5] + [1]*len(PROBES), 4))
    hub = [slice(i * size, i * size + n + 5) for i in range(4)]
    basis = [slice(i * DIM, i * DIM + 5) for i in range(4)]
    for i in range(4):
        h, b = hub[i], basis[i]
        J[h, b] = X
        Q[h, h] = -3 * np.eye(n + 5)
        B[b, b] = -3 * np.eye(5)
        for j, sign in (((i+1) % 4, 1), ((i-1) % 4, -1)):
            M = np.tile(distribute(n, q), (n + 5, 1))
            rotation = K if sign == 1 else K.T
            turn = alpha if {i, j} == {3, 0} else 0.
            if not turn:
                rotation = (np.eye(n) + 3 * delta / n) / (1 + 3 * delta)
            M[:n, :n] = q[0] * rotation
            Q[h, hub[j]] = M
            B[b, basis[j]] = target_block(sign * turn)
        for k, (g, sign) in enumerate(PROBES):
            a, c = h.stop + k, b.stop + k
            missing = int(np.argmin(g))
            u = np.array([g[0] == 1, g[0] == 3], dtype=float)
            rate = np.r_[g, sign * u / 2] / 16
            p = np.r_[g / 4 - 5 * delta * (g != 0),
                      delta * (1 + 7 * np.eye(3)[missing])]
            Q[h, a] = X @ rate
            Q[a, h] = distribute(n, p, sign * u / 16)
            Q[a, a] = -1
            J[a, c] = 1
            B[b, c] = rate
            B[c, b] = np.r_[g / 4, sign * u / 16]
            B[c, c] = -1
    return Q, pi, B, J, tags, coords, delta


def binary(Q, pi, B, J, tags, coords):
    rates = np.where(np.arange(N_LABEL) % N_GROUP == 0, 3., 1.)
    d = 2. + np.arange(N_LABEL)
    speed = d / (2 * rates)
    color = (np.arange(N_LABEL) // N_GROUP + (rates == 1)) % 2

    def attach(G, labels):
        R = np.diag(d[labels] / 2)
        I = np.eye(len(G))
        return np.block([[speed[labels, None] * G - R, R], [I, -I]])

    mass = np.r_[pi / speed[tags], pi * rates[tags]]
    C = np.r_[color[tags], 1 - color[tags]]
    D = np.r_[color[coords], 1 - color[coords]]
    return (attach(Q, tags), mass / mass.sum(), attach(B, coords),
            np.kron(np.eye(2), J), C, D, mass.sum())


def cost(Q, pi):
    F = pi[:, None] * Q
    assert np.array_equal(F > 0, F.T > 0)
    a, b = np.nonzero(np.triu(F > 0, 1))
    x, y = F[a, b], F[b, a]
    return (x-y) @ np.log(x/y)


def check(Q, pi, B, J, tags, coords):
    assert np.all(pi > 0) and abs(pi.sum() - 1) < 1e-12
    assert np.all(Q[~np.eye(len(Q), dtype=bool)] >= 0)
    assert np.all((Q <= 0) | (tags[:, None] != tags[None, :]))
    assert np.all((J == 0) | (tags[:, None] == coords[None, :]))
    err = max(abs(Q.sum(axis=1)).max(), abs(pi @ Q).max(),
              abs(Q @ J - J @ B).max())
    assert err < 1e-11
    return err


if __name__ == "__main__":
    for n in (29, 70, 169):
        Q, pi, B, J, tags, coords, delta = base_chain(n)
        error = check(Q, pi, B, J, tags, coords)
        Q2, pi2, B2, J2, C, D, Z = binary(Q, pi, B, J, tags, coords)
        error = max(error, check(Q2, pi2, B2, J2, C, D))
        sigma = cost(Q2, pi2)
        assert abs(sigma * Z - cost(Q, pi)) < 1e-12
        print(f"n={n}, states={len(Q2)}, delta={delta:.9g}, "
              f"sigma={sigma:.9g}, n^3 sigma={n**3 * sigma:.7g}, "
              f"largest residual={error:.2g}")
