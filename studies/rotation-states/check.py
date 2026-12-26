"""Finite checks for the eight-layer rotation record. NumPy only.

The lower bounds and the statements "no finite model" and "no countable
equilibrium model" are proved in proofs/, not checked here.
"""
import numpy as np

EXIT = np.array([4, 4, 8, 8, 4, 4, 5, 5.])
EDGE = np.array([1, 2, 1, 2, 1, 1, 1, 1.])
ALPHA = np.sqrt(2) - 1
TAU = 2 * np.pi


def turn(angle):
    """f(x) -> f(x + angle) on the orthonormal functions 1, sqrt2 cos, sqrt2 sin."""
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[1, 0, 0], [0, c, s], [0, -s, c]])


def operator(shift, kernel, seam=7):
    size = len(shift)
    H = np.diag(np.repeat(-EXIT, size))
    H[2*size:3*size, 2*size:3*size] += kernel
    for i in range(8):
        j = (i + 1) % 8
        a, b = slice(i*size, (i+1)*size), slice(j*size, (j+1)*size)
        block = EDGE[i] * (shift if i == seam else np.eye(size))
        H[a, b] += block
        H[b, a] += block.T
    return H


V = np.array([1, 0.5 / np.sqrt(2), 0])
P3 = np.outer(V, V) / (9/8)


class Law:
    """Probabilities as <h, E exp(t(H-lam)) E ... h> for a symmetric H."""

    def __init__(self, H):
        self.H, self.layer = H, np.repeat(np.arange(8), len(H) // 8)
        self.e, self.U = np.linalg.eigh(H)
        self.lam, h = self.e[-1], self.U[:, -1]
        self.h = h * np.sign(h[0])

    def vector(self, word):
        v = self.h * (self.layer % 2 == word[0][0])
        for label, t in word[1:]:
            v = self.U @ (np.exp(t * (self.e - self.lam)) * (self.U.T @ v))
            v = v * (self.layer % 2 == label)
        return v

    def prob(self, word):
        return self.h @ self.vector(word)


def circle(n, p):
    x = TAU * np.arange(n) / n
    w = 1 + np.cos(x) / 2
    return operator(np.roll(np.eye(n), p, axis=1), np.outer(w, w) / n / (9/8))


def words(rng, count, length, time):
    return [[(int(rng.integers(2)), time(rng)) for _ in range(rng.integers(1, length + 1))]
            for _ in range(count)]


def disjoint_cuts(H, n, p):
    """The eight loop products are rotations, and one order of each pair vanishes."""
    layer = np.repeat(np.arange(8), n)
    cross = np.where((layer[:, None] - layer) % 2, H, 0)
    R = np.roll(np.eye(n), p, axis=1)
    done = []
    for start in range(8):
        way = -1 if start in (6, 7) else 1
        T = np.eye(8 * n)
        for step in range(9):
            i = (start + way * step) % 8
            T = T * (layer == i if i in (0, 1, 4, 5) else layer % 2 == i % 2)
            if step < 8:
                T = T @ cross
        T /= EDGE.prod()
        own = layer == start
        assert np.allclose(T[np.ix_(own, own)], R if way == 1 else R.T)
        assert all(not np.any(T @ S) or not np.any(S @ T) for S in done)
        done.append(T)


def finite():
    print("1. angle p/n of a turn: rank and an equilibrium model with 8n states")
    rng = np.random.default_rng(3)
    ws = words(rng, 2500, 14, lambda r: r.exponential(r.choice([.05, .3, 1.5])))
    for n, p in [(5, 2), (8, 3), (7, 1)]:
        big, small = Law(circle(n, p)), Law(operator(turn(TAU * p / n), P3))
        assert big.h.min() > 0
        Q = (big.H - big.lam * np.eye(8*n)) * big.h / big.h[:, None]
        flow = big.h[:, None]**2 * Q
        assert np.allclose(Q.sum(1), 0) and np.allclose(flow, flow.T)
        X = np.array([big.vector(w) for w in ws])
        s = np.linalg.svd(X / np.linalg.norm(X, axis=1)[:, None], compute_uv=False)
        gap = max(abs(big.prob(w) - small.prob(w)) for w in ws[:400])
        assert s[23] > 1e6 * s[24] and gap < 1e-11
        disjoint_cuts(big.H, n, p)
        print(f"   {p}/{n}: states {8*n}, singular values 24/25: {s[23]:.1e} / {s[24]:.1e}, "
              f"largest probability gap {gap:.0e}")


def countable(eta, K):
    """The driven model on phases (j, k), cut off at |k| = K."""
    law = Law(operator(turn(TAU * ALPHA), P3))
    k = np.tile(np.arange(-K, K + 1), 3)
    n = len(k)
    x = TAU * np.repeat(np.arange(3), 2*K + 1) / 3 + k * TAU * ALPHA
    B = np.array([np.ones(n), np.sqrt(2) * np.cos(x), np.sqrt(2) * np.sin(x)])
    h = (law.h.reshape(8, 3) @ B).ravel()
    assert h.min() > 0
    u = np.exp(-eta * abs(k))
    u /= u.sum()
    w = 1 + np.cos(x) / 2
    Q = np.zeros((8*n, 8*n))
    for i in range(8):
        s = np.arange(n) if i < 7 else np.flatnonzero(k < K)
        a, b = i*n + s, ((i+1) % 8)*n + s + (i == 7)
        Q[a, b], Q[b, a] = EDGE[i] * h[b] / h[a], EDGE[i] * h[a] / h[b]
    r = slice(2*n, 3*n)
    Q[r, r] += np.outer(w / h[r], w * h[r] * u) / (9/8)
    Q[np.diag_indices(8*n)] = 0
    Q[np.diag_indices(8*n)] = -Q.sum(1)
    A = Q.T.copy()
    A[-1] = 1
    b = np.zeros(8*n)
    b[-1] = 1
    pi = np.linalg.solve(A, b)
    pi = np.maximum(pi, 0)

    def evolve(y, t, rate=16.):
        z = y * np.exp(-rate * t)
        out = z.copy()
        for i in range(1, 400):
            z = (z + Q @ z / rate) * (rate * t / i)
            out += z
            if i > rate * t and abs(z).max() < 1e-16:
                return out
        raise AssertionError("series did not converge")

    label, gap = np.repeat(np.arange(8) % 2, n), 0
    for word in words(np.random.default_rng(5), 12, 6, lambda g: g.exponential(.5)):
        y = 1. * (label == word[0][0])
        for l, t in word[1:]:
            y = evolve(y, t) * (label == l)
        gap = max(gap, abs(pi @ y - law.prob(word)))
    F = pi[:, None] * Q
    F[np.diag_indices(8*n)] = 0
    ok = (F > 1e-200) & (F.T > 1e-200)
    sigma = ((F - F.T)[ok] * np.log(F[ok] / F.T[ok])).sum() / 2
    bound = (EXIT + law.lam).max() * eta**2 / 2
    mean = pi @ np.tile(abs(k), 8)
    q = pi[pi > 0]
    entropy = -(q * np.log(q)).sum()
    ceiling = np.log(24) + np.log(np.exp(-eta * abs(np.arange(-K, K+1))).sum()) + eta * mean
    assert gap < 1e-7 and 0 < sigma <= bound and entropy <= ceiling
    print(f"   eta {eta}: probability gap {gap:.0e}, dissipation {sigma:.5f} (bound {bound:.4f}), "
          f"state entropy {entropy:.3f}")
    return sigma, entropy


def sampled(t, m):
    """Equation (1) of proofs/rotation-sampling.md, summed as a power series."""
    k = int(m * ALPHA)
    f = m * ALPHA - k
    I = np.eye(m)
    shift = (1-f) * np.roll(I, k, 1) + f * np.roll(I, k + 1, 1)
    coarse = (1-f) * turn(TAU * k / m) + f * turn(TAU * (k+1) / m)
    a = operator(turn(TAU * ALPHA), P3, seam=2)
    b = operator(coarse, 0 * P3, seam=2)
    law = Law(a)
    a, b = a + 8 * np.eye(24), b + 8 * np.eye(24)
    H0 = operator(shift, 0 * I, seam=2) + 8 * np.eye(8*m)
    x = TAU * np.arange(m) / m
    J = np.kron(np.eye(8), np.column_stack([np.ones(m), np.sqrt(2) * np.cos(x),
                                            np.sqrt(2) * np.sin(x)]) / np.sqrt(m))
    Un, bn, dn = np.eye(8*m), np.eye(24), np.zeros((24, 24))
    U, C, c = Un.copy(), dn.copy(), 1.
    for l in range(1, 60):
        dn = a @ dn + (a - b) @ bn
        bn, Un, c = b @ bn, H0 @ Un, c * t / l
        U += c * Un
        C += c * dn
    M = (U + J @ C @ J.T) * np.exp(-(8 + law.lam) * t)
    return M, J @ law.h


def sampling():
    print("3. angle sqrt2-1, read every t: phases per layer in the equilibrium model built here")
    t, m = .2, 40
    M, g = sampled(t, m)
    P = M * g / g[:, None]
    flow = g[:, None]**2 * P
    assert P.min() >= 0 and np.allclose(P.sum(1), 1) and np.allclose(flow, flow.T)
    law, label, gap = Law(operator(turn(TAU * ALPHA), P3)), np.repeat(np.arange(8) % 2, m), 0
    for word in words(np.random.default_rng(2), 200, 8, lambda r: int(r.integers(1, 9))):
        y = 1. * (label == word[0][0])
        for l, s in word[1:]:
            for _ in range(s):
                y = P @ y
            y = y * (label == l)
        gap = max(gap, abs(g**2 @ y - law.prob([(l, s * t) for l, s in word])))
    assert gap < 1e-11
    print(f"   t {t}, {m} phases: probability gap {gap:.0e}")
    for t in (1, .3, .1, .03, .01, .003):
        m = next(m for m in range(3, 140) if sampled(t, m)[0].min() >= 0)
        assert 5 < m * t**(1/3) < 14
        print(f"   t {t}: {m} phases, {8*m} states, phases * t^(1/3) = {m * t**(1/3):.2f}")


def twelve_layers():
    """A longer ring in which one round is reproduced up to order t, without a logarithm (proofs/rotation-log-free.md)."""
    print("4. twelve layers read at interval t: loss of the loop operation divided by t")
    H = np.diag(np.repeat(-np.array([4, 5, 8, 12, 4, 10, 9, 4, 10, 7, 11, 6.]), 3))
    H[24:27, 24:27] += P3
    for i in range(12):
        j = (i + 1) % 12
        block = (2 if i == 3 else 1) * turn(TAU * ALPHA if i == 11 else 0)
        H[3*i:3*i+3, 3*j:3*j+3] += block
        H[3*j:3*j+3, 3*i:3*i+3] += block.T
    e, U = np.linalg.eigh(H)
    assert np.all(U[::3, -1] * np.sign(U[0, -1]) > 0)
    layer = np.repeat(np.arange(12), 3)
    same = (layer[:, None] - layer) % 2 == 0
    even, power = np.diag(layer % 2 == 0).astype(float), np.linalg.matrix_power
    target = np.zeros((36, 36))
    target[:3, :3] = turn(TAU * ALPHA)
    out = []
    for t in (.01, .003, .001, .0003):
        B = (U * np.exp(t * e)) @ U.T
        W, F = B * same, B * ~same / t
        K = power(W * np.exp(4 * t), int(np.ceil(4 * np.log(1 / t) / t)))
        D = []
        for i, s in ((0, 1), (4, 0)):
            X = even @ K @ F @ power(W, round(s / t)) @ F @ even @ K
            Y = power(X / X[3*i, 3*i], int(np.ceil(8 * np.log(1 / t))))
            D.append(Y / Y[3*i, 3*i])
        T = D[0] @ power(F, 4) @ D[1] @ power(F, 3) @ (np.eye(36) - even) @ K @ power(F, 5) @ D[0]
        T /= T[0, 0]
        z = np.linalg.eigvals(T)
        z = min(z / max(abs(z)), key=lambda x: abs(x - np.exp(1j * TAU * ALPHA)))
        out.append((np.linalg.norm(T - target) / t, (1 - abs(z)) / t, abs(np.angle(z * np.exp(-1j * TAU * ALPHA))) / t))
        print(f"   t = {t}: error {out[-1][0]:.2f} t, loss of size {out[-1][1]:.2f} t, error of angle {out[-1][2]:.2f} t")
    assert all(np.diff([x[k] for x in out]).max() < 0 for k in range(3))


if __name__ == "__main__":
    finite()
    print("2. angle sqrt2-1, all times: countable models that are driven")
    runs = [countable(eta, K) for eta, K in [(1, 25), (.5, 45), (.25, 80)]]
    assert all(a[0] > b[0] and a[1] < b[1] for a, b in zip(runs, runs[1:]))
    sampling()
    twelve_layers()
