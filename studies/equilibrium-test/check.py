"""Checks for the equilibrium test. Needs numpy and scipy."""
import itertools
import math

import numpy as np
from scipy.linalg import expm
from scipy.optimize import linprog


def tree_bound():
    """Balanced colouring of the 4-regular tree: each vertex has two neighbours of each colour."""
    d, R = 4, 2
    # Ball of radius 2 around o: root, 4 neighbours, 3 further vertices behind each.
    path, total = {}, 0.
    machine = np.zeros((2, 2))
    for root in (0, 1):
        near = [c for c in itertools.product((0, 1), repeat=d) if sum(c) == d // 2]
        for c in near:
            weight = .5 / len(near)
            machine[root, c[0]] += weight
            # Colours behind the first neighbour, given that one of its neighbours is the root.
            far = [e for e in itertools.product((0, 1), repeat=d - 1) if sum(e) + root == d // 2]
            for e in far:
                path[root, e[0]] = path.get((root, e[0]), 0) + weight / len(far)
                total += weight / len(far)
    assert abs(total - 1) < 1e-12 and np.allclose(machine, machine.T)
    step = machine / machine.sum(1, keepdims=True)
    agree = path[0, 0] + path[1, 1]
    rebuilt = .5 * np.trace(step @ step)
    distance = .5 * sum(abs(path[i, j] - .5 * (step @ step)[i, j]) for i in (0, 1) for j in (0, 1))
    bound = 1 - (1 - 1 / d) ** (R - 1)
    assert abs(agree - 1 / 3) < 1e-12 and abs(rebuilt - .5) < 1e-12 and distance <= bound
    print(f"tree d=4: two steps apart agree {agree:.6f}, rebuilt machine {rebuilt:.6f}, distance {distance:.6f} <= {bound:.6f}")
    x = np.linspace(0, 1, 200001)
    for K in range(1, 200):
        assert (np.exp(-K * x) - (1 - x) ** K).max() <= 2 / K
    z = np.linspace(0, .999999, 200001)[1:]
    left = ((1 + z) * np.log1p(z) + (1 - z) * np.log1p(-z)) / 2
    assert (left <= z * np.arctanh(z) / 2 + 1e-15).all()
    print("semigroup and path-entropy inequalities hold on the grid")


def waste():
    """Rings of 2m states, letters A then B, read at two times half a turn apart."""
    for m in (4, 8, 12, 20):
        n, f, b = 2 * m, 1., .02
        Q = np.zeros((n, n))
        for i in range(n):
            Q[i, (i + 1) % n], Q[i, (i - 1) % n] = f, b
        Q -= np.diag(Q.sum(1))
        T = m / (f - b)
        P = expm(T * Q)
        letter = np.arange(n) < m
        differ = P[np.ix_(letter, ~letter)].sum() / n + P[np.ix_(~letter, letter)].sum() / n
        K, L = 2000, 1
        d = K * K + 1
        # In equilibrium two readings differ with probability at most 1/2; add the error of the programme.
        most = .5 + 1 - (1 - 1 / d) ** (2 * K * L - 1) + 2 * L * math.sqrt(2) / K
        rho = differ - most
        sigma = (f - b) * math.log(f / b)
        assert rho > 0 and sigma >= 8 * rho ** 2 / T
        print(f"ring {n} states: readings differ {differ:.4f}, bound {8 * rho ** 2 / T:.5f}, dissipation {sigma:.4f}")


def tension(rng, n=5):
    """Recover an equilibrium machine from H and its prediction points."""
    C = np.triu(rng.exponential(size=(n, n)), 1)
    C += C.T
    p = rng.dirichlet(np.full(n, 4.))
    Q = C / p[:, None]
    Q -= np.diag(Q.sum(1))
    root = np.sqrt(p)
    H = root[:, None] * Q / root
    basis = np.linalg.qr(rng.normal(size=(n, n)))[0]
    H, h = basis.T @ (H + H.T) / 2 @ basis, basis.T @ root
    x = basis / root[:, None]          # one prediction point per hidden state
    assert np.allclose((x * p[:, None]).T @ x, np.eye(n)) and np.allclose(x @ h, 1)
    pairs = list(itertools.combinations(range(n), 2))
    A = np.zeros((n * n, len(pairs)))
    for k, (i, j) in enumerate(pairs):
        A[i * n:(i + 1) * n, k] = x[j] - x[i]
        A[j * n:(j + 1) * n, k] = x[i] - x[j]
    found = linprog(np.zeros(len(pairs)), A_eq=A, b_eq=(p[:, None] * (x @ H)).ravel(), method="highs")
    assert found.status == 0 and found.x.min() >= 0
    S = np.zeros((n, n))
    for (i, j), c in zip(pairs, found.x):
        S[i, j], S[j, i] = c / p[i], c / p[j]
    S -= np.diag(S.sum(1))
    letters = np.arange(n) < 2
    E = [basis.T @ np.diag(letters == v).astype(float) @ basis for v in (True, False)]
    worst = 0
    for word in itertools.product((0, 1), repeat=4):
        v, w = E[word[0]] @ h, p * (letters == (word[0] == 0))
        for c, t in zip(word[1:], (.1, .3, .7)):
            v, w = E[c] @ expm(t * H) @ v, (w @ expm(t * S)) * (letters == (c == 0))
        worst = max(worst, abs(h @ v - w.sum()))
    # A monotone field cannot do work against an equilibrium machine.
    G = rng.normal(size=(n, n))
    F = lambda y: G.T @ (G @ y) ** 3
    assert sum(p[i] * F(x[i]) @ H @ x[i] for i in range(n)) <= 1e-12
    return worst


if __name__ == "__main__":
    tree_bound()
    waste()
    rng = np.random.default_rng(0)
    worst = max(tension(rng) for _ in range(50))
    assert worst < 1e-8
    print(f"50 random equilibrium machines recovered from their springs, largest error {worst:.1e}")
    print("OK")
