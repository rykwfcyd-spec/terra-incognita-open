"""Binary equilibrium examples with a fixed static rank and unbounded state cost."""
import numpy as np


def model(n):
    if n < 3:
        raise ValueError("Need at least three phases")
    angle = np.arange(n) * (2 * np.pi / n)
    a0, a1, b0, b1 = np.arange(4 * n).reshape(4, n)
    weights = np.zeros((4 * n + 2, 4 * n + 2))
    for source, dest in [(a0, b0), (b0, a1), (a1, b1), (b1, np.roll(a0, -1))]:
        weights[source, dest] = 1
    weights[a1, -2] = 1 + np.cos(angle) / 2
    weights[a1, -1] = 1 - np.cos(angle) / 2
    weights = weights + weights.T
    rates = np.r_[np.repeat([1, 2, 1, 2], n), 3, 4]
    mass = weights.sum(axis=1) / rates
    Q = weights / mass[:, None] - np.diag(rates)
    V = np.zeros((len(Q), 14))
    V[:-2, :-2] = np.kron(np.eye(4), np.column_stack((np.ones(n), np.cos(angle), np.sin(angle))))
    V[-2:, -2:] = np.eye(2)
    return Q, mass / mass.sum(), V


def cyclic_dimension(Q, a, V):
    # Check invariance before restricting. Repeatedly normalizing tiny residuals
    # in the full space would promote roundoff outside V to spurious modes.
    U, _ = np.linalg.qr(V)
    reduced = U.T @ (Q @ U)
    mask = U.T @ (a[:, None] * U)
    basis = U.T @ (np.ones((len(Q), 1)) / np.sqrt(len(Q)))
    assert np.allclose(U @ reduced, Q @ U) and np.allclose(U @ mask, a[:, None] * U)
    assert np.allclose(U @ basis, 1 / np.sqrt(len(Q)))
    while True:
        images = np.column_stack((basis, reduced @ basis, mask @ basis))
        u, s, _ = np.linalg.svd(images, full_matrices=False)
        rank = np.count_nonzero(s > 1e-10)
        if rank == basis.shape[1]:
            return rank
        basis = u[:, :rank]


def check(n):
    if n % 3:
        raise ValueError("Three equally spaced phases require a multiple of three")
    Q, pi, V = model(n)
    split = 2 * n
    flux = pi[:, None] * Q
    assert np.allclose(flux, flux.T) and np.allclose(Q.sum(axis=1), 0)
    rank = cyclic_dimension(Q, np.arange(len(Q)) < split, V)
    assert rank == 14

    three = np.zeros_like(pi)
    three[:-2:n//3] = pi[:-2:n//3] * (n / 3)
    three[-2:] = pi[-2:]
    gap = np.max(np.abs(V.T @ ((pi - three)[:, None] * V)))
    assert np.count_nonzero(three) == 14 and gap < 1e-12

    C, D = Q[:split, split:], Q[split:, :split]
    # The two slow projections select the first n entries in each label.
    T = C[:n, :n] @ D[:n, :] @ C @ D[:, :n]
    expected = (2 * np.eye(n) + np.roll(np.eye(n), 1, axis=1)) / 8
    assert np.allclose(T, expected)
    z = np.exp(2j * np.pi * np.arange(n) / n)
    lam = np.vdot(z, T @ z) / n
    rho = T.sum(axis=1).max()
    assert np.allclose(T @ z, lam * z)
    angle_order = np.pi / np.arctan2(rho - lam.real, abs(lam.imag))
    assert np.isclose(angle_order, n)
    print(f"n={n}, rank={rank}, Gram error={gap:.2g}, sector={angle_order:.8g}, "
          f"states in [{2*n+8}, {len(Q)}]")


if __name__ == "__main__":
    for size in (3, 12, 60, 300):
        check(size)
