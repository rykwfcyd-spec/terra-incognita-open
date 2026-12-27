"""Direct high-precision check of the two clouds in proofs/below-threshold.md.

Run using Python 3 and mpmath (tested with 1.3.0).  No sampling or fitting.
The simulation uses the actual rate matrix and the sum of edge entropies.
"""
from mpmath import mp

mp.dps = 70
r = mp.mpf(3) / 5
a, b = 1 - r, 1 + r


def distance(tau):
    L = tau - r
    gamma = (2 * mp.atanh(r) + mp.atanh(r / tau) - r / L) / r
    return r + (a * L * gamma / 2) ** 2 - (L / b) ** 2


critical = mp.findroot(distance, (2, 3))
L, U = critical - r, critical + r
gamma = (2 * mp.atanh(r) + mp.atanh(r / critical) - r / L) / r
alpha = L * a**2 * gamma / 2
m, kappa = L / b + alpha / a, U - alpha
D = r * (3 - m) * (m + 1) ** 3 / (6 * m)
K = kappa**2 / (2 * r)
k = (3 - mp.sqrt(9 - 12 * D / K)) / 2
end = 1 / (K * k * (2 - k))
start = -k * end / (1 - k)
C = K * k**2 * end**3 / 3


def atoms(n, scale=1):
    """Equal-probability cells. Use the centroid of each quantile interval."""
    def primitive(p):
        return start * p + (end - start) * k * p ** (1 / k)
    if n == 1:
        return [mp.mpf(0)]
    values = [primitive(mp.mpf(i) / n) for i in range(n + 1)]
    return [scale * n * (y - x) for x, y in zip(values, values[1:])]


def cost(v):
    n = len(v)
    local = mp.fsum(-x**2 + D * x**3 for x in v) / n
    edge = mp.fsum((v[i] - v[i - 1]) * mp.fsum(v[:i])**2 / (n * i)
                   for i in range(1, n))
    return local + K * edge


def entropy(p, q):
    assert p > 0 and q > 0
    return (p - q) * mp.log(p / q)


def example(left, right, delta, wleft=None, wright=None):
    tau = critical - delta
    eps = distance(tau)
    s0 = mp.atanh(r / tau)
    q = mp.tanh(s0 / 2)
    P = 1 / (1 - q**2)
    omega = mp.sqrt(tau**2 - r**2)
    lam, high = 1 + tau - omega, 1 + tau + omega
    s = [-s0 + eps * v for v in left] + [s0 - eps * v for v in reversed(right)]
    z = [mp.tanh(x / 2) for x in s]
    n, l, h = len(z), len(left), len(right)
    wleft = wleft or [mp.mpf(1) / l] * l
    wright = wright or [mp.mpf(1) / h] * h
    x0, x1 = mp.fdot(z[:l], wleft), mp.fdot(z[l:], wright[::-1])
    pi = ([P * x1 * w / (x1 - x0) for w in wleft] +
          [-P * x0 * w / (x1 - x0) for w in wright[::-1]])
    root = [mp.sqrt(x) for x in pi]
    kn = q**2 * P / mp.fsum(p * x**2 for p, x in zip(pi, z))
    conductance = [-2 * omega * mp.fsum(pi[j] * z[j] for j in range(i + 1))
                   / (z[i + 1] - z[i]) for i in range(n - 1)]
    assert min(conductance) > 0
    T = lam * mp.eye(n)
    for i, c in enumerate(conductance):
        T[i, i] += c / pi[i]
        T[i+1, i+1] += c / pi[i+1]
        T[i, i+1] = T[i+1, i] = -c / (root[i] * root[i+1])
    eig, vec = mp.eigsy(T)
    tol = mp.mpf('1e-48')
    assert abs(eig[0] - lam) + abs(eig[1] - high) < tol
    M = mp.matrix([u * (1 - x) for u, x in zip(root, z)])
    N = mp.matrix([u * (1 + kn * x) for u, x in zip(root, z)])
    target = mp.matrix([-kappa * (1 - q) * eps * u * v
                        for u, v in zip(root, left + right[::-1])])
    count = 0
    # Identify the two groups by concentration of each normalized eigenvector.
    for j in range(2, n):
        v = vec[:, j]
        weight = mp.fsum(v[i]**2 for i in range(l))
        if weight > mp.mpf('0.5'):
            N += v * (mp.fdot(v[:l], target[:l]) / eig[j])
            count += 1
        else:
            M += v * (mp.fdot(v[l:], target[l:]) / eig[j])
    assert count == l - 1
    assert min(M) > 0 and min(N) > 0
    m0, n0 = [M[i]/root[i] for i in range(n)], [N[i]/root[i] for i in range(n)]
    entry = [M[i] * x for i, x in enumerate(T * N)]
    exit_flow = [N[i] * x for i, x in enumerate(T * M)]
    forward = [c * n0[i] * m0[i+1] for i, c in enumerate(conductance)]
    backward = [c * n0[i+1] * m0[i] for i, c in enumerate(conductance)]
    balance = [p - q0 for p, q0 in zip(entry, exit_flow)]
    for i, (p, q0) in enumerate(zip(forward, backward)):
        balance[i] -= p - q0
        balance[i + 1] += p - q0
    assert max(map(abs, balance)) < tol
    assert abs(mp.fsum(entry) - 1) + abs(mp.fsum(exit_flow) - 1) < tol
    assert abs(mp.fdot(M, N) - 1) < tol
    # The full sequence of residues, including both families of hidden modes.
    expected = [P, -P*q**2] + [mp.mpf(0)] * (n - 2)
    for j in range(n):
        assert abs(mp.fdot(M, vec[:, j])*mp.fdot(N, vec[:, j])-expected[j]) < tol
    e0 = 4*r*mp.atanh(r) + 2*r*s0
    e = mp.fsum(entropy(p, q0) for p, q0 in
                zip(entry + forward, exit_flow + backward))
    return (e0 - e) / eps**3


if __name__ == "__main__":
    print("critical tau", mp.nstr(critical, 18), "C", mp.nstr(C, 15))
    for size in (2, 4, 8):
        x = atoms(size)
        for y in (atoms(1), atoms(size, mp.mpf("1.013"))):
            predicted = -(cost(x) + cost(y)) / 2
            actual = [example(x, y, mp.mpf(10)**(-j)) for j in (4, 8, 12)]
            print("sizes", size, len(y), "finite prediction", mp.nstr(predicted, 14),
                  "direct", *(mp.nstr(v, 14) for v in actual))
            assert abs(actual[-1] - predicted) < mp.mpf('1e-9')
    print("single-cloud limits with equal quantile cells")
    for size in (32, 128, 512):
        print(size, mp.nstr(-cost(atoms(size)), 12))
