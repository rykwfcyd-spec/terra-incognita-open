"""Exact comparison of all word coefficients and stationary flows. Python 3.10+."""
from fractions import Fraction as R
from math import log, isclose
from collections import deque


def ring(n, forward, backward):
    return [[R({1: forward, n-1: backward, 0: -forward-backward}.get((j-i) % n, 0))
             for j in range(n)] for i in range(n)]


def product(a, b):
    states = [(i, j) for i in range(len(a)) for j in range(len(b))]
    return [[a[i][k]*(j == l) + b[j][l]*(i == k) for k, l in states]
            for i, j in states]


def frequencies(q, labels):
    assert all(sum(row) == 0 for row in q)
    assert all(sum(col) == 0 for col in zip(*q))  # uniform stationary law
    assert all(q[i][j] >= 0 for i in range(len(q)) for j in range(len(q)) if i != j)
    return {(c, d): sum(q[i][j] for i, x in enumerate(labels) if x == c
                        for j, y in enumerate(labels) if y == d)/len(q)
            for c in set(labels) for d in set(labels) if c != d}


def sigma(flux):
    return sum((u-flux[d, c])*log(u/flux[d, c])
               for (c, d), u in flux.items() if u and c < d)


def check_words(a, ca, b, cb):
    # Column spans rather than the left quotients used in the proof.
    na, nb = len(a), len(b)
    assert set(ca) == set(cb)
    todo = deque([[R(1)]*(na+nb)])
    pivot = {}
    while todo:
        v = todo.popleft()
        assert sum(v[:na])/na == sum(v[na:])/nb
        for i, row in pivot.items():
            v = [x-v[i]*y for x, y in zip(v, row)]
        i = next((i for i, x in enumerate(v) if x), None)
        if i is None:
            continue
        pivot[i] = [x/v[i] for x in v]
        for c in sorted(set(ca)):
            todo.append([x*(c == y) for x, y in zip(v, ca+cb)])
        todo.append([sum(x*y for x, y in zip(v[:na], row)) for row in a] +
                    [sum(x*y for x, y in zip(v[na:], row)) for row in b])
    return len(pivot)


def main():
    a = ring(4, 3, 1)
    b = product(a, ring(3, 2, 1))
    ca, cb = list(range(4)), [i//3 for i in range(12)]
    rank = check_words(a, ca, b, cb)
    assert rank == 4
    f = frequencies(a, ca)
    assert f == frequencies(b, cb)
    assert f[0, 2] == f[2, 0] == 0
    visible, lifted = sigma(f), sigma(frequencies(b, list(range(len(b)))))
    assert isclose(visible, 2*log(3)) and isclose(lifted-visible, log(2))
    # Aggregate all the labels after proving equality at the individual nodes.
    for i, row in enumerate(b):
        assert [sum(x for x, y in zip(row, cb) if y == c) for c in ca] == a[cb[i]]
    # A rational split of the bias 3 into two neighboring biases.
    for k in (1, 10, 100):
        t = [3-R(1, k), 3+R(1, k)]
        assert sum(t)/2 == 3
        # Original masses 1/4, each edge consumes (1/4)*(1/4) at each end.
        residual = [R(1, 4)]*4
        for c in ca:
            d = (c+1) % 4
            assert f[c, d] == 3*f[d, c]
            for i in (c, d):
                residual[i] -= R(1, 4)*f[d, c]
        assert residual == [R(1, 8)]*4
        charge = sum((u-1)*log(u) for u in t)/2
        assert 0 < charge-visible < 1/k**2
        print(f"1/k={1/k:g} split excess={charge-visible:.10f}")
    print(f"rank={rank} V={visible:.10f} lift={lifted:.10f} hidden={lifted-visible:.10f}")


if __name__ == "__main__":
    main()
