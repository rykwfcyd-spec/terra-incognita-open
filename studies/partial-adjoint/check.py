"""Maximum rank over GF(q^6), q=2,3. Direct graph, trace and polarity checks."""
from collections import Counter


def verify(q):
    N = q**6
    K = range(N)
    Q = q**3
    # x^6=x+1, coefficients packed in base q, constant first.
    digits = [tuple((x//q**i) % q for i in range(6)) for x in K]
    code = {d: x for x, d in enumerate(digits)}
    plus = [[code[tuple((i+j) % q for i, j in zip(a, b))] for b in digits] for a in digits]
    neg = [code[tuple(-t % q for t in a)] for a in digits]
    mul = []
    for a in digits:
        row = []
        for b in digits:
            z = [0]*11
            for i, x in enumerate(a):
                for j, y in enumerate(b):
                    z[i+j] += x*y
            for i in range(10, 5, -1):
                z[i-6] += z[i]
                z[i-5] += z[i]
            row.append(code[tuple(t % q for t in z[:6])])
        mul.append(row)
    inv = [0]+[mul[x].index(1) for x in range(1, N)]

    def power(x, k):
        y = 1
        for i in range(k):
            y = mul[x][y]
        return y

    def trace(x):
        z = 0
        for j in range(6):
            z = plus[z][x]
            x = power(x, q)
        return z

    tr = [trace(x) for x in K]
    assert set(tr) == set(range(q))
    a = q
    b = power(a, Q)
    assert b != a

    def graph(c):
        return [plus[mul[c][power(x, Q)]][power(plus[x][power(x, Q)], q)] for x in K]

    f, g = graph(a), graph(b)

    def counts(values, restrict):
        return Counter(mul[inv[x]][values[x]] for x in range(1, N)
                       if not restrict or tr[x] == 0)

    full = counts(f, False)
    cut = counts(f, True)
    other = counts(g, True)
    assert full == counts(g, False)
    assert len(full) == 2+(Q-1)*(q*q+q+1)
    assert full[neg[a]] == full[neg[b]] == Q-1
    assert len(full) % (q*q) != 1
    assert set(cut) == set(other) and len(cut) == 2+(Q-1)*(q+1)
    assert cut[neg[a]] == other[neg[b]] == Q-1
    assert cut[neg[b]] == other[neg[a]] == q*q-1

    # Solve trace orthogonality for each first coordinate, from its definition.
    basis = [q**i for i in range(6)]
    adj = []
    for x in K:
        allowed = [y for y in K if all(tr[mul[u][y]] == tr[mul[f[u]][x]] for u in basis)]
        assert len(allowed) == 1
        adj.append(allowed[0])
    for values in (f, adj):
        assert not any(all(g[mul[c][x]] == mul[c][values[x]] for x in basis)
                       for c in range(1, N))

    for e in (2, 3):
        M = [s for s in K if power(s, q**e) == s]
        assert len(M) == q**e
        def closed(values):
            return {x for x in K if all(values[mul[t][x]] == mul[t][values[x]] for t in M)}
        A, B = closed(f), closed(g)
        if e == 2:
            assert max(len(A), len(B)) < q**4
        else:
            assert len(A) == len(B) == Q
            assert {mul[inv[x]][f[x]] for x in A if x} == {neg[a]}
            assert {mul[inv[x]][g[x]] for x in B if x} == {neg[b]}
        print("q", q, "degree", e, "closed vectors", len(A), len(B))
    print("q", q, "a,b", a, b, "full", len(full), "nonzero fibers", dict(Counter(full.values())),
          "cut", len(cut), "different cut weights", sorted(x for x in cut if cut[x] != other[x]))


if __name__ == '__main__':
    verify(2)
    verify(3)
