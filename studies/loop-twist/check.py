"""Check both theorems on small covers. Probabilities are exact fractions."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, cos, pi


def mul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


def add(a, b):
    if len(a) < len(b):
        a, b = b, a
    return [x + (b[i] if i < len(b) else 0) for i, x in enumerate(a)]


def power(a, n):
    r = [1]
    for _ in range(n):
        r = mul(r, a)
    return r


def path(length, w):
    """A path with fixed states at both ends, as a polynomial in t = z - 1. w = weights of (working, failed)."""
    edge = [[[1], [1]], [[1], [1, 1]]]
    m = edge
    for _ in range(length - 1):
        m = [[add(mul([w[0]], mul(m[i][0], edge[0][j])),
                  mul([w[1]], mul(m[i][1], edge[1][j]))) for j in (0, 1)] for i in (0, 1)]
    return m


def moments(n, length, shifts, w):
    """Loops with the given shifts joined at one vertex, n-fold cover. Entry j is E[C(X, j)], X = number of failed edges."""
    m = path(length, w)
    links = [(x, (x + s) % n) for s in shifts for x in range(n)]
    classes = {}
    for state in range(1 << n):
        c = [0, 0, 0]
        for u, v in links:
            c[(state >> u & 1) + (state >> v & 1)] += 1
        key = (*c, bin(state).count("1"))
        classes[key] = classes.get(key, 0) + 1
    pw = [[power(q, i) for i in range(len(links) + 1)] for q in (m[0][0], m[0][1], m[1][1])]
    total = [0]
    for (a, b, c, ones), count in classes.items():
        k = count * w[0] ** (n - ones) * w[1] ** ones
        total = add(total, [k * x for x in mul(mul(pw[0][a], pw[1][b]), pw[2][c])])
    vertices = n * (1 + len(shifts) * (length - 1))
    return [F(x, sum(w) ** vertices) for x in total]


def tv(ma, mb, edges, k):
    """Total variation distance of the number of failures among k random edges."""
    d = [(ma[j] - mb[j]) * F(comb(k, j), comb(edges, j)) for j in range(k + 1)]
    return sum(abs(sum(d[j] * comb(j, i) * (-1) ** (j - i) for j in range(i, k + 1)))
               for i in range(k + 1)) / 2


def cover(n, length, shifts):
    """Neighbours in the cover. A vertex is (vertex of the base, phase)."""
    adj = {}
    def link(u, v):
        adj.setdefault(u, set()).add(v)
        adj.setdefault(v, set()).add(u)
    for r, s in enumerate(shifts):
        for x in range(n):
            walk = [("o", x)] + [((r, i), x) for i in range(1, length)] + [("o", (x + s) % n)]
            for u, v in zip(walk, walk[1:]):
                link(u, v)
    return adj


def twisted_cycles(n, length, shifts, size):
    """Number of simple cycles of the given size that go round a loop of the base on balance."""
    adj = cover(n, length, shifts)
    order = {v: i for i, v in enumerate(adj)}
    crossing = {}
    for r in range(len(shifts)):
        a, b = "o", (r, 1)
        for x in range(n):
            crossing[(a, x), (b, x)] = (r, 1)
            crossing[(b, x), (a, x)] = (r, -1)
    found = 0
    for start in adj:
        stack = [(start, (start,), (0,) * len(shifts))]
        while stack:
            v, seen, turn = stack.pop()
            for u in adj[v]:
                t = turn
                if (v, u) in crossing:
                    r, e = crossing[v, u]
                    t = t[:r] + (t[r] + e,) + t[r + 1:]
                if u == start and len(seen) == size and any(t):
                    found += 1
                elif len(seen) < size and u not in seen and order[u] > order[start]:
                    stack.append((u, seen + (u,), t))
    return found // 2


def brute_tv(ga, gb, k):
    """The same distance from a list of all failures and all choices of k edges, for p = 1/2."""
    def law(adj):
        vs = list(adj)
        es = [(vs.index(u), vs.index(v)) for u in adj for v in adj[u] if vs.index(u) < vs.index(v)]
        h = [0] * (k + 1)
        for sub in combinations(es, k):
            for s in range(1 << len(vs)):
                h[sum(s >> u & s >> v & 1 for u, v in sub)] += 1
        return [F(x, sum(h)) for x in h]
    return sum(abs(a - b) for a, b in zip(law(ga), law(gb))) / 2


def shortest(n, s):
    return min(abs(a) + abs(b) for a in range(-n, n + 1) for b in range(-n, n + 1)
               if (a or b) and (a + b * s) % n == 0)


def record_check(n, length, shifts):
    """Detailed balance, and the probability of seeing mark +, j rounds of the first loop, mark +. Returns the number of states."""
    adj = cover(n, length, shifts)
    flow = {(u, v): 1 / n for u in adj for v in adj[u]}
    for x in range(n):
        for sign in (1, -1):
            f = (1 + sign * cos(2 * pi * x / n)) / (2 * n)
            flow[("o", x), ("M", sign)] = flow[("M", sign), ("o", x)] = f
    mass = {}
    for (u, _), f in flow.items():
        mass[u] = mass.get(u, 0) + f
    assert max(abs(flow[u, v] - flow[v, u]) for u, v in flow) < 1e-15
    word = ["o"] + [(0, i) for i in range(1, length)]
    vec = {("o", x): flow[("M", 1), ("o", x)] for x in range(n)}
    seq, gamma = [], 1.0
    for v in word:
        gamma *= (1 / n) / mass[v, 0]
    for j in range(2 * n + 1):
        seq.append(sum(p * flow[u, ("M", 1)] / mass[u] for u, p in vec.items()) / gamma ** j)
        for target in word[1:] + ["o"]:
            new = {}
            for u, p in vec.items():
                for v in adj[u]:
                    if v[0] == target:
                        new[v] = new.get(v, 0) + p * flow[u, v] / mass[u]
            vec = new
    want = [seq[0] / 1.5 * (1 + cos(2 * pi * j / n) / 2) for j in range(2 * n + 1)]
    assert max(abs(a - b) for a, b in zip(seq, want)) < 1e-12
    return len(mass)


def sampling():
    a, b = moments(4, 3, (2,), (1, 1)), moments(4, 3, (1,), (1, 1))
    assert all(tv(a, b, 12, k) == brute_tv(cover(4, 3, (2,)), cover(4, 3, (1,)), k) for k in range(1, 7))
    print('12 edges: the formula agrees with a list of all failures and choices')
    a, b = moments(12, 3, (3,), (1, 1)), moments(12, 3, (2,), (1, 1))
    print('one loop of length 3, N = 12, shifts of order 4 and 6: first difference at', next(k for k in range(1, 37) if tv(a, b, 36, k)), 'edges')
    n, length, edges = 13, 3, 78
    for w in ((1, 1), (2, 1)):
        p = F(w[1], sum(w))
        data = {s: moments(n, length, (1, s), w) for s in (1, 2, 3, 4, 5)}
        for s, r in ((1, 2), (2, 3), (3, 5), (1, 5), (3, 4)):
            k = next((k for k in range(1, edges + 1) if tv(data[s], data[r], edges, k)), None)
            if (s, r) == (3, 4):
                assert k is None
                print(f'two loops, N = 13, p = {p}, s = 3 and 4: equal even when all 78 edges are seen')
                continue
            c, d = (twisted_cycles(n, length, (1, q), k) for q in (s, r))
            assert k == 3 * min(shortest(n, s), shortest(n, r))
            assert tv(data[s], data[r], edges, k) == F(abs(c - d), 2 * comb(edges, k)) * (2 * p * (1 - p)) ** k
            print(f'two loops, N = 13, p = {p}, s = {s} and {r}: first difference at {k} edges, shortest loops {c} and {d}, distance as stated')


def two_loops():
    for j in range(1, 9):
        n = 2 * j * j + 2 * j + 1
        best = max(shortest(n, s) for s in range(n))
        assert best == 2 * j + 1
        print(f'two loops of length 3, N = {n}: largest shortest relation {3 * best}, hidden states {5 * n + 2}')


def record():
    assert record_check(13, 3, (1, 5)) == 5 * 13 + 2 and record_check(7, 4, (1,)) == 4 * 7 + 2
    print('record: detailed balance and the probabilities of repeated rounds agree with the text')


if __name__ == '__main__':
    sampling()
    two_loops()
    record()
