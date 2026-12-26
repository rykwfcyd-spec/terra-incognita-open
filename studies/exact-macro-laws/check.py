"""Search small rules for exact macroscopic laws, and build the rules used in the proofs. Integer arithmetic modulo a prime below 2^31."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
import numpy as np

P = 2147483629


def rref(M):
    M, r, piv = M % P, 0, []
    for c in range(M.shape[1]):
        if r == len(M):
            break
        k = np.flatnonzero(M[r:, c])
        if not len(k):
            continue
        M[[r, r + k[0]]] = M[[r + k[0], r]]
        M[r, c:] = M[r, c:] * pow(int(M[r, c]), P - 2, P) % P
        i = np.flatnonzero(M[:, c])
        i = i[i != r]
        M[i, c:] = (M[i, c:] - M[i, c, None] * M[r, c:]) % P
        piv.append(c)
        r += 1
    return M[:r], piv


def left_null(M):
    n = len(M)
    R, piv = rref(M.T.copy())
    free = sorted(set(range(n)) - set(piv))
    out = np.zeros((len(free), n), np.int64)
    out[range(len(free)), free] = 1
    if free:
        out[:, piv] = -R[:, free].T % P
    return out


def mul(A, B):
    return ((A >> 16) @ B % P * 65536 + (A & 0xFFFF) @ B) % P


def closed(T, E):
    """T[i]: quantity i one step later, E[i]: quantity i itself, in a common basis. Largest closed family B and its matrix A."""
    B = np.eye(len(T), dtype=np.int64)
    while len(B):
        BT, BE = mul(B, T), mul(B, E)
        c, _ = rref(left_null(np.vstack([BT, BE]))[:, :len(B)])
        if len(c) == len(B):
            R, piv = rref(np.hstack([BE.T, BT.T]))
            assert piv == list(range(len(B)))
            return B, R[:len(B), len(B):].T % P
        B = mul(c, B)
    return B, np.zeros((0, 0), np.int64)


def transient_period(A, pmax=200):
    """Least m and p with A^(m+p) = A^m, where m is at most the size of A."""
    k = len(A)
    w = [np.eye(k, dtype=np.int64)]
    for _ in range(k + pmax):
        w.append(mul(A, w[-1]))
    p = next(p for p in range(1, pmax) if np.array_equal(w[k + p], w[k]))
    return next(m for m in range(k + 1) if np.array_equal(w[m + p], w[m])), p


# ---- two states, three neighbours ----
def times(p, q):
    out = defaultdict(int)
    for a, x in p.items():
        for b, y in q.items():
            out[a | b] += x * y
    return {k: v for k, v in out.items() if v}


def elementary(rule, w):
    """Pattern counts of width w: which combinations have a next value fixed by the present ones?"""
    val = [rule >> (4 * (b & 1) + 2 * (b >> 1 & 1) + (b >> 2 & 1)) & 1 for b in range(8)]
    phi = {a: s for a in range(8) if (s := sum((-1) ** (a ^ b).bit_count() * val[b] for b in range(8) if b & a == b))}
    small, big = ([0] + list(range(1, 2 ** v, 2)) for v in (w, w + 2))
    at = {m: i for i, m in enumerate(big)}
    T, E = np.zeros((2, len(small), len(big)), np.int64)
    for i, a in enumerate(small):
        E[i, at[a]] = 1
        poly = {0: 1}
        for j in range(w):
            if a >> j & 1:
                poly = times(poly, {m << j: v for m, v in phi.items()})
        for m, v in poly.items():
            T[i, at[m // (m & -m) if m else 0]] += v
    return closed(T, E)[1]


def classes():
    seen = set()
    for r in range(256):
        b = [r >> i & 1 for i in range(8)]
        m = [b[(i & 1) << 2 | i & 2 | i >> 2] for i in range(8)]
        seen.add(min(sum(v << i for i, v in enumerate(x)) for x in (b, m, [1 - v for v in b[::-1]], [1 - v for v in m[::-1]])))
    return sorted(seen)


def two_states():
    rules = classes()
    assert len(rules) == 88
    for w in range(1, 9):
        found, none = defaultdict(list), []
        for r in rules:
            A = elementary(r, w)
            m, p = transient_period(A)
            assert m <= len(A) and p <= 2
            found[m, p].append(r)
            if len(A) == 1:
                none.append(r)
        print(f'2 states, 88 classes, width {w}: (transient, period): rules', {k: len(v) for k, v in sorted(found.items())})
    print('   no closed quantity but the number of cells at width 8:', none)


# ---- three states, a cell and its right neighbour ----
def three_states():
    """All 19,683 rules. Quantities: number of cells, of cells in state 1 or 2, and of the four neighbouring pairs of non-zero states."""
    x = np.array(list(product(range(3), repeat=3)))                  # words of three cells
    # rings whose counts of three-cell words span everything that rings can show: 27 - 9 + 1 = 19 dimensions
    ring = [r for n in range(1, 7) for r in product(range(3), repeat=n)]
    C = np.zeros((27, len(ring)), np.int64)
    for j, r in enumerate(ring):
        for i in range(len(r)):
            C[9 * r[i] + 3 * r[(i + 1) % len(r)] + r[(i + 2) % len(r)], j] += 1
    C = C[:, rref(C)[1]]
    assert C.shape[1] == 19

    def values(a, b):
        return np.array([a * 0 + 1] + [a == c for c in (1, 2)] + [(a == c) & (b == d) for c in (1, 2) for d in (1, 2)], np.int64) @ C
    E, count = values(x[:, 0], x[:, 1]), Counter()
    for code in range(3 ** 9):
        table = code // 3 ** np.arange(9) % 3
        B, A = closed(values(table[3 * x[:, 0] + x[:, 1]], table[3 * x[:, 1] + x[:, 2]]), E)
        m, p = transient_period(A, 20)
        assert m <= len(A)
        count[m, p] += 1
    print('3 states, 19683 rules, width 2: (transient, period): rules', dict(sorted(count.items())))
    assert max(p for _, p in count) == 3 and max(m for m, _ in count) <= 3


# ---- the Game of Life ----
def life_step(X):
    n = sum(np.roll(X, (a, b), (1, 2)) for a in (-1, 0, 1) for b in (-1, 0, 1)) - X
    return ((n == 3) | (X == 1) & (n == 2)).astype(np.int64)


def life():
    """Numbers of occurrences of the 400 patterns that fit in a 3 x 3 window, on random tori."""
    shapes = [[(i // 3, i % 3) for i in range(9) if k >> i & 1] for k in range(1, 512)]
    shapes = [c for c in shapes if min(i for i, _ in c) == 0 == min(j for _, j in c)]
    rng = np.random.default_rng(1)
    X = (rng.random((900, 9, 9)) < rng.uniform(.1, .9, (900, 1, 1))).astype(np.int64)
    size = 81 * rng.integers(1, 1000, 900)                           # empty tori added, so that the number of cells varies

    def values(Y):
        R = {(i, j): np.roll(Y, (-i, -j), (1, 2)) for i in range(3) for j in range(3)}
        return np.array([size] + [np.prod([R[q] for q in c], 0).sum((1, 2)) for c in shapes])
    E, T = values(X), values(life_step(X))
    assert len(shapes) == 400 and len(rref(E)[1]) == 401
    A = closed(T, E)[1]
    print('Game of Life, 3 x 3 window: 400 quantities, closed families besides the number of cells:', len(A) - 1)
    assert len(A) == 1


def glider(distance=260, window=5):
    """A block ahead of a glider or behind it: equal statistics until the collision."""
    def step(p):
        c = Counter((a + i, b + j) for a, b in p for i in (-1, 0, 1) for j in (-1, 0, 1) if i or j)
        return {q for q, n in c.items() if n == 3 or n == 2 and q in p}

    def stats(p):
        box = list(product(range(window), repeat=2))
        return Counter(frozenset((i, j) for i, j in box if (a + i, b + j) in p) for a, b in {(a - i, b - j) for a, b in p for i, j in box})
    g = {(0, 1), (1, 2), (2, 0), (2, 1), (2, 2)}
    X, Y = [g | {(s * distance + i, s * distance + j) for i in (0, 1) for j in (0, 1)} for s in (1, -1)]
    t = same = 0
    while len(X) == len(Y):
        same += same == t and stats(X) == stats(Y)
        X, Y, t = step(X), step(Y), t + 1
    print(f'glider and block at distance {distance}: all {window} x {window} statistics agree up to step {same - 1}, populations {len(X)} and {len(Y)} at step {t}')
    assert (same - 1, t, len(X), len(Y)) == (1015, 1027, 11, 9)


# ---- decay with coins ----
def coins():
    """Local rules with fair coins whose expected total is multiplied by a root of the polynomial. Coefficients from the lowest degree, the leading 1 left out."""
    cases = {'3/4': [Q(-3, 4)], '1/sqrt 2': [Q(-1, 2), Q(0)], 'rotating decay, x^2 - x/2 + 1/2': [Q(1, 2), Q(-1, 2)]}
    for name, c in cases.items():
        d = len(c)
        C = [[-c[i] if j == d - 1 else Q(i == j + 1) for j in range(d)] for i in range(d)]
        X, n = C, 1
        while max(sum(abs(X[i][j]) for i in range(d)) for j in range(d)) > 1:
            X, n = [[sum(X[i][k] * C[k][j] for k in range(d)) for j in range(d)] for i in range(d)], n + 1
        big = np.zeros((d * n, d * n))                               # particle type j at clock s
        for s, i, j in product(range(n), range(d), range(d)):
            big[(s + 1) % n * d + i, s * d + j] = float(i == j) if s < n - 1 else float(X[i][j])
        coin = max(v.denominator for r in X for v in r)
        root = np.roots([1.] + [float(v) for v in c[::-1]])
        assert coin & coin - 1 == 0 and np.abs(big).sum(0).max() <= 1 and abs(root).max() < 1
        assert max(abs(np.linalg.eigvals(big) - z).min() for z in root) < 1e-6
        print(f'fair coins, {name}: factor {np.round(root, 4)}, clock of {n} steps, {2 * d * n + 1} states, {coin.bit_length() - 1} coins')


# ---- how well a deterministic rule can imitate decay ----
def staircase(lam=.5):
    """Width 1: the rule 0 -> 1 -> ... -> S-1 -> S-1 reaches the stated error, and no random choice of values does better."""
    rng = np.random.default_rng(1)
    for S in (2, 3, 4):
        q = lam ** (S - 1)
        e = (1 - lam) * q / (2 - q)
        f = [1.]
        for _ in range(S - 1):
            f.append(lam * f[-1] - e)
        f = np.array(f)
        assert np.isclose(np.abs(f[np.r_[1:S, S - 1]] - lam * f).max(), e) and abs(f).max() == 1
        g = rng.uniform(-1, 1, (20000, S))
        g /= abs(g).max(1, keepdims=True)
        g = np.r_[g, f + rng.normal(size=(20000, S)) * 1e-3]
        g /= abs(g).max(1, keepdims=True)
        low = min(np.abs(g[:, list(F)] - lam * g).max(1).min() for F in product(range(S), repeat=S))
        print(f'width 1, {S} states: least error {e:.6f}, best of {len(g)} random choices for each of the {S ** S} rules {low:.6f}')
        assert low >= e - 1e-12


def counter(l=4, k=2, lam=.5):
    """Blocks 0 1^k 0 u 0 that count up to the last word u and then stay."""
    words = [u for u in product((0, 1), repeat=l) if '1' * k not in ''.join(map(str, u))]
    num, J, w, head = {u: i for i, u in enumerate(words)}, len(words), l + k + 3, (0,) + (1,) * k + (0,)

    def blocks(x):
        y = x * (w // len(x) + 2)
        return {i: num[y[i + k + 2:i + w - 1]] for i in range(len(x))
                if y[i:i + k + 2] == head and y[i + w - 1] == 0 and y[i + k + 2:i + w - 1] in num}

    def step(x):
        y = list(x)
        for i, c in blocks(x).items():
            for j, a in enumerate(words[min(c + 1, J - 1)]):
                y[(i + k + 2 + j) % len(x)] = a
        return tuple(y)
    rng = np.random.default_rng(3)
    rings = [x for n in (w, w + 2, 2 * w - 4) for x in product((0, 1), repeat=n)]
    for _ in range(5000):
        x = ()
        while len(x) < 60:
            x += head + words[rng.integers(J)] + (0,) if rng.random() < .7 else tuple(rng.integers(0, 2, rng.integers(1, 6)).tolist())
        rings.append(x)
    seen = 0
    for x in rings:
        a = blocks(x)
        assert blocks(step(x)) == {i: min(c + 1, J - 1) for i, c in a.items()}
        seen += len(a)
    print(f'counting rule, width {w}, {J} numbers: {len(rings)} rings with {seen} blocks advance as stated; error {(1 - lam) * lam ** (J - 1):.6f} per block')


if __name__ == '__main__':
    for f in (two_states, three_states, life, glider, coins, staircase, counter):
        f()
