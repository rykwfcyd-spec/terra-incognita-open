"""Construct the linear and semidefinite systems in the proof."""

from functools import lru_cache
import numpy as np

from model import (
    BASE, BASIS, BITS, D_PLUS, EIGHT, EVEN, EXTRA, EZ, G, H, NINE, ODD,
    S, SEVEN, canonical, norm, shift, word,
)


def reduce_rows(matrix, m, n):
    """Propose eliminations on an m by n block. Residuals are checked separately."""
    a = matrix.copy()
    for k in range(n):
        block = abs(a[k:m, k:n])
        i, j = np.unravel_index(block.argmax(), block.shape)
        i, j = int(i)+k, int(j)+k
        a[[k, i]] = a[[i, k]]
        a[:, [k, j]] = a[:, [j, k]]
        h = int(a[k, k])
        assert h != 0
        rows = np.flatnonzero(a[k+1:, k]) + k+1
        cols = np.flatnonzero(a[k, k+1:]) + k+1
        y = (a[rows, k] << BITS) // h
        a[np.ix_(rows, cols)] -= (y[:, None]*a[k, cols][None, :]) >> BITS
        a[rows, k] = 0
    return a[n:, n:]


def left_inverse(matrix, entry_error, limit):
    """Certify full column rank and a left inverse of norm below 2^limit."""
    m, n = matrix.shape
    assert m >= n
    a = np.block([[matrix, np.eye(m, dtype=object)*S],
                  [np.eye(n, dtype=object)*S, np.zeros((n, m), dtype=object)]])
    inv = -reduce_rows(a, m, n)[m-n:]
    residual = norm(inv @ matrix - np.eye(n, dtype=object)*S*S)
    assert 2*(residual + norm(inv)*n*entry_error) < S*S
    assert 2*norm(inv) < (S << limit)
    return inv


def vectors(words):
    return np.array([word(x) for x in words], dtype=object)


@lru_cache(None)
def coefficients():
    """Expansion of Ez on the 46 inputs, in their specified order."""
    t = vectors(BASIS)
    inv = left_inverse(t, 1 << 30, 100)
    ez = word(EZ)
    alpha = ez @ inv >> BITS
    assert sum(abs(alpha)) < S << 24
    assert sum(abs(alpha @ t - ez*S)) < S << 40
    return alpha


def formal(known, rest):
    v = np.zeros(len(rest), dtype=object)
    d = v.copy()
    for x, a in zip(BASIS, coefficients()):
        if x not in known:
            v[rest.index(x)] += a
        y = shift(x)
        if y not in known:
            d[rest.index(y)] += a
    v[rest.index(EZ)] -= S
    d[-1] -= S
    return v, d


@lru_cache(None)
def relations(active):
    """Rows of (N, -L), allowing a certified small correction."""
    known = G + [H[i] for i in active]
    rest = D_PLUS + [x for i, x in enumerate(H) if i not in active] + [ODD]
    g, w = vectors(known), vectors(rest)
    m, n = len(g), len(w)
    left_inverse(g, 1 << 30, 80)
    a = np.block([[g, np.eye(m, dtype=object)*S],
                  [w, np.zeros((n, m), dtype=object)]])
    rows = reduce_rows(a, m, 46)
    err = norm(rows @ g + np.vstack((np.zeros((m-46, 46), dtype=object), w*S)))
    err += 46*(1 << 30)*(S + norm(rows))
    assert err < S << 50 and norm(rows) < S << 10
    return known, rest, rows


def equations(active=(), fixed=BASE):
    """Unknowns are shared by equal patterns. The h5 diagonal is unused."""
    known, rest, rows = relations(tuple(active))
    v, d = formal(known, rest)
    m, n, q = len(known), len(rest), len(known)-46
    measured = SEVEN | fixed | {canonical(x, y) for x in known for y in known}
    unknown = {}
    for i, x in enumerate(known + rest):
        for j, y in enumerate(rest):
            if x == y == ODD:
                continue
            key = canonical(x, y)
            if key not in measured:
                unknown.setdefault(key, []).append((i, j))
    assert EIGHT - set(unknown) == EIGHT & measured
    out = np.zeros((q+n, n, len(unknown)), dtype=object)
    for k, pairs in enumerate(unknown.values()):
        for i, j in pairs:
            if i < m:
                out[:, j, k] += rows[:, i]
            else:
                out[q+i-m, j, k] += S//2
    lin = out[:q].reshape(-1, len(unknown))
    use = [i for i, x in enumerate(rest) if x not in ((), (0,))]
    a = out[q:][use][:, use]
    y = a + a.transpose(1, 0, 2)
    v, d = v[use], d[use]
    assert norm(y.reshape(-1, len(unknown))) < S << 12
    assert max(sum(abs(v)), sum(abs(d))) < S << 25
    col = (d @ y.reshape(len(d), -1) >> BITS).reshape(len(d), -1)
    y[-1] = col
    y[:, -1] = col
    y[-1, -1] = (v @ col) >> BITS
    return lin, y, list(unknown), v


def upper():
    lin, y, labels, _ = equations(fixed=NINE)
    assert lin.shape == (228, 447) and len(labels) == 447
    return lin, y, labels, 126


def common(active=()):
    """Require Y(w,d)=0, then continue to Y(w,d)=delta Y(w,v)."""
    lin, y, labels, _ = equations(active, BASE | EXTRA)
    lin = np.vstack((lin, y[:-1, -1]))
    s = len(active)
    assert len(labels) == (436 if s == 0 else 426)
    return lin, y[:-1, :-1], labels, 161 + 29*s - s*s


def split(fixed=BASE):
    """Two color blocks with separate allocations of the shared submatrix."""
    lin, y, labels, v = equations(fixed=fixed)
    size = len(labels)
    assert size == 456 - len(fixed)
    pos = [i for i in D_PLUS if i and i[0] != 0]
    rest = [i for i in D_PLUS if i not in ((), (0,))]
    both = [rest.index(i) for i in pos]
    plus = [rest.index((0,) + i) for i in pos]
    free = list(range(30, 36))
    assert both == list(range(14)) + [28] and plus == list(range(14, 28)) + [29]
    # Subtracting the A specification from the unrestricted word gives B.
    r = y.copy()
    r[both] -= r[plus]
    r[:, both] -= r[:, plus]
    a = r[plus + free][:, plus + free]
    b = r[both + free][:, both + free]
    a[15:, 15:, :] = 0
    n = 21
    extra = 20
    blocks = np.zeros((2*n, 2*n, size+extra), dtype=object)
    blocks[:n, :n, :size] = a
    blocks[n:, n:, :size] = b
    j = size
    for i in range(15, n-1):
        for k in range(i, n):
            blocks[i, k, j] = blocks[k, i, j] = S
            blocks[n+i, n+k, j] = blocks[n+k, n+i, j] = -S
            j += 1
    assert j == size + extra
    for offset, vc in ((0, v[plus] + v[both]), (n, v[both])):
        w = np.concatenate((vc, v[free[:-1]]))
        last = offset + n - 1
        blocks[last, last] = ((w @ blocks[offset:last, last])*4095) >> (BITS+12)
    lin = np.hstack((lin, np.zeros((len(lin), extra), dtype=object)))
    return lin, blocks, labels, 126

