"""Produce a candidate certificate for FOLD.md. The checker does not trust this code.

Python 3.10+, standard library. All fixed point divisions round down.
"""
from math import isqrt
from pathlib import Path
import json

BITS = 208
S = 1 << BITS
N = 64
LO = [-2200, -650, 650, 2200]
HI = [7645, 7422, 7565, 10000]
A = [s * S // 10000 for s in LO]
B = [s * S // 10000 for s in HI]
G = [2, 1, 1, 2]   # twice gamma


def cosine_grid():
    c = 0
    n = 2
    while n < N:
        c = isqrt(S * (S + c) // 2)
        n *= 2
    vals = [S, c]
    for k in range(2, 2 * N):
        vals.append(((2 * c * vals[-1]) >> BITS) - vals[-2])
    return vals


COS = cosine_grid()
BASIS = [[COS[(k * j) % (2 * N)] for j in range(N + 1)] for k in range(N + 1)]
NODES = [[a + ((b - a) * (S + t) >> (BITS + 1))
          for t in COS[:N + 1]] for a, b in zip(A, B)]


def fit(values):
    w = list(values)
    w[0] //= 2
    w[N] //= 2
    ans = [(2 * sum(x * y for x, y in zip(row, w)) // N) >> BITS for row in BASIS]
    ans[0] //= 2
    ans[N] //= 2
    return ans


def ev(p, j, x):
    t = (2 * x - A[j] - B[j]) * S // (B[j] - A[j])
    b = c = 0
    for a in p[:0:-1]:
        c, b = b, a - c + ((t * b) >> (BITS - 1))
    return p[0] - c + ((t * b) >> BITS)


def diff(p, j):
    d = [0] * (len(p) + 1)
    for k in range(len(p) - 1, 0, -1):
        d[k - 1] = d[k + 1] + 2 * k * p[k]
    d[0] //= 2
    return [x * (2 * S) // (B[j] - A[j]) for x in d[:-2]]


def invert(dp, ddp, j, target, x):
    x = min(B[j], max(A[j], x))
    for _ in range(12):
        dx = (target - ev(dp, j, x)) * S // ev(ddp, j, x)
        if abs(dx) < 4:
            break
        y = x + dx
        x = min(B[j], max(A[j], y))
    return x


def start(j, x):
    s, b, c = [(1, -2, 4), (-1, 0, -4), (1, 2, 4), (-2, 0, 5)][j - 1]
    h = 2 * s * x * (x * x + 2 * b * x * S + c * S * S) // (x * x + 2 * S * S)
    return ((x * x) >> BITS) - 2 * h // 25


def sweep(p, y, M, cutoff=N):
    err = 0
    for j in (1, 0, 3, 2):
        k = (j + 1) % 4
        dp = diff(p[k], k)
        ddp = diff(dp, k)
        vals = []
        for i, z in enumerate(NODES[j]):
            t = invert(dp, ddp, k, 2 * z, y[j][i])
            y[j][i] = t
            sub = M + ev(p[k], k, t) - ((2 * z * t) >> BITS)
            base = 50 * z * z
            if j in (0, 3):
                base += 4 * z * (z + (7 if j == 0 else -7) * S)
            vals.append((2 * base + 25 * (2 * S - G[j] * z) * sub) //
                        (25 * (2 * S + G[j] * z)))
        q = fit(vals)[:cutoff+1]+[0]*(N-cutoff)
        err = max(err, max(abs(a - b) for a, b in zip(p[j], q)))
        p[j] = q
    return err


def central(p, M):
    z = 75 * S // 1000
    dp = diff(p[2], 2)
    ddp = diff(dp, 2)
    for _ in range(10):
        z -= (ev(dp, 2, z) + 2 * z) * S // (ev(ddp, 2, z) + 2 * S)
    return M + 2 * ev(p[2], 2, z) + ((2 * z * z) >> BITS), z


def candidate():
    p = [fit([start(j, x) for x in xs]) for j, xs in enumerate(NODES)]
    y = [list(row) for row in NODES]
    M = 54836896182756 * S // 10**15
    prev = None
    for it in range(8):
        for k in range(80):
            cutoff = (12 if k<9 else 24 if k<15 else N) if it == 0 else N
            if sweep(p, y, M, cutoff) < 10**11:
                break
        value, z = central(p, M)
        print("sweeps", k + 1, "score in fixed units", M, "join", value / S, flush=True)
        if abs(value) < 10**16:
            break
        nxt = M + S // 10**16 if prev is None else M - value * (M - prev[0]) // (value - prev[1])
        prev = M, value
        M = nxt
    return dict(bits=BITS, score=M, middle=z, phi=p, next=[fit(row) for row in y])


if __name__ == "__main__":
    payload = candidate()
    Path(__file__).with_name("fold.json").write_text(
        json.dumps(payload, indent=2) + "\n", encoding="utf-8")
