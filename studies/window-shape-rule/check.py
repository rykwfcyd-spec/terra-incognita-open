"""Tests of PREDICTIONS.md: which window shapes let the longer memory win? Needs numpy."""
import contextlib
import io
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np



def setup(scale, w1=111, w2=43):
    global Z, W1, W2, P, D, H, C, OFF, PAY
    Z, W1, W2 = scale, w1 * scale, w2 * scale
    P, D, H, C = W1 + W2 + 2, (W2 + 1) // 2, (W1 + W2 + 2) // 4, W1 // 2
    OFF, PAY = np.arange(W1) - C, (4 * (W2 + 1) - P) / P



def run(k1, k2, u0, v0, steps, rng=None, eps=0.0):
    """k1, k2: (trials, window), column j weights the move j+1 steps ago. Returns both move histories."""
    n, trials = u0.shape[1], len(u0)
    u, v = (np.concatenate([x, np.zeros((trials, steps))], 1).astype(np.float32) for x in (u0, v0))
    a1, a2 = (np.asarray(k, np.float32)[:, ::-1] for k in (k1, k2))
    for t in range(n, n + steps):
        x = np.einsum("ij,ij->i", v[:, t - a1.shape[1]:t], a1)
        y = np.einsum("ij,ij->i", u[:, t - a2.shape[1]:t], a2)
        a = np.where(x > 1e-3, 1, np.where(x < -1e-3, -1, u[:, t - 1]))
        b = np.where(y > 1e-3, -1, np.where(y < -1e-3, 1, v[:, t - 1]))
        if eps:
            a = np.where(rng.random(trials) < eps, rng.choice([-1, 1], trials), a)
            b = np.where(rng.random(trials) < eps, rng.choice([-1, 1], trials), b)
        u[:, t], v[:, t] = a, b
    return u, v


def exists(k):
    """Does the regular wave (runs of length H) reproduce itself under each window?"""
    u = np.where(np.arange(P) // H % 2, -1, 1)
    x = np.stack([(k * np.roll(u, -t)[(-D - 1 - np.arange(W1)) % P]).sum(1) for t in range(P)], 1)
    return (np.sign(-x) == u).all(1)


def survives(k, rng, periods=150, even=False):
    """Start from the wave with every sign change moved by up to +-2 (times the scale); is it still there at the end?"""
    trials, blocks, shift = len(k), 12, 2 * Z
    u = np.empty((trials, H * blocks), int)
    for i in range(trials):
        cut = np.arange(1, blocks) * H + rng.integers(-shift, shift + 1, blocks - 1)
        u[i] = np.where(np.searchsorted(cut, np.arange(H * blocks), side="right") % 2, -1, 1)
    v = -u[:, :-D]
    u, v = run(k, np.ones((trials, W2)), u[:, D:], v, periods * P, rng)
    u, v = u[:, -20 * P:], v[:, -20 * P:]
    changes = (u[:, 1:] != u[:, :-1]).sum(1)
    kept = (abs((u * v).mean(1) - PAY) < .02) & (abs(changes - 80) <= 2)
    if not even:
        return kept
    runs = [np.diff(np.flatnonzero(np.diff(x))) for x in u]
    return kept & np.array([len(r) > 0 and abs(r - H).max() <= .05 * H for r in runs])


def flat(trials):
    return np.ones((trials, W1))


def bumps(rng):
    out = {}
    for name, c in (("flat", None), ("centre", 0), ("quarter period", H), ("in between", 19 * Z)):
        k = flat(100)
        if c is not None:
            k[:, abs(abs(OFF) - c) <= 6 * Z + Z // 2] *= 1.3
        out[name] = survives(k, rng).mean()
        print(f"  bump {name:15s} wave survives {out[name]:.0%}", flush=True)
    return out


def draw(rng, n):
    s, q = rng.choice([4, 8, 16], n) * Z, 60 * Z
    z = np.array([np.convolve(rng.normal(size=W1 + 2 * q), np.exp(-(np.arange(-q, q + 1) / w) ** 2 / 2), "same")[q:-q] for w in s])
    z = z + z[:, ::-1]
    k = np.exp(rng.uniform(.1, .6, (n, 1)) * z / z.std(1, keepdims=True))
    r = k[:, C + H] / k[:, C]
    return k[abs(r - 1) > .1], r[abs(r - 1) > .1]


def random_windows(rng, n=1500):
    k, r = draw(rng, n)
    e, s = exists(k), survives(k, rng)
    print(f"  {n} windows drawn, {len(r)} outside the excluded band")
    for name, m in (("wave exists, k(h) > k(0)", e & (r > 1)), ("wave exists, k(h) < k(0)", e & (r < 1)), ("wave does not exist", ~e)):
        print(f"  {name:26s} n={m.sum():4d}  survives {s[m].mean() if m.any() else float('nan'):.1%}", flush=True)
    rule = e & (r > 1)
    print(f"  rule right on the stable side {s[rule].mean():.1%}, on the other side {1 - s[~rule].mean():.1%}")
    return s[rule].mean(), 1 - s[~rule].mean()


def fresh(rng, n=1500):
    k, r = draw(rng, n)
    e, s = exists(k), survives(k, rng, even=True)
    m, half = len(k), len(k) // 2
    win = []
    for q, seat in ((k[:half], 0), (k[half:], 1)):
        pair, (u0, v0) = (q, np.ones((len(q), W2))), rng.choice([-1, 1], (2, len(q), W1))
        u, v = run(*(pair[::-1] if seat else pair), u0, v0, 40 * P)
        win.append(((u[:, -20 * P:] * v[:, -20 * P:]).mean(1) * (-1 if seat else 1)) > 0)
    win = np.concatenate(win)
    a, b, c = e & (r > 1), e & (r < 1), ~e
    for name, q in (("wave exists, k(h) > k(0)", a), ("wave exists, k(h) < k(0)", b), ("wave does not exist", c)):
        print(f"  {name:26s} n={q.sum():4d}  even wave kept {s[q].mean():.1%}  longer memory wins from random starts {win[q].mean():.1%}", flush=True)
    print(f"  longer memory wins: stable side {win[a].mean():.1%}, all others {win[~a].mean():.1%}")
    return s[a].mean(), s[b].mean(), win[a].mean() - win[~a].mean()


def fresh_long(rng, n=500):
    k, r = draw(rng, n)
    e, s = exists(k), survives(k, rng, periods=60, even=True)
    for name, q in (("wave exists, k(h) > k(0)", e & (r > 1)), ("wave exists, k(h) < k(0)", e & (r < 1)), ("wave does not exist", ~e)):
        print(f"  {name:26s} n={q.sum():4d}  even wave kept {s[q].mean():.1%}", flush=True)
    return s[e & (r > 1)].mean(), s[e & (r < 1)].mean()


def trapezoids(rng):
    bs = np.arange(1, 41)
    k = np.array([np.convolve(np.ones(W1 + 1 - b), np.ones(b)) for b in bs])
    e = exists(k)
    s = survives(np.repeat(k, 20, 0), rng).reshape(-1, 20).mean(1)
    print("  edge: exists / survives", " ".join(f"{b}:{'y' if x else 'n'}/{y:.0%}" for b, x, y in zip(bs, e, s)), flush=True)
    return bs[e].max(), bs[s >= .5].max()


def games(rng):
    out, n = {}, 300
    shapes = {"flat": flat(n), "rising": np.tile(1 + abs(OFF) / C, (n, 1)), "falling": np.tile(2 - abs(OFF) / C, (n, 1))}
    for eps in (0, .01):
        for name, k in shapes.items():
            g = []
            for seat in (0, 1):
                u0, v0 = rng.choice([-1, 1], (2, n, W1))
                pair = (k, np.ones((n, W2)))
                u, v = run(*(pair[::-1] if seat else pair), u0, v0, 40 * P, rng, eps)
                g.append((u[:, -20 * P:] * v[:, -20 * P:]).mean(1) * (-1 if seat else 1))
            g = np.concatenate(g)
            out[name, eps] = (g > 0).mean(), g.mean()
            print(f"  {name:8s} noise {eps}: 111 beats 43 in {(g > 0).mean():.1%}, mean {g.mean():+.4f} (s.e. {g.std(ddof=1) / len(g) ** .5:.4f})", flush=True)
    return out


def shape(name, w):
    edge = abs(np.arange(w) - w // 2) / (w // 2)
    return {"flat": 1 + 0 * edge, "rising": 1 + edge, "falling": 2 - edge}[name]


def duel(name, a, b, n, rng):
    """Shorter memory a against longer b: mean payoff to a, and the share of games with K = 0..5 cycles per P."""
    g, waves, half = [], [], 20 * (a + b)
    for x, y, sign in ((a, b, 1), (b, a, -1)):
        u0, v0 = rng.choice([-1, 1], (2, n, b))
        u, v = run(np.tile(shape(name, x), (n, 1)), np.tile(shape(name, y), (n, 1)), u0, v0, 2 * half)
        u, v = u[:, -half:], v[:, -half:]
        g.append(sign * (u * v).mean(1))
        waves.append((u[:, 1:] != u[:, :-1]).sum(1) / half * (a + b + 2) / 2)
    g, waves = np.concatenate(g), np.rint(np.concatenate(waves)).astype(int)
    share = " ".join(f"{x:.0%}" for x in np.bincount(waves, minlength=4)[1:4] / len(waves))
    print(f"  {name:8s} {a} vs {b} (ratio {(b + 1) / (a + 1):.2f}): shorter memory wins {(g > 0).mean():.1%}, mean {g.mean():+.3f} "
          f"(s.e. {g.std(ddof=1) / len(g) ** .5:.3f}), games with 1, 2, 3 cycles: {share}", flush=True)
    return g.mean()


def circle(rng):
    return {s: [duel(s, a, b, 200, rng) for a, b in ((41, 65), (65, 111), (41, 111))] for s in ("flat", "rising", "falling")}


def scan(rng):
    return [duel("flat", 41, b, 100, rng) for b in (49, 61, 71, 79, 87, 91, 95, 105, 121, 129, 137, 151, 167)]


def triples(rng):
    out = []
    for a, b, c in ((101, 165, 271), (101, 145, 209), (101, 183, 331), (151, 251, 401)):
        m = [duel("flat", x, y, 150, rng) for x, y in ((a, b), (b, c), (a, c))]
        out.append(tuple(int(np.sign(x)) for x in m))
        print(f"  {a}, {b}, {c}: {'circle' if out[-1] == (1, 1, -1) else 'no circle'}", flush=True)
    return out


def valid(w1, w2, b, i, j):
    """Is the period-two-wave orbit with runs i, j, h-i, h-j exact for a trapezoid of flat length w1+1-b and edge b?"""
    p = w1 + w2 + 2
    h = p // 2
    u = np.repeat([1, -1, 1, -1], [i, j, h - i, h - j])
    v = -np.roll(u, (w2 + 1) // 2)
    k = np.convolve(np.ones(w1 + 1 - b), np.ones(b))
    x = sum(k[a] * np.roll(v, a + 1) for a in range(w1))
    return bool((np.sign(x) == u).all())


def response(rng):
    """Does the sign of the window's frequency response decide whether exact orbits exist? Windows 111 and 41."""
    h, lo, count = 77, 22, {}
    for b in (1, 10, *range(20, 41)):
        count[b] = sum(valid(111, 41, b, i, j) for i in range(lo, h - lo + 1) for j in range(lo, h - lo + 1))
        r = np.sinc((112 - b) / h) * np.sinc(b / h)
        print(f"  edge {b:2d}  response {r:+.3f}  exact orbits {count[b]}", flush=True)
        assert (r < -1e-9) == (b <= 34)
    return count


def edge_case(rng):
    return duel("flat", 101, 209, 2000, rng)


PARTS = {"1": bumps, "2": random_windows, "3": trapezoids, "4": games, "1x3": bumps, "2x3": random_windows,
         "5": fresh, "5x3": fresh_long, "6": circle, "7": scan, "8": triples, "9": edge_case, "10": response}
CYCLE, SHORT = (1, 1, -1), (1, 1, 1)
REPRODUCED = {
    "1": lambda r: r["centre"] == .15 and min(r["flat"], r["quarter period"], r["in between"]) >= .9,
    "2": lambda r: r[0] >= .90 and r[1] < .90,
    "3": lambda r: r[0] == 33 and 15 <= r[1] <= 21,
    "4": lambda r: r["rising", 0][0] > r["flat", 0][0] and r["falling", 0][0] < .1 and r["rising", .01][1] > .05,
    "1x3": lambda r: r["centre"] <= .05,
    "2x3": lambda r: r[0] >= .90 and r[1] < .93,
    "5": lambda r: r[0] >= .95 and r[1] > .05 and r[2] >= .60,
    "5x3": lambda r: r[0] >= .95 and r[1] <= .05,
    "6": lambda r: all(tuple(np.sign(m)) == (SHORT if n == "falling" else CYCLE) for n, m in r.items()),
    "7": lambda r: min(r[:6]) > 0 and max(r[6:9]) < 0 and min(r[9:]) > 0,
    "9": lambda r: r < -.02,
    "10": lambda r: r[23] > 0 and not any(r[b] for b in r if b >= 24),
    "8": lambda r: r == [CYCLE, CYCLE, SHORT, CYCLE]}


def forecasts(p, r):
    """Individual criteria for the parts that include failed predictions."""
    if p == "1":
        return {"centre": r["centre"] <= .10, "other bumps": min(r["quarter period"], r["in between"]) >= .90}
    if p in ("2", "2x3"):
        return {"stable": r[0] >= .90, "other": r[1] >= (.93 if p == "2x3" else .90)}
    if p == "5":
        return {"stable": r[0] >= .95, "unstable": r[1] <= .05, "win gap": r[2] >= .60}
    if p == "6":
        return {"rising": max(r["rising"]) < 0, "falling": min(r["falling"]) > 0}
    if p == "8":
        return {f"triple {i}": x == y for i, (x, y) in enumerate(zip(r, [CYCLE, SHORT, SHORT, CYCLE]), 1)}
    return {}


def part(p):
    """Run one part with its own fixed seed; return what it printed and whether the result holds."""
    scale = 3 if "x3" in p else 1
    setup(scale, *((215, 95) if p[0] == "5" else ()))
    with contextlib.redirect_stdout(io.StringIO()) as text:
        r = PARTS[p](np.random.default_rng(777 + scale if p == "5x3" else 777 if p == "5" else 20261223))
        ok = REPRODUCED[p](r)
        for name, held in forecasts(p, r).items():
            print(f"  forecast {name}: {'held' if held else 'failed'}")
    return f"part {p}\n{text.getvalue()}", bool(ok)


if __name__ == "__main__":
    names = sys.argv[1:] or list(PARTS)
    with ProcessPoolExecutor(min(4, os.cpu_count() or 1)) as pool:
        results = list(pool.map(part, names))
    for text, _ in results:
        print(text, end="")
    failed = [n for n, (_, ok) in zip(names, results) if not ok]
    sys.exit(f"did not reproduce: {failed}" if failed else print("Reported results reproduced, including failed forecasts."))
