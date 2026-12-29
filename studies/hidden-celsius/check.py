"""Recompute every number of the README from the counts in data.npz (made by extract.py and build.py).

python check.py            run the checks
python check.py --table    write periods.csv
"""
import csv
import sys
from pathlib import Path
import numpy as np
from build import ERA, S

V = np.arange(-20, 116)
DIGIT = np.eye(10)[V % 10]
NORM = (S[0] ** 2).mean()
D = np.load(Path(__file__).with_name('data.npz'))
rng = np.random.default_rng(1)


def smooth(c):
    k = np.ones(9) / 9
    return np.convolve(np.convolve(c, k, 'same'), k, 'same')


def strength(c):
    """Size of the stripe in one histogram (1 = every value passed through 0.1 °C) and its standard error; preferred last digits are fitted along."""
    c = c.astype(float)
    s = smooth(c) * ((V > -10) & (V < 106))
    A = np.c_[DIGIT, S[0][(V - 32) % 9]]
    I = np.linalg.inv((A * s[:, None]).T @ A + 1e-6 * np.eye(11))
    return (I @ (A.T @ ((c - smooth(c)) * (s > 0))))[10], I[10, 10] ** .5


def pattern():
    print('values of (F-32) mod 9 and their excess in %:', dict(enumerate((100 * S[0]).round(0).astype(int).tolist())))
    n = np.zeros(9)
    for k in range(450):                                   # 0.1 °C straight to whole °F gives the same pattern
        n[int(np.floor(k * .18 + .5 + 1e-9)) % 9] += 1
    assert np.allclose(n / n.mean() - 1, S[0])


def instruments():
    r = np.array([[strength(h) for h in s] for s in D['seg']])
    w = 1 / r[..., 1] ** 2
    x, se = (r[..., 0] * w).sum(1) / w.sum(1), w.sum(1) ** -.5
    for part, q in (('all', slice(None)), ('used to form the claim', ~D['seg_late']), ('held out', D['seg_late'])):
        out = []
        for k, name in enumerate(('glass', 'MMTS', 'NIMBUS')):
            g = D['kind'][q] == k
            v, u = x[q][g], 1 / se[q][g] ** 2
            m = (v * u).sum() / u.sum()
            out.append(m)
            print(f'{part}: {name} {g.sum()} periods, strength {m:.3f} ± {u.sum() ** -.5:.3f}, median {np.median(v):.2f}')
        assert .40 < out[1] < .56 and abs(out[0]) < .05 and abs(out[2]) < .05
    g = (D['kind'] == 1) & (se < .1)
    c = np.corrcoef(r[g][:, 0, 0], r[g][:, 1, 0])[0, 1]
    a, b = np.percentile(x[g], [10, 90])
    print(f'MMTS periods with error below 0.1: {g.sum()}, strengths from {a:.2f} to {b:.2f} (10th to 90th percentile), correlation of highs and lows {c:.2f}')
    assert c > .7


def swaps():
    e = S[0]
    for j, name in enumerate(('glass to MMTS', 'MMTS to NIMBUS')):
        for part, q in (('all', [0, 1]), ('held out', [1])):
            p = D['profile'][j, q].sum(0) @ e / D['profile'][j, q].sum((0, 2)) / NORM
            n = ((D['swap_kind'] == j) & np.isin(D['swap_late'], q)).sum()
            s = D['swap'][(D['swap_kind'] == j) & np.isin(D['swap_late'], q)].astype(float)
            f = lambda z: (z.sum(0) @ e / z.sum((0, 2)) / NORM)
            bs = np.array([f(s[rng.integers(0, len(s), len(s))]) for _ in range(1000)])
            lo, hi = np.percentile(bs, [2.5, 97.5], 0)
            print(f'{name}, {part}, {n} changes: half year before {p[9]:.2f} [{lo[0]:.2f}, {hi[0]:.2f}], after {p[10]:.2f} [{lo[1]:.2f}, {hi[1]:.2f}]; half years from -5 to +5 years {p.round(2).tolist()}')
            if j:
                assert .17 < p[9] < .37 and p[10] < .07


def period():
    v = np.arange(20, 105)
    freq = np.arange(.02, .5001, .0005)

    def residual(c):
        l, w = np.log(np.maximum(c, 1)), np.arange(-9, 10)
        return np.array([l[i + 20] - np.polyval(np.polyfit(w, l[i + w + 20], 2), 0) for i in v])

    def wave(r, f):
        A = np.c_[np.eye(10)[v % 10], np.cos(2 * np.pi * f * v), np.sin(2 * np.pi * f * v)]
        b = np.linalg.lstsq(A, r, rcond=None)[0]
        return np.hypot(*b[-2:]), ((r - A @ b) ** 2).sum()
    for (a, b), c in zip(ERA, D['era']):
        r = residual(c.astype(float))
        best = freq[np.argmin([wave(r, f)[1] for f in freq])]
        print(f'highs {a}-{b - 1}: best frequency {best:.4f} per °F, amplitude at 4/9 {100 * wave(r, 4 / 9)[0]:.1f}%')
        assert not 1987 <= a < 2012 or abs(best - 4 / 9) < .001
    m = D['seg'][D['kind'] == 1]
    lows = m[:, 1] @ S[0][(V - 32) % 9] / m[:, 1].sum(1) / NORM
    g = (lows > .85) & (m[:, 1].sum(1) > 2500)              # choose by the lows, look at the highs
    c = m[g, 0].sum(0).astype(float)
    fs = (1 / 9, 2 / 9, 1 / 3, 4 / 9, 4 / 27)
    show = lambda c: [round(100 * float(wave(residual(c), f)[0]), 1) for f in fs]
    print(f'{g.sum()} periods with a strong stripe, {int(c.sum())} highs; amplitude in % at 1/9, 2/9, 1/3, 4/9, 4/27:', show(c))
    x = rng.choice(V, 20000000, p=smooth(c) / smooth(c).sum()) + rng.random(20000000) - .5
    for st in (.1, .2, .3, .5):
        k = np.rint((x - 32) / 1.8 / st) * st
        y = np.clip(np.floor(k * 1.8 + 32.5 + 1e-9).astype(int), -20, 115) + 20
        print(f'   made with steps of {st} °C', show(np.bincount(y, minlength=136).astype(float)))


def below_zero():
    """Sort stations by their values at or above 0 °F, then fit the shape each way of rounding predicts below 0 °F."""
    show = {'cut': lambda n: n // 10, 'nearest': lambda n: (n + 5) // 10, 'up': lambda n: -(-n // 10)}
    magnitude = {'half away from zero': lambda a: (a + 5) // 10, 'half down': lambda a: (a + 4) // 10, 'drop': lambda a: a // 10, 'always up': lambda a: -(-a // 10)}

    read = {name: (lambda t, r=r: r(abs(t)) * (1 if t >= 0 else -1))
            for name, r in magnitude.items()}
    read['NWS'] = lambda t: (t + 5) // 10

    def shape(d, r, neg):
        n = np.zeros(9)
        for k in (range(-678, -428) if neg else range(72, 322)):
            t = d(18 * k + 3200)
            n[(r(t) - 32) % 9] += 1
        return n / n.mean() - 1
    m = D['warm'] @ S.T / D['warm'].sum(1)[:, None] / NORM
    u = -np.arange(1, 37)
    for part, q in (('all', np.ones(len(m), bool)), ('held out', D['st_late'])):
        for k in range(3):
            g = q & (m.max(1) > .5) & (m.argmax(1) == k)
            n = D['cold'][g].sum(0).astype(float)
            seen = {}
            for dn, d in show.items():
                for rn, r in read.items():
                    if np.allclose(shape(d, r, False), S[k]):
                        seen.setdefault(tuple(shape(d, r, True).round(6)), []).append(f'display {dn}, reader {rn}')
            for s, names in seen.items():
                A = np.c_[np.ones(36), u / 36, (u / 36) ** 2, np.array(s)[(u - 32) % 9], u % 10 == 0, u % 5 == 0, u % 2 == 0].astype(float)
                b = np.linalg.lstsq(A, np.log(np.maximum(n, .5)), rcond=None)[0]
                for _ in range(60):
                    e = np.exp(A @ b)
                    b = b + np.linalg.solve((A * e[:, None]).T @ A, A.T @ (n - e))
                e = np.exp(A @ b)
                phi = max(1, ((n - e) ** 2 / e).sum() / (36 - A.shape[1]))
                err = (phi * np.linalg.inv((A * e[:, None]).T @ A)[3, 3]) ** .5
                print(f'{part}, position {80 * k}, {g.sum()} stations, {int(n.sum())} values below 0 °F: {" / ".join(names)}: {b[3]:+.2f} ± {err:.2f}')
    assert read['NWS'](-35) == -3
    print('NWS tie: -3.5 rounds to -3')
    for neg in (False, True):
        assert np.array_equal(shape(show['nearest'], read['NWS'], neg),
                              shape(show['cut'], read['drop'], neg))


def shift():
    a, b = D['moved'], D['still']
    bs = [a[rng.integers(0, len(a), len(a))].mean() for _ in range(4000)]
    lo, hi = np.percentile(bs, [2.5, 97.5])
    print(f'{len(a)} stations that moved between position 0 and 80: change against neighbours {a.mean():+.2f} °F [{lo:+.2f}, {hi:+.2f}]; {len(b)} stations that did not: {b.mean():+.2f}')
    e = np.array([(np.floor(k * .18 + 32.5 + 1e-9) - k * .18 - 32) for k in range(450)])
    drop, up = [np.mean([g(k * 18 // 10) - k * 1.8 / 10 for k in range(450)]) for g in (lambda t: t // 10, lambda t: -(-t // 10))]
    print(f'mean error of a value that passed through 0.1 °C: {e.mean():+.2f} °F; if the reader drops the decimal {drop:+.2f}, if the reader always rounds up {up:+.2f}')


def boundary(code, lower):
    """Express a numeric cutoff in archived counts as an inclusive calendar date."""
    import calendar
    year, md = divmod(int(code), 10000)
    month, day = divmod(md, 100)
    last = calendar.monthrange(year, month)[1]
    if day <= last:
        return int(code)
    return year * 10000 + month * 100 + (101 if lower else last)


def rows():
    """One row per station and instrument: the days counted, the size of the pattern, its standard error and, for MMTS, the position."""
    m = D['warm'] @ S.T / D['warm'].sum(1)[:, None] / NORM
    place = {s: 80 * int(v.argmax()) for s, v in zip(D['st_id'], m) if v.max() > .5}
    for h, k, s, a, b in zip(D['seg'], D['kind'], D['seg_id'], D['seg_from'], D['seg_to']):
        r = np.array([strength(x) for x in h])
        w = 1 / r[:, 1] ** 2
        yield str(s), ('MXMN', 'MMTS', 'NIMBUS')[k], boundary(a, True), boundary(b, False), (r[:, 0] * w).sum() / w.sum(), w.sum() ** -.5, place.get(s, '') if k == 1 else ''


def table():
    """periods.csv agrees with the counts."""
    with open(Path(__file__).with_name('periods.csv'), encoding='utf-8') as f:
        have = list(csv.reader(f))[1:]
    want = list(rows())
    assert len(have) == len(want)
    for h, w in zip(have, want):
        assert h[:4] == [str(x) for x in w[:4]] and h[6] == str(w[6]) and abs(float(h[4]) - w[4]) < .0011 and abs(float(h[5]) - w[5]) < .0011
    print(f'periods.csv: {len(have)} periods at {len({h[0] for h in have})} stations; MMTS periods with a position', sum(h[6] != '' for h in have),
          'at', len({h[0] for h in have if h[6] != ''}), 'stations')


if __name__ == '__main__':
    if sys.argv[1:] == ['--table']:
        with open(Path(__file__).with_name('periods.csv'), 'w', encoding='utf-8', newline='') as f:
            w = csv.writer(f, lineterminator='\n')
            w.writerow(['station', 'instrument', 'from', 'to', 'size', 'standard_error', 'position'])
            w.writerows([*r[:4], f'{r[4]:.3f}', f'{r[5]:.3f}', r[6]] for r in rows())
        sys.exit()
    for f in (pattern, instruments, swaps, period, below_zero, shift, table):
        f()
    print('all checks passed')
