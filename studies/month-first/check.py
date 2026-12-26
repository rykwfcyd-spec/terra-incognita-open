"""Recompute every number of the README from data.npz (made by build.py) and test the method on made-up shifts."""
from pathlib import Path
import numpy as np
from build import DAYS, DOM, MONTH, N, WD, Y0, Y1, YEAR

D = np.load(Path(__file__).with_name('data.npz'))
KINDS = (('USC', 'volunteers'), ('USW', 'airports'))
HOL = {'Christmas': (MONTH == 12) & (DOM == 25),
       'Thanksgiving': (MONTH == 11) & (WD == 3) & (DOM >= 22) & (DOM <= 28),
       'Independence Day': (MONTH == 7) & (DOM == 4),
       'New Year': (MONTH == 1) & (DOM == 1)}
FIRST, MID = DOM == 1, (DOM >= 5) & (DOM <= 25)
FIRST[0] = False


def first_of_month():
    """Both temperatures repeated: day 1 against days 5-25 of the same month of the year."""
    out = {}
    for kind, name in KINDS:
        for lag in (1, 2):
            c = D[kind][lag]
            a = np.array([[[z[q & (YEAR == y) & (MONTH == m)].sum() for m in range(1, 13)] for y in range(Y0, Y1)]
                          for z in c for q in (FIRST, MID)], float)          # repeats day 1, mid; days day 1, mid
            expect = lambda w: (w[2] * w[1].sum(0) / w[3].sum(0)).sum()
            f = lambda w: 100 * (w[0].sum() / expect(w) - 1)
            rng = np.random.default_rng(1)
            lo, hi = np.percentile([f(a[:, rng.integers(0, Y1 - Y0, Y1 - Y0)]) for _ in range(2000)], [2.5, 97.5])
            out[kind, lag] = f(a), lo, hi
            print(f'{name}, same as {lag} day(s) before, on day 1: {f(a):+.1f}% [{lo:+.1f}, {hi:+.1f}]; '
                  f'{int(a[0].sum())} repeats, {expect(a):.0f} expected, {a[2].sum() / 1e6:.2f} million days')
            if (kind, lag) == ('USC', 1):
                dec = [f(a[:, s:s + 10]) for s in range(0, 60, 10)]
                rest = f(np.where(np.arange(12) > 0, a, 1e-12))
                print(f'   by decade from 1950: {np.round(dec, 1)}; without January {rest:+.1f}%; surplus '
                      f'{a[0].sum() - expect(a):.0f} of {a[2].sum():.0f} days, {100 * (a[0].sum() - expect(a)) / a[2].sum():.2f}%')
                assert min(dec) > 15 and rest > 20
    assert out['USC', 1][1] > 20 and out['USW', 1][2] < 10


def rainfall():
    """After a wet day: how often both temperatures and the rainfall are all the same as the day before."""
    r = {}
    for i, (_, name) in enumerate(KINDS):
        for l, q in (('day 1', [1]), ('day 2', [2]), ('days 5-25', list(range(5, 26)))):
            c = D['rain'][i, q].sum(0)
            r[i, l] = c[3] / c[0]
            print(f'{name}, {l}: {c[3]} of {c[0]} = {100 * c[3] / c[0]:.3f}%')
    print(f"ratio of day 1 to days 5-25: volunteers {r[0, 'day 1'] / r[0, 'days 5-25']:.1f}, airports {r[1, 'day 1'] / r[1, 'days 5-25']:.1f}")
    assert r[0, 'day 1'] > 3 * r[0, 'days 5-25'] and r[1, 'day 1'] < 1.5 * r[1, 'days 5-25']


def sort(w):
    """w[2, 2, 15]: own values and neighbours. Which error explains the window best? Position 7 is day t, 6 the day before."""
    me, nb, k = w[0], w[1], np.arange(1, 14)
    off = np.median(me[:, k] - nb[:, k], 1)[:, None]
    a = [k.copy() for _ in range(4)]
    a[0][k == 7] = 6
    a[1][k == 6] = 7
    a[2][k <= 6] += 1
    a[3][k >= 7] -= 1
    return int(np.argmin([np.abs(me[:, k] - nb[:, s] - off).sum() for s in a]))


ERRORS = ('day 1 alone is wrong', 'last day alone is wrong', 'old month one day early', 'new month one day late')


def which_day():
    c = {k: np.bincount([sort(w) for w in D[k].astype(float)], minlength=4) for k in ('first', 'mid')}
    x = c['first'] - c['mid'] * D['first_pairs'] / D['mid_pairs']
    print('repeats sorted:', c['first'].sum(), 'on day 1,', c['mid'].sum(), 'on days 12-18; surplus', x.round().astype(int))
    print('shares:', ', '.join(f'{e} {v:.0f}%' for e, v in zip(ERRORS, 100 * x / x.sum())))
    assert x.min() > 0 and x[:2].sum() / x.sum() > .5


def planted():
    """Put each error into ordinary months and see how often it is recognised."""
    hit = np.zeros((4, 4), int)
    for n, w in enumerate(D['plain'].astype(float)):
        g, w, o = n % 4, w.copy(), w[0]
        if g == 0:
            w[0][:, 7] = o[:, 6]
        elif g == 1:
            w[0][:, 6] = o[:, 7]
        elif g == 2:
            w[0][:, :7] = o[:, 1:8]
        else:
            w[0][:, 7:] = o[:, 6:14]
        hit[g, sort(w)] += 1
    p = 100 * np.diag(hit) / hit.sum(1)
    print('planted errors recognised:', ', '.join(f'{e} {v:.0f}%' for e, v in zip(ERRORS, p)))
    assert p.min() > 65


def compare(num, den, rng):
    """Change on a holiday against the days 7 and 14 days before and after, and on Sundays against Tuesday to Thursday, with 95% intervals over years."""
    r = np.where(den > 0, num / np.maximum(den, 1), np.nan)
    anyhol = np.any(list(HOL.values()), 0)
    near = anyhol | np.r_[False, anyhol[:-1]]
    out = {}
    for name, h in HOL.items():
        a, b = [], []
        for t in np.flatnonzero(h):
            c = [t + s for s in (-14, -7, 7, 14) if 0 <= t + s < N and not near[t + s]]
            a.append(r[t]), b.append(np.nanmean(r[c]))
        out[name] = np.array(a), np.array(b)
    q = [(YEAR == y) & ~near for y in range(Y0, Y1)]
    out['Sunday'] = np.array([np.nanmean(r[g & (WD == 6)]) for g in q]), np.array([np.nanmean(r[g & (WD >= 1) & (WD <= 3)]) for g in q])
    res = {}
    for k, (a, b) in out.items():
        g = np.isfinite(a) & np.isfinite(b)
        a, b = a[g], b[g]
        s = rng.integers(0, len(a), (4000, len(a)))
        res[k] = 100 * np.r_[a.mean() / b.mean() - 1, np.percentile(a[s].mean(1) / b[s].mean(1) - 1, [2.5, 97.5])]
    return res


def holidays():
    res = {}
    for kind, name in KINDS:
        for j, what in ((0, 'gaps'), (1, 'repeats'), (3, 'multiples of 5')):
            for day, v in compare(*D[kind][j].astype(float), np.random.default_rng(1)).items():
                res[kind, what, day] = v
                print(f'{name}, {day}, {what}: {v[0]:+.1f}% ({v[1]:+.1f} to {v[2]:+.1f})')
    print(f"volunteers, gaps at Christmas: {1 + res['USC', 'gaps', 'Christmas'][0] / 100:.1f} times the usual share")
    for day in ('Christmas', 'Thanksgiving', 'Independence Day', 'Sunday'):
        assert res['USC', 'gaps', day][1] > 20 and res['USC', 'repeats', day][1] < 0 < res['USC', 'repeats', day][2] + 5
    assert res['USC', 'repeats', 'New Year'][1] > 20


def made_up():
    """Made-up temperatures in which 2% of the stations repeat the day before at Christmas."""
    for p in (0, .02):
        rng = np.random.default_rng(1)
        num, den = np.zeros(N), np.zeros(N)
        T = np.zeros((400, 2))
        e = np.zeros((400, 2))
        for t in range(N):
            e = .7 * e + rng.normal(size=(400, 2)) * .5 + rng.normal()
            new = np.rint(60 + 20 * np.cos(2 * np.pi * (t - 200) / 365.25) + 6 * e - np.array([0, 20]))
            if HOL['Christmas'][t]:
                new = np.where((rng.random(400) < p)[:, None], T, new)
            num[t], den[t] = (new == T).all(1).sum(), 400
            T = new
        v = compare(num, den, rng)['Christmas']
        print(f'made-up data, {p:.0%} repeat at Christmas: {v[0]:+.0f}% ({v[1]:+.0f} to {v[2]:+.0f})')
        assert (v[1] > 0) == (p > 0)


if __name__ == '__main__':
    print('stations:', int(D['USC_stations']), 'volunteers,', int(D['USW_stations']), 'airports')
    for f in (first_of_month, rainfall, which_day, planted, holidays, made_up):
        f()
