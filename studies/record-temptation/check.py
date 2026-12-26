"""Recompute every number of the README from the counts in data.npz (made by build.py) and test the method on made-up data."""
from pathlib import Path
import numpy as np
from build import X, group, records, round_numbers

D = np.load(Path(__file__).with_name('data.npz'))
NAMES = ['volunteers until 1949', 'volunteers 1950-84', 'volunteers from 1985', 'airports until 1991', 'airports from 1998 (automatic)']
K = np.arange(-4, 5)
FIT = np.abs(K) >= 2


def round_effect(c):
    """c[tail, 2, k]: log ratio of the second base to the first at k = -1, 0, 1, minus a parabola through the values further away."""
    c = c[c.min((1, 2)) >= 20].astype(float)
    d = np.log(c[:, 1]) - np.log(c[:, 0])
    B = np.vander(K, 3).astype(float)
    e = d[:, ~FIT] - d[:, FIT] @ (B[~FIT] @ np.linalg.pinv(B[FIT])).T
    w = 1 / (1 / c[:, 1] + 1 / c[:, 0]).sum(1)
    return w @ e / w.sum()


def record_effect(c):
    """c[2, x]: log ratio of the true record to the records a week away at x = 0, 1, minus a parabola through the values further away."""
    x, c = X[X >= -8], c[:, X >= -8].astype(float)
    d, w = np.log(c[0]) - np.log(c[1]), 1 / np.sqrt(1 / c[0] + 1 / c[1])
    fit = (x <= -2) | (x >= 3)
    return (d - np.polyval(np.polyfit(x[fit], d[fit], 2, w=w[fit]), x))[(x >= 0) & (x <= 1)]


def interval(c, fn, rng):
    u = np.flatnonzero(c.reshape(len(c), -1).sum(1))
    b = np.array([fn(c[rng.choice(u, len(u))].sum(0)) for _ in range(1000)])
    return 100 * np.expm1(np.c_[fn(c.sum(0)), np.percentile(b, [2.5, 97.5], 0).T])


def show(title, key, fn, labels):
    rng, out = np.random.default_rng(1), []
    for g, name in enumerate(NAMES):
        r = interval(D[key][:, g], fn, rng)
        out.append(r)
        print(f'{title}, {name}:', ', '.join(f'{l} {v:+.1f}% [{a:+.1f}, {b:+.1f}]' for l, (v, a, b) in zip(labels, r)))
    return np.array(out)


def ties():
    for key, title in (('record_high', 'record highs'), ('record_low', 'record lows')):
        r = show(title, key, record_effect, ('ties', 'records broken by 1 °F'))
        n = D[key].sum(0)[:, 0]
        print('   ties and records broken by 1 °F, by group:', [(int(a[X == 0][0]), int(a[X == 1][0])) for a in n])
        assert r[:3, 1, 0].max() < 0 and r[1, 1, 2] < 1          # no surplus where the shifted ties would have to go


def hundred():
    a = show('100 against 90', 'round_high', round_effect, ('99', '100', '101'))
    b = show('90 against 80', 'round_control', round_effect, ('89', '90', '91'))
    assert a[1, 1, 2] < 0 and abs(b[1, 0, 0]) > 5


def habit():
    c = D['round_high'][:, 1].sum((0, 1)).astype(float)
    for j, b in enumerate((90, 100)):
        w = c[j]
        print(f'volunteers 1950-84: {b} °F is written {100 * (w[4] / np.exp(np.log(w[[2, 3, 5, 6]]).mean()) - 1):.0f}% more often than the mean of its neighbours within 2 °F')


def made_up():
    """The method on made-up stations: no bias, then 10% of 99 moved to 100 and 20% of ties moved to new records."""
    days = np.arange(np.datetime64('1900-01-01'), np.datetime64('1985-01-01'))
    y = days.astype('M8[Y]').astype(int) + 1970
    m = days.astype('M8[M]').astype(int) % 12 + 1
    doy = (days - days.astype('M8[Y]')).astype(int)
    leap = (days.astype('M8[Y]') + 1).astype('M8[D]') - days.astype('M8[Y]').astype('M8[D]')
    day = np.where((leap.astype(int) == 365) & (m > 2), doy + 1, doy)
    season = np.cos(2 * np.pi * (doy - 200) / 365.25)
    for move, lift in ((0, 0), (.1, .2)):
        res = []
        for seed in range(4):
            rng = np.random.default_rng([seed, int(100 * move)])
            mile, rec = np.zeros((5, 6, 2, 9), 'i8'), np.zeros((5, 2, len(X)), 'i8')
            for s in range(150):
                z, e = rng.normal(size=len(days)), np.zeros(len(days))
                for i in range(1, len(e)):
                    e[i] = .7 * e[i - 1] + .714 * z[i]
                f = np.rint(rng.uniform(66, 80) + 20 * season + 8 * e).astype(int)
                u = rng.random(len(f))
                f = np.where((f % 10 == 9) & (u < .1), f + 1, np.where((f % 10 == 1) & (u < .1), f - 1, f))
                f = np.where((f == 99) & (rng.random(len(f)) < move), 100, f)
                if lift:
                    best = np.full(366, -999)
                    up = rng.random(len(f)) < lift
                    for i, k in enumerate(day):
                        if f[i] == best[k] and up[i]:
                            f[i] += 1
                        best[k] = max(best[k], f[i])
                g = group(True, y)
                round_numbers(f, m, g, (90, 100), mile)
                records(f, y, day, g, 1, rec)
            res.append(np.r_[round_effect(mile[1])[:2], record_effect(rec[1])])
        v = 100 * np.expm1(np.mean(res, 0))
        print(f'made-up data, {move:.0%} of 99 moved, {lift:.0%} of ties moved: 99 {v[0]:+.1f}%, 100 {v[1]:+.1f}%, ties {v[2]:+.1f}%, broken by 1 °F {v[3]:+.1f}%')
        assert (abs(v[2]) < 2.5 and abs(v[3]) < 2.5) if not lift else (v[2] < -14 and v[3] > 14)


if __name__ == '__main__':
    for f in (made_up, ties, hundred, habit):
        f()
    print('all checks passed')
