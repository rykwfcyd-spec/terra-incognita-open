"""Count values around round numbers and around daily records.

python build.py us_temps.npz        (us_temps.npz comes from ../hidden-celsius/extract.py)
"""
import sys
import numpy as np

TAIL = np.array([.001, .003, .01, .03, .1, .3, .6])
X = np.arange(-15, 7)
LAG, PRIOR = 7, 30
FIRST = np.array([0, 31, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335])


def group(coop, year):
    """0-2: volunteers until 1949, 1950-84, from 1985. 3-4: airports and similar until 1991, from 1998 (automatic)."""
    if coop:
        return np.where(year < 1950, 0, np.where(year < 1985, 1, 2))
    return np.where(year < 1992, 3, np.where(year >= 1998, 4, -1))


def round_numbers(f, month, g, base, out):
    """Counts within 4 °F of both base values, for station-months at the same place in the upper tail."""
    for gi in np.unique(g[g >= 0]):
        for m in range(1, 13):
            v = f[(g == gi) & (month == m)]
            if len(v) < 300:
                continue
            for j, b in enumerate(base):
                t = np.searchsorted(TAIL, np.mean(v >= b + 2)) - 1
                if 0 <= t < len(TAIL) - 1:
                    d = v - b
                    out[gi, t, j] += np.bincount(d[np.abs(d) <= 4] + 4, minlength=9)


def records(f, year, day, g, sign, out):
    """Counts of today's value minus the record of this calendar day (0) and of the days a week before and after (1)."""
    y0 = year.min()
    a = np.full((year.max() - y0 + 1, 366), -999, 'i4')
    a[year - y0, day] = sign * f
    best, n = np.maximum.accumulate(a, 0)[:-1], np.cumsum(a > -999, 0)[:-1]
    gy = np.full(len(a), -1)
    gy[year - y0] = g
    now, gg = a[1:], np.repeat(gy[1:, None], 366, 1)
    ok = (now > -999) & (gg >= 0) & (n >= PRIOR) & (np.roll(n, LAG, 1) >= PRIOR) & (np.roll(n, -LAG, 1) >= PRIOR)
    for j, r in ((0, best), (1, np.roll(best, LAG, 1)), (1, np.roll(best, -LAG, 1))):
        x = (now - r)[ok]
        q = (x >= X[0]) & (x <= X[-1])
        np.add.at(out, (gg[ok][q], j, x[q] - X[0]), 1)


def whole_celsius(f, year):
    """Station-years whose values passed through whole °C: the °F values that cannot occur then are nearly absent."""
    reach = [int(np.rint(c * 1.8 + 32)) for c in range(-80, 80)]
    y = year - year.min()
    return (np.bincount(y, ~np.isin(f, reach)) < .1 * np.bincount(y))[y]


def main(path):
    d = np.load(path)
    x, names = d['x'], d['names']
    key = [n[5:7] if n.startswith('USC') else 'W' + n[6:8] for n in names]     # state, or part of the number for airports
    unit = {s: i for i, s in enumerate(sorted(set(key)))}
    out = {}
    for name, low, base, sign in (('high', 0, (90, 100), 1), ('control', 0, (80, 90), 1), ('low', 1, (42, 32), -1)):
        mile, rec = np.zeros((len(unit), 5, 6, 2, 9), 'i4'), np.zeros((len(unit), 5, 2, len(X)), 'i4')
        z = x[(x['min'] == low) & (x['qc'] == 32)]
        for p in np.split(z, np.flatnonzero(np.diff(z['sid'])) + 1):
            s = p['sid'][0]
            f, date = p['f'].astype(int), p['date']
            ok = ~whole_celsius(f, date // 10000)
            if not ok.any():
                continue
            f, date = f[ok], date[ok]
            year, month = date // 10000, date // 100 % 100
            g, u = group(names[s].startswith('USC'), year), unit[key[s]]
            round_numbers(f, month, g, base, mile[u])
            if name != 'control':
                records(f, year, FIRST[month - 1] + date % 100 - 1, g, sign, rec[u])
        out['round_' + name] = mile
        if name != 'control':
            out['record_' + name] = rec
    np.savez_compressed('data.npz', **out)


if __name__ == '__main__':
    main(*sys.argv[1:])
