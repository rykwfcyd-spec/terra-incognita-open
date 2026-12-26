"""Count repeated days, gaps and round values, and cut out the windows used to tell which day is wrong.

python build.py us_temps.npz ghcnd-stations.txt ghcnd_all.tar.gz        (us_temps.npz comes from ../hidden-celsius/extract.py)
"""
import sys
import tarfile
import warnings
import numpy as np

Y0, Y1 = 1950, 2011
DAYS = np.arange(np.datetime64(f'{Y0}-01-01'), np.datetime64(f'{Y1}-01-01'))
N = len(DAYS)
YEAR = DAYS.astype('M8[Y]').astype(int) + 1970
MONTH = DAYS.astype('M8[M]').astype(int) % 12 + 1
DOM = (DAYS - DAYS.astype('M8[M]')).astype(int) + 1
WD = (DAYS.astype(int) + 3) % 7          # Monday 0 ... Sunday 6
MI = (YEAR - Y0) * 12 + MONTH - 1
NONE = -999


def matrix(path, stations, kind):
    d = np.load(path)
    x, names = d['x'], d['names']
    use = np.array([n.startswith(kind) for n in names])
    x = x[use[x['sid']] & (x['date'] >= Y0 * 10000) & (x['date'] < Y1 * 10000)]
    ids, i = np.unique(x['sid'], return_inverse=True)
    y, m, dd = x['date'] // 10000, x['date'] // 100 % 100, x['date'] % 100
    t = ((y - 1970).astype('M8[Y]').astype('M8[M]') + (m - 1)).astype('M8[D]') + (dd - 1)
    T = np.full((len(ids), 2, N), NONE, 'i2')
    T[i, x['min'], (t - DAYS[0]).astype(int)] = x['f']
    keep = (T > NONE).sum((1, 2)) > 2 * 3650
    pos = {l[:11]: (float(l[12:20]), float(l[21:30])) for l in open(stations, encoding='utf-8')}
    P = np.array([pos.get(n, (99., 999.)) for n in names[ids[keep]]])
    T, near = T[keep], []
    for k in range(len(P)):
        g = np.hypot(P[:, 0] - P[k, 0], (P[:, 1] - P[k, 1]) * np.cos(np.radians(P[k, 0])))
        o = np.argsort(g)[1:7]
        near.append(o[g[o] < (1.5 if kind == 'USC' else 4)])
    return T, near


def daily(T):
    """Per day: [gaps, both same as the day before, multiples of 5] as count and base, and both same as two days before."""
    ok = T > NONE
    both = ok.all(1)
    act = np.stack([both[:, MI == m].any(1) for m in range(MI[-1] + 1)], 1)[:, MI]
    out = [((act & ~both).sum(0), act.sum(0))]
    for lag in (1, 2):
        p = both[:, lag:] & both[:, :-lag]
        s = p & (T[:, :, lag:] == T[:, :, :-lag]).all(1)
        out.append((np.r_[np.zeros(lag, int), s.sum(0)], np.r_[np.zeros(lag, int), p.sum(0)]))
    out.append(((ok & (T % 5 == 0)).sum((0, 1)), ok.sum((0, 1))))
    return np.array(out, 'i4')


def rain(path):
    """[volunteers/airports, day of month, k] days after a wet day: all, both temperatures repeated, rain repeated, all three repeated."""
    n = np.zeros((2, 32, 4), 'i8')
    with tarfile.open(path, 'r|gz') as tar:
        for m in tar:
            s = m.name.rsplit('/', 1)[-1]
            if not s.startswith(('USC', 'USW')):
                continue
            v = np.full((3, N), -9999, 'i4')
            for l in tar.extractfile(m).read().split(b'\n'):
                e = {b'TMAX': 0, b'TMIN': 1, b'PRCP': 2}.get(l[17:21])
                if e is None or len(l) < 269 or not Y0 <= int(l[11:15]) < Y1:
                    continue
                a = (np.datetime64(f'{l[11:15].decode()}-{l[15:17].decode()}-01') - DAYS[0]).astype(int)
                x = np.array([int(l[21 + 8 * j:26 + 8 * j]) for j in range(min(31, N - a))])
                g = x != -9999
                v[e, a:a + len(x)][g] = x[g]
            g = (v[:, 1:] != -9999).all(0) & (v[:, :-1] != -9999).all(0) & (v[2, :-1] > 0)
            t = g & (v[:2, 1:] == v[:2, :-1]).all(0)
            r = g & (v[2, 1:] == v[2, :-1])
            for j, z in enumerate((g, t, r, t & r)):
                n[int(s[2] == 'W'), :, j] += np.bincount(DOM[1:][z], minlength=32)
    return n


def windows(T, near):
    """15 days around repeated pairs, own values and median of six neighbours, where the neighbours changed by 5 °F or more in both."""
    F = np.where(T > NONE, T, np.nan).astype('f4')

    def cut(i, t):
        w = np.arange(t - 7, t + 8)
        a = np.stack([F[i][:, w], np.nanmedian(F[near[i]][:, :, w], 0)])
        return a if np.isfinite(a).all() and np.abs(a[1, :, 7] - a[1, :, 6]).min() >= 5 else None
    out = {}
    for name, q in (('first', DOM == 1), ('mid', (DOM >= 12) & (DOM <= 18))):
        q = q.copy()
        q[:8] = q[-8:] = False
        d, l, pairs = np.flatnonzero(q), [], 0
        for i in range(len(T)):
            if len(near[i]) == 6:
                a, b = F[i][:, d], F[i][:, d - 1]
                pairs += (np.isfinite(a) & np.isfinite(b)).all(0).sum()
                l += [c for t in d[(a == b).all(0)] if (c := cut(i, t)) is not None]
        out[name], out[name + '_pairs'] = np.array(l, 'f2'), pairs
    rng, l, d = np.random.default_rng(1), [], np.flatnonzero(DOM == 1)[1:-1]
    while len(l) < 2000:                                   # ordinary months, for testing the sorting
        i, t = int(rng.integers(len(T))), int(rng.choice(d))
        if len(near[i]) == 6 and (c := cut(i, t)) is not None:
            l.append(c)
    out['plain'] = np.array(l, 'f2')
    return out


def main(temps, stations, tar):
    warnings.filterwarnings('ignore')
    out = {'rain': rain(tar)}
    for kind in ('USC', 'USW'):
        T, near = matrix(temps, stations, kind)
        out[kind] = daily(T)
        out[kind + '_stations'] = len(T)
        if kind == 'USC':
            out |= windows(T, near)
    np.savez_compressed('data.npz', **out)


if __name__ == '__main__':
    main(*sys.argv[1:])
