"""Count the values behind data.npz.

python build.py us_temps.npz phr202506.psv ghcnd-stations.txt

us_temps.npz comes from extract.py. phr202506.psv is NOAA's station history in the copy of 2025-08-01:
https://web.archive.org/web/20250801145247id_/https://www.ncei.noaa.gov/access/homr/file/phr.psv.zip
"""
import csv
import sys
import warnings
import numpy as np

KIND = ['MXMN', 'MMTS', 'NIMBUS']
SPLIT = '31151'     # the history is sorted by SOURCE_ID as text; the predictions were fixed when only the rows up to here were at hand
ERA = [(1960, 1980), (1980, 1984), (1984, 1987), (1987, 1990), (1990, 1998), (1998, 2006), (2006, 2012), (2012, 2020), (2020, 2026)]


def stripe(g):
    """Share of 0.1 °C steps per value of (F-32) mod 9, relative to the mean, when g turns 0.1 °C into tenths of °F."""
    n = np.zeros(9)
    for k in range(450):
        n[(g(k) + 5) // 10 % 9] += 1
    return n / n.mean() - 1


S = np.array([stripe(g) for g in (lambda k: k * 18 // 10, lambda k: (k * 18 + 5) // 10, lambda k: -(-k * 18 // 10))])


def history(path):
    day = lambda s: int(s[6:10] + s[:2] + s[3:5]) if len(s) == 10 else 99999999
    h, late = {}, {}
    for r in csv.DictReader(open(path, encoding='utf-8'), delimiter='|'):
        g = r['GHCND_ID']
        late[g] = late.get(g, True) and r['SOURCE_ID'] > SPLIT
        if r['ELEMENT'] == 'TEMP' and r['DATA_PROGRAM'] == 'COOP SOD' and g.startswith('USC'):
            h.setdefault(g, []).append((day(r['BEGIN_DATE']), day(r['END_DATE']), r['EQUIPMENT']))
    for s, l in h.items():
        l.sort()
        m = []
        for a, b, e in l:
            if m and m[-1][2] == e and a <= m[-1][1] + 1:
                m[-1] = (m[-1][0], max(b, m[-1][1]), e)
            else:
                m.append((a, b, e))
        h[s] = m
    return h, late


def months(d, n):
    m = d // 10000 * 12 + d // 100 % 100 - 1 + n
    return m // 12 * 10000 + (m % 12 + 1) * 100 + d % 100


def between(p, a, b):
    q = p[(p['date'] >= a) & (p['date'] <= b)]
    return [q['f'][q['min'] == m].astype(int) for m in (0, 1)]


def hist(f):
    return np.bincount(np.clip(f, -20, 115) + 20, minlength=136)


def shifts(data, pos):
    """Change of the difference to the neighbours at stations whose stripe moved, and at stations where it did not."""
    warnings.filterwarnings('ignore')
    L = np.log1p(.95 * S)
    y0, n, names = 1986, 300, list(data)
    M = np.full((len(names), 2, n), np.nan)
    moved, still = [], []
    for i, s in enumerate(names):
        x = data[s]
        x = x[(x['date'] >= y0 * 10000) & (x['date'] < (y0 + n // 12) * 10000)]
        if len(x) < 3000:
            continue
        m = (x['date'] // 10000 - y0) * 12 + x['date'] // 100 % 100 - 1
        for j in (0, 1):
            q = x['min'] == j
            c = np.bincount(m[q], minlength=n)
            M[i, j] = np.where(c >= 20, np.bincount(m[q], x['f'][q], minlength=n) / np.maximum(c, 1), np.nan)
        r = (x['f'].astype(int) - 32) % 9
        a = np.c_[np.zeros(3), np.cumsum([np.bincount(m, L[c][r], minlength=n) for c in range(3)], 1)]
        b = a[:, -1:] - a
        gain = a.max(0) + b.max(0) - a[:, -1].max()
        gain[(a.argmax(0) == b.argmax(0)) | (a.max(0) < 8) | (b.max(0) < 8)] = 0
        gain[:36] = gain[n - 36:] = 0
        t = int(gain.argmax())
        if gain[t] > 12:
            moved.append((i, t, int(a[:, t].argmax()), int(b[:, t].argmax())))
        elif a[0, -1] > 25 and a[:, -1].argmax() == 0 and gain[t] < 4:
            still.append(i)
    A = M - np.tile(np.nanmean(M.reshape(len(names), 2, -1, 12), 2), (1, 1, n // 12))
    P = np.array([pos.get(s, (99, 999)) for s in names])

    def step(i, t):
        d = np.hypot(P[:, 0] - P[i, 0], (P[:, 1] - P[i, 1]) * np.cos(np.radians(P[i, 0])))
        o = np.argsort(d)[1:60]
        o, w = o[d[o] < 1.5], np.arange(max(0, t - 48), min(n, t + 48))
        out = []
        for j in (0, 1):
            df = A[i, j, w] - A[o][:, j, w]
            a, b = df[:, w < t - 3], df[:, w >= t + 3]
            ok = (np.isfinite(a).sum(1) >= 18) & (np.isfinite(b).sum(1) >= 18)
            if ok.sum() < 4:
                return None
            out.append(np.median(np.nanmean(b[ok], 1) - np.nanmean(a[ok], 1)))
        return np.mean(out)
    rng = np.random.default_rng(1)
    keep = lambda l: np.array([v for v in l if v is not None], 'f4')
    sign = [(step(i, t), 1 if b == 1 else -1) for i, t, a, b in moved if {a, b} == {0, 1}]
    return keep([None if v is None else v * s for v, s in sign]), keep([step(i, int(rng.integers(48, n - 48))) for i in still])


def main(temps, phr, stations):
    d = np.load(temps)
    names, x = d['names'], d['x']
    coop = np.array([n.startswith('USC') for n in names])
    x = x[(x['qc'] == 32) & coop[x['sid']] & (x['date'] >= 19480101)]
    cut = np.r_[0, np.flatnonzero(np.diff(x['sid'])) + 1, len(x)]
    data = {names[x['sid'][a]]: x[a:b] for a, b in zip(cut[:-1], cut[1:])}
    h, late = history(phr)
    seg, kind, seg_late, swap, swap_kind, swap_late, warm, cold, st_late = ([] for _ in range(9))
    seg_id, seg_from, seg_to, st_id = ([] for _ in range(4))
    profile = np.zeros((2, 2, 20, 9), 'i8')
    for s, l in h.items():
        if s not in data:
            continue
        p, z = data[s], late[s]
        for a, b, e in l:
            lo, hi = months(max(a, 19600101), 6), months(min(b, 20261201), -3)
            q = between(p, lo, hi)
            if e in KIND and min(map(len, q)) >= 1000:
                seg.append([hist(v) for v in q]), kind.append(KIND.index(e)), seg_late.append(z)
                seg_id.append(s), seg_from.append(lo), seg_to.append(hi)
        for (a, b, e), (a2, b2, e2) in zip(l[:-1], l[1:]):
            if (e, e2) not in (('MXMN', 'MMTS'), ('MMTS', 'NIMBUS')) or a2 > months(b, 1):
                continue
            j, half = int(e == 'MMTS'), np.zeros((20, 9), int)
            for i in range(20):
                lo, hi = months(a2, 6 * (i - 10)), months(a2, 6 * (i - 9)) - 1
                if lo >= a and hi <= min(b2, 20261201):
                    half[i] = np.bincount((np.concatenate(between(p, lo, hi)) - 32) % 9, minlength=9)
            profile[j, int(z)] += half
            swap.append(half[9:11]), swap_kind.append(j), swap_late.append(z)
        m = [np.concatenate(between(p, max(months(a, 6), 19880101), min(months(min(b, 20261201), -3), 20101231))) for a, b, e in l if e == 'MMTS']
        f = np.concatenate(m) if m else np.zeros(0, int)
        if (f >= 0).sum() >= 4000:
            warm.append(np.bincount((f[f >= 0] - 32) % 9, minlength=9))
            cold.append(np.bincount(-f[(f < 0) & (f >= -36)], minlength=37)[1:])
            st_late.append(z), st_id.append(s)
    era = np.array([[hist(q['f'][(q['min'] == 0) & (q['date'] >= a * 10000) & (q['date'] < b * 10000)].astype(int)) for a, b in ERA]
                    for q in data.values()]).sum(0)
    pos = {l[:11]: (float(l[12:20]), float(l[21:30])) for l in open(stations, encoding='utf-8') if l[:3] == 'USC'}
    moved, still = shifts(data, pos)
    np.savez_compressed('data.npz', seg=np.array(seg, 'u2'), kind=np.array(kind, 'u1'), seg_late=np.array(seg_late), swap=np.array(swap, 'u2'),
                        swap_kind=np.array(swap_kind, 'u1'), swap_late=np.array(swap_late), profile=profile, warm=np.array(warm, 'u2'),
                        cold=np.array(cold, 'u2'), st_late=np.array(st_late), era=era, moved=moved, still=still,
                        seg_id=np.array(seg_id), seg_from=np.array(seg_from, 'i4'), seg_to=np.array(seg_to, 'i4'), st_id=np.array(st_id))


if __name__ == '__main__':
    main(*sys.argv[1:])
