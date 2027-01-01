"""Derive one detector from every rule that misreads a calendar table, and scan GHCN-Daily with all of them.

python misread.py scan ghcnd_all.tar.gz out.pkl
"""
import calendar
import pickle
import sys
import tarfile
from concurrent.futures import ProcessPoolExecutor
import numpy as np

N = 372                                                    # 12 x 31 cells, cell = 31*(m-1) + d-1
MONTHS = [calendar.month_abbr[m] for m in range(1, 13)]


def length(leap):
    return [31, 29 if leap else 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]


def valid(leap):
    return [31 * m + d for m, k in enumerate(length(leap)) for d in range(k)]


def from_sequences(dates, cells, leap):
    """The k-th value read (cell cells[k]) was filed under the k-th date. Return true cell -> stored cell."""
    ok, out = set(valid(leap)), np.full(N, -1)
    for stored, true in zip(dates, cells):
        if stored in ok and true in ok:
            out[true] = stored
    return out


def relabel(month=None, day=None, leap=False):
    """Column j of the table holds month month[j]; row i holds day day[i]."""
    month, day = month or list(range(12)), day or list(range(31))
    ok, out = set(valid(leap)), np.full(N, -1)
    for j in range(12):
        for i in range(31):
            stored, true = 31 * j + i, 31 * month[j] + day[i]
            if stored in ok and true in ok:
                out[true] = stored
    return out


def swap(n, a, b):
    p = list(range(n))
    p[a], p[b] = b, a
    return p


def rules(leap):
    v, r = valid(leap), {}
    full = list(range(N))
    byrow = lambda cells: sorted(cells, key=lambda c: (c % 31, c // 31))
    # day and month exchanged
    m = np.array([-1] * N)
    for c in v:
        a, b = c // 31, c % 31
        m[c] = 31 * b + a if b < 12 else c
    r['day-month swap'] = m
    # empty cells read against a list of valid dates, and the reverse
    r['blanks, by day'] = from_sequences(byrow(v), byrow(full), leap)
    r['blanks, by month'] = from_sequences(v, full, leap)
    r['dates with blanks, by day'] = from_sequences(byrow(full), byrow(v), leap)
    r['dates with blanks, by month'] = from_sequences(full, v, leap)
    # the same, with every row of the table read afresh
    row = lambda cells: [[c for c in cells if c % 31 == i] for i in range(31)]
    for k, a, b in (('blanks, row by row', v, full), ('dates with blanks, row by row', full, v)):
        r[k] = np.max([from_sequences(x, y, leap) for x, y in zip(row(a), row(b))], axis=0)
    if leap:
        r['29 February left out'] = from_sequences(v, [c for c in v if c != 59], leap)
    else:
        r['29 February added'] = from_sequences([c for c in valid(True)], v, leap)
    # a table written along one direction and read along the other
    r['read across'] = from_sequences(v, byrow(v), leap)
    r['written across'] = from_sequences(byrow(v), v, leap)
    # labels sorted as text
    text = lambda n: [int(s) - 1 for s in sorted(str(i + 1) for i in range(n))]
    inverse = lambda p: [p.index(i) for i in range(len(p))]
    name = [MONTHS.index(s) for s in sorted(MONTHS)]
    for k, p in (('month numbers sorted as text', text(12)), ('month names sorted', name)):
        r[k], r[k + ', inverse'] = relabel(month=p, leap=leap), relabel(month=inverse(p), leap=leap)
    p = text(31)
    r['days sorted as text'], r['days sorted as text, inverse'] = relabel(day=p, leap=leap), relabel(day=inverse(p), leap=leap)
    # blocks of the month or year exchanged
    r['days 1-10 and 11-20 exchanged'] = relabel(day=[*range(10, 20), *range(10), *range(20, 31)], leap=leap)
    r['days 11-20 and 21-30 exchanged'] = relabel(day=[*range(10), *range(20, 30), *range(10, 20), 30], leap=leap)
    r['days 1-15 and 16-30 exchanged'] = relabel(day=[*range(15, 30), *range(15), 30], leap=leap)
    r['half-years exchanged'] = relabel(month=[*range(6, 12), *range(6)], leap=leap)
    r['days reversed'] = relabel(day=[*range(30, -1, -1)], leap=leap)
    for i in range(12):
        for j in range(i + 1, 12):
            r[f'{MONTHS[i]} and {MONTHS[j]} exchanged'] = relabel(month=swap(12, i, j), leap=leap)
    return r


def shams(leap):
    """Relabellings nobody would make by accident, as many as the rules and with the same numbers of moved cells."""
    rng, r = np.random.default_rng(20270101), {}
    for k, real in enumerate(rules(True)):
        if 'exchanged' in real and real[:3] in MONTHS:      # one pair of months: pair blocks that start mid-month instead
            a, b = sorted(rng.choice(11, 2, replace=False))
            s, p = int(rng.integers(8, 22)), np.arange(N)
            x = [31 * a + s + i for i in range(31)]
            y = [31 * b + s + i for i in range(31)]
            p[x], p[y] = y, x
        elif k % 2:
            p = np.array([31 * i + j for i in rng.permutation(12) for j in range(31)])
        else:
            q = rng.permutation(31)
            p = np.array([31 * i + j for i in range(12) for j in q])
        ok, out = set(valid(leap)), np.full(N, -1)
        for stored in ok:
            if int(p[stored]) in ok:
                out[p[stored]] = stored
        r[f'sham {k}'] = out
    return r


def tables():
    """For each kind of year: maps (rules x valid days) in day-of-year positions, -1 for lost."""
    names = list(dict.fromkeys([*rules(False), *rules(True)])) + list(shams(False))
    out = {}
    for leap in (False, True):
        v = valid(leap)
        pos = np.full(N + 1, -1)
        pos[v] = range(len(v))
        every = {**rules(leap), **shams(leap)}
        out[leap] = np.array([pos[every[n][v]] if n in every else range(len(v)) for n in names])
    return names, out


NAMES, MAPS = tables()


def season(x, normal, leap):
    """z of every rule from the distance to the station's normal for the date. Days are taken as 1/6 independent."""
    maps = MAPS[leap]
    moved = maps != np.arange(len(x))
    gone = np.ones_like(moved)                              # stored days that the rule says hold another day
    for i, m in enumerate(maps):
        gone[i, m[(m >= 0) & ~moved[i]]] = False
    y = np.where(maps >= 0, x[maps], np.nan)
    old, new = np.abs(x - normal), np.abs(y - normal)
    a, b = gone & np.isfinite(old), moved & np.isfinite(new)
    na, nb = a.sum(1), b.sum(1)
    with np.errstate(all='ignore'):
        d = np.where(a, old, 0).sum(1) / na - np.where(b, new, 0).sum(1) / nb
        z = d / (np.nanstd(old) * np.sqrt(6 / na + 6 / nb))
    z[(na < 15) | (nb < 15) | ~np.isfinite(z)] = np.nan
    return z


def normals(ys):
    """{year: normal for every day from the other years, smoothed over 15 days}; needs 8 other years."""
    full = np.full((len(ys), 366), np.nan)
    for i, (y, x) in enumerate(ys.items()):
        full[i, [*range(59), *range(60 if len(x) == 365 else 59, 366)]] = x
    ok = np.isfinite(full)
    s, n = np.where(ok, full, 0), ok.astype(float)
    wide = lambda a: np.apply_along_axis(lambda q: np.convolve(np.r_[q[-7:], q, q[:7]], np.ones(15), 'valid'), -1, a)
    ts, tn, s, n = wide(s.sum(0)), wide(n.sum(0)), wide(s), wide(n)
    out = {}
    for i, (y, x) in enumerate(ys.items()):
        with np.errstate(all='ignore'):
            q = np.where(tn - n[i] >= 120, (ts - s[i]) / (tn - n[i]), np.nan)
        out[y] = q if len(x) == 366 else np.delete(q, 59)
    return out


def zscores(x, leap):
    """x: values of one year. z of every rule from the steps between neighbouring days."""
    maps = MAPS[leap]
    n = len(x)
    moved = maps != np.arange(n)
    touch = moved[:, 1:] | moved[:, :-1]
    step = np.abs(np.diff(x))
    good = np.isfinite(step)
    if good.sum() < 200:
        return None
    sd = step[good].std()
    if sd == 0 or np.mean(step[good] == 0) > .5:            # constant or coarse filler
        return None
    y = np.where(maps >= 0, x[maps], np.nan)
    new = np.abs(np.diff(y, axis=1))
    a, b = touch & good, touch & np.isfinite(new)
    na, nb = a.sum(1), b.sum(1)
    with np.errstate(all='ignore'):
        d = (np.where(a, step, 0).sum(1) / na) - (np.where(b, new, 0).sum(1) / nb)
        z = d / (sd * np.sqrt(1 / na + 1 / nb))
    z[(na < 15) | (nb < 15)] = np.nan
    return z


def parse(raw):
    """{element: {year: array of daily values in 0.1 °C}} and the same for quality flags."""
    out, flag = {}, {}
    for l in raw.split(b'\n'):
        e = l[17:21]
        if e not in (b'TMAX', b'TMIN', b'TAVG') or len(l.rstrip(b'\r')) < 269:
            continue
        y, m = int(l[11:15]), int(l[15:17]) - 1
        leap = calendar.isleap(y)
        k = length(leap)
        o = sum(k[:m])
        v = np.frombuffer(l[21:269], 'S1').reshape(31, 8)[:k[m]]
        x = v[:, :5].copy().view('S5').ravel().astype(float)
        x[x == -9999] = np.nan
        e = e.decode()
        out.setdefault(e, {}).setdefault(y, np.full(sum(k), np.nan))[o:o + k[m]] = x
        flag.setdefault(e, {}).setdefault(y, np.zeros(sum(k), bool))[o:o + k[m]] = v[:, 6] != b' '
    return out, flag


def best(years, z):
    """Largest pooled z over single years, 5 and 20 consecutive records, and everything."""
    n, out = len(years), (np.full(z.shape[1], -np.inf), np.zeros((z.shape[1], 2), int))
    for w in sorted({1, 5, 20, n}):
        if w > n:
            continue
        ok = np.isfinite(z)
        c = np.vstack([np.zeros(z.shape[1]), np.where(ok, z, 0).cumsum(0)])
        k = np.vstack([np.zeros(z.shape[1]), ok.cumsum(0)])
        s, q = c[w:] - c[:-w], k[w:] - k[:-w]
        with np.errstate(all='ignore'):
            s = np.where(q >= max(1, w // 2), s / np.sqrt(q), -np.inf)
        i = s.argmax(0)
        t = s[i, range(s.shape[1])]
        better = t > out[0]
        out[0][better] = t[better]
        out[1][better] = np.array([[years[a], years[a + w - 1]] for a in i])[better]
    return out


def station(job):
    name, raw = job
    data, _ = parse(raw)
    found = []
    for e, ys in data.items():
        normal = normals(ys)
        rows = [(y, z, season(ys[y], normal[y], calendar.isleap(y)))
                for y in sorted(ys) if (z := zscores(ys[y], calendar.isleap(y))) is not None]
        for k, kind in enumerate(('step', 'season'), 1):
            if rows:
                score, when = best([q[0] for q in rows], np.array([q[k] for q in rows]))
                found.append((name, e, kind, len(rows), score.astype('f4'), when.astype('i2')))
    return found


def scan(src, dst):
    def jobs():
        with tarfile.open(src, 'r|gz') as t:
            for m in t:
                if m.name.endswith('.dly'):
                    yield m.name.rsplit('/', 1)[-1][:-4], t.extractfile(m).read()
    out, batch = [], []
    with ProcessPoolExecutor(28) as pool:
        for i, j in enumerate(jobs()):
            if b'TM' in j[1] or b'TAVG' in j[1]:
                batch.append(j)
            if len(batch) == 1500:
                for r in pool.map(station, batch, chunksize=10):
                    out += r
                batch = []
                print(i, len(out), flush=True)
        for r in pool.map(station, batch, chunksize=10):
            out += r
    pickle.dump((NAMES, out), open(dst, 'wb'))


if __name__ == '__main__' and sys.argv[1:2] == ['scan']:
    scan(*sys.argv[2:])
