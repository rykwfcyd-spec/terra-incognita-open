"""Compare the candidates of misread.py with neighbouring stations and write data.npz and misfiled.csv.

python misread.py scan ghcnd_all.tar.gz scan.pkl
python build.py scan.pkl ghcnd_all.tar.gz ghcnd-stations.txt ghcnd-inventory.txt FOLDER

FOLDER receives the .dly files of the candidates and their neighbours, about 4 GB.
"""
import calendar
import collections
import csv
import pickle
import re
import sys
import tarfile
import warnings
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path
import numpy as np
import misread as M

warnings.simplefilter('ignore', RuntimeWarning)
SHAM = np.array([n.startswith('sham') for n in M.NAMES])
PAIR = re.compile(r'(\w{3}) and (\w{3}) exchanged')


def summary(scan):
    """Per series and kind of score: station, element, kind, records, best rule, its score, best sham score, years."""
    out = []
    for name, e, kind, n, score, when in scan:
        s = np.where(np.isfinite(score), score, -99)
        k = int(np.where(SHAM, -99, s).argmax())
        out.append((name, e, kind, n, k, s[k], s[SHAM].max(), *when[k]))
    return out


def candidates(rows):
    return [(r[0], r[1], r[7], *(M.MONTHS.index(x) for x in PAIR.match(M.NAMES[r[4]]).groups()))
            for r in rows if r[5] > 3 and r[5] - max(r[6], 0) > 1 and r[7] == r[8] and PAIR.match(M.NAMES[r[4]])]


def places(stations):
    return {l[:11]: (float(l[12:20]), float(l[21:30]), l[38:71].strip()) for l in open(stations, encoding='utf-8')}


def neighbours(jobs, where, inventory):
    """Up to 15 stations within 300 km that cover the year and span at least 12 years, nearest first."""
    inv = collections.defaultdict(dict)
    for l in open(inventory):
        if l[31:35] in ('TMAX', 'TMIN', 'TAVG'):
            inv[l[31:35]][l[:11]] = int(l[36:40]), int(l[41:45])
    grid = {e: (list(d), np.array([where[n][:2] for n in d]), np.array(list(d.values()))) for e, d in inv.items()}
    out = collections.defaultdict(dict)
    for c, e, y, _, _ in jobs:
        names, p, span = grid[e]
        d = np.hypot((p[:, 0] - where[c][0]) * 111, (p[:, 1] - where[c][1]) * 111 * np.cos(np.radians(where[c][0])))
        ok = (d < 300) & (span[:, 0] <= y) & (span[:, 1] >= y) & (span[:, 1] - span[:, 0] >= 12)
        for i in np.argsort(np.where(ok, d, 1e9))[:16]:
            if ok[i] and names[i] != c:
                out[c][names[i]] = d[i]
    return {c: sorted(v, key=v.get) for c, v in out.items()}


def months(x, y):
    k, out = M.length(calendar.isleap(y)), np.full((12, 31), np.nan)
    for m in range(12):
        out[m, :k[m]] = x[sum(k[:m]):sum(k[:m + 1])]
    return out


def correlation(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    return np.corrcoef(a[ok], b[ok])[0, 1] if ok.sum() >= 20 and a[ok].std() > 0 and b[ok].std() > 0 else np.nan


def compare(folder, near, c, e, y):
    """Own months, neighbours' mean daily departure from their monthly means, neighbours' monthly means, flags."""
    data, flags = M.parse((folder / f'{c}.dly').read_bytes())
    if y not in data.get(e, {}):
        return None
    other = []
    for n in near.get(c, []):
        o = M.parse((folder / f'{n}.dly').read_bytes())[0].get(e, {})
        if y in o and np.isfinite(o[y]).sum() >= 150:
            other.append(months(o[y], y))
        if len(other) == 10:
            break
    if len(other) < 2:
        return None
    return (months(data[e][y], y), np.nanmean([o - np.nanmean(o, 1)[:, None] for o in other], 0),
            np.nanmedian([np.nanmean(o, 1) for o in other], 0), months(flags[e][y].astype(float), y) > 0)


def table(folder, near, job):
    r = compare(folder, near, *job[:3])
    return None if r is None else [[correlation(r[0][i], r[1][j]) for j in range(12)] for i in range(12)]


def rain(path, y):
    out = np.full((12, 31), np.nan)
    for l in open(path, 'rb'):
        if l[17:21] == b'PRCP' and int(l[11:15]) == y:
            m = int(l[15:17])
            for d in range(calendar.monthrange(y, m)[1]):
                if (v := int(l[21 + 8 * d:26 + 8 * d])) != -9999:
                    out[m - 1, d] = v
    return out


def planted(folder, name):
    """Put every rule into one intact year of the daily lows: found, and found with the right rule."""
    rng = np.random.default_rng(int.from_bytes(name.encode()[-6:], 'little'))
    ys = M.parse((folder / f'{name}.dly').read_bytes())[0].get('TMIN', {})
    if len(ys) < 15:
        return []
    normal = M.normals(ys)
    good = [y for y in ys if np.isfinite(ys[y]).sum() >= 350 and np.isfinite(normal[y]).all()]
    if not good:
        return []
    y = int(rng.choice(good))
    x, leap, out = ys[y], calendar.isleap(y), []
    for k in [-1, *np.nonzero(~SHAM)[0]]:
        v = x
        if k >= 0:
            m = M.MAPS[leap][k]
            if (m == np.arange(len(x))).all():
                continue
            v = np.full(len(x), np.nan)
            v[m[m >= 0]] = x[m >= 0]
        found = right = False
        for z in (M.zscores(v, leap), M.season(v, normal[y], leap)):
            if z is not None:
                z = np.where(np.isfinite(z), z, -99)
                b = int(np.where(SHAM, -99, z).argmax())
                hit = z[b] > 3 and z[b] - max(z[SHAM].max(), 0) > 1
                found, right = found or hit, right or (hit and b == k)
        out.append((k, found, right))
    return out


def main(scan, archive, stations, inventory, folder):
    from check import misfiled
    folder, where = Path(folder), places(stations)
    rows = summary(pickle.load(open(scan, 'rb'))[1])
    jobs = candidates(rows)
    near = neighbours(jobs, where, inventory)
    want = {j[0] for j in jobs} | {n for v in near.values() for n in v}
    if missing := {n for n in want if not (folder / f'{n}.dly').exists()}:
        with tarfile.open(archive, 'r|gz') as t:
            for m in t:
                if (n := m.name.rsplit('/', 1)[-1])[:-4] in missing:
                    (folder / n).write_bytes(t.extractfile(m).read())
    with ProcessPoolExecutor() as pool:
        tables = list(pool.map(partial(table, folder, near), jobs, chunksize=4))
        sample = np.random.default_rng(3).choice(sorted(want), 900, replace=False)
        plants = np.array([r for q in pool.map(partial(planted, folder), sample) for r in q], int)
    both = [(j, t) for j, t in zip(jobs, tables) if t is not None]
    d = dict(station=np.array([r[0] for r in rows]), element=np.array([r[1] for r in rows]), kind=np.array([r[2] for r in rows]),
             records=np.array([r[3] for r in rows], 'i2'), rule=np.array([r[4] for r in rows], 'u1'),
             score=np.array([r[5] for r in rows], 'f2'), sham=np.array([r[6] for r in rows], 'f2'),
             c_station=np.array([j[0] for j, _ in both]), c_element=np.array([j[1] for j, _ in both]),
             c_year=np.array([j[2] for j, _ in both], 'i2'), c_pair=np.array([j[3:] for j, _ in both], 'i1'),
             c_fit=np.array([t for _, t in both], 'f4'), planted=plants)
    found = sorted({(c, y): (p, q) for c, _, y, p, q, *_ in misfiled(d)[1]}.items())
    parts = collections.defaultdict(list)
    for (c, y), _ in found:
        for e in ('TMAX', 'TMIN'):
            for k, v in zip(('own', 'near', 'mean', 'flag'), compare(folder, near, c, e, y)):
                parts[k].append(v)
        wet = [r for n in near[c] if np.isfinite(r := rain(folder / f'{n}.dly', y)).sum() > 200]
        parts['rain'].append(rain(folder / f'{c}.dly', y))
        parts['wet'].append(np.nanmean([np.where(np.isfinite(r), r > 0, np.nan) for r in wet], 0) if len(wet) >= 3 else np.full((12, 31), np.nan))
    for k, v in parts.items():
        v = np.array(v)
        d['f_' + k] = v if k == 'flag' else v.astype('f4')
    d['f_station'], d['f_year'] = np.array([c for (c, _), _ in found]), np.array([y for (_, y), _ in found])
    d['f_pair'], d['f_name'] = np.array([p for _, p in found]), np.array([where[c][2] for (c, _), _ in found])
    np.savez_compressed('data.npz', **d)
    with open('misfiled.csv', 'w', newline='\n', encoding='utf-8') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(('GHCN', 'station', 'year', 'filed_under', 'belongs_to'))
        for i, ((c, y), (a, b)) in enumerate(found):
            own = np.isfinite(d['f_own'][2 * i:2 * i + 2]).any((0, 2))
            w.writerows((c, where[c][2], y, M.MONTHS[p], M.MONTHS[q]) for p, q in ((a, b), (b, a)) if own[p])


if __name__ == '__main__':
    main(*sys.argv[1:])
