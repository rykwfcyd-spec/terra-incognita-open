"""Reduce the station files to the counts and sums in data.npz. No temperature is stored.

python build.py TN DLY
TN:  folder with the files TN_STAID000217.txt and so on, from ECA_blend_tn.zip of ECA&D
DLY: folder with the station files ROE00100829.dly and so on, EIE00101859.dly and EI000003969.dly, from GHCN-Daily
"""
import calendar
import sys
from datetime import date, timedelta
from pathlib import Path
import numpy as np
from repair import eca, move, origin, series

DAY = timedelta(1)
CELLS = [t for t, o in origin(1901).items() if o]          # shifted dates of a year without 29 February


def read_eca(lines):
    """{date: (value in 0.1 °C, source, quality)}"""
    out = {}
    for l in lines:
        p = l.split(',')
        if len(p) == 5 and p[2].strip().isdigit() and int(p[3]) != -9999:
            t = int(p[2])
            out[date(t // 10000, t // 100 % 100, t % 100)] = int(p[3]), int(p[1]), int(p[4])
    return out


def read_dly(path, element):
    out = {}
    for l in open(path, encoding='latin-1'):
        if l[17:21] == element:
            y, m = int(l[11:15]), int(l[15:17])
            for d in range(1, calendar.monthrange(y, m)[1] + 1):
                if (v := int(l[13 + 8 * d:18 + 8 * d])) != -9999:
                    out[date(y, m, d)] = v
    return out


def one(row, tn, dly):
    lines = (tn / f"TN_STAID{int(row['STAID']):06d}.txt").read_text(encoding='latin-1').splitlines()
    full, src = read_eca(lines), int(row['SOUID'])
    old = {t: v for t, (v, s, _) in full.items() if s == src}
    a, b = int(row['first_year']), int(row['last_year'])
    new = {}
    for y in range(a, b + 1):
        new.update({date(y, *t): v for t, v in move({(t.month, t.day): v for t, v in old.items() if t.year == y}, y).items()})
    fixed = {t: v for t, (v, s, _) in read_eca(eca(lines, series())).items()}
    assert all(fixed[t] == v for t, v in new.items())
    tx = read_dly(dly / f"{row['GHCN']}.dly", 'TMAX') if row['GHCN'] else {}
    gh = read_dly(dly / f"{row['GHCN']}.dly", 'TMIN') if row['GHCN'] else {}
    years, gap, pairs = [], [], []
    for y in range(a, 2000):
        o, r = origin(y), dict(year=y, STAID=int(row['STAID']))
        empty = [date(y, *t) for t, v in o.items() if v is None]
        shifted = [date(y, *t) for t, v in o.items() if v and date(y, *t) in old]
        # an empty cell can only be judged where the same source has the 28th of that month
        r['empty'] = sum(t.replace(day=28) in old for t in empty)
        r['empty_with_value'] = sum(t in old for t in empty)
        r['empty_not_zero'] = sum(old.get(t, 0) != 0 for t in empty)
        r['empty_other_source'] = sum(t in full and t not in old for t in empty)
        r['shifted'], r['in_period'] = len(shifted), y <= b
        r['valid'] = sum(full[t][2] == 0 for t in shifted)
        r['same_in_ghcn'], r['in_ghcn'] = sum(gh.get(t) == old[t] for t in shifted), sum(t in gh for t in shifted)
        days = [date(y, 1, 1) + k * DAY for k in range(366) if (date(y, 1, 1) + k * DAY).year == y]
        mid = [t for t in days if 5 <= t.day <= 25]
        near = {date(y, *t) for t in o} | {u for t in o if (u := date(y, *t) + DAY).year == y}
        for name, v, q in (('mid', old, mid), ('end_old', old, near), ('end_new', new, near)):
            s = [abs(v[t] - v[t - DAY]) for t in q if t in v and t - DAY in v]
            r['step_' + name], r['steps_' + name] = sum(s), len(s)
        for name, v, q in (('mid', old, mid), ('end_old', old, shifted), ('end_new', new, shifted)):
            s = [v[t] > tx[t] for t in q if t in v and t in tx]
            r['above_' + name], r['pairs_' + name] = sum(s), len(s)
        for m in range(1, 13):
            q = [date(y, m, d) for d in range(1, calendar.monthrange(y, m)[1] + 1)]
            u, w = [old[t] for t in q if t in old], [new[t] for t in q if t in new]
            r[f'bias_{m}'] = np.mean(u) - np.mean(w) if min(len(u), len(w)) >= len(q) - 3 and y <= b else np.nan
        years.append(r)
        if y <= b:
            gap += [abs(old[t] - new[t]) for t in shifted if t in new]
            warm = lambda t: (tx[t] + tx[t - DAY]) / 2 if t in tx and t - DAY in tx else np.nan
            if not calendar.isleap(y):
                pairs.append([[old.get(date(y, *c), np.nan)] + [warm(date(y, m, c[1])) if c[1] <= calendar.monthrange(y, m)[1] else np.nan
                              for m in range(1, 13)] for c in CELLS])
    return years, gap, np.array(pairs, float), {t: old[t] for t in old if t.year <= b}


def galway(tn, dly):
    """Minimum temperature equal to that of the day before, per calendar day, and the fit of the daily change to Dublin."""
    g = {t: v[0] for t, v in read_eca((tn / 'TN_STAID000441.txt').read_text(encoding='latin-1').splitlines()).items()}
    gx, dub = read_dly(dly / 'EIE00101859.dly', 'TMAX'), read_dly(dly / 'EI000003969.dly', 'TMIN')
    same = np.zeros((2, 13, 32, 2), int)
    for i, v in enumerate((g, gx)):
        for t in v:
            if 1861 <= t.year <= 1951 and t - DAY in v:
                same[i, t.month, t.day] += v[t] == v[t - DAY], 1
    fit = np.full((32, 2), np.nan)
    for d in range(1, 32):
        for j in (0, 1):
            p = [(g[t] - g[t - DAY], dub[u] - dub[u - DAY]) for y in range(1861, 1952) if (t := date(y, 7, d)) in g and t - DAY in g
                 and (u := t + j * DAY) in dub and u - DAY in dub]
            if len(p) > 30:
                fit[d, j] = np.corrcoef(np.array(p, float).T)[0, 1]
    return same, fit


def main(tn, dly):
    tn, dly = Path(tn), Path(dly)
    years, gap, pairs, old = [], [], [], {}
    for row in series():
        y, g, p, old[row['STAID']] = one(row, tn, dly)
        years += y
        if row['GHCN']:
            gap += g
            pairs.append(p - np.nanmean(p, 0))          # departures from the station's own mean of that cell
    p = np.concatenate(pairs)
    fit = np.full((len(CELLS), 13), np.nan)
    for c in range(len(CELLS)):
        for m in range(1, 13):
            q = np.isfinite(p[:, c, [0, m]]).all(1)
            if q.sum() > 50:
                fit[c, m] = np.corrcoef(p[q, c, 0], p[q, c, m])[0, 1]
    same, dublin = galway(tn, dly)
    np.savez_compressed('data.npz', **{k: np.array([r[k] for r in years]) for k in years[0]}, gap=np.bincount(gap), fit=fit,
                        twins=old['219'] == old['267'], galway_same=same, galway_fit=dublin)


if __name__ == '__main__':
    main(*sys.argv[1:])
