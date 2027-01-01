"""Recompute the results from data.npz: the rules on made-up weather, the scan, the comparison with neighbours, and the rain."""
import csv
import re
from pathlib import Path
import numpy as np
import misread as M

HERE = Path(__file__).resolve().parent
D = np.load(HERE / 'data.npz') if (HERE / 'data.npz').exists() else {}     # build.py imports misfiled() before the file exists
NAMES = np.array(M.NAMES)
SHAM = np.array([n.startswith('sham') for n in NAMES])
RO = {'ROE00100829', 'ROE00100898', 'ROE00108889', 'ROE00100900', 'ROE00100901', 'ROE00100902', 'ROE00100903', 'ROE00100904',
      'ROE00100905', 'ROM00015280'}                        # the ten independent series of ../shifted-table


def made_up():
    """A rule planted in artificial weather is undone by its own map, and the Romanian rule moves July 31 to December 31."""
    rng, n = np.random.default_rng(1), 365
    e = np.zeros(n)
    for i in range(1, n):
        e[i] = .7 * e[i - 1] + rng.normal(0, 25)
    x = 100 - 120 * np.cos(2 * np.pi * (np.arange(n) - 20) / n) + e
    for name in ('day-month swap', 'blanks, row by row', 'read across', 'written across', 'half-years exchanged', 'Jan and Jul exchanged'):
        m = M.MAPS[False][M.NAMES.index(name)]
        v = np.full(n, np.nan)
        v[m[m >= 0]] = x[m >= 0]
        assert np.array_equal(v[m[m >= 0]], x[m >= 0])
        z = M.season(v, x - e, False) if 'exchanged' in name else M.zscores(v, False)
        assert NAMES[np.nanargmax(np.where(SHAM, np.nan, z))] == name, name
    v = M.valid(False)
    m = M.MAPS[False][M.NAMES.index('blanks, row by row')]
    assert v[m[v.index(31 * 6 + 30)]] == 31 * 11 + 30
    print(f"{(~SHAM).sum()} rules, {SHAM.sum()} shams; each planted rule is recovered in made-up weather")


def scan():
    step = D['kind'] == 'step'
    print(f"scan: {len(set(D['station']))} stations, {step.sum()} series, {D['records'][step].sum()} station-years per element")
    low = step & (D['element'] == 'TMIN')
    for s in sorted(RO):
        i = np.nonzero(low & (D['station'] == s))[0][0]
        assert NAMES[D['rule'][i]] == 'blanks, row by row'
    i = [np.nonzero(low & (D['station'] == s))[0][0] for s in RO]
    print(f"Romania: right rule on top in {len(i)} of 10 series, score {D['score'][i].min():.1f} to {D['score'][i].max():.1f}, "
          f"shams at most {D['sham'][i].max():.1f}")
    print(f"largest sham score anywhere: {D['sham'][step].max():.1f}; series whose best rule exceeds it: {(D['score'][step] > D['sham'][step].max()).sum()}")


def sensitivity():
    p, out = D['planted'], {}
    for k in np.unique(p[:, 0]):
        name = 'untouched' if k < 0 else 'two months exchanged' if re.match(r'\w{3} and', NAMES[k]) else str(NAMES[k])
        out.setdefault(name, []).append(p[p[:, 0] == k, 1:])
    out = {n: np.concatenate(v).mean(0) for n, v in out.items()}
    for n, (found, right) in out.items():
        print(f"planted for one year: {n}: found {100 * found:.1f}%, right rule {100 * right:.1f}%")
    print(f"years per rule: {(p[:, 0] == -1).sum()}; median over the kinds of error: {100 * np.median([v[1] for n, v in out.items() if n != 'untouched']):.0f}%")
    return out


def fit(r, pairs):
    """Smallest correlation with the named month, or -1 unless each side beats its own month by 0.3."""
    v = [(r[p, q], r[p, p]) for p, q in pairs if np.isfinite(r[p, p]) and np.isfinite(r[p, q])]
    return min((new if new - old >= .3 else -1) for new, old in v) if v else np.nan


def misfiled(d=D):
    """Threshold: fewer than one candidate expected by chance, judged from the same sheets compared with ten unrelated months."""
    got, null = [], []
    for i, (r, (a, b)) in enumerate(zip(d['c_fit'], d['c_pair'])):
        s = fit(r, ((a, b), (b, a)))
        if np.isfinite(s):
            got.append((i, s))
        null += [v for c in range(12) if c not in (a, b) for p in (a, b) if np.isfinite(v := fit(r, ((p, c),)))]
    null = np.array(null)
    cut = next(c / 100 for c in range(50, 100) if (null >= c / 100).mean() * len(got) < 1)
    keep = [(str(d['c_station'][i]), str(d['c_element'][i]), int(d['c_year'][i]), *map(int, d['c_pair'][i]), s) for i, s in got if s >= cut]
    return dict(candidates=len(got), null=len(null), cut=cut, chance=(null >= cut).mean() * len(got)), keep


def matches():
    about, keep = misfiled()
    print(f"candidates {about['candidates']}, comparisons with unrelated months {about['null']}, threshold {about['cut']:.2f}, expected by chance {about['chance']:.2f}")
    print(f"passed: {len(keep)} series in {len({(k[0], k[2]) for k in keep})} station-years")
    assert {(k[0], k[2]) for k in keep} == set(zip(D['f_station'].tolist(), D['f_year'].tolist()))
    return keep


def correlation(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    return np.corrcoef(a[ok], b[ok])[0, 1]


def sheets():
    """Every sheet: index, month it is filed under, month it belongs to."""
    return [(i, p, q) for i, (a, b) in enumerate(D['f_pair']) for p, q in ((a, b), (b, a)) if np.isfinite(D['f_own'][2 * i:2 * i + 2, p]).any()]


def both_temperatures():
    """The detector saw each element separately. Here the highs and lows of every sheet are compared with all twelve months."""
    values = flagged = first = tests = unused = 0
    used = {(k[0], e, k[2]) for k in misfiled()[1] for e in (('TMAX', 'TMIN') if k[1] == 'TAVG' else (k[1],))}    # a mean is made of both
    rows = list(csv.reader(open(HERE / 'misfiled.csv', encoding='utf-8')))[1:]
    listed = [(D['f_station'][i], D['f_name'][i], str(D['f_year'][i]), M.MONTHS[p], M.MONTHS[q]) for i, p, q in sheets()]
    assert [tuple(r) for r in rows] == listed
    for i, p, q in sheets():
        text = []
        for e in (0, 1):
            own, near = D['f_own'][2 * i + e], D['f_near'][2 * i + e]
            r = [correlation(own[p], near[m]) for m in range(12)]
            first, tests = first + (np.argmax(r) == q), tests + 1
            unused += (str(D['f_station'][i]), ('TMAX', 'TMIN')[e], int(D['f_year'][i])) not in used
            values += np.isfinite(own[p]).sum()
            flagged += (D['f_flag'][2 * i + e, p] & np.isfinite(own[p])).sum()
            mean = D['f_mean'][2 * i + e]
            text.append(f"{'high' if e == 0 else 'low'} {np.nanmean(own[p]) / 10:.1f} (neighbours {mean[p] / 10:.1f} / {mean[q] / 10:.1f}), r {r[p]:.2f} -> {r[q]:.2f}")
        print(f"{D['f_name'][i]} {D['f_year'][i]} {M.MONTHS[p]} holds {M.MONTHS[q]}: " + '; '.join(text))
    print(f"{len(sheets())} sheets; named month fits best of twelve in {first} of {tests} comparisons, {unused} of them with an element that had not passed the threshold")
    print(f"{values} temperatures under a wrong month, {flagged} flagged ({100 * flagged / values:.0f}%)")
    assert first == tests


def rainfall():
    """Chance that a rainy day of the sheet was wetter at the neighbours than a dry one. Rain played no part in the search."""
    first = tests = 0
    for i, p, q in sheets():
        own, wet, auc = D['f_rain'][i, p], D['f_wet'][i], []
        for m in range(12):
            ok = np.isfinite(own) & np.isfinite(wet[m])
            a, b = wet[m][ok & (own > 0)], wet[m][ok & (own == 0)]
            auc.append(np.mean((a[:, None] > b) + .5 * (a[:, None] == b)) if len(a) >= 3 and len(b) >= 3 else np.nan)
        if np.isfinite(auc[q]) and np.isfinite(auc[p]):
            tests, first = tests + 1, first + (np.nanargmax(auc) == q)
            print(f"rain {D['f_name'][i]} {M.MONTHS[p]}: own month {auc[p]:.2f}, named month {auc[q]:.2f}, rank {1 + int((np.array(auc) > auc[q]).sum())} of 12")
    print(f"rain: named month fits best in {first} of {tests} sheets with three or more rainy days")


if __name__ == '__main__':
    made_up()
    scan()
    sensitivity()
    matches()
    both_temperatures()
    rainfall()
