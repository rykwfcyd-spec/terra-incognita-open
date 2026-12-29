"""Recompute every number of the README from data.npz (made by build.py) and test repair.py on made-up files."""
import calendar
from pathlib import Path
import numpy as np
from build import CELLS, read_eca
from repair import LENGTH, eca, ghcn, move, origin, series

D = np.load(Path(__file__).with_name('data.npz'))
IN = D['in_period']                          # affected years of the eleven series
TEN = IN & (D['STAID'] != 267)               # without Bucharest Filaret, which repeats Baneasa
total = lambda k, q: int(D[k][q].sum())


def misread(year):
    """Write the date of every day into a table of days and months, read it as the rule says, and note where each date ends up."""
    size = [n + (m == 1 and calendar.isleap(year)) for m, n in enumerate(LENGTH)]
    out = {}
    for d in range(1, 32):
        cells = [(m + 1, d) if d <= size[m] else None for m in range(12)]
        dates = [(m + 1, d) for m in range(12) if d <= size[m]]
        out |= dict(zip(dates, cells))
    return out


def rule():
    for y in (1901, 1904):
        r = misread(y)
        assert {t: v for t, v in r.items() if t != v} == origin(y)
        lost = sorted(set(r) - set(r.values()))
        print(y, 'date in the file <- own date:', {t: v for t, v in origin(y).items() if v}, '; empty:', [t for t, v in origin(y).items() if v is None], '; lost:', lost)
    assert len(CELLS) == 21


def empty_cells():
    a, b = IN, ~IN
    print(f"dates that receive an empty cell, {total('empty', a)} in the affected years: {total('empty_with_value', a)} have a value, all of them 0.0; "
          f"{total('empty', b)} from then to 1999: {total('empty_with_value', b)} have a value")
    assert total('empty_not_zero', a) == 0 and total('empty_with_value', b) == total('empty', b)
    q = a & (D['empty_with_value'] > 0)
    assert set(D['year'][q]) == {1900} and q.sum() == (a & (D['year'] == 1900)).sum()
    print(f"the exceptions: 29 March 1900 at {q.sum()} of {q.sum()} series; empty dates filled from another source in ECA&D: {total('empty_other_source', a)}")


def extent():
    print(f"series {len(series())}, years with shifted values {(D['shifted'][IN] > 0).sum()}, values under a wrong date {total('shifted', IN)}, flagged valid {total('valid', IN)} "
          f"({100 * total('valid', IN) / total('shifted', IN):.0f}%); without Filaret {total('shifted', TEN)}, "
          f"from 1950 on {total('shifted', TEN & (D['year'] >= 1950))}; Filaret repeats Baneasa: {bool(D['twins'])}")
    print(f"the same value in GHCN-Daily: {total('same_in_ghcn', TEN)} of {total('in_ghcn', TEN)}")
    assert total('same_in_ghcn', TEN) == total('in_ghcn', TEN) == total('shifted', TEN) and D['twins']
    for r in series():
        q = IN & (D['STAID'] == int(r['STAID']))
        assert D['year'][q].min() == int(r['first_year']) and D['year'][q].max() == int(r['last_year'])
        print('  ', r['STAID'], r['station'], r['first_year'], r['last_year'], total('shifted', q))


def which_month():
    hit = 0
    for c, row in zip(CELLS, D['fit']):
        best, own, stated = int(np.nanargmax(row)), origin(1901)[c][0], row[c[0]]
        hit += best == own
        print(f'values stored on day {c[1]} of month {c[0]}: best month {best}, r = {row[own]:.2f}; stored month r = {stated:.2f}')
    r, s = [np.array([row[origin(1901)[c][0] if own else c[0]] for c, row in zip(CELLS, D['fit'])]) for own in (1, 0)]
    print(f'the month named by the rule fits best in {hit} of {len(CELLS)} cases, r from {r.min():.2f} to {r.max():.2f}; for the stored month r from {s.min():.2f} to {s.max():.2f}')
    assert hit == len(CELLS) and s.max() < r.min()


def impossible():
    for n, name in (('mid', 'days 5-25'), ('end_old', 'shifted values as stored'), ('end_new', 'shifted values put back')):
        a, b = total('above_' + n, TEN), total('pairs_' + n, TEN)
        print(f'{name}: low above the high of the same day on {a} of {b} days, {100 * a / b:.2f}%, {100 * a / b:.1f}%')
    assert total('above_end_new', TEN) == 0 and total('above_end_old', TEN) > 500


def steps():
    f = lambda n, q: D['step_' + n][q].sum() / D['steps_' + n][q].sum() / 10
    rows = [[f(n, TEN & (D['STAID'] == s)) for n in ('mid', 'end_old', 'end_new')] for s in np.unique(D['STAID'][TEN])]
    print('change from one day to the next in °C (days 5-25, month ends as stored, month ends put back):',
          ', '.join(f'{f(n, TEN):.2f}' for n in ('mid', 'end_old', 'end_new')))
    r = np.array(rows)
    print(f'single series: as stored {r[:, 1].min():.2f} to {r[:, 1].max():.2f}, put back {r[:, 2].min():.2f} to {r[:, 2].max():.2f}, days 5-25 {r[:, 0].min():.2f} to {r[:, 0].max():.2f}')
    assert (r[:, 1] > 1.8 * r[:, 0]).all() and (abs(r[:, 2] / r[:, 0] - 1) < .1).all()


def effect():
    g = D['gap']
    x = np.arange(len(g)) / 10
    print(f'stored against own value on {g.sum()} dates: mean difference {(g * x).sum() / g.sum():.1f} °C, 5 °C or more on {100 * g[50:].sum() / g.sum():.0f}%, largest {x[-1]:.1f} °C')
    b = [np.nanmean(D[f'bias_{m}'][TEN]) / 10 for m in range(1, 13)]
    print('error of the monthly mean in °C, January to December:', ', '.join(f'{v:+.2f}' for v in b))
    assert b[11] > .5 and b[4] < -.4


def repair_files():
    """Damage made-up series in both formats and mend them."""
    rng = np.random.default_rng(1)
    row = series()[0]
    for y in (1900, 1903, 1904):
        days = [(m, d) for m in range(1, 13) for d in range(1, calendar.monthrange(y, m)[1] + 1)]
        true = {t: int(rng.integers(-250, 250)) for t in days}
        bad = {t: true.get(c, -9999) for t, c in misread(y).items()}
        if y == 1900:
            bad[3, 29] = 0
        want = {t: v if t in set(misread(y).values()) else -9999 for t, v in true.items()}
        lines = ['heading'] + [f"{row['STAID']:>6},{row['SOUID']:>6},{y}{m:02d}{d:02d},{bad[m, d]:5d},{0 if bad[m, d] > -9999 else 9:5d}" for m, d in days]
        got = {(t.month, t.day): v[0] for t, v in read_eca(eca(lines, series())).items()}
        assert got == {t: v for t, v in want.items() if v != -9999}
        dly = [row['GHCN'] + f'{y}{m:02d}TMIN' + ''.join(f'{bad.get((m, d), -9999):5d}  {"E" if (m, d) in bad else " "}' for d in range(1, 32)) for m in range(1, 13)]
        new = ghcn(dly, series())
        assert all(int(l[13 + 8 * d:18 + 8 * d]) == want.get((int(l[15:17]), d), -9999) for l in new for d in range(1, 32)) and all(len(l) == 269 for l in new)
        i = 2 if y != 1900 else 6                                   # another source in an empty cell: March 31 gets its own value back, July 31 too
        t = (i + 1, 31)
        dly[i] = dly[i][:261] + '  777  S'
        conflicts = []
        kept = ghcn(dly, series(), conflicts)[i]
        assert conflicts == [(row['GHCN'], y * 10000 + (i + 1) * 100 + 31, '  777  S', kept[261:269])]
        assert int(kept[261:266]) == want[t] and kept[268] == 'E'
        # Preserve the full original ECA&D source and flags at the same collision.
        k = days.index(t) + 1
        lines[k] = f"{row['STAID']:>6},{int(row['SOUID']) + 1:6d},{y}{i+1:02d}31,  777,    0"
        conflicts = []
        repaired = eca(lines, series(), conflicts)
        assert conflicts == [(str(row['STAID']).strip(), int(lines[k].split(',')[2]), lines[k], repaired[k])]
        assert int(repaired[k].split(',')[3]) == want[t]
        dly = [row['GHCN'] + f'{y}10TMIN' + '-9999   ' * 30 + '  777  S']
        assert ghcn(dly, series()) == dly                           # and where no own value arrives, it stays
        assert move({t: v for t, v in bad.items() if v != -9999}, y) == {t: v for t, v in want.items() if v != -9999}
    print('made-up files in both formats are mended, also for 1900 and for a leap year; displaced source fields are recorded')


def galway():
    s, f = D['galway_same'], D['galway_fit']
    for i, name in enumerate(('low', 'high')):
        r = s[i, ..., 0] / np.maximum(s[i, ..., 1], 1)
        r[7, 14], top = 0, r[7, 14]
        print(f'Galway 1861-1951, daily {name} of 14 July equal to that of 13 July: {s[i, 7, 14, 0]} of {s[i, 7, 14, 1]} years; '
              f'other days {100 * (s[i, ..., 0].sum() - s[i, 7, 14, 0]) / (s[i, ..., 1].sum() - s[i, 7, 14, 1]):.0f}%, at most {100 * r.max():.0f}%')
        assert top > .95 and r.max() < .35
    print(f'daily change of the low on 7-12 July against Dublin: same day r {np.min(f[7:13, 0]):.2f} to {np.max(f[7:13, 0]):.2f}, '
          f'next day {np.min(f[7:13, 1]):.2f} to {np.max(f[7:13, 1]):.2f}')
    assert (f[7:13, 1] > f[7:13, 0] + .1).all()


if __name__ == '__main__':
    for f in (rule, empty_cells, extent, which_month, impossible, steps, effect, repair_files, galway):
        f()
    print('all checks passed')
