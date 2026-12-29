"""Put the misplaced minimum temperatures of eleven Romanian series back on their own dates.

python repair.py TN_STAID000217.txt fixed.txt        a daily file of ECA&D
python repair.py ROE00100829.dly fixed.dly           a station file of GHCN-Daily

Series and years come from affected.csv. Dates whose value was lost in the table are set to missing. If a restored value displaces another source, both records go to OUTPUT.conflicts.csv.
"""
import calendar
import csv
import sys
from pathlib import Path

LENGTH = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]


def origin(year):
    """{(month, day) in the file: (month, day) the value belongs to, or None where the table had an empty cell}.

    The table has a row per day and a column per month. Its rows were read cell by cell, empty cells included,
    while the dates were taken from a list without 30 February, 31 April and so on.
    """
    size = LENGTH.copy()
    size[1] += calendar.isleap(year)
    out = {}
    for day in (29, 30, 31):
        dates = [m for m in range(1, 13) if size[m - 1] >= day]
        for date, cell in zip(dates, range(1, 13)):
            if date != cell:
                out[date, day] = (cell, day) if size[cell - 1] >= day else None
    return out


def series():
    with open(Path(__file__).with_name('affected.csv'), encoding='utf-8') as f:
        return list(csv.DictReader(f))


def move(values, year):
    """values: {(month, day): anything} from the affected source in one affected year. Returns the same values on their own dates."""
    o = origin(year)
    out = {t: v for t, v in values.items() if t not in o}
    out.update({o[t]: v for t, v in values.items() if o.get(t)})
    return out


def record(conflicts, station, date, old, new):
    if conflicts is None:
        raise ValueError(f'conflicting sources at {station} {date}: supply a conflicts list')
    conflicts.append((station, date, old, new))


def eca(lines, rows, conflicts=None):
    """Lines of an ECA&D file. Only values of the affected source move; values that another source put in their place stay unless the right one arrives."""
    data, where = {}, {}
    for i, l in enumerate(lines):
        p = l.split(',')
        if len(p) == 5 and p[2].strip().isdigit():
            where[int(p[2])] = i
            data[int(p[2])] = p
    row = [r for r in rows if int(next(iter(data.values()))[0]) == int(r['STAID'])]
    if not row:
        sys.exit('this series is not in affected.csv')
    row, out = row[0], list(lines)
    for y in range(int(row['first_year']), int(row['last_year']) + 1):
        mine = {(t // 100 % 100, t % 100): p for t, p in data.items()
                if t // 10000 == y and int(p[1]) == int(row['SOUID']) and int(p[3]) != -9999}
        fixed = move(mine, y)
        for t in sorted(set(mine) | set(fixed)):
            k = y * 10000 + t[0] * 100 + t[1]
            p = data[k]
            out[where[k]] = ','.join(p[:1] + fixed[t][1:2] + p[2:3] + fixed[t][3:] if t in fixed else p[:3] + ['-9999', '    9'])
            if t in fixed and t not in mine and int(p[3]) != -9999:
                record(conflicts, p[0].strip(), k, lines[where[k]], out[where[k]])
    return out


def ghcn(lines, rows, conflicts=None):
    """Lines of a GHCN-Daily station file: 21 characters of heading, then 31 fields of 8 characters. Source E is ECA&D; record displaced fields from other sources."""
    row = [r for r in rows if r['GHCN'] == lines[0][:11]]
    if not row:
        sys.exit('this station is not in affected.csv')
    row, out = row[0], []
    old = {(int(l[11:15]), int(l[15:17])): l for l in lines if l[17:21] == 'TMIN'}
    new = {}
    for y in range(int(row['first_year']), int(row['last_year']) + 1):
        have = {(m, d): l[13 + 8 * d:21 + 8 * d] for (a, m), l in old.items() if a == y for d in range(1, 32) if l[13 + 8 * d:18 + 8 * d] != '-9999'}
        mine = {t: v for t, v in have.items() if v[7] == 'E'}
        others = {t: v for t, v in have.items() if t not in mine}
        restored = move(mine, y)
        for m, d in sorted(others.keys() & restored.keys()):
            record(conflicts, row['GHCN'], y * 10000 + m * 100 + d, others[m, d], restored[m, d])
        fixed = others | restored
        for m in {t[0] for t in mine} | {t[0] for t in fixed}:
            new[y, m] = lines[0][:11] + f'{y}{m:02d}TMIN' + ''.join(fixed.get((m, d), '-9999   ') for d in range(1, 32))
    for l in lines:
        k = int(l[11:15]), int(l[15:17])
        out.append(new.pop(k, l) if l[17:21] == 'TMIN' else l)
    return out + list(new.values())


if __name__ == '__main__':
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    text = Path(sys.argv[1]).read_text(encoding='latin-1').splitlines()
    output = Path(sys.argv[2])
    log = Path(str(output) + '.conflicts.csv')
    if output.exists() or log.exists():
        sys.exit('choose a new output name for the repaired file and its conflict log')
    conflicts = []
    done = (ghcn if Path(sys.argv[1]).suffix.lower() == '.dly' else eca)(text, series(), conflicts)
    if conflicts:
        with log.open('x', encoding='latin-1', newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(('station', 'date', 'displaced', 'restored'))
            writer.writerows(conflicts)
        print(f'{len(conflicts)} source conflicts saved in {log}', file=sys.stderr)
    output.write_text('\n'.join(done) + '\n', encoding='latin-1', newline='\n')
