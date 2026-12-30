"""桜開花日について、休日や巡回時刻で生じ得る傾向の差を日/10年で計算する。"""
from datetime import date, datetime, timedelta
from pathlib import Path
import csv
import numpy as np
from scipy.stats import t

ROOT = Path(__file__).resolve().parent
YEARS = np.arange(1953, 2026)
ONE = timedelta(days=1)


def read_csv(path):
    with (ROOT / path).open(encoding="cp932", newline="") as stream:
        return list(csv.reader(stream))


def data():
    rows = read_csv("sakura004.csv")
    cols = [rows[1].index(str(year)) for year in YEARS]
    return {r[1].strip(): (int(r[-8]), [int(r[c]) if r[c+1] in ("6","7","8","9") else 0 for c in cols])
            for r in rows[2:] if int(r[cols[-1]])}


def season_date(year, md):
    return date(int(year) - (md >= 1200), md // 100, md % 100)


HOLIDAYS = {datetime.strptime(row[0], "%Y/%m/%d").date()
            for row in read_csv("sakura-holidays.csv")[1:]}
# The Cabinet Office file starts in 1955. Include dates around the spring records.
for year in (1953, 1954):
    HOLIDAYS.update(season_date(year, md) for md in (101, 115, 321, 429, 503, 505))


def closed(d, all_sat=False):
    saturday = (all_sat or d >= date(1992, 5, 1)
                or (d >= date(1989, 1, 1) and (d.day - 1) // 7 in (1, 3)))
    return (d.weekday() == 6 or (d.weekday() == 5 and saturday)
            or d in HOLIDAYS or d.month * 100 + d.day in (1229, 1230, 1231, 101, 102, 103))


def max_lag(d, all_sat=False, misses=0):
    # Last compulsory visit strictly before confirmation. Events just after it
    # count as occurring on its calendar date, regardless of the visit hour.
    prev = d - ONE
    while closed(prev, all_sat) or misses:
        if not closed(prev, all_sat):
            misses -= 1
        prev -= ONE
    return (d - prev).days


def fit(y):
    x = YEARS - YEARS.mean()
    weights = 10 * x / (x @ x)
    slope = weights @ y
    resid = y - y.mean() - slope * x / 10
    n = len(y)
    se = np.sqrt((resid @ resid) / (n - 2) * (weights @ weights))
    z = resid * weights
    # Bartlett-kernel HAC for the slope, using 3 annual lags.
    hac = np.sqrt(n / (n - 2) * (z @ z + 2 * sum(
        (1 - k / 4) * (z[k:] @ z[:-k]) for k in range(1, 4))))
    q = t.ppf(.975, n - 2)
    return weights, slope, se, se * q, hac * q


def main():
    records = data()
    dates = [[season_date(y, values[i]) for _, values in records.values() if values[i]]
             for i, y in enumerate(YEARS)]
    anomalies = np.array([np.mean([(season_date(y, values[i]) - season_date(y, normal)).days
                                   for normal, values in records.values() if values[i]])
                          for i, y in enumerate(YEARS)])
    weights, slope, se, half, hac = fit(anomalies)
    print('n_sites, n_dates, slope, SE, t95_half, hac95_half:',
          len(records), sum(map(len, dates)), slope, se, half, hac)
    print('CI:', slope - half, slope + half)
    for name, lag in [('daily', lambda d: 1), ('two days', lambda d: 2),
                      ('calendar', max_lag), ('all Saturdays off', lambda d: max_lag(d, True)),
                      ('one missed weekday', lambda d: max_lag(d, True, 1))]:
        by_year = np.array([np.mean([lag(d) for d in ds]) for ds in dates])
        corr = -weights * by_year
        lo, hi = corr[corr < 0].sum(), corr[corr > 0].sum()
        print(name, 'correction:', lo, hi, 'corrected:', slope + lo, slope + hi)
        if name == 'all Saturdays off':
            assert len(records)==58 and sum(map(len, dates))==4103
            assert max(-lo,hi)<half
            assert round(slope+lo,4)==-1.5101 and round(slope+hi,4)==-0.8715
        if name == 'one missed weekday':
            assert max(-lo,hi)>half
main()
