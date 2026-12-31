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


def balance(records):
    """曜日の人数制約を満たす割当てと全割当てへの上限を整数で照合する。"""
    from collections import Counter
    from fractions import Fraction as F
    from math import comb, isqrt, lcm
    import json

    obs = []
    yearly = []
    for i, y in enumerate(map(int, YEARS)):
        anomalies = []
        for name, (normal, values) in records.items():
            if values[i]:
                d = season_date(y, values[i])
                anomalies.append((d - season_date(y, normal)).days)
                obs.append((y, name, d))
        yearly.append(F(sum(anomalies), len(anomalies)))
    sizes = Counter(y for y, _, _ in obs)
    ss = sum((y-1989)**2 for y in sizes)
    den = ss * lcm(*sizes.values())
    weights = [-10*(y-1989)*(den//(ss*sizes[y])) for y, _, _ in obs]
    mean = sum(yearly)/73
    slope = sum(x*z for x,z in zip(range(-36,37), yearly))/ss
    se2 = 100*sum((z-mean-slope*x)**2 for x,z in zip(range(-36,37), yearly))/(71*ss)

    # t(71) の 97.5 パーセント点を積分の交代級数で挟む。
    lo, hi = F('1.99394336'), F('1.99394338')
    def integral(x, last):
        assert 12*x*x < 1
        return sum((-1)**j*comb(35+j,j)*x**(2*j+1)/(2*j+1) for j in range(last+1))
    root = isqrt(71*10**30)
    def cutoff(pi):
        return F(19,40)*comb(70,35)*pi/4**35
    assert integral(lo*10**15/root, 28) < cutoff(F('3.1415926535'))
    assert integral(hi*10**15/(root+1), 29) > cutoff(F('3.1415926536'))
    assert F('0.40026744')**2 < se2*lo**2 < se2*hi**2 < F('0.40026746')**2
    print('student half-width between', 0.40026744, 0.40026746)

    def period(d):
        return int(d >= date(1989,1,1)) + int(d >= date(1992,5,1))
    assert all(period(d)==period(d-3*ONE) for _, _, d in obs)
    for mode, kplus in [('dates', 6), ('seasons', 8)]:
        era = [period(d) if mode=='dates' else int(y>=1989)+int(y>=1993)
               for y, _, d in obs]
        n = Counter(era)
        def group(i, lag): return 7*era[i]+(obs[i][2].weekday()-lag)%7
        def match(i):
            y, name, d = obs[i]
            return (name, group(i,0), d.month, tuple(closed(d+k*ONE, True) for k in range(-3,2)))
        tests = set()
        for cert in json.loads((ROOT / ('balance-'+mode+'.json')).read_text()):
            s, k, unit = (cert[t] for t in ('direction','k','scale'))
            prices, penalty = cert['price'], cert['tau']
            plan = list(map(int, cert['lag']))
            assert unit>0 and penalty>=0 and len(plan)==len(obs) and plan.count(3)==k
            assert all(0<=d<=min(3,max_lag(obs[i][2],True,1)) for i,d in enumerate(plan))
            counts = Counter(group(i,d) for i,d in enumerate(plan))
            bound = k*penalty
            for j, price in enumerate(prices):
                floor, ceil = n[j//7]//7, (n[j//7]+6)//7
                assert floor<=counts[j]<=ceil
                bound += max(price*floor, price*ceil)
            bound += sum(max(s*w*unit*d-prices[group(i,d)]-penalty*(d==3)
                             for d in range(4)) for i,w in enumerate(weights))
            z = sum(w*d for w,d in zip(weights,plan))
            assert bound==s*z*unit
            tests.add((s,k))
            cross = 3 if s<0 else kplus
            print(mode, s, k, 'signed correction', z/den)
            if k < cross:
                assert F(z,den)**2 < se2*lo**2
            else:
                assert F(z,den)**2 > se2*hi**2
                dates = ((date(1988,4,12), date(1953,4,7)) if s<0 else
                         (date(1988,4,20), date(1954,4,7)))
                station = '福井' if s<0 else '長野'
                i,j = [obs.index((d.year,station,d)) for d in dates]
                assert match(i)==match(j) and set((plan[i],plan[j]))=={0,2}
                val = z-(weights[i]-weights[j])*(plan[i]-plan[j])
                assert F(val,den)**2 < se2*lo**2
                print(station, *dates, plan[i], plan[j], 'swapped', val/den)
        assert tests=={(-1,0),(-1,2),(-1,3),(1,0),(1,kplus-1),(1,kplus)}


def main():
    records = data()
    balance(records)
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
