"""Local and upstream 15 percent crossings at the same airport in three eclipses."""

import csv
from collections import defaultdict
from datetime import date, timedelta
from itertools import combinations
from pathlib import Path

import numpy as np


EVENTS = [date(2017, 8, 21), date(2023, 10, 14), date(2024, 4, 8)]
# Delta T, hour angle, declination, x, y, penumbra, umbra with cone angles.
ELEMENTS = {
 2017:(68.4,89.24545,15.003937,11.86697,-.013622,-.000002,-.129576,.5406409,
       -.0000293,-.0000081,.485417,-.1416394,-.0000905,.0000021,
       .542112,.0001241,-.0000118,.0046222,-.004025,.0001235,-.0000117,.0045992),
 2023:(70.5,93.50170,15.003533,-8.24419,-.014888,.000001,.169751,.4585480,
       .0000273,-.0000049,.334837,-.2413668,.0000240,.0000030,
       .564311,-.0000891,-.0000103,.0046882,.018083,-.0000886,-.0000103,.0046648),
 2024:(70.6,89.59122,15.004084,7.58620,.014844,-.000002,-.318157,.5117105,
       .0000326,-.0000085,.219747,.2709586,-.0000594,-.0000047,
       .535813,.0000618,-.0000128,.0046683,-.010274,.0000615,-.0000127,.0046450)}


def shade(year, latitude, longitude, sec):
    """Time in UT seconds after 18h. Drop height and use a uniform solar disk."""
    dt, m0, m1, d0, d1, d2, *numbers = ELEMENTS[year]
    t = (sec + dt)/3600
    phase = np.deg2rad(m0 + m1*t + longitude - 360*dt/86164.1)
    dec = np.deg2rad(d0 + d1*t + d2*t*t)
    y = .99664719*np.tan(np.deg2rad(latitude))
    equator = 1/np.hypot(1, y)
    pole = .99664719*y*equator
    meridian = np.cos(phase)*equator
    x0, y0, l, m = np.reshape(numbers, (4, 4))
    x = np.polyval(x0[::-1], t)-np.sin(phase)*equator
    y = np.polyval(y0[::-1], t)+meridian*np.sin(dec)-pole*np.cos(dec)
    z = meridian*np.cos(dec)+pole*np.sin(dec)
    a = np.polyval(l[2::-1], t)-l[3]*z
    b = np.polyval(m[2::-1], t)-m[3]*z
    r, sun, moon = np.hypot(x, y), (a+b)/2, (a-b)/2
    angle = np.arccos(np.clip((r*r+a*b)/(2*r*sun), -1, 1))
    other = np.arccos(np.clip((r*r-a*b)/(2*r*moon), -1, 1))
    area = (sun*sun*angle + moon*moon*other - r*sun*np.sin(angle))/(np.pi*sun*sun)
    return np.clip(area, 0, 1)


def crossings(year, lat, lon, level=.15):
    dt = ELEMENTS[year][0]
    left, right = -10800-dt, 10800-dt
    a = np.full_like(lat, left)
    b = np.full_like(lat, right)
    # Maximize near the center of the shadow passage. Narrow the bracket first
    # to avoid the zero plateaus outside the partial phase.
    ticks = np.linspace(left, right, 121)
    peak = ticks[shade(year, lat[:, None], lon[:, None], ticks).argmax(axis=1)]
    a = np.maximum(a, peak-180)
    b = np.minimum(b, peak+180)
    for _ in range(38):
        t, u = (a+a+b)/3, (a+b+b)/3
        mask = shade(year, lat, lon, t) < shade(year, lat, lon, u)
        a, b = np.where(mask, t, a), np.where(mask, b, u)
    peak = (a+b)/2
    top = shade(year, lat, lon, peak)
    valid = ((top > level) & (shade(year, lat, lon, left) < level)
             & (shade(year, lat, lon, right) < level))
    inside = np.stack((peak, peak))
    outside = np.broadcast_to(np.array([left, right])[:, None], inside.shape)
    for _ in range(44):
        mid = (inside+outside)/2
        bright = shade(year, lat, lon, mid) < level
        outside = np.where(bright, mid, outside)
        inside = np.where(bright, inside, mid)
    times = ((inside+outside)/2).T
    times[~valid] = np.nan
    return times, top


def observations(day):
    if day == EVENTS[-1]:
        raw = []
        with Path(__file__).with_name("eclipse8.csv").open(encoding="utf8") as f:
            reader = csv.reader(f)
            next(reader)
            for name, stamp, x, y, direction, speed, cover, height in reader:
                if "M" in (x, y, direction, speed) or cover not in ("CLR", "SKC", "FEW", "SCT", "BKN", "OVC"):
                    continue
                if height == "M" and cover not in ("CLR", "SKC"):
                    continue
                if not (25 < float(y) < 50 and -125 < float(x) < -66):
                    continue
                h, m = map(int, stamp[-5:].split(":"))
                raw.append((name, float(y), float(x), 60*(h-18)+m,
                            float(direction), float(speed), cover, 0 if height == "M" else float(height)))
        cols = list(zip(*raw))
    else:
        with np.load(Path(__file__).with_name("reports.npz")) as a:
            keys = "station lat lon minute drct sknt skyc1 skyl1".split()
            cols = [a[str(day)+"_"+k] for k in keys]
    name, lat, lon, minute, drct, speed, _, ht = map(np.asarray, cols)
    sites = defaultdict(list)
    for i, key in enumerate(zip(name.tolist(), lat.tolist(), lon.tolist())):
        sites[key].append(i)
    direction = np.radians(drct)
    velocity = .514444*speed
    weather = np.stack((minute*60., velocity*np.cos(direction), velocity*np.sin(direction),
                        np.where((0 < ht) & (ht <= 6500), ht, 0)), axis=1)
    return list(sites), [weather[rows] for rows in sites.values()]


def records(day, offset):
    sites, reports = observations(day+timedelta(days=offset))
    lat, lon = np.array([s[1:] for s in sites]).T
    local, peak = crossings(day.year, lat, lon)
    chosen = []
    for j, (onset, _) in enumerate(local):
        if not np.isfinite(onset):
            continue
        t, n, e, z = reports[j].T
        x = t-onset
        before = (-1800 <= x) & (x < 0)
        after = (1200 <= x) & (x < 3000)
        if before.sum() < 5 or after.sum() < 5 or z[before].max() == 0:
            continue
        height = z[before & (z > 0)].mean()
        north, east = n[before].mean(), e[before].mean()
        gone = np.nan
        follow = (0 <= x) & (x < 3600)
        if z[before].min() > 0 and follow.sum() >= 11:
            gone = np.min(x[follow & (z == 0)], initial=3600.)
        chosen.append((j, north, east, height, gone))
    ix, n, e, h, censored = np.array(chosen).T
    ix = ix.astype(int)
    scale = np.degrees(1200/6371000)
    up, _ = crossings(day.year, lat[ix]+n*scale,
                      lon[ix]+e*scale/np.cos(np.radians(lat[ix])))
    result = {}
    for k, j in enumerate(ix):
        if np.isfinite(up[k]).all():
            result[sites[j]] = np.array([day.year, *local[j], *(up[k]-local[j]),
                                         peak[j], np.hypot(n[k], e[k]), h[k], censored[k]])
    return result


def groups(offset):
    collected = defaultdict(list)
    for day in EVENTS:
        rows = records(day, offset)
        print(day.year, offset, "all, complete", len(rows), sum(np.isfinite(x[-1]) for x in rows.values()))
        for key, row in rows.items():
            collected[key].append(row)
    return {k: np.array(v) for k, v in collected.items()}


def distances(sites):
    lat, lon = np.radians([s[1:] for s in sites]).T
    xyz = np.stack([np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)], 1)
    return 12742*np.arcsin(np.linalg.norm(xyz[:, None]-xyz, axis=2)/2)


def compare(sites):
    # Variables indexed by airport, then year, then the two crossings.
    values = np.vstack(list(sites.values()))
    count = np.array([len(v) for v in sites.values()])
    year = values[:, 0]
    index = np.repeat(np.arange(len(sites)), count)
    coords = np.array([k[1:] for k in sites])[index]
    grid = 1200+values[:, 1:3]+values[:, 3:5]

    def local(level):
        if level == .15:
            return values[:, 1:3]+1200
        result = np.empty_like(grid)
        for yr in np.unique(year):
            use = year == yr
            moment, _ = crossings(int(yr), *coords[use].T, level)
            result[use] = moment+1200
        assert np.isfinite(result).all()
        return result

    def limits(sec, near, phase=0):
        r = np.ceil((grid-phase)/sec)*sec+phase-near
        start = 2*np.r_[0, count.cumsum()[:-1]]
        lower = np.maximum.reduceat(r.ravel(), start)-sec
        upper = np.minimum.reduceat(r.ravel(), start)
        return lower, upper

    print("airports, events", len(sites), len(values))
    expected = (350, 336, 291, 6) if min(count) > 1 else (680, 665, 607, 99)
    for sec, nfit in zip([300, 60, 30, 1], expected):
        lo, hi = limits(sec, local(.15))
        assert sum(lo < hi) == nfit
        print(sec, "feasible, unadjusted", sum(lo < hi), sum((lo < 0) & (hi >= 0)), min(hi-lo))
        if sec == 300:
            print("conflict", [(list(sites)[i], lo[i], hi[i]) for i in np.flatnonzero(lo >= hi)])
    nominal = local(.15)
    edges = np.unique(np.r_[0., (grid % 300).ravel(), 300.])
    good = 0
    worst = 0
    for a, b in zip(edges, edges[1:]):
        lo, hi = limits(300, nominal, (a+b)/2)
        n = sum(lo >= hi)
        worst = max(worst, n)
        if not n:
            good += b-a
    assert abs(good-(133.36 if min(count) > 1 else 113.68)) < .005
    print("Feasible phase length, most conflicts", good, worst)
    if min(count) > 1:
        shifts = [(v[0] == 2024, u[3]*v[3] < 0, abs(u[3]-v[3]))
                  for obs in sites.values() for u, v in combinations(obs, 2)]
        assert len(shifts) == 458 and sum(x[1] for x in shifts) == 256
        for rows in (shifts, [x for x in shifts if x[0]]):
            print("pairs, opposite signs, change", len(rows), sum(x[1] for x in rows),
                  np.median([x[2] for x in rows]), max(x[2] for x in rows))
        print("continuous best error per airport, quantiles",
              np.quantile([np.ptp(r[:, 3:5])/2 for r in sites.values()], [0, .5, 1]))
        level, slope, pad, cap = .15, .038, .01, 30.
    else:
        level, slope, pad, cap = .1499, .14, .1, 14.
    near = local(level)
    lo, hi = limits(300, near)
    dist = distances(sites)
    if min(count) > 1:
        ratio = np.divide(lo[:, None]-hi, dist, where=dist > 0, out=np.zeros_like(dist))
        print("Fixed threshold slope infimum", np.max(ratio))
        assert round(np.max(ratio), 6) == .037479
    else:
        bounds(sites, 300*np.ceil(grid/300), count, year, coords, local, limits, dist)
    adjust = np.maximum(-cap, np.max(lo[:, None]+pad-slope*dist, axis=0))
    assert np.all(adjust <= hi-pad+1e-9) and np.max(abs(adjust)) <= cap
    fitted = near + adjust[index, None]
    assert np.all(np.ceil(fitted/300) == np.ceil(grid/300))
    print("Matched crossings, min and max correction, margin", grid.size, adjust.min(),
          adjust.max(), min(np.min(adjust-lo), np.min(hi-adjust)))


def regression(sites):
    by_airport = []
    for obs in sites.values():
        sel = obs[np.isfinite(obs[:, -1])]
        if len(sel) < 2:
            continue
        year, start, _, shift, _, peak, wind, height, time = sel.T
        design = np.column_stack((year == 2023, year == 2024, wind, height/1000,
                                  peak, start/3600, shift, time))
        by_airport.append(design-design.mean(0))
    sizes = np.array([len(b) for b in by_airport])
    ids = np.repeat(np.arange(len(sizes)), sizes)
    z = np.concatenate(by_airport)
    print("Airports, observations", len(sizes), len(z))
    rms = []
    for n in [6, 7]:
        x, y = z[:, :n], z[:, -1]
        err = np.empty_like(y)
        for k in range(len(sizes)):
            out = ids == k
            b = np.linalg.lstsq(x[~out], y[~out], rcond=None)[0]
            err[out] = y[out]-x[out]@b
        rms.append(np.sqrt(np.mean(err**2)))
    # Residualize the upstream shift and the response on the other predictors.
    partial = z[:, -2:] - z[:, :6]@np.linalg.lstsq(z[:, :6], z[:, -2:], rcond=None)[0]
    t, y = partial.T
    beta = (t@y)/(t@t)
    residuals = y-beta*t
    influence = np.bincount(ids, weights=t*residuals)/(t@t)
    se = np.linalg.norm(influence)
    print("Held-out within-airport RMSE, coefficient, standard error", *rms, beta, se)
    return len(sizes), len(z), *np.round([*rms, beta, se], 2)


def bounds(sites, grid, count, year, coords, local, limits, dist):
    """Numerical bounds uniform in the common local threshold."""
    names = [k[0] for k in sites]
    assert np.all(dist[np.triu_indices(len(sites), 1)] > 0)
    pos = {key: names.index(key) for key in ("HIE", "BML", "UGN", "DPA", "HWD", "OAK")}
    assert all(names.count(k) == 1 for k in pos)
    i, j, u, d, w, o = (pos[k] for k in ("HIE", "BML", "UGN", "DPA", "HWD", "OAK"))
    same = np.repeat(np.arange(len(sites)), count)
    starts = np.r_[0, count.cumsum()[:-1]]

    def ends(level):
        q = grid-local(level)
        return np.maximum.reduceat(q, starts, axis=0)-300, np.minimum.reduceat(q, starts, axis=0)

    # For levels left of the split, the UGN lower bound can only go up.
    # To its right, the BML upper bound can only go down.
    level = .149918619
    low, high = ends(level)
    assert low[u, 0] > 12.92467 and -high[j, 0] > 12.92467
    lo, hi = limits(300, local(level))
    correction = np.maximum(-12.92469, lo+1e-6)
    assert np.all(correction <= hi) and np.max(abs(correction)) <= 12.92469
    print("Infimum of maximum correction in seconds", 12.92467, 12.92469,
          "rounded", round(max(abs(correction)), 3))

    # Opposite types of crossings give monotone lower bounds on the two tails.
    a, b = .149885, .14989120
    low, high = ends(a)
    left = (low[w, 0]-high[o, 1])/dist[w, o]
    low, high = ends(b)
    right = (low[i, 1]-high[j, 0])/dist[i, j]
    assert min(left, right) > .109890

    # Two rising crossings. Bound a difference by evaluating opposite endpoints.
    cuts = np.linspace(a, b, 2049)

    def onset(key, yr, levels):
        k, = np.flatnonzero((same == key) & (year == yr))
        lat, lon = coords[k]
        t = crossings(yr, np.full_like(levels, lat), np.full_like(levels, lon), levels)[0]
        return grid[k, 0]-1200-t[:, 0]

    mid = (onset(u, 2023, cuts[1:])-300-onset(d, 2017, cuts[:-1]))/dist[u, d]
    assert min(mid) > .109890
    print("Slope lower bounds on three threshold intervals", left, min(mid), right)

    level, slope = .14989119613, .109891
    fitted = local(level)
    lo, hi = limits(300, fitted)
    correction = np.maximum(-14, np.max(lo[:, None]+1e-6-slope*dist, axis=0))
    assert np.all(correction < hi) and np.max(abs(correction)) <= 14
    assert np.all(300*np.ceil((fitted+correction[same, None])/300) == grid)
    print("Infimum of slope in seconds per km", format(.109890, ".6f"), format(slope, ".6f"))
    print("Correction range and minimum margin at the upper bound",
          min(correction), max(correction), min(min(correction-lo), min(hi-correction)))


def check():
    sites = groups(0)
    repeated = {k: v for k, v in sites.items() if len(v) > 1}
    assert len(sites) == 681 and len(repeated) == 350
    compare(repeated)
    compare(sites)
    for day, expected in [
            (0, (199, 417, 618.34, 618.20, -13.17, 9.11)),
            (-1, (156, 325, 627.44, 630.70, -9.70, 13.16)),
            (1, (219, 479, 617.52, 619.60, -6.14, 12.35))]:
        result = regression(sites if day == 0 else groups(day))
        assert result == expected


if __name__ == "__main__":
    check()
