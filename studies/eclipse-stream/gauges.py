"""Compute station eligibility and event scores from USGS quarter-hour records."""

import csv
from pathlib import Path
import re

import numpy as np

from andrews import disk, fit


UTC = {"PDT": 7, "MDT": 6, "CDT": 5, "EDT": 4,
       "PST": 8, "MST": 7, "CST": 6, "EST": 5}
DAYS = [*range(5, 59), 60]
GRID = np.arange(96)
CYCLE = np.exp(-2j*np.pi*GRID/96)
KERNEL = np.exp(-.5*np.arange(-4, 5)**2)
KERNEL /= KERNEL.sum()


def regular(q):
    series = q * 28.316846592
    for day in series:
        valid = np.isfinite(day)
        if valid.sum() < 92:
            day[:] = np.nan
        elif not valid.all():
            day[:] = np.interp(GRID, GRID[valid], day[valid])
    return series


def pattern(q, d):
    history = q[d-5:d]
    if not np.isfinite(history).all():
        return None
    size = np.median(np.ptp(history, axis=1))
    if size < 1e-9:
        return None
    means = history.mean(1)
    slope = np.median(np.diff(means))
    daily = history - means[:, None] - slope*(GRID-47.5)/96
    g = np.convolve(np.pad(np.median(daily, axis=0), 4, mode="wrap"), KERNEL, mode="valid")
    g -= g.mean()
    phase = -(daily*CYCLE).sum(1)
    unit = (phase/np.maximum(abs(phase), 1e-10)).mean()
    return g, means[-1], slope, size, unit


def resolution(q, h):
    val = q[55:60]
    bins = np.unique(h[np.isfinite(h)])
    if len(bins) > 1:
        flow = np.array([np.median(val[h == x]) for x in bins])
        spacing = .01*np.diff(flow)/np.diff(bins)
        if np.any(spacing > 0):
            return np.median(spacing[spacing > 0])
    return np.median(np.diff(np.unique(val)))


def light(site):
    lon, lat = float(site["lon"]), float(site["lat"])
    ut = np.arange(288)/12 + UTC[site["zone"]]
    hour = np.radians(89.24545 + 15.003937*(ut-18+68.4/3600) + lon - 360*68.4/86164.1)
    d, phi = np.radians([11.86697, lat])
    rad = 1000*np.maximum(0, np.sin(d)*np.sin(phi) + np.cos(d)*np.cos(phi)*np.cos(hour))
    area = np.zeros(288)
    daylight = (ut > 15) & (ut < 20.98)
    times = ut[daylight, None] + np.arange(-2, 3)/60
    area[daylight] = disk(lat, lon, times).mean(1)
    return rad, area


def window(cycle, solar, area, prompt):
    cc = np.interp(np.arange(288), 3*GRID, cycle, period=288)
    _, lag, gain, rho, quality = fit(cc, solar, prompt)
    wave = np.zeros(864)
    wave[lag:lag+288] = gain*solar*area
    for j in range(1, len(wave)):
        wave[j] += rho*wave[j-1]
    wave = wave[::3]
    if wave.max() < 1e-10:
        return None
    peak = np.flatnonzero(wave >= wave.max()*(1-1e-10))[0]
    t = np.arange(-12, 13)
    v = wave[peak+t]/wave.max()
    w = v - v.mean() - t*((v@t)/(t@t))
    if np.linalg.norm(w) < 1e-6:
        return None
    return quality, peak, w/(w@w), lag*5


def residual(q, d, model, k):
    curve, mean, slope, _, _ = model
    return q.ravel()[96*d+k] - (mean + slope*(1+(k-47.5)/96) + curve[k % 96])


def selected(site, q, h):
    if (not 0 < float(site["area_mi2"]) <= 100 or
            re.search("OUTLET OF|TAILRACE|CANAL|DIVERSION|SPILLBACK|FLOODWAY",
                      site["name"], re.I)):
        return
    model = pattern(q, 60)
    if model is None or q[55:60].min() <= 0:
        return
    g, mean, _, size, unit = model
    if size >= mean or abs(unit) < .8 or (-np.angle(unit)*12/np.pi) % 24 < 12:
        return
    sun, area = light(site)
    first = window(g, sun, area, False)
    if first is None or first[0] < .65:
        return
    step = resolution(q, h)
    history = [pattern(q, d) for d in DAYS[:-1]]
    ix = first[1]+np.arange(-12, 13)
    controls = []
    for d, m in zip(DAYS, history):
        if m is None or 96*d+ix[-1] >= 60*96:
            continue
        e = residual(q, d, m, ix)@first[2]
        if np.isfinite(e):
            controls.append(e/max(m[3], step))
    if len(controls) < 20 or (step == 0 and np.median(abs(np.array(controls)-np.median(controls))) == 0):
        return
    pulse = window(g, sun, area, True)
    if pulse is not None:
        return history+[model], step, pulse


def scores(q, info):
    models, step, (_, peak, weights, _) = info
    core = peak+2+np.arange(-12, 13)
    side = peak+2+np.r_[-48:-12, 13:49]
    assert side.min() >= 0 and side.max() < 288
    result = np.full((len(DAYS), 2), np.nan)
    for j, (d, m) in enumerate(zip(DAYS, models)):
        if m is None or 96*d+side.max() >= 96*(60 if d < 60 else 63):
            continue
        y = residual(q, d, m, core)
        other = residual(q, d, m, side)
        if not (np.isfinite(y).all() and np.isfinite(other).all()):
            continue
        basis = np.column_stack((np.ones(72), side-side.mean(), m[0][side % 96]))
        coef, _, rank, _ = np.linalg.lstsq(basis, other, rcond=None)
        if rank < 3:
            continue
        factor = max(step, models[-1][3])/max(step, m[3])
        adjusted = y - coef[-1]*m[0][core % 96]
        result[j] = factor*(y@weights), factor*(adjusted@weights)
    if np.isfinite(result[-1, 0]) and np.isfinite(result[:, 0]).sum() >= 21:
        return result - np.nanmedian(result[:-1], axis=0)


def measurements():
    with Path(__file__).with_name("gauges.csv").open(encoding="utf8") as f:
        sites = list(csv.DictReader(f))
    with np.load(Path(__file__).with_name("gauges.npz")) as f:
        flows, levels = f["q"], f["h"]
    assert len(sites) == len(flows) == len(levels)
    for site, q, h in zip(sites, flows, levels):
        series = regular(q)
        choice = selected(site, series, h)
        if choice is not None:
            yield site, choice, scores(series, choice)
