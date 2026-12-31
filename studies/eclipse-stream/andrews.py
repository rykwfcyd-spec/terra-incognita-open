"""Two-day stage records and irradiance forecasts, in fixed Pacific standard time."""

from pathlib import Path
import math

import numpy as np


def disk(lat, lon, utc):
    # NASA elements, 18h TDT epoch.
    t = utc - 18 + 68.4 / 3600
    u = np.arctan(.99664719 * np.tan(np.radians(lat)))
    ha = np.radians(89.24545 + 15.003937*t + lon - 360*68.4/86164.1)
    dec = np.radians(11.86697 - .013622*t - .000002*t**2)
    xy, polar = np.cos(u)*np.cos(ha), .99664719*np.sin(u)
    z = xy*np.cos(dec) + polar*np.sin(dec)
    x = np.polyval([-.0000081, -.0000293, .5406409, -.129576], t) - np.cos(u)*np.sin(ha)
    y = np.polyval([.0000021, -.0000905, -.1416394, .485417], t) - polar*np.cos(dec) + xy*np.sin(dec)
    outer = .542112 + .0001241*t - .0000118*t*t - .0046222*z
    inner = -.004025 + .0001235*t - .0000117*t*t - .0045992*z
    sun, moon, r = (outer+inner)/2, (outer-inner)/2, np.hypot(x, y)
    # Distance from each center to the common chord, with a sign.
    a = (r*r + outer*inner)/(2*r)

    def segment(s, h):
        v = np.clip(h/s, -1, 1)
        return s*s*(np.arccos(v) - v*np.sqrt(1-v*v))

    area = segment(sun, a) + segment(moon, r-a)
    return area/(np.pi*sun**2)


def obscuration(lat, lon):
    # Minute centers in the preceding five minutes.
    utc = (np.arange(300) + .5) / 60 + 15
    fraction = np.zeros(288)
    fraction[85:145] = disk(lat, lon, utc).reshape(60, 5).mean(1)
    return fraction


TAUS = [0, 15, 30, 60, 90, 120, 180, 240, 360, 480, 720, 1080,
        1440, 2160, 2880, 4320, 10080, math.inf]


def fit(cycle, solar, prompt=False):
    x = np.arange(288)
    best = -1
    for tau in ([0] if prompt else TAUS):
        rho = math.exp(-5/tau) if tau else 0
        forcing = solar.mean() - solar
        # Solve the periodic scalar recursion using its value after one day.
        g = np.cumsum(forcing) if rho == 1 else np.convolve(forcing, rho**x)[:288]
        if rho < 1:
            g += g[-1]*rho**(x+1)/(1-rho**288)
        g -= g.mean()
        dot = np.maximum(0, np.correlate(np.r_[cycle, cycle[:-1]], g, "valid"))
        lag = dot.argmax()
        score = dot[lag]**2 / (g@g)
        if score > best:
            best, choice = score, (tau, lag, dot[lag]/(g@g), rho)
    tau, lag, gain, rho = choice
    return tau, lag, gain, rho, best/(cycle@cycle)


def forecast(q, solar, shade):
    # q contains only the last five days before the event.
    means = q.mean(1)
    trend = np.median(np.diff(means))
    x = np.arange(288)
    raw = np.median(q - means[:, None] - trend*x/288, axis=0)
    kernel = np.exp(-.5*(np.arange(-12, 13)/3)**2)
    cycle = np.convolve(np.pad(raw, 12, mode="wrap"), kernel/kernel.sum(), mode="valid")
    cycle -= cycle.mean()
    tau, lag, gain, rho, _ = fit(cycle, solar)
    p = np.zeros(576)
    for k in range(lag, len(p)):
        i = k - lag
        p[k] = rho*p[k-1] + (gain*solar[i]*shade[i] if i < 288 else 0)
    return tau, lag*5, gain, p


def load():
    with np.load(Path(__file__).with_name("andrews.npz")) as data:
        good = ((data["rain"].sum(1) == 0) & (np.nansum(data["cenmet"], 1) == 0)
                & (data["flags"] == 0))
        days = np.flatnonzero(good[5:59] & good[6:60]) + 5
        print("Missing CENMET per day, Aug 17 to 22", np.isnan(data["cenmet"][56:]).sum(1))
        grid = np.r_[days, 60][:, None] + np.arange(2)
        sun = np.median(data["light"], axis=0)
        inputs = []
        for j, (a, b, lat, lon) in enumerate([
                (.828001, 2.412116, 44.201190, -122.258801),
                (.782969, 2.3769, 44.217057, -122.261056)]):
            h = data["stage"][:, :, j].astype(float)
            c = 28.316846592*math.exp(a)*.001**b
            tau, lag, gain, p = forecast(c*h[55:60]**b, sun, obscuration(lat, lon))
            print("WS%02d, storage, lag, gain, liters" % (j+9), tau, lag, gain, p.sum()*300)
            inputs.append((h[grid].reshape(len(grid), -1), c, b, p))
    return days, inputs


def pairs(days, data, error, shift):
    """Feasible ordered controls, allowing adjacent or disjoint starts."""
    results = {}
    for delta in (0, 1, -1):
        gap = days[None, :] - days[:, None]
        i, j = np.nonzero(gap == delta if delta else abs(gap) > 1)
        n = len(i)
        common = np.ones(n, dtype=bool)
        witnesses = []
        for h, c, b, p in data:
            lo = c*(h-error)**b
            hi = c*(h+error)**b
            assert min(lo[-1]-p) > 0
            terms = [(0, 0, lo[-1:], hi[-1:]), (1, 0, lo[i], hi[i]),
                     (0, 1, lo[j]+p, hi[j]+p)]
            # Adjacent starts have a whole day of shared true flow. Express
            # both days of the event in terms of its first day.
            if delta:
                tail = p[:288] if delta == 1 else -p[288:]
                terms = [(u, v, l[:, :288], r[:, :288]) for u, v, l, r in terms] + [
                    (u-delta, v+delta, l[:, 288:]+tail, r[:, 288:]+tail)
                    for u, v, l, r in terms]

            # Intersect all time points. Store a*u + b*v <= rhs.
            bounds = {}
            for u, v, l, _ in terms:
                for a, z, _, r in terms:
                    key = (u-a, v-z)
                    bounds[key] = np.minimum(bounds.get(key, math.inf), (r-l).min(1))
            if not shift:
                common &= np.minimum.reduce([np.broadcast_to(r, n) for r in bounds.values()]) >= 0
                witnesses.append((np.zeros(n), np.zeros(n)))
                continue

            # Eliminate u, then recover a point in each feasible polygon.
            up, down, one = [], [], []
            for (a, z), r in bounds.items():
                if a:
                    (up if a > 0 else down).append((r/a, -z/a))
                else:
                    one.append((z, r))
            for l, slope in down:
                for r, t in up:
                    one.append((slope-t, r-l))
            low, high = np.full(n, -np.inf), np.full(n, np.inf)
            for a, r in one:
                if a == 0:
                    common &= r >= 0
                elif a < 0:
                    low = np.maximum(low, r/a)
                else:
                    high = np.minimum(high, r/a)
            common &= low <= high
            v = (high+low)/2
            u = (np.maximum.reduce([r+a*v for r, a in down]) +
                 np.minimum.reduce([r+a*v for r, a in up]))/2
            witnesses.append((u, v))
        for k in np.flatnonzero(common):
            results[days[i[k]], days[j[k]]] = [(u[k], v[k]) for u, v in witnesses]
    return results


def check():
    days, data = load()
    print("Maximum stage error in feet", 5/1000, "liters in 48 hours",
          *[round(x[-1].sum()*300, 2) for x in data])
    assert len(days) == 40 and list(days[-3:]) == [56, 57, 58]
    assert np.sum(abs(days[:, None]-days) >= 2) == 1490
    for args, liters in zip(data, (1080.19, 235.83)):
        assert round(args[-1].sum()*300, 2) == liters

    assert set(pairs(days, data, 5, False)) == {(56, 58)}
    assert tuple(data[0][0][[-4, -1], 63]) == (54, 44)
    assert not pairs(days, data, 1.670525, True)
    nearby = pairs(days, data, 1.670535, True)
    assert set(nearby) == {(58, 56)}
    print("Offset threshold bracket", 1.670525, 1.670535, "shifts", nearby[(58, 56)])
    for e, total, disjoint in [(2, 3, 1), (5, 67, 55)]:
        possible = pairs(days, data, e, True)
        n = sum(abs(i-j) >= 2 for i, j in possible)
        assert (len(possible), n) == (total, disjoint)
        print("Error, all pairs with shifts, disjoint subset", e, total, n)

    # A common event flow and zero-increment control for every profile.
    for z, (h, c, b, p) in enumerate(data):
        lower = c*(h-5)**b
        upper = c*(h+5)**b
        event = upper[[-4, -2, -1]].min(0)
        assert np.all(event >= lower[[-4, -2, -1]].max(0))
        room = event - lower[-2]
        cap = room.min()
        assert np.all(room >= p) and round(cap*1000, 4) == (10.8952, 19.0562)[z]
        print("Min headroom, sample, peak, allowed scale for Aug 17 and 19",
              cap, room.argmin(), p.max(), min(room[p > 0]/p[p > 0]))
        # A plateau after the forecast onset bounds each possible nonzero control.
        if z == 0:
            assert list(days[np.all(lower[:-1] <= upper[-1], axis=1)]) == [56, 57, 58]
            assert max(upper[-1, 358] - lower[[-4, -2], 358]) <= cap
            assert upper[-1, 286] - lower[-3, 574] < 2*cap
            assert upper[-1, 541] - lower[-3, 253] < 2*cap
            print("Bounds on adjacent-day sums",
                  upper[-1, 286]-lower[-3, 574], upper[-1, 541]-lower[-3, 253])
        else:
            assert max(upper[-1, 233] - lower[-4:-1, 233]) <= cap
        print("Fixed-volume boxcar sufficient length", math.ceil(p.sum()/cap), "bins")


if __name__ == "__main__":
    check()
