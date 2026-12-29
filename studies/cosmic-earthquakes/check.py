"""Recompute every number of the README from the five-day series in data.npz (made by build.py) and test the method on made-up series."""
from math import comb, log10
from pathlib import Path
import warnings
import numpy as np
from build import LONG0, N, SHIFTS, STEP, T, T0

warnings.filterwarnings('ignore', message='All-NaN')
D = np.load(Path(__file__).with_name('data.npz'))
FAR = 146                                             # two years of five-day intervals
at = lambda *d: int(round((T(*d) - T0) / STEP))
CHOSEN = (at(2013, 11, 14), at(2018, 11, 2))          # the selected window


def signs(x, n):
    """+1 above and -1 below the median of each window of n intervals; 0 for missing values and ties."""
    v = np.lib.stride_tricks.sliding_window_view(x, n)
    out = np.zeros(v.shape, 'i1')
    for i in range(0, len(v), 500):
        out[i:i + 500] = np.nan_to_num(np.sign(v[i:i + 500] - np.nanmedian(v[i:i + 500], 1, keepdims=True)))
    return out


def fast(x):
    """Sign against the running median of half a year before and after."""
    v = np.lib.stride_tricks.sliding_window_view(np.pad(x, 36, constant_values=np.nan), 73)
    return np.nan_to_num(np.sign(x - np.nanmedian(v, 1)))


def log_p(plus, n):
    """log10 of the binomial probability used in the published paper."""
    return log10(comb(n, plus)) - n * log10(2)


def reproduce():
    paper = {'AUGER': (202, 92), 'MOSC': (218, 113), 'OULU': (220, 112)}
    for k, p in paper.items():
        a, b = D['window_' + k]
        g = np.isfinite(a) & np.isfinite(b)
        s = np.sign(a[g] - np.median(a[g])) * np.sign(b[g] - np.median(b[g]))
        plus, minus = int((s > 0).sum()), int((s < 0).sum())
        print(f'{k}: paper {p[0]}/{p[1]}, share {100 * p[0] / sum(p):.0f}%, z {(p[0] - p[1]) / sum(p) ** .5:.2f}; here {plus}/{minus}')
        assert plus > 1.5 * minus


def straight_line():
    """Nine-year windows of Moscow, with the earthquakes and with a straight line in their place."""
    a = signs(D['long_MOSC'], 670).astype(int)
    out = {}
    for name, b in (('line', np.arange(len(D['long_MOSC']), dtype=float)), ('earthquakes', D['long_quakes'])):
        b = signs(b, 670).astype(int)
        s, n = (a * b).sum(1), (abs(a) * abs(b)).sum(1)
        out[name] = s / np.sqrt(n), np.array([log_p(int(round((m + x) / 2)), int(m)) for x, m in zip(s, n)])
    year = 1970 + (LONG0 + STEP * np.arange(len(a))) / 31556952
    hits = 0
    for start, paper in ((1969.53, 3.3e-8), (1978.52, 3.0e-6), (1988.72, 3.6e-5), (1999.98, 2.9e-6), (2009.15, 8.1e-9)):
        g = np.flatnonzero(abs(year - start) <= 1.5)
        r = [(p[i := g[np.argmin(p[g])]], z[i]) for z, p in out.values()]
        print(f'window from {start:.1f}: log10 P in the paper {log10(paper):.1f}, line {r[0][0]:.1f} (z {r[0][1]:+.1f}), earthquakes {r[1][0]:.1f} (z {r[1][1]:+.1f})')
        hits += r[0][0] <= -5 and r[0][1] * r[1][1] > 0
    print(f"straight line: {hits} of 5 periods at P <= 1e-5 with the same sign as the earthquakes; share of all windows at P <= 1e-5: {100 * (out['line'][1] <= -5).mean():.0f}%")
    assert hits == 5


def shifted(a, b):
    """Sum of products for every circular shift of b."""
    return np.rint(np.fft.irfft(np.fft.rfft(a) * np.conj(np.fft.rfft(b)), len(a)))


def score(pairs, mask):
    """z of the agreement in the masked intervals for every shift of the earthquakes, averaged over the 20 ways to cut time."""
    z, n = np.zeros(len(mask)), 0
    for a, b in pairs:
        m = shifted(abs(a) * mask, abs(b))
        z += shifted(a * mask, b) / np.sqrt(np.maximum(m, 1)) / len(pairs)
        n += m[0] / len(pairs)
    return z, n


def other_years():
    q = [fast(x) for x in D['quakes']]
    t = np.arange(N)
    far = (t >= FAR) & (t <= N - FAR)
    inside = (t >= CHOSEN[0]) & (t < CHOSEN[1])
    for k in ('OULU', 'MOSC'):
        pairs = [(fast(a), b) for a, b in zip(D[k], q)]
        for name, m in (('all other years', ~inside), ('1973-2013', t < CHOSEN[0]), ('from November 2018', t >= CHOSEN[1]), ('2013-18, selected window', inside)):
            z, n = score(pairs, m.astype(float))
            sd = z[far].std()
            r = [50 + 50 * x / n ** .5 for x in (z[0], z[0] - 1.96 * sd, z[0] + 1.96 * sd)]
            p = (z[far] >= z[0]).mean()
            print(f'{k}, {name}: {n:.0f} intervals, same side {r[0]:.1f}% ({r[1]:.1f} to {r[2]:.1f}), z {z[0]:.2f}, p {p:.2f}')
            if m[0] and m[-1]:
                assert r[1] < 50 and r[2] < 53 and p > .05
        # Exclude the start-time scan and its windows, including the full
        # running median, differencing, phase offsets and earthquake lag.
        start = T0 + t * STEP
        keep = (start + 41 * STEP <= T(2005, 3, 25)) | (start - 37 * STEP >= T(2019, 2, 1))
        trimmed = [(a[keep], b[keep]) for a, b in pairs]
        z, n = score(trimmed, np.ones(keep.sum()))
        sd = z[FAR:len(z) - FAR + 1].std()
        rate = 50 + 50 * z[0] / np.sqrt(n)
        half = 1.96 * 50 * sd / np.sqrt(n)
        print(f'{k}, outside scan: {rate:.2f}% ({rate-half:.2f} to {rate+half:.2f})')
        assert rate - half < 50 < rate + half < 66
        # does the link come and go, or change sign? mean z^2 over separate windows
        w = [(i, i + 335) for i in [*range(CHOSEN[0] % 335, CHOSEN[0], 335), *range(CHOSEN[1], N - 334, 335)]]
        s2 = np.zeros(N)
        for a, b in pairs:
            for i, j in w:
                m = (t >= i) & (t < j)
                c = shifted(abs(a) * m, abs(b))
                s2 += np.where(c > 200, shifted(a * m, b) ** 2 / np.maximum(c, 1), 1) / len(pairs) / len(w)
        print(f'   {len(w)} separate windows: mean z squared {s2[0]:.2f}, with shifted earthquakes {s2[far].mean():.2f}, p {(s2[far] >= s2[0]).mean():.2f}')
        assert (s2[far] >= s2[0]).mean() > .05


def searched():
    """Largest |z| when the start is searched over 9.2 years, for earthquakes at least two years away from the cosmic rays."""
    top = {k: None for k in ('MOSC', 'OULU', 'AUGER')}
    for s in range(SHIFTS):
        b = signs(D['quakes'][s], 335).astype('f4')
        for k in top:
            a = signs(D[k][s], 335).astype('f4')
            z = abs(a @ b.T) / np.sqrt(np.maximum(abs(a) @ abs(b).T, 1))
            z[abs(a).sum(1) < 250] = 0
            top[k] = z if top[k] is None else np.maximum(top[k], z)
    for (k, M), paper in zip(top.items(), (5.77, 5.93, 6.42)):
        o = []
        for s in range(672 - len(M), len(M) - 671):
            if abs(s) >= FAR:
                d = np.diagonal(M, s)
                o += [x.max() for i in range(0, len(d) - 671, 73) if ((x := d[i:i + 672]) > 0).mean() > .9]
        o = np.array(o)
        print(f'{k}: paper z {paper}; {len(o)} unrelated searches, median of the largest z {np.median(o):.1f}, at least as large as in the paper {100 * (o >= paper).mean():.1f}%')
        if k != 'AUGER':
            assert (o >= paper).mean() > .003


def made_up():
    rng = np.random.default_rng(1)

    def slow(n):
        x = rng.normal(size=n)
        for i in range(1, n):
            x[i] += .97 * x[i - 1]
        return x
    big = lambda a, b: (abs((signs(a, 335).astype(int) * signs(b, 335)).sum(1)) / 335 ** .5 > 3).mean()
    for name, f in (('independent', lambda n: rng.normal(size=n)), ('slow', slow)):
        v = np.mean([big(f(3000), f(3000)) for _ in range(20)])
        print(f'made-up unrelated series, {name}: {100 * v:.1f}% of the windows beyond 3 sigma')
        assert v < .01 if name == 'independent' else v > .1
    found = []
    for _ in range(100):
        x = rng.normal(size=N)
        a, b = fast(slow(N) + 3 * x), fast(slow(N) + 3 * (.2 * x + .98 * rng.normal(size=N)))
        found.append((a * b).sum() / N ** .5 > 2.33)
    print(f'made-up series whose fast parts correlate by 0.2: found in {100 * np.mean(found):.0f}% of 100 cases')
    assert np.mean(found) > .9


if __name__ == '__main__':
    for f in (reproduce, straight_line, other_years, searched, made_up):
        f()
