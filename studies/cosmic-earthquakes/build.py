"""Turn neutron monitor rates and the earthquake list into five-day series.

python build.py all.npz
all.npz holds OULU_t, OULU_v, MOSC_t, MOSC_v (six-hour rates from NMDB, efficiency corrected, in seconds since 1970), AUGER_t, AUGER_v
(scalers.csv of Zenodo 10488964) and eq_t, eq_m (USGS list, type earthquake, magnitude 4 and above, from 1958).
"""
import calendar
import sys
import numpy as np

DAY, STEP = 86400., 5 * 86400.
T = lambda *a: calendar.timegm(a + (0,) * (6 - len(a)))
T0, SHIFTS = T(1973, 1, 1), 20                       # 20 ways to cut time into five days, six hours apart
N = int((T(2026, 12, 20) - 15 * DAY - T0) // STEP)
LONG0 = T(1958, 1, 11, 7, 37, 12)
LONG = int((T(2025, 3, 1) - LONG0) // STEP)
PUBLISHED = {'AUGER': T(2014, 4, 2, 22, 7, 12), 'MOSC': T(2013, 11, 14, 7), 'OULU': T(2014, 1, 4, 23, 37, 12)}


def change(t, v, t0, n):
    """Absolute change of the mean rate from one five-day interval to the next."""
    g = np.isfinite(v)
    t, s = t[g], np.r_[0, np.cumsum(v[g])]
    e = np.searchsorted(t, t0 + STEP * np.arange(-1, n + 1))
    c = np.diff(e)
    with np.errstate(all='ignore'):
        return np.abs(np.diff(np.where(c > 0, np.diff(s[e]) / c, np.nan))).astype('f4')


def quakes(t, m, t0, n):
    """Sum of magnitudes in the five days that begin 15 days later."""
    o = np.argsort(t, kind='stable')
    s = np.r_[0, np.cumsum(m[o])]
    v = np.diff(s[np.searchsorted(t[o], t0 + 15 * DAY + STEP * np.arange(n + 1))])
    return np.where(v > 0, v, np.nan).astype('f4')


def main(path):
    z = np.load(path)
    q = lambda t0, n: quakes(z['eq_t'], z['eq_m'], t0, n)
    c = lambda k, t0, n: change(z[k + '_t'], z[k + '_v'], t0, n)
    out = {'quakes': np.array([q(T0 + s * 21600, N) for s in range(SHIFTS)]), 'long_MOSC': c('MOSC', LONG0, LONG), 'long_quakes': q(LONG0, LONG)}
    for k, t in PUBLISHED.items():
        out[k] = np.array([c(k, T0 + s * 21600, N) for s in range(SHIFTS)])
        out['window_' + k] = np.array([c(k, t, 335), q(t, 335)])
    np.savez_compressed('data.npz', **out)


if __name__ == '__main__':
    main(sys.argv[1])
