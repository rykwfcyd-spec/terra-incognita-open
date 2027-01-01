"""Last-width choice and correlated errors, using only the public time stamps."""
import numpy as np

from pathlib import Path
DATA=Path(__file__).with_name("arrivals.npz")


T = 100_000
BLOCKS = 240
HALF = BLOCKS*T
KS = (4, 16, 64)
RADIUS = 9*max(KS)
LAGS = np.arange(-RADIUS, RADIUS+1)


def cells(t, half):
    code=t-half*HALF
    return np.unique(code[(code>=0)&(code<HALF)],return_counts=True)


def cross_counts(a, b):
    """Cyclic cross products in each section, restricted to nonzero weights."""
    x, n = a
    y, m = b
    seg_a, seg_b = x//T, y//T
    x = (3*seg_a+1)*T + x % T
    y = (3*seg_b+1)*T + y % T
    left, right = y % T < RADIUS, y % T >= T-RADIUS
    z = np.r_[y, y[left]+T, y[right]-T]
    order = np.argsort(z)
    y = z[order]
    m = np.r_[m, m[left], m[right]][order]
    lo, hi = np.searchsorted(y, [x-RADIUS, x+RADIUS+1])
    i = np.repeat(np.arange(x.size), hi-lo)
    j = np.arange(i.size) + (hi-np.cumsum(hi-lo))[i]
    key = seg_a[i]*LAGS.size + y[j]-x[i] + RADIUS
    counts = np.bincount(key, weights=n[i]*m[j], minlength=BLOCKS*LAGS.size)
    return counts.reshape(BLOCKS, LAGS.size)


def spectrum(side):
    """Mean power divided by the per-section number of reports."""
    t, n = side
    spectrum = np.zeros(T//2+1)
    for j in range(0, BLOCKS, 20):
        s = (t >= j*T) & (t < (j+20)*T)
        c = np.bincount(t[s]-j*T, weights=n[s], minlength=20*T).reshape(20, T)
        spectrum += (abs(np.fft.rfft(c, axis=1))**2).sum(axis=0)
    spectrum[0] = 0
    return spectrum/n.sum()


def base(a, b):
    return a[1].sum()*b[1].sum()/(BLOCKS**2*T)


def filters(k):
    n = 2*k
    widths = np.array([n-1, n, n+1, 2*n])
    u = abs(LAGS[:, None]-k)/widths
    x, y, z, t = (2*np.maximum(1-u, 0)-np.maximum(1-u/2, 0)).T
    f, g, h = (n-1)*x/2, -n*y, (n+1)*z/2
    rows = np.array([f+g+h, f-(n+1)*y/2+t, f, g, h])
    energies = np.array([11/4, n+11/8-5/(8*n), n**3+9*n/4])
    return rows, energies


def compressed(v):
    return np.array([v[0], v[1], v[2:].sum()])


def compare(t, s):
    a, b = cells(t, 0), cells(s, 0)
    early = base(a, b)
    assert early > 0
    power = spectrum(a)*spectrum(b)
    power[1:-1] *= 2
    peak = np.maximum(cross_counts(a, b)[:, abs(LAGS) <= 1].mean(axis=0)-early, 0)/T
    peak2 = np.convolve(peak, peak)

    def joint(row):
        # Two terms left by shared Poisson pairs at lags -1, 0, 1.
        same = peak @ row[abs(LAGS) <= 1]**2
        both = peak2 @ np.convolve(row, row)[LAGS.size-3:LAGS.size+2]
        return (same+both)*T/early

    a, b = cells(t, 1), cells(s, 1)
    late = base(a, b)
    assert late > 0
    products = cross_counts(a, b)
    observed, single, coupled = [], [], []
    for k in KS:
        rows, energies = filters(k)
        r, f, x, y, z = (products @ rows.T).T
        different = np.roll(x, -1)+y+np.roll(z, 1)
        obs = np.var([r, f, different], axis=1, ddof=1)/late
        variance = (abs(np.fft.rfft(rows, n=T, axis=1))**2) @ power / T
        correction = np.array([joint(row) for row in rows])
        observed.append(obs/energies)
        single.append(compressed(variance)/energies)
        coupled.append(compressed(variance+correction)/energies)
    return np.array([observed, single, coupled])


def report(ids):
    data = []
    with np.load(DATA) as archive:
        for group in ('scanblue','scanred'):
            for i in ids:
                a,b = [np.cumsum(archive[group+str(i)+side]) for side in ('Alice','Bob')]
                assert min(a[-1],b[-1])>=2*HALF
                data.append(compare(a,b))
    assert np.isfinite(data).all()
    obs, one, both = np.mean(data, axis=0)
    for name, values in zip(['observed', 'marginal', 'coupled'], [obs, one, both]):
        for k, row in zip(KS, values):
            print(name, k, 'adjacent, far, separate', np.round(row, 7))
    ratios = obs[:, 1:]/obs[:, :1]
    raw = np.array([r*filters(k)[1][1:]/(11/4) for k, r in zip(KS, ratios)])
    hit41 = ((ratios[:, 0] > .70) & (ratios[:, 0] < 1.25)
             & (ratios[:, 1] > .65) & (ratios[:, 1] < 1.45))
    print('41', bool(hit41.all()), 'ratios', ratios, 'original', raw)
    large = obs[-1, 1:]
    loss = np.sum((large-one[-1, 1:])**2)/np.sum((large-1)**2)
    hit42 = ((obs[:, 0] > .85).all() and (obs[:, 0] < 1.15).all()
             and (large > .72).all() and (large < .93).all() and loss < .35)
    print('42', bool(hit42), 'large loss ratio', loss)
    diff = abs(both[0, 2]-obs[0, 2])
    hit43 = (obs[0, 2] > 1.10 and diff < .09
             and diff < .55*abs(one[0, 2]-obs[0, 2]))
    print('43', bool(hit43), 'small errors',
          abs(one[0, 2]-obs[0, 2]), diff)


    return hit41.all(),hit42,hit43


if __name__=="__main__":
    pilot=report(range(122,126))
    assert not pilot[2]
    report(range(122,134))
    assert all(report(range(134,141)))
