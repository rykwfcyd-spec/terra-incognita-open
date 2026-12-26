"""Which sign tells that a guessed recurrence will fail? Every number of the README from data.npz (made by build.py)."""
from pathlib import Path
import numpy as np
from build import recurrence

D = np.load(Path(__file__).with_name('data.npz'))
SIGNS = ('extra terms', 'bits in the extra terms', 'order')


def auc(p, y, w=None):
    """Chance that a guess that fails gets a higher score than one that holds; ties count half."""
    w = np.ones(len(y)) if w is None else w
    i = np.unique(p, return_inverse=True)[1]
    a, b = np.bincount(i, w * y), np.bincount(i, w * ~y)
    return (a * (np.r_[0, np.cumsum(b)[:-1]] + b / 2)).sum() / (a.sum() * b.sum())


def compare(rows, family, name, boot=400):
    rng, y = np.random.default_rng(1), rows[:, 5].astype(bool)
    n, out = family.max() + 1, {}
    W = [np.bincount(rng.integers(n, size=n), minlength=n)[family].astype(float) for _ in range(boot)]
    print(f'{name}: {len(rows)} guesses, {y.sum()} fail ({100 * y.mean():.1f}%)')
    for s, x in zip(SIGNS, (-rows[:, 3], -rows[:, 4], rows[:, 2])):
        lo, hi = np.percentile([auc(x, y, w) for w in W], [2.5, 97.5])
        out[s] = auc(x, y), lo, hi
        print(f'   {s}: {out[s][0]:.2f} ({lo:.2f} to {hi:.2f})')
    return out


def long_tables():
    r = D['long']
    a = compare(r, D['long_family'], 'long tables')
    assert a['extra terms'][1] < .5 < a['extra terms'][2] < min(a['order'][1], a['bits in the extra terms'][1])
    y = r[:, 5]
    for lo, hi in ((1, 3), (4, 5), (6, 9), (10, 15), (16, 999)):
        m = (r[:, 2] >= lo) & (r[:, 2] <= hi)
        print(f'   order {lo} to {hi}: {y[m].sum()} of {m.sum()} fail ({100 * y[m].mean():.0f}%)')


def second_half():
    r, f = D['half'], D['half_family']
    a = compare(r, f, 'second half of the listed terms')
    assert abs(a['extra terms'][0] - .5) < .02 and a['bits in the extra terms'][0] > .75
    N = r[:, 1]
    q = [compare(r[m], f[m], f'   {t} listed terms') for t, m in (('16 to 31', N < 32), ('32 to 63', (N >= 32) & (N < 64)), ('64 or more', N >= 64))]
    assert [x['bits in the extra terms'][0] > x['extra terms'][0] for x in q] == [True, True, False]


def same_sequences():
    m, L, y = D['growing'].T
    for lo, hi in ((3, 3), (4, 5)):
        g = (L >= lo) & (L <= hi)
        share = [100 * y[g & (m == k)].mean() for k in np.unique(m[g])]
        print(f'order {lo} to {hi}, guessed from m terms and tested up to 2 m:', ', '.join(f'm = {k}: {v:.0f}% of {(g & (m == k)).sum()}' for k, v in zip(np.unique(m[g]), share)))
        assert share[-1] < 3 < 30 < share[0]


def term_size():
    """Listed entries have a limited length, so sequences with small terms list more of them."""
    r = D['long']
    e, b = r[:, 3], r[:, 4] / r[:, 3]
    q = np.quantile(e, [.25, .75])
    print(f'long tables: median bits per extra term {np.median(b[e <= q[0]]):.0f} in the quarter with the fewest extra terms, {np.median(b[e >= q[1]]):.0f} in the quarter with the most')
    assert np.median(b[e <= q[0]]) > 3 * np.median(b[e >= q[1]])


def algorithm():
    s = [0, 1]
    for _ in range(40):
        s.append(3 * s[-1] - 2 * s[-2] + (len(s) == 30))
    assert recurrence(s[:20]) == ([1, (1 << 61) - 4, 2], 2) and recurrence(s)[1] > 2
    print('the recurrence a(n) = 3 a(n-1) - 2 a(n-2) is recovered and a planted break is noticed')


if __name__ == '__main__':
    for f in (algorithm, long_tables, second_half, same_sequences, term_size):
        f()
