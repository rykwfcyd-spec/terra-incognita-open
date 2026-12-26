"""Do personal weak spots in attack return in defence? Every number of the README from data.npz (made by build.py)."""
from pathlib import Path
import numpy as np

D = np.load(Path(__file__).with_name('data.npz'))
WHO, Y = D['person'], D['far_failed'].astype(float)
both = D['both'].astype(float)
SCORE = ((both - both.mean()) / both.std())[WHO]
X = D['x'].astype(float)
X = X[:, X.std(0) > 1e-8]
X = np.column_stack([np.ones(len(Y)), SCORE, (X - X.mean(0)) / X.std(0)])


def logistic(X, y):
    """Coefficients and their covariance, allowing for dependence between positions of the same player."""
    b, small = np.zeros(X.shape[1]), np.eye(X.shape[1]) * 1e-5
    for _ in range(35):
        p = 1 / (1 + np.exp(-X @ b))
        H = np.linalg.inv((X * (p * (1 - p))[:, None]).T @ X + small)
        step = H @ (X.T @ (y - p) - small @ b)
        b += step
        if abs(step).max() < 1e-8:
            break
    G = np.zeros((WHO.max() + 1, X.shape[1]))
    np.add.at(G, WHO, X * (y - p)[:, None])
    return b, H @ (G.T @ G) @ H


def ratio(X, y):
    b, V = logistic(X, y)
    return np.exp(b[1] + np.array([0, -1.96, 1.96]) * V[1, 1] ** .5)


def week_to_week():
    a, b, rng = D['week1'], D['week2'], np.random.default_rng(1)
    r = lambda i: np.corrcoef(a[i], b[i])[0, 1]
    lo, hi = np.percentile([r(rng.integers(len(a), size=len(a))) for _ in range(2000)], [2.5, 97.5])
    n = np.median(D['chances'], 0)
    print(f'{len(a)} players; median chances in two weeks: {n[0]:.0f} near, {n[1]:.0f} distant')
    print(f'correlation of the attack score between two weeks: {r(slice(None)):.3f} ({lo:.3f} to {hi:.3f})')
    assert 0 < lo and hi < .05


def defence():
    (n0, f0), (n1, f1) = D['defence'].tolist()
    print(f'defence: near mates allowed {f0} of {n0} times ({100 * f0 / n0:.1f}%), distant {f1} of {n1} times ({100 * f1 / n1:.1f}%)')
    r = ratio(X, Y)
    print(f"{int(D['pairs'])} pairs, {len(Y)} with one failure, {len(np.unique(WHO))} players")
    print(f'odds ratio per standard deviation of the attack score: {r[0]:.3f} ({r[1]:.3f} to {r[2]:.3f})')
    s = ratio(X[:, :2], Y)
    print(f'without the other variables: {s[0]:.3f} ({s[1]:.3f} to {s[2]:.3f})')
    assert r[1] < 1 and r[2] < 1.05 and s[2] < 1.05


def planted():
    """Outcomes drawn from the fitted model with a link of 1.10 per standard deviation put in."""
    rng = np.random.default_rng(1)
    b, _ = logistic(X, Y)
    b[1] = np.log(1.10)
    r = [ratio(X, (rng.random(len(Y)) < 1 / (1 + np.exp(-X @ b))).astype(float)) for _ in range(10)]
    print(f'planted link of 1.10: mean estimate {np.mean([x[0] for x in r]):.3f}, lowest lower end of 10 intervals {min(x[1] for x in r):.3f}')
    assert min(x[1] for x in r) > 1


if __name__ == '__main__':
    for f in (week_to_week, defence, planted):
        f()
