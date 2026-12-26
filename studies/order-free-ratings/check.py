"""Try every order of small tournaments, and recompute the numbers for the Lichess games from data.npz (made by build.py)."""
from itertools import permutations
from pathlib import Path
import numpy as np


def ball(games, i, k):
    """Games played by anyone within distance k of player i."""
    near = {i}
    for _ in range(k):
        near |= {v for a, b, _ in games for v in (a, b) if a in near or b in near}
    return {g for g, (a, b, _) in enumerate(games) if a in near or b in near}


def remember(order, games, n, k):
    """After each game the players within distance k of the two pool what they remember, and each keeps the games within its own distance k."""
    known = [frozenset()] * n
    for g in order:
        dist = {games[g][0]: 0, games[g][1]: 0}
        played = set().union(*known) | {g}
        for d in range(k):
            for h in played:
                for u, v in (games[h][:2], games[h][1::-1]):
                    if dist.get(u) == d:
                        dist.setdefault(v, d + 1)
        pool = sorted({g}.union(*(known[v] for v in dist)))
        for v, s in {v: frozenset(pool[h] for h in ball([games[h] for h in pool], v, k)) for v in dist}.items():
            known[v] = s
    return known


def elo(order, games, n):
    r = [1500.] * n
    for g in order:
        a, b, s = games[g]
        d = 20 * (s - 1 / (1 + 10 ** ((r[b] - r[a]) / 400)))
        r[a] += d
        r[b] -= d
    return r


def all_orders():
    rng, n, m, sets = np.random.default_rng(5), 6, 6, 12
    for _ in range(sets):
        games = []
        while len(games) < m:
            a, b = rng.integers(n, size=2).tolist()
            if a != b:
                games.append((a, b, int(rng.integers(3)) / 2))
        orders = list(permutations(range(m)))
        for k in (0, 1, 2):
            want = [ball(games, i, k) for i in range(n)]
            assert all(remember(o, games, n, k) == want for o in orders)
        runs = np.array([elo(o, games, n) for o in orders])
        for i in range(n):
            own = [g for g in range(m) if i in games[g][:2]]
            alone = elo(own, games, n)[i]
            assert abs(alone - elo(own + [g for g in range(m) if g not in own], games, n)[i]) < 1e-9
            assert np.ptp(runs[:, i]) >= abs(runs[0, i] - alone) - 1e-9
    print(f'{sets} random sets of {m} games among {n} players, all {len(orders)} orders each: remembering within distance 0, 1, 2 never depends on the order; the bound holds for Elo')


def rank(x):
    """Ranks with ties averaged."""
    _, i, c = np.unique(x, return_inverse=True, return_counts=True)
    return (np.cumsum(c) - (c - 1) / 2)[i]


def lichess():
    d = np.load(Path(__file__).with_name('data.npz'))
    ref = rank(d['lichess'])
    rho = lambda x: np.corrcoef(rank(x), ref)[0, 1]
    own, actual, shuffled, together = (d[k] / 10 for k in ('own', 'actual', 'shuffled', 'together'))
    r = rho(own), np.mean([rho(x) for x in shuffled]), rho(actual), rho(together)
    print(f"{int(d['games'])} games, {int(d['players'])} players, {len(ref)} with at least 30 games")
    print(f'rank correlation with the Lichess rating: own games only {r[0]:.3f}, Elo in random order {r[1]:.3f} (mean of {len(shuffled)}), Elo in the actual order {r[2]:.3f}, all games fitted together {r[3]:.3f}')
    credit, sd = np.median(abs(actual - own)), np.median(shuffled.std(0, ddof=1))
    print(f'median credit for the strength of opponents {credit:.1f} points; median standard deviation between orders {sd:.1f} points')
    assert r[0] < .4 < r[1] < r[2] < .7 < .85 < r[3] and .8 < credit / sd < 1.3


if __name__ == '__main__':
    all_orders()
    lichess()
