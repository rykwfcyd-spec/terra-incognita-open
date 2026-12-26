"""Ratings of the players of one month on Lichess, computed in different ways. Needs duckdb and numba.

python build.py "path/to/month*.parquet"
The files are those of 2017-04 in https://huggingface.co/datasets/Lichess/standard-chess-games. No names are written to data.npz.
"""
import sys
import numpy as np
from numba import njit

K = 20.0


def extract(files):
    import duckdb
    con = duckdb.connect()
    con.sql("set timezone='UTC'")
    con.sql("""create table g as select filename f, file_row_number n, White w, Black b,
        case Result when '1-0' then 1.0 when '0-1' then 0.0 else 0.5 end s, WhiteElo we, BlackElo be
        from read_parquet('""" + files + """', filename=true, file_row_number=true)
        where Event like 'Rated%' and Result in ('1-0','0-1','1/2-1/2')
          and regexp_matches(TimeControl, '^[0-9]+\\+[0-9]+$')
          and split_part(TimeControl,'+',1)::int + 40*split_part(TimeControl,'+',2)::int between 180 and 479
          and UTCDate >= '2017-04-01' and WhiteElo is not null and BlackElo is not null
          and lower(White) <> lower(Black)""")
    con.sql("create table p as select name, row_number() over (order by name)-1 id from "
            "(select w name from g union select b from g)")
    d = con.sql("select a.id::int a, c.id::int b, s::float s, we::int we, be::int be from g "
                "join p a on a.name=w join p c on c.name=b order by f, n").fetchnumpy()
    np.savez_compressed('games.npz', **{k: np.asarray(v) for k, v in d.items()})


@njit
def run_elo(a, b, s, n, K):
    r = np.full(n, 1500.0)
    for g in range(len(a)):
        d = K * (s[g] - 1 / (1 + 10 ** ((r[b[g]] - r[a[g]]) / 400)))
        r[a[g]] += d
        r[b[g]] -= d
    return r


@njit
def run_own_first(a, b, s, n, K, start, games):
    """Process only the player's own games. In a rematch the opponent's change is kept."""
    out = np.full(n, 1500.0)
    opp = np.full(n, 1500.0)
    for i in range(n):
        r = 1500.0
        for q in range(start[i], start[i + 1]):
            g = games[q]
            j = b[g] if a[g] == i else a[g]
            score = s[g] if a[g] == i else 1 - s[g]
            d = K * (score - 1 / (1 + 10 ** ((opp[j] - r) / 400)))
            r += d
            opp[j] -= d
        for q in range(start[i], start[i + 1]):
            g = games[q]
            opp[a[g]] = opp[b[g]] = 1500.0
        out[i] = r
    return out


@njit
def bt_step(a, b, s, r, prior):
    """One damped diagonal Newton step for Bradley-Terry: 0.7 of the step, at most 70 points. Prior: that many draws against 1500."""
    c = np.log(10) / 400
    grad, hess = np.zeros(len(r)), np.zeros(len(r))
    for g in range(len(a)):
        p = 1 / (1 + 10 ** ((r[b[g]] - r[a[g]]) / 400))
        grad[a[g]] += s[g] - p
        grad[b[g]] -= s[g] - p
        hess[a[g]] += p * (1 - p)
        hess[b[g]] += p * (1 - p)
    for i in range(len(r)):
        p = 1 / (1 + 10 ** ((1500 - r[i]) / 400))
        grad[i] += prior * (0.5 - p)
        hess[i] += prior * p * (1 - p)
    step = grad / (c * hess)
    return r + 0.7 * np.minimum(100.0, np.maximum(-100.0, step)), np.max(np.abs(grad))


def main(files):
    extract(files)
    d = np.load('games.npz')
    a, b, s = d['a'].astype(np.int64), d['b'].astype(np.int64), d['s'].astype(float)
    n = int(max(a.max(), b.max())) + 1
    ends, idx = np.concatenate([a, b]), np.concatenate([np.arange(len(a))] * 2)
    order = np.lexsort((idx, ends))
    count = np.bincount(ends, minlength=n)
    start = np.concatenate([[0], np.cumsum(count)])
    lichess = np.concatenate([d['we'], d['be']])[order][start[:-1]]        # rating at the first game of the month
    ok = np.flatnonzero(count >= 30)
    ok = np.random.default_rng(7).permutation(ok)
    rng, runs = np.random.default_rng(11), []
    for _ in range(20):
        q = rng.permutation(len(a))
        runs.append(run_elo(a[q], b[q], s[q], n, K)[ok])
    r = np.full(n, 1500.0)
    for _ in range(3000):
        r, g = bt_step(a, b, s, r, 1.0)
        if g < 1e-4:
            break
    tenth = lambda x: np.rint(10 * x).astype('i2')
    np.savez_compressed('data.npz', games=len(a), players=n, lichess=lichess[ok].astype('i2'), own=tenth(run_own_first(a, b, s, n, K, start, idx[order])[ok]),
                        actual=tenth(run_elo(a, b, s, n, K)[ok]), shuffled=tenth(np.array(runs)), together=tenth(r[ok]))


if __name__ == '__main__':
    main(sys.argv[1])
