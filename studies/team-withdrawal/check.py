"""One match at a time: what happens to the rest between matches when teams withdraw? Needs numpy; about a minute."""
from collections import Counter
from itertools import combinations, permutations

import numpy as np

PAIRS = list(combinations(range(8), 2))
AT = {p: i for i, p in enumerate(PAIRS)}


def matches(text):
    return [tuple(map(int, m)) for m in text.split()]


def rests(games):
    """(rest, first match, second match, team) for every two consecutive matches of a team."""
    last, out = {}, []
    for i, g in enumerate(games):
        for team in g:
            if team in last:
                out.append((i - last[team] - 1, last[team], i, team))
            last[team] = i
    return out


def shortest(games):
    return min(r[0] for r in rests(games))


def without(games, gone):
    return [g for g in games if not set(g) & set(gone)]


def back_to_back(games):
    return sum(bool(set(a) & set(b)) for a, b in zip(games, games[1:]))


def circle(k):
    """Round-robin of 2k teams with a rest of k - 2: the last team stays, the others turn."""
    n = 2 * k - 1
    return [g for i in range(n) for g in [(n, i)] + [((i + j) % n, (i - j) % n) for j in range(1, k)]]


def any_number():
    """Withdrawal of up to t teams lowers the shortest rest from r to max(0, r - t) at worst."""
    rng, seen = np.random.default_rng(1), 0
    while seen < 400:
        teams, r = int(rng.integers(6, 11)), int(rng.integers(1, 4))
        games = []
        for _ in range(14):   # random matches in which nobody rests less than r matches
            busy = {x for g in games[len(games) - r:] for x in g} if games else set()
            free = [x for x in range(teams) if x not in busy]
            if len(free) < 2:
                break
            games.append(tuple(int(x) for x in rng.choice(free, 2, replace=False)))
        if len(games) < 14:
            continue
        r = shortest(games)
        for t in range(1, 4):
            left = [without(games, c) for c in combinations(range(teams), t)]
            assert min(shortest(g) for g in left if rests(g)) == max(0, r - t)
        seen += 1
    print(f"any order of matches: worst rest after up to t withdrawals is max(0, r - t) in {seen} random schedules")


def one_team():
    for k in range(4, 9):
        g = circle(k)
        assert sorted(map(sorted, g)) == sorted(map(list, combinations(range(2 * k), 2))) and shortest(g) == k - 2
        assert {shortest(without(g, (x,))) for x in range(2 * k)} == {k - 3}
    six = matches("01 23 45 03 24 15 34 12 05 13 25 04 35 02 14")
    assert shortest(six) == 1 == shortest(without(six, (2,)))
    print("one withdrawal: 8 to 16 teams drop to a rest of k - 3 whoever withdraws; with 6 teams team 2 can leave without harm")


def rounds():
    """The 2520 ordered rounds of 8 teams, as match lists."""
    out = []
    for p in permutations(range(8)):
        if all(p[i] < p[i + 1] for i in range(0, 8, 2)):
            out.append([(p[i], p[i + 1]) for i in range(0, 8, 2)])
    return out


def all_schedules():
    """Every round-robin of 8 teams in rounds with a rest of at least two matches; the first round is fixed by naming the teams.

    For each schedule: how many back-to-back matches the withdrawal of each of the 28 pairs causes, four bits per pair.
    """
    R = rounds()
    used = np.array([sum(1 << AT[m] for m in r) for r in R])
    place = np.array([[next(i for i, m in enumerate(r) if x in m) for x in range(8)] for r in R])
    start, to, low, high = [0], [], [], []
    for i, r in enumerate(R):
        # a team in match p of this round and match q of the next rests 3 + q - p matches
        ok = np.flatnonzero(((place - place[i]) >= -1).all(1) & (used & used[i] == 0))
        for j in ok:
            a = b = 0
            for x in range(8):
                p, q = place[i, x], place[j, x]
                if p - q == 1:   # exactly two matches in between; one team from each must withdraw
                    u, v = (r + R[j])[p + 1:p + 3]
                    for y in u:
                        for z in v:
                            e = AT[min(y, z), max(y, z)]
                            if e < 14:
                                a += 1 << 4 * e
                            else:
                                b += 1 << 4 * (e - 14)
            to.append(j)
            low.append(a)
            high.append(b)
        start.append(len(to))
    start, to, low, high = map(np.array, (start, to, low, high))
    last, seen, lo, hi, path = np.zeros(1, int), used[:1].copy(), np.zeros(1, int), np.zeros(1, int), np.zeros((1, 1), int)
    for _ in range(6):
        size = start[last + 1] - start[last]
        old = np.repeat(np.arange(len(last)), size)
        e = np.arange(size.sum()) - np.repeat(np.cumsum(size) - size, size) + np.repeat(start[last], size)
        keep = seen[old] & used[to[e]] == 0
        old, e = old[keep], e[keep]
        last, seen, lo, hi = to[e], seen[old] | used[to[e]], lo[old] + low[e], hi[old] + high[e]
        path = np.column_stack([path[old], last])
    count = np.array([(v >> 4 * i & 15) for v in (lo, hi) for i in range(14)]).T
    return R, path, count


def shape(edges):
    degree = sorted(Counter(x for e in edges for x in e).values(), reverse=True)
    return {(1, 1, 1, 1, 1, 1): "three separate pairs", (2, 1, 1, 1, 1): "two pairs sharing a team and a separate one", (2, 2, 1, 1): "a chain of four teams"}.get(tuple(degree), tuple(degree))


def two_teams():
    R, path, count = all_schedules()
    rng = np.random.default_rng(1)
    for s in rng.choice(len(path), 300, replace=False):   # the counts against deleting the matches
        games = [m for j in path[s] for m in R[j]]
        assert shortest(games) == 2 and [back_to_back(without(games, p)) for p in PAIRS] == count[s].tolist()
    safe = (count == 0).sum(1)
    print(f"8 teams, rest of two matches: {len(path)} schedules; pairs that can withdraw without a back-to-back match: {dict(sorted(Counter(safe.tolist()).items()))}")
    assert safe.max() == 3
    shapes = Counter(shape([PAIRS[i] for i in np.flatnonzero(c == 0)]) for c in count[safe == 3])
    print("   the three harmless pairs form:", dict(shapes))
    assert set(shapes) == {"three separate pairs", "two pairs sharing a team and a separate one", "a chain of four teams"}
    worst = count.max(1)
    print(f"   breaks needed after the worst withdrawal: {dict(sorted(Counter(worst.tolist()).items()))}")
    assert worst.min() == 4
    best = np.flatnonzero((safe == 3) & (worst == 4))
    print(f"   {len(best)} schedules have three harmless pairs and never need more than 4 breaks")
    good = matches("01 23 45 67 02 14 36 57 04 12 37 56 24 07 16 35 47 06 13 25 46 03 27 15 34 26 05 17")
    need = Counter(back_to_back(without(good, p)) for p in PAIRS)
    assert shortest(good) == 2 and need == {0: 3, 1: 1, 2: 13, 3: 3, 4: 8}
    chain = matches("01 23 45 67 02 14 36 57 04 16 25 37 06 15 34 27 56 03 17 24 05 13 47 26 35 07 12 46")
    harmless = [p for p in PAIRS if not back_to_back(without(chain, p))]
    assert shortest(chain) == 2 and harmless == [(1, 3), (1, 7), (3, 4)]
    print("   examples in the README confirmed by deleting matches")


def protect():
    """Which three pairs to protect when stronger risks have larger odds: AB, AC and BD beat every other possible choice."""
    rng = np.random.default_rng(1)
    names = {"three separate pairs", "two pairs sharing a team and a separate one", "a chain of four teams"}
    sets = [c for c in combinations(PAIRS, 3) if shape(c) in names]
    I = np.array(sets)
    for _ in range(2000):
        w = np.sort(rng.exponential(size=8) ** rng.integers(1, 4))[::-1]
        assert (w[I[:, :, 0]] * w[I[:, :, 1]]).sum(1).max() <= w[0] * w[1] + w[0] * w[2] + w[1] * w[3] + 1e-12
    print(f"protecting AB, AC and BD is best among {len(sets)} possible choices in 2000 random cases")


if __name__ == "__main__":
    any_number()
    one_team()
    two_teams()
    protect()
    print("OK")
