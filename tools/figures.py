"""Draw the figures of the studies from their data and calculations.

python tools/figures.py          write studies/NAME/figure.svg for every study below
python tools/figures.py NAME ... only these
"""
import contextlib
import importlib
import io
import math
import re
import sys
from html import escape
from itertools import combinations
from pathlib import Path

import numpy as np

STUDIES = Path(__file__).resolve().parent.parent / "studies"
INK, SOFT, GRID, BLUE, ORANGE = "#191919", "#666666", "#e4e4e4", "#257de0", "#f47230"
W = 720


class Figure:
    def __init__(self, height, title, description):
        self.height, self.title, self.out = height, title, []
        self.description = description
        self.text(24, 30, title, size=17, weight=600)

    def text(self, x, y, s, size=13, color=INK, anchor="start", weight=400):
        self.out.append(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{color}" text-anchor="{anchor}" font-weight="{weight}">{escape(s)}</text>')

    def line(self, points, color=GRID, width=1.0, dash=""):
        d = " ".join(f"{x:.1f},{y:.1f}" for x, y in points)
        self.out.append(f'<polyline points="{d}" fill="none" stroke="{color}" stroke-width="{width}"' + (f' stroke-dasharray="{dash}"' if dash else "") + ' stroke-linejoin="round"/>')

    def dot(self, x, y, color, r=4.5):
        self.out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{color}" stroke="#fff" stroke-width="1.5"/>')

    def cross(self, x, y, r=5):
        for s in (1, -1):
            self.line([(x - r, y - s * r), (x + r, y + s * r)], ORANGE, 2.5)

    def bar(self, x, y, w, h, color):
        self.out.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="2" fill="{color}"/>')

    def save(self, path):
        path.write_text(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {self.height}" role="img" '
                        f'font-family="system-ui, -apple-system, Segoe UI, Helvetica, Arial, sans-serif">\n<title>{escape(self.title)}</title>\n'
                        f'<desc>{escape(self.description)}</desc>\n<rect width="{W}" height="{self.height}" fill="#fff"/>\n'
                        + "\n".join(self.out) + "\n</svg>\n", encoding="utf-8", newline="\n")


def module(study, name="check"):
    """Import a script of one study; every study has its own check.py and build.py."""
    for m in ("check", "build", "vanishing_dissipation", "dissipation_scale"):
        sys.modules.pop(m, None)
    sys.path.insert(0, str(STUDIES / study))
    try:
        return importlib.import_module(name)
    finally:
        sys.path.pop(0)


def exact_macro_laws():
    f = Figure(430, "By which factor can an exact law multiply a total at each step?",
               "Two complex planes with the unit circle. Without randomness only 0 and points on the circle are possible. With fair coins many points inside the circle are possible too, but not 1/3 or (√5−1)/2.")
    R = 125
    unity = sorted({(round(math.cos(2 * math.pi * k / n), 9), round(math.sin(2 * math.pi * k / n), 9)) for n in range(1, 13) for k in range(n)})
    inside = {(a / 8, 0.) for a in range(-7, 8)}
    for b in range(-16, 17):                                  # roots of x² + (b/8)x + c/8
        for c in range(-8, 9):
            z = np.roots([1, b / 8, c / 8])
            if max(abs(z)) < 1 - 1e-9:
                inside |= {(round(float(w.real), 6), round(float(w.imag), 6)) for w in z}
    for cx, name, coins in ((190, "Deterministic rule", False), (530, "Cells may also toss fair coins", True)):
        cy = 215
        f.text(cx, 64, name, 14, anchor="middle", weight=600)
        f.line([(cx - R - 18, cy), (cx + R + 18, cy)])
        f.line([(cx, cy - R - 18), (cx, cy + R + 18)])
        f.out.append(f'<circle cx="{cx}" cy="{cy}" r="{R}" fill="none" stroke="#b5b5b5"/>')
        for x, y in sorted(inside) if coins else [(0, 0)]:
            f.dot(cx + R * x, cy - R * y, BLUE, 2.6 if coins else 4.5)
        for x, y in unity:
            f.dot(cx + R * x, cy - R * y, BLUE, 4)
        if coins:
            for x in (1 / 3, (5 ** .5 - 1) / 2):
                f.cross(cx + R * x, cy)
        f.text(cx + R + 8, cy - 8, "1", 12, SOFT)
        f.text(cx - R - 8, cy - 8, "−1", 12, SOFT, "end")
    f.text(190, 378, "Only 0 and roots of unity: the total repeats.", 13, anchor="middle")
    f.text(530, 378, "Decay is possible, but not at every rate.", 13, anchor="middle")
    f.dot(28, 408, BLUE)
    f.text(38, 412, "possible (examples)", 12, SOFT)
    f.cross(186, 408, 4)
    f.text(196, 412, "impossible: 1/3 and (√5−1)/2", 12, SOFT)
    return f


def hidden_dissipation():
    old, new = module("hidden-dissipation", "vanishing_dissipation"), module("hidden-dissipation", "dissipation_scale")
    f = Figure(430, "The same record, produced with less and less dissipation",
               "Dissipation against the number of states on logarithmic scales for two families of machines. It falls as the third power for the first and as the sixth power for the second.")
    x = lambda m: 90 + 470 * (math.log10(m) - math.log10(300)) / (math.log10(1700) - math.log10(300))
    y = lambda s: 76 + 284 * (-3 - math.log10(s)) / 9
    for e in range(-12, -2, 3):
        f.line([(90, y(10. ** e)), (560, y(10. ** e))])
        f.text(80, y(10. ** e) + 4, "10" + str(e).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")), 12, SOFT, "end")
    for m in (300, 500, 1000, 1500):
        f.line([(x(m), 360), (x(m), 365)], SOFT)
        f.text(x(m), 381, f"{m:,}", 12, SOFT, "middle")
    for build, mod, color, name, note in ((old.base_chain, old, ORANGE, "first construction", "falls as 1/states³"), (new.build, new, BLUE, "best possible order", "falls as 1/states⁶")):
        p = []
        for n in (29, 70, 169):
            Q, pi, B, J, tags, coords = build(n)[:6]
            Q2, pi2 = mod.binary(Q, pi, B, J, tags, coords)[:2]
            p.append((x(len(Q2)), y(mod.cost(Q2, pi2))))
        f.line(p, color, 2)
        for q in p:
            f.dot(*q, color)
        f.text(p[-1][0] + 12, p[-1][1] - 2, name, 13, weight=600)
        f.text(p[-1][0] + 12, p[-1][1] + 15, note, 12, SOFT)
    f.text(24, 52, "entropy production per unit time", 12, SOFT)
    f.text(325, 402, "number of states of the machine", 12, SOFT, "middle")
    f.text(24, 422, "Every machine shown gives exactly the same two-letter record. No finite machine reaches zero.", 12, SOFT)
    return f


def hidden_celsius():
    c = module("hidden-celsius")
    f = Figure(380, "The hidden 0.1 °C steps come and go with the instrument",
               "Size of the Celsius trace in each half year around a change of instrument. It rises from about 0.1 to 0.4 when the MMTS arrives and falls from 0.27 to 0.01 when NIMBUS replaces it.")
    for j, (left, name, a, b) in enumerate(((70, "Glass thermometer to MMTS", "glass", "MMTS"), (400, "MMTS to NIMBUS", "MMTS", "NIMBUS"))):
        n = int((c.D['swap_kind'] == j).sum())
        s = c.D['profile'][j].sum(0) @ c.S[0] / c.D['profile'][j].sum((0, 2)) / c.NORM
        x, y = lambda t: left + 28 * (t + 5), lambda v: 300 - 380 * v
        f.text(left, 66, name, 14, weight=600)
        f.text(left, 84, f"{n:,} changes", 12, SOFT)
        for v in (0, .2, .4):
            f.line([(left, y(v)), (left + 280, y(v))])
            f.text(left - 8, y(v) + 4, f"{v:g}", 12, SOFT, "end")
        f.line([(x(0), 96), (x(0), 312)], SOFT, 1, "4 4")
        f.text(x(0) - 8, 106, a, 12, SOFT, "end")
        f.text(x(0) + 8, 106, b, 12, SOFT)
        p = [(x(-4.75 + k / 2), y(v)) for k, v in enumerate(s)]
        f.line(p[:10], BLUE, 2)
        f.line(p[10:], BLUE, 2)
        for q in p:
            f.dot(*q, BLUE, 4)
        for t in (-4, -2, 0, 2, 4):
            f.text(x(t), 330, str(t).replace("-", "−"), 12, SOFT, "middle")
        f.text(x(0), 350, "years from the change", 12, SOFT, "middle")
    f.text(24, 371, "Vertical axis: size of the trace; 1 means that every value passed through steps of 0.1 °C. Each dot is half a year.", 12, SOFT)
    return f


def extra_terms():
    r = module("extra-terms").D['long']
    f = Figure(370, "Which guessed recurrences fail later?",
               "Share of guesses that fail, in fifths. Sorted by extra terms the shares hardly fall; sorted by bits they fall from 44% to almost none.")
    for left, name, col in ((60, "Sorted by number of extra terms", 3), (400, "Sorted by bits in the extra terms", 4)):
        g = np.searchsorted(np.quantile(r[:, col], [.2, .4, .6, .8]), r[:, col])
        f.text(left, 66, name, 14, weight=600)
        for v in (0, 20, 40):
            f.line([(left, 290 - 4.2 * v), (left + 280, 290 - 4.2 * v)])
            f.text(left - 6, 294 - 4.2 * v, f"{v}%", 12, SOFT, "end")
        for k in range(5):
            v = 100 * r[g == k, 5].mean()
            f.bar(left + 10 + 54 * k, 290 - 4.2 * v, 44, 4.2 * v, BLUE)
            f.text(left + 32 + 54 * k, 284 - 4.2 * v, f"{v:.0f}%" if v >= 1 else f"{v:.1f}%", 12, anchor="middle")
        f.text(left + 10, 310, "fewest", 12, SOFT)
        f.text(left + 270, 310, "most", 12, SOFT, "end")
    f.text(24, 345, f"Share of guesses that fail, {len(r):,} sequences from the OEIS split into five groups of about equal size.", 12, SOFT)
    return f


def order_free_ratings():
    c = module("order-free-ratings")
    d = np.load(STUDIES / "order-free-ratings" / "data.npz")
    ref = c.rank(d['lichess'])
    rho = lambda x: float(np.corrcoef(c.rank(x), ref)[0, 1])
    f = Figure(330, "What each kind of rating can recover",
               "Rank correlation with the Lichess rating for four ratings computed from the same games.")
    rows = (("Own games only", "order does not matter", rho(d['own'])),
            ("Elo, games in random order", "order matters", float(np.mean([rho(x) for x in d['shuffled']]))),
            ("Elo, games in file order", "order matters", rho(d['actual'])),
            ("All games fitted together", "also moves players who did not play", rho(d['together'])))
    for v in (0, .25, .5, .75, 1):
        f.line([(270 + 380 * v, 58), (270 + 380 * v, 262)])
        f.text(270 + 380 * v, 280, f"{v:g}", 12, SOFT, "middle")
    for k, (name, note, v) in enumerate(rows):
        y = 66 + 50 * k
        f.text(258, y + 13, name, 13, anchor="end")
        f.text(258, y + 29, note, 12, SOFT, "end")
        f.bar(270, y + 4, 380 * v, 26, BLUE)
        f.text(278 + 380 * v, y + 22, f"{v:.2f}", 13)
    f.text(24, 312, f"Rank correlation with the Lichess rating, {len(ref):,} players with at least 30 games.", 12, SOFT)
    return f


def window_memory():
    c = module("window-memory")
    rng = np.random.default_rng(20261223)
    cycle = [(41, 65), (65, 111), (111, 41)]
    means = [c.match(a, b, 1000, rng).mean() for a, b in cycle]
    f = Figure(330, "Which memory length wins?",
               "With no random moves, 41 beats 65, 65 beats 111 and 111 beats 41 on average. Arrows run from winner to loser.")
    points = {41: (205, 86), 65: (334, 258), 111: (76, 258)}
    for w, (x, y) in points.items():
        f.dot(x, y, BLUE, 29)
        f.text(x, y + 6, str(w), 18, "#fff", "middle", 600)
    for (a, b), v, (x, y) in zip(cycle, means, [(311, 165), (205, 283), (99, 165)]):
        start, end = np.array(points[a]), np.array(points[b])
        u = (end - start) / np.linalg.norm(end - start)
        tip = end - 34 * u
        wing = np.array([-u[1], u[0]]) * 6
        f.line([start + 34 * u, tip], BLUE, 3)
        f.line([tip - 11 * u + wing, tip, tip - 11 * u - wing], BLUE, 3)
        f.text(x, y, f"{v:+.3f}", 15, anchor="middle", weight=600)
    f.text(412, 114, "Moves remembered", 15, weight=600)
    f.text(412, 138, "Each player counts the opponent’s")
    f.text(412, 158, "last 41, 65 or 111 moves.")
    f.text(412, 200, "Winner → loser", 15, weight=600)
    f.text(412, 224, "Numbers show the winner’s mean")
    f.text(412, 244, "payoff over 1,000 games per pair.")
    f.text(24, 313, "No random moves. Each player takes each seat equally often.", 12, SOFT)
    return f


def team_withdrawal():
    c = module("team-withdrawal")
    games = c.circle(4)
    _, start, end, team = min(c.rests(games))
    segment = games[start:end + 1]
    f = Figure(310, "How two withdrawals erase a team’s rest",
               "Team 1 plays twice with two matches between. Removing teams 2 and 3 in turn leaves one match of rest and then none.")
    f.text(24, 58, "Four consecutive matches in an eight-team round robin. Each box shows the two teams playing.", 13, SOFT)
    for row, gone in enumerate([[], [2], [2, 3]]):
        y = 88 + row * 70
        left = c.without(segment, gone)
        rest = c.shortest(left)
        f.text(24, y + 25, ["Full schedule", "Team 2 out", "Teams 2 and 3 out"][row], 14, weight=600)
        for j, pair in enumerate(left):
            x = 180 + 86 * j
            f.bar(x, y, 78, 40, BLUE if team in pair else GRID)
            f.text(x + 39, y + 26, f"{pair[0]} vs {pair[1]}", 15, "#fff" if team in pair else INK, "middle", 600)
        f.text(545, y + 25, ["Back-to-back", "1 match of rest", "2 matches of rest"][rest], 15, weight=600)
    f.dot(30, 291, BLUE, 6)
    f.text(44, 296, "Team 1 plays", 13)
    f.dot(185, 291, GRID, 6)
    f.text(199, 296, "Team 1 rests", 13)
    return f


def anonymous_sampling():
    c = module("anonymous-sampling")
    m, p = 4, c.F(1, 2)
    f = Figure(376, "When does an anonymous sample reveal the twist?",
               "Two four-rung ladders differ only in how the ends connect. The total variation distance is zero through three services and positive from four on.")
    for twist, cx in enumerate([190, 530]):
        f.text(cx, 61, ["Closed ladder", "Twisted closure"][twist], 15, anchor="middle", weight=600)
        def xy(i, z):
            return cx - 120 + i * 60, 96 + z * 58
        for (i, z), (j, w) in c.edges(m, twist):
            closing = i == m - 1 and j == 0
            f.line([xy(i, z), xy(m if closing else j, w)], ORANGE if closing else BLUE, 3)
        for i in range(m + 1):
            for z in (0, 1):
                x, y = xy(i, z)
                f.dot(x, y, INK, 6)
                if i in (0, m):
                    f.text(x, y + (23 if z else -12), "AB"[z], 12, anchor="middle")
    f.text(24, 206, "Each dot is a server and each line a service. A service stops only when both of its servers have failed.", 13)
    f.text(24, 226, "A and B repeat at the right to show the closing links. Each server fails independently with probability ½.", 13, SOFT)
    a, b = [c.stopped(m, t, p) for t in (0, 1)]
    for k in range(1, 7):
        tv = sum(abs(x - y) for x, y in zip(c.sample(a, k), c.sample(b, k))) / 2
        x = 24 + 113 * (k - 1)
        f.bar(x, 246, 105, 72, "#fff0e8" if tv else "#edf5ff")
        f.text(x + 52, 270, f"k = {k}", 13, SOFT, "middle")
        f.text(x + 52, 301, str(tv), 17, anchor="middle", weight=600)
    f.text(24, 350, "Total variation distance for k sampled services. Zero means the two records have identical laws.", 13)
    return f


def grouped_bars(title, description, labels, groups, notes, ceiling):
    f = Figure(334, title, description)
    for j, (name, data) in enumerate(groups):
        color = (BLUE, ORANGE)[j]
        f.bar(66 + 320 * j, 52, 15, 15, color)
        f.text(89 + 320 * j, 65, name, 14)
    for tick in range(0, ceiling + 1, 10):
        y = 260 - 160 * tick / ceiling
        f.line([(65, y), (690, y)])
        f.text(53, y + 4, f"{tick}%", 12, SOFT, "end")
    for i, label in enumerate(labels):
        x = 65 + 625 * (i + .5) / len(labels)
        f.text(x, 283, label, 14, anchor="middle", weight=600)
        for j, (_, data) in enumerate(groups):
            v = float(data[i])
            h = 160 * 100 * v / ceiling
            cx = x + (j - .5) * 76
            f.bar(cx - 32, 260 - h, 64, h, (BLUE, ORANGE)[j])
            f.bar(cx - 25, 240 - h, 50, 15, "#fff")
            f.text(cx, 252 - h, f"{v:.2%}", 13, anchor="middle")
    f.text(24, 316, notes, 13, SOFT)
    return f


def fifo_markov():
    c = module("fifo-markov")
    rates = [(f"Room for {k} pages", [c.miss_rate(chain, k) for chain in (c.B, c.C)]) for k in (4, 5)]
    return grouped_bars("A larger FIFO cache can miss more requests",
                        "For two request streams the miss rate rises from 41.19% to 46.23% and from 40.11% to 48.85% when capacity grows from four pages to five.",
                        ["First request stream", "Second request stream"], rates,
                        "Long-run share of requests that miss. Within each pair, only the cache capacity changes.", 50)


def collective_law():
    # Given yesterday's two ones, the probabilities of a one today are 7/8 and 5/8.
    a, b = 7/8, 5/8
    u, v = a * (1-b), (1-a) * b
    given_two = (u * np.array([v, 1-u-v, u]) + v * np.array([u, 1-u-v, v])) / (u+v)
    return grouped_bars("One person is in state 1 today. How many tomorrow?",
                        "With today's count fixed at one, changing yesterday's count from zero to two swaps the probabilities of zero and two tomorrow.",
                        ["0 tomorrow", "1 tomorrow", "2 tomorrow"],
                        [("Yesterday’s count was 0", given_two[::-1]), ("Yesterday’s count was 2", given_two)],
                        "Probability of each count tomorrow for two people with retention probabilities ¼ and ¾.", 60)


def ring(cx, cy, radius, n, start=0.):
    """n points on a circle, clockwise from the top."""
    return [(cx + radius * math.sin(start + 2 * math.pi * k / n), cy - radius * math.cos(start + 2 * math.pi * k / n)) for k in range(n)]


def arrow(f, start, end, color, width=2., gap=0., side=0.):
    """An arrow that stops `gap` before both points and runs `side` to the left of the line between them."""
    a, b = np.array(start, float), np.array(end, float)
    u = (b - a) / np.linalg.norm(b - a)
    v = np.array([u[1], -u[0]])
    a, b = a + gap * u + side * v, b - gap * u + side * v
    f.line([a, b], color, width)
    f.line([b - 8 * u + 4.5 * v, b, b - 8 * u - 4.5 * v], color, width)
    return (a + b) / 2, v


def axes(f, left, top, width, height, xs, ys, xticks, yticks, xname="", yname="", xtext="{:g}", ytext="{:g}"):
    """Grid lines and tick labels; returns the two scales."""
    x = lambda t: left + width * (t - xs[0]) / (xs[1] - xs[0])
    y = lambda v: top + height * (1 - (v - ys[0]) / (ys[1] - ys[0]))
    for v in yticks:
        f.line([(left, y(v)), (left + width, y(v))], SOFT if v == 0 else GRID)
        f.text(left - 8, y(v) + 4, ytext.format(v).replace("-", "−") if v else ytext.format(0).lstrip("+"), 12, SOFT, "end")
    for t in xticks:
        f.text(x(t), top + height + 19, xtext.format(t).replace("-", "−") if t else "0", 12, SOFT, "middle")
    if xname:
        f.text(left + width / 2, top + height + 40, xname, 13, anchor="middle")
    if yname:
        f.text(24, top - 14, yname, 13, SOFT)
    return x, y


def pagerank_distance():
    c = module("pagerank-distance")
    graph = c.doubled(c.party(4))
    opposite, copy = 2, 1
    assert graph[0, copy] and not graph[0, opposite]
    shared = lambda t: int((graph[0] * graph[t]).sum())
    f = Figure(400, "A point two steps away can outrank a neighbour",
               "In the 16-point example the opposite point outranks the direct copy below a restart probability of 2/9. The copy leads above it. The start shares six neighbours with the opposite point and none with its copy.")
    # Points 0, 2, ..., 14 are the first set and 1, 3, ..., 15 their copies. Opposites are 2 apart within a set.
    order = [0, 4, 8, 12, 2, 6, 10, 14]
    place = {}
    for z, cx in enumerate((92, 252)):
        for k, xy in enumerate(ring(cx, 190, 62, 8)):
            place[order[k] + z] = xy
    for i, j in combinations(range(16), 2):
        if graph[i, j]:
            path = {i, j} & {0, opposite} and i % 2 == j % 2 == 0
            f.line([place[i], place[j]], BLUE if path else GRID, 1.8 if path else 1)
    f.line([place[0], place[copy]], ORANGE, 2.5)
    for i, xy in place.items():
        f.dot(*xy, INK if i == 0 else BLUE if i == opposite else ORANGE if i == copy else "#b5b5b5", 8 if i in (0, 1, 2) else 5)
    f.text(24, 62, "The network", 14, weight=600)
    f.text(92, 112, "start", 13, anchor="middle", weight=600)
    f.text(252, 112, "copy (1 step)", 13, ORANGE, "middle", 600)
    f.text(92, 279, "opposite (2 steps)", 13, BLUE, "middle", 600)
    f.text(24, 318, "Start and opposite point share", 13)
    f.text(24, 336, f"{shared(opposite)} neighbours. Start and copy share {'none' if not shared(copy) else shared(copy)}.", 13)
    f.text(24, 358, "Grey: all other links. Every point is", 12, SOFT)
    f.text(24, 374, "also joined to its own copy.", 12, SOFT)
    f.text(390, 62, "PageRank seen from the start", 14, weight=600)
    x, y = axes(f, 390, 84, 300, 226, (0, .4), (.02, .07), (0, .1, .2, .3, .4), (.02, .03, .04, .05, .06, .07), "restart probability α", ytext="{:.2f}")
    grid = np.linspace(.002, .4, 100)
    score = np.array([c.pagerank(graph, a)[0][[copy, opposite]] for a in grid])
    f.line([(x(2 / 9), 84), (x(2 / 9), 310)], SOFT, 1, "4 4")
    f.text(x(2 / 9) + 6, 98, "tie at 2/9", 12, SOFT)
    f.line([(x(a), y(v)) for a, v in zip(grid, score[:, 0])], ORANGE, 3)
    f.line([(x(a), y(v)) for a, v in zip(grid, score[:, 1])], BLUE, 3)
    u, v = c.pagerank(graph, .15)[0][[copy, opposite]]
    f.dot(x(.15), y(u), ORANGE)
    f.dot(x(.15), y(v), BLUE)
    f.text(x(.4), y(score[-1, 0]) - 10, "copy", 13, ORANGE, "end", 600)
    f.text(x(.4) - 40, y(score[-1, 1]) + 16, "opposite", 13, BLUE, "end", 600)
    f.text(390, 380, f"Dots: at the common 0.15 the opposite is {100 * (v / u - 1):.0f}% ahead.", 12, SOFT)
    return f


def scan_order():
    c = module("scan-order")
    edges, alt, block = c.complete(3), [0, 3, 1, 4, 2, 5], list(range(6))

    def ratio(beta):
        model = c.Model(6, edges, beta)
        return model.gap(alt) / model.gap(block)
    root = c.turn(6, edges, alt, block, .2, 1)
    f = Figure(390, "The colder the magnet, the more alternating updates pay",
               "On the complete three-by-three bipartite network, the speed of alternating updates divided by that of two-block updates. It passes 1 near inverse temperature 0.419 and rises towards 5/3.")
    x, y = axes(f, 80, 84, 600, 220, (0, 2), (.8, 1.8), (0, .5, 1, 1.5, 2), (.8, 1, 1.2, 1.4, 1.6, 1.8), "inverse temperature β   →   colder",
                "Speed of alternating updates ÷ speed of two-block updates (spectral gap per sweep, K₃,₃)")
    f.line([(80, y(1)), (680, y(1))], SOFT, 1.5)
    f.line([(80, y(5 / 3)), (680, y(5 / 3))], SOFT, 1, "4 4")
    f.text(88, y(5 / 3) - 7, "limit in the cold: 5/3", 13, SOFT)
    f.line([(x(b), y(ratio(b))) for b in np.linspace(.02, root, 30)], BLUE, 3)
    f.line([(x(b), y(ratio(b))) for b in np.linspace(root, 2, 70)], ORANGE, 3)
    f.dot(x(root), y(1), INK, 5)
    f.text(x(root) + 8, y(1) + 18, f"equal at β ≈ {root:.3f}", 13)
    f.text(x(.04), y(.87), "two blocks faster", 13, BLUE, weight=600)
    f.text(x(1.25), y(1.18), "alternating faster", 13, ORANGE, weight=600)
    f.text(24, 374, "Both orders slow down in the cold. The ratio shows which one is ahead and by how much.", 12, SOFT)
    return f


def month_first():
    c = module("month-first")
    rain = c.D["rain"]
    f = Figure(390, "On the first of the month, the day before is written again",
               "Share of wet-day records in which both temperatures and the rainfall equal those of the day before, by day of the month. Volunteers show a spike on day 1. Airports do not.")
    f.text(24, 54, "After a wet day: share of days on which high, low and rainfall all equal those of the day before", 13, SOFT)
    for k, (name, top) in enumerate((("Volunteers", 84), ("Airports", 230))):
        share = 100 * rain[k, 1:32, 3] / rain[k, 1:32, 0]
        x, y = axes(f, 80, top, 600, 96, (.5, 31.5), (0, .15), (1, 5, 10, 15, 20, 25, 31), (0, .05, .1, .15), ytext="{:g}%")
        f.text(130, top + 12, name, 14, weight=600)
        for day, v in enumerate(share, 1):
            f.bar(x(day) - 7.5, y(v), 15, y(0) - y(v), ORANGE if day == 1 else BLUE)
        f.text(x(1) + 14, y(share[0]) + (30 if k == 0 else -8), f"{share[0]:.3f}%", 13, weight=600)
    f.text(380, 370, "day of the month", 13, anchor="middle")
    return f


def shifted_table():
    c = module("shifted-table")
    year = 1901
    source = {t: v for t, v in c.misread(year).items() if t[1] == 31}
    names = "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split()
    f = Figure(360, "How a July night became New Year’s Eve",
               "The row for day 31 in a table with one column per month. Five cells are empty. Reading all cells in order against a list of the seven real dates gives 31 December the value of 31 July.")
    x = lambda m: 24 + 56 * (m - 1)
    f.text(24, 66, "The paper table, row for day 31. Months without a 31st leave an empty cell.", 13)
    f.text(24, 336, "The cells were read one by one, empty ones included, but matched to the seven dates that exist.", 13, SOFT)
    f.text(24, 268 + 34, "The data file. Orange: the value belongs to another month.", 13)
    for m in range(1, 13):
        real = (m, 31) in source
        f.bar(x(m), 80, 52, 44, "#dcebfd" if real else "#f4f4f4")
        f.text(x(m) + 26, 98, names[m - 1], 13, INK if real else SOFT, "middle", 600)
        f.text(x(m) + 26, 115, "31" if real else "empty", 12, INK if real else SOFT, "middle")
    for cell, ((m, _), own) in enumerate(source.items(), 1):
        right = own == (m, 31)
        color = BLUE if right else "#b5b5b5" if own is None else ORANGE
        arrow(f, (x(cell) + 26, 128), (x(m) + 26, 226), color, 2)
        f.bar(x(m), 230, 52, 50, "#dcebfd" if right else "#f4f4f4" if own is None else "#fde3d6")
        f.text(x(m) + 26, 249, f"31 {names[m - 1]}", 13, anchor="middle", weight=600)
        f.text(x(m) + 26, 269, "empty" if own is None else f"= {names[own[0] - 1]}", 13, SOFT if own is None else INK, "middle")
    return f


def cosmic_earthquakes():
    c = module("cosmic-earthquakes")
    f = Figure(340, "The link vanishes outside the years in which it was found",
               "Share of five-day intervals in which cosmic rays and earthquakes lie on the same side of their medians. About two thirds in the published windows, about half in all other years.")
    f.text(24, 56, "How often do cosmic rays and earthquakes 15 days later lie on the same side of their medians?", 13, SOFT)
    x = lambda v: 300 + 380 * (v - 45) / 30
    for v in (45, 50, 55, 60, 65, 70, 75):
        f.line([(x(v), 76), (x(v), 288)], SOFT if v == 50 else GRID)
        f.text(x(v), 306, f"{v}%", 12, SOFT, "middle")
    f.text(x(50), 324, "chance", 12, SOFT, "middle")
    f.text(24, 92, "The published windows, recalculated", 14, weight=600)
    for i, (key, name) in enumerate((("AUGER", "Pierre Auger Observatory"), ("OULU", "Oulu"), ("MOSC", "Moscow"))):
        a, b = c.D["window_" + key]
        g = np.isfinite(a) & np.isfinite(b)
        s = np.sign(a[g] - np.median(a[g])) * np.sign(b[g] - np.median(b[g]))
        v = 100 * (s > 0).sum() / (s != 0).sum()
        f.text(288, 116 + 24 * i, name, 13, anchor="end")
        f.dot(x(v), 112 + 24 * i, ORANGE, 6)
        f.text(x(v) + 12, 116 + 24 * i, f"{v:.0f}%", 13)
    f.text(24, 206, "All other years, 1973–2026", 14, weight=600)
    t = np.arange(c.N)
    far = (t >= c.FAR) & (t <= c.N - c.FAR)
    outside = ((t < c.CHOSEN[0]) | (t >= c.CHOSEN[1])).astype(float)
    quakes = [c.fast(q) for q in c.D["quakes"]]
    for i, (key, name) in enumerate((("OULU", "Oulu"), ("MOSC", "Moscow"))):
        z, n = c.score([(c.fast(a), b) for a, b in zip(c.D[key], quakes)], outside)
        v, h = 50 + 50 * z[0] / n ** .5, 50 * 1.96 * z[far].std() / n ** .5
        f.text(288, 230 + 24 * i, name, 13, anchor="end")
        f.line([(x(v - h), 226 + 24 * i), (x(v + h), 226 + 24 * i)], BLUE, 3)
        f.dot(x(v), 226 + 24 * i, BLUE, 6)
        f.text(x(v + h) + 10, 230 + 24 * i, f"{v:.1f}% ({v - h:.1f} to {v + h:.1f})", 13)
    return f


def record_temptation():
    c = module("record-temptation")
    counts = c.D["record_high"][:, 1].sum(0).astype(float)          # volunteers 1950-84
    keep = c.X >= -8
    t, n = c.X[keep], counts[:, keep]
    d, w = np.log(n[0]) - np.log(n[1]), 1 / np.sqrt(1 / n[0] + 1 / n[1])
    fit = (t <= -2) | (t >= 3)
    seen = 100 * np.expm1(d - np.polyval(np.polyfit(t[fit], d[fit], 2, w=w[fit]), t))
    ties, broken = n[0][t == 0][0], n[0][t == 1][0]
    f = Figure(372, "Tied records were not nudged into new ones",
               "Surplus of daily highs by distance from the record of that date. The observed surplus stays near zero at a tie and one degree above. Moving one tie in five would leave a gap at the tie and a peak one degree above.")
    x, y = axes(f, 80, 84, 600, 210, (-8.5, 6.5), (-30, 30), range(-8, 7, 2), (-30, -20, -10, 0, 10, 20, 30),
                "daily high minus the old record of that date (°F)", "Surplus of values against the records of the dates one week away", "{:+g}", "{:+g}%")
    for at, v in ((0, -20), (1, 20 * ties / broken)):
        f.out.append(f'<circle cx="{x(at):.1f}" cy="{y(v):.1f}" r="6" fill="#fff" stroke="{ORANGE}" stroke-width="2.5"/>')
        f.line([(x(at), y(0)), (x(at), y(v) + (8 if v > 0 else -8))], ORANGE, 1.5, "4 4")
    f.line([(x(a), y(v)) for a, v in zip(t, seen)], BLUE, 2)
    for a, v in zip(t, seen):
        f.dot(x(a), y(v), BLUE, 5)
    f.text(x(0) - 12, y(-20) + 5, "tie", 13, ORANGE, "end", 600)
    f.text(x(1) + 12, y(20 * ties / broken) + 5, "new record by 1 °F", 13, ORANGE, weight=600)
    f.dot(30, 356, BLUE, 5)
    f.text(42, 360, "observed, volunteers 1950–84", 13)
    f.out.append(f'<circle cx="262" cy="356" r="5" fill="#fff" stroke="{ORANGE}" stroke-width="2.5"/>')
    f.text(274, 360, "what moving one tie in five to a new record would give", 13)
    return f


def timetable_outage():
    c = module("timetable-outage")
    f = Figure(392, "Two timetables that look alike until one departure is cancelled",
               "Two clocks with period 12 and six departures each. Gaps and time differences agree. After the worst single cancellation the longest gap is 5 in the first and 6 in the second.")
    for cx, name, a in ((190, "Timetable 1", {0, 1, 2, 4, 7, 8}), (530, "Timetable 2", {0, 1, 2, 5, 6, 8})):
        gone = max(sorted(a), key=lambda q: max(c.gaps(a - {q}, 12)))
        left = sorted(a - {gone})
        gaps = c.gaps(left, 12)
        k = gaps.index(max(gaps))
        assert gaps[k] == c.worst(a, 12, 2)
        f.text(cx, 62, name, 15, anchor="middle", weight=600)
        points, names = ring(cx, 200, 92, 12), ring(cx, 204, 118, 12)
        f.line(ring(cx, 200, 92, 120) + [points[0]], "#b5b5b5", 1.5)
        arc = [2 * math.pi * (left[k] + gaps[k] * s / 40) / 12 for s in range(41)]
        f.line([(cx + 92 * math.sin(t), 200 - 92 * math.cos(t)) for t in arc], ORANGE, 6)
        for i in range(12):
            f.text(*names[i], str(i), 12, INK if i in a else SOFT, "middle", 600 if i in a else 400)
            if i == gone:
                f.dot(*points[i], "#fff", 9)
                f.cross(*points[i], 6)
            elif i in a:
                f.dot(*points[i], BLUE, 8)
            else:
                f.dot(*points[i], "#b5b5b5", 3)
        f.text(cx, 192, "longest gap", 13, SOFT, "middle")
        f.text(cx, 220, str(gaps[k]), 26, ORANGE, "middle", 600)
        f.text(cx, 346, f"gaps before: {', '.join(map(str, sorted(c.gaps(a, 12))))}", 13, anchor="middle")
    f.dot(30, 372, BLUE, 6)
    f.text(42, 376, "departure", 13)
    f.cross(130, 372, 5)
    f.text(142, 376, "the cancellation that hurts most", 13)
    f.text(360, 376, "The six gaps and all time differences agree.", 13, SOFT)
    return f


def window_shape_rule():
    c = module("window-shape-rule")
    with contextlib.redirect_stdout(io.StringIO()) as text:
        c.scan(np.random.default_rng(20261223))
    rows = [(float(r), -float(m)) for r, m in re.findall(r"ratio ([\d.]+)\).*?mean ([-+][\d.]+)", text.getvalue())]
    f = Figure(400, "Why a longer memory wins only in a band of ratios",
               "Mean payoff of the longer memory against the ratio of the two lengths. Games follow the one-cycle curve at small ratios and the two-cycle curve from about 2.5 on, which crosses zero at 3.")
    x, y = axes(f, 80, 84, 600, 230, (1, 4), (-.5, .3), (1, 1.5, 2, 2.5, 3, 3.5, 4), (-.4, -.2, 0, .2), "ratio of the memory lengths r",
                "Mean payoff of the longer memory. The shorter one counts 41 moves.", ytext="{:+.1f}")
    grid = np.linspace(1, 4, 90)
    f.line([(x(r), y((1 - r) / (1 + r))) for r in grid if (1 - r) / (1 + r) > -.5], SOFT, 1.5, "5 4")
    f.line([(x(r), y((3 - r) / (1 + r))) for r in grid if (3 - r) / (1 + r) < .3], ORANGE, 1.5, "5 4")
    f.text(x(2.02), y(-.43), "wave with one cycle: (1 − r)/(1 + r)", 13, SOFT, "end")
    f.text(x(2.33), y(.25), "wave with two cycles: (3 − r)/(1 + r)", 13, ORANGE)
    f.line([(x(r), y(m)) for r, m in rows], BLUE, 2)
    for r, m in rows:
        f.dot(x(r), y(m), BLUE, 5)
    f.text(x(1.03), y(0) - 10, "above this line the longer memory wins", 13, SOFT)
    f.dot(30, 382, BLUE, 5)
    f.text(42, 386, "average of 200 games from random starts, for thirteen longer lengths from 49 to 167", 13)
    return f


def blocking_planes():
    c = module("blocking-planes")
    points, lines = c.plane(4, "A")
    chosen = {tuple(map(int, "1" + s)) for s in c.examples["A", 4].split()}
    sets = [{p for i, p in enumerate(points) if q >> i & 1} for q in sorted(lines)]
    classes = []
    for q in sets:
        for k in classes:
            if not any(q & other for other in k):
                k.append(q)
                break
        else:
            classes.append([q])
    assert len(classes) == 5 and all(len(k) == 4 for k in classes)
    f = Figure(300, "Eight points that touch every line but fill none",
               "The affine plane of order four has 16 points and 20 lines. Five panels show the five families of four parallel lines. Every line holds at least one and at most three of the eight chosen points.")
    f.text(24, 56, "The plane has 16 points and 20 lines of four points. Each panel colours one family of four parallel lines.", 13, SOFT)
    tint = ("#bcd8f8", "#fbcdb6", "#cfe8cf", "#ece0a6")
    for j, family in enumerate(classes):
        left = 24 + 138 * j
        for color, q in zip(tint, family):
            assert 0 < len(q & chosen) < 4
            for _, a, b in q:
                f.bar(left + 30 * a, 76 + 30 * (3 - b), 28, 28, color)
        for _, a, b in chosen:
            f.dot(left + 30 * a + 14, 76 + 30 * (3 - b) + 14, INK, 7)
        f.text(left + 59, 216, " · ".join(str(len(q & chosen)) for q in family), 13, anchor="middle", weight=600)
    f.text(24, 242, "Below each panel: chosen points on each of its four lines. Never 0, never 4.", 13)
    f.text(24, 264, "The same eight points appear in all panels. No set of seven has this property.", 13)
    f.text(24, 286, "Lines look scattered because the coordinates come from the field with four elements.", 12, SOFT)
    return f


def grid_shapes():
    c = module("grid-shapes")
    chosen = {tuple(k if i == j else 0 for i in range(3)) for j in range(3) for k in range(4)} | {(1, 1, 2), (1, 2, 3), (2, 3, 1), (3, 3, 2)}
    assert len(chosen) == 14 and c.valid(sorted(chosen), 3)
    f = Figure(300, "Fourteen points in a cube without a parallelogram",
               "Four layers of a cube with four points along each edge. Fourteen chosen points contain no parallelogram. Counting along parallel lines would allow nineteen.")
    f.text(24, 56, "A cube with four points along each edge, cut into its four layers", 13, SOFT)
    for z in range(4):
        left = 40 + 172 * z
        f.text(left + 48, 84, f"layer {z}", 13, anchor="middle", weight=600)
        for k in range(4):
            f.line([(left + 32 * k, 102), (left + 32 * k, 198)])
            f.line([(left, 102 + 32 * k), (left + 96, 102 + 32 * k)])
        for a in range(4):
            for b in range(4):
                here = (a, b, z) in chosen
                axis = here and (a, b, z).count(0) >= 2
                f.dot(left + 32 * a, 198 - 32 * b, (BLUE if axis else ORANGE) if here else "#c9c9c9", 8 if here else 3)
    f.dot(32, 230, BLUE, 7)
    f.text(46, 235, "ten points on the three axes", 13)
    f.dot(252, 230, ORANGE, 7)
    f.text(266, 235, "four more", 13)
    f.text(24, 262, "No four chosen points form a parallelogram, and any 15 points contain one.", 13)
    f.text(24, 283, "Counting distances along parallel lines gives the weaker limit 19.", 13, SOFT)
    return f


def sum_gaps():
    a, b = (0, 1, 2, 6, 9), (0, 3, 7, 8, 9)
    sums, differences = {i + j for i in a for j in b}, {i - j for i in a for j in b}
    f = Figure(310, "Five more sums than differences, within a span of 9",
               "The sets 0, 1, 2, 6, 9 and 0, 3, 7, 8, 9. Their sums cover all nineteen values from 0 to 18. Their differences cover only fourteen of the nineteen values from minus 9 to 9.")
    for row, (name, s) in enumerate((("A", a), ("B", b))):
        y = 72 + 38 * row
        f.text(24, y + 5, name, 15, weight=600)
        for k in range(10):
            here = k in s
            f.bar(120 + 30 * k, y - 13, 27, 27, BLUE if here else "#f1f1f1")
            f.text(133.5 + 30 * k, y + 5, str(k), 13, "#fff" if here else "#b5b5b5", "middle", 600 if here else 400)
    for y, name, s, lo in ((170, "a + b", sums, 0), (226, "a − b", differences, -9)):
        f.text(24, y + 5, name, 15, weight=600)
        for k in range(19):
            here = lo + k in s
            f.bar(120 + 30 * k, y - 13, 27, 27, "#dcebfd" if here else "#fde3d6")
            f.text(133.5 + 30 * k, y + 5, str(lo + k).replace("-", "−"), 13, INK if here else ORANGE, "middle")
        f.text(120, y + 32, f"{len(s)} of 19 values occur" + ("" if len(s) == 19 else "; the orange ones never do"), 13, SOFT)
    f.text(24, 294, "With A = B, the same surplus of five needs a span of 32.", 13)
    return f


def folded_progressions():
    d = 16
    free = lambda s, n: all((3 * i - x - y - z) % n for x, y, z in combinations(s, 3) for i in (x, y, z))
    half = next(s for s in combinations(range(d), 4) if free(s, d) and all((x + d // 2) % d not in s for x in s))
    copied = {x + h for x in half for h in (0, d)}
    best = {0, 1, 5, 6, 8, 17, 18, 21, 22}
    assert free(copied, 2 * d) and free(best, 2 * d)
    f = Figure(400, "Letting the two halves differ gains one point",
               "Two circles with 32 positions. Copying the best half gives eight points. Choosing three points in one half only gives nine. Neither choice contains three equally spaced points.")
    for cx, name, s in ((190, "Both halves alike", copied), (530, "Halves may differ", best)):
        points = ring(cx, 210, 112, 2 * d, math.pi / (2 * d))
        f.text(cx, 64, name, 15, anchor="middle", weight=600)
        f.line([(cx, 86), (cx, 334)], "#b5b5b5", 1, "4 4")
        for x in range(d):
            if x in s and x + d in s:
                f.line([points[x], points[x + d]], "#a9cdf5", 1.5)
        for x, p in enumerate(points):
            f.dot(*p, "#c9c9c9" if x not in s else BLUE if (x + d) % (2 * d) in s else ORANGE, 8 if x in s else 3)
        f.bar(cx - 34, 188, 68, 42, "#fff")
        f.text(cx, 219, str(len(s)), 28, anchor="middle", weight=600)
    f.dot(32, 362, BLUE, 7)
    f.text(46, 367, "chosen in both halves", 13)
    f.dot(222, 362, ORANGE, 7)
    f.text(236, 367, "chosen in one half only", 13)
    f.text(24, 390, "No three chosen positions are equally spaced around the circle of 32. The dashed line separates the halves.", 13, SOFT)
    return f


def two_labels():
    c = module("two-labels")
    group, label = np.repeat(np.arange(4), 2), [1, 1, 2, 2, 3, 3, 1, 2]
    assert c.worst_list(group, label) == 2 and c.fewest(4, 2) == 3
    color = ("#e4e4e4", BLUE, ORANGE, "#3a9d6e", "#8b62c9")
    f = Figure(384, "One person leaves two answers, but the whole table holds five",
               "Right answers for all pairs of eight people in four groups of two. Every row has two answers. The table has five, so labels must tell groups apart. Three labels are enough.")
    left, top, size = 100, 84, 30
    f.text(left + 4 * size, 62, "second person, with label", 13, SOFT, "middle")
    f.text(24, top - 6, "first", 13, SOFT)
    for i in range(8):
        f.text(left + size * i + 14, top - 5, str(label[i]), 14, anchor="middle", weight=600)
        f.text(left - 12, top + size * i + 19, str(label[i]), 14, anchor="end", weight=600)
        for j in range(8):
            f.bar(left + size * j, top + size * i, size - 2, size - 2, "#fff" if i == j else color[c.answer(group, i, j)])
    f.text(390, 100, "Colour: the right answer for that pair", 14, weight=600)
    f.bar(390, 114, 16, 16, color[0])
    f.text(414, 127, "common answer, when the groups differ", 13)
    for k in range(4):
        f.bar(390 + 24 * k, 140, 16, 16, color[k + 1])
    f.text(490, 153, "one answer for each group", 13)
    f.text(390, 194, "One person known", 14, weight=600)
    f.text(390, 214, "Each row has only two colours, so the", 13)
    f.text(390, 232, "receiver can name both without a label.", 13)
    f.text(390, 266, "Nobody known", 14, weight=600)
    f.text(390, 286, "Five colours are possible. Any two labels", 13)
    f.text(390, 304, "must leave at most two of them. Here three", 13)
    f.text(390, 322, "different labels do it, and two cannot.", 13)
    f.text(24, 366, "Eight people in four groups of two. For n people the hardest case needs of order n^(2/3) labels.", 13, SOFT)
    return f


def dwell_variance():
    c = module("dwell-variance", "dwell_precision")
    f = Figure(400, "The price of a regular stay",
               "Least dissipation per change of letter against the variance of the stay, for two, three, five and unlimited hidden states. Each curve with n states rises without limit at variance 1/n.")
    x, y = axes(f, 80, 84, 600, 230, (0, 1), (0, 12), (0, .2, .4, .6, .8, 1), (0, 3, 6, 9, 12), "variance of the stay ÷ squared mean   (smaller = more regular)",
                "Least entropy production per change of letter")
    for n, color in ((2, ORANGE), (3, "#3a9d6e"), (5, "#8b62c9"), (None, BLUE)):
        lo = 1 / n if n else 0
        if n:
            f.line([(x(lo), 84), (x(lo), 314)], color, 1, "3 4")
        p = [(v, c.optimum([(v, n), (1., 1)])[1]) for v in lo + (1 - lo) * np.r_[np.geomspace(1e-7, .02, 80), np.linspace(.021, .9999, 160)]]
        p = [q for q in p if q[1] <= 12]
        f.line([(x(v), y(e)) for v, e in p], color, 2.5)
        v = min(p, key=lambda q: abs(q[1] - 11.2))[0]
        f.text(x(v) + (9 if n else -9), y(11.2) + 5, f"{n} states" if n else "no limit", 13, color, "start" if n else "end", 600)
    f.text(24, 386, "Dotted: with n states the variance cannot fall to 1/n at any finite cost. The other letter has no prescribed variance.", 12, SOFT)
    return f


def when_finite_is_enough():
    c = module("when-finite-is-enough", "grid")
    f = Figure(410, "When three states are the best possible",
               "Map of waiting times by net flow r and total traffic tau. Above a rising curve the three-state machine is the best of all. Below it every finite machine can be beaten.")
    x, y = axes(f, 80, 84, 600, 240, (0, 1), (0, 6), (0, .2, .4, .6, .8, 1), range(7), "net flow r between the two hidden states", "total traffic τ between the two hidden states")
    grid = np.linspace(.01, .999, 100)
    limit = [c.brentq(lambda t: c.criterion(r, t), r + .02 * r + 1e-3, 200) for r in grid]
    edge = [(x(r), y(t)) for r, t in zip(grid, limit) if t <= 6]
    edge.append((x(1), edge[-1][1]))
    shade = lambda pts, color: f.out.append(f'<polygon points="{" ".join(f"{a:.1f},{b:.1f}" for a, b in pts)}" fill="{color}"/>')
    shade([(x(0), y(1.5))] + edge + [(x(1), y(6)), (x(0), y(6))], "#dcebfd")
    shade([(x(0), y(0))] + [(x(0), y(1.5))] + edge + [(x(1), y(1))], "#fde3d6")
    f.line([(x(0), y(1.5))] + edge, INK, 2)
    f.text(x(.08), y(4.6), "Three states are the best possible", 15, BLUE, weight=600)
    f.text(x(.08), y(4.6) + 20, "No machine of any size does better.", 13)
    f.text(x(.36), y(1.35), "No finite machine is best", 15, ORANGE, weight=600)
    f.text(x(.36), y(1.35) + 20, "More hidden states always help a little more.", 13)
    t = c.brentq(lambda q: c.criterion(.6, q), .65, 50)
    f.dot(x(.6), y(t), INK, 5)
    f.text(x(.6) - 10, y(t) - 10, f"r = 3/5: τ ≈ {t:.3f}", 13, anchor="end")
    f.text(24, 396, "Each point is one waiting time with two decay rates. Below the line τ = r no such waiting time exists.", 12, SOFT)
    return f


def rotation_states():
    c = module("rotation-states")
    top = 12
    f = Figure(400, "Twenty-four causes, but no limit on the states",
               "Hidden states needed for a record with a built-in rotation of p/n of a turn. It is 8n for each fraction in lowest terms, so nearby angles need very different numbers. The number of causes stays at 24.")
    x, y = axes(f, 80, 84, 600, 236, (0, 1), (0, 115), (0, .25, .5, .75, 1), (0, 24, 50, 75, 100), "built-in rotation, in turns", "Hidden states needed to produce the record")
    for n in range(3, top + 1):
        for p in range(1, n):
            if math.gcd(p, n) == 1:
                f.line([(x(p / n), y(0)), (x(p / n), y(8 * n))], "#a9cdf5", 1.5)
                f.dot(x(p / n), y(8 * n), BLUE, 4.5)
    f.line([(80, y(24)), (680, y(24))], ORANGE, 2.5)
    f.line([(x(c.ALPHA), y(0)), (x(c.ALPHA), 84)], INK, 1.5, "4 4")
    f.text(x(c.ALPHA) + 8, 98, "√2 − 1 turns: no finite number is enough", 13, weight=600)
    f.dot(30, 380, BLUE, 5)
    f.text(42, 385, f"8n states for p/n of a turn, drawn up to n = {top}", 13)
    f.line([(372, 380), (392, 380)], ORANGE, 2.5)
    f.text(400, 385, "24 causes at any cut, for every rotation", 13)
    return f


def loop_twist():
    c = module("loop-twist")
    f = Figure(390, "With one loop length and memory agree; with two they separate",
               "Shortest winding length and hidden states needed, against the number of phases N. With one loop both grow in proportion to N. With two loops the states grow in proportion and the largest shortest winding length only like the square root.")
    sizes = [2 * j * j + 2 * j + 1 for j in range(1, 9)]
    two = [3 * max(c.shortest(n, s) for s in range(n)) for n in sizes]
    for left, name, see, keep in ((76, "One loop of length 3", [3 * n for n in sizes], [3 * n + 2 for n in sizes]),
                                  (412, "Two loops of length 3", two, [5 * n + 2 for n in sizes])):
        f.text(left, 62, name, 14, weight=600)
        x, y = axes(f, left, 80, 268, 220, (0, 150), (0, 750), (0, 50, 100, 150), (0, 250, 500, 750), "number of phases N")
        for data, color in ((keep, BLUE), (see, ORANGE)):
            f.line([(x(n), y(v)) for n, v in zip(sizes, data)], color, 2.5)
            for n, v in zip(sizes, data):
                f.dot(x(n), y(v), color, 4)
        f.text(x(145), y(keep[-1]) - 10, str(keep[-1]), 13, BLUE, "end", 600)
        one = left < 100
        f.text(x(145) + 8 * one, y(see[-1]) + (16 if one else -10), str(see[-1]), 13, ORANGE, "start" if one else "end", 600)
    f.dot(30, 366, ORANGE, 6)
    f.text(42, 371, "shortest winding length", 13)
    f.dot(252, 366, BLUE, 6)
    f.text(264, 371, "hidden states needed to reproduce the record", 13)
    return f


def foundations():
    c = module("foundations")
    F = c.F
    f = Figure(400, "Same lamp, same number of states, but only one runs in a circle",
               "Two machines with three states, two red and one blue. Both give the same colour probabilities. The first has equal rates in both directions on every link. The second carries a net current of one half.")
    for cx, name, q in ((190, "In equilibrium", c.REFERENCE), (530, "With a steady current", c.generator(F(2), F(1, 2)))):
        c.stationary(q, c.UNIFORM)
        net = c.UNIFORM[0] * (q[0][1] - q[1][0])
        f.text(cx, 62, name, 15, anchor="middle", weight=600)
        place = [(cx - 100, 126), (cx + 100, 126), (cx, 290)]
        for i, j in ((0, 1), (1, 2), (2, 0)):
            for a, b in ((i, j), (j, i)):
                strong = net and (a, b) == (i, j)
                (mx, my), v = arrow(f, place[a], place[b], INK if strong else "#a5a5a5", 3 if strong else 2, 32, 7)
                f.text(mx + 16 * v[0], my + 16 * v[1] + 5, str(q[a][b]), 14, INK, "middle", 600 if strong else 400)
        for k, (px, py) in enumerate(place):
            f.dot(px, py, "#d8453a" if k < 2 else BLUE, 25)
            f.text(px, py + 5, "red" if k < 2 else "blue", 13, "#fff", "middle", 600)
        f.text(cx, 350, f"net current {net}" if net else "no net current", 14, anchor="middle", weight=600)
    f.text(24, 384, "Numbers are jump rates. The probability of every sequence of colours at every choice of times is the same.", 13, SOFT)
    return f


def finite_motion():
    c = module("finite-motion")
    h = c.generator([1, 2, 3, 4, 5])
    f = Figure(400, "A lamp that forces a walk on a pentagon",
               "Five red vertices in a ring, each with a private blue room. All walking and entry rates are one. The return rates from the rooms are 1 to 5, which makes the vertices distinguishable.")
    inner, outer = ring(200, 216, 78, 5), ring(200, 216, 150, 5)
    for i in range(5):
        j = (i + 1) % 5
        assert h[i][j] == h[j][i] == h[i][5 + i] == 1
        f.line([inner[i], inner[j]], INK, 2.5)
        arrow(f, inner[i], outer[i], "#a5a5a5", 2, 21, 5)
        mid, v = arrow(f, outer[i], inner[i], BLUE, 2.5, 21, 5)
        f.text(mid[0] + 13 * v[0], mid[1] + 13 * v[1] + 5, str(h[5 + i][i]), 14, BLUE, "middle", 600)
    for i in range(5):
        f.dot(*inner[i], "#d8453a", 17)
        f.text(inner[i][0], inner[i][1] + 5, str(i + 1), 14, "#fff", "middle", 600)
        f.dot(*outer[i], BLUE, 15)
    f.dot(420, 90, "#d8453a", 9)
    f.text(438, 95, "red: walking on the pentagon", 14)
    f.dot(420, 120, BLUE, 9)
    f.text(438, 125, "blue: waiting in a private room", 14)
    f.text(412, 166, "What the observer sees", 14, weight=600)
    f.text(412, 186, "Only red or blue, never the vertex.", 13)
    f.text(412, 222, "Why the vertices can be told apart", 14, weight=600)
    f.text(412, 242, "Each room is left at its own rate, 1 to 5.", 13)
    f.text(412, 260, "All other rates are 1.", 13)
    f.text(412, 296, "What follows", 14, weight=600)
    f.text(412, 316, "The exact probabilities of all strings of", 13)
    f.text(412, 334, "19 readings force these ten states on", 13)
    f.text(412, 352, "every equilibrium model.", 13)
    return f


def resource_tradeoffs():
    p = .001
    flip, on, off = 1., 1., (1 - p) / p                              # colour flips, switch on, switch off
    Q = np.array([[-flip - on, flip, on, 0], [flip, -flip - on, 0, on], [off, 0, -flip - off, flip], [0, off, flip, -flip - off]])
    pi = np.array([1 - p, 1 - p, p, p]) / 2
    colour = np.array([0, 1, 1, 0])

    def power(A, t):
        w, U = np.linalg.eig(A)
        return (U * np.exp(w * t) @ np.linalg.inv(U)).real

    def law(A, start, shown, t):
        P, out = power(A, t), []
        for word in np.ndindex(2, 2, 2):
            v = start * (shown == word[0])
            for w in word[1:]:
                v = (v @ P) * (shown == w)
            out.append(v.sum())
        return np.array(out)
    plain = np.array([[-1., 1.], [1., -1.]])
    distance = abs(law(Q, pi, colour, .5) - law(plain, np.array([.5, .5]), np.array([0, 1]), .5)).sum() / 2
    assert abs(distance - .000870223) < 1e-8                       # the value in the README
    same = colour[:, None] == colour
    quiet = pi @ power(np.where(same, Q, 0), 1.).sum(1)
    f = Figure(370, "Flashes too short for the readings to see",
               "Two colour signals over one time unit with three readings. They agree at the readings. The second also has very brief flashes in between, so a full recording tells the two apart.")
    red, left, width = "#d8453a", 170, 510
    turns, flashes = (.62,), (.17, .36, .83)
    for y, name, extra in ((92, "Target", ()), (172, "Competitor", flashes)):
        f.text(24, y + 22, name, 14, weight=600)
        f.bar(left, y, width * turns[0], 34, red)
        f.bar(left + width * turns[0], y, width * (1 - turns[0]), 34, BLUE)
        for t in extra:
            f.bar(left + width * t, y, 3, 34, BLUE if t < turns[0] else red)
    f.text(24, 210, "with flashes", 13, SOFT)
    for t in (0, .5, 1):
        f.line([(left + width * t, 78), (left + width * t, 220)], INK, 1.5, "4 4")
        f.text(left + width * t, 70, "reading", 12, SOFT, "middle")
    f.text(24, 256, "Over one time unit", 14, weight=600)
    f.text(470, 256, "target", 13, SOFT, "end")
    f.text(620, 256, "competitor", 13, SOFT, "end")
    f.text(24, 282, "Chance that the colour never changes", 13)
    f.text(470, 282, f"{100 * math.exp(-1):.1f}%", 14, anchor="end", weight=600)
    f.text(620, 282, f"{100 * quiet:.1f}%", 14, anchor="end", weight=600)
    f.text(24, 308, "Largest difference in probability for any event at the three readings", 13)
    f.text(620, 308, f"{100 * distance:.2f}%", 14, anchor="end", weight=600)
    f.text(24, 350, f"The competitor is in a flash {100 * p:g}% of the time. Flashes are drawn much wider than they are.", 12, SOFT)
    return f


def nearly_balanced_links():
    c = module("nearly-balanced-links", "activity")
    parts, rows = (4, 8, 16, 32, 64), []
    for n in parts:
        with contextlib.redirect_stdout(io.StringIO()) as text:
            c.subdivision(n)
        delta, waste, traffic = map(float, re.search(r"delta=(\S+) I=(\S+) .*=(\S+)$", text.getvalue().strip()).groups())
        rows.append((delta, 2 * traffic / delta ** 2, waste))
    f = Figure(330, "Every link nearly balanced, yet the waste stays",
               "Machines with the same record in which two links are split into 4 to 64 parts. The bias of each link falls and the number of internal steps rises. The dissipation hardly changes.")
    f.text(24, 56, "One record, produced by machines in which two links are split into more and more small steps", 13, SOFT)
    for j, (name, color, text) in enumerate((("Largest bias of a link", BLUE, "{:.2f}"), ("Internal steps per visit", BLUE, "{:,.0f}"), ("Dissipation inside B", ORANGE, "{:.3f}"))):
        left, data = 30 + 232 * j, [r[j] for r in rows]
        f.text(left, 90, name, 14, weight=600)
        f.line([(left, 260), (left + 196, 260)], SOFT)
        for k, v in enumerate(data):
            h = 130 * v / max(data)
            f.bar(left + 4 + 39 * k, 260 - h, 31, h, color)
            f.text(left + 19.5 + 39 * k, 254 - h, text.format(v), 12, anchor="middle")
            f.text(left + 19.5 + 39 * k, 277, str(parts[k]), 12, SOFT, "middle")
        f.text(left + 98, 296, "parts per link", 12, SOFT, "middle")
    f.text(24, 320, "Bias: logarithm of the ratio of the flows in the two directions. Zero would be perfect balance.", 12, SOFT)
    return f


def period_origin():
    c = module("period-origin")
    f = Figure(400, "How large must a wave be to belong to the source?",
               "Sine waves at the threshold amplitude for one to four detectors whose efficiency is only known to lie between one half and one. The threshold falls from 60% to about 2.5%.")
    f.text(24, 56, "The smallest sine wave that rules out a constant source, when each detector works at an unknown 50% to 100%", 13, SOFT)
    for k in range(1, 5):
        delta = c.sine_threshold(k)
        left, top = (24, 372)[(k - 1) % 2], (82, 226)[(k - 1) // 2]
        f.text(left, top + 12, f"{k} detector" + "s" * (k > 1), 14, weight=600)
        f.text(left + 324, top + 12, f"± {100 * float(delta):.1f}%" + (f"  ({delta})" if k < 3 else ""), 14, ORANGE, "end", 600)
        middle = top + 72
        f.line([(left, middle), (left + 324, middle)], SOFT, 1, "4 4")
        f.line([(left + 324 * t / 90, middle - 72 * float(delta) * math.sin(4 * math.pi * t / 90)) for t in range(91)], BLUE, 3)
    f.text(24, 368, "A smaller wave can be produced by a constant source and changing detectors, however long one records.", 13)
    f.text(24, 388, "Dashed: constant rate. Heights are drawn to the same scale.", 12, SOFT)
    return f


FIGURES = {n: globals()[n.replace("-", "_")] for n in (
    "exact-macro-laws", "hidden-dissipation", "hidden-celsius", "extra-terms", "order-free-ratings",
    "window-memory", "team-withdrawal", "anonymous-sampling", "fifo-markov", "collective-law",
    "pagerank-distance", "scan-order", "month-first", "shifted-table", "cosmic-earthquakes",
    "record-temptation", "timetable-outage", "window-shape-rule", "blocking-planes", "grid-shapes",
    "sum-gaps", "folded-progressions", "two-labels", "dwell-variance", "when-finite-is-enough",
    "rotation-states", "loop-twist", "foundations", "finite-motion", "resource-tradeoffs",
    "nearly-balanced-links", "period-origin",
)}

if __name__ == "__main__":
    for name in sys.argv[1:] or FIGURES:
        FIGURES[name]().save(STUDIES / name / "figure.svg")
        print(f"studies/{name}/figure.svg")
