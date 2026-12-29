"""Draw the figures of the studies from their data and calculations.

python tools/figures.py          write studies/NAME/figure.svg for every study below
python tools/figures.py NAME ... only these
"""
import importlib
import math
import sys
from html import escape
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
            ("Elo, games in actual order", "order matters", rho(d['actual'])),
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
    f = Figure(350, "When does an anonymous sample reveal the twist?",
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
    f.text(360, 202, "A and B repeat at the right to show the closing links. Each server fails independently with probability ½.", 13, SOFT, "middle")
    a, b = [c.stopped(m, t, p) for t in (0, 1)]
    for k in range(1, 7):
        tv = sum(abs(x - y) for x, y in zip(c.sample(a, k), c.sample(b, k))) / 2
        x = 24 + 113 * (k - 1)
        f.bar(x, 222, 105, 72, "#fff0e8" if tv else "#edf5ff")
        f.text(x + 52, 246, f"k = {k}", 13, SOFT, "middle")
        f.text(x + 52, 277, str(tv), 17, anchor="middle", weight=600)
    f.text(24, 326, "Total variation distance for k sampled services. Zero means the two records have identical laws.", 13)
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
            f.text(cx, 252 - h, f"{v:.2%}", 13, anchor="middle")
    f.text(24, 316, notes, 13, SOFT)
    return f


def fifo_markov():
    c = module("fifo-markov")
    rates = [(f"Room for {k} pages", [c.miss_rate(chain, k) for chain in (c.B, c.C)]) for k in (4, 5)]
    return grouped_bars("A larger FIFO cache misses more requests",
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


def crossing_plot(title, description, measure, axis, ticks, yticks, value, root, root_text, winners):
    f = Figure(366, title, description)
    f.text(24, 58, measure, 13, SOFT)
    def x(t):
        return 90 + 588 * (t - ticks[0]) / (ticks[-1] - ticks[0])
    def y(v):
        return 270 - 162 * (v - yticks[0]) / (yticks[-1] - yticks[0])
    for t in yticks:
        f.line([(90, y(t)), (678, y(t))], SOFT if t == 0 else GRID)
        f.text(79, y(t) + 4, f"{t:+.3f}" if t else "0", 12, SOFT, "end")
    for t in ticks:
        f.text(x(t), 292, f"{t:g}", 12, SOFT, "middle")
    f.line([(x(root), 102), (x(root), 270)], SOFT, 1, "4 4")
    for j, (lo, hi) in enumerate([(ticks[0], root), (root, ticks[-1])]):
        color = (BLUE, ORANGE)[j]
        f.line([(x(t), y(value(t))) for t in np.linspace(lo, hi, 65)], color, 3)
        mid = (x(lo) + x(hi)) / 2
        f.text(mid, 88, winners[j], 14, anchor="middle", weight=600)
        f.line([(x(lo) + 4, 97), (x(hi) - 4, 97)], color, 3)
    f.dot(x(root), y(0), INK, 5)
    f.text(384, 317, axis, 14, anchor="middle")
    f.text(384, 349, root_text, 14, anchor="middle", weight=600)
    return f


def pagerank_distance():
    c = module("pagerank-distance")
    graph = c.doubled(c.party(4))
    def difference(alpha):
        scores = c.pagerank(graph, alpha)[0]
        return scores[2] - scores[1]
    return crossing_plot("A point two steps away can outrank a neighbour",
                         "In the 16-point example the opposite point outranks the direct copy below a restart probability of 2/9. The copy leads above it.",
                         "PageRank of the opposite point (two steps) minus that of the copy (one step)",
                         "Restart probability α", np.arange(.05, .36, .05), np.arange(-5, 4) * .002,
                         difference, 2/9, "In the 16-point example, the scores tie at α = 2/9.",
                         ["Opposite point ahead", "Direct neighbour ahead"])


def scan_order():
    c = module("scan-order")
    edges, alt, block = c.complete(3), [0, 3, 1, 4, 2, 5], list(range(6))
    def difference(beta):
        model = c.Model(6, edges, beta)
        return model.gap(alt) - model.gap(block)
    root = c.turn(6, edges, alt, block, .2, 1)
    return crossing_plot("Which update order is faster as the magnet cools?",
                         "On the complete three-by-three bipartite network, the alternating order overtakes the two-block order near inverse temperature 0.419.",
                         "Spectral gap per sweep for alternating updates minus the gap for two blocks on K₃,₃",
                         "Inverse temperature β   →   colder", np.arange(.3, .71, .05), np.arange(-7, 3) * .002,
                         difference, root, f"The gaps cross near β = {root:.6f}. A larger gap means faster convergence.",
                         ["Two blocks faster", "Alternating faster"])


FIGURES = {"exact-macro-laws": exact_macro_laws, "hidden-dissipation": hidden_dissipation, "hidden-celsius": hidden_celsius,
           "extra-terms": extra_terms, "order-free-ratings": order_free_ratings,
           "window-memory": window_memory,
           "team-withdrawal": team_withdrawal,
           "anonymous-sampling": anonymous_sampling,
           "fifo-markov": fifo_markov,
           "collective-law": collective_law,
           "pagerank-distance": pagerank_distance,
           "scan-order": scan_order}

if __name__ == "__main__":
    for name in sys.argv[1:] or FIGURES:
        FIGURES[name]().save(STUDIES / name / "figure.svg")
        print(f"studies/{name}/figure.svg")
