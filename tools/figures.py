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


FIGURES = {"exact-macro-laws": exact_macro_laws, "hidden-dissipation": hidden_dissipation, "hidden-celsius": hidden_celsius,
           "extra-terms": extra_terms, "order-free-ratings": order_free_ratings}

if __name__ == "__main__":
    for name in sys.argv[1:] or FIGURES:
        FIGURES[name]().save(STUDIES / name / "figure.svg")
        print(f"studies/{name}/figure.svg")
