"""Recompute the 81 word probabilities of THREE-COLORS.md exactly."""


def three_colors():
    """Equation (3) in THREE-COLORS.md, keeping the phase in rational coordinates."""
    from fractions import Fraction as F
    from itertools import product

    def vector(a, offset):
        x, y = (F(-4, 48), F(-3*a, 48)) if a else (F(1, 6), 0)
        s = 24 if offset > 0 else -24
        for _ in range(abs(offset)):
            x, y = (7*x-s*y)/25, (s*x+7*y)/25
        return x, y

    def dot(v, w):
        return v[0]*w[0] + v[1]*w[1]

    d = {-1: F(20, 48), 0: F(1, 6), 1: F(20, 48)}
    counts = []
    for a, b, c in product(d, repeat=3):
        v, w, u = vector(a, 0), vector(b, a), vector(c, a+b)
        mass = (d[a]*d[b]*d[c] + (d[a]*dot(w,u) + d[b]*dot(v,u) + d[c]*dot(v,w))/2)/3
        counts.append(mass*829440)
    assert counts == [19823,7622,20975,6470,4160,6650,21875,6650,20975,
                      7622,3008,6650,4160,3200,4160,6650,3008,7622,
                      20975,6650,21875,6650,4160,6470,20975,7622,19823]
    assert 3*sum(counts) == 829440
    print(3*len(counts), "positive probabilities with denominator 829440")


if __name__ == "__main__":
    three_colors()
