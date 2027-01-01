"""区間の最良ビット数の係数を有理数で挟む。reading-interval.md を参照。"""

from fractions import Fraction as Q
from math import comb, factorial


ORDER = 70
TRIALS = [
    # 両端から求まる exp(2L)、L の近似値、2,4,... 次の密度係数の分子
    ("[0.1,0.5]", Q(27, 11), 448970796602979,
     [-1604961184796, 8722733641, -41081004, 178646, -723, 3],
     [-1009942586068, 4658998561, -20911728, 89684, -361, 1]),
    ("[0.5,0.9]", Q(19, 3), 922913345249166,
     [-5953827209854, 108454248686, -1438013511, 11349407, 78587, -5648, 144, -3],
     [-3818553416095, 58793979442, -732992651, 5506913, 45221, -2948, 74, -1]),
]


def logarithm(x):
    """下限と幅。x は 1 以上の有理数。"""
    x = Q(x)
    assert x >= 1
    v = (x - 1) / (x + 1)
    n = 128
    lo = 2 * sum(v**j / j for j in range(1, 2*n, 2))
    return lo, 2 * v**(2*n+1) / ((2*n+1) * (1 - v*v))


def log_series(a):
    """a は定数項 1 の級数。a (log a)' = a' で係数を決める。"""
    b = [Q(0)]
    for j in range(1, len(a)):
        b.append(a[j] - sum((i * b[i] * a[j-i] for i in range(1, j)), Q(0)) / j)
    return b


def even_moment(n, j):
    """逆正弦分布での t^(2n) T_(2j)(t) の積分。"""
    return Q(comb(2*n, n-j), 4**n) if j <= n else Q(0)


def energy(length, data, mixed):
    b = [Q(1)] + [Q(x, 10**14) for x in data]
    assert sum(map(abs, b[1:])) < 1 and len(b) <= ORDER+1
    moments = [sum(y * even_moment(i, j) for j, y in enumerate(b))
               for i in range(ORDER+1)]
    # 特異項を除く核の積分をまず t のべきで表す。
    power = [Q(0)] * (ORDER+1)
    for j in range(1, ORDER+1):
        c = REGULAR[j] * (length/2)**(2*j)
        if mixed:
            c *= (1 + Q(1, 4**j)) / 2
        for i in range(j+1):
            power[i] += c * comb(2*j, 2*i) * moments[j-i]
    # Chebyshev 係数に戻し、対数特異項の積分を加える。
    coeff = [sum(power[i] * even_moment(i, j) for i in range(j, ORDER+1))
             for j in range(ORDER+1)]
    radius = sum(abs(2*coeff[j] + (b[j]/(2*j) if j < len(b) else 0))
                 for j in range(1, ORDER+1))
    lo, width = logarithm(4 / length)
    center = coeff[0] + lo
    if mixed:
        center += LOG2 / 2
        width += ERR2 / 2
    radius += width + 3*Q(4, 5)**(2*ORDER+2)
    # 真の L との相違による費用。|x g'(x)|<=1 を使う。
    radius += Q(1, 10**15) / (length - Q(1, 10**15))
    return center - 3*radius, center + radius


def enclosure(lo, hi):
    assert isinstance(lo, Q) and isinstance(hi, Q)
    scale = 10**10
    a, b = lo*scale // 1, -((-hi)*scale // 1)
    return f"[{a//scale}.{a%scale:010d}, {b//scale}.{b%scale:010d}]"


if __name__ == "__main__":
    LOG2, ERR2 = logarithm(2)
    cosh = log_series([Q(1, factorial(2*i)) for i in range(ORDER+1)])
    sinhc = log_series([Q(1, factorial(2*i+1)) for i in range(ORDER+1)])
    REGULAR = [a-b for a, b in zip(cosh, sinhc)]
    for name, ratio, mid, update, read in TRIALS:
        x, err = logarithm(ratio)
        length = Q(mid, 10**15)
        assert abs(x/2-length) + err/2 <= Q(1, 10**15)
        assert 0 < length < 1
        bounds = []
        for mixed, data in enumerate((update, read)):
            low, high = energy(length, data, mixed)
            assert 0 < low <= high
            bounds.append((low, high))
            print(name, ("update", "read")[mixed], "energy", enclosure(low, high),
                  "bits/p^2", enclosure(LOG2/(4*high), (LOG2+ERR2)/(4*low)))
        (a, b), (c, d) = bounds
        print("saving", enclosure(1-b/c, 1-a/d))
