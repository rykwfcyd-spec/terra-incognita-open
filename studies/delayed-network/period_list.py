"""同じ入力法則を与える二説明から全ての発生最小周期を求める。標準ライブラリのみ。"""
import json
from argparse import ArgumentParser
from fractions import Fraction as Q
from math import isqrt, prod
from period_triples import first_h, triple_dot


def divisors(n):
    small = [d for d in range(1, isqrt(n)+1) if n % d == 0]
    return small + [n//d for d in reversed(small) if d*d < n]


def prime_divisors(n):
    for d in divisors(n)[1:]:
        if n % d == 0:
            yield d
            while n % d == 0:
                n //= d


def roots(poly):
    """有理根又は最小多項式 x²+b x+c と平方根の符号で表した実根。"""
    c, b, a = poly
    if not a:
        return {(-c)/b} if b else set()
    b, c = b/a, c/a
    disc = b*b - 4*c
    if disc < 0:
        return set()
    r = Q(isqrt(disc.numerator), isqrt(disc.denominator))
    if r*r == disc:
        return {(-b+r)/2, (-b-r)/2}
    return {(b, c, -1), (b, c, 1)}


def vanishes(poly, x):
    c, b, a = poly
    if isinstance(x, tuple):
        linear, constant, _ = x
        return b == a*linear and c == a*constant
    return c + x*(b+a*x) == 0


def allows(constraints, x):
    for c, b, strict in constraints:
        if not isinstance(x, tuple) or not b:
            value = c + b*x if b else c
            if value < 0 or strict and not value:
                return False
        else:
            # 2(c+bx) = u + v √disc はこの場合零にはならない。
            linear, constant, sign = x
            disc = linear*linear - 4*constant
            u, v = 2*c - b*linear, b*sign
            if v > 0:
                if u < 0 and u*u > v*v*disc:
                    return False
            elif u <= 0 or u*u < v*v*disc:
                return False
    return True


def label(x):
    if isinstance(x, tuple):
        b, c, s = x
        return f"({-b} {'+' if s > 0 else '-'} √({b*b-4*c}))/2"
    return str(x)


def check_models(raw):
    models = [[(Q(v), tuple(tuple(map(Q, p)) for p in rows))
               for v, rows in model] for model in raw]
    m0, m1 = models
    if not m0 or len(m0) != len(m1) or m0 == m1:
        raise ValueError("二説明を相異なる同じ長さの一周期として指定してください")
    n, k = len(m0[0][1]), len(m0[0][1][0])-1
    if k < 0 or n < 4 or n <= k+1:
        raise ValueError("地点数は4以上かつ最大遅れ+1より大きくしてください")
    for model in models:
        for v, rows in model:
            if v <= 0 or len(rows) != n or any(
                    len(p) != k+1 or min(p) < 0 or not 0 < sum(p) < 1 for p in rows):
                raise ValueError("発生量、検出確率、地点数又は遅れが条件外です")
            if sum(p[0] > 0 for p in rows) < 2:
                raise ValueError("即時の二地点が必要です")
        for i in range(len(model)):
            for c in range(n):
                if not any(model[(i-u) % len(model)][1][c][u] for u in range(k+1)):
                    raise ValueError("入力平均が零の地点と時刻があります")
    return m0, m1, k


def restricted(m0, m1, k, i, past=False):
    """i から i+K までの変数に残る発生行。過去だけなら符号を反転して H を得る。"""
    out = []
    for delta in range(int(past), k+1):
        j = (i-delta) % len(m0)
        if m0[j] == m1[j]:
            continue
        for model, sign in ((m0, 1), (m1, -1)):
            v, rows = model[j]
            out.append((-sign*v if past else sign*v,
                        [p[delta:] + (0,)*delta for p in rows]))
    return out


def earliest_error(terms, triples=False):
    """最早時刻が今である全ての係数の二乗差の和。"""
    total = 0
    for j, (v, rows) in enumerate(terms):
        for i, (w, cols) in enumerate(terms[:j+1]):
            if triples:
                total += (1 if i == j else 2)*v*w*triple_dot(rows, cols)
                continue
            now = later = 1
            for p, q in zip(rows, cols):
                tail = 1 + sum(x*y for x, y in zip(p[1:], q[1:]) if x and y)
                later *= tail
                now *= tail + p[0]*q[0]
            total += (1 if i == j else 2)*v*w*(now-later)
    return total


def initial_constant(terms):
    """全地点の係数で重みを付け、定数項を求める。"""
    numerator = denominator = 0
    for v, rows in terms:
        left = right = 0
        for w, cols in terms:
            dots = [sum(x*y for x, y in zip(p, q) if x and y)
                    for p, q in zip(rows, cols)]
            left += w*dots[0]
            right += w*prod(dots[1:])
            denominator += v*w*prod(dots)
        numerator += v*left*right
    return numerator/denominator


def solve(raw, triples=False):
    m0, m1, k = check_models(raw)
    t = len(m0)
    for i in range(t):
        if earliest_error(restricted(m0, m1, k, i), triples):
            raise ValueError(f"時刻 {i} を最早とする共有平均に違いがあります")
    h = first_h(m0, m1) if triples else initial_constant(restricted(m0, m1, k, 0, past=True))
    b = Q(1)
    # 渡された共通周期の二倍まで扱う。h_t z_t = c_t z/(1+d_t z)。
    p = 2*t
    constraints, flux, cumulative = [], [], [Q(0)]
    for (v, rows), (w, cols) in zip(2*m0, 2*m1):
        flux.append((b*h, b-1))
        cumulative.append(cumulative[-1]+v)
        h += w-v
        if (v, rows) == (w, cols):
            continue
        a, f = [c for c, row in enumerate(rows) if row[0]]
        for c, other in ((a, f), (f, a)):
            x, y = v*rows[other][0], b*w*cols[other][0]
            for r, s in zip(rows[c], cols[c]):
                constraints.append((x*r, y*s-x*r, False))
            u = x*(1-sum(rows[c]))
            constraints.append((u, y*(1-sum(cols[c]))-u, True))
        b *= w*cols[a][0]*cols[f][0]/(v*rows[a][0]*rows[f][0])
        constraints.append((1, b-1, True))

    if b != 1:
        periods = {next(d for d in divisors(t) if all(
            model[i][0] == model[(i+d) % t][0] for i in range(t))) for model in (m0, m1)}
        return {"最小周期": sorted(periods), "周期説明の個数": 2}

    cumulative += [cumulative[-1]+x for x in cumulative[1:]]
    mean = cumulative[p]/p

    def equations(d):
        for i, (x, u) in enumerate(flux):
            y, v = flux[(i+d) % p]
            a = cumulative[i+d]-cumulative[i]-d*mean
            poly = (a, a*(u+v)+y-x, a*u*v+y*u-x*v)
            if any(poly):
                yield poly

    g = next(d for d in divisors(p) if next(equations(d), None) is None)
    possible = set()
    for prime in prime_divisors(g):
        possible.update(roots(next(equations(g//prime))))
    exceptions = {}
    for x in sorted(possible, key=label):
        if allows(constraints, x):
            d = next(d for d in divisors(g) if all(vanishes(q, x) for q in equations(d)))
            if d < g:
                exceptions[label(x)] = d
    return {"最小周期": sorted({g, *exceptions.values()}), "例外以外の最小周期": g,
            "比 z と例外の最小周期": exceptions, "周期説明の個数": "区間全体"}


def example(doubling=False):
    """7 地点、最大遅れ 5。二つの有理数の説明を組み立てる。"""
    n, k = 7, 5
    size = 2*k if doubling else 4*k
    slots = [(0, 1), (2, 3), (4, 5), (6,), ()]
    quarter, half = Q(1, 4), Q(1, 2)

    def model(h):
        out = []
        for i in range(size):
            phase = i % k
            rows = [[Q(0)]*(k+1) for _ in range(n)]
            for c in range(n):
                delay = next(u for u in range(k) if c in slots[(phase+u) % k])
                rows[c][delay] = quarter
            if phase < k-2:
                x = half if i < 2*k else Q(1, 3)
                y = half if doubling else 1+Q(1, 32)-x
                if (i//k) % 2:
                    x, y = 1-x, 1-y
                nxt = (1-x)*(1-y)*h/(x*y-h)
                v = 1-h+nxt
                for c, p in zip(slots[phase], (x, y)):
                    rows[c][0] = quarter*(p-h)/v
                    rows[c][k] = quarter-rows[c][0]
                h = nxt
            elif phase == k-2:
                v = 1-2*h
                rows[6][0] = rows[6][k] = quarter*half
                rows[0][0] = quarter/v
                h = -h
            else:
                v = 1
                rows = [[quarter/(k+1)]*(k+1) for _ in range(n)]
            out.append((v, rows))
        return out

    return [model(Q(0)), model(Q(1, 64))]


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("file", nargs="?", help="二つの周期説明を収めた JSON")
    parser.add_argument("--double", action="store_true", help="記録周期の二倍が必要な例")
    parser.add_argument("--triples", action="store_true", help="三地点までの共有平均だけで列挙")
    args = parser.parse_args()
    if args.file:
        with open(args.file, encoding="utf-8-sig") as stream:
            data = json.load(stream, parse_float=Q)
    else:
        data = example(args.double)
    print(json.dumps(solve(data, triples=args.triples), ensure_ascii=False, indent=2))
