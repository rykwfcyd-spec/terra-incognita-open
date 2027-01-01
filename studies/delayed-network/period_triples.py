"""三地点までの共有平均の内積と、差の定数項の計算。"""
from fractions import Fraction as Q


def triple_dot(rows, cols):
    """一つ以上の現在の項を含む、次数 1～3 の係数の内積。"""
    later = [1, 0, 0, 0]
    now = [1, 0, 0, 0]
    for p, q in zip(rows, cols):
        tail = sum(x*y for x, y in zip(p[1:], q[1:]) if x and y)
        full = tail+p[0]*q[0]
        for j in (3, 2, 1):
            if tail:
                later[j] += tail*later[j-1]
            if full:
                now[j] += full*now[j-1]
    return sum(now)-sum(later)


def first_h(m0, m1):
    offset = Q(0)
    for (v, rows), (w, cols) in zip(m0, m1):
        if (v, rows) == (w, cols):
            continue
        a, b = [c for c, row in enumerate(rows) if row[0]]
        r, s = rows[a][0], rows[b][0]
        u, y = cols[a][0], cols[b][0]
        k = v*r*s-w*u*y
        if k:
            return (v*r-w*u)*(v*s-w*y)/k + offset
        offset += v-w
    raise ValueError("二地点の即時共有平均が異なる行がありません")
