"""厳密な区間比較による一ビットの大域判定。bit-turn.md と PROOF.md を参照。"""

from functools import lru_cache
from math import isqrt

# 各数値は格子の番号、または固定小数点の整数である。
G = 10000
B = 10**98
ERR = 10**30
TAIL = 14 * G


def index(a):
    """0.01 程度の単純な定数を文字列で与える。"""
    i, _, f = str(a).partition(".")
    assert len(f) <= 4
    return (-1 if i.startswith("-") else 1) * (abs(int(i)) * G + int(f.ljust(4, "0")))


def arctan(q):
    return sum((-1)**i * (B // ((2*i+1) * q**(2*i+1))) for i in range(100))


PI = 16 * arctan(5) - 4 * arctan(239)
DENS = [isqrt(B**3 // (2*PI))]
RIGHT = [B // 2]
for j in range(TAIL):
    # h=1/G、x=j/G の φ(x+h) と φ の積分を同時に更新する。
    z, y = 0, DENS[-1]
    new, step = y, y // G
    for k in range(1, 23):
        z, y = y, -(j*y + z) // (k*G*G)
        new += y
        step += y // (G*(k+1))
    DENS.append(new)
    RIGHT.append(RIGHT[-1] - step)


def pdf(i):
    return DENS[abs(i)]


def q(i):
    return RIGHT[i] if i >= 0 else B - RIGHT[-i]


def bin_mass(i, j):
    return q(i) - q(j)


def flo(a, b):
    return a * B // b


def cei(a, b):
    return -((-a * B) // b)


def times(a, b):
    return a*b // B


def uptimes(a, b):
    return -((-a*b) // B)


def frac(s):
    return index(s)*(B//G)


def short(x):
    return x*10**8//B


def jlo(i):
    return flo((pdf(i)-ERR)**2, (q(i)+ERR)*(B-q(i)+ERR))


def jhi(i):
    return cei((pdf(i)+ERR)**2, (q(i)-ERR)*(B-q(i)-ERR))


def uhigh(d):
    return min(jhi(0), B - flo((pdf(d)-ERR)**2*G**2, (pdf(0)+ERR)**2*(G**2+d*d)))


def radius(s, d):
    # l-d の下限と上限を返す。s,d はいずれも非負。
    lo, hi = s, s+G
    target = RIGHT[s]
    assert RIGHT[hi]+RIGHT[hi+2*d] < target-3*ERR
    while hi-lo > 1:
        v = (lo+hi)//2
        a = RIGHT[v] + RIGHT[v+2*d] - target
        if a > 3*ERR:
            lo = v
        elif a < -3*ERR:
            hi = v
        else:
            assert RIGHT[v-1]+RIGHT[v-1+2*d] >= target+3*ERR
            assert RIGHT[v+1]+RIGHT[v+1+2*d] <= target-3*ERR
            return v-1, v+1
    return lo, hi


def gap(s, d):
    # J(s)(1-η(d,s)) の下限。
    if d == 0:
        return jlo(s)
    lo, hi = radius(s, d)
    rem = DENS[s]-DENS[lo]+DENS[hi+2*d]-3*ERR
    return max(0, flo((DENS[s]-ERR)*rem, (RIGHT[s]+ERR)*(B-RIGHT[s]+ERR)))


def tail_cap(m, h):
    # 正側で m の後の積分の上限。U は単調非減少。
    return sum(uptimes(uhigh(i+h), bin_mass(m+i, m+i+h)+2*ERR)
               for i in range(0, G, h)) + uptimes(jhi(0), q(m+G)+ERR)


@lru_cache(None)
def cap(m, h):
    return tail_cap(m, h)


@lru_cache(None)
def loss(a, m, h):
    return sum(times(gap(a+i+h, max(m-i, 0)), bin_mass(i, i+h)-2*ERR)
               for i in range(0, 4*G, h))


def shift(a):
    # 0.32 (1 - exp(-a²/4)) で √2 の上限に 1.415 を使う。
    return times(frac("0.32"), B-cei(pdf(1000*a//1415)+ERR, pdf(0)-ERR))


def check_coarse(a0, a1, m0, m1, limit, h=100):
    # C_1(a,m) ≤ cap(m0) - loss(a1,m1)。
    # limit=None なら 2.16 C_1 < 中央をずらす損失。
    target = shift(a0)*100//216 if limit is None else limit
    if cap(m0, h) < target:
        return 1
    if cap(m0, h) - loss(a1, m1, h) < target:
        return 1
    if max(a1-a0, m1-m0) > 2*h:
        if a1-a0 >= m1-m0:
            a = (a0+a1)//2
            return (check_coarse(a0,a,m0,m1,limit,h) +
                    check_coarse(a,a1,m0,m1,limit,h))
        m = (m0+m1)//2
        return (check_coarse(a0,a1,m0,m,limit,h) +
                check_coarse(a0,a1,m,m1,limit,h))
    assert h > 1, (a0,a1,m0,m1,limit,short(cap(m0,h)-loss(a1,m1,h)))
    return check_coarse(a0, a1, m0, m1, limit, {100:25, 25:5, 5:1}[h])



def exclude_small_turn():
    # 0≤t≤1、および 0≤m≤0.74。後者は |tW-m| が確率的に最大となる m=0.74 のみ必要。
    h = 50
    M = 7400
    upper = [uhigh(i) for i in range(7*G+1)]
    low = [jlo(i) for i in range(6*G+1)]
    bounds = []
    for t in range(0,G,h):
        d = -2*uptimes(upper[0]+B, q(6*G)+ERR)
        for w in range(0,6*G,h):
            x = t*w//G
            y = ((t+h)*(w+h)+G-1)//G
            p = bin_mass(w,w+h)
            d += 2*times(p-2*ERR,low[y])
            d -= uptimes(p+2*ERR,upper[y+M]+upper[max(abs(x-M),abs(y-M))])
        bounds.append(d)
    assert min(bounds)>0
    return min(bounds)


def large_center():
    # |a|≥2, J((2-|W|)_+) の期待から得る上限を E J(W) の下限と比較する。
    h=100
    d = -2*(q(6*G)+ERR)
    for w in range(0,6*G,h):
        p = bin_mass(w,w+h)
        d += 2*times(p-2*ERR,jlo(w+h))
        d -= 2*uptimes(p+2*ERR,jhi(max(2*G-w-h,0)))
    assert d>0
    assert q(40000)+ERR < frac("0.0001")
    return d


def front():
    # u0=0.5, 2≤m, a≤0.12, 積分 v∈[0.5,1.8] での追加損失の係数。
    h = 50
    z = 0
    for i in range(5000,18000,h):
        s0, s = 1200+i, 1200+i+h
        d = 20000-i-h
        lo,hi = radius(s0,d)
        eta = flo(pdf(hi)-pdf(lo+2*d)-2*ERR, pdf(s0)+ERR)
        z += times(times(times(bin_mass(i,i+h)-2*ERR,jlo(s)),eta),B*i//G)
    assert z > frac("0.09")
    assert flo(pdf(6100)-ERR,uptimes(pdf(0)+ERR, pdf(0)+ERR)) > 2*B
    return z


if __name__ == "__main__":
    print("small turn", short(exclude_small_turn()))
    print("large center", short(large_center()))
    print("front", short(front()))
    print("shift", check_coarse(1200, 20000, 7400, 40000, None), flush=True)
    print("later turn", check_coarse(0, 1200, 20000, 40000, frac("0.0006")), flush=True)
    print("early turn", check_coarse(0, 1200, 7400, 20000, -frac("0.0008")), flush=True)
