"""Exact inequalities for the grouped observations."""
import csv
from fractions import Fraction as F
from itertools import combinations
from math import prod,lcm,sqrt
from pathlib import Path

BITS=[i.bit_count() for i in range(16)]
NEW=("05-12","05-19","06-03")
def transform(lo, hi):
    # 頂点の質量を正の共通倍率で拡大したときの、総量と各反応パターンの係数。
    den = lcm(lo.denominator, hi.denominator)
    low, high = int(lo*den), int(hi*den)
    a = [(-low)**k * high**(4-k) for k in BITS]
    b = [[prod((den*((j >> bit) & 1)-low) if i & (1 << bit)
               else (high-den*((j >> bit) & 1)) for bit in range(4))-a[i]
          for j in range(16)] for i in range(16)]
    return a, b


def score(a, b, counts, edits, t):
    # a + Σ b_j μ_j が非正という仮説への得点。μ_j は期待件数。
    scale = max(map(abs, b))
    beta = t*t/(2*(1-t))
    if not scale:
        if a < 0:
            raise ValueError("非負ではない定数")
        return None
    vals = [t*F(v, scale)-beta*F(v*v, scale*scale) for v in b]
    minimum = min(sum(v*n for v, n in zip(vals, row)) for row in counts)
    return t*F(a, scale)+minimum-edits*(t+beta)


TOTALS = (3350000, 3630000, 3920000)
GAMMA = F(1, 400)
SCALE = 89**4


def subsets(b):
    # 頂点 0 を含まない全ての非空部分集合。グレイ符号で一行ずつ加減する。
    row = [0]*len(b[0])
    old = 0
    for k in range(1, 1 << 15):
        mask = (k ^ (k >> 1)) << 1
        bit = mask ^ old
        add = b[bit.bit_length()-1]
        if bit & mask:
            row = [x+y for x, y in zip(row, add)]
        else:
            row = [x-y for x, y in zip(row, add)]
        old = mask
        yield mask, row


def distance_upper(b, x, y, m, n, err, gamma=GAMMA, step=48):
    # 有理数のまま、両符号のうち不利な得点だけを取る。
    first = [n*u-m*v for u, v in zip(x, y)]
    second = [n*n*u+m*m*v for u, v in zip(x, y)]
    threshold = gamma*m*n*SCALE
    t = F(1, step)
    beta = t*t/(2*(1-t))
    best_num, best_den, which = None, None, None
    point = 0
    for mask, vec in subsets(b):
        w = max(m, n)*max(map(abs, vec))
        if not w:
            continue
        mean = abs(sum(u*v for u, v in zip(first, vec)))
        moment = sum(u*v*v for u, v in zip(second, vec))
        point = max(point, mean)
        # 比較するのは定数の補正項を除いた 2 step (step-1) 倍の得点。
        num = (2*(step-1)*w*(threshold.numerator-mean*threshold.denominator)
               - moment*threshold.denominator)
        den = w*w*threshold.denominator
        if best_num is None or num*best_den < best_num*den:
            best_num, best_den, which = num, den, mask
    minimum = F(best_num, best_den)*beta-err*(t+beta)
    return minimum, which, F(point, m*n*SCALE)


def compare_days(rows):
    a, b = transform(F(1, 100), F(9, 10))
    err = sum(map(sum, rows))//4000
    print("counts", list(map(sum, rows)), "edits", err, "gamma", GAMMA)
    for i, j in combinations(range(3), 2):
        result, mask, point = distance_upper(b, rows[i], rows[j], TOTALS[i], TOTALS[j], err)
        print("upper", i, j, "subset", mask, "point", float(point), "score", float(result),
              "over39", int(result >= 39))
        assert result >= 39
        v = 4
        left = [(-a[v])*GAMMA.denominator*x-GAMMA.numerator*SCALE*y
                for x, y in zip(b[0], b[v])]
        right = [a[v]*GAMMA.denominator*x for x in b[0]]
        result = score(0, left+right, [rows[i]+rows[j]], err, F(1, 48))
        print("order", i, j, "score", float(result), "over39", int(result >= 39))
        assert result >= 39
    print("excluded", [n for n in range(1, 23) if any(gap % n == 0 for gap in (7, 15, 22))])


def shared(rows):
    a, b = transform(F(1, 100), F(9, 10))
    alpha = [F(x, SCALE) for x in a]

    def vector(row):
        return [F(sum(x*y for x, y in zip(v, row)), SCALE) for v in b]

    def middle(x, y):
        return [F(51*s+49*t, 100) for s, t in zip(x, y)]

    first, second, third = rows
    levels = [first, middle(first, second), second, middle(second, third), third]
    data = list(map(vector, levels))
    totals = [3470000, 3610000, 3750000, 3900000]

    def weights(level, total):
        return [x+y/total for x, y in zip(alpha, data[level])]

    people = [weights(k, total) for i, total in enumerate(totals) for k in (i, i+1)]
    minimum = min(map(min, people))
    diameter = max(sum(abs(a-b) for a, b in zip(v, w))/2 for v, w in combinations(people, 2))
    shift = max(sum(abs(x) for x in data[k])/(total*(total+1))
                for i, total in enumerate(totals) for k in (i, i+1))
    print("minimum", minimum, float(minimum), "diameter", diameter, float(diameter))
    print("change_for_one", float(shift),
          "strict", int(shift < minimum and diameter+shift < GAMMA))
    cap = [-data[i][4]/alpha[4] for i in (0, 2, 4)]
    delta = data[0][0]-data[4][0]
    two = GAMMA*(cap[0]+cap[2])
    three = two+GAMMA*cap[0]*(1-GAMMA/alpha[4])
    print("observed", delta, float(delta), "two", float(two), "three", float(three),
          "excluded", int(delta > three))
    # 日 0 と日 22 を二つの周期の辺で結べるという仮説の棄却。
    pos = [(-a[4])*GAMMA.denominator*x-GAMMA.numerator*SCALE*y for x, y in zip(b[0], b[4])]
    neg = [a[4]*GAMMA.denominator*x-GAMMA.numerator*SCALE*y for x, y in zip(b[0], b[4])]
    err = sum(map(sum, rows))//4000
    value = score(0, pos+neg, [first+third], err, F(1, 48))
    print("edits", err, "two_score", float(value), "at_least_39", int(value >= 39))


    assert delta > three and value>=39
    assert shift < minimum and diameter+shift < GAMMA

EDGE = 153300
EDITS = 132+45
STEP = 90


def dot(u, v):
    return sum(x*y for x, y in zip(u, v))


def project(vec, h):
    return {k: sum(x for j, x in enumerate(vec) if j & h == k)
            for k in range(16) if k & h == k}


def two_stations(a, b, rows, h):
    totals = (3550000, 3788000, 4000000 if h in (9, 12) else 4097000)
    base = [[x+dot(v, row)/m for x, v in zip(a, b)] for m, row in zip(totals, rows)]
    change = [q-p for p, q in zip(rows[0], rows[2])]
    delta = project([dot(v, change)/(totals[0]+totals[2]) for v in b], h)
    shared = []
    for i, sign in ((0, 1), (2, -1)):
        coarse = project(base[i], h)
        coarse = {k: v+sign*delta[k] for k, v in coarse.items()}
        ref = base[0] if i == 0 else list(map(max, zip(*base)))
        den = project(ref, h)
        lift = [v*coarse[k & h]/den[k & h] for k, v in enumerate(ref)]
        vectors = base+[lift]
        minimum = min(map(min, vectors))
        tv = max(sum(abs(p-q) for p, q in zip(m, n))/2 for m, n in combinations(vectors, 2))
        if (minimum < 0 or tv > GAMMA or project(lift, h) != coarse
                or any(sum(row) != 1 for row in vectors)):
            raise ValueError((h, i, minimum, tv))
        print("pair", h, "period", 4+i, "lowest", float(minimum), "tv", float(tv))
        shared.append({k: totals[i]*(x-coarse[k]) for k, x in project(a, h).items()})
    if shared[0] != shared[1]:
        raise ValueError("二局の平均が異なる")


def weight(b, h):
    return [-sum(row[j] for k, row in enumerate(b) if not k & h) for j in range(16)]


def bounds(a, b, rows, h, value, both=False):
    y = weight(b, h)
    if min(y) < 0 or any(y[j] != y[j & h] for j in range(16)):
        raise ValueError("指定局のみで計算できない重み")
    t = F(1, STEP)
    beta = t*t/(2*(1-t))
    edges, scores = [], []
    choices = [(0, 1), (2, -1)]
    if both:
        choices += [(0, -1), (2, 1)]
    for i, sign in choices:
        c = [u-sign*GAMMA*v/a[4] for u, v in zip(y, b[4])]
        w = max(max(y), max(map(abs, c)))
        centre = dot(c, rows[i])
        variance = dot([x*x for x in c], rows[i])+max(y)*value
        result = t*sign*(value-centre)/w-beta*variance/w**2-EDITS*(t+beta)
        edges.append(centre)
        scores.append(result)
    assert edges[1]>edges[0]
    print("three", h, "limits", *map(float, edges), "gap", float(edges[1]-edges[0]),
          "scores", *map(float, scores))
    return scores


def additional(rows, counts):
    a, b = transform(F(1, 100), F(9, 10))
    a = [F(x, SCALE) for x in a]
    b = [[F(x, SCALE) for x in v] for v in b]
    for h in (3, 5, 6, 9, 10, 12):
        two_stations(a, b, rows, h)
    for h in (7, 11, 13, 14):
        scores = bounds(a, b, rows, h, EDGE)
    if min(scores) < F(63, 5):
        raise ValueError("閾値での証拠量が不足")
    value = dot(weight(b, 14), counts)
    print("new combined", counts[::2], sum(counts), "value", value, float(value))
    first, last, _, high = bounds(a, b, rows, 14, value, both=True)
    print("predictions 128-130", int(value >= EDGE), int(first >= 25),
          int(max(last, high) < F(63, 5)))


    assert value>=EDGE and 13<first<25 and max(last, high)<F(63,5)
    assert scores[0]>F(63,5) and scores[1]>F(63,5)
    assert dot(weight(b,14),rows[0])<value<dot(weight(b,14),rows[2])

SET = (1, 2, 4, 14)
SIGN = [(-1)**j.bit_count() for j in range(16)]


def tv(p, q):
    return sum(abs(x-y) for x, y in zip(p, q))/2


def old_limit(rows, new, a, b):
    v = [[F(dot(r, data), SCALE) for r in b] for data in rows]
    alpha = [F(x, SCALE) for x in a]
    u = -v[1][4]/alpha[4]
    c = -sum(v[0][k] for k in SET)/v[0][0]
    lower = -(sum(v[1][k] for k in SET)+c*v[1][0])/u
    if not 0 <= c <= 1:
        raise ValueError("端点集合に付ける係数")
    amounts = [u*vec[0]/v[1][0] for vec in v]
    p = [[x+y/m for x, y in zip(alpha, vec)] for m, vec in zip(amounts, v)]
    # 第四局が上端の質量を日 7 と同じに保ち、残りの質量を下端へ配る。
    fine = [x+F(dot(r, new), SCALE)/u for x, r in zip(alpha, b)]
    q = p[1].copy()
    for j in range(0, 16, 2):
        q[j] = fine[j]+fine[j+1]-q[j+1]
    p.append(q)
    ds = [tv(p[i], p[j]) for i, j in combinations(range(4), 2)]
    if any(min(r) < 0 or sum(r) != 1 for r in p) or max(ds) != lower:
        raise ValueError("既読日の最小値が証明されない")
    print("support", SET, "c", float(c), "levels", *map(float, amounts))
    print("old_tv", *map(float, ds), "new_min_mass", float(min(q)))
    print("lower", lower, float(lower), "timesU", float(lower*u))
    return v[1], lower, u


def test_full(rows, full, a, b, old):
    v7, lower, u = old
    positivity, which = min((score(s*TOTALS[1], r, [full], 45, F(1, 18)), j)
                            for j, (s, r) in enumerate(zip(a, b)))
    print("positivity", which, float(positivity))
    results = [positivity]
    for i in range(3):
        result, mask, point = distance_upper(b, rows[i], full, TOTALS[i], TOTALS[1],
                                             EDITS, step=40)
        print("full", i, "witness", mask, "tv", float(point), "score", float(result))
        results.append(result)
    for i, sign in ((0, 1), (2, -1)):
        h = [-r-s for r, s in zip(b[0], b[1])]
        co = [F(x)-sign*GAMMA*SCALE*F(y, a[4]) for x, y in zip(h, b[4])]
        coeff = [sign*x for x in h]+[-sign*x for x in co]
        q = score(0, coeff, [full+rows[i]], EDITS, F(1, 90))
        print("unequal", i, float(q))
        results.append(q)
    v = [F(dot(r, full), SCALE) for r in b]
    shifts = sorted(s*(x-y) for s, x, y in zip(SIGN, v, v7))
    median = shifts[7]
    orig = tv(v, v7)
    triples = sum(abs(x-median) for x in shifts)/2
    print("full gap", float(orig), "triples", float(triples), "median interval",
          float(median), float(shifts[8]), "old_limit", float(lower*u))
    print("predictions 131-133", int(min(results) >= 10), int(orig > lower*u),
          int(triples > lower*u))


    assert min(results)>=10 and orig<lower*u and triples<lower*u
    v0=[[F(dot(r,row),SCALE) for r in b] for row in rows]
    prior=[[F(x,SCALE)+y*v7[0]/(u*v[0]) for x,y in zip(a,v)] for v in v0]
    new=[F(x,SCALE)+y/u for x,y in zip(a,v)]
    assert min(new)>=0 and max(tv(new,k) for k in prior)<=lower
    assert len(set(x[0] for x in v0))==3

EXTREMES = (((8,), True), ((2, 8), False), ((2, 4), True))


def tail_upper(a, b, c, d):
    # 一日目の a/(a+b) が高いという片側検定。超幾何分布の上側確率を有理数で上から押さえる。
    if min(a, b, c, d) < 0 or a*d <= b*c:
        return F(1)
    scale = 10**9
    term = scale
    subtotal = 0
    for j in range(1, min(a, d, 2048)+1):
        term = term*(a-j+1)*(d-j+1)//((b+j)*(c+j))
        subtotal += term
        if term == 0:
            break
    top = scale*(a+1)*(d+1)
    return F(top, top+subtotal*((a+1)*(d+1)-b*c))


def edited_upper(a, b, c, d, edits, step=4):
    # 逆向きへの調整を step 件ずつ上に丸める。四箇所のうちどこに誤差が入ってもよい。
    length = (edits+4*(step-1))//step
    ans = F(0)
    for x in range(length+1):
        for y in range(length-x+1):
            for z in range(length-x-y+1):
                w = length-x-y-z
                bound = tail_upper(a-step*x, b+step*y, c+step*z, d-step*w)
                ans = max(ans, bound)
    return ans


def middle(counts):
    nums = [sum(row) for row in counts]
    error = sum(nums)//4000
    print("N", nums, "edits", error, flush=True)
    bounds = []
    for i, (labels, high) in enumerate(EXTREMES):
        scores = [sum(row[j] for j in labels) for row in counts]
        print("event", NEW[i], labels, "high" if high else "low", scores,
              [round(v/n, 7) if n else None for v, n in zip(scores, nums)], flush=True)
        for j in range(3):
            if i == j:
                continue
            u, v = (i, j) if high else (j, i)
            a, b = scores[u], nums[u]-scores[u]
            c, d = scores[v], nums[v]-scores[v]
            assert a*d>b*c
            estimate = edited_upper(a, b, c, d, error)
            print("comparison", NEW[i], NEW[j], float(tail_upper(a, b, c, d)),
                  float(estimate), "below1pct", int(100*estimate < 1), flush=True)
            bounds.append(estimate)
    largest = max(bounds)
    print("fixed", float(largest), largest, "adjusted", min(1., float(30*largest)), flush=True)


    return largest

def pooled(counts, e):
    a, b, c, d = map(int, counts)
    lo_a = max(0, 20*(4879*(a-e)-16*100_000))
    lo_d = max(0, 8*(11778*(d-e)-16*100_000))
    hi_b = 8*(13354*(b+e)+16*100_000)
    hi_c = 8*(13354*(c+e)+16*100_000)
    bound = F(lo_a*lo_d, hi_b*hi_c)
    r = max(1., float(bound))
    return bound, 2*r-1+2*sqrt(r*(r-1))



def verify():
    root=Path(__file__).parent
    ratio_checks(root)
    with (root/'groups.csv').open() as f:
        data=[list(map(int,r[4:])) for r in list(csv.reader(f))[1:]]
    assert middle(data[0:6:2])<F(1,20000)
    assert F(108,1000)<middle(data[1:6:2])<F(109,1000)
    rows=[[x+y for x,y in zip(data[i],data[i+1])] for i in range(6,16,2)]
    full,part=rows[3:]
    rows=rows[:3]
    assert [sum(r) for r in rows+[full,part]]==[163253,176903,190938,176611,135094]
    compare_days(rows)
    shared(rows)
    additional(rows,part)
    a,b=transform(F(1,100),F(9,10))
    assert all(max(score(x*n,y,[row],132,F(1,2**k)) for k in range(2,8))>22 for row,n in zip(rows,TOTALS)
               for x,y in zip(a,b))
    test_full(rows,full,a,b,old_limit(rows,part,a,b))
    with (root/'clocks.csv').open() as f:
        clocks=[list(map(int,r)) for r in list(csv.reader(f))[1:]]
    assert [r[0] for r in clocks]==[501,510,512,513]
    for site,x,y,z,w,e,p,s,j,h in clocks:
        assert e==(x+y+z+w)//1000
        r,g=pooled((x,y,z,w),e)
        assert 15<=r<=25 and r>F(51**2,200)
        assert s>=35000000 and h>=90
        print(site,s,h,float(r),g)

    assert sum(row[-1]>=120 for row in clocks)>=3


def moment(counts, k, h=6):
    # 第三局が無反応の群から h 個、反応の群から 1 個を選んだときの一次と二次。
    _, a, b, z, _, c, d, w = map(int, counts)
    n, m = a+b+z, c+d+w
    blocks = min(n//h, m)
    if not blocks:
        return 0, F(0), F(0)
    x, y = a+z, b+z
    u, v = c+w, d+w
    first = (x*v-k*y*u)/(n*m)
    diag = (x*v+k*k*y*u-2*k*z*w)/(n*m)
    cross = (x*(x-1)*v+k*k*y*(y-1)*u-2*k*(x*y-z)*w)/(n*(n-1)*m)
    return blocks, blocks*first, blocks*(diag+(h-1)*cross)/h


def sensitivity(rows, k):
    t = F(1, 8)
    beta = t*t/(2*(1-t*k))
    delta = t*(1+k)+beta*(k*k-1)
    n = int(rows.sum())
    error = n//4000
    blocks, first, second = map(sum, zip(*(moment(row, k) for row in rows)))
    score = t*first-beta*second
    adjusted = score-delta*error
    return blocks, error, score, adjusted, int(adjusted >= 14), (score-14)//delta



def ratio_checks(root):
    import numpy as np
    with (root/'minutes.csv').open() as f:
        data=np.array([list(map(int,row)) for row in list(csv.reader(f))[1:]])
    for site in (513,510):
        rows=data[data[:,0]==site,1:]
        assert len(rows)==2160
        _,a,b,z,_,c,d,w=map(int,rows.sum(axis=0))
        assert (a+z)*(d+w)*20>(b+z)*(c+w)*21
        for k in (F(1),F(51,50)):
            adj=sensitivity(rows,k)[3]
            print("ratio test",site,k,float(adj))
            assert adj<14
