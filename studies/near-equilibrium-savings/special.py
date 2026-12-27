"""Proof for all two-exponential realizations of the P_(1/20) renewal law."""
import json
from fractions import Fraction as F
from math import ceil, comb, exp, log
from pathlib import Path


F0 = F(80, 441)
C = 4-F0
S = F(2425918, 10**6)
RATE = F(7, 20)


def reduced_log(z):
    assert 1 <= z <= 2
    r = (z-1)/(z+1)
    s, t = F(0), r
    for i in range(13):
        s += 2*t/(2*i+1)
        t *= r*r
    return s, s+2*t/(27*(1-r*r))


LOG2 = reduced_log(F(2))


def log_bounds(z):
    assert z > 0
    if z < 1:
        a, b = log_bounds(1/z)
        return -b, -a
    m = z.numerator.bit_length()-z.denominator.bit_length()
    if 2**m > z:
        m -= 1
    # Limit the cost even if z has a large numerator.
    w = z/2**m
    unit = 10**16
    p = F((w*unit)//1,unit)
    q = F(-((-w*unit)//1),unit)
    lo = reduced_log(p)[0]+m*LOG2[0]
    hi = reduced_log(q)[1]+m*LOG2[1]
    return F((lo*unit)//1,unit), F(-((-hi*unit)//1),unit)


def positive_triple(x, b, c):
    """Verify x*(k-1)*log(k)+b*k+c >= 0 for every k>0."""
    if x == 0:
        return b >= 0 and c >= 0
    assert x > 0
    # Newton proposes a contact point. Only rational inequalities decide.
    target = float(-b/x)
    t = target-1 if target>1 else -log(2.-target)
    for _ in range(12):
        t -= (t+1-exp(-t)-target)/(1+exp(-t))
    r = F(ceil(exp(t)*10**11)+1,10**11)
    lower, upper = log_bounds(r)
    return b+x*(lower+1-1/r) >= 0 and c+x*(1-upper-r) >= 0


def plus(*polys):
    out = [F(0)]*max(map(len,polys))
    for p in polys:
        for j, x in enumerate(p):
            out[j] += x
    return out


def times(p,q):
    out = [F(0)]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            out[i+j] += x*y
    return out


def bernstein(p, width):
    """Degree five Bernstein coefficients on [0, width]."""
    assert len(p) <= 6
    z = [v*width**j/comb(5,j) for j,v in enumerate(p)]
    return [sum(comb(i,j)*z[j] for j in range(min(i+1,len(p)))) for i in range(6)]


def bisect(rows):
    left, right = [rows[0]], [rows[-1]]
    while len(rows)>1:
        rows = [tuple((x+y)/2 for x,y in zip(r,t)) for r,t in zip(rows,rows[1:])]
        left.append(rows[0])
        right.append(rows[-1])
    return left, right[::-1]


def check_cell(rows,lo,hi):
    if all(positive_triple(*r) for r in rows):
        return 1
    if not positive_triple(*rows[0]) or not positive_triple(*rows[-1]):
        raise ArithmeticError(f"contact at {float(lo)} or {float(hi)} not certified")
    mid = (lo+hi)/2
    left,right = bisect(rows)
    return check_cell(left,lo,mid)+check_cell(right,mid,hi)


def prove(data):
    assert S>2 and (S-2)**2>F0
    A, B, h, u = (F(data[key],10**12) for key in ("A","B","h0","u0"))
    a = F(0)
    cells = 0
    for endpoint, control in data["pieces"]:
        b = F(endpoint,10**9)
        z = F(control,10**10)
        assert a < b <= S
        l = S-a
        # Ascending powers of (x-a), integrating h' and U' exactly.
        hp = [h,4*z+z*z*l*l,-z*z*l,z*z/3]
        up = [u,h-2*z*l,3*z+z*z*l*l/2,-z*z*l/3,z*z/12]
        X = [a,F(1)]
        Y = times(X,plus(up,[-A-B*a,-B]))
        Z = plus(times([-a,F(-1)],up),[4*(4-S-a),F(-4)],
                 times(hp,[a*a-4*a+C,2*a-4,F(1)]))
        rows = list(zip(*(bernstein(p,b-a) for p in (X,Y,Z))))
        cells += check_cell(rows,a,b)
        h,u = (sum(v*(b-a)**i for i,v in enumerate(p)) for p in (hp,up))
        a = b
    assert a == S
    cost = RATE*(A+B*F0)
    assert cost > F(272732,100000)
    print(f"two-exponential lower certificate {float(cost):.12f}, {cells} intervals")
    return cost


if __name__ == "__main__":
    prove(json.loads(Path(__file__).with_name("dual.json").read_text(encoding="utf-8")))
