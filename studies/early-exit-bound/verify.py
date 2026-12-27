"""Rational verification of the moment/onset bracket for P_(1/20).

Only the Python standard library is needed. The LP used to locate the
candidate is not needed for either proof. Bounds and decisions are exact.
"""
from fractions import Fraction as F
import json
from math import isqrt, sqrt, atanh
from pathlib import Path


def log12(x):
    assert 1 <= x <= 2
    ratio = (x-1)/(x+1)
    term = ratio
    value = F(0)
    for j in range(17):
        value += 2*term/(2*j+1)
        term *= ratio*ratio
    return value, value+2*term/(35*(1-ratio*ratio))


LOG_TWO = log12(F(2))
SCALE = 10**17


def log_positive(x):
    """Returns bounds on log(x) for x >= 1, of bounded denominator."""
    assert x >= 1
    # Drop low bits before applying the series if x has a huge denominator.
    shift = x.numerator.bit_length()-x.denominator.bit_length()
    if 2**shift > x:
        shift -= 1
    y = x/2**shift
    lo = F((y*SCALE)//1, SCALE)
    hi = F(-((-y*SCALE)//1), SCALE)
    a = log12(lo)[0]+shift*LOG_TWO[0]
    b = log12(hi)[1]+shift*LOG_TWO[1]
    return F((a*SCALE)//1, SCALE), F(-((-b*SCALE)//1), SCALE)


def sqrt_down(x):
    assert x >= 0
    return F(isqrt((x*SCALE*SCALE)//1), SCALE)


def tangent(B, H, mu):
    """Lower bound for 4d atanh(d) + B d + 2 sqrt(mu*H) sqrt(1-d^2).

    For a fixed absolute value use the worse sign. In t=sqrt(1-d^2)
    the resulting function is convex. Floats only suggest a contact point.
    """
    b = abs(B)
    p = 2*sqrt_down(mu*H)
    left, right = 0., 1.
    for _ in range(46):
        d = (left+right)/2
        if 4*(atanh(d)+d/(1-d*d))-float(p)*d/sqrt(1-d*d) < float(b):
            left = d
        else:
            right = d
    rho = d/(1+sqrt(1-d*d))
    n = 10**12
    r = F(min(n-1, max(1, round(n*rho))), n)
    t, d = (1-r*r)/(1+r*r), 2*r/(1+r*r)
    assert 0 < t < 1 and t*t+d*d == 1
    lo, hi = log_positive((1+d)/(1-d))
    base = 2*d*lo-b*d+p*t
    der_lo = p-4/t + (b-2*hi)*t/d
    der_hi = p-4/t + (b-2*lo)*t/d
    return base+min(-der_hi*t, der_lo*(1-t))


Q = F(1, 20)
Z = ((1-Q)/(1+Q))**2
F0, U, RATE = 1-Z, 3/(3+Z), (1+Q)/3


def dual(data, exponential=False):
    scale = data["scale"]
    R, K, mu, C = (F(data[name],scale) for name in ("R","K","mu","C0"))
    g = [F(v,scale) for v in data["G"]]
    n = data["grid"]
    assert len(g) == n+1 and len(data["Y"]) == n
    dx = F(2,n) if exponential else F(3,2*n)
    inv, shift, target = (Z/(2+Z), F(1), 2/(2+Z)) if exponential else (F(1), F(0), U)
    assert K > 0 and mu > 0 and g[-1] >= 0
    assert K >= shift*g[-1]
    values = []
    for i, G in enumerate(g):
        x = i*dx
        # If shift is positive this function is concave on each cell.
        H = K*x-R-(inv+shift*x)*G
        assert H >= 0
        values.append(x*G+tangent(C,H,mu))
        if i < n:
            slope = (g[i+1]-G)/dx
            y = F(data["Y"][i],scale)
            # Clip only to enforce the exact local bound after rounding.
            y = min(y,sqrt_down(slope))
            assert y*y <= slope
            C += dx*(G-x*slope+4*y)
    # The only interpolation loss is x*G(x) compared with its chord.
    A = min(min(values[i:i+2])-(g[i+1]-g[i])*dx/4 for i in range(n))
    return RATE*(A+R-K*target-mu*F0)


def correct_moments(a, x, mean):
    """Two endpoint corrections enforcing sum(a)=1 and dot(a,x)=mean."""
    diff = 1-sum(a)
    dx = mean-sum(w*t for w,t in zip(a,x,strict=True))
    add = (dx-x[0]*diff)/(x[-1]-x[0])
    a[0] += diff-add
    a[-1] += add
    assert min(a) > 0 and sum(a) == 1
    assert sum(w*t for w,t in zip(a,x,strict=True)) == mean


def edge_cost(p,q):
    assert min(p,q) > 0
    return abs(p-q)*log_positive(max(p,q)/min(p,q))[1]


def path_flows(data):
    scale = data["scale"]
    nodes, a, b, w = zip(*data["path"],strict=True)
    x = [F(3*i,2*data["grid"]) for i in nodes]
    a,b,w = [[F(z,scale) for z in row] for row in (a,b,w)]
    correct_moments(a,x,F(1))
    correct_moments(w,x,U)
    correct_moments(b,[p/v for p,v in zip(a,w)],F0)
    n = len(x)
    assert all(x[i+1]>x[i]>0 for i in range(n-1))
    # Reconstruct each directed flow on the path.
    current, moment = F(0), F(0)
    fw = [F(0)]*n
    bw = [F(0)]*n
    for i in range(n-1):
        current += a[i]-b[i]
        moment += a[i]*x[i]-w[i]
        fw[i] = (moment-x[i]*current)/(x[i+1]-x[i])
        bw[i+1] = fw[i]-current
        assert fw[i]>0 and bw[i+1]>0
    for i in range(n):
        before = (fw[i-1] if i else 0)
        after = (bw[i+1] if i+1<n else 0)
        assert a[i]+before+after == b[i]+fw[i]+bw[i]
        tmp = b[i]*x[i]
        if i:
            tmp += bw[i]*(x[i]-x[i-1])
        if i+1 < n:
            tmp += fw[i]*(x[i]-x[i+1])
        assert tmp == w[i]
    assert sum(p*q/z for p,q,z in zip(a,b,w)) == F0
    return a,b,w,fw,bw


def witness(data):
    a,b,w,fw,bw = path_flows(data)
    n = len(a)
    boundary = sum(edge_cost(p,q) for p,q in zip(a,b))
    inside = sum(edge_cost(p,q) for p,q in zip(fw[:-1],bw[1:]))
    # Density derivative at zero, from the generator directly.
    exit_rate = [b[i]/w[i] for i in range(n)]
    derivative = F(0)
    for i in range(n):
        tmp = -b[i]*exit_rate[i]
        if i:
            tmp += bw[i]*(exit_rate[i-1]-exit_rate[i])
        if i+1<n:
            tmp += fw[i]*(exit_rate[i+1]-exit_rate[i])
        derivative += a[i]*tmp/w[i]
    target_derivative = 3+Z-4*F0
    assert derivative != target_derivative
    print(f"{n} interior states, exact means, second moment, f(0), balance")
    print("density slope (rounded), witness and prescribed law:",
          f"{float(derivative):.9f}",f"{float(target_derivative):.9f}")
    return RATE*(boundary+inside)


def moment_bounds(q):
    r = (1-q)/(1+q)
    lower_log, upper_log = log_positive(1/q)
    old_lower = (1+q)/3*(2*r*lower_log+2*r*r)
    old_upper = (1+q)/3*(2*r*upper_log+2*r*r)
    cycle = (1-q)*lower_log
    assert old_upper < cycle
    print(f"q={q} original lower and cycle cost (rounded): "
          f"{float(old_lower):.10f}, {float(cycle):.10f}")
    return old_upper, cycle


def main():
    data = json.loads(Path(__file__).with_name("certificate.json").read_text(encoding="utf-8"))
    lower = dual(data)
    upper = witness(data)
    print(f"certificates (rounded): {float(lower):.12f}, {float(upper):.12f}")
    old, cycle = moment_bounds(Q)
    assert old < F(256167,100000) < lower <= upper < F(256184,100000) < cycle
    exp_data = json.loads(Path(__file__).with_name("exponential.json").read_text(encoding="utf-8"))
    exp_lower = dual(exp_data, True)
    print(f"exponential certificate (rounded): {float(exp_lower):.12f}")
    assert upper < F(262623,100000) < exp_lower < cycle
    for q in (F(1,2), F(9,10)):
        moment_bounds(q)


if __name__ == "__main__":
    main()
