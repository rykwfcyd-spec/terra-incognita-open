"""Independent high-precision checks for proofs/size.md. Standard library only."""
from decimal import Decimal as D, localcontext


def coefficients(s):
    t = (s*s-1)/2
    c = 1/(2-s)
    k = s**3*(2-s)/(2*t**3*(2*s-1))
    eta = 1+1/(4*t**2)-t*k/2
    return t, c, k, eta


def discrepancy(points, masses, errors, s):
    tau, c, k, _ = coefficients(s)
    # Integrate the square of an affine function exactly over each interval.
    H = I = J = D(0)
    value = sum(w*e*e for w,e in zip(masses,errors))
    for v,u,w,e in zip(points,points[1:],masses,errors):
        H -= v*w
        I += (v*v-1)*w
        J += e*w
        assert H > 0
        a = J+2*tau**2*k*(v*H+c*I)
        b = J+2*tau**2*k*(u*H+c*I)
        value += (u-v)*(a*a+a*b+b*b)/(6*tau*H)
    return value


def direct(r, points, masses, errors, s):
    tau, _, k, eta = coefficients(s)
    F = [eta*(v*v-1)+e for v,e in zip(points,errors)]
    f1 = sum(w*v*f for w,v,f in zip(masses,points,F))
    assert abs(f1) > D("0.01")  # exercise the asymmetric correction
    lam = r*((4+(r*f1)**2).sqrt()-r*f1)/2
    x = [1-lam*v for v in points]
    a = [w*(1+lam*v+r*r*f) for w,v,f in zip(masses,points,F)]
    b = [w*t for w,t in zip(masses,x)]
    assert abs(sum(a)-1)+abs(sum(b)-1) < D("1e-60")
    assert abs(sum(ai*t for ai,t in zip(a,x))-1+r*r) < D("1e-60")
    M = 1+2*tau+r*r
    pairs = list(zip(a,b))
    left = net = D(0)
    for i,(w,t) in enumerate(zip(masses,x)):
        net += a[i]-b[i]
        drift = w*(t*t-2*(1+tau)*t+M)-left*(x[i-1]-t)
        if i+1 == len(x):
            assert abs(drift) < D("1e-60")
            break
        right = drift/(x[i+1]-t)
        left = right-net
        pairs.append((right,left))
    assert min(min(pair) for pair in pairs) > 0
    cost = sum((p-q)*(p/q).ln() for p,q in pairs)
    return (cost-(4+2/tau)*r*r)/r**4 - (D(4)/3+2/(3*tau**3)-2*tau**3*k*k/3)


def asymmetric():
    pts = list(map(D, (-2,0,1)))
    w = [D(1)/6,D(1)/2,D(1)/3]
    e = [D(1),-D(1)/3,D(0)]
    s = D(4)/3
    predicted = discrepancy(pts,w,e,s)
    measured = direct(D("1e-9"),pts,w,e,s)
    assert abs(predicted-measured) < D("1e-6")
    print(f"Asymmetric, predicted {predicted:.12f}, reconstructed {measured:.12f}")


def grid(n):
    # s = 8/7. The limiting density in v = u/sqrt(7) is proportional to
    # (1-v^2)^2, the placement density to 1-v^2 on [-1,1].
    s = D(8)/7
    knots = [D(-1)]
    for j in range(1,n//2):
        target = 4*D(j)/n-2
        lo, hi = D(-1), D(0)
        for _ in range(105):
            v = (lo+hi)/2
            if v*(3-v*v) < target:
                lo = v
            else:
                hi = v
        knots.append((lo+hi)/2)
    knots += [D(0)]+[-v for v in reversed(knots)]

    def prob(v):
        return 15*(v-2*v**3/3+v**5/5)/16

    def moment(v):
        return -D(15)/96*(1-v*v)**3

    masses, points = [], []
    for a,b in zip(knots,knots[1:]):
        w = prob(b)-prob(a)
        masses.append(w)
        points.append((moment(b)-moment(a))/w)
    sd = sum(w*u*u for u,w in zip(points,masses)).sqrt()
    points = [u/sd for u in points]
    value = discrepancy(points,masses,[D(0)]*n,s)
    tau, _, k, _ = coefficients(s)
    predicted = tau**3*k*k/6 * D(490)/27
    ratio = n*n*value/predicted
    print(f"n={n}, placement cost times n^2 / limiting coefficient = {ratio:.10f}")
    return ratio


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 75
        asymmetric()
        for n in (16,64,256,1024):
            ratio = grid(n)
        assert abs(ratio-1) < D("0.01")
