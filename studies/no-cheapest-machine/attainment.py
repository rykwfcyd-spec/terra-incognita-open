"""Rational four-state perturbations of the three-state cycle."""
from fractions import Fraction as F
from special import log_bounds


def case(q):
    r = (1-q)/(1+q)
    z = r*r
    # Parameter chosen so the square root is rational.
    a = F(1000,1001)
    t = 1-a*a
    h = r/a
    w = (1-t)/2
    assert 0 < h < 1
    # Order +, centre, - in y=1-x.
    y = [h,F(0),-h]
    x = [1-s for s in y]
    mass = [w,t,w]
    b = [m*s for m,s in zip(mass,x)]
    incoming = [w*(1+h+t*h*h), t*(1-z), w*(1-h+t*h*h)]
    L = [[F(0)]*3 for _ in range(3)]
    for i in (0,2):
        L[i][1] = w*(2+(2-t)*y[i])
        L[1][i] = w*(2-t*y[i]-t*h*h)
    assert sum(incoming) == sum(b) == sum(mass) == 1
    assert sum(u*s for u,s in zip(incoming,x)) == 1-z
    for i in range(3):
        assert incoming[i]+sum(row[i] for row in L) == b[i]+sum(L[i])
        drift = sum(p*(x[j]-x[i]) for j,p in enumerate(L[i]))
        assert drift == mass[i]*(x[i]*x[i]-4*x[i]+3+z)

    def upper(p,q):
        assert p > 0 and q > 0
        return abs(p-q)*log_bounds(max(p,q)/min(p,q))[1]

    cost = sum(upper(u,v) for u,v in zip(incoming,b))
    cost += sum(upper(L[i][1],L[1][i]) for i in (0,2))
    lower = 3*r*log_bounds(1/q)[0]
    assert cost < lower
    # Convert from cost per visit to the original time unit.
    print(f"q={q}, rate improvement, rounded lower certificate "
          f"{float((lower-cost)*(1+q)/3):.10g}")


if __name__ == "__main__":
    for q in (F(1,20),F(1,2),F(9,10)):
        case(q)
