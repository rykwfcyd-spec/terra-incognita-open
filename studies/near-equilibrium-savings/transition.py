"""Independent rational expansions for the equilibrium transition.

No differentiation packages. Simpson integration on a segment of length O(r)
integrates the coefficients of a smooth integrand exactly through order r^4.
"""
from fractions import Fraction as F


class Poly:
    """Q[r] modulo r^5."""
    def __init__(self, *values):
        self.v = tuple(map(F, values)) + (F(0),)*(5-len(values))

    def __getitem__(self, i):
        return self.v[i]

    def __add__(self, other):
        b = poly(other)
        return Poly(*(self[i]+b[i] for i in range(5)))

    __radd__ = __add__

    def __neg__(self):
        return Poly(*(-a for a in self.v))

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return other+(-self)

    def __mul__(self, other):
        b = poly(other)
        return Poly(*(sum(self[j]*b[i-j] for j in range(i+1)) for i in range(5)))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = poly(other)
        result = []
        for i in range(5):
            result.append((self[i]-sum(result[j]*b[i-j] for j in range(i)))/b[0])
        return Poly(*result)

    def __rtruediv__(self, other):
        return poly(other)/self

    def sqrt(self, leading):
        assert self[0] == leading**2 and leading > 0
        a = [leading]
        for i in range(1, 5):
            a.append((self[i]-sum(a[j]*a[i-j] for j in range(1, i)))/(2*leading))
        return Poly(*a)


def poly(value):
    return value if isinstance(value, Poly) else Poly(value)


def atanh_over(u):
    # u has zero constant term.
    assert u[0] == 0
    return 1+u*u/3+u*u*u*u/5


def fourth(tau, h, slope, correction):
    r = Poly(0, 1)
    Z, f, D = r*r, 1-r*r, tau*tau-r*r
    p, B, P = h-1, 2*tau+h, tau+h
    c = B/tau
    mu = 2*atanh_over(r)+2/f+atanh_over(r/tau)/tau-P/D
    mu0 = 4-h/(tau*tau)
    z = r*slope
    d = z+correction*Z
    e = r if slope >= 0 else -r

    def base(t):
        return -P/D-1/(tau+t), 1/((tau+t)*(tau+t))

    def g(t):
        if abs(slope) <= 1:
            return base(t)
        # Match value and derivative at the adjacent endpoint.
        a, b = base(e)
        shift = a+c*c/(B+e)
        tilt = b-c*c/((B+e)*(B+e))
        return (-c*c/(B+t)+shift+tilt*(t-e),
                c*c/((B+t)*(B+t))+tilt)

    def derivative(t):
        v, prime = g(t)
        return v-(B+t)*prime+4*prime.sqrt(1/tau)

    def line(t):
        return mu*f+(B+Z-p*t)*base(t)[0]

    # Reconstruct the dual solely by the two equalities and its derivative.
    H = (1+slope)/2*line(r)+(1-slope)/2*line(-r)-(B+Z-p*z)*g(z)[0]
    Ce = -4*e*(atanh_over(e)+1/f)+2*mu*e
    C = Ce+(z-e)*(derivative(e)+4*derivative((e+z)/2)+derivative(z))/6
    A = (B+e)*base(e)[0]+Ce*e+4*Z*atanh_over(e)+2*mu*f
    gap = ((B+z)*g(z)[0]+C*d+4*d*d*atanh_over(d)
           +2*(mu*H*(1-d*d)).sqrt(mu0)-A)
    assert gap.v[:4] == (0, 0, 0, 0)
    return gap[4]


def check(tau, h, s):
    a, b = 1+tau, 2*tau+h
    theta = h/tau**2
    mu = 4-theta
    lam = (tau+h)/tau**2
    Q = F(4,3)-1/(3*tau**3)-(4+lam/tau)**2/(4*mu)-theta/(4*tau**2)
    c = fourth(tau,h,s,0)
    plus, minus = (fourth(tau,h,s,u) for u in (1,-1))
    assert (plus+minus)/2-c == theta
    minimum = c-(plus-minus)**2/(16*theta)
    expected = (s*s-1)**2*Q
    if abs(s) > 1:
        w = s-1 if s > 0 else s+1
        k = (tau+h)/(tau**3*b)
        alpha = 1+h/(2*tau)+b*(4+lam/tau)/(2*mu)
        beta = b*b/(4*mu)+h*h/(4*theta)
        expected += (alpha*(s*s-1)*k*w*w-beta*k*k*w**4
                     -s*F(2,3)*tau**3*k*k*w**3)
    assert minimum == expected
    limit = F(4,3)-1/(3*tau**3)-(4+1/(tau*tau))**2/16
    assert limit == (2*tau-3)*(2*tau+1)**3/(48*tau**4)
    # Coefficient from the inserted central state.
    alpha = 1+1/(4*tau**2)
    assert limit == F(4,3)-1/(3*tau**3)-(2+1/(2*tau**2))*alpha+alpha**2
    if tau == F(3,2):
        sixth = -F(2,5)-1/(5*tau**5)-alpha/(4*tau**4)+2*(1-alpha)+alpha**3/2
        assert sixth == -F(64,3645)
    return minimum


if __name__ == "__main__":
    h = F(1,1000)
    for tau in (F(1), F(3,2), F(8,5), F(2)):
        rays = [check(tau,h,F(i,2)) for i in range(-5,6)]
        print(f"tau={tau}, h={h}, midpoint quartic {float(rays[5]):.10f}, "
              "interior and exterior coefficients exact")
    print("Critical insertion coefficient at order six: -64/3645")
