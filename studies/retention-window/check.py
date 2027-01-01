from math import exp, expm1, log1p, sqrt, pi, gamma
from scipy.integrate import quad


for b in (1/8, 1/3, 1/2, 3/4):
    k = (1+b)/2
    r = (1+k)/(2*k)
    q = 2*b/(1+b)
    exact = q*(1-q)*gamma(2-r)*gamma(r-q)/(r*(r-1)*gamma(2-q))

    def integrand(x):
        t = exp(x)
        if x < -9:
            return q*(1-q)*exp((2-r)*x)*(1-(2-q)*t/3+(2-q)*(3-q)*t*t/12)/2
        return (q*t-expm1(q*log1p(t)))*exp(-r*x)

    approx = sum(quad(integrand,a,c,epsabs=1e-11)[0]
                 for a,c in [(-100,-9),(-9,0),(0,500)])
    assert abs(approx-exact) < 1e-8
    print(b,sqrt(k/(4*pi))*exact,sqrt(k/(4*pi))*approx)
