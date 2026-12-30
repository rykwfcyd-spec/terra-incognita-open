from math import pi, exp, sin
x = 8.5*pi
error = (20+4.4e8*(1+x))*exp(-x)
assert (1+x)*exp(-x/2) < 0.0000441 and error < 0.031 and 8*error < 0.248
assert all((-1)**k*sin(x+k*pi)>error for k in range(10))
print("Remainder bound", error, "attenuation", exp(-2*x))
