from math import log, atanh
b = 19/21
low = 4*b*atanh(b)+2*b*b
upper = 3*b*log((1+b)/(1-b))-b**6/1536
assert 0 < low < upper
rate = 2*low/(3*(1+b))
assert abs(rate-2.4703129796)<1e-10
print("Rescaled analytical lower bound",rate)
