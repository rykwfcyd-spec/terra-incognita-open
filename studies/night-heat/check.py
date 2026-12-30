from math import sqrt, isclose
hi = 1/sqrt(2)
lo = 1-hi
assert isclose(hi**2,2*lo-lo**2) and isclose(hi-lo,sqrt(2)-1)
print("Night shares in percent",100*lo,100*hi)
