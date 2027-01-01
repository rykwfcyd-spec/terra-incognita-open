from bit_crossing import compare, full
from math import erf, pi, sqrt


def archive():
    j = sum(0.8**(2*i) for i in range(150))
    assert abs(j-25/9) < 1e-12
    tv = erf(sqrt(j*(1-2/pi)/8))
    assert 0 < tv < erf(sqrt((j-2/pi)/8))
    print("archive limit", tv)


if __name__ == "__main__":
    archive()
    compare()
    full()
