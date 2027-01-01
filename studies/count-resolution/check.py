from fractions import Fraction as F
from itertools import product


def balance():
    rates = [1, 2, 3]
    odds = [1, 1, 2]
    common = [F(3), F(1,2), F(4)]
    weight = {}
    for x in product((0, 1), repeat=3):
        w = F(1)
        for i in range(sum(x)):
            w *= common[i]
        for i, bit in enumerate(x):
            w *= odds[i]**bit
        weight[x] = w
    up = set()
    for x in weight:
        total = 0
        for i, bit in enumerate(x):
            if bit:
                continue
            y = x[:i]+(1,)+x[i+1:]
            a = odds[i]*common[sum(x)]
            assert weight[x]*rates[i]*a/(1+a) == weight[y]*rates[i]/(1+a)
            total += rates[i]*a/(1+a)
        if sum(x) == 1:
            up.add(total)
    assert len(up) > 1
    print("upward rates at count one", sorted(up))


balance()
