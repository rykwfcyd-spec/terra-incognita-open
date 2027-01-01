from collections import Counter
from itertools import combinations, product
from fractions import Fraction as Q


def cancellation():
    totals = Counter()
    nonzero = 0
    for x in product(range(3), repeat=8):
        score = sum((x[a-1]-x[c-1])*(x[a+1]-x[c+1])
                    for a,b,c,d in combinations(range(1,7),4)
                    if x[a] == x[c] and x[b] == x[d])
        totals[x[0], x[-1], tuple(sorted(zip(x,x[1:])))] += score
        nonzero += score != 0
    assert not any(totals.values()) and nonzero
    print("transition classes",len(totals),"nonzero scores",nonzero)


def pair():
    # Both draw probabilities are one half. Retentions are one half and zero.
    # Center count one. Reversibility gives two independent draws given orientation.
    means = [Q(1,4) + Q(i,2) + Q(1,2) for i in range(2)]
    cov = sum(v*v for v in means)/2 - (sum(means)/2)**2
    assert cov == Q(1,16)
    print("conditional covariance",cov)


cancellation()
pair()
