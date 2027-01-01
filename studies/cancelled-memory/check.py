"""Exact signed-cycle example using all two-person sign histories."""
from fractions import Fraction as F
from itertools import product
from math import prod


def law(sign):
    # Three latent states represented by their contrasts in the cycle basis.
    # Sum over all subsets in the Fourier inversion of the sign law.
    x = sign * F(1,4)**3
    return {v:(1+x*prod(v))/8 for v in product((-1,1),repeat=3)}


if __name__ == "__main__":
    counts = {}
    for u,p in law(1).items():
        for v,q in law(-1).items():
            z = tuple((i+j+2)//2 for i,j in zip(u,v))
            counts[z] = counts.get(z,0)+p*q
    assert sum(counts.values())==1 and min(counts.values())>0
    for mask in range(1,8):
        assert sum(p*prod(z[i]-1 for i in range(3) if mask>>i&1)
                   for z,p in counts.items())==0
    moment = sum(p*prod(2*(x-1)**2-1 for x in z) for z,p in counts.items())
    assert moment == -F(1,4)**6
    print("k=3 N=2", moment, "length exponents", 3-2, 2*3-2)
