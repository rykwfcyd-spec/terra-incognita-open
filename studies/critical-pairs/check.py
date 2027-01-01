"""Count slopes by testing each possible multiplier against every denominator."""
from collections import Counter
from itertools import product


def census(q, modulus):
    d = len(modulus)-1
    field = list(product(range(q), repeat=d))
    zero = field[0]
    one = (1,)+(0,)*(d-1)

    def mul(x, y):
        a = [0]*(2*d-1)
        for i,b in enumerate(x):
            for j,c in enumerate(y):
                a[i+j] += b*c
        for i in range(2*d-2,d-1,-1):
            for j,b in enumerate(modulus):
                a[i-d+j] -= a[i]*b
        return tuple(t%q for t in a[:d])

    # Multiplication by every nonzero residue permutes the whole quotient.
    for x in field[1:]:
        assert len({mul(x,y) for y in field}) == len(field)
    A = {x for x in field if all(x[i]==0 for i in range(d) if i not in (0,1,3))}
    den = A-{zero}
    weights = {z:sum(mul(z,y) in A for y in den) for z in field}
    assert {z for z,w in weights.items() if w==len(den)} == {tuple([i]+[0]*(d-1)) for i in range(q)}
    count = Counter(w for w in weights.values() if w)
    count[len(den)] += 1
    assert set(count)=={q-1,q**3-1}
    assert count[q**3-1]==q+1
    assert sum(count.values())==q**5+q**4-q**2+1
    print(q,d,sum(count.values()),sorted(count.items()))
    if q==2:
        # Write K=M+M u with u^2+u+c=0, so the relative trace of a+b u is b.
        image={tuple((i+j)%2 for i,j in zip(x,mul(x,x))) for x in field}
        assert len(image)<len(field)
        assert one in den
        finite=sum(any(mul(b,y) in A for y in den) for a,b in product(field,repeat=2))
        assert finite+1=={6:2817,7:5633}[d]
        print(q,2*d,finite+1)


if __name__ == "__main__":
    census(2,[1,0,0,0,0,1,1])
    census(2,[1,1,0,0,0,0,0,1])
    census(3,[2,0,0,0,0,1,1])


if __name__ == "__main__":
    import runpy
    from pathlib import Path
    runpy.run_path(str(Path(__file__).with_name("radical_check.py")), run_name="__main__")


def ratio_bound():
    s1, s2, s3 = 3804, 2027, 130
    h = 127 * 126 // 6 - s2 - 3 * s3
    assert h == 250 and s1 > 2667 and s2 > 1 + 7 * s3
    assert min(s2 + s3, s1 - 2*h) * 6 > 8191
    bound = (2**14 - 3 - 3*(3*63 + 32) - 2**10) // 6
    assert bound == 2449 < s2 + 4*s3 == 2547
    print(bound, s2 + 4*s3)


if __name__ == "__main__":
    ratio_bound()
