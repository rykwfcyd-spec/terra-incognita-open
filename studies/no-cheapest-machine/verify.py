"""Two certificates for strict loss on the visible two-mode branch."""
from fractions import Fraction as F
from pathlib import Path
import json
from special import C, F0, RATE, log_bounds, prove


def load(name):
    return json.loads(Path(__file__).with_name(name).read_text(encoding="utf-8"))


def entropy_upper(a,b):
    assert a > 0 and b > 0
    return abs(a-b)*log_bounds(max(a,b)/min(a,b))[1]


def witness(data):
    M = F(data["rate"])
    x,d,w = zip(*[tuple(map(F,row)) for row in data["states"]],strict=True)
    n = len(x)
    assert M > 3 and min(x)>0 and min(w)>0 and any(d)
    assert M*M-4*M+C > 0
    b = [mass*rate for mass,rate in zip(w,x)]
    assert sum(b) == sum(w) == 1
    a = b[:]
    L = [{} for _ in x]
    total = F(0)
    for i,j,p,q in data["edges"]:
        assert 0 <= i < j < n and j not in L[i]
        p,q = F(p),F(q)
        L[i][j],L[j][i] = p,q
        a[i] += p-q
        a[j] += q-p
        total += entropy_upper(p,q)
    assert min(a)>0 and sum(a)==1
    assert sum(p*t for p,t in zip(a,x)) == F0
    assert sum(p*t for p,t in zip(a,d)) == 0

    # S is the killed generator in the time unit E T_B = 1.
    def act(y):
        return [(sum(p*(y[j]-y[i]) for j,p in row.items())-b[i]*y[i])/w[i]
                for i,row in enumerate(L)]

    one = [F(1)]*n
    s1 = act(one)
    s2 = act(s1)
    sd = act(d)
    for i,row in enumerate(L):
        assert a[i]+sum(L[j][i] for j in row) == b[i]+sum(row.values())
        assert s1[i] == -x[i]
        assert s2[i]+4*s1[i]+C == d[i]
        assert sd[i] == -M*d[i]
        total += entropy_upper(a[i],b[i])
    cost = RATE*total
    print(f"states in B={n}, internal pairs={len(data['edges'])}, extra decay rate={M}")
    print("stationary flows exact, a*d=0, (S^2+4S+C)1=d, S*d=-M*d")
    print(f"unrestricted witness, rounded upper certificate {float(cost):.12f}")
    return cost


if __name__ == "__main__":
    lower = prove(load("dual.json"))
    upper = witness(load("machine.json"))
    assert upper < F(272684,100000) < F(272732,100000) < lower
    print("separation proved by rational comparisons")
