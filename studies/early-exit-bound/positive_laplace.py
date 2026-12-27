"""All positive Laplace arguments at once, with integer polynomial arithmetic."""
import json
from math import lcm
from pathlib import Path
from verify import F, Q, RATE, Z, edge_cost, path_flows, witness


def add(*parts):
    """Linear combination of coefficient lists in ascending order."""
    values = [0]*max(len(seq) for _, seq in parts)
    for scale, seq in parts:
        for i, num in enumerate(seq):
            values[i] += scale*num
    return values


def difference(a, b, w, fw, bw):
    scale = lcm(*(v.denominator for row in (a,b,w,fw,bw) for v in row))
    a,b,w,fw,bw = [[int(v*scale) for v in row] for row in (a,b,w,fw,bw)]
    # Leading determinants, rank-one derivatives and two cofactor columns.
    D, P, V, U = [1], [0], [0], [0]
    DD, PP = [0], [0]
    for i in range(len(w)):
        gamma = b[i]+fw[i]+bw[i]
        f = fw[i-1] if i else 0
        t = bw[i]
        C = add((gamma,D), (w[i],[0]+D), (-f*t,DD))
        R = add((gamma,P), (w[i],[0]+P), (-f*t,PP), (a[i]*w[i],D),
                (a[i]*t,V), (w[i]*f,U))
        V = add((w[i],D), (t,V))
        U = add((a[i],D), (f,U))
        DD, PP, D, P = D, P, C, R
    m = 3+Z
    assert all(value > 0 for value in D)
    return add((m.numerator,P), (4*m.denominator,[0]+P),
               (m.denominator,[0,0]+P), (-m.numerator*scale,D),
               (-m.denominator*scale,[0]+D))


def main():
    data = json.loads(Path(__file__).with_name("certificate.json").read_text(encoding="utf-8"))
    assert witness(data) < F(256184,100000)
    values = difference(*path_flows(data))
    assert len(values) == 97
    assert values[:2] == [0,0] and values[94:] == [0,0,0]
    assert all(v > 0 for v in values[2:94])
    print("survival numerator difference, degrees 2..93 positive, all others zero")
    r = (1-Q)/(1+Q)
    p, q = (1+r)/2, (1-r)/2
    cost = RATE*(2*edge_cost(p,q)+edge_cost((2+r)/2,(2-r)/2))
    assert cost < F(256184,100000)
    print(f"other clock cost upper bound (rounded) {float(cost):.12f}")


if __name__ == "__main__":
    main()
