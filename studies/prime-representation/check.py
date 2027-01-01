from itertools import combinations


def mul(a,b):
    z = 0
    while b:
        if b & 1:
            z ^= a
        b >>= 1
        a <<= 1
        if a >= 8:
            a ^= 11
    return z


def scale(u,a):
    return (mul(u >> 3,a) << 3) | mul(u & 7,a)


def check():
    # All unordered binary bases of size two in GF(8)^2.
    direction = {u: min(scale(u,a) for a in range(1,8)) for u in range(1,64)}
    seen = {}
    for x,y in combinations(direction,2):
        V = (x,y,x^y)
        L = frozenset(direction[z] for z in V)
        if len(L) < 2:
            continue
        key = min(tuple(sorted(scale(z,a) for z in V)) for a in range(1,8))
        assert seen.setdefault(L,key) == key
    assert len(seen) == 84
    print('binary degree three, rank two:',len(seen))
    U = [(x << 3) | mul(x,x) for x in range(1,8)]
    W = [(x << 3) | mul(mul(x,x),mul(x,x)) for x in range(1,8)]
    assert set(map(direction.get,U)) == set(map(direction.get,W))
    assert all({scale(z,a) for z in U} != set(W) for a in range(1,8))
    print('full rank: distinct scalar classes')


if __name__ == '__main__':
    check()
