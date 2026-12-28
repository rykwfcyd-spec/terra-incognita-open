"""Points are digits in the field, with leading coordinate 1 in projective space."""
from itertools import product, combinations

examples = {
    ("P",3): "001 010 011 100 101 111",
    ("P",4): "001 010 011 100 101 110 111",
    ("P",5): "001 010 011 012 100 101 102 112 140",
    ("P",7): "001 010 011 012 013 100 101 111 113 130 133 166",
    ("A",4): "00 01 02 10 11 12 23 33",
    ("A",5): "00 01 02 03 10 11 20 31 44",
    ("A",7): "00 01 02 03 04 05 10 11 25 34 45 51 66",
}


def plane(q,kind):
    def dot(p,h):
        if q!=4:
            return sum(x*y for x,y in zip(p,h))%q
        total=0
        for x,y in zip(p,h):
            v=(x if y&1 else 0) ^ (x<<1 if y&2 else 0)
            total ^= v ^ (7 if v&4 else 0)
        return total

    normals=[p for p in product(range(q),repeat=3) if next((i for i in p if i),0)==1]
    pts=[p for p in normals if kind=="P" or p[0]==1]
    lines={sum(1<<i for i,p in enumerate(pts) if dot(p,h)==0) for h in normals}-{0}
    assert len(lines)==q*q+q+(kind=="P")
    assert all(l.bit_count()==q+(kind=="P") for l in lines)
    return pts,lines


def check():
    for kind,q in product("PA",[2,3,4,5,7]):
        pts,lines=plane(q,kind)
        def valid(mask):
            return all((mask&l) not in (0,l) for l in lines)
        if (kind,q) not in examples:
            assert not any(map(valid,range(1<<len(pts))))
            print(kind,q,"impossible")
            continue
        codes=examples[kind,q].split()
        chosen={tuple(map(int,("1" if kind=="A" else "")+s)) for s in codes}
        assert valid(sum(1<<pts.index(p) for p in chosen))
        lower=(7 if q==4 else 3*(q+1)//2) if kind=="P" else 2*q-1
        if (kind,q)==("A",4):
            assert not any(valid(sum(1<<i for i in a)) for a in combinations(range(16),7))
            lower+=1
        assert len(chosen)==lower
        print(kind,q,lower,codes)


if __name__ == "__main__":
    check()
