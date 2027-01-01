"""Direct verification from binary graph bases, with no trace or adjoint test."""
from collections import Counter
from itertools import combinations

class Field:
    def __init__(self, n):
        self.size = 1 << n
        self.poly = {6: 67, 7: 131, 8: 285}[n]
        assert all(self.mul(x, self.power(x, self.size-2)) == 1 for x in range(1, self.size))

    def mul(self, x, y):
        z = 0
        while y:
            if y & 1:
                z ^= x
            y >>= 1
            x <<= 1
            if x >= self.size:
                x ^= self.poly
        return z

    def power(self, x, n):
        y = 1
        for _ in range(n):
            y = self.mul(y, x)
        return y


def check(n, basis, polynomial):
    K = Field(n)
    assert K.poly == polynomial and len(basis) == n
    N = 1 << n
    vectors = [(0, 0)]
    for j, y in enumerate(basis):
        vectors += [(u ^ (1 << j), v ^ y) for u, v in vectors]
    slopes = {x: K.mul(y, K.power(x, N-2)) for x, y in vectors if x}
    sizes = Counter(slopes.values())
    assert len(sizes) == N//2 + 1 and 1 in sizes.values()
    print(n, 'sizes', sorted(Counter(sizes.values()).items()))
    fails = Counter()
    for a, b in combinations(slopes, 2):
        if a ^ b <= b:
            continue  # take the smallest two of {a,b,a^b}
        section = Counter(z for x, z in slopes.items()
                          if (a & x).bit_count() % 2 == (b & x).bit_count() % 2 == 0)
        assert sum(section.values()) == N//4 - 1
        errors = sum(v != 2*section[z]+1 for z, v in sizes.items())
        fails[errors] += 1
    assert sum(fails.values()) == (N-1)*(N-2)//6
    assert min(fails) == {6: 3, 7: 11, 8: 24}[n]
    assert [list(sizes.values()).count(i) for i in (1, 3, 7)] == {6: [20,12,1], 7: [44,16,5], 8: [84,36,9]}[n]
    print(n, 'sections', sum(fails.values()), 'fewest failures', min(fails))
    if n == 6:
        print('sixth-degree failure counts', sorted(fails.items()))


if __name__ == '__main__':
    check(6, [17, 36, 7, 25, 8, 61], 67)
    check(7, [34, 32, 69, 2, 2, 32, 25], 131)
    check(8, [128, 143, 98, 227, 165, 155, 31, 140], 285)
