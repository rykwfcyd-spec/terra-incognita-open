"""Exact cone enumeration for the reciprocal path problem in SIX.md.

Run with regular Python 3.10 or later, without -O. Only the standard library
is needed. All tests of signs, ranks, adjacency and equalities use integers.
"""

from collections import Counter
from fractions import Fraction
from math import gcd


def arrays(length):
    """Rows indexed by time, columns by sign word, low bit first."""
    size = 1 << length
    signs = [[2 * ((word >> i) & 1) - 1 for word in range(size)]
             for i in range(length)]
    values = [[6 ** length] * size]
    for step in signs:
        values.append([v * 3 // 2 if s == 1 else v * 2 // 3
                       for v, s in zip(values[-1], step)])
    differences = [[y - x for x, y in zip(left, right)]
                   for left, right in zip(values, values[1:])]
    response = [[[v * s for v, s in zip(row, step)] for step in signs]
                for row in differences]
    equalities = []
    for i in range(length):
        equalities.append(differences[i])
        # Neighboring rows are symmetric by normalization. At the end
        # we check even these omitted equalities on every ray.
        for j in range(i - 1):
            equalities.append([v - w for v, w in
                               zip(response[i][j], response[j][i])])
    return equalities, response


def dot(row, ray):
    return sum(row[i] * weight for i, weight in ray)


def support(ray):
    return sum(1 << i for i, _ in ray)


def lookup_tables(size, rays):
    """Union of ray indices meeting any set of columns, eight at a time."""
    incident = [0] * size
    for idx, ray in enumerate(rays):
        for i, _ in ray:
            incident[i] |= 1 << idx
    tables = []
    for first in range(0, size, 8):
        table = [0]
        for indices in incident[first:first + 8]:
            table.extend([entry | indices for entry in table])
        tables.append(table)
    return tables


def cut(rays, row, number_already_imposed):
    plus, minus, result = [], [], []
    for ray in rays:
        value = dot(row, ray)
        if value > 0:
            plus.append((support(ray), ray, value))
        elif value < 0:
            minus.append((support(ray), ray, -value))
        else:
            result.append(ray)
    if not plus or not minus:
        return result

    size = len(row)
    tables = lookup_tables(size, rays)
    full = (1 << size) - 1
    max_union = number_already_imposed + 2
    required = len(rays) - 2
    for p_mask, p_ray, p_value in plus:
        for m_mask, m_ray, m_value in minus:
            union = p_mask | m_mask
            if union.bit_count() > max_union:
                continue
            outside = full ^ union
            hit = 0
            for table in tables:
                hit |= table[outside & 255]
                outside >>= 8
            # The only rays supported in this union must be these two.
            if hit.bit_count() != required:
                continue
            weights = {i: v * m_value for i, v in p_ray}
            for i, v in m_ray:
                weights[i] = weights.get(i, 0) + v * p_value
            common = gcd(*weights.values())
            result.append(tuple(sorted((i, v // common)
                                       for i, v in weights.items())))
    return result


def response_matrix(ray, equalities, response):
    assert all(v > 0 for _, v in ray)
    assert all(dot(row, ray) == 0 for row in equalities)
    matrix = [[dot(row, ray) for row in block] for block in response]
    assert matrix == [list(col) for col in zip(*matrix)]
    n = len(matrix)
    assert all(5 * matrix[i][i] == 2 * (6 ** n) * sum(v for _, v in ray)
               for i in range(n))
    return matrix


def positive_rank(matrix):
    """Return rank after an exact check of positive semidefiniteness."""
    rank = 0
    while matrix:
        pivot = matrix[0][0]
        assert pivot >= 0
        if not pivot:
            assert not any(matrix[0])
            matrix = [row[1:] for row in matrix[1:]]
        else:
            rank += 1
            matrix = [[pivot * a - row[0] * b
                       for a, b in zip(row[1:], matrix[0][1:])]
                      for row in matrix[1:]]
    return rank


def five():
    equalities, response = arrays(5)
    order = (0, 1, 2, 3, 4, 6, 5, 7, 10, 9, 8)
    assert sorted(order) == list(range(len(equalities)))
    rays = [((i, 1),) for i in range(32)]
    for count, index in enumerate(order):
        rays = cut(rays, equalities[index], count)
        print("Constraints", count + 1, "rays", len(rays), flush=True)

    assert len(rays) == len(set(rays))
    ranks = Counter(positive_rank(response_matrix(ray, equalities, response))
                    for ray in rays)
    assert ranks == {1: 1, 2: 15, 3: 45, 4: 163, 5: 16442}
    print("Positive semidefinite, counts by rank", sorted(ranks.items()))


def six():
    words = (7, 9, 22, 25, 29, 35, 38, 40, 44, 50, 58)
    masses = (8, 18, 12, 18, 8, 12, 18, 27, 18, 9, 12)
    assert sum(masses) == 160
    matrix = response_matrix(list(zip(words, masses)), *arrays(6))
    z = (3, -7, 2, -6, 3, 6)
    value = Fraction(sum(z[i] * v * z[j]
                         for i, row in enumerate(matrix)
                         for j, v in enumerate(row)), matrix[0][0])
    assert value == Fraction(-5, 16)
    print("Six-step quadratic form", value)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without the -O option so that assertions execute.")
    six()
    five()
