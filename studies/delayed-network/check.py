from period_list import example, solve
from period_pair import finite_cases

for double, expected in [(False, [1, 10, 20]), (True, [1, 10])]:
    for triples in (False, True):
        result = solve(example(double), triples=triples)
        assert result["最小周期"] == expected
        print(double, triples, result)
finite_cases()
