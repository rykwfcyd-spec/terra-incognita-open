"""Exact minimum via divisor chains. Only standard Python is used."""
from functools import lru_cache
from math import isqrt, lcm


def minimum(q, n, h, rank, divisor=1, strict=False):
    """Return (minimum size, successive weights, field degrees) or None.

    q is a prime power; n >= 2, h >= 1. 'strict' specifies that the
    scalar stabilizer of the representing subspace is exactly GF(q)*.
    """
    if q < 2 or n < 2 or h < 1 or divisor < 1:
        raise ValueError("q,n,h,divisor")
    divisors = sorted({a for d in range(1, isqrt(n)+1) if n % d == 0
                       for a in (d, n//d)})

    @lru_cache(None)
    def best(left, total, previous):
        step = lcm(divisor, previous)
        if total % step or total < left*step or total > left*n:
            return None
        winner = None
        for d in ([n] if left == 1 else divisors):
            if d % previous:
                continue
            a = (total-1) % d + 1
            if a % step:
                continue
            if strict and left == h and d == a and d > 1:
                continue
            if left == 1:
                return ((a,), (d,)) if total == a else None
            tail = best(left-1, total-a, d)
            if tail is not None:
                answer = ((a,)+tail[0], (d,)+tail[1])
                if winner is None or answer[0] > winner[0]:
                    winner = answer
        return winner

    answer = best(h, rank, 1)
    if answer is None:
        return None
    weights, fields = answer
    size = 0
    power = rank
    for a in weights:
        power -= a
        size += q**power
    return size, weights, fields



if __name__ == '__main__':
    for args, expected in [
        ((2,12,5,24), (1118465,(4,4,4,4,8))),
        ((2,12,5,24,1,True), (8654913,(1,5,6,6,6))),
        ((2,12,3,15,3,True), (4161,(3,6,6))),
    ]:
        result = minimum(*args)
        assert result[:2] == expected
        print(args, result)
    for rank in (12,18):
        assert minimum(2,12,3,rank,3,True) is None
