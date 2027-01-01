from fractions import Fraction as Q

def coefficient(i, j):
    if i == j == 0:
        return Q(1,2)
    k = i+j
    if min(i,j) == 0:
        return -Q(1,(k+1)*(k+2))
    return Q(2,k*(k+1)*(k+2))

for m in range(32):
    for n in range(32):
        lhs = (m+n+2)*coefficient(m,n)
        lhs += sum(coefficient(i,n) for i in range(m))
        lhs += sum(coefficient(m,j) for j in range(n))
        assert lhs == int(m+n == 0)

# Imaginary multiples evaluated as rational pairs, frequency normalized to one.
for t in (Q(1,2), Q(1,7), Q(1,100)):
    b1,b2 = -(4*t+t**3)/3, (t+t**3)/6
    assert 2*(b1+2*b2) == -2*t
    assert -2*(b1+8*b2) == -2*t**3
print("leading recurrence and resonance through degree four")
