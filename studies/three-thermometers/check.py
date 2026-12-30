from fractions import Fraction as F
for a,b,c in [(4,1,4),(4,4,1)]:
    assert max(a,b,c)<5
    det = 125+2*a*b*c-5*(a*a+b*b+c*c)
    assert det<0
    print("Residue determinant", F(det,125))
assert 9-F(3,5)*(9+F(9,4))>0
