from fractions import Fraction as F
# At independent switches a symmetric split maximizes the expected log gain.
for a,b in [(2,1),(5,3),(13,1)]:
    def product(x):
        return (a*x+b*(1-x))*(b*x+a*(1-x))
    for i in range(101):
        x = F(i,100)
        assert product(F(1,2))-product(x)==(a-b)**2*(x-F(1,2))**2
    print("Independent switches, maximum two-outcome product",product(F(1,2)))
