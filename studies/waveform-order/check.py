from math import comb
for n in range(3, 13):
    def moment(k,j):
        return sum((-1)**i*comb(k,i)*i**j for i in range(k+1))
    def skew(i,j):
        return moment(n-2,i)*moment(n-1,j)-moment(n-2,j)*moment(n-1,i)
    first = min(i+j for i in range(n) for j in range(n) if skew(i,j))
    assert first == 2*n-3
    print(n, "first nonzero alternating polynomial pairing", first)
