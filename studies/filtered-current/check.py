from fractions import Fraction as F
from itertools import product
x = [-3,3,5]
pi = [F(7,12),F(1,6),F(1,4)]
P = [[q*(1+F(16,13*(u-1)*(v-4))) for q,v in zip(pi,x)] for u in x]
assert all(min(row)>0 and sum(row)==1 for row in P)
assert pi[0]*P[0][1]-pi[1]*P[1][0]==F(1,26)
I = range(3)
assert all(sum(P[i][k]*P[k][j] for k in I)==pi[j] for i,j in product(I,repeat=2))
third = sum(F(w,1248)*(u+1)**3 for w,u in zip([905,124,219],x))
for r,s in product(range(2),repeat=2):
    def transition(i,j,t):
        return P[i][j] if t else int(i==j)
    moment = sum(pi[i]*x[i]*x[j]*x[k]*transition(i,j,r)*transition(j,k,s)
                 for i,j,k in product(I,repeat=3))
    h = {0:F(1,5),1:F(4,5)}
    other = third*sum(h[i]*h.get(i+r,0)*h.get(i+r+s,0) for i in h)
    assert moment==other
    print(r,s,moment)
