from itertools import permutations
from sympy import Matrix, Rational, Symbol, together, prod, Poly, QQ
def antichains(n):
 P=list(permutations(range(n)))
 aut=[[sum(((i>>j)&1)<<p[j] for j in range(n)) for i in range(1<<n)] for p in P]
 def go(S,rem):
  if S:
   w=0
   for i in S:w|=i
   if w==(1<<n)-1:
    A=Matrix([[(i>>j)&1 for j in range(n)] for i in S])
    gen=[p for p,au in zip(P,aut) if sorted(au[i] for i in S)==S]
    eq=Matrix([[(j==k)*1-(p[j]==k)*1 for k in range(n)] for j in range(n) for p in gen if p[j]>j])
    yield S,A,eq
  if len(S)==n:return
  for k,i in enumerate(rem):
   T=S+[i]
   if any(sorted(au[j] for j in T)<T for au in aut):continue
   if Matrix([[(j>>k)&1 for k in range(n)] for j in T]).rank()!=len(T):continue
   yield from go(T,[j for j in rem[k+1:] if i&j!=i])
 yield from go([],list(range(1,1<<n)))
def aff(A,E):
 n=A.cols
 if E.rows: B=A.col_join(E)
 else:B=A
 b=Matrix([n]*A.rows+[0]*E.rows)
 return B.gauss_jordan_solve(b)

from sympy import resultant, diff, cancel, factor_list
def product_polys(n):
 T=Symbol('T')
 for S,A,E in antichains(n):
  c,t=aff(A,E)
  if any(not x.free_symbols and x<1 for x in c):continue
  p=prod(c)
  if len(t)==2:
   assert n==5 and S in ([3,13,21],[7,11,29])
   v=Symbol('v')
   p=p.subs({t[0]:4*v,t[1]:4*(1-v if S[0]==3 else 1-2*v)})
   t=[v]
  if len(t):
   assert len(t)==1
   F=cancel(diff(p,t[0])/p).as_numer_denom()[0]
   pol=resultant(F,T-p,t[0])
  else:pol=T-p
  if not pol:raise ValueError(S)
  for f,e in factor_list(pol,T)[1]:
   if f!=T:yield S,Poly(f,T,domain=QQ)
def normval(P,q):
 x=abs(P.TC()/P.LC())
 a,b=x.as_numer_denom()
 def v(x):
  assert x!=0
  k=0
  while x%q==0:k+=1;x//=q
  return k
 return Rational(v(a)-v(b),P.degree())

for n,limit in ((3,2),(4,0),(5,8)):
 polys=set(f for _,f in product_polys(n))
 def score(f):
  if n==3:return normval(f,2)
  if n==4:return normval(f,5)
  return normval(f,2)+2*normval(f,3)
 top=max(map(score,polys))
 assert top==limit,(n,top)
 print(n,len(list(antichains(n))),len(polys),top)
