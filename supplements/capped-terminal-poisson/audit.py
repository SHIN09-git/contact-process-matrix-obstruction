from fractions import Fraction as F
from itertools import product
from math import comb,factorial

n0=0
for n,d,m in product(range(5,30),range(4),range(5)):
    N=n+d
    assert F(comb(N,m),n**m)<=F((n+d)**m,n**m*factorial(m))
    n0+=1
print(n0,"exact terminal count-tail bounds")

n0=0
for n in range(5,16):
 for ell in range(1,4):
  from itertools import combinations
  for m in [1,2,3]:
   bad=0
   for a in combinations(range(n),m):
    if min(a)<ell or max(a)>=n-ell or any(y-x<ell for x,y in zip(a,a[1:])):bad+=1
   assert bad<= (2*m+m*(m-1))*ell*n**(m-1)
   n0+=1
print(n0,"exact boundary-and-near-pair count checks")
