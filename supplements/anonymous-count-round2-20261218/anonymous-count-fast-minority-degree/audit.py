from itertools import product
from fractions import Fraction as F
from math import comb,prod
def fall(k,j):return prod(k-i for i in range(j))
N=M=0
for m,sl,r in product(range(1,8),range(1,6),[F(1,2),F(3,4),F(7,31)]):
    l=m+sl;n=m+l
    def P(k):
        return sum(comb(m,j)*(r-1)**j*F(fall(k,j),fall(n,j)) for j in range(m+1))
    for k in range(n+1):
        v=sum(comb(m,i)*comb(l,k-i)*r**i for i in range(m+1) if 0<=k-i<=l)/comb(n,k)
        assert P(k)==v
        M+=1
    for k in range(-m,n+m+1):
        assert (n-k)*P(k+1)-r*k*P(k-1)==(n-(1+r)*k-m*(1-r))*P(k)
        N+=1
    assert 0<P(1)<1
print(M,'exact hypergeometric evaluations;',N,'positive/negative-index recurrence controls')
