from math import comb,prod
from fractions import Fraction as F
from itertools import product
def trial(m,l,a,b):
    n=m+l;rho=b/a
    def fall(k,j):return prod(k-i for i in range(j))
    def P(k):return sum(F(comb(m,j)*fall(k,j),fall(n,j))*(rho-1)**j for j in range(m+1))
    def pi(k):
        d={i:comb(m,i)*comb(l,k-i)*rho**i for i in range(max(0,k-l),min(m,k)+1)}
        return {i:z/sum(d.values()) for i,z in d.items()}
    def flows(th,k):
        src,dst=pi(k),pi(k+1)
        q=a*((n-k)*P(k+1)-n+(1+rho)*k+m*(1-rho))+th*k*(n-k)*P(k+1)
        R={i:z*(q-a*i-b*(k-i)) for i,z in src.items()}
        up=sum(R.values())
        assert up==q-b*k*P(k-1)/P(k)
        cols={i:up*z for i,z in dst.items()}
        out={}
        for i in src:
            A=sum(v for j,v in R.items() if j<=i)-sum(v for j,v in cols.items() if j<=i)
            B=R[i]-A
            if i<m:out[(0,i,k-i)]=A/(src[i]*(m-i))
            else:assert A==0
            if k-i<l:out[(1,i,k-i)]=B/(src[i]*(l-k+i))
            else:assert B==0
        return out
    z={x:v for k in range(1,n) for x,v in flows(0,k).items()}
    if m>=2 and a<b:
        rate=z;bound=m
    else:
        slopes={x:v-z[x] for k in range(1,n) for x,v in flows(1,k).items()}
        assert all(v>0 for v in slopes.values())
        th=max(F(0),max(-z[x]/v for x,v in slopes.items()))+1
        rate={x:v for k in range(1,n) for x,v in flows(th,k).items()}
        bound=m+1
    assert all(v>0 for v in rate.values())
    for typ in (0,1):
        rate[typ,0,0]=F(0)
        for p in range(m+int(typ==1)):
            for q in range(l+int(typ==0)):
                coeff=sum((-1)**(p+q-i-j)*comb(p,i)*comb(q,j)*rate[typ,i,j]
                    for i in range(p+1) for j in range(q+1))
                if p+q>bound:assert coeff==0,(m,l,a,b,typ,p,q,coeff)
    return len(rate)-2
N=0
for m in range(1,7):
 for l in range(m,9):
    if m==l==1:continue
    for a,b in [(F(1),F(2)),(F(2),F(1)),(F(1),F(31)),(F(31),F(3))]:
        N+=trial(m,l,a,b)
print(N,'strict positive rational rate entries with exact degree audit')
