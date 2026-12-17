"""Exact rational audits of flux balances and the scalar recurrence envelope."""
from fractions import Fraction as F
from math import isqrt

def stationary(Q):
    n=len(Q)
    A=[[Q[j][i] for j in range(n)]+[F(0)] for i in range(n-1)]
    A.append([F(1)]*(n+1))
    for i in range(n):
        k=next(k for k in range(i,n) if A[k][i])
        A[i],A[k]=A[k],A[i]
        v=A[i][i]; A[i]=[c/v for c in A[i]]
        for j in range(n):
            if j!=i and A[j][i]:
                w=A[j][i]; A[j]=[a-w*b for a,b in zip(A[j],A[i])]
    v=[row[-1] for row in A]
    assert min(v)>=0 and sum(v)==1
    assert all(sum(v[j]*Q[j][i] for j in range(n))==0 for i in range(n))
    return v

def finite_flows():
    # A six-site ring with site 0 held occupied as a reservoir, only
    # for a finite generator check. Test flanks/gap exclude site 0.
    n=6; masks=1<<(n-1); answers=0; skips=0
    for rates in ({1:F(5,2),-1:F(1,2)},{1:F(2),-2:F(1,3),3:F(5,3)},
                  {2:F(3,5),-3:F(9,4),-1:F(1,8)}):
        L=sum(rates.values());J=sum(abs(d)*v for d,v in rates.items())
        Q=[[F(0)]*masks for _ in range(masks)]
        for a in range(masks):
            sites={0}|{x for x in range(1,n) if a&(1<<(x-1))}
            for x in sites-{0}:Q[a][a^(1<<(x-1))]+=1
            for x in sites:
                for d,v in rates.items():
                    y=(x+d)%n
                    if y not in sites:Q[a][a|(1<<(y-1))]+=v
            Q[a][a]=-sum(Q[a])
        prob=stationary(Q)
        for H,B in (({2,3,4},{1,5}),({2,3},{1,4}),({3,4},{2,5})):
            k=len(H); p=[F(0)]*(k+1);u=p.copy();out=p.copy();ins=p.copy()
            def level(a):
                if any(a&(1<<(v-1)) for v in B): return None
                return sum(bool(a&(1<<(v-1))) for v in H)
            for a in range(masks):
                i=level(a)
                if i is not None: p[i]+=prob[a]
                for b,rate in enumerate(Q[a]):
                    if a==b or not rate:continue
                    j=level(b); flow=prob[a]*rate
                    if i is None and j is not None: ins[j]+=flow
                    if i is not None and j is None: out[i]+=flow
                    if i is not None and j==i+1:u[i]+=flow
            if any((x+d)%n in H for x in set(range(n))-H-B for d in rates):skips+=1
            for j in range(1,k):
                assert (j+1)*p[j+1]-u[j]==p[1]-u[0]+sum(out[1:j+1])-sum(ins[1:j+1])
                assert out[j]<=2*J*p[j]
                assert u[j]<=(L*min(j,k-j)+J)*p[j]
                assert (j+1)*p[j+1]<=u[j]+p[1]+sum(out[1:j+1])
                assert p[j+1]<=L*F(min(j,k-j),j)*p[j]+(1+3*J)*sum(p[1:j+1])/(j+1)
                answers+=1
    print(f"{answers} exact stationary-current checks across {skips} tested skip-capable gap configurations")

def envelopes():
    steps=products=0
    for L in (F(101,100),F(5,4),F(3,2),F(2),F(11,4),F(7),F(100)):
        for k in (2,3,4,9,24,51,113,360):
            b=lambda j:L*F(min(j,k-j),j)
            prod=F(1)
            for j in range(1,k):prod*=max(1,b(j))
            assert prod<=((1+L)/2)**k
            products+=1
        for D in (F(1),F(3),F(27,4),F(300)):
            for k in (53,72,89,137,192,271):
                # Round h upwards rationally and retain h<=1/2, matching
                # the two hypotheses of the exact envelope inequalities.
                m=isqrt(k*D.denominator//(2*D.numerator))
                if m<2:continue
                h=F(1,m);K=D/(L-1)+1;C1=max(L*K,D);C2=2*L+6
                for j in range(1,k):
                    v=b(j);d=abs(v-1); s=D/(j+1)
                    if j<=F(k,2):
                        c=K/(j+1); upper=L+C1/(j+1)
                    else:
                        assert s<=h*h
                        c=2*h*h/(d+h) if v>=1 else (d+h)/2
                        upper=max(1,v)*(1+C2*h*h/(d+h))
                    assert max((1+c)*v,1+(1+c)*s/c)<=upper
                    steps+=1
    print(f"{steps} exact weighted-envelope steps, {products} exact integrated-base controls")

if __name__=='__main__':
    finite_flows()
    envelopes()
