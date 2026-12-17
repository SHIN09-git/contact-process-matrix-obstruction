"""Exact finite-layer controls for counting births only in the core."""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache

def layer(old,new,left,right,a,b):
    flip=F(1,3) if old else a*left+b*right
    return flip if old!=new else 1-flip

def direct(n,pad,m,a,b):
    N=n+2*pad; S=1<<N; core=((1<<n)-1)<<pad
    trans=[]
    for x in range(S):
        out=[]
        for y in range(S):
            p=F(1)
            for i in range(N):
                p*=layer(x>>i&1,y>>i&1,x>>(i-1)&1 if i else 0,
                         x>>(i+1)&1,a,b)
                if not p:break
            if p:out.append((y,p,(y&~x&core).bit_count()))
        assert sum(p for _,p,_ in out)==1
        trans.append(out)
    law={(core,0):F(1)}
    for _ in range(m):
        g={}
        for (x,k),p in law.items():
            for y,q,w in trans[x]:
                u=(y,k+w);g[u]=g.get(u,F(0))+p*q
        law=g
    return [law.get((0,k),F(0)) for k in range(m*n+1)]

def weighted_transfer(n,pad,m,a,b,z):
    z=F(z)
    def paths(s):return tuple((s,)+p+(0,) for p in product((0,1),repeat=m-1))
    odd,even=paths(1),paths(0);zero=(0,)*(m+1)
    sets=((zero,),)+(even,)*pad+(odd,)*n+(even,)*pad+((zero,),)
    @lru_cache(None)
    def W(x,y,w,count):
        v=F(1)
        for t in range(m):
            v*=layer(y[t],y[t+1],x[t],w[t],a,b)
            if count and y[t]==0 and y[t+1]==1:v*=z
        return v
    state={(zero,y):F(1) for y in sets[1]}
    for i,opts in enumerate(sets[2:],1):
        g={}
        for (x,y),p in state.items():
            for w in opts:
                q=p*W(x,y,w,pad<i<=pad+n)
                if q:g[y,w]=g.get((y,w),F(0))+q
        state=g
    return sum(state.values(),F(0))

def main():
    checks=variances=0
    for a,b in ((F(1,3),F(0)),(F(0),F(1,4)),(F(2,7),F(1,6)),(F(0),F(0))):
        for n,pad,m in ((1,0,4),(2,0,4),(2,1,4),(3,1,3),(4,0,3)):
            q=direct(n,pad,m,a,b)
            for z in (F(0),F(1,3),F(1),F(7,5)):
                assert weighted_transfer(n,pad,m,a,b,z)==sum(p*z**k for k,p in enumerate(q))
                checks+=1
            if a+b and n>=2 and m>=3:
                p=sum(q);mu=sum(k*v for k,v in enumerate(q))/p
                assert sum((k-mu)**2*v for k,v in enumerate(q))/p>0
                variances+=1
    print(f"{checks} exact tilted finite-layer transfer/count-law controls (includes zero-birth selection)")
    print(f"{variances} exact positive finite-layer variance controls")

if __name__=="__main__":
    main()
