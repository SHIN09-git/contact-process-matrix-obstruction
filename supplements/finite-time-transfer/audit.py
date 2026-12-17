"""Exact finite-time-layer analogues of the path integral and padding."""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import factorial

def probability(old, new, left, right, a,b):
    flip=F(1,4) if old else a*left+b*right
    return flip if new!=old else 1-flip

def direct(n,pad,m,a,b):
    N=n+2*pad
    masks=range(1<<N)
    weights={((1<<n)-1)<<pad:F(1)}
    trans=[]
    for x in masks:
        flips=[]
        for i in range(N):
            old=(x>>i)&1;left=(x>>(i-1))&1 if i else 0
            right=(x>>(i+1))&1
            flips.append((probability(old,0,left,right,a,b),
                          probability(old,1,left,right,a,b)))
        q=[]
        for y in masks:
            pr=F(1)
            for i,v in enumerate(flips):
                pr*=v[(y>>i)&1]
                if not pr:break
            if pr:q.append((y,pr))
        assert sum(v for y,v in q)==1
        trans.append(q)
    for _ in range(m):
        nxt={}
        for x,p in weights.items():
            for y,v in trans[x]:nxt[y]=nxt.get(y,F(0))+p*v
        weights=nxt
    return weights.get(0,F(0))

def transfer(n,pad,m,a,b):
    paths=lambda initial:tuple((initial,)+seq+(0,) for seq in product((0,1),repeat=m-1))
    odd,even=paths(1),paths(0)
    zero=(0,)*(m+1)
    alph=(even,)*pad+(odd,)*n+(even,)*pad
    @lru_cache(None)
    def W(x,y,z):
        v=F(1)
        for t in range(m):
            v*=probability(y[t],y[t+1],x[t],z[t],a,b)
        return v
    X={(zero,y):F(1) for y in alph[0]}
    for nxt in alph[1:]+((zero,),):
        Y={}
        for (x,y),q in X.items():
            for z in nxt:
                p=q*W(x,y,z)
                if p:Y[y,z]=Y.get((y,z),F(0))+p
        X=Y
    return sum(X.values(),F(0))

def main():
    tests=0
    for a,b in ((F(0),F(0)),(F(1,3),F(0)),(F(0),F(1,5)),
                (F(1,5),F(1,7))):
        for n,pad,m in ((1,0,4),(1,1,3),(2,0,4),(2,1,3),
                        (3,0,3),(3,1,3),(4,0,2)):
            value=transfer(n,pad,m,a,b)
            assert value==direct(n,pad,m,a,b)
            assert value==transfer(n,pad,m,b,a)
            assert value>=transfer(n,pad+1,m,a,b)
            tests+=1
    # In the continuous zero-arrow case the exact one-flip integral
    # is 1-e^{-T}; check that the independent-site generator has each
    # expected divided-power coefficient, not just the correct root.
    checks=0
    for n in range(1,10):
        pm=[0]*(n+1);pm[n]=1
        one=[F(0)]+[F((-1)**(j+1),factorial(j)) for j in range(1,n+5)]
        coef=[F(1)]+[F(0)]*(n+4)
        for _ in range(n):
            coef=[sum(coef[j]*one[k-j] for j in range(k+1)) for k in range(n+5)]
        for k in range(n+5):
            assert F(pm[0],factorial(k))==coef[k]
            nxt=[0]*(n+1)
            for i in range(1,n+1):
                nxt[i-1]+=i*pm[i];nxt[i]-=i*pm[i]
            pm=nxt
            checks+=1
    print(f"{tests} exact finite-layer transfer/reflection/padding identities")
    print(f"{checks} exact continuous zero-arrow generator coefficients")

if __name__=='__main__':
    main()
