from fractions import Fraction as F
from math import factorial,lcm
from functools import lru_cache
from collections import Counter

def canon(S):return tuple(x-S[0] for x in S) if S else ()

@lru_cache(None)
def animals(steps,n):
    if n==1:return ((0,),)
    out=set()
    for S in animals(steps,n-1):
        for i in S:
            for d in steps:
                if i+d not in S:
                    out.add(canon(sorted(S+(i+d,))))
    return tuple(sorted(out))

@lru_cache(None)
def components(steps,S):
    remain=set(S);out=[]
    while remain:
        stack=[remain.pop()];here=stack.copy()
        while stack:
            x=stack.pop()
            for d in steps:
                y=x+d
                if y in remain:
                    remain.remove(y);here.append(y);stack.append(y)
        out.append(canon(sorted(here)))
    return out

@lru_cache(None)
def weights(steps,h):
    # Retain one integer linear combination for every order. Expand
    # connected-set Mobius inversion and collapse disconnected F terms.
    C=Counter();ans=[]
    for n in range(1,h+2):
        for S in animals(steps,n):
            for mask in range(1,1<<n):
                V=canon(tuple(i for j,i in enumerate(S) if mask>>j&1))
                sign=(-1)**(n-mask.bit_count())
                for U in components(steps,V):C[U]+=sign
        ans.append({s:c for s,c in C.items() if c})
    return ans

def rows(S,ints,scale):
    n=len(S);edges=[(1<<i,1<<j,ints[y-x]) for i,x in enumerate(S)
                   for j,y in enumerate(S) if y-x in ints]
    out=[]
    for m in range(1<<n):
        d={}
        for i in range(n):
            if m>>i&1:d[m^(1<<i)]=scale
        for u,v,w in edges:
            if m&u and not m&v:d[m|v]=d.get(m|v,0)+w
        d[m]=-sum(d.values());out.append(tuple(d.items()))
    return out

def finite(S,ints,scale,h):
    n=len(S);full=(1<<n)-1;R=rows(S,ints,scale)
    x=[0]*(full+1);x[-1]=1;out=[]
    pops=[i.bit_count() for i in range(full+1)]
    for t in range(n+h+1):
        out.append(x[0])
        if t==n+h:break
        target=n+h-t-1
        y=[0]*(full+1)
        for m,v in enumerate(x):
            if v:
                for u,w in R[m]:
                    if pops[u]<=target:y[u]+=v*w
        x=y
    V=[F(out[n+k],scale**(n+k)*factorial(n+k)) for k in range(h+1)]
    assert V[0]==1
    E=[F(0)]
    for k in range(1,h+1):
        E.append(V[k]-sum((j*E[j]*V[k-j] for j in range(1,k)),F(0))/k)
    return E

def pressure(rates,h):
    # All given rate keys are structural, even when the rate is zero.
    steps=tuple(sorted(set(rates)|{-d for d in rates}))
    scale=lcm(*(F(v).denominator for v in rates.values()),1)
    ints={d:int(F(w)*scale) for d,w in rates.items() if w}
    C=weights(steps,h)
    needed={}
    for j,cl in enumerate(C):
        for U in cl:needed[U]=j
    V={U:finite(U,ints,scale,j) for U,j in needed.items()}
    return tuple(sum((c*V[U][j] for U,c in cl.items()),F(0)) for j,cl in enumerate(C))

def tuples(m,k):
    if not k:yield ()
    else:
        for i in range(m+1):
            for tail in tuples(m-i,k-1):yield (i,)+tail

def backward_path(n,rates,h):
    scale=lcm(*(F(v).denominator for v in rates.values()),1)
    ints={d:int(F(w)*scale) for d,w in rates.items() if w}
    full=(1<<n)-1
    x=[0]*(full+1);x[0]=1;out=[]
    for k in range(n+h+1):
        out.append(x[full])
        if k==n+h:break
        y=[0]*(full+1)
        for m in range(1,full+1):
            if m.bit_count()>k+1:continue
            z=m
            while z:
                b=z&-z;z-=b;i=b.bit_length()-1
                y[m]+=scale*(x[m^b]-x[m])
                for d,w in ints.items():
                    if 0<=i+d<n:
                        c=1<<(i+d)
                        if not(m&c):y[m]+=w*(x[m|c]-x[m])
        x=y
    V=[F(out[n+j],scale**(n+j)*factorial(n+j)) for j in range(h+1)]
    assert V[0]==1
    E=[F(0)]
    for k in range(1,h+1):
        E.append(V[k]-sum((j*E[j]*V[k-j] for j in range(1,k)),F(0))/k)
    return E

def main():
    for A,B in ((1,2),(1,3),(1,4),(1,5),(1,6),(2,3),(2,5),(3,4),(3,5)):
        d=(A,-A,B,-B); checks=0
        @lru_cache(None)
        def sym(s,t):return pressure(dict(zip(d,(F(s,2),F(s,2),F(t,2),F(t,2)))),6)
        for a,b,c,e in tuples(6,4):
            v=pressure(dict(zip(d,(a,b,c,e))),6);v0=sym(a+b,c+e)
            assert v[:6]==v0[:6]
            if B==2*A: expected=F((a*e-b*c)**2,149688)
            else: expected=F((a-b)**2*(c+e)**2+(a+b)**2*(c-e)**2,299376)
            assert v[6]-v0[6]==expected
            checks+=1
        print(f"{A}:{B} -- {checks} exact degree-six grid controls",flush=True)
    for rates in ({1:F(1),-1:F(0),2:F(0),-2:F(1)},
                  {1:F(3,2),-1:F(1,2),2:F(3,2),-2:F(1,2)}):
        u=backward_path(13,rates,6);v=backward_path(12,rates,6)
        assert tuple(x-y for x,y in zip(u,v))==pressure(rates,6)
    print("2 exact independent length-13/12 backward-path increment controls")

if __name__=='__main__':
    main()
