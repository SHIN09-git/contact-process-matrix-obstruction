"""Exact coefficient controls with scalar zero markers and explicit monomials."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from itertools import product

def cat(n):
    return comb(2*n,n)//(n+1)

def runs(A):
    out=[]
    for x in A:
        if out and x==out[-1][-1]+1: out[-1].append(x)
        else: out.append([x])
    return tuple(tuple(r) for r in out)

def run_shape(lens,gaps):
    out=[]; off=0
    for i,k in enumerate(lens):
        out.append(tuple(range(off,off+k))); off+=k
        if i<len(gaps): off+=gaps[i]
    return tuple(out)

def f0(A):
    v=1
    for a in runs(A): v*=cat(len(a))
    return v

@lru_cache(None)
def f(A,m,zero=()):
    if m==0: return F(f0(A))
    if not A: return F(0)
    ax=set(A)
    death=sum(f(tuple(x for x in A if x!=i),m,zero) for i in A)
    birth=sum(f(tuple(sorted(ax|{y})),m-1,zero)
              for x in A for y in (x-1,x+1) if y not in ax and y not in zero)
    return (death+birth/2-len(A)*f(A,m-1,zero))/len(runs(A))

@lru_cache(None)
def logc(A,m,zero=()):
    v=f0(A)
    return f(A,m,zero)/v-sum((j*logc(A,j,zero)*f(A,m-j,zero)
                            for j in range(1,m)),F(0))/(m*v)

def phi(R,m,zero=()):
    def ab(S): return logc(tuple(x for r in S for x in r),m,zero)
    return ab(R)-ab(R[1:])-ab(R[:-1])+ab(R[1:-1]) if len(R)>1 else ab(R)

def add(a,b,s=F(1)):
    r=a.copy()
    for u,v in b.items(): r[u]=r.get(u,0)+s*v
    return {u:v for u,v in r.items() if v}

def scale(a,s):
    return {u:v*s for u,v in a.items() if v*s}

def mul(a,b):
    r={}
    for x,v in a.items():
        for y,w in b.items():
            z=tuple(sorted(x+y));r[z]=r.get(z,0)+v*w
    return {u:v for u,v in r.items() if v}

@lru_cache(None)
def pf(A,m,marks):
    if m==0: return {():F(f0(A))}
    if not A: return {}
    X=set(A); out={}
    for x in A:
        out=add(out,pf(tuple(sorted(X-{x})),m,marks))
        for y in (x-1,x+1):
            if y not in X:
                a=pf(tuple(sorted(X|{y})),m-1,marks)
                if y in marks: a=mul(a,{(y,):F(1)})
                out=add(out,a,F(1,2))
    return scale(add(out,pf(A,m-1,marks),-len(A)),F(1,len(runs(A))))

@lru_cache(None)
def plog(A,m,marks):
    v=f0(A); out=scale(pf(A,m,marks),F(1,v))
    for j in range(1,m):
        out=add(out,mul(plog(A,j,marks),pf(A,m-j,marks)),F(-j,m*v))
    return out

def pphi(R,m,marks):
    def ab(S): return plog(tuple(x for r in S for x in r),m,marks)
    return add(add(add(ab(R),ab(R[1:]),-1),ab(R[:-1]),-1),ab(R[1:-1]))

def main():
    total=vanish=0
    for nl in (2,3):
        for lens in product((1,2),repeat=nl):
            for gaps in product((1,2),repeat=nl-1):
                R=run_shape(lens,gaps)
                for m in (1,2,3):
                    p=phi(R,m); total+=1
                    if sum(gaps)>m:
                        assert p==0,(R,m,p)
                        vanish+=1
                    for a,b in zip(R,R[1:]):
                        for x in range(a[-1]+1,b[0]):
                            assert phi(R,m,(x,))==0
    print(f"{total} exact shape/order increments, including {vanish} over-budget zeros")
    mon=0; count=0
    for lens,gaps in [([1,1],[1]),([1,1],[2]),([1,2,1],[1,1]),
                      ([1,1,1],[1,2]),([2,1,1],[2,2])]:
        R=run_shape(lens,gaps)
        S=tuple(x for a,b in zip(R,R[1:]) for x in range(a[-1]+1,b[0]))
        for m in (1,2,3):
            p=pphi(R,m,S)
            assert sum(p.values())==phi(R,m)
            assert all(len(u)<=m and set(S)<=set(u) for u in p)
            mon+=len(p);count+=1
    print(f"{count} explicit marker polynomials; {mon} surviving monomials each contain all bridging marks")
if __name__=="__main__":
    main()
