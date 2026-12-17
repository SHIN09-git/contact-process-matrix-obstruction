#!/usr/bin/env python3
"""Independent exact rational checks for both solvers and renewal bounds."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb,isqrt
from pathlib import Path
from subprocess import check_output
from tempfile import NamedTemporaryFile
from verify import parse

def reflect_norm(A):
    if not A:return frozenset()
    b,c=min(A),max(A)
    u=tuple(sorted(x-b for x in A))
    v=tuple(sorted(c-x for x in A))
    return frozenset(min(u,v))

def word(A):
    return sum(1<<j for j in A)

def moves(A,l):
    death=[(A-{x},l) for x in A]
    birth={}
    for x in A:
        for y in (x-1,x+1):
            if y not in A: birth[y]=birth.get(y,0)+1
    return death, [(A|{y},4*n) for y,n in birth.items()],2*(len(A)+l*sum(birth.values()))

def exact_birth(l,A,k):
    @lru_cache(None)
    def go(A,k):
        if not A:return F(1),F(1)
        if k<0:return F(0),F(1)
        ds,bs,d=moves(A,l)
        use=[(go(reflect_norm(a),k),w) for a,w in ds]+[(go(reflect_norm(a),k-1),w) for a,w in bs]
        return tuple(min(F(1),sum(w*v[i] for v,w in use)/d) for i in range(2))
    return go(A,k)

def ball(n):
    return F(comb(2*n,n),(n+1)*4**n)

def renewal_cap(A,l):
    if l<=2:return F(1)
    q=F(2,l); x=sorted(A); n=x[-1]+1; k=len(x)
    p={}
    for j in range(n):
        if j in A:continue
        before=sum(i<j for i in A)
        p[j]=q**(j-before)*ball(j)
        for i,v in list(p.items()):
            if i==j:continue
            d=j-i-1
            between=sum(i<t<j for t in A)
            p[j]+=v*q**(d-between)*(ball(d)-q*ball(d+1))
    ret=q**(n-k)*ball(n)/(1-q)
    for i,v in p.items():
        after=sum(t>i for t in A)
        ret+=v*q**(n-i-1-after)*ball(n-i-1)
    return min(F(1),ret)

def true_renewal_upper(A,l):
    # CDF cylinder via an independent inclusion/exclusion calculation
    # using exact rational renewal probabilities and interval density.
    n=max(A)+1; q=F(2,l)
    f=[F(0)]+[q**(k-1)*(ball(k-1)-q*ball(k)) for k in range(1,n)]
    u=[F(1)]
    for j in range(1,n):
        u.append(sum(f[k]*u[j-k] for k in range(1,j+1)))
    g=[]
    for j in sorted(A):
        a=-1-sum(v*u[j-i] for i,v in g)
        g.append((j,a))
    coeff=sum(v for _,v in g)
    assert coeff<=0
    P=10**75
    root_floor=isqrt((l-2)*P*P//l)
    rho_lo=F(P+root_floor,2*P)
    return (1+rho_lo*coeff)/q**len(A)

def exact_span(l,M,num):
    A=[frozenset(j for j in range(M) if (x>>j)&1) for x in range(1,1<<M,2)]
    A=[a for a in A if reflect_norm(a)==a]
    val={a:(F(0),F(1)) for a in A}; val[frozenset()]=(F(1),F(1))
    def get(a):
        a=reflect_norm(a)
        return val[a] if a in val else (F(0),renewal_cap(a,l))
    all_sweeps={}
    for s in range(1,num+1):
        for a in A if s%2 else reversed(A):
            ds,bs,d=moves(a,l)
            terms=[(get(v),w) for v,w in ds+bs]
            x,y=val[a]
            val[a]=(max(x,sum(w*v[0] for v,w in terms)/d),
                    min(y,sum(w*v[1] for v,w in terms)/d))
        all_sweeps[s]=[val[frozenset(range(i))] for i in range(M+1)]
    return all_sweeps

def parse_text(t):
    with NamedTemporaryFile("w+",encoding="ascii") as fp:
        fp.write(t); fp.flush()
        return parse(fp.name)

check1=0
for l in (2,3,5,12):
    _,raw=parse_text(check_output(["./enclosure",str(l),"5","3","10000"],text=True))
    for k,array in raw.items():
        for n,(lo,hi) in enumerate(array):
            x,y=exact_birth(l,frozenset(range(n)),k)
            assert lo<=x<=y<=hi
            check1+=1
print("independent rational birth-cut enclosure rows",check1)

check2=0
for l,M in ((3,7),(5,7),(12,6)):
    _,raw=parse_text(check_output(["./span",str(l),str(M),str(M),"8","1"],text=True))
    ref=exact_span(l,M,8)
    for k,array in raw.items():
        for n,(lo,hi) in enumerate(array):
            x,y=ref[k][n]
            assert lo<=x<=y<=hi
            check2+=1
print("independent rational span-cut enclosure rows",check2)

check3=0
for l in (3,5,12,30):
    for x in range(1,1<<8,2):
        A=frozenset(j for j in range(8) if (x>>j)&1)
        assert true_renewal_upper(A,l)<=renewal_cap(A,l)
        check3+=1
print("renewal cutoff upper compared to inclusion-exclusion",check3)
