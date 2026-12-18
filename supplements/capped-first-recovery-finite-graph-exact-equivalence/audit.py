"""Exact derivative-word closure with a least-degree certificate."""
from fractions import Fraction as Q
from collections import defaultdict
from functools import lru_cache
from heapq import heappop,heappush
from itertools import count

def min_degree(n, kernels):
    @lru_cache(None)
    def row(p,req,A):
        d=defaultdict(int)
        q=A.bit_count()
        for i in range(n):
            if A>>i&1 and not req>>i&1:
                d[A^(1<<i)]+=1
        for (i,j),x in kernels[p]:
            if A>>i&1 and not A>>j&1:
                q+=x;d[A|(1<<j)]+=x
        d[A]-=q
        return tuple(d.items())

    def apply_Q(req,v):
        a=defaultdict(int)
        for (p,A),x in v.items():
            for B,y in row(p,req,A):a[p,B]+=x*y
        return {j:x for j,x in a.items() if x}

    def independent(req,v):
        local=bases[req]
        r={i:Q(x) for i,x in v.items() if x}
        while r:
            piv=min(r); a=r[piv]
            if piv not in local:
                local[piv]={i:x/a for i,x in r.items()}
                return True
            for i,b in local[piv].items():
                y=r.get(i,0)-a*b
                if y:r[i]=y
                elif i in r:del r[i]
        return False

    full=(1<<n)-1; seq=count(); bases=defaultdict(dict)
    pq=[(0,next(seq),full,{(0,full):1,(1,full):-1},())]
    accepted=0
    while pq:
        degree,_,req,v,trace=heappop(pq)
        if req==0 and v.get((0,0),0)+v.get((1,0),0):
            return degree,accepted,trace
        if not independent(req,v):continue
        accepted+=1
        assert accepted<=2*3**n
        a=apply_Q(req,v)
        if a:heappush(pq,(degree+1,next(seq),req,a,trace+('Q',)))
        for i in range(n):
            if req>>i&1:
                a={(p,B^(1<<i)):x for (p,B),x in v.items()}
                heappush(pq,(degree,next(seq),req^(1<<i),a,trace+(i,)))
    return None,accepted,None

def rows(L):return tuple(sorted(L.items()))

triangle={(i,j):2 for i in range(3) for j in range(3) if i!=j}
tri_e=triangle.copy()
for i,j in [(0,1),(1,2),(2,0)]:
    tri_e[i,j]+=1;tri_e[j,i]-=1
a=min_degree(3,(rows(triangle),rows(tri_e)))
assert a[0] is None
print("Complete triangle invisible circulation: equivalent; accepted rows",a[1])

pair0={(0,1):1,(1,0):1};pair1={(0,1):2,(1,0):2}
a=min_degree(2,(rows(pair0),rows(pair1)))
assert a[0]==1
print("Two-site symmetric change: first order",a[0])

L={(i,j):3 if i<4 and j<4 else 4 for i in range(5) for j in range(5) if i!=j}
def add(i,j,x):L[i,j]+=x;L[j,i]-=x
for i,x in enumerate((1,1,1,-3)):add(i,4,x)
for i,x in enumerate((0,-1,-2)):add(i,3,x)
add(0,2,-1)
M=L.copy()
for i,j in ((0,1),(1,2),(2,0)):M[i,j]+=1;M[j,i]-=1
a=min_degree(5,(rows(L),rows(M)))
assert a[0]==7 and a[2].count('Q')==7
print("Five-site refined circulation: first order",a[0],"witness",a[2])
