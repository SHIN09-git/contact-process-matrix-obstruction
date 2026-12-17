"""Rigorous rational matrix enclosures for a one-sided capped root."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from collections import Counter
from math import factorial,lcm
from functools import lru_cache

D=10**12

def ceil(q):
    return -((-q.numerator)//q.denominator)

@lru_cache(None)
def exp_bounds(x):
    # For 0 <= x <= 1 the consecutive sums bound exp(-x).
    assert 0<=x<=1
    val=term=F(1)
    for j in range(1,20):
        term*= -x/j;val+=term
    return val,val+term*(-x)/20

def path_cells(B,m,g):
    out=[]
    for bins in combinations_with_replacement(range(g),m):
        t=tuple((F(b,g),F(b+1,g)) for b in bins)
        mass=(B/g)**m
        for count in Counter(bins).values():mass/=factorial(count)
        out.append((t,mass))
    assert sum(v for _,v in out)==B**m/factorial(m)
    return out

def segments(t):
    both=((F(0),F(0)),)+t+((F(1),F(1)),)
    return tuple(zip(both[0::2],both[1::2])),tuple(zip(both[1::2],both[2::2]))

def potential_birth(occ,t):
    guaranteed=any(start[1]<=t[0] and t[1]<=end[0] for start,end in occ)
    possible=any(start[0]<t[1] and t[0]<end[1] for start,end in occ)
    return guaranteed,possible

def energy(x,y,a):
    ox,_=segments(x); oy,vy=segments(y)
    lo=sum((max(0,e[0]-s[1]) for s,e in oy),F(0))
    hi=sum((max(0,e[1]-s[0]) for s,e in oy),F(0))
    for s,e in ox:
        for u,v in vy:
            lo+=a*max(0,min(e[0],v[0])-max(s[1],u[1]))
            hi+=a*max(0,min(e[1],v[1])-max(s[0],u[0]))
    # The special single-flip a=1 formula is H=max(x_flip,y_flip).
    if a==1 and len(x)==len(y)==1:
        lo=max(x[0][0],y[0][0]); hi=max(x[0][1],y[0][1])
    return lo,min(max(F(1),a),hi)

def weight(x,y,T,B,a):
    ox,_=segments(x)
    p=q=(T/B)**len(y)
    for t in y[1::2]:
        lo,hi=potential_birth(ox,t)
        p*= a*lo; q*=a*hi
    l,h=energy(x,y,a)
    assert 0<=l<=h
    low=p*exp_bounds(T*h)[0]
    high=q*exp_bounds(T*l)[1]
    return (low*D).numerator//(low*D).denominator,ceil(high*D)

def bounds(T,a,ng,tg):
    B=T
    assert 0<a<=1 and 0<T<=1
    cells=path_cells(B,1,ng)+path_cells(B,3,tg)
    masses=[v for _,v in cells]
    # The odd tail after three flips starts at m=5; bound by a geometric
    # series with its maximal successive term ratio B^2/(6*7).
    tailmax=(B**5/factorial(5))/(1-B*B/42)
    scale=lcm(*(v.denominator for v in masses+[tailmax]))
    mid=[int(v*scale) for v in masses]; tail=int(tailmax*scale)
    ll=[];uu=[]
    for x,_ in cells:
        lo=[]; hi=[]
        for j,(y,_) in enumerate(cells):
            l,h=weight(x,y,T,B,a)
            lo.append(l*mid[j]);hi.append(h*mid[j])
        ll.append(lo)
        uu.append(hi+[D*tail])
    uu.append([D*v for v in mid]+[D*tail])

    def collatz(M):
        q=[1]*len(M)
        for _ in range(10):
            v=[sum(x*y for x,y in zip(row,q)) for row in M]
            ymax=max(v)
            q=[max(1,x*10**10//ymax) for x in v]
        v=[sum(x*y for x,y in zip(row,q)) for row in M]
        ratios=[F(w,D*scale*x) for w,x in zip(v,q)]
        return min(ratios),max(ratios)
    return collatz(ll)[0],collatz(uu)[1],len(cells)

def main():
    for T,a,n,g in ((F(1,4),F(1),64,8),(F(1,2),F(1),64,8)):
        l,h,N=bounds(T,a,n,g); digits=10**6
        low=(l*digits).numerator//(l*digits).denominator; high=ceil(h*digits)
        assert l>0 and h>l
        assert F(low,digits)<=l<=h<=F(high,digits)
        print(f"T={T}, a={a}, b=0: {N} interior cells, {F(low,digits)} <= r_T <= {F(high,digits)}")

if __name__=="__main__":
    main()
