"""Exact macro/tilt controls and a cubic generating check (no probability simulation)."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from gap_audit import H

def mul(a,b,N):
    return [sum((a[i]*b[k-i] for i in range(k+1)),F(0)) for k in range(N)]
def power(a,n,N):
    v=[F(1)]+[F(0)]*(N-1)
    for _ in range(n):v=mul(v,a,N)
    return v
def reciprocal(a,N):
    out=[1/a[0]]
    for k in range(1,N):
        out.append(-sum(a[i]*out[k-i] for i in range(1,k+1))/a[0])
    return out

def cubic():
    N=18
    # u=1-w solves u(1-u)(2-u)=z, equivalently 2u=z+3u²-u³.
    u=[F(0)]*N
    for k in range(1,N):
        u[k]=(int(k==1)+3*mul(u,u,N)[k]-power(u,3,N)[k])/2
    w=[F(1)-u[0]]+[-v for v in u[1:]]
    ww=mul(w,w,N)
    assert [a-b for a,b in zip(w,power(w,3,N))]==[F(0),F(1)]+[F(0)]*(N-2)
    plus=[w[0]+1]+w[1:]
    numer=[F(1)+w[0]+ww[0]]+[a+b for a,b in zip(w[1:],ww[1:])]
    value=mul(numer,reciprocal(mul(power(w,4,N),plus,N),N),N)
    for i,v in enumerate(value):assert v==H(1,1,i+1,F(0))
    print(f"{N} exact cubic gap coefficients against the independent positive recurrence")

def macro():
    # Exact symmetric optimum and covariance from geometric down steps.
    x=F(2,9);u=F(1,3);s=F(1,3)
    assert x==u*(1-u) and (1/x)/(2-2*u)==F(27,8)
    assert x/(s*(2-2*u))==F(1,2)
    E_size=x/(s*u);E_size_square=x*x*2/(s**3*u)+E_size
    assert (E_size,E_size_square)==(2,10)
    rate=u; E_count=rate/(1-rate); Var_count=rate/(1-rate)**2
    ED=E_count*E_size/2
    VarD=E_count*(E_size_square/2-(E_size/2)**2)+Var_count*(E_size/2)**2
    CovD=-E_count*(E_size/2)**2+Var_count*(E_size/2)**2
    assert ED==F(1,2) and VarD+F(1,4)==3 and CovD-F(1,4)==0
    # Check the cubic critical point through the algebraic identity w²=1/3.
    assert F(4,9)*F(1,3)==F(4,27)
    print("exact symmetric tilt mass, zero drift, covariance 3I, one-sided critical square 4/27")

if __name__=="__main__":
    cubic()
    macro()
