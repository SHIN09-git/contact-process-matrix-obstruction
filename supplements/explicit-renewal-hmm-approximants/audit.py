#!/usr/bin/env python3
"""Exact Jacobi-moment identities and explicit sufficient state counts."""
from fractions import Fraction as F
from math import comb

def cat(n):return comb(2*n,n)//(n+1)
def moments(m,r):
    x=[1]+[0]*(m-1)
    out=[]
    for k in range(r+1):
        out.append(x[0])
        x=[(1 if i==0 else 2)*x[i]+(x[i-1] if i else 0)+(x[i+1] if i+1<m else 0)
           for i in range(m)]
    return out
checks=0
for m in range(1,81):
    M=moments(m,2*m)
    assert M[:-1]==[cat(k) for k in range(2*m)]
    assert M[-1]==cat(2*m)-1
    checks+=2*m+1
print("Jacobi moments and first omitted path checks",checks)
for lam,l in [(F(3),F(5,2)),(F(4),F(3)),(F(8),F(5))]:
    q=2/l; a=1/(2*l)
    for K in (1,2,5,10,20,50,100):
        rhs=(lam-l)*(1-q)**2*a**K/((1+2*lam)*K*(K+1))
        m=1
        while q**(2*m)>=rhs:m+=1
        assert m==1 or q**(2*(m-1))>=rhs
        print("lambda",lam,"renewal",l,"K",K,"sufficient_states",m)
