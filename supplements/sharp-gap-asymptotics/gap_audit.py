"""Exact independent mandatory-birth coefficients and closed gap recurrence."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb

def cat(n): return comb(2*n,n)//(n+1)

def runs(A):
    R=[]
    for i in A:
        if R and i==R[-1][-1]+1:R[-1].append(i)
        else:R.append([i])
    return R

@lru_cache(None)
def leading(A,marks,p):
    if not A:return F(not marks)
    R=runs(A)
    if not marks:
        v=1
        for ll in R:v*=cat(len(ll))
        return F(v)
    S=set(A);M=set(marks)
    d=sum((leading(tuple(sorted(S-{i})),marks,p) for i in A),F(0))
    b=sum(((p if x==i+1 else 1-p)*leading(tuple(sorted(S|{x})),tuple(sorted(M-{x})),p)
           for i in A for x in (i-1,i+1) if x in M and x not in S),F(0))
    return (d+b)/len(R)

@lru_cache(None)
def L(a,j,p):
    if j==0:return F(cat(a))
    if a==0:return F(0)
    return sum((cat(i-1)*L(a-i,j,p) for i in range(1,a+1)),F(0))+p*L(a+1,j-1,p)

@lru_cache(None)
def H(a,b,g,p):
    if not a or not b:return F(0)
    d=sum((cat(i-1)*H(a-i,b,g,p) for i in range(1,a+1)),F(0))
    d+=sum((cat(b-j)*H(a,j-1,g,p) for j in range(1,b+1)),F(0))
    z=(cat(a+b+1)-p*cat(a+1)*cat(b)-(1-p)*cat(a)*cat(b+1) if g==1
       else p*H(a+1,b,g-1,p)+(1-p)*H(a,b+1,g-1,p))
    return (d+z)/2

def main():
    bias=(F(0),F(1,5),F(1,2),F(1))
    z=0
    for a,b,g,p in product(range(1,4),range(1,4),range(1,5),bias):
        A=tuple(range(a)); M=tuple(range(a,a+g)); B=tuple(range(a+g,a+g+b))
        lower=sum((L(a,j,p)*L(b,g-j,1-p) for j in range(g+1)),F(0))
        raw=F(0)
        for j in range(g+1):
            aa=leading(A,M[:j],p); bb=leading(B,M[j:],p)
            assert aa==L(a,j,p) and bb==L(b,g-j,1-p)
            raw+=aa*bb
        assert raw==lower
        want=leading(A+B,M,p)-raw
        assert want==H(a,b,g,p)>0
        z+=1
    print(f"{z} positive exact gap coefficients versus independent marked-site recursion")
    for p in bias:
        seq=[H(1,1,g,p) for g in range(1,9)]
        print(f"p={p}: " + " ".join(map(str,seq)))
if __name__=="__main__":
    main()
