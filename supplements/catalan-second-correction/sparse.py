"""Fixed-order extinction coefficients using linked-run logarithmic locality."""
from math import comb
from fractions import Fraction as F
from functools import lru_cache
from time import monotonic
import argparse

@lru_cache(None)
def catalan(n):
    return comb(2*n,n)//(n+1)

def canon(U):
    if not U:return ()
    m=min(U)
    return tuple(sorted(x-m for x in U))

@lru_cache(None)
def runs(A):
    rs=[]
    for x in A:
        if rs and x==rs[-1][-1]+1:rs[-1].append(x)
        else:rs.append([x])
    return tuple(tuple(r) for r in rs)

@lru_cache(None)
def base(A):
    a=1
    for r in runs(A): a*=catalan(len(r))
    return a

def flat(R):
    return canon(tuple(x for r in R for x in r))

@lru_cache(None)
def local(R,m):
    if len(R)==1:return lc(flat(R),m)
    return lc(flat(R),m)-lc(flat(R[1:]),m)-lc(flat(R[:-1]),m)+lc(flat(R[1:-1]),m)

def gap(A):
    return (A[-1]-A[0]+1-len(A)) if A else 0

@lru_cache(None)
def log_by_blocks(A,m):
    R=runs(A); a=F(0)
    for i in range(len(R)):
        for j in range(i,len(R)):
            B=flat(R[i:j+1])
            if gap(B)>m:break
            a+=local(R[i:j+1],m)
    return a

@lru_cache(None)
def rexp(A,m):
    if m==0:return F(1)
    return sum((j*log_by_blocks(A,j)*rexp(A,m-j) for j in range(1,m+1)),F(0))/m

@lru_cache(None)
def lc(A,m):
    z=base(A)
    return (f(A,m)-sum((j*lc(A,j)*f(A,m-j) for j in range(1,m)),F(0))/m)/z

@lru_cache(None)
def f(A,m):
    if m==0:return F(base(A))
    if not A:return F(0)
    if m==1 and gap(A)==0:
        n=len(A)
        return F(catalan(n+2)-(n+2)*catalan(n),2)
    if gap(A)>m:return base(A)*rexp(A,m)
    D=set(A)
    v=sum((f(canon(D-{x}),m) for x in A),F(0))
    births=sum((f(canon(D|{y}),m-1) for x in A for y in (x-1,x+1) if y not in D),F(0))
    return (v+births/2-len(A)*f(A,m-1))/len(runs(A))

@lru_cache(None)
def brute(A,m):
    if m==0:return F(base(A))
    if not A:return F(0)
    D=set(A)
    v=sum((brute(canon(D-{x}),m) for x in A),F(0))
    births=sum((brute(canon(D|{y}),m-1) for x in A for y in (x-1,x+1) if y not in D),F(0))
    return (v+births/2-len(A)*brute(A,m-1))/len(runs(A))

def selfcheck():
    tests=0
    for n in range(1,9):
        for mask in range(1,1<<n,2):
            A=tuple(j for j in range(n) if mask&(1<<j))
            for m in (1,2,3):
                assert f(A,m)==brute(A,m),(A,m,f(A,m),brute(A,m))
                tests+=1
    print(f"{tests} exact sparse-versus-direct comparisons",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--n",type=int,default=25)
    p.add_argument("--order",type=int,default=2)
    p.add_argument("--selfcheck",action="store_true")
    args=p.parse_args()
    if args.selfcheck:selfcheck()
    t=monotonic()
    for n in range(args.n+1):
        print(n, *(f(tuple(range(n)),m) for m in range(args.order+1)),flush=True)
    print(f.cache_info(),lc.cache_info(),monotonic()-t,flush=True)
