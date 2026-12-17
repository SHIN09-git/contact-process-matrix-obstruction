#!/usr/bin/env python3
"""Exact local checks for the primitive-vacancy argument; not its proof."""
from fractions import Fraction as Q
from itertools import product
from math import factorial
from random import Random

C=[[Q(1,2),Q(1,2),0],[0,Q(1,2),Q(1,2)],[Q(1,2),0,Q(1,2)]]
M=[[0,0,Q(3,4)],[Q(1,4),0,0],[0,Q(1,2),Q(1,4)]]
# A second legal transfer used in positivity/path checks, with zero columns.
B=[[Q(1,8),0,0],[Q(1,2),0,0],[Q(1,4),0,0]]
I=[[int(i==j) for j in range(3)] for i in range(3)]
P=[[Q(1,3)]*3 for _ in range(3)]
RNG=Random(3313106)


def req(ok):
    if not ok:
        raise ArithmeticError("check failed")


def mm(a,b):
    return [[sum(x*y for x,y in zip(i,j)) for j in zip(*b)] for i in a]


def scl(a,c):
    return [[x*c for x in i] for i in a]


def le(a,b):
    return all(x<=y for i,j in zip(a,b) for x,y in zip(i,j))


def prod(w,M=M):
    out=I
    for x in w:
        out=mm(out,C if int(x)==0 else M)
    return out


def g(w,M=M):
    return Q(sum(sum(i) for i in prod(w,M)),3)


def value(A):
    if not A:
        return 1
    lo,hi=min(A),max(A)
    return g(tuple(int(k in A) for k in range(lo,hi+1)))


def drift(A,lam):
    h=value(A)
    return sum(value(A-{x})-h for x in A)+lam*sum(
        value(A|{y})-h for x in A for y in (x-1,x+1) if y not in A)


def main():
    req(not le(M,C))
    req(g("1")==Q(7,12))
    W='1'
    eps=Q(1,16)
    L=7
    z='0'*L
    S=prod(z)
    req(le(scl(P,1-eps),S) and le(S,scl(P,1+eps)))
    a=Q(3,4)
    req(le(prod(z+W+z),scl(prod(z+'0'*len(W)+z),a)))
    words=[''.join(str(j) for j in x) for n in range(5) for x in product((0,1),repeat=n)]
    triples=0
    for u in words:
        for v in words:
            req((1-eps)*g(u)*g(v)<=g(u+z+v)<=(1+eps)*g(u)*g(v))
            req(g(u+z+W+z+v)<=a*g(u+z+'0'*len(W)+z+v))
            req(g(u+v)<=3*g(u)*g(v))
            triples+=1
    # Check the elementary cone squeeze and the resulting ratio contraction.
    k=(1-eps)/(1+eps)
    mcol=lambda A,x:[r[0] for r in mm(A,[[i] for i in x])]
    rows=0
    for _ in range(300):
        x=[Q(RNG.randint(1,10),RNG.randint(1,17)) for _ in range(3)]
        y=[Q(RNG.randint(1,10),RNG.randint(1,17)) for _ in range(3)]
        lo=min(a/b for a,b in zip(x,y))
        hi=max(a/b for a,b in zip(x,y))
        mean=sum(x)/sum(y)
        rat=[u/v for u,v in zip(mcol(S,x),mcol(S,y))]
        req(all(lo+k*(mean-lo)<=t<=hi-k*(hi-mean) for t in rat))
        req(max(rat)-min(rat)<=(1-k)*(hi-lo))
        rows+=1
    # Check finite-word ratios across shared reset words with arbitrary continuations.
    tailcases=0
    for mat in (M,B):
        for _ in range(120):
            bit=str(RNG.randrange(2))
            pre=''.join(str(RNG.randrange(2)) for _ in range(7))
            suffix=''.join(str(RNG.randrange(2)) for _ in range(7))
            # Words used for this test are positive, including with zero columns.
            shut=pre+z+suffix+z+suffix+z
            r0=g(bit+shut,mat)/g(shut,mat)
            tail=''.join(str(RNG.randrange(2)) for _ in range(6))
            r1=g(bit+shut+tail,mat)/g(shut+tail,mat)
            delta=(1-k)**2*(1/k-k)/k
            req(1/(1+delta)<=r1/r0<=1+delta)
            tailcases+=1
    # First literal offending finite configuration for this signed difference.
    for n in range(1,10):
        found=None
        for bits in product((0,1),repeat=n):
            A={i for i,x in enumerate(bits) if x}
            d=drift(A,Q(2))
            if d>0:
                found=(sorted(A),d)
                break
        if found:
            print("first literal lambda=2 counterexample window",n,*found)
            break
    else:
        req(False)
    print("common reset sandwich and product bounds",triples)
    print("projective interval contractions",rows)
    print("shared reset ratio checks (two transfers)",tailcases)
    print("example g(1), sandwich factor, reset length",g("1"),a,L)
    # Quantitative bound (6), using only rational inequalities:
    # t=log(5/4), λt<1/2, E extension<=9/8, second moment<4.
    # D=2 from g<=1; log(5)<2. Edit γ'≥1/8.
    T=2*L+len(W)
    pit=Q(256,3125)**T
    for r in range(100):
        delta=2*Q(1,2)**(r+1)/factorial(r+1)
        if 4*delta < (pit-delta)*Q(1,8)/(2*T):
            break
    for k0 in range(1,150):
        n=10**k0
        left=(n//T)*(pit-delta)*Q(1,8)
        right=Q(9,8)*(n.bit_length()+3)+Q(4,n)+4*(n+2*r+2)*delta
        if left>right:
            break
    else:
        req(False)
    print("finite-window bound via rational inequalities",n+2*r,"with r",r)


if __name__=="__main__":
    main()
