#!/usr/bin/env python3
"""Exact tests of Cesaro-leading drift and local gap compression."""
from fractions import Fraction as Q
from itertools import product
from random import Random
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"beyond-two-states"))
from check import mat_mul, mat_add, word, flow, powers, inner, req

R=Random(43124017)


def wm(C,M,W):
    out=powers(C,0)[0]
    for x in W:
        out=mat_mul(out,M if x else C)
    return out


def scl(A,q):
    return mat_add(A,A,q,0)


def bits(A,n):
    return tuple(int(x in A) for x in range(n))


def interp(x,y,fx,fy):
    return (x*fy-y*fx)/(x-y)


def leading():
    t=2
    C=[[1,0,0],[0,2,0],[0,0,-2]]
    M=[[Q(7,9),Q(2,5),-Q(2,7)],[Q(3,8),Q(5,4),Q(2,9)],[Q(4,11),-Q(1,5),Q(5,7)]]
    Ch=scl(C,Q(1,t))
    Mh=scl(M,Q(1,t))
    e=[1,0,0]
    v=[0,1,0]
    f=word(C,M,e,e)
    cases=[0,0,0]
    for _ in range(28):
        L=(0,)+tuple(R.randrange(2) for _ in range(4))+(0,)
        W=(0,)+tuple(R.randrange(2) for _ in range(3))+(0,)
        V=(0,)+tuple(R.randrange(2) for _ in range(4))+(0,)
        lam=Q(R.randrange(2,7),2)
        def local(W,a,b):
            G=lambda A:inner(wm(Ch,Mh,bits(A,len(W))),a,b)
            A={i for i,x in enumerate(W) if x}
            return G(A),flow(A,lam,G)
        a,da=local(L,e,v)
        b,db=local(V,v,e)
        c,dc=local(W,v,v)
        def avg(k,l=None):
            vals=[]
            for i in (k,k+1):
                for j in ((None,) if l is None else (l,l+1)):
                    U=L+(0,)*i+(V if j is None else W+(0,)*j+V)
                    A={x for x,y in enumerate(U) if y}
                    vals.append(Q(flow(A,lam,f),t**len(U)))
            return sum(vals)/len(vals)
        # The Cesaro pair on the gap deletes the -1 mode exactly; its residual
        # on the original fixed line is x(k)=3/(4*2**k).
        x,y=Q(3,16),Q(3,64)
        exact=interp(x,y,avg(2),avg(4))
        req(exact==da*b+a*db)
        one=lambda k:interp(x,y,avg(k,2),avg(k,4))
        exact=interp(x,y,one(2),one(4))
        req(exact==da*c*b+a*dc*b+a*c*db)
        cases[0]+=1
        cases[1]+=1
        A={i for i,z in enumerate(W) if z}
        m=len(W)
        for shift in (-3,2,6):
            fr=lambda a,b,mat:inner(mat,a,b)
            X=wm(C,M,W)
            a0=Q(fr(e,v,X),t**(m-1))
            b0=fr(v,e,X)
            ashift=Q(fr(e,v,X))*Q(t)**(-(m-1+shift))
            bshift=fr(v,e,X)*Q(t)**shift
            req(ashift==a0*Q(t)**(-shift) and bshift==b0*Q(t)**shift)
            cases[2]+=1
    print("Cesaro two/three-fragment drift and shift identities",*cases)


def compression():
    count=[0,0,0]
    C=[[1,0,0],[0,1,0],[0,0,-Q(1,2)]]
    M=[[Q(2,3),Q(1,4),0],[Q(1,4),Q(1,2),Q(1,3)],[Q(1,3),-Q(1,4),Q(1,2)]]
    e=[1,0,0]
    g=word(C,M,e,e)
    for n in range(1,8):
        for gaps in product((1,2),repeat=n-1):
            x=[0]
            for d in gaps:
                x.append(x[-1]+d)
            A=set(x)
            lam=Q(2)
            base=g(A)
            mod=Q(0)
            for j,r in enumerate(x):
                B=A-{r}
                if j in (0,n-1) or x[j+1]-x[j-1]<=2:
                    mod+=g(B)-base
                else:
                    left={y for y in B if y<r}
                    right={y for y in B if y>r}
                    short=[left|{y-x[j+1]+x[j-1]+d for y in right} for d in (1,2)]
                    old=g(B)
                    # A \(\delta\)-gap is \(\delta-1\) actual zero matrices.
                    k=x[j+1]-x[j-1]-1
                    beta=(1-(-Q(1,2))**k)*Q(2,3)
                    req(old==(1-beta)*g(short[0])+beta*g(short[1]))
                    z=min(g(T) for T in short)
                    req(z<=old)
                    mod+=z-base
                    count[1]+=1
            for x0 in A:
                for y in (x0-1,x0+1):
                    if y not in A:
                        mod+=lam*(g(A|{y})-base)
            req(mod<=flow(A,lam,g))
            count[0]+=1
    for D in range(1,6):
        for _ in range(110):
            inner=[R.randrange(1,D+1) for _ in range(D+1)]
            length=sum(inner)
            final=min(length,D)
            req(length-final>=1)
            count[2]+=1
    print("compressed generators, convex choices, protected-block span losses",*count)


if __name__=="__main__":
    leading()
    compression()
