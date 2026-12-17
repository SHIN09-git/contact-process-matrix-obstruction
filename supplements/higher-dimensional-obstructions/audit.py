#!/usr/bin/env python3
"""Exact arithmetic checks for the higher-dimensional extensions."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from random import Random
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"beyond-two-states"))
from check import mat_add, mat_mul, powers, req

R=Random(202612180449)


def mul(*A):
    out=A[0]
    for t in A[1:]:
        out=mat_mul(out,t)
    return out


def scl(A,a):
    return mat_add(A,A,a,0)


def le(A,B):
    return all(a<=b for i,j in zip(A,B) for a,b in zip(i,j))


def matrix(C,M,W):
    return mul(powers(C,0)[0],*(C if a==0 else M for a in W))


def read(ell,A,r):
    return mul([ell],A,[[a] for a in r])[0][0]


def fixed_primitive():
    # Product bounded, average radius one, elementary primitive PF pair.
    d=5
    C=[[Q(int(i==j),2)+Q(1,2*d) for j in range(d)] for i in range(d)]
    M=[[Q(int(i==(j+1)%d),2)+Q(1,2*d) for j in range(d)] for i in range(d)]
    v=[Q(1,d)]*d
    u=[1]*d
    B=mat_add(C,M,Q(1,2),Q(1,2))
    req(all(x>0 for row in B for x in row))
    req(mul([v],B)==[v] and mul(B,[[x] for x in u])==[[x] for x in u])
    for W in product((0,1),repeat=7):
        req(read(v,matrix(C,M,W),u)==1)
    print("five-dimensional stationary matrix evaluations",128)


def mixtures():
    for _ in range(240):
        weights=[R.randint(1,10) for i in range(6)]
        p=[Q(a,sum(weights)) for a in weights]
        root=[Q(R.randint(1,10),R.randint(1,10)) for i in p]
        H=sum(a*b for a,b in zip(p,root))
        F=sum(a*b*b for a,b in zip(p,root))
        req(min(p)*F <= H*H <= F)
    print("weighted square-root source/target comparisons",240)


def common_probes():
    Cs=[ [[1,0],[0,Q(1,3)]], [[0,1],[Q(1,2),Q(1,2)]], [[1,0],[0,0]] ]
    Ms=[ [[Q(2,3),Q(1,4)],[Q(1,3),Q(1,5)]], [[Q(1,2),Q(1,4)],[0,0]], [[Q(3,5),Q(1,7)],[Q(2,5),Q(1,4)]] ]
    evs=[[1,0],[Q(1,3),Q(2,3)],[1,0]]
    rvs=[[1,0],[1,1],[1,0]]
    s=8
    edit=[]
    for i,(C,M,e,r) in enumerate(zip(Cs,Ms,evs,rvs)):
        req(mul([e],C)==[e] and mul(C,[[x] for x in r])==[[x] for x in r])
        if i<2:
            req(all(x[0]>0 for x in mul(matrix(C,M,(0,0,1)),[[x] for x in r])))
            req(all(x>0 for x in mul([e],matrix(C,M,(1,0,0)))[0]))
        U=matrix(C,M,(0,0,1))
        V=matrix(C,M,(1,0,0))
        cp=powers(C,2*s+1)
        A=mul(U,cp[2*s+1],V)
        B=mul(U,cp[s],M,cp[s],V)
        req(le(B,scl(A,Q(4,5))))
        edit.append((C,M,e,r,A,B))
    checks=0
    for W in product((0,1),repeat=6):
        xa,xb=Q(1),Q(1)
        for C,M,e,r,A,B in edit:
            X=matrix(C,M,W[:3])
            Y=matrix(C,M,W[3:])
            a,b=(read(e,mul(X,J,Y),r) for J in (A,B))
            req(a>0 and b>0 and b<=Q(4,5)*a)
            xa*=a
            xb*=b
        req(xb/xa<=Q(4,5)**3)
        checks+=1
    print("same-length simultaneous edits (positive, negative and zero second modes)",checks)


if __name__=="__main__":
    fixed_primitive()
    mixtures()
    common_probes()
