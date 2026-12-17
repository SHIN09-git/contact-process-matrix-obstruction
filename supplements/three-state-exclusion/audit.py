#!/usr/bin/env python3
"""Exact structural checks for the three-state exclusion."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from random import Random
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"beyond-two-states"))
from check import mat_add, mat_mul, powers, word, flow, runs, req

RNG=Random(3132026)


def mul(*A):
    out=A[0]
    for J in A[1:]:
        out=mat_mul(out,J)
    return out


def wm(C,M,W):
    return mul(powers(C,0)[0],*(C if a==0 else M for a in W))


def scl(A,x):
    return mat_add(A,A,x,0)


def ev(l,A,r):
    return mul([l],A,[[i] for i in r])[0][0]


def le(A,B):
    return all(x<=y for i,j in zip(A,B) for x,y in zip(i,j))


def fixed_projection():
    C=[[1,0,0],[0,1,0],[0,0,Q(1,3)]]
    M=[[1,0,0],[0,Q(1,2),Q(1,4)],[0,Q(1,3),Q(1,8)]]
    ell=[Q(2,7),Q(5,7),0]
    r=[1,1,0]
    X=[[1,0,0],[0,0,0],[0,0,0]]
    req(mul(X,X)==X==mul(C,X)==mul(M,X)==mul(X,C)==mul(X,M))
    rows=0
    for W in product((0,1),repeat=4):
        for V in product((0,1),repeat=4):
            req(ev(ell,mul(wm(C,M,W),X,wm(C,M,V)),r)==Q(2,7))
            rows+=1
    # Expanding Jordan scaling to a nonzero cone map.
    C=[[1,0,0],[0,3,1],[0,0,3]]
    for n in range(1,26):
        B=scl(powers(C,n)[n],Q(1,n*3**n))
        req(B==[[Q(1,n*3**n),0,0],[0,Q(1,n),Q(1,3)],[0,0,Q(1,n)]])
    print("fixed projection pairings",rows,"Jordan scaling checks 25")


def diagonal_and_drift():
    C=[[1,0,0],[0,1,0],[0,0,Q(1,2)]]
    M=[[Q(1,2),Q(1,3),Q(1,5)],[0,Q(3,4),Q(1,7)],[0,Q(1,3),Q(1,5)]]
    C2=[row[1:] for row in C[1:]]
    M2=[row[1:] for row in M[1:]]
    q=word(C2,M2,[1,0],[1,0])
    m=Q(1,2)
    ncase=0
    for n in range(1,7):
        for W in product((0,1),repeat=n):
            A={i for i,x in enumerate(W) if x}
            T=wm(C,M,W)
            req(T[0][0]==m**len(A) and T[1][1]==q(A) and T[1][0]==0)
            if A:
                lam=Q(5,2)
                a=flow(A,lam,lambda X:m**len(X))/(m**len(A))
                req(a==(1-m)*(len(A)/m-2*lam*len(runs(A))))
            ncase+=1
    print("plane quotient and scalar face drift checks",ncase)


def repeated(I,J,n):
    sig=powers(I,n)
    R=[[0,0],[0,0]]
    for k in range(n):
        R=mat_add(R,mul(sig[k],J,sig[n-1-k]))
    return sig[n],R


def island_test():
    # Equal positive diagonals: at most one off-diagonal event in any path.
    count=0
    for _ in range(50):
        t=Q(RNG.randrange(1,9),10)
        p=Q(RNG.randrange(0,5),5)
        T=[[t,p],[0,t]]
        g=Q(RNG.randrange(1,7),5)
        off=Q(RNG.randrange(-5,6),7) if p else Q(1,9)
        D=[[g*t,off],[0,(g+Q(1,3))*t]]
        for n in range(1,10):
            V,W=repeated(T,D,n)
            a=(n-1)*g+(min(0,off/p) if p else 0)
            req(le(scl(V,a),W))
            count+=1
    # Distinct diagonals: choose nontrivial signed off-diagonal derivative and
    # signed anchor drifts. At large k the strictly positive top derivative wins.
    cases=0
    for side in (0,1):
        for v in (Q(1,2),Q(1,4),Q(1,8)):
            diag=[Q(3,4),Q(3,4)]
            diag[1-side]=v
            T=[[diag[0],Q(2,5)],[0,diag[1]]]
            d=[Q(-1,3),Q(-1,3)]
            d[side]=Q(2,5)
            D=[[d[0],Q(-5,3)],[0,d[1]]]
            X,Y=repeated(T,D,100)
            out=ev([1,2],Y,[2,1])+ev([-1,1],X,[2,1])+ev([1,2],X,[-2,1])
            req(out>0)
            cases+=1
    print("island perturbation path bounds",count,cases)


def mean_and_edit():
    # Exact weighted geometric tangent bound, clearing its positive power.
    n=0
    for _ in range(240):
        k,l=RNG.randint(1,4),RNG.randint(1,4)
        x,y=Q(RNG.randrange(1,10),RNG.randrange(1,10)),Q(RNG.randrange(1,10),RNG.randrange(1,10))
        req(((k*x+l*y)/(k+l))**(k+l)>=x**k*y**l)
        n+=1
    C=[[1,0],[0,Q(1,2)]]
    M=[[Q(2,3),Q(1,4)],[Q(1,3),Q(1,5)]]
    CP=powers(C,19)
    s=8
    A=mul(M,CP[2*s+1],M)
    B=mul(M,CP[s],M,CP[s],M)
    req(le(B,scl(A,Q(4,5))))
    count=0
    for w in product((0,1),repeat=6):
        U,V=wm(C,M,w[:3]),wm(C,M,w[3:])
        a=ev([1,0],mul(U,A,V),[1,0])
        b=ev([1,0],mul(U,B,V),[1,0])
        # Squared ratio of the equal-weight face/quotient geometric mean.
        req(Q(1,2)*b/a<=Q(2,5))
        count+=1
    print("weighted mean inequalities and exact local two-factor edits",n,count)


if __name__=="__main__":
    fixed_projection()
    diagonal_and_drift()
    island_test()
    mean_and_edit()
