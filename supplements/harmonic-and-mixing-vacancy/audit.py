#!/usr/bin/env python3
"""Exact checks of the local signed generator identities and a fast-reset example."""
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
from random import Random
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"beyond-two-states"))
from check import mat_add, mat_mul, powers, word, flow, subsets, runs, req

RNG=Random(202612180904)


def mat_word(C,M,W):
    out=powers(C,0)[0]
    for x in W:
        out=mat_mul(out,M if x else C)
    return out


def jumps(W,lam,left,right):
    n=len(W)
    for i,x in enumerate(W):
        if not x:
            continue
        yield Q(1),W[:i]+(0,)+W[i+1:]
        for j in (i-1,i+1):
            if 0<=j<n and W[j]==0:
                yield lam,W[:j]+(1,)+W[j+1:]
            elif j<0 and left:
                yield lam,(1,)+W
            elif j>=n and right:
                yield lam,W+(1,)


def mul(*A):
    out=A[0]
    for a in A[1:]:
        out=mat_mul(out,a)
    return out


def decompositions():
    ncase=[0,0]
    for _ in range(120):
        dim=RNG.randint(2,4)
        C=[[0]*dim for _ in range(dim)]
        C[0][0]=1
        for i in range(1,dim):
            for j in range(1,dim):
                C[i][j]=Q(RNG.randrange(-2,3),3)
        C[-1][-1]=0
        M=[[Q(RNG.randrange(-3,4),4) for j in range(dim)] for i in range(dim)]
        e=[1]+[0]*(dim-1)
        ell=[e]
        r=[[x] for x in e]
        D=mat_add(C,M,1,-1)
        lam=Q(RNG.randint(1,6),2)
        R=lambda W:mul(ell,mat_word(C,M,W))
        S=lambda W:mul(mat_word(C,M,W),r)
        Rsum=lambda W: [ [sum(v*(R(W1)[0][i]-R(W)[0][i]) for v,W1 in jumps(W,lam,True,False))
                         for i in range(dim)] ]
        Ssum=lambda W: [ [sum(v*(S(W1)[i][0]-S(W)[i][0]) for v,W1 in jumps(W,lam,False,True))]
                         for i in range(dim)]
        f=word(C,M,e,e)
        for _ in range(3):
            U=tuple(RNG.randrange(2) for _ in range(RNG.randrange(6)))
            V=tuple(RNG.randrange(2) for _ in range(RNG.randrange(6)))
            a=U[-1] if U else 0
            b=V[0] if V else 0
            X=R(U)
            Y=S(V)
            P=Rsum(U)
            Qpart=Ssum(V)
            H=mat_add(mul(P,C),mul(X,D),1,-lam*a)
            J=mat_add(mul(C,Qpart),mul(D,Y),1,-lam*b)
            for k in range(1,4):
                W=U+(0,)*k+V
                expected=mat_add(mul(H,mat_word(C,M,(0,)*(k-1)),Y),
                                 mul(X,mat_word(C,M,(0,)*(k-1)),J))[0][0]
                req(flow({i for i,v in enumerate(W) if v},lam,f)==expected)
                ncase[0]+=1
            if U:
                base=R(U[:-1])
                for b0 in (0,1):
                    N=(C,M)[b0]
                    Z=mat_add(mul(P,N),mul(X,D),1,b0)
                    if a!=b0:
                        Z=mat_add(Z,mul(base,mul(M,D) if a else mul(D,M)),1,-lam)
                    req(Rsum(U+(b0,))==Z)
                    ncase[1]+=1
    print("signed split and append identities",*ncase)


def telescope():
    def random_matrix():
        return [[Q(RNG.randrange(-2,3),4) for j in range(3)] for i in range(3)]
    cnt=0
    for _ in range(7):
        N=[random_matrix(),random_matrix()]
        T=[random_matrix(),random_matrix()]
        for n in range(3,7):
            for W in product((0,1),repeat=n):
                z=0
                for j in range(n):
                    w=W[j:]+W[:j]
                    a,b=w[:2]
                    tail=mat_word(*N,w[2:])
                    local=mat_add(mul(N[a],T[b]),mul(T[a],N[b]),1,-1)
                    z+=sum(mul(local,tail)[i][i] for i in range(3))
                req(z==0)
                cnt+=1
    print("cyclic trace cancellations",cnt)


def degree_two():
    cnt=[0,0]
    for _ in range(7):
        lam=Q(RNG.randint(1,6),2)
        coeff={j:Q(RNG.randrange(-9,10),7) for j in range(1,9)}
        a=Q(1,4)
        b=Q(-1,7)
        f=lambda A:b+a*len(A)+sum(coeff[y-x] for x,y in combinations(sorted(A),2))
        for triple in combinations(range(7),3):
            cubic=sum((-1)**(3-len(I))*flow({triple[j] for j in I},lam,f)
                      for I in subsets(3))
            d=0
            for j,x in enumerate(triple):
                s=[y for y in triple if y!=x]
                d-=lam*sum(abs(x-y)==1 for y in s)*coeff[s[1]-s[0]]
            req(cubic==d)
            cnt[0]+=1
        for A in subsets(7):
            sign=lambda A: sum(1 if x%2==0 else -1 for x in A)
            z=sign(A)
            req(flow(A,lam,sign)==-(1+2*lam)*z)
            req(flow(A,lam,lambda S:sign(S)**2)==-2*(1+2*lam)*z*z+len(A)+2*lam*len(runs(A)))
            cnt[1]+=1
    print("cubic coefficient and parity drift checks",*cnt)


def signed_example():
    q=Q(1,10**10)
    C=[[1,0,0],[0,q,1],[0,0,q]]
    M=[[Q(2,3),Q(1,4),0],[-Q(1,5),Q(3,7),Q(1,6)],[Q(1,5),-Q(1,5),Q(2,5)]]
    P=[[1,0,0],[0,0,0],[0,0,0]]
    e=[1,0,0]
    lam=Q(2)
    p=Q(31,160)  # t=log 2 for λ=2
    theta=Q(1,10**9)
    req(q<theta<p**12<Q(1,5)**12)
    for k in range(1,81):
        X=mat_word(C,M,(0,)*k)
        req(mat_add(X,P,1,-1)==[[0,0,0],[0,q**k,k*q**(k-1)],[0,0,q**k]])
    f=word(C,M,e,e)
    req(f({0})==Q(2,3))
    for n in range(1,10):
        positive=next(((sorted(A),flow(A,lam,f)) for A in subsets(n) if flow(A,lam,f)>0),None)
        if positive:
            print("signed fast-vacancy example first positive drift",n,*positive)
            break
    else:
        req(False)
    C[1][1]=C[2][2]=0
    req(mat_word(C,M,(0,0))==P and C!=P)
    print("signed spectral inequalities verified; rank-two finite reset verified")


def mixture_check():
    C=[[1,0,0],[0,Q(1,3),0],[0,0,Q(1,4)]]
    M=[[Q(1,2),Q(1,4),Q(1,8)],[Q(1,3),Q(1,5),Q(1,6)],[Q(1,4),Q(1,7),Q(1,8)]]
    U=mat_add(C,M,Q(1,2),Q(1,2))
    e=[1,0,0]
    le=lambda X,Y: all(a<=b for rowx,rowy in zip(X,Y) for a,b in zip(rowx,rowy))
    q=4
    CP=powers(C,2*q+1)
    A=mul(U,CP[2*q+1],U)
    B=mul(U,CP[q],M,CP[q],U)
    scale=lambda X,s:mat_add(X,X,s,0)
    alpha=Q(3,4)
    req(le(B,scale(A,alpha)))
    req(not le(mul(CP[q],M,CP[q]),CP[2*q+1]))
    f=word(C,M,e,e)
    T=2*q+3
    counts=[0,0]
    for bits in product((0,1),repeat=4):
        X=bits[:2]
        Y=bits[2:]
        avg=[Q(0),Q(0)]
        for a,b in product((0,1),repeat=2):
            for d in (0,1):
                W=X+(a,)+(0,)*q+(d,)+(0,)*q+(b,)+Y
                req(len(W)==T+4)
                avg[d]+=Q(1,4)*f({i for i,v in enumerate(W) if v})
        req(avg[1]<=alpha*avg[0])
        req(avg[0]==mul([e],mat_word(C,M,X),A,mat_word(C,M,Y),[[x] for x in e])[0][0])
        req(avg[1]==mul([e],mat_word(C,M,X),B,mat_word(C,M,Y),[[x] for x in e])[0][0])
        counts[0]+=1
        for k in range(1,12):
            mat=lambda Z: mul([e],mat_word(C,M,X),Z,mat_word(C,M,Y),[[x] for x in e])[0][0]
            req(mat(powers(B,k)[k])<=alpha**k*mat(powers(A,k)[k]))
            counts[1]+=1
    # Conjugate to signed coordinates while preserving the scalar g.
    S=[[1,0,0],[-2,1,0],[1,-1,1]]
    S_inv=[[1,0,0],[2,1,0],[1,1,1]]
    Cs=mul(S,C,S_inv)
    Ms=mul(S,M,S_inv)
    ell=mul([e],S_inv)[0]
    r=[i[0] for i in mul(S,[[x] for x in e])]
    req(any(t<0 for X in (Cs,Ms) for row in X for t in row))
    signed=word(Cs,Ms,ell,r)
    for A0 in subsets(7):
        req(signed(A0)==f(A0))
    print("matched-length source mixtures, multi-cell bounds, signed word replays",*counts,128)
    print("source/target word length and exact comparison factor",T,alpha)


if __name__=="__main__":
    decompositions()
    telescope()
    degree_two()
    signed_example()
    mixture_check()
