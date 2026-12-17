#!/usr/bin/env python3
"""Exact checks of the phase constructions and shorter target mixtures."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"beyond-two-states"))
from check import mat_add, mat_mul, powers, word, req


def mul(*A):
    out=A[0]
    for a in A[1:]:
        out=mat_mul(out,a)
    return out


def scale(A,a):
    return mat_add(A,A,a,0)


def le(A,B):
    return all(x<=y for r,s in zip(A,B) for x,y in zip(r,s))


def matrix(C,M,w):
    return mul(powers(C,0)[0],*(C if a==0 else M for a in w))


def read(A,ell,r):
    return mul([ell],A,[[x] for x in r])[0][0]


def primitive_average():
    C=[[0,1,0],[Q(1,2),0,Q(1,2)],[0,1,0]]
    M=[[Q(5,12) if i==j else Q(1,12) for j in range(3)] for i in range(3)]
    e=[Q(1,4),Q(1,2),Q(1,4)]
    r=[1,1,1]
    Mbar=mat_add(C,M,Q(1,2),Q(1,2))
    P=[[x for x in e] for _ in r]
    CC=powers(C,4)
    req(mat_add(CC[2],CC[3],Q(1,2),Q(1,2))==P)
    req(C!=P and CC[4]==CC[2] and CC[2]!=P)
    a=8
    T=4*a+2
    A=mul(Mbar,powers(C,4*a)[-1],Mbar)
    B=powers(mul(M,P),a)[-1]
    req(le(B,scale(A,Q(1,2))))
    # Compare all literal 2^a variable-length target words to the matrix power.
    # Their ends can be padded, but their interiors are not padded.
    expected=Q(0)
    f=word(C,M,e,r)
    for gaps in product((2,3),repeat=a):
        w=tuple(x for j in gaps for x in (1,)+(0,)*j)
        req(len(w)<=T)
        expected+=Q(1,2**a)*f({i for i,x in enumerate(w) if x})
    req(expected==read(B,e,r)==Q(7,12)**a)
    ncase=0
    for w in product((0,1),repeat=6):
        X=matrix(C,M,w[:3])
        Y=matrix(C,M,w[3:])
        req(read(mul(X,B,Y),e,r)<=Q(1,2)*read(mul(X,A,Y),e,r))
        ncase+=1
    print("primitive average with period-two vacancy; source length, target max, flanks",T,4*a,ncase)


def plane_and_ray():
    C=[[0,1,0],[Q(1,2),0,Q(1,2)],[0,1,0]]
    M=[[0,Q(2,3),0],[Q(1,4),0,Q(1,5)],[0,Q(1,3),0]]
    ell=[Q(1,4),Q(1,2),Q(1,4)]
    r=[1,1,1]
    c3=powers(C,3)[3]
    P=mul(C,C)
    req(P!=C and mul(P,P)==P)
    u0=[[1],[0],[1]]
    u1=[[0],[1],[0]]
    req(mul(C,u0)==u1 and mul(C,u1)==u0)
    cnt=[0,0]
    for n in range(1,7):
        for w in product((0,1),repeat=n):
            W=matrix(C,M,w)
            A=mul(P,W,P)
            a=max(t[0] for t in mul(A,u0))
            b=max(t[0] for t in mul(A,u1))
            req(read(W,ell,r)==(a+b)/2)
            if n%2:
                B=mul(P,W,P,W,P)
                cnt[0]+=1
            else:
                B=mul(P,W,c3,W,c3)
                cnt[1]+=1
            req(B==scale(P,a*b))
    print("plane/ray exact edits, odd and even",*cnt)


def cone_automorphism():
    C=[[0,1,0],[0,0,1],[1,0,0]]
    I=powers(C,0)[0]
    ell=[Q(1,3)]*3
    r=[1,1,1]
    cnt=0
    for ms in ((2,Q(3,5),Q(1,5)),(Q(3,2),2,Q(1,3))):
        M=[ [x*ms[i] for x in row] for i,row in enumerate(C)]
        tau=ms[0]*ms[1]*ms[2]
        req(powers(C,3)[3]==I)
        req(powers(M,3)[3]==scale(I,tau))
        f=word(C,M,ell,r)
        for w in product((0,1),repeat=8):
            vals=[]
            for phase in range(3):
                v=1
                for x,d in enumerate(w):
                    if d:
                        v*=ms[(phase+x)%3]
                vals.append(v)
            A={i for i,x in enumerate(w) if x}
            req(f(A)==sum(vals)/3 and vals[0]*vals[1]*vals[2]==tau**len(A))
            if tau>=1:
                req(f(A)>=1)
            cnt+=1
    print("cyclic automorphism phase values",cnt)


if __name__=="__main__":
    primitive_average()
    plane_and_ray()
    cone_automorphism()
