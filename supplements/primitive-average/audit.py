#!/usr/bin/env python3
"""Exact comparisons for the primitive-average obstruction."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"beyond-two-states"))
from check import mat_add, mat_mul, powers, word, flow, req


def prod(*matrices):
    A=matrices[0]
    for B in matrices[1:]:
        A=mat_mul(A,B)
    return A


def wm(C,M,W):
    return prod(powers(C,0)[0],*(C if not x else M for x in W))


def le(A,B):
    return all(a<=b for x,y in zip(A,B) for a,b in zip(x,y))


def scale(A,x):
    return mat_add(A,A,x,0)


def explosive():
    C=[[1,0,0],[0,2,0],[0,0,Q(1,2)]]
    M=[[Q(1,2),Q(1,3),Q(1,7)],[Q(1,4),Q(1,5),Q(1,8)],[Q(1,3),Q(1,4),Q(1,9)]]
    R=mat_add(C,M,Q(1,2),Q(1,2))
    I=powers(C,0)[0]
    for i,Ci in enumerate(powers(C,20)):
        A=prod(R,Ci,R)
        if le(I,scale(A,Q(1,2))):
            print("expanding source dominates shorter empty target at length",i+2)
            break
    else:
        req(False)


def shared_phi():
    C=[[1,0,Q(1,2)],[0,1,0],[0,0,Q(1,2)]]
    M=[[Q(x,10) for x in t] for t in ([1,5,2],[8,2,7],[1,3,1])]
    B=mat_add(C,M,Q(1,2),Q(1,2))
    # Rational solution of z=M z after including C via B, verified directly.
    z=[[Q(91,242)],[Q(119,242)],[Q(16,121)]]
    req(prod(B,z)==z and sum(x[0] for x in z)==1)
    phi=[1,1,1]
    e=[1,0,0]
    ell=[1,0,1]
    req(prod([phi],C)==[phi] and prod([phi],M)==[phi] and prod([ell],C)==[ell])
    f=word(C,M,ell,e)
    n=0
    for W in product((0,1),repeat=8):
        req(prod([phi],wm(C,M,W),z)==[[1]])
        n+=1
    # The isolated-cell uniform source B^T has a strict gap above a word with g=1/5.
    for k,Bk in enumerate(powers(B,20)):
        v=prod([ell],Bk)[0]
        if min(v)>Q(21,100):
            print("shared-left source uniform lower bound at length",k,min(v),"single value",f({0}))
            break
    else:
        req(False)
    print("common stationary scalar checks",n)


def pairing_rank():
    C=[[Q(1,2),Q(1,4),0],[0,1,Q(1,4)],[0,0,Q(1,3)]]
    M=[[Q(1,2),-Q(1,4),0],[0,1,-Q(1,4)],[0,0,Q(1,3)]]
    z=[[0],[1],[0]]
    phi=[[0,1,0]]
    a=0
    for W in product((0,1),repeat=7):
        A=wm(C,M,W)
        req(prod(phi,A,z)==[[1]])
        req(prod(phi,A)[0][0]==0 and prod(A,z)[2][0]==0)
        a+=1
    req(prod(C,z)!=z and prod(phi,C)!=phi)
    b=mat_add(C,M,Q(1,2),Q(1,2))
    req(prod(b,z)==z and prod(phi,b)==phi)
    C1=[row[:] for row in C]
    C1[0][0]=1
    req(powers(C1,40)[-1][0][1]==10)
    C2=[row[:] for row in C]
    C2[2][2]=1
    req(powers(C2,40)[-1][1][2]==10)
    print("rank-one pairing and repeated-fixed Jordan controls",a)


if __name__=="__main__":
    explosive()
    shared_phi()
    pairing_rank()
