#!/usr/bin/env python3
"""Exact checks of leading Jordan gaps, hidden blocks, seams and flags."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial

def zero(n):
    return [[F(0) for _ in range(n)] for _ in range(n)]
def eye(n):
    return [[F(i==j) for j in range(n)] for i in range(n)]
def mul(A,B):
    return [[sum((a*b for a,b in zip(row,col)),F(0))
             for col in zip(*B)] for row in A]
def add(A,B):
    return [[a+b for a,b in zip(x,y)] for x,y in zip(A,B)]
def scale(k,A):
    return [[k*a for a in row] for row in A]
def power(A,n):
    B=eye(len(A))
    while n:
        if n&1:
            B=mul(B,A)
        n//=2
        A=mul(A,A)
    return B
def trace(A):
    return sum(A[i][i] for i in range(len(A)))

# Positive 4x4 cyclic vacancy with tied +1 and -1 length-two Jordan
# chains. Even gap products preserve the parity blocks; odd-sampled
# moduli average both leading forms, with the expected invariance.
D=[[F(0),F(0),F(1),F(0)],
   [F(0),F(0),F(0),F(1)],
   [F(1),F(1),F(0),F(0)],
   [F(0),F(1),F(0),F(0)]]
L2=zero(4); L2[0][1]=L2[2][3]=F(1,2)
L1=scale(F(1,2),add(L2,mul(D,L2)))
checks=0
for q,N in product((1,2,3,4,5,6),(8,13,22,51)):
    L=L1 if q%2 else L2
    assert mul(L,L)==zero(4)
    assert mul(power(D,q),L)==mul(L,power(D,q))==L
    jn=zero(4)
    for j in range(N,2*N):
        jn=add(jn,scale(F(1,N*q*j),power(D,q*j)))
    assert max(abs(x-y) for a,b in zip(jn,L) for x,y in zip(a,b))<=F(2,N)
    # A return from the first leading ray into its generalized companion
    # has positive trace after the gap compression, even though L^2=0.
    M=zero(4); M[1][0]=F(1)
    assert trace(mul(L,M))>0
    checks+=1
print("tied Jordan-gap phase averages and nonempty trace",checks)

# 2x2 PSD congruence creates a hidden quadratic full-space vacancy
# coefficient with fixed, bounded visible diagonal leaves.
C=[[F(1),F(2),F(1)],[F(0),F(1),F(1)],[F(0),F(0),F(1)]]
M=[[F(1,4),F(-1,3),F(1,9)],[F(0),F(1,6),F(-1,9)],[F(0),F(0),F(1,9)]]
checks=0
for N in (2,5,13,30):
    J=zero(3)
    for j in range(N,2*N):
        J=add(J,scale(F(1,N),power(C,j)))
    assert J[0][2]>=N*N
    for n in range(1,6):
        for W in product((0,1),repeat=n):
            P=eye(3)
            for a in W:
                P=mul(P,(C,M)[a])
            B=mul(J,P)
            assert max(abs(B[i][i]) for i in range(3))==F(1,4)**sum(W)
            checks+=1
print("unbounded full-space gaps with stable visible spectra",checks)

# Reflecting two-site contact generator, row convention; unit recovery
# and rational per-edge birth rate. Closing a two-cell seam gives a
# Kronecker sum for the internal generator. Check exponential
# coefficients exactly, independently from any trajectory simulation.
G=zero(4)
for state in range(4):
    for j in range(2):
        if (state>>j)&1:
            nxt=state^(1<<j); rate=F(1)
        elif (state>>(1-j))&1:
            nxt=state^(1<<j); rate=F(7,5)
        else:
            continue
        G[state][nxt]+=rate; G[state][state]-=rate
def kron(A,B):
    return [[a*b for a in row for b in brow] for row in A for brow in B]
S=add(kron(G,eye(4)),kron(eye(4),G))
for k in range(8):
    C0=zero(16)
    for a in range(k+1):
        b=k-a
        C0=add(C0,scale(F(1,factorial(a)*factorial(b)),kron(power(G,a),power(G,b))))
    assert C0==scale(F(1,factorial(k)),power(S,k))
print("independent reflecting seam-series coefficients",8)

# At least one flag is required because the leading nilpotent gives
# zero spectral radius at the empty word.
for n in range(51):
    p=F(2,17); alpha=F(1,3)
    a=sum((F(comb(n,s))*p**s*(1-p)**(n-s)*alpha**(-s)
           for s in range(1,n+1)),F(0))
    assert a==(1+p*(1/alpha-1))**n-(1-p)**n
print("zero-flag-discard moments",51)
