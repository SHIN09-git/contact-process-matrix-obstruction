#!/usr/bin/env python3
"""Exact checks for order, hidden-face, and conditional-mean calculations."""
from fractions import Fraction as F
from itertools import product
from random import Random

R=Random(20261218)
def eye(n):
    return [[F(i==j) for j in range(n)] for i in range(n)]
def mul(A,B):
    return [[sum((a*b for a,b in zip(row,col)),F(0))
             for col in zip(*B)] for row in A]
def scale(k,A):
    return [[k*a for a in r] for r in A]
def add(A,B):
    return [[x+y for x,y in zip(a,b)] for a,b in zip(A,B)]
def power(A,k):
    Z=eye(len(A))
    for _ in range(k):
        Z=mul(Z,A)
    return Z

# The d coefficient is sharp on positive diagonal matrices.
for d in range(2,13):
    A=[[F(i==j) for j in range(d)] for i in range(d)]
    assert sum((max(a) for a in A),F(0))/d==d*max(sum(col)/d for col in zip(*A))
print("sharp dimension factors",11)

# Positive congruence on the 2x2 PSD cone. The intermediate signed y
# direction is not seen by the face z=0 or the pointed quotient z.
def L(a,b,c):
    return [[a*a,2*a*b,b*b],[F(0),a*c,b*c],[F(0),F(0),c*c]]
def sample():
    return L(*[F(R.randint(-7,7),R.randint(1,9)) for _ in range(3)])
def blend(A,p):
    Z=[[F(0)]*len(A[0]) for _ in A[0]]
    for H,z in zip(A,p):
        Z=add(Z,scale(z,H))
    return Z
for k in range(240):
    n=3+R.randrange(5)
    p=[R.randint(1,9) for _ in range(n)]
    p=[F(x,sum(p)) for x in p]
    A=[mul(sample(),sample()) for _ in range(n)]
    Z=blend(A,p)
    assert Z[1][1]**2<=Z[0][0]*Z[2][2]
    assert max(abs(Z[j][j]) for j in range(3))==max(Z[0][0],Z[2][2])
    assert sum(q*max(A[j][0][0],A[j][2][2]) for j,q in enumerate(p))<=2*max(Z[0][0],Z[2][2])
print("PSD hidden-line quotients and mean bounds",240)

# Simultaneous source comparisons for independent primitive blocks
# with fixed-space rank two, computed with exact rationals.
checks=0
for d in (3,4,5,6,7):
    C=[[F(0)]*d for _ in range(d)]
    for ids in (range(1),range(1,d)):
        m=len(ids)
        for a,b in product(ids,repeat=2):
            C[a][b]=F(2,3*m)+F(a==b,3)
    M=[[F(1,9*d) for _ in range(d)] for _ in range(d)]
    S=scale(F(1,2),add(C,M))
    # A normalized all-ones column is fixed, and the smallest S column
    # coefficient yields the strict R r v floor used in the proof.
    r=[[F(1,d)] for _ in range(d)]
    assert mul(C,r)==r
    B=[[min(x for row in S for x in row)*sum(S[i]) for _ in range(d)] for i in range(d)]
    T=power(M,8)
    assert all(2*t<=b for tt,bb in zip(T,B) for t,b in zip(tt,bb))
    for j in range(6,32):
        A=mul(mul(S,power(C,j)),S)
        assert all(a>=b for aa,bb in zip(A,B) for a,b in zip(aa,bb))
        assert len(T)==d and 8<=2+j
        checks+=1
print("uniform source floors above a common small target",checks)

# Check the independent flag generating factor by exact binomial sums.
from math import comb
k=64; bp=F(1,19); alpha=F(1,2)
for k in range(65):
    Z=sum(F(comb(k,j))*(1-bp)**(k-j)*bp**j*alpha**(-j)
          for j in range(k+1))
    assert Z==(1+bp*(1/alpha-1))**k
print("isolated-cell binomial moment checks",65)
