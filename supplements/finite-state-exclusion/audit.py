#!/usr/bin/env python3
"""Exact block-Hankel and phase-radius stress checks."""
from fractions import Fraction as F
from itertools import product

def zero(n,m=None):
    return [[F(0) for _ in range(n if m is None else m)] for _ in range(n)]
def eye(n):
    return [[F(i==j) for j in range(n)] for i in range(n)]
def mul(A,B):
    return [[sum((x*y for x,y in zip(row,col)),F(0))
             for col in zip(*B)] for row in A]
def add(A,B):
    return [[a+b for a,b in zip(x,y)] for x,y in zip(A,B)]
def scale(c,A):
    return [[c*x for x in a] for a in A]
def power(A,k):
    Z=eye(len(A))
    for _ in range(k):
        Z=mul(Z,A)
    return Z
def kron(A,B):
    return [[a*b for a in row for b in brow] for row in A for brow in B]
def words(k):
    return [W for n in range(k+1) for W in product((0,1),repeat=n)]
def evaluate(A,W):
    Z=eye(len(A[0]))
    for w in W:
        Z=mul(Z,A[w])
    return Z

# Six-dimensional, nonsimplicial proper peripheral cone with
# codimension three: two Lorentz cones, the same irrational phase
# rotation on both, and an independent primitive scalar memory.
# The rational rotation cos=3/5, sin=4/5 is not a root of unity.
H0=[[F(1),F(1,3)],[F(0),F(1,2)]]
H1=[[F(1,2),F(1,6)],[F(1,2),F(1)]]
H=(H0,H1); r=[[F(1)],[F(1)]]; ell=[[F(1,2),F(1,2)]]
T=[[F(1),F(0),F(0)],[F(0),F(3,5),F(-4,5)],[F(0),F(4,5),F(3,5)]]
Tinv=list(map(list,zip(*T)))
I=eye(3); A=tuple(kron(B,T) for B in H)
Q=kron(ell,I); E=kron(r,I)
W=words(4)
R={U:mul(mul(power(Tinv,len(U)),Q),evaluate(A,U)) for U in W}
B={V:mul(mul(evaluate(A,V),E),power(Tinv,len(V))) for V in W}
u=lambda W:mul(mul(ell,evaluate(H,W)),r)[0][0]
for U,V in product(W,repeat=2):
    assert mul(R[U],B[V])==scale(u(U+V),I)
assert u(())*u((0,0))-u((0,))*u((0,))!=0
print("non-simplicial block-Hankel identities",len(W)**2)

# Test that replacing the phase by 1 dominates all fixed rational
# complex rotate-weighted matrices after positive mixtures of unequal
# lengths. Work in a rational complex pair representation.
def cmul(a,b):
    return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cpow(a,n):
    z=(F(1),F(0))
    for _ in range(n):
        z=cmul(z,a)
    return z
def cmatrix_pow(A,B,n):
    X=eye(len(A)); Y=zero(len(A))
    for _ in range(n):
        X,Y=add(mul(X,A),scale(-1,mul(Y,B))),add(mul(X,B),mul(Y,A))
    return X,Y
checks=0
for phase,k in product(((F(3,5),F(4,5)),(F(-5,13),F(12,13)),(F(-1),F(0)),(F(0),F(1))),range(1,21)):
    P=zero(2); U=zero(2); V=zero(2)
    for j,w in enumerate(((),(0,),(1,0),(0,1,1),(1,1,0,1))):
        M=scale(F(1,k+j+1),evaluate(H,w))
        x,y=cpow(phase,len(w))
        P=add(P,M); U=add(U,scale(x,M)); V=add(V,scale(y,M))
    U,V=cmatrix_pow(U,V,k)
    P=power(P,k)
    assert all(a*a+b*b<=c*c for aa,bb,cc in zip(U,V,P) for a,b,c in zip(aa,bb,cc))
    checks+=1
print("unequal-length positive mixtures dominate phases",checks)

# Each positive node map reduces to the memory representation on
# the phase-one real line, linearly even for unequal word lengths.
z=[[F(1)],[F(0)],[F(0)]]
N=zero(6); P=zero(2)
for j,w in enumerate(W):
    N=add(N,scale(F(1,j+1),evaluate(A,w)))
    P=add(P,scale(F(1,j+1),evaluate(H,w)))
    assert mul(N,kron(eye(2),z))==mul(kron(eye(2),z),P)
print("phase-one linear intertwining for mixtures",len(W))
