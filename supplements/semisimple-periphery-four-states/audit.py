#!/usr/bin/env python3
"""Exact phase-grid, visible-fiber, and automorphism-terminal checks."""
from fractions import Fraction as F
from itertools import product

def mat(n):
    return [[F(0)]*n for _ in range(n)]
def eye(n):
    return [[F(a==b) for b in range(n)] for a in range(n)]
def mul(A,B):
    return [[sum((x*y for x,y in zip(row,col)),F(0))
             for col in zip(*B)] for row in A]
def add(A,B):
    return [[x+y for x,y in zip(a,b)] for a,b in zip(A,B)]
def scale(c,A):
    return [[c*x for x in a] for a in A]
def power(A,n):
    Z=eye(len(A))
    for _ in range(n):
        Z=mul(Z,A)
    return Z

# Shifted averages telescope even on a rotation that need not have a
# finite period. Fixed parity modes depend on the chosen block grid.
D=mat(4)
D[0][0]=1; D[1][1]=-1
D[2][2]=D[3][3]=F(3,5)
D[2][3]=-F(4,5); D[3][2]=F(4,5)
count=0
for q,N,h in product((1,2,3,4),(6,11,17),(0,1,-1,4,-5)):
    G=mat(4)
    for k in range(N,2*N):
        G=add(G,power(D,q*(k+h)))
    AN=scale(F(1,N),G)
    Q=power(D,q)
    assert mul(add(eye(4),scale(-1,Q)),G)==add(power(D,q*(N+h)),scale(-1,power(D,q*(2*N+h))))
    assert AN[0][0]==1
    if q%2==0:
        assert AN[1][1]==1
    else:
        assert abs(AN[1][1])<=F(1,N)
    count+=1
print("shifted phase-grid telescoping and parity checks",count)

# Overlapping fiber spans in K={(a,b,z):a,b>=0,-b<=z<=a}.
# Preserve the fibers without requiring that their spanning planes
# split the ambient space. Test all four generating rays.
rays=[[F(1)],[F(0)],[F(0)]],[[F(1)],[F(0)],[F(1)]],[[F(0)],[F(1)],[F(0)]],[[F(0)],[F(1)],[F(-1)]]
z=[[F(1)],[F(1)],[F(0)]]
count=0
for u,v,w in product((F(1,3),F(2,3),F(4,3)),(F(1,4),F(3,4),F(5,4)),(F(-1,8),F(0),F(1,8))):
    x=u/2; y=-v/2
    Y=[[u,F(0),F(0)],[F(0),v,F(0)],[x,y,w]]
    for X in rays:
        a,b,c=[t[0] for t in mul(Y,X)]
        assert a>=0 and b>=0 and -b<=c<=a
    f1=max(abs(u),abs(w)); f2=max(abs(v),abs(w))
    assert max(abs(u),abs(v),abs(w))==max(f1,f2)
    assert mul(Y,z)==[[u],[v],[x+y]]
    count+=1
print("spectral maximum checks on overlapping cone fibers",count)

# A full-automorphism terminal consisting of two Lorentz cones,
# with rational, nontrivially rotating vacancy, verified phasewise.
Q=[[F(1),F(0),F(0)],[F(0),F(3,5),F(-4,5)],[F(0),F(4,5),F(3,5)]]
D=mat(6); Di=mat(6); A=mat(6)
ci=[F(2),F(1,2)]; mi=[F(2,5),F(3,7)]
for i in range(2):
    j=1-i
    for x,y in product(range(3),repeat=2):
        D[3*j+x][3*i+y]=ci[i]*Q[x][y]
        A[3*j+x][3*i+y]=mi[i]*D[3*j+x][3*i+y]
        Di[3*i+x][3*j+y]=Q[y][x]/ci[i]
assert mul(D,Di)==mul(Di,D)==eye(6)
count=0
for n in range(8):
    for W in product((0,1),repeat=n):
        N=eye(6)
        for a in W:
            N=mul((D,A)[a],N)
        R=mul(power(Di,n),N)
        for i in range(2):
            p=F(1)
            for j,a in enumerate(W):
                if a:
                    p*=mi[(i+j)%2]
            for x in range(3):
                assert R[3*i+x]==[p*F(k==3*i+x) for k in range(6)]
        count+=1
print("inverse-vacancy terminal phase-scalar checks",count)
