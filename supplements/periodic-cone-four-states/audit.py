#!/usr/bin/env python3
"""Exact checks of the phase and Jordan arithmetic, not exhaustive cone proofs."""
from fractions import Fraction as F
from itertools import combinations, product

def eye(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]

def mat(m,n):
    return [[F(0) for _ in range(n)] for _ in range(m)]

def add(A,B):
    return [[x+y for x,y in zip(a,b)] for a,b in zip(A,B)]

def scale(a,A):
    return [[a*x for x in row] for row in A]

def mul(A,B):
    return [[sum((a*b for a,b in zip(row,col)),F(0))
             for col in zip(*B)] for row in A]

def power(A,n):
    P=eye(len(A))
    for _ in range(n):
        P=mul(P,A)
    return P

def char(A):
    """Descending coefficients via Faddeev–LeVerrier."""
    R=eye(len(A)); P=[F(1)]
    for k in range(1,len(A)+1):
        R=mul(A,R)
        c=-sum(R[i][i] for i in range(len(R)))/k
        P.append(c); R=add(R,scale(c,eye(len(A))))
    return P

def det(A):
    return (-1)**len(A)*char(A)[-1]

# In the square cone each ray contributes to one indecomposable component:
# three independent generators and the fourth with all coefficients nonzero.
E=[(1,a,b) for a,b in product((-1,1),repeat=2)]
for rays in combinations(E,3):
    assert det([[F(x) for x in ray] for ray in rays])!=0
print("nonexceptional square-ray triples",4)

# Full automorphism case: three square-cone summands, arbitrary scalar
# positive weights times rational quarter-turn/flections. Reachability
# from a fixed boundary is confined to the three component lines.
Q=[[F(1),F(0),F(0)],[F(0),F(0),F(-1)],[F(0),F(1),F(0)]]
w=[F(3,2),F(1,2),F(4,3)]
C=mat(9,9); M=mat(9,9)
r=[[F(1)],[F(1,3)],[F(1,5)]]
rs=[r,scale(w[0],mul(Q,r)),scale(w[1]*w[0],mul(Q,mul(Q,r)))]
ci=[F(1,4),F(2),F(3,5)]
for i in range(3):
    j=(i+1)%3
    R=Q if i<2 else power(Q,2)
    assert scale(w[i],mul(R,rs[i]))==rs[j]
    for a,b in product(range(3),repeat=2):
        C[3*j+a][3*i+b]=w[i]*R[a][b]
        M[3*j+a][3*i+b]=ci[i]*w[i]*R[a][b]
B=mat(9,3)
for i,a in product(range(3),repeat=2):
    B[3*i+a][i]=rs[i][a][0]
assert mul(power(C,3),B)==B
count=0
for n in range(8):
    for W in product((0,1),repeat=n):
        for i in range(3):
            x=F(1)
            for j,a in enumerate(W):
                if a: x*=ci[(i+j)%3]
            V=[[B[k][i]] for k in range(9)]
            for a in W:
                V=mul((C,M)[a],V)
            assert V==[[x*B[k][(i+n)%3]] for k in range(9)]
            count+=1
print("reachable phase-line word evaluations",count)

# An exact cone-order source/target comparison in a family of cyclic
# orthants, with rectangular transitions, including rank-changing blocks.
count=0; eigen_count=0
for sizes in [(2,2),(1,3),(2,1,1),(2,2,2),(2,3,2,1),(1,1,1,1,1)]:
    q=len(sizes); n=sum(sizes); off=[sum(sizes[:i]) for i in range(q)]
    C=mat(n,n); M=mat(n,n)
    for i,k in enumerate(sizes):
        j=(i+1)%q; l=sizes[j]
        for a,b in product(range(l),range(k)):
            x=F(1,l)
            if k==l and k>1:
                x=F(1,3)*F(a==b)+F(2,3)*x
            C[off[j]+a][off[i]+b]=x
            M[off[j]+a][off[i]+b]=(F(1,5)+F(i+1,30*q))*x
    P=char(C)
    assert all(x==0 or k%q==0 for k,x in enumerate(P))
    eigen_count+=1
    r=[[F(1,q*k)] for k in sizes for _ in range(k)]
    assert mul(C,r)==r
    S=add(C,M); R=power(scale(F(1,2),S),q)
    # The floor R_i r_i times the all-ones row follows from its smallest
    # column coefficient divided by r_i.
    B=mat(n,n); Rr=mul(R,r)
    for k,l in zip(sizes,off):
        sub=range(l,l+k)
        eta=min(R[a][b]/r[a][0] for a in sub for b in sub)
        assert eta>0
        for a,b in product(sub,repeat=2):
            B[a][b]=eta*Rr[a][0]
    target=power(M,6*q)
    assert all(2*t<=b for tt,bb in zip(target,B) for t,b in zip(tt,bb))
    for j in range(4,24):
        source=mul(mul(R,power(C,q*j)),R)
        assert all(a>=b for aa,bb in zip(source,B) for a,b in zip(aa,bb))
        assert 6*q<=2*q+q*j
        count+=1
print("fixed lower floor in cyclic source mixtures",count)
print("cyclic characteristic polynomial support checks",eigen_count)

# The only unresolved t, t, -t, 1 spectrum in the Jordan split is not
# cyclic for any q=2 or q=3; explicit coefficient check at three t.
for t in (F(7,6),F(5,4),F(23,7)):
    A=mat(4,4)
    for k,x in enumerate((F(1),t,t,-t)):
        A[k][k]=x
    P=char(A)
    for q in (2,3):
        assert any(a and k%q for k,a in enumerate(P))
print("forbidden expanding cyclic-spectrum checks",6)
