from fractions import Fraction as F
from itertools import product
# Exact powers verify the block-exponential time-shift identity
# coefficientwise for an example with both pending and ordinary stages.
def mul(A,B):return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def add(A,B):return [[x+y for x,y in zip(a,b)] for a,b in zip(A,B)]
def scale(a,A):return [[a*x for x in r] for r in A]
def coeff_exp(Q,c,K):
    n=len(Q);P=[[F(i==j) for j in range(n)] for i in range(n)]
    z=[P]
    for j in range(1,K+1):P=scale(F(c)/j,mul(P,Q));z.append(P)
    return z
def times(A,B,K):
    C=[]
    for n in range(K+1):
        v=mul(A[0],B[n])
        for j in range(1,n+1):v=add(v,mul(A[j],B[n-j]))
        C.append(v)
    return C
def maps(M,K):
    return [M]+[scale(0,M) for _ in range(K)]
def prefix(e,p):
    return [scale(e[i][0][0],[[F(1)]]) for i in range(p+1)]

# Two labels, order remove 0 then 1, with asymmetric rates.
# Stage0 full: only diagonal. Stage1 active set {1},{0,1}.
# Stage2 all subsets with ordinary transitions (empty absorbing).
K=9;n=0
for rho0,rho1,lam01,lam10 in product((F(1),F(2)),repeat=4):
    R=rho0+rho1
    Q1=[[-rho1-lam10,lam10],[rho0,-R]]
    # order empty, {0}, {1}, {0,1}
    Q2=[[0,0,0,0],[rho0,-rho0-lam01,0,lam01],[rho1,0,-rho1-lam10,lam10],[0,rho1,rho0,-R]]
    D01=[[F(1),0]]
    D12=[[F(1),0,0,0],[0,F(1),0,0]]
    a,b,c=F(1,5),F(1,3),F(7,15)
    for r in (F(1,4),F(2,3),F(1)):
        def num(pre,bb,cc):
            p=times(coeff_exp([[-R]],pre,K),maps(D01,K),K)
            p=times(p,coeff_exp(Q1,bb,K),K)
            p=times(p,maps(D12,K),K)
            p=times(p,coeff_exp(Q2,cc,K),K)
            return [[[z[0][0]]] for z in p]
        virtual=num(r*a,r*b,r*c)
        shifted=num(1-r+r*a,r*b,r*c)
        wait=coeff_exp([[-R]],1-r,K)
        assert shifted==times(wait,virtual,K)
        assert num(1-r,0,r)==wait  # all first events at the virtual start
        n+=1
print(n,"exact two-label cap contractions through order nine")
