"""Exact flux and odds audits on rational stationary rings and finite discrete kernels."""
from fractions import Fraction as F
from itertools import product

def kappa(rates,n):
    return sum(a*min(abs(d),n) for d,a in rates.items())

def test_seams():
    tests=0
    for n in range(1,61):
        for d in (*range(-71,-1),-1,*range(1,72)):
            from_out=sum(1 for x in range(n) if not 0<=x-d<n)
            assert from_out==min(n,abs(d))
            tests+=1
    print(f"{tests} exact oriented seam counts including jumps past entire intervals")

def stationary(M,rates,imm):
    N=1<<M
    mat=[[F(0)]*(N+1) for _ in range(N)]
    for i in range(N):
        for x in range(M):
            u=1<<x
            if i&u:
                j=i^u; a=F(1)
            else:
                j=i|u; a=imm+sum(t for d,t in rates.items() if i&(1<<((x-d)%M)))
            mat[j][i]+=a; mat[i][i]-=a
    mat[-1]=[F(1)]*(N+1)
    for k in range(N):
        j=next(j for j in range(k,N) if mat[j][k])
        mat[k],mat[j]=mat[j],mat[k]
        a=mat[k][k]; mat[k]=[v/a for v in mat[k]]
        for j in range(N):
            if j!=k and mat[j][k]:
                a=mat[j][k]; mat[j]=[u-a*v for u,v in zip(mat[j],mat[k])]
    return [row[-1] for row in mat]

def test_rings():
    tests=flux=0
    for M,rates,imm in [(5,{-1:F(2,3),1:F(3,2)},F(1,20)),
                        (6,{-2:F(5,3),1:F(3,2),3:F(1,5)},F(1,20)),
                        (6,{1:F(3,2),2:F(1,2)},F(1,40))]:
        v=stationary(M,rates,imm)
        assert sum(v)==1 and all(x>0 for x in v)
        for n,k in product(range(1,4),range(1,5)):
            N=2*n+k
            if N>M: continue
            D=(1<<N)-1; H=((1<<k)-1)<<n; B=D^H
            p=[sum(a for i,a in enumerate(v) if not i&B and (i&H).bit_count()==j) for j in range(k+1)]
            Lam=sum(rates.values())
            # Immigration is included explicitly as an additional possible
            # influx into the entire tested interval; modulo-M wrap can
            # only reduce the count compared to an interval in Z.
            c=max(1+Lam,kappa(rates,N)+imm*N)
            for j in range(1,k):
                assert (j+1)*p[j+1]<=(j*(1+Lam)+kappa(rates,N)+imm*N)*p[j]
                assert p[j+1]<=c*p[j]
                flux+=1
            odds=(kappa(rates,n+1)+imm*(n+1))/(n+1)
            assert p[1]<=k*odds*p[0]
            assert sum(p)<=p[0]*(1+k*odds*sum(c**j for j in range(k)))
            tests+=1
    print(f"{tests} exact finite-window ratios and {flux} count-flow inequalities (rings with immigration only as controls)")

if __name__=="__main__":
    test_seams()
    test_rings()
