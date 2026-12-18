from fractions import Fraction as F
from random import Random
R=Random(927)
def determinant(A):
    A=[list(map(F,row)) for row in A]
    out=F(1);n=len(A)
    for k in range(n):
        j=next((j for j in range(k,n) if A[j][k]),None)
        if j is None:return F(0)
        if j!=k:A[j],A[k]=A[k],A[j];out=-out
        p=A[k][k];out*=p
        for i in range(k+1,n):
            r=A[i][k]/p
            for z in range(k+1,n):A[i][z]-=r*A[k][z]
            A[i][k]=0
    return out
N=0
for n in range(3,11):
    for _ in range(40):
        d=[F(R.randrange(1,9),R.randrange(1,9)) for i in range(n)]
        p=[[F(1) for j in range(n)] for i in range(n)]
        f=[[F(R.randrange(1,9),R.randrange(1,9)) for j in range(n)] for i in range(n)]
        for i in range(n):
            for j in range(i):
                p[i][j]=p[j][i]=F(R.randrange(1,9),R.randrange(9,16))
        K=[[d[j]*p[i][j]*f[i][j] if i!=j else sum(d[l]*p[i][l]*f[l][i] for l in range(n) if i!=l) for j in range(n)]for i in range(n)]
        L=[[d[i]*K[i][j] for j in range(n)] for i in range(n)]
        assert all(L[i][i]==sum(L[j][i] for j in range(n) if i!=j) for i in range(n))
        assert determinant(K)>0
        N+=1
print(N,'rational signed-loop invertibility and column-balance passes')
