from fractions import Fraction as F
from itertools import product
def mul(a,b):
    z=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):z[i+j]+=x*y
    return z
def rank(A):
    A=[row[:] for row in A];r=0
    for j in range(len(A[0])):
        p=next((i for i in range(r,len(A)) if A[i][j]),None)
        if p is None:continue
        A[r],A[p]=A[p],A[r];d=A[r][j]
        for i in range(r+1,len(A)):
            s=A[i][j]/d
            A[i]=[x-s*y for x,y in zip(A[i],A[r])]
        r+=1
        if r==len(A):break
    return r
N=M=0
for d,e in [(F(1),F(2)),(F(5,7),F(3,8)),(F(1,10),F(11))]:
    for k in range(1,13):
        A=[]
        for i in range(k+1):
            row=[F(1)]
            for z in [d]*i+[e]*(k-i):row=mul(row,[F(1),z])
            A.append(row)
        assert rank(A)==k+1
        N+=1
    for i,j in product(range(1,10),repeat=2):
        assert rank([[F(i),F(j)],[d*i,e*j]])==2
        M+=1
print(N,'exact composition-signature ranks;',M,'two-class elimination controls')
