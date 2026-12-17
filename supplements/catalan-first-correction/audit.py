"""Exact cross-checks for the coefficient, shape decomposition and determinant trace."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb

@lru_cache(None)
def cat(n):
    return comb(2*n,n)//(n+1)

def runs(A):
    if not A: return []
    out=[[A[0]]]
    for i in A[1:]:
        if i==out[-1][-1]+1:
            out[-1].append(i)
        else:
            out.append([i])
    return out

def canonical(A):
    if not A: return ()
    j=min(A)
    return tuple(sorted(i-j for i in A))

@lru_cache(None)
def f0(A):
    ans=1
    for r in runs(A): ans*=cat(len(r))
    return ans

@lru_cache(None)
def direct(A):
    if not A: return F(0)
    aa=set(A); birth=0
    for x in A:
        for y in (x-1,x+1):
            if y not in aa:
                birth+=f0(canonical(aa|{y}))
    return (sum(direct(canonical(aa-{x})) for x in A)+F(birth,2)-len(A)*f0(A))/len(runs(A))

@lru_cache(None)
def v(a,b):
    if not a or not b: return F(0)
    src=F(cat(a+b+1),cat(a)*cat(b))-F(cat(a+1),2*cat(a))-F(cat(b+1),2*cat(b))
    return (src+sum(F(cat(i-1)*cat(a-i),cat(a))*v(a-i,b) for i in range(1,a+1))+
                sum(F(cat(j-1)*cat(b-j),cat(b))*v(a,j-1) for j in range(1,b+1)))/2

@lru_cache(None)
def u(n):
    if not n: return F(0)
    return F(cat(n+1),cat(n))-n+sum(F(cat(i-1)*cat(n-i),cat(n))*
            (u(i-1)+u(n-i)+v(i-1,n-i)) for i in range(1,n+1))

def det(A):
    A=[list(map(F,row)) for row in A]; d=F(1)
    for j in range(len(A)):
        i=next((i for i in range(j,len(A)) if A[i][j]),None)
        if i is None: return F(0)
        if j!=i: A[i],A[j]=A[j],A[i]; d=-d
        d*=A[j][j]
        for i in range(j+1,len(A)):
            s=A[i][j]/A[j][j]
            for h in range(j,len(A)): A[i][h]-=s*A[j][h]
    return d

def first(n):
    return F(cat(n+2)-(n+2)*cat(n),2)

def main():
    count=0
    for n in range(1,11):
        for m in range(1<<max(0,n-2)):
            A=tuple(sorted({0,n-1}|{x for x in range(1,n-1) if (m>>(x-1))&1}))
            R=runs(A)
            f=f0(A)*(sum(u(len(l)) for l in R) +
                     sum(v(len(l),len(r)) for l,r in zip(R,R[1:]) if r[0]==l[-1]+2))
            assert f==direct(A),(A,f,direct(A))
            count+=1
    print(f"{count} exact finite-shape recursion/decomposition comparisons")
    for n in range(60):
        assert u(n)*cat(n)==first(n)
    for n in range(13):
        assert direct(tuple(range(n)))==first(n)
    print("60 closed contiguous coefficients; 13 raw deletion/birth cross-checks")
    for d in range(13):
        H=[[cat(i+j) for j in range(d+1)] for i in range(d+1)]
        assert det(H)==1
        t=F(0)
        for j in range(d+1):
            G=[row.copy() for row in H]
            for i in range(d+1): G[i][j]=first(i+j)
            t+=det(G)
        assert t==F(d*(3-d),2)
    print("13 exact determinant variations by independent column replacements")

if __name__=="__main__":
    main()
