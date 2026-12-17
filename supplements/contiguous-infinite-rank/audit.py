"""Exact controls for the separate sequence implications, not a contact-process simulation."""
from fractions import Fraction as F
from math import comb

def determinant(M):
    A=[list(r) for r in M]; d=F(1)
    for j in range(len(A)):
        k=next((i for i in range(j,len(A)) if A[i][j]), None)
        if k is None:
            return F(0)
        if k!=j:
            A[k],A[j]=A[j],A[k]
            d=-d
        d*=A[j][j]
        for i in range(j+1,len(A)):
            c=A[i][j]/A[j][j]
            for h in range(j,len(A)):
                A[i][h]-=c*A[j][h]
    return d

def hankel(a,j,k,n):
    return determinant([[a(j*(x+y)+k) for y in range(n)] for x in range(n)])

def main():
    r=F(3,5)
    a=lambda n:r**n/F(n+1)
    b=lambda n:r**n*(1+r**n)/2
    for n in range(1,60):
        assert a(n)**2 < a(n-1)*a(n+1)
        assert b(n)**2 < b(n-1)*b(n+1)
    # The rational two-mode control is strictly log-convex but has positive
    # normalized prefactor: for a large fixed gap its ratio is < 1.
    for k in range(3,20,2):
        assert 2*r**k<1
        for n in range(5,20):
            assert b(2*n+k)/b(n)**2<1
    print("135 exact rational-control failures of the two-flank necessary ratio")
    # A vanishing-prefactor test sequence passes the same fixed-gap ratio
    # eventually; here the threshold can be bounded without a numerical limit.
    for k in range(3,24,2):
        n=4*((r**k).denominator+(r**k).numerator-1)//(r**k).numerator+k+4
        # cancel the common geometric powers before evaluating
        assert r**k*F((n+1)**2,2*n+k+1)>1
    print("11 exact fixed-gap tests with a vanishing prefactor")
    for j in range(1,5):
        for k in range(3):
            for n in range(1,8):
                assert hankel(a,j,k,n)>0
            assert hankel(b,j,k,2)>0 and hankel(b,j,k,3)==0
    print("84 exact full-rank Hilbert-type minors and 24 two-mode decimation controls")

if __name__=="__main__":
    main()
