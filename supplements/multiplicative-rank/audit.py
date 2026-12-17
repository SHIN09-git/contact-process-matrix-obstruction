"""Exact periodic-pole and truncated-rank toy controls."""
from fractions import Fraction as F

def rank(A):
    A=[list(row) for row in A]; r=0
    for j in range(len(A[0])):
        p=next((i for i in range(r,len(A)) if A[i][j]),None)
        if p is None: continue
        A[r],A[p]=A[p],A[r]
        a=A[r][j]; A[r]=[x/a for x in A[r]]
        for k in range(r+1,len(A)):
            a=A[k][j]
            if a: A[k]=[x-a*y for x,y in zip(A[k],A[r])]
        r+=1
    return r

def main():
    # A positive monotone rational sequence with alternating normalized
    # leading coefficients and degree one; and an exact nonrational model
    # with the same exponential rate and vanishing normalized factor.
    r=F(1,5); b=lambda n:(n+1)*(1+F((-1)**n,5))*r**n/F(6,5)
    a=lambda n:r**n/F(n+1)
    for n in range(50):
        assert b(n)>=b(n+1)>0
        assert F(2,3)<=(b(n)/(n+1))/r**n<=1
        assert b(n)/a(n)>=(n+1)**2*F(2,3)
    assert rank([[b(i+j) for j in range(10)] for i in range(10)])==4
    assert rank([[a(i+j) for j in range(10)] for i in range(10)])==10
    # Finite-support tails have arbitrarily small absolute error but zero
    # relative lower factor beyond their support.
    for n in range(1,20):
        z=[a(i) for i in range(n+1)]+[F(0)]*(n+2)
        assert rank([[z[i+j] for j in range(n+2)] for i in range(n+2)])==n+1
        assert z[n+1]==0<a(n+1)
    print("50 exact alternating-pole and 19 finite-support controls")
if __name__=="__main__":
    main()
