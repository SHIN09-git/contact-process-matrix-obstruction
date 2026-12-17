"""Exact symbolic and separate finite coefficient/determinant controls."""
from fractions import Fraction as F
from itertools import combinations
import sympy as S
import symbolic as sy
from sparse import catalan as C,f,brute,selfcheck

def f1(n): return F(C(n+2)-(n+2)*C(n),2)

def f2(n): return F((n*n-29*n-24)*C(n)+8*C(n+2)-4*C(n+3)+2*C(n+4),8)

def det(A):
    a=[list(map(F,row)) for row in A]; d=F(1)
    for j in range(len(a)):
        i=next((i for i in range(j,len(a)) if a[i][j]),None)
        if i is None:return F(0)
        if i!=j: a[i],a[j]=a[j],a[i]; d=-d
        d*=a[j][j]
        for i in range(j+1,len(a)):
            c=a[i][j]/a[j][j]
            for k in range(j,len(a)):a[i][k]-=c*a[j][k]
    return d

def validate_symbolic():
    s=sy.s
    # Candidate solution obtained once by elimination. Exact substitution below
    # certifies the full solution faster than repeating a general matrix inversion.
    sol={
      sy.P:(1-s)*(37*s**6+166*s**5+231*s**4+116*s**3-45*s**2+6*s+1)/(16*s**3*(s+1)**5),
      sy.Q:(s-1)**2*(3*s**5+16*s**4+25*s**3+13*s**2-8*s-1)/(s**3*(s+1)**6),
      sy.Z:(s-1)**2*(s**3+8*s**2+19*s+16)/(s*(s+1)**6),
      sy.T:(1-s)**3*(s**5+10*s**4+37*s**3+60*s**2+40*s+4)/(s**3*(s+1)**7)
    }
    eq=sy.equations()
    for e in eq:assert S.cancel(e.subs(sol,simultaneous=True))==0
    M,_=S.linear_eq_to_matrix(eq,[sy.P,sy.Q,sy.Z,sy.T])
    # A single exact regular evaluation establishes that the determinant is
    # not the zero rational function, which is all the formal uniqueness needs.
    assert M.subs(s,S.Rational(2,3)).det()!=0
    assert S.cancel(sol[sy.P]-sy.expected_F2())==0
    print("4 exact rational identities, nonzero determinant at s=2/3, coefficient extraction identity")

def main():
    validate_symbolic()
    selfcheck()
    for n in range(31):
        assert f(tuple(range(n)),2)==f2(n)
        if n<=12:assert brute(tuple(range(n)),2)==f2(n)
    print("31 sparse contiguous second coefficients and 13 independent raw-recursion checks")
    for d in range(11):
        H=[[C(i+j) for j in range(d+1)] for i in range(d+1)]
        v=F(0)
        for j in range(d+1):
            M=[row.copy() for row in H]
            for i in range(d+1):M[i][j]=f2(i+j)
            v+=det(M)
        for j,k in combinations(range(d+1),2):
            M=[row.copy() for row in H]
            for i in range(d+1):
                M[i][j]=f1(i+j); M[i][k]=f1(i+k)
            v+=det(M)
        assert v==(F(d*d*(3-d)**2-d*d+5*d+4,8) if d else 0)
    print("11 exact second determinant coefficients by independent column replacements")

if __name__=="__main__":
    main()
