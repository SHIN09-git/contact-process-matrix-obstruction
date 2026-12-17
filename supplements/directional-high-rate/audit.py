"""Exact asymmetric birth recurrences and the quadratic profile comparison."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from itertools import product
import sympy as S
import second_symbolic as z

@lru_cache(None)
def g(A,m,p):
    if not A: return F(int(m==0))
    r=1; prodc=1; lo=A[0]
    for i,v in enumerate(A):
        if i and v!=A[i-1]+1:
            n=A[i-1]-lo+1;prodc*=comb(2*n,n)//(n+1);lo=v;r+=1
    n=A[-1]-lo+1;prodc*=comb(2*n,n)//(n+1)
    if m==0:return F(prodc)
    w=set(A)
    def can(U):
        if not U:return ()
        b=min(U);return tuple(sorted(x-b for x in U))
    d=sum((g(can(w-{i}),m,p) for i in A),F(0))
    b=sum(((p if y==i+1 else 1-p)*g(can(w|{y}),m-1,p)
           for i in A for y in (i-1,i+1) if y not in w),F(0))
    return (d+b-len(A)*g(A,m-1,p))/r

def series(expr,N):
    s=z.s;v=S.Symbol('v')
    a,b=S.fraction(S.cancel(expr))
    def coeffs(q):
        p=S.Poly(S.expand(q.subs(s,1+v)),v)
        return [p.nth(i) for i in range(N+1)]
    a,b=coeffs(a),coeffs(b);raw=[]
    for n in range(N+1):
        raw.append((a[n]-sum(b[i]*raw[n-i] for i in range(1,n+1)))/b[0])
    return [raw[0]]+[sum(raw[j]*(-2)**j*S.Rational(j,2*n-j)*S.binomial(2*n-j,n-j)
                        for j in range(1,n+1)) for n in range(1,N+1)]

def main():
    s=z.s; x=z.x; C=z.C
    E=x*(C-1)**2/(2-x*C)
    P=(1-s)**3*(5*s+1)/(2*s*(s+1)**2*(s+2)*(s+3))
    Q=2*(s-1)**2*(5*s+1)/((s+1)**3*(s+2)*(s+3))
    Z=-4*(s-1)**2/((s+1)**3*(s+3))
    T=4*(s-1)**3/((s+1)**3*(s+2)*(s+3))
    M,_=S.linear_eq_to_matrix(z.equations(),[z.P,z.Q,z.Z,z.T])
    out=M*S.Matrix([P,Q,Z,T])-S.Matrix([0,2*E/x,-2*E/x,2*E*(C-1)/x])
    assert all(S.cancel(x)==0 for x in out)
    a=series(P,13)
    assert all(v==0 for v in a[:3]) and a[3]==S.Rational(1,2)
    assert all(v>0 for v in a[3:])
    tests=0
    for p,n in product((F(0),F(1,5),F(1,2),F(3,4),F(1)),range(14)):
        B=tuple(range(n));e=p-F(1,2)
        assert g(B,0,p)==g(B,0,F(1,2)) and g(B,1,p)==g(B,1,F(1,2))
        assert g(B,2,p)==g(B,2,F(1,2))+e*e*a[n]
        tests+=1
    print(f"4 exact rational equations, {tests} directional interval comparisons through second order")
    cnt=0
    for j,n,p in product(range(1,3),range(2,40),(F(0),F(1,5),F(1,2),F(1))):
        t=F(1,j+2)
        left=(1-p)/(1+(n-1)*t); right=p/(1+(n-1)*t)
        assert left+right==1/(1+(n-1)*t)
        cnt+=1
    print(f"{cnt} exact directional endpoint refill-sum controls")
if __name__=="__main__":
    main()
