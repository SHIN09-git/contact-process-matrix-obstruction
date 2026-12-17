"""Replay exact slice and third-order equations, independently spot-check coefficients."""
from pathlib import Path
from fractions import Fraction as FF
from functools import lru_cache
import sympy as S
import third_symbolic as sy
from sparse import f,brute,canon

@lru_cache(None)
def kcoef(R,m):
    if not R:return int(m==0)
    A=canon(tuple(x for r in R for x in r))
    a=brute(A,m)
    for j in range(1,len(R)):
        for i in range(m+1):
            a-=kcoef(R[:j],i)*brute(canon(tuple(x for r in R[j:] for x in r)),m-i)
    return a

def compositions(n,r):
    if r==1:
        if n>=1:yield (n,)
        return
    for k in range(1,n-r+2):
        for t in compositions(n-k,r-1):yield (k,)+t

def shape(g,lens):
    t=0;R=[]
    for j,v in enumerate(lens):
        R.append(tuple(range(t,t+v)));t+=v+(g[j] if j<len(g) else 0)
    return tuple(R)

def series(expr,N):
    s=sy.s;v=S.Symbol('v')
    a,b=S.fraction(S.cancel(expr))
    def coeffs(q):
        p=S.Poly(S.expand(q.subs(s,1+v)),v)
        return [p.nth(i) for i in range(N+1)]
    a,b=coeffs(a),coeffs(b); raw=[]
    for n in range(N+1):
        raw.append(S.cancel((a[n]-sum(b[i]*raw[n-i] for i in range(1,n+1)))/b[0]))
    # Lagrange inversion for v=s-1=-2x C(x).
    out=[raw[0]]
    for n in range(1,N+1):
        out.append(sum(raw[j]*(-2)**j*S.Rational(j,2*n-j)*S.binomial(2*n-j,n-j)
                       for j in range(1,n+1)))
    return out

def verify(rows,sol):
    for e in rows:
        assert S.cancel(e.subs(sol,simultaneous=True))==0
    M,_=S.linear_eq_to_matrix(rows,list(sol))
    assert M.subs(sy.s,S.Rational(2,3)).det()!=0

def main():
    sol={}
    for line in Path('rational-solutions.txt').read_text().splitlines():
        k,formula=line.split(' ',1);sol[S.Symbol(k)]=S.sympify(formula)
    SL={k:sol[k] for k in (sy.qe,sy.ze,sy.te,sy.tm)}
    verify(sy.slice_system(),SL)
    U={k:sol[k] for k in sy.U3vars};verify(sy.system3(SL),U)
    s=sy.s; p=U[sy.U3vars[0]]
    expect=(-1/(64*s**5)+1/(2*s**3)-1419/(64*s)+21/(4*(s+1))+69/(2*(s+1)**2)
            +18/(s+1)**3+40/(s+1)**4+28/(s+1)**5+8/(s+1)**6+16/(s+1)**7
            +243/(16*(s+2))-4/(s+3)+8/(s+3)**2)
    assert S.cancel(p-expect)==0 and S.limit((s+2)*p,s,-2)==S.Rational(243,16)
    print("4 slice identities, 7 third-order profile identities, 2 nonsingular evaluations, exact pole")
    N=13;a=series(p,N)
    for n in range(N+1):
        assert a[n]==f(tuple(range(n)),3)
        if n<=10:assert a[n]==brute(tuple(range(n)),3)
    cons=0
    for g,i,k in [((1,),0,sy.qe),((2,),0,sy.ze),((1,1),0,sy.te),((1,1),1,sy.tm)]:
        for n,v in enumerate(series(SL[k],8)):
            ref=sum((kcoef(shape(g,l),2) for l in compositions(n,len(g)+1) if l[i]==1),FF(0))
            assert v==ref,(g,i,n,v,ref);cons+=1
    print(f"{N+1} exact contiguous coefficients, 11 raw controls, {cons} exact raw-partition slice coefficients")

if __name__=="__main__":
    main()
