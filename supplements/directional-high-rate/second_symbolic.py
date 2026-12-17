"""Exact rational-diagonal generating function for contiguous second correction."""
from functools import lru_cache
import sympy as S

s=S.symbols('s'); x=(1-s*s)/4
C=2/(1+s); A=C-1; D=C*C
A1=(-C+C**2+C**3-1/s)/2
B1=2*(1-s)**2*(s+2)/(s*(1+s)**4)
Bedge=S.cancel(((C-1-x-2*x*x)/(x*x)-(C-1)-(D-1)/2)/(2-x*C))
ell=lambda f:S.cancel(-2*x*S.diff(f,s)/s)
profiles=[(),(1,),(2,),(1,1)]
P,Q,Z,T=S.symbols('P Q Z T')
U=dict(zip(profiles,(P,Q,Z,T)))

def intervals(g):
    r=len(g)+1
    return [(a,b,tuple(g[a:b-1])) for a in range(r) for b in range(a+1,r+1)]

def one_blocks(g):return [(a,b,A1 if not p else B1) for a,b,p in intervals(g) if p in ((),(1,))]

@lru_cache(None)
def F1(g):
    if g is None:return 0
    r=len(g)+1
    return S.cancel(sum(v*A**(r-(b-a)) for a,b,v in one_blocks(g)))

def with_coordinate_one(g,i):
    r=len(g)+1; f=0
    for a,b,v in one_blocks(g):
        if a<=i<b:
            f += (1 if b-a==1 else Bedge)*x*A**(r-(b-a))
        else:
            f += v*x*A**(r-(b-a)-1)
    return S.cancel(f)

def with_coordinate_length(g,i):
    r=len(g)+1;f=0
    for a,b,v in one_blocks(g):
        if a<=i<b:
            f += ell(v)*A**(r-(b-a))/(b-a)
        else:
            f += v*ell(A)*A**(r-(b-a)-1)
    return S.cancel(f)

def birth_first(g):
    r=len(g)+1
    out=(F1(g)-with_coordinate_one(g,0)+F1(g)-with_coordinate_one(g,r-1))/2
    for i,h in enumerate(g):
        if h==1:
            gp=g[:i]+g[i+1:]
            out+=with_coordinate_length(gp,i)-2*F1(gp)+with_coordinate_one(gp,i)
        else:
            gp=g[:i]+(h-1,)+g[i+1:]
            out+=(F1(gp)-with_coordinate_one(gp,i)+F1(gp)-with_coordinate_one(gp,i+1))/2
    return S.cancel(out/x)

def death_profiles(g):
    r=len(g)+1
    out=[g[:i]+(1,)+g[i:] for i in range(r)]
    out+=[g,g]  # shrink the leftmost or rightmost exterior endpoint
    for i,h in enumerate(g):
        out.extend([g[:i]+(h+1,)+g[i+1:]]*2)
    for i in range(r):
        if r==1: q=None
        elif i==0: q=g[1:]
        elif i==r-1: q=g[:-1]
        else: q=g[:i-1]+(g[i-1]+g[i]+1,)+g[i+1:]
        out.append(q)
    return out

@lru_cache(None)
def F2(g):
    if g is None:return 0
    r=len(g)+1;f=0
    for a,b,p in intervals(g):
        if p in U:f+=U[p]*A**(r-(b-a))
    B=one_blocks(g)
    for a,b,v in B:
        for c,d,w in B:
            if b<=c:f+=v*w*A**(r-(b-a)-(d-c))
    return S.cancel(f)

def equations():
    return [S.cancel((len(g)+1)*F2(g)-x*sum(F2(q) for q in death_profiles(g))
                     -birth_first(g)+ell(F1(g))) for g in profiles]

def solve():
    es=equations()
    matrix,right=S.linear_eq_to_matrix(es,[P,Q,Z,T])
    solution=dict(zip([P,Q,Z,T],matrix.inv().multiply(right, dotprodsimp=True)))
    solution={v:S.factor(f) for v,f in solution.items()}
    for e in es:assert S.cancel(e.subs(solution,simultaneous=True))==0
    assert S.cancel(matrix.det())!=0
    return solution

def expected_F2():
    # n^2 and n operators D_x; Catalan forward shifts, where each shift
    # removes lower-degree initial coefficients before dividing by x^j.
    shifts={j:S.cancel((C-sum(S.binomial(2*i,i)*x**i/(i+1) for i in range(j)))/x**j)
            for j in (2,3,4)}
    return S.cancel((ell(ell(C))-29*ell(C)-24*C)/8+shifts[2]-shifts[3]/2+shifts[4]/4)

if __name__=="__main__":
    sol=solve()
    for z in (P,Q,Z,T):print(z,sol[z])
    print('diff',S.factor(sol[P]-expected_F2()),flush=True)
