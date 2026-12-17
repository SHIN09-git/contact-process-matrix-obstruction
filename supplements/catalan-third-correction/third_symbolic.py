"""Rational profile identities through third order; exact all lengths."""
from itertools import combinations
from functools import lru_cache
import sympy as S
from second_symbolic import s,x,C,A as A0,A1,B1,Bedge,ell,death_profiles,expected_F2
P,Q,Z,T=(
(1-s)*(37*s**6+166*s**5+231*s**4+116*s**3-45*s**2+6*s+1)/(16*s**3*(1+s)**5),
(s-1)**2*(3*s**5+16*s**4+25*s**3+13*s**2-8*s-1)/(s**3*(1+s)**6),
(s-1)**2*(s**3+8*s**2+19*s+16)/(s*(1+s)**6),
(1-s)**3*(s**5+10*s**4+37*s**3+60*s**2+40*s+4)/(s**3*(1+s)**7))
U2={():P,(1,):Q,(2,):Z,(1,1):T}
U3profiles=[(),(1,),(2,),(3,),(1,1),(1,2),(1,1,1)]
U3vars=S.symbols('P3 Q3 Z3 W3 T3 U3 V3')
U3=dict(zip(U3profiles,U3vars))
qe,ze,te,tm=S.symbols('qe ze te tm')
J2slice={((),0):2*x,((1,),0):qe,((2,),0):ze,((1,1),0):te,((1,1),1):tm}
te_weight=S.symbols('te_weight')
def Cn(n):return S.binomial(2*n,n)/(n+1)
def A1n(n):return (Cn(n+2)-(n+2)*Cn(n))/2
def shift(j):
    return S.cancel((C-sum(Cn(i)*x**i for i in range(j)))/x**j)
@lru_cache(None)
def B_a(a):
    if a==0:return 0
    source=shift(a+1)-Cn(a+1)-Cn(a+1)*(C-1)/2-Cn(a)*(C*C-1)/2
    return S.cancel((source+sum(Cn(i-1)*B_a(a-i) for i in range(1,a)))/(2-x*C))
@lru_cache(None)
def B_ab(a,b):
    if not a or not b:return 0
    source=Cn(a+b+1)-(Cn(a+1)*Cn(b)+Cn(a)*Cn(b+1))/2
    return (source+sum(Cn(i-1)*B_ab(a-i,b) for i in range(1,a))
                   +sum(Cn(j-1)*B_ab(a,b-j) for j in range(1,b)))/2

def blocks(g,order):
    r=len(g)+1
    sub={1:{():A1,(1,):B1},2:U2,3:U3}[order]
    out=[]
    for a in range(r):
        for b in range(a+1,r+1):
            h=g[a:b-1]
            # All the order-one/two profiles are already reflection invariant.
            key=min(h,h[::-1])
            if key in sub:out.append((a,b,order,h))
    return out

def place(g,m):
    if m==1:
        for a in blocks(g,1):yield (a,)
    if m==2:
        for a in blocks(g,2):yield (a,)
        for a,b in combinations(blocks(g,1),2):
            if a[1]<=b[0]:yield a,b
    if m==3:
        for a in blocks(g,3):yield (a,)
        for a in blocks(g,2):
            for b in blocks(g,1):
                if a[1]<=b[0] or b[1]<=a[0]:yield a,b
        for a,b,c in combinations(blocks(g,1),3):
            if a[1]<=b[0] and b[1]<=c[0]:yield a,b,c

@lru_cache(None)
def value(h,order,fix,weighted):
    if weighted>=0 and weighted in dict(fix):
        return dict(fix)[weighted]*value(h,order,fix,-1)
    if order==0:
        assert not h
        if fix:
            n=fix[0][1]
            return x**n*Cn(n)
        return A0 if weighted<0 else ell(A0)
    if order==1:
        if not h:
            if fix:
                n=fix[0][1]
                return x**n*A1n(n)
            return A1 if weighted<0 else ell(A1)
        assert h==(1,)
        if len(fix)==2:
            a,b=[z[1] for z in fix]
            return x**(a+b)*B_ab(a,b)
        if len(fix)==1:
            a=fix[0][1]
            return x**a*(B_a(a) if weighted<0 else ell(B_a(a)))
        return B1 if weighted<0 else ell(B1)/2
    if order==2:
        assert h in U2
        if fix:
            assert len(fix)==1 and fix[0][1]==1 and weighted<0
            j=fix[0][0]
            return J2slice[h,min(j,len(h)-j)]
        v=U2[h]
        if weighted<0:return v
        if len(h)<2:return ell(v)/(len(h)+1)
        assert h==(1,1)
        return te_weight if weighted!=1 else ell(v)-2*te_weight
    assert order==3 and not fix and weighted<0
    return U3[min(h,h[::-1])]

@lru_cache(None)
def F(g,m,fix=(),weighted=-1):
    if g is None:return S.Integer(0)
    r=len(g)+1; z=0
    for chosen in place(g,m):
        cover=set(); term=1
        for a,b,order,h in chosen:
            cover.update(range(a,b))
            small=tuple((i-a,k) for i,k in fix if a<=i<b)
            term*=value(h,order,small,(weighted-a) if a<=weighted<b else -1)
        for i in range(r):
            if i not in cover:
                small=tuple((0,k) for j,k in fix if j==i)
                term*=value((),0,small,0 if weighted==i else -1)
        z+=term
    return S.cancel(z)

def sliced_deaths(g,i):
    r=len(g)+1
    for j in range(r):
        if j!=i:
            q=g[:j]+(1,)+g[j:]
            yield q,((i+int(j<i),1),)
            q=g if j==0 else g[:j-1]+(g[j-1]+1,)+g[j:]
            yield q,((i,1),)
            q=g if j==r-1 else g[:j]+(g[j]+1,)+g[j+1:]
            yield q,((i,1),)
        if r==1: q=None
        elif j==0:q=g[1:]
        elif j==r-1:q=g[:-1]
        else:q=g[:j-1]+(g[j-1]+g[j]+1,)+g[j+1:]
        yield q,() if j==i else ((i-int(j<i),1),)

def sliced_births(g,i):
    r=len(g)+1
    def extension(q,j):
        if i==j:return F(q,1,((i,2),))
        return F(q,1,((i,1),))-F(q,1,tuple(sorted(((i,1),(j,1)))))
    out=(extension(g,0)+extension(g,r-1))/2
    for j,w in enumerate(g):
        q=g[:j]+g[j+1:]
        if w==1:
            if i==j or i==j+1:
                out+=F(q,1)-F(q,1,((j,1),))-F(q,1,((j,2),))
            else:
                i2=i-int(j<i); fix=((i2,1),)
                out+=F(q,1,fix,j)-2*F(q,1,fix)+F(q,1,tuple(sorted(((i2,1),(j,1)))))
        else:
            q=g[:j]+(w-1,)+g[j+1:]
            out+=(extension(q,j)+extension(q,j+1))/2
    return S.cancel(out/x)

def slice_system():
    rows=[]
    for g,i in [((1,),0),((2,),0),((1,1),0),((1,1),1)]:
        fix=((i,1),)
        es=(len(g)+1)*F(g,2,fix)
        es-=x*sum(F(h,2,k) for h,k in sliced_deaths(g,i))
        es-=sliced_births(g,i)
        es+=ell(F(g,1,fix))
        rows.append(S.cancel(es))
    return rows

def third_births(g):
    r=len(g)+1
    out=(2*F(g,2)-F(g,2,((0,1),))-F(g,2,((r-1,1),)))/2
    for j,w in enumerate(g):
        if w==1:
            q=g[:j]+g[j+1:]
            out+=F(q,2,(),j)-2*F(q,2)+F(q,2,((j,1),))
        else:
            q=g[:j]+(w-1,)+g[j+1:]
            out+=(2*F(q,2)-F(q,2,((j,1),))-F(q,2,((j+1,1),)))/2
    e=S.cancel(out/x)
    assert te_weight not in e.free_symbols,(g,e)
    return e

def system3(SL):
    rows=[]
    for g in U3profiles:
        es=(len(g)+1)*F(g,3)-x*sum(F(q,3) for q in death_profiles(g))
        es-=third_births(g)
        es+=ell(F(g,2))
        rows.append(S.cancel(es.subs(SL, simultaneous=True)))
    return rows

def lin_solve(rows,V):
    M,b=S.linear_eq_to_matrix(rows,V)
    assert M.subs(s,S.Rational(2,3)).det()!=0
    # DomainMatrix underlying exact polynomial arithmetic is much faster
    # than entrywise symbolic fractions for the 7×7 profile system.
    sol=next(iter(S.linsolve((M,b),V)))
    return {u:S.factor(v) for u,v in zip(V,sol)}

if __name__=="__main__":
    SL=lin_solve(slice_system(),(qe,ze,te,tm))
    for p,q in SL.items():print(p,q,flush=True)
    E=system3(SL)
    sol=lin_solve(E,U3vars)
    for p,q in sol.items():print(p,q,flush=True)
