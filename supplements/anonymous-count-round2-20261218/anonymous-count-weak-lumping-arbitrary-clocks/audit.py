from fractions import Fraction as F
from functools import lru_cache
from itertools import product
def layers(w):
    n=len(w)
    out=[{} for _ in range(n+1)]
    for S in range(1<<n):
        v=F(1)
        for i in range(n):
            if S>>i&1:v*=w[i]
        out[S.bit_count()][S]=v
    return [{S:x/sum(v.values()) for S,x in v.items()} for v in out]
@lru_cache(None)
def coupling(w,k):
    n=len(w);V=1<<(n-1)
    law=layers(w)
    p=sum(x for S,x in law[k].items() if S&V)
    q=sum(x for S,x in law[k+1].items() if S&V)
    out={}
    if q<1:
        out.update({(S,T):(1-q)*x for (S,T),x in coupling(w[:-1],k).items()})
    if p>0:
        out.update({(S|V,T|V):p*x for (S,T),x in coupling(w[:-1],k-1).items()})
    assert q>p
    out.update({(S,S|V):(q-p)*x for S,x in layers(w[:-1])[k].items()})
    assert set(out)=={(S,T) for S,T in product(law[k],law[k+1]) if S&T==S}
    assert all(z>0 for z in out.values())
    return out
checks=0
for n in range(2,8):
    for d in [tuple(F(1+i) for i in range(n)),tuple(F(1,1+i) for i in range(n)),tuple(F(1+(i%2)) for i in range(n))]:
        w=tuple(1/x for x in d)
        law=layers(w)
        for k in range(1,n):
            I,J=law[k:k+2]
            G=coupling(w,k)
            neighbors={s:[] for s in (*I,*J)}
            for S,T in G:neighbors[S].append(T);neighbors[T].append(S)
            root=next(iter(I));parent={root:None};todo=[root]
            for S in todo:
                for T in neighbors[S]:
                    if T not in parent:parent[T]=S;todo.append(T)
            assert len(todo)==len(I)+len(J)
            rate={S:sum(x for i,x in enumerate(d) if S>>i&1) for S in I}
            D=sum(pi*rate[S] for S,pi in I.items())
            div={S:I[S]*(D-rate[S]) if S in I else F(0) for S in todo}
            C={pair:F(0) for pair in G}
            for S in reversed(todo[1:]):
                T=parent[S]
                if S in I:C[S,T]=div[S]
                else:C[T,S]=-div[S]
                div[T]+=div[S]
            assert div[root]==0
            q=D+1+max(abs(C[S,T])/z for (S,T),z in G.items())
            flow={pair:(q-D)*z+C[pair] for pair,z in G.items()}
            assert all(z>0 for z in flow.values())
            assert all(sum(z for (S,T),z in flow.items() if S==X)==I[X]*(q-rate[X]) for X in I)
            assert all(sum(z for (S,T),z in flow.items() if T==X)==J[X]*(q-D) for X in J)
            checks+=len(flow)
print(checks,'exact positive inclusion-flow edge and marginal comparisons')
