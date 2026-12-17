"""Exact finite-layer tests of arbitrary signed-memory indexing."""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache

def factor(old,new,arrival):
    flip = F(1,4) if old else arrival
    return flip if new!=old else 1-flip

def geometry(rates):
    return max((d for d,v in rates.items() if v and d>0),default=0), max((-d for d,v in rates.items() if v and d<0),default=0)

def direct(n,pad,m,rates):
    N=n+2*pad; full=(1<<N)-1
    x={((1<<n)-1)<<pad:F(1)}
    trans=[]
    for mask in range(full+1):
        probs=[]
        for i in range(N):
            h=sum((v for d,v in rates.items() if 0<=i-d<N and mask>>(i-d)&1),F(0))
            probs.append(tuple(factor(mask>>i&1,j,h) for j in (0,1)))
        out=[]
        for tgt in range(full+1):
            z=F(1)
            for i,P in enumerate(probs):
                z*=P[tgt>>i&1]
                if not z:break
            if z:out.append((tgt,z))
        assert sum(v for _,v in out)==1
        trans.append(out)
    for _ in range(m):
        y={}
        for mask,v in x.items():
            for tgt,p in trans[mask]:y[tgt]=y.get(tgt,F(0))+v*p
        x=y
    return x.get(0,F(0))

def local(P,m,rates):
    @lru_cache(None)
    def W(X):
        y=X[P];v=F(1)
        for t in range(m):
            h=sum((r*X[P-d][t] for d,r in rates.items() if r),F(0))
            v*=factor(y[t],y[t+1],h)
        return v
    return W

def alphabet(m,start):
    return tuple((start,)+bits+(0,) for bits in product((0,1),repeat=m-1))

def unfold(n,pad,m,rates,P,Q):
    e,o=alphabet(m,0),alphabet(m,1); z=(0,)*(m+1); S=P+Q
    sets=((z,),)*P+(e,)*pad+(o,)*n+(e,)*pad+((z,),)*Q
    W=local(P,m,rates)
    f={u:F(1) for u in product(*sets[:S])}
    for choices in sets[S:]:
        g={}
        for old,p in f.items():
            for v in choices:
                u=old+(v,);w=p*W(u)
                if w:g[u[1:]]=g.get(u[1:],F(0))+w
        f=g
    return sum(f.values(),F(0))

def trace_powers(rates,P,Q,m):
    S=P+Q; states=tuple(product(alphabet(m,1),repeat=S)); ids={s:i for i,s in enumerate(states)}
    W=local(P,m,rates); n=len(states)
    A=[[F(0)]*n for _ in range(n)]
    for i,old in enumerate(states):
        for v in alphabet(m,1):
            u=old+(v,); A[i][ids[u[1:]]]+=W(u)
    X=A; ans=[]
    for _ in range(3):
        ans.append(sum(X[i][i] for i in range(n)))
        X=[[sum(X[i][k]*A[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    return ans

def main():
    controls=bridges=padding=0
    kernels=({2:F(1,3),-1:F(1,7)},{3:F(1,4)},{-2:F(1,5)},
             {2:F(1,6),-2:F(1,7)},{1:F(1,9),-3:F(1,4)},{})
    for rates in kernels:
        P,Q=geometry(rates)
        for n,pad,m in ((2,0,3),(3,0,2),(2,1,2),(4,0,3)):
            ans=direct(n,pad,m,rates)
            assert ans==unfold(n,pad,m,rates,P,Q)
            assert ans==unfold(n,pad,m,rates,P+1,Q)
            assert ans==unfold(n,pad,m,rates,P,Q+1)
            assert ans==unfold(n,pad,m,{-d:w for d,w in rates.items()},Q,P)
            if pad:
                assert ans<=unfold(n,pad-1,m,rates,P,Q)
                padding+=1
            controls+=1
        m=2; S=P+Q; W=local(P,m,rates)
        if S:
            late=(1,1,0)
            for x in product(alphabet(m,1),repeat=S):
                for z in product(alphabet(m,1),repeat=S):
                    V=x+(late,)*S+z
                    assert all(W(V[i:i+S+1])>0 for i in range(2*S))
                    bridges+=1
    for r in ({1:F(1,5)},{-1:F(1,7)},{1:F(1,5),-1:F(1,7)},{}):
        P,Q=geometry(r); ref=trace_powers(r,P,Q,2)
        assert trace_powers(r,P+1,Q,2)==trace_powers(r,P,Q+1,2)==ref
    print(f"{controls} exact direct-vs-transfer controls including reflection and unused widths; {padding} padded comparisons")
    print(f"{bridges} exact positive-bridge windows; 24 zero-memory/unused-width trace identities")

if __name__=="__main__":
    main()
