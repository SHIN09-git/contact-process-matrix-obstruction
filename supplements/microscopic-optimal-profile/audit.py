from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product

@cache
def mom(E):
    vertices=sorted(set(sum(E,())))
    n=len(vertices); ans=F(0)
    for p in permutations(vertices):
        rank={a:i for i,a in enumerate(p)}
        terms=Counter({(0,)*n:1})
        for a,b in E:
            l,r=sorted((rank[a],rank[b]))
            nxt=Counter()
            for state,w in terms.items():
                for j,sign in ((l,-1),(r,1)):
                    x=list(state); x[j]+=1
                    nxt[tuple(x)]+=sign*w
            terms=nxt
        for A,w in terms.items():
            den=1;run=0
            for j,x in enumerate(A,1):
                run+=x;den*=j+run
            ans+=F(w,den)
    return ans

def canon(E):
    V={v:i for i,v in enumerate(sorted(set(sum(E,()))))}
    return tuple(sorted(tuple(sorted((V[a],V[b]))) for a,b in E))

def cov(a,b):
    return mom(canon((a,b)))-F(1,9)

def cum(a,b,c):
    return mom(canon((a,b,c)))-(mom(canon((a,b)))+mom(canon((a,c)))+mom(canon((b,c))))/3+F(2,27)

def case(s):
    N=4*max(s)+3
    weights={tuple(sorted((i,(i+d)%N))):w for d,w in s.items() for i in range(N)}
    E=list(weights)
    by={a:[b for b in E if set(a)&set(b)] for a in E}
    one=two=three=F(0)
    for d,w in s.items():
        a=(0,d);one+=w*mom((a,))
        for b in by[a]:
            two+=w*weights[b]*cov(a,b)
        # If the first edge is an endpoint of an incident chain,
        # the other endpoint need not intersect it.
        for b in set(by[a])|{c for q in by[a] for c in by[q]}:
            C=(set(by[a])|set(by[b])) if b in by[a] else (set(by[a])&set(by[b]))
            for c in C:
                three+=w*weights[b]*weights[c]*cum(a,b,c)
    S2=sum(w*w for w in s.values());S3=sum(w**3 for w in s.values())
    D=sum(w1*w2*s.get(i+j,0) for i,w1 in s.items() for j,w2 in s.items())
    assert one/2==F(1,6)
    assert two/4==F(1,180)+S2/90
    assert three/8==-F(1,1890)+S2/315-S3/1890-2*D/315

def main():
    e=(0,1);a=(1,2)
    checks=[
        ((e,e,e),F(1,135)),((e,e,a),F(1,540)),
        ((e,a,(2,3)),-F(1,3780)),((e,(0,2),(0,3)),F(1,3780)),
        ((e,a,(0,2)),-F(1,108))]
    for triple,expected in checks:assert cum(*triple)==expected
    print("five connected cubic motif cumulants exactly verified")
    N=0
    for support in ((1,), (3,), (1,2), (1,3), (2,3,5), (1,2,3), (1,3,8)):
        for mult in product((1,2),repeat=len(support)):
            case(dict(zip(support,(F(k,sum(mult)) for k in mult))))
            N+=1
    print(f"{N} exact independent periodic cumulant profiles")
    for n in range(1,33):
        for k in range(1,n+1):
            hit=sum((i==k)+(j==k)+(i+j==k) for i in range(1,n+1) for j in range(1,n+1) if i+j<=n)
            assert hit==2*n-k-1
    print("528 exact support triangle-incidence gradient controls")

if __name__=="__main__":main()
