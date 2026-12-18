from collections import defaultdict
from math import factorial,prod

def check(j):
    n=j+4;X=j+3; req=1
    free=[i for i in range(n) if not (req>>i&1)]
    ss=[req|sum(1<<i for b,i in enumerate(free) if mask>>b&1)
        for mask in range(1<<len(free))]
    pos={a:i for i,a in enumerate(ss)}
    def D(t):return X if t==0 else t+2
    def edges(cycles):
        z=defaultdict(int)
        for cycle in cycles:
            for i,k in zip(cycle,cycle[1:]+cycle[:1]):
                z[i,k]+=1;z[k,i]-=1
        return tuple((i,k,w) for (i,k),w in z.items() if w)
    es=[edges([(u,D(t),D(t+1)) for u in (0,1,2,*range(t+4,j+3))])
        for t in range(j)]
    es += [edges([(1,D(j),2)]),edges([(0,1,2)])]
    rows=[]
    for idx,a in enumerate(ss):
        ops=[]
        for E in es:
            r=defaultdict(int)
            for i,k,w in E:
                if a>>i&1 and not(a>>k&1):
                    r[pos[a|(1<<k)]]+=w
            assert sum(r.values())==0
            ops.append(tuple((k,w) for k,w in r.items() if w))
        ops.append(((idx,-a.bit_count()),) if not(a>>X&1) else ())
        ds=[(pos[a^(1<<i)],1) for i in free if a>>i&1]
        rows.append((tuple(ops),tuple(ds)))
    m=2*j+5;k=j+2;zero=[0]*len(ss);init=zero.copy();init[0]=1
    def act(s,p):
        return [sum(v*s[t] for t,v in (ops[p] if p is not None else ds))
                for ops,ds in rows]
    strict=init
    for op in [None]*k+[j+2]+list(range(j+1))+[j+1]:
        strict=act(strict,op)
    strict=strict[0];pred=(-1)**j*2*(k+1)*factorial(k)*prod(range(4,j+4))
    assert strict==pred,(j,strict,pred)
    # Sum all words independently, tracking each unique variable
    # with a mask across the 2j+5 generator positions.
    P={0:init}
    for step in range(m):
        Q={}
        for q,s in P.items():
            used=q.bit_count()
            if step-used < k:
                v=act(s,None);a=Q.setdefault(q,zero.copy())
                for h,x in enumerate(v):a[h]+=x
            for p in range(j+3):
                if q>>p&1:continue
                v=act(s,p);a=Q.setdefault(q|(1<<p),zero.copy())
                for h,x in enumerate(v):a[h]+=x
        P={q:s for q,s in Q.items() if any(s)}
    whole=P[(1<<(j+3))-1][0]
    assert whole*strict>0 and abs(whole)>=abs(strict)
    return strict,whole
for j in range(6):
    a,b=check(j)
    print("depth",j,"strict-word",a,"all-word monomial",b)

def numeric(j):
    n=j+4;X=j+3;req=1;k=j+2;m=2*k+1
    def D(t):return X if t==0 else t+2
    K=4*n*n
    base=[[0 if a==b else K+(a==X or b==X) for b in range(n)] for a in range(n)]
    def cycle(L,cy):
        for a,b in zip(cy,cy[1:]+cy[:1]):
            L[a][b]+=1;L[b][a]-=1
    for t in range(j):
        for u in (0,1,2,*range(t+4,j+3)):
            cycle(base,(u,D(t),D(t+1)))
    cycle(base,(1,D(j),2))
    for i in range(X):base[i][X]+=k+1
    other=[row[:] for row in base];cycle(other,(0,1,2))
    ss=[(q<<1)|1 for q in range(1<<(n-1))]
    def coeff(L):
        rows=[]
        for a in ss:
            out=defaultdict(int);total=a.bit_count()
            for i in range(n):
                if (a>>i)&1:
                    if i:out[(a^(1<<i))>>1]+=1
                    for b,w in enumerate(L[i]):
                        if not(a>>b&1):out[(a|(1<<b))>>1]+=w;total+=w
            out[a>>1]-=total
            rows.append(tuple(out.items()))
        f=[1]+[0]*(len(ss)-1);vals=[f[0]]
        for step in range(m):
            f=[sum(w*f[b] for b,w in row) for row in rows]
            vals.append(f[0])
        return vals
    a=coeff(base);b=coeff(other)
    assert a[:m]==b[:m]
    W=sum(factorial(2*k-r)//(2**(k-r)*factorial(k-r)) for r in range(1,k+1))
    M=factorial(2*k)//(2**k*factorial(k))
    expected=(-1)**j*2*prod(range(4,j+4))*((k+3)*W+M)
    assert b[m]-a[m]==expected,(j,b[m]-a[m],expected)
    return expected
for j in range(7):
    print("explicit depth",j,"vertices",j+4,"order",2*j+5,"raw matrix-power",numeric(j))
