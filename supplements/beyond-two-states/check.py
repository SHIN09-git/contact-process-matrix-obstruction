#!/usr/bin/env python3
"""Exact checks of local identities. The global exclusions are the written proofs."""
from fractions import Fraction as Q
from itertools import product
from random import Random

RNG = Random(183314)


def req(ok):
    if not ok:
        raise ArithmeticError("identity failed")


def mat_add(X, Y, a=1, b=1):
    return [[a*x+b*y for x,y in zip(ix,iy)] for ix,iy in zip(X,Y)]


def mat_mul(X,Y):
    cols=tuple(zip(*Y))
    return [[sum(a*b for a,b in zip(row,col)) for col in cols] for row in X]


def powers(B,n):
    d=len(B)
    L=[[[int(i==j) for j in range(d)] for i in range(d)]]
    for _ in range(n):
        L.append(mat_mul(L[-1],B))
    return L


def inner(X,l,r):
    return sum(l[i]*x*r[j] for i,row in enumerate(X) for j,x in enumerate(row))


def word(C,M,l,r):
    def calc(A):
        if not A:
            return sum(x*y for x,y in zip(l,r))
        v=[l]
        for x in range(min(A),max(A)+1):
            v=mat_mul(v,M if x in A else C)
        return sum(x*y for x,y in zip(v[0],r))
    return calc


def flow(A,lam,f,mod=None):
    f0=f(A)
    out=sum(f(A-{x})-f0 for x in A)
    for x in A:
        for y in (x-1,x+1):
            if mod:
                y%=mod
            if y not in A:
                out+=lam*(f(A|{y})-f0)
    return out


def subsets(n):
    for mask in range(1<<n):
        yield {i for i in range(n) if mask>>i&1}


def runs(A):
    z=[]
    for k in sorted(A):
        if k-1 not in A:
            z.append(1)
        else:
            z[-1]+=1
    return z


def run_value(A,u):
    q=1
    for j in runs(A):
        q*=u(j)
    return q


def components_check():
    counter=0
    for A in subsets(9):
        n=len(A)
        c=len(runs(A))
        p=sum(x+2 in A and x+1 not in A for x in A)
        for lam in (Q(1,2),Q(1),Q(4,3)):
            req(flow(A,lam,lambda B: len(B)+len(runs(B)))==2*(lam-1)*c-2*lam*p)
            counter+=1
    print("component identity",counter)


def gap_product_check():
    counts=[0,0]
    for _ in range(80):
        v={d:Q(RNG.randint(1,16),RNG.randint(1,16)) for d in range(1,15)}
        a=Q(RNG.randint(1,16),RNG.randint(1,16))
        b=Q(1)
        lam=Q(RNG.randint(1,8),RNG.randint(1,8))
        def F(A):
            if not A:
                return b
            x=sorted(A)
            val=a
            for i,j in zip(x,x[1:]):
                val*=v[j-i]
            return val
        for m in range(2,9):
            x=sorted(RNG.sample(range(12),m))
            gs=[j-i for i,j in zip(x,x[1:])]
            val=2*lam*(v[1]-1)+1/v[gs[0]]+1/v[gs[-1]]-2
            val+=sum(v[i+j]/(v[i]*v[j])-1 for i,j in zip(gs,gs[1:]))
            val+=sum(2*lam*(v[1]*v[j-1]/v[j]-1) for j in gs if j>=2)
            req(flow(set(x),lam,F)==val*F(set(x)))
            counts[0]+=1
        for d in range(2,7):
            observed=[]
            for m in (2,3,4):
                x=[0]
                for j in (1,d)*m:
                    x.append(x[-1]+j)
                A=set(x)
                observed.append(flow(A,lam,F)/F(A))
            limit=2*(v[1+d]/(v[1]*v[d])-1)+2*lam*(v[1]*v[d-1]/v[d]-1)
            req(observed[2]-observed[1]==observed[1]-observed[0]==limit)
            counts[1]+=1
    print("rank-one occupied identities",*counts)


def circular_check():
    counts=[0,0,0,0]
    for n in range(2,9):
        for A in subsets(n):
            if len(A)==n:
                continue
            lam=Q(RNG.randint(1,7),RNG.randint(1,7))
            u0=[Q(1)]+[Q(RNG.randint(1,9),RNG.randint(1,9)) for _ in range(2*n)]
            u=lambda j:u0[j]
            def F(B):
                return run_value(B,u)
            def circ(B):
                if len(B)==n:
                    return u(n-1)
                cut=min(set(range(n))-B)
                return F({(x-cut)%n for x in B})
            observed=[]
            for m in (3,4,5):
                flat={x+n*j for j in range(m) for x in A}
                observed.append(flow(flat,lam,F)/F(flat))
            step=flow(A,lam,circ,mod=n)/circ(A)
            if len(A)==n-1:
                step+=2*lam*(u(2*n-1)/u(n-1)**2-1)
                counts[1]+=1
            req(observed[2]-observed[1]==observed[1]-observed[0]==step)
            req(flow(set(range(n)),lam,circ,mod=n)==0)
            counts[0]+=1
            if len(A)==n-1:
                m=n-1
                rec=sum(u(j)*u(m-1-j)/u(m)-1 for j in range(m))
                req(step==rec+2*lam*(u(2*m+1)/u(m)**2-1))
                req(flow(set(range(m)),lam,F)==
                    sum(u(j)*u(m-1-j)-u(m) for j in range(m))+2*lam*(u(m+1)-u(m)))
                counts[2]+=1
        for lam in (Q(1,2),Q(1),Q(2),Q(9,4)):
            for u1 in (Q(1),(lam+1)/(lam*(2*lam+1))):
                u2=u1+(u1-1)/(2*lam)
                u3=u2+(u2-u1)/lam
                req(u2>0 and u3==u1*u2)
                counts[3]+=1
    print("rank-one vacant identities",*counts)


def bern_add(C,M,l,r,p,n,lam):
    q=1-p
    D=mat_add(C,M,1,-1)
    B=mat_add(C,M,q,p)
    BP=powers(B,n)
    both=mat_add(mat_mul(M,D),mat_mul(D,M))
    rec=sum(inner(mat_mul(mat_mul(BP[i],D),BP[n-1-i]),l,r) for i in range(n))
    ib=sum(inner(mat_mul(mat_mul(BP[i],both),BP[n-2-i]),l,r) for i in range(n-1))
    eb=inner(mat_add(mat_mul(mat_mul(D,M),BP[n-1]),
                     mat_mul(mat_mul(BP[n-1],M),D)),l,r)
    return p*rec-lam*p*q*ib-lam*p*eb,rec,eb,BP


def bern_subsets(C,M,l,r,p,n,lam):
    f=word(C,M,l,r)
    return sum(p**len(A)*(1-p)**(n-len(A))*flow(A,lam,f) for A in subsets(n))


def symmetry_check():
    cnt=0
    for _ in range(27):
        d=RNG.randint(2,4)
        C=[[((1 if i==0 else Q(RNG.randrange(-3,4),4)) if i==j else 0)
             for j in range(d)] for i in range(d)]
        M=[[Q(RNG.randrange(-5,6),3) for _ in range(d)] for _ in range(d)]
        for i in range(d):
            for j in range(i):
                M[j][i]=M[i][j]
        e=[1]+[0]*(d-1)
        lam=Q(RNG.randrange(4,12),4)
        q=1/(2*lam)
        p=1-q
        D=mat_add(C,M,1,-1)
        dd=mat_mul(D,D)
        edge=mat_mul(D,mat_add(powers(C,0)[0],M,1,-2*lam))
        for n in range(2,7):
            E,_,_,BP=bern_add(C,M,e,e,p,n,lam)
            exact=p*q*sum(inner(mat_mul(mat_mul(BP[i],dd),BP[n-2-i]),e,e) for i in range(n-1))
            exact+=p*inner(mat_mul(edge,BP[n-1]),e,e)
            req(E==exact==bern_subsets(C,M,e,e,p,n,lam))
            cnt+=1
    C=[[1,0],[0,-1]]
    M=[[-Q(1,3),0],[0,Q(1,3)]]
    req(bern_subsets(C,M,[1,0],[1,0],Q(3,4),2,Q(2))==Q(1,3))
    print("Bernoulli symmetric identities",cnt,"zero-mode drift 1/3")


def detection_check():
    cnt=0
    for _ in range(49):
        C=[[1,0,0],[0,Q(RNG.randint(-6,6),2),0],[0,0,Q(RNG.randint(-6,6),3)]]
        x=[Q(RNG.randint(1,6),4),Q(RNG.randint(-3,3)),Q(RNG.randint(-3,3))]
        y=[Q(RNG.randint(1,5),5),Q(RNG.randint(-2,3)),Q(RNG.randint(-2,3))]
        D=[[i*j for j in y] for i in x]
        M=mat_add(C,D,1,-1)
        f=word(C,M,[1,0,0],[1,0,0])
        u=[f(set(range(j))) for j in range(10)]
        t=[u[j]-u[j+1] for j in range(9)]
        for n in range(1,8):
            lam=Q(RNG.randint(1,7),2)
            req(flow(set(range(n)),lam,f)==sum(t[j]*t[n-1-j] for j in range(n))/t[0]-2*lam*t[n])
            cnt+=1
    print("rank-one detection identities",cnt)


def hidden_check():
    p=Q(7,8)
    lam=Q(2)
    C=[[0,1,0],[0,0,1],[1,0,0]]
    M=[[0,0,0],[0,0,1],[1,0,0]]
    l=[Q(1,3)]*3
    r=[1,1,1]
    rho=Q(1,2)
    vr=[1,Q(1,4),Q(1,2)]
    wr=[1,4,2]
    D=mat_add(C,M,1,-1)
    req(mat_mul(D,D)==[[0]*3 for _ in range(3)])
    B=mat_add(C,M,1-p,p)
    req(mat_mul([vr],B)==[[rho*a for a in vr]])
    req(mat_mul(B,[[a] for a in wr])==[[rho*a] for a in wr])
    lo=min(a/b for a,b in zip(l,vr))*min(Q(a,b) for a,b in zip(r,wr))
    hi=max(a/b for a,b in zip(l,vr))*max(Q(a,b) for a,b in zip(r,wr))
    for n in (2,3,4,5,6,7,65):
        E,R,U,_=bern_add(C,M,l,r,p,n,lam)
        req(R>=n*lo*rho**(n-1)*inner(D,vr,wr))
        req(U<=2*hi*rho**n*inner(D,vr,wr))
        req(E>=p*rho**(n-1)*inner(D,vr,wr)*((1-2*lam*(1-p))*lo*n-2*lam*hi*rho))
        if n<8:
            req(E==bern_subsets(C,M,l,r,p,n,lam))
        else:
            req(E>0)
    print("period-3 hidden-chain average at n=65 > 0",E)
    for n in range(1,11):
        row=[A for A in subsets(n) if flow(A,lam,word(C,M,l,r))>0]
        if row:
            print("literal hidden-chain counterexample",n,sorted(row[0]),flow(row[0],lam,word(C,M,l,r)))
            break
    else:
        raise ArithmeticError("no literal counterexample")


if __name__=="__main__":
    components_check()
    gap_product_check()
    circular_check()
    symmetry_check()
    detection_check()
    hidden_check()
