"""Exact identities by enumeration and quantitative inequalities on tiny stationary chains."""
from fractions import Fraction as F
from random import Random
from itertools import combinations

def qq(v, mask):
    return sum(w for i,w in enumerate(v) if not (i & mask))

def det(q,b,x,y):
    return q[b]*q[b|x|y]-q[b|x]*q[b|y]

def qv(v):
    return [qq(v,b) for b in range(len(v))]

def recover(i,u):
    return i & ~u

def infect(i,u,z):
    return i | u if (i & z) or z==0 else i

def changed(v,f):
    w=[F(0)]*len(v)
    for i,e in enumerate(v):
        w[f(i)]+=e
    return qv(w)

def dot_exact(q,r,b,x,y):
    s=b|x|y
    return ((r[b]-q[b])*q[s]+q[b]*(r[s]-q[s])
            -(r[b|x]-q[b|x])*q[b|y]-q[b|x]*(r[b|y]-q[b|y]))

def blend(q,b,c,x,y):
    a0,b0=q[b|x]/q[b],q[b|y]/q[b]
    a1,b1=q[c|x]/q[c],q[c|y]/q[c]
    return q[b]*q[c]*((a0-a1)*(b0-b1)) + q[c]*det(q,b,x,y)/q[b] + q[b]*det(q,c,x,y)/q[c]

def audit_laws():
    R=Random(94951); tested=0; pairs=0; slices=0
    n=5; sites=[1<<i for i in range(n)]
    for _ in range(12):
        ws=[F(R.randint(1,30)) for _ in range(2**n)]
        v=[w/sum(ws) for w in ws]; q=qv(v)
        for u in sites:
            for z in sites:
                r=changed(v,(lambda i:recover(i,u)) if z==u else (lambda i:infect(i,u,z)))
                e=F(R.randint(1,13),17)
                m=[(1-e)*a+e*b for a,b in zip(q,r)]
                for x,y in combinations(sites,2):
                    for b in range(1<<n):
                        if b&(x|y): continue
                        d=det(q,b,x,y)
                        if u&b:
                            c=(b&~u) if z==u else (b|z)
                            k=blend(q,b,c,x,y)
                            want=-2*d+k
                            assert det(m,b,x,y)==(1-e)**2*d+e**2*det(q,c,x,y)+e*(1-e)*k
                            slices+=1
                        elif u&(x|y):
                            t=0
                            if z!=u:
                                s=y if u==x else x
                                t=q[b]*q[b|x|y|z]-q[b|u|z]*q[b|s]
                            want=-d+t
                            assert det(m,b,x,y)==d+e*want
                        else:
                            want=0
                        assert want==dot_exact(q,r,b,x,y)
                        tested+=1
                        if b==0 and z not in (u,x,y) and u in (x,y):
                            s=y if u==x else x
                            assert t==det(q,u,z,s)/q[u]+q[u|z]*d/q[u]
                            pairs+=1
    print(f"{tested} single-clock derivatives; {slices} nested mixtures; {pairs} endpoint recursions")

def stationary(n, lam, imm):
    N=1<<n; mat=[[F(0)]*(N+1) for _ in range(N)]
    for i in range(N):
        for k in range(n):
            u=1<<k
            if i&u:
                rate=F(1); j=i&~u
            else:
                rate=imm+lam*(int(bool(i&(1<<((k-1)%n))))+int(bool(i&(1<<((k+1)%n)))))
                j=i|u
            mat[j][i]+=rate; mat[i][i]-=rate
    mat[-1]=[F(1)]*(N+1)
    for k in range(N):
        j=next(j for j in range(k,N) if mat[j][k])
        mat[k],mat[j]=mat[j],mat[k]
        r=mat[k][k]; mat[k]=[w/r for w in mat[k]]
        for j in range(N):
            if j!=k and mat[j][k]:
                r=mat[j][k]; mat[j]=[a-r*b for a,b in zip(mat[j],mat[k])]
    v=[r[-1] for r in mat]
    assert all(w>0 for w in v) and sum(v)==1
    return v

def check_small_stationary():
    checked=0
    for n,lam,imm in [(3,F(2),F(1,4)),(4,F(6,7),F(1,19)),(5,F(3),F(2,9)),(6,F(5,2),F(1,5))]:
        q=qv(stationary(n,lam,imm)); a=1+2*lam+imm
        for i,j in combinations(range(n),2):
            x,y=1<<i,1<<j
            dist=min(j-i,n-(j-i))
            n0=lam*q[1]**2*(1-q[1])/(2*a)*(lam/(8*a*a))**(dist-1)
            for b in range(1<<n):
                if b&(x|y): continue
                m=b.bit_count()
                assert det(q,b,x,y)>=q[b]*n0/((m+1)*(2*a)**m)>0
                checked+=1
    print(f"{checked} exact conditioned inequalities on four small stationary rings with immigration")

if __name__=="__main__":
    audit_laws()
    check_small_stationary()
