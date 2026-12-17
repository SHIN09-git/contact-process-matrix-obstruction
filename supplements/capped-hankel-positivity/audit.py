from fractions import Fraction as F
from itertools import permutations,combinations
from math import factorial,lcm,comb
from subprocess import Popen,PIPE
from pathlib import Path
H=9
HERE=Path(__file__).resolve().parent

def jet(M,n,left,right):
    if not n:return [F(1)]+[F(0)]*H
    p=(H+1)//2; N=n+2*p;sc=lcm(left.denominator,right.denominator)
    M.stdin.write(' '.join(map(str,(N,H,sc,0,int(left*sc),int(right*sc),0,p,n,*range(N))))+'\n')
    M.stdin.flush(); ans=M.stdout.readline().split();assert len(ans)==H+1
    val=[F(int(w),factorial(n+j)*sc**(n+j)) for j,w in enumerate(ans)]
    assert val[0]==1
    return val

def death(n,L):
    if not n:return [F(1)]+[F(0)]*H
    out=[F(0)]*(H+1)
    for p in permutations(range(n)):
        idx={a:i for i,a in enumerate(p)}
        a=[F(1)]*n
        a[0]+=L/2;a[-1]+=L/2
        for i in range(n-1):
            x,y=sorted((i,i+1),key=idx.get)
            a[x]-=L/2;a[y]+=L/2
        v=[F(1)]+[F(0)]*H;q=F(0)
        for i in p[::-1]:
            q+=a[i]
            for j in range(1,H+1):v[j]+=q*v[j-1]
        for j in range(H+1):out[j]+=(-1)**j*v[j]/factorial(n+j)
    assert out[0]==1
    return out

def log(V):
    E=[F(0)]
    for k in range(1,len(V)):
        E.append(V[k]-sum((j*E[j]*V[k-j] for j in range(1,k)),F(0))/k)
    return E

def det(A):
    if not A:return F(1)
    return sum((-1)**j*x*det([t[:j]+t[j+1:] for t in A[1:]]) for j,x in enumerate(A[0]))

def bern(N):
    B=[F(1)]
    for n in range(1,N+1):B.append(-sum(comb(n+1,j)*B[j] for j in range(n))/(n+1))
    return B[N]

def det_series(J,s,d,I=None,K=None):
    I=list(range(d)) if I is None else I;K=list(range(d)) if K is None else K
    out=[F(0)]*(H+1)
    for pi in permutations(range(d)):
        sign=(-1)**sum(pi[a]>pi[b] for a,b in combinations(range(d),2))
        acc=[F(sign)]+[F(0)]*H
        for i,j in enumerate(pi):
            term=J[s+I[i]+K[j]]
            acc=[sum(acc[q]*term[k-q] for q in range(k+1)) for k in range(H+1)]
        out=[a+b for a,b in zip(out,acc)]
    return next(((k,v) for k,v in enumerate(out) if v),None)

if __name__=='__main__':
    nn=ee=gg=0
    with Popen([str(HERE/'gen')],text=True,stdin=PIPE,stdout=PIPE) as M:
      for left,right in ((F(0),F(1)),(F(1,2),F(1,2)),(F(1),F(1)),(F(1,6),F(19,6))):
        L=left+right
        J=[jet(M,k,left,right) for k in range(7)]
        LS=[list(x-y for x,y in zip(log(j),log(death(n,L)))) for n,j in enumerate(J)]
        for h in range(1,6):
            for n in range(h-1,5):
                assert LS[n+2][h]-2*LS[n+1][h]+LS[n][h]==0
                nn+=1
        def C(n):
            j=n+1
            return 2*abs(bern(2*j))*2**(2*j-1)/factorial(2*j)*L**j
        for s,d in ((0,2),(1,2),(3,2),(0,3),(1,3),(2,3),(0,4)):
            val=det([[C(s+i+j) for j in range(d-1)] for i in range(d-1)])
            assert val>0 and det_series(J,s,d)==((d-1)*(s+d-1),val)
            ee+=1
        for s,I,K in ((0,(0,2,3),(0,1,3)),(1,(0,1,2),(0,1,3)),(1,(1,2),(0,3))):
            d=len(I)
            val=det([[C(s+i+j) for j in K[:-1]] for i in I[:-1]])
            exp=(d-1)*(s+1)+sum(I[:-1])+sum(K[:-1])
            assert val>0 and det_series(J,s,d,I,K)==(exp,val)
            gg+=1
      M.stdin.close();assert M.wait()==0
    print(f"{nn} exact unrestricted true-minus-no-birth affine Taylor controls")
    print(f"{ee} exact true leading Hankel determinant controls (orders 2 to 4)")
    print(f"{gg} exact true leading non-principal Hankel controls")
