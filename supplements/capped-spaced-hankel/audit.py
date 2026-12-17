from fractions import Fraction as F
from itertools import permutations,combinations,product
from subprocess import Popen,PIPE
from math import factorial,lcm
from pathlib import Path
H=4
HERE=Path(__file__).resolve().parent

def jet(M,n,r):
    p=4;N=n+2*p
    sc=lcm(*[q.denominator for q in r])
    M.stdin.write(' '.join(map(str,(N,H,sc,*(int(q*sc) for q in r),p,n,*range(N))))+'\n');M.stdin.flush()
    X=M.stdout.readline().split();assert len(X)==H+1
    vec=[F(int(x),factorial(n+j)*sc**(n+j)) for j,x in enumerate(X)]
    assert vec[0]==1
    return vec

def det_series(J,I,K):
    d=len(I);out=[F(0)]*(H+1)
    for pi in permutations(range(d)):
        sign=(-1)**sum(pi[a]>pi[b] for a,b in combinations(range(d),2))
        acc=[F(sign)]+[F(0)]*H
        for i,j in enumerate(pi):
            term=J[I[i]+K[j]]
            acc=[sum(acc[q]*term[k-q] for q in range(k+1)) for k in range(H+1)]
        out=[a+b for a,b in zip(out,acc)]
    return next(((k,v) for k,v in enumerate(out) if v),None)

def main():
    K=0
    for R,m in product(range(1,6),range(1,7)):
        n=R*m-1;w=n+1
        assert [a for a in range(-w,n+2) if a<=0 and a+w>=n+1]==[0]
        assert sum(p==tuple([R]*m) for p in product(range(1,R+1),repeat=m) if sum(p)==w)==1
        K+=1
    print(f"{K} exact extremal span/interface geometry controls")
    K=0
    with Popen([str(HERE/'gen')],stdin=PIPE,stdout=PIPE,text=True) as M:
        # Negative 2, negative 1, positive 1, positive 2.
        for r in ((0,0,1,1),(1,1,1,1),(0,5,2,7),(2,7,0,0),(1,3,2,4)):
            r=tuple(map(F,r));u=r[0]+r[-1]
            J=[jet(M,2*n+1,r) for n in range(5)]
            assert det_series(J,(0,1),(0,1))==(1,u/3)
            assert det_series(J,(1,2),(0,1))==(2,u*u/45)
            assert det_series(J,(0,1,2),(0,1,2))==(4,u**4/4725)
            K+=3
        M.stdin.close();assert M.wait()==0
    print(f"{K} exact true finite-generator spaced Hankel controls")
if __name__=='__main__':main()
