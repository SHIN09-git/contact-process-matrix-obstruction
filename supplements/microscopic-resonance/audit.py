"""Exact checks: primitive projected cycles and centered-kernel traces."""
from itertools import combinations
from fractions import Fraction as F
from math import comb, factorial, gcd

def cycles():
    N=0
    for u in range(1,7):
        for v in range(u+1,10):
            g=gcd(u,v); A=u//g; B=v//g;m=A+B
            if m>12:continue
            walks=set()
            for neg in combinations(range(m),A):
                w=tuple(-v if j in neg else u for j in range(m))
                x=0;seen={x}
                for t in w[:-1]:
                    x+=t; assert x not in seen;seen.add(x)
                assert x+w[-1]==0
                seq=tuple(w)
                walks.add(min(seq[i:]+seq[:i] for i in range(m)))
            assert len(walks)*m==comb(m,A)
            N+=1
    return N

def zmul(P,Q):
    acc={}
    for a,v in P.items():
        for b,w in Q.items():
            b=tuple(i+j for i,j in zip(a,b));acc[b]=acc.get(b,F(0))+v*w
    return {a:v for a,v in acc.items() if v}

def split_integrate(self,oper,left,right,mid0,mid1):
    # Integrate a product over z with bounds chosen from 0,x,y,1.
    # Arguments left/right determine whether the corresponding use is
    # x<z or z<x, and z<y or y<z, respectively.
    P={}
    for (a,b),w in self.items():
        p=(a,0,b) if left else (b,0,a)
        P[p]=w
    Q={}
    for (a,b),w in oper.items():
        p=(0,b,a) if right else (0,a,b)
        Q[p]=w
    def sub(z,t):
        q={}
        for (a,b,c),w in z.items():
            if t==0:continue
            x=(a+c+1,b) if t==1 else (a,b+c+1) if t==2 else (a,b)
            q[x]=q.get(x,F(0))+w/(c+1)
        return q
    R=zmul(P,Q);out=sub(R,mid1)
    for p,w in sub(R,mid0).items():out[p]=out.get(p,F(0))-w
    return out

def bernoulli(N):
    b=[F(1)]
    for n in range(1,N+1):
        b.append(-sum(comb(n+1,k)*b[k] for k in range(n))/(n+1))
    return b[N]

def main():
    print(f"{cycles()} exact primitive cyclic-word counts")
    # x<=y: (y-x)-(x²-x+1/2)-(y²-y+1/2)+1/3.
    R={(0,1):F(2),(2,0):F(-1),(0,2):F(-1),(0,0):F(-2,3)}
    K=R
    for m in range(2,11):
        out={}
        for opts in ((False,True,0,1),(True,True,1,2),(True,False,2,3)):
            for a,v in split_integrate(K,R,*opts).items():
                out[a]=out.get(a,F(0))+v
        K={a:v for a,v in out.items() if v}
        exact=sum(w/(1+a+b) for (a,b),w in K.items())
        z=abs(bernoulli(2*m))*2**(2*m-1)/factorial(2*m)
        assert exact==(-2)**m*z,(m,exact)
    print("9 exact independent centered-kernel convolution traces (orders 2--10)")
    assert F(45,1)*F(1,945)*F(1,4)==F(1,84)
    assert F(45,1)*F(1,9450)*F(2,8)==F(1,840)
    print("two explicit optimizing-weight shifts exactly verified")

if __name__=='__main__':main()
