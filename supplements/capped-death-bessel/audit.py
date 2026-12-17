"""Rational Bessel differential/Robin coefficient and kernel controls."""
from fractions import Fraction as F
from math import factorial,lcm

def regular(nu,N):
    z=[F(1)]
    for k in range(1,N+1):
        z.append(-z[-1]/(4*k*(nu+k)))
    return z

def formal():
    c=0
    for nu in (F(1,7),F(1,2),F(1),F(5,2),F(7)):
        n=32; u=regular(nu,n); low=regular(nu-1,n);high=regular(nu+1,n)
        for k in range(n+1):
            a=nu+2*k
            assert (a*a-nu*nu)*u[k]+(u[k-1] if k else 0)==0
            assert (a+nu)*u[k]==2*nu*low[k]
            assert (a-nu)*u[k]==(-high[k-1]/(2*(nu+1)) if k else 0)
            c+=1
    return c

def ebox(x):
    assert 0<=x<=1
    s=t=F(1)
    for k in range(1,18):
        t*=-x/k;s+=t
    return s,s-t*x/18

def kernel(L,T,n):
    # Piecewise constant positive matrices, unweighted Lebesgue measure.
    h=T/n;D=10**10
    p=[];q=[]
    for i in range(n):
        a,b=i*h,(i+1)*h
        e=[];f=[]
        for j in range(n):
            c,d=j*h,(j+1)*h
            lo=(a+c+L*max(0,a-d,c-b))/2
            hi=(b+d+L*max(b-c,d-a))/2
            low=ebox(hi)[0]*D;high=ebox(lo)[1]*D
            e.append(low.numerator//low.denominator)
            f.append(-((-high.numerator)//high.denominator))
        p.append(e);q.append(f)
    def range_of(M):
        v=[1]*n
        for _ in range(9):
            w=[sum(k*x for k,x in zip(row,v)) for row in M]
            den=max(w);v=[max(1,k*10**8//den) for k in w]
        vals=[h*F(sum(k*x for k,x in zip(row,v)),D*v[j]) for j,row in enumerate(M)]
        return min(vals),max(vals)
    return range_of(p)[0],range_of(q)[1]

if __name__=="__main__":
    print(f"{formal()} exact series positions: Bessel ODE plus two Robin recurrences")
    for L,T in ((F(1),F(1,4)),(F(1),F(1,2)),(F(2),F(1,3))):
        lo,hi=kernel(L,T,96)
        assert 0<lo<hi<T
        a=lo*10**6;b=hi*10**6
        ia=a.numerator//a.denominator;ib=-((-b.numerator)//b.denominator)
        print(f"L={L}, T={T}: {F(ia,10**6)} <= zero-birth root <= {F(ib,10**6)}")
