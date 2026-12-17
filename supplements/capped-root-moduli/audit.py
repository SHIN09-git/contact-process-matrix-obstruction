"""Exact rational uniformization checks of the finite-volume inequalities."""
from fractions import Fraction as F
from math import factorial

SCALE=10**32

def rounded(a,b):
    x=a*SCALE;y=b*SCALE
    return F(x.numerator//x.denominator,SCALE),F(-((-y.numerator)//y.denominator),SCALE)

def expminus(x):
    assert x>=0
    m=max(1,-((-x.numerator)//x.denominator)); w=x/m
    s=t=F(1)
    for j in range(1,41):
        t*=w/j;s+=t
    hi=s+(t*w/41)/(1-w/42)
    return rounded(hi**(-m),s**(-m))

def expplus(x):
    lo,hi=expminus(x)
    return 1/hi,1/lo

def box(n,T,rates):
    full=(1<<n)-1; L=sum(rates.values(),F(0))
    H=n*(1+L)
    rows=[]
    for a in range(full+1):
        q={}
        for i in range(n):
            if not (a>>i)&1:continue
            b=a^(1<<i);q[b]=F(1)
            for d,v in rates.items():
                j=i+d
                if 0<=j<n and not (a>>j)&1:
                    b=a|(1<<j);q[b]=q.get(b,F(0))+v
        q[a]=H-sum(q.values(),F(0))
        rows.append(tuple((b,w/H) for b,w in q.items()))
    X=[F(0)]*(full+1);X[-1]=F(1);z=H*T; term=s=F(0)
    for k in range(75):
        term=z**k/factorial(k);s+=term*X[0]
        nxt=[F(0)]*(full+1)
        for a,v in enumerate(X):
            if v:
                for b,q in rows[a]:nxt[b]+=v*q
        X=nxt
    assert z<76
    tail=term*z/75/(1-z/76)
    elo,ehi=expminus(z)
    return rounded(s*elo,(s+tail)*ehi)

def main():
    checks1=checks2=0
    for n in (3,4,5):
        for rates in ({1:F(1),-1:F(1,2)},{2:F(1,5),-1:F(3,2)},{-2:F(2,3)}):
            L=sum(rates.values(),F(0)); t=F(1,4);u=F(3,7)
            A,B=box(n,t,rates),box(n,u,rates)
            f=1+L
            high=(expminus(f*t)[1]-expminus(f*u)[0])/f
            assert B[0]/A[1]>expplus(n*high)[1]
            high=(u-t)*(expplus(L*u)[1]/(1-expminus(t)[1])-1)
            assert B[1]/A[0]<expplus(n*high)[0]
            checks1+=1
            delta={1:F(1,8),-2:F(1,7)}
            new=dict(rates)
            for d,v in delta.items():new[d]=new.get(d,F(0))+v
            J=sum((max(0,n-abs(d))*v for d,v in delta.items()),F(0))
            G=sum(new.values(),F(0))
            ga=expminus((4*G+F(3,2))*t)[1]*(1-expminus(t/4)[0])**2
            C=box(n,t,new)
            assert A[0]/C[1]>expplus(t*ga*J/2)[1]
            assert A[1]/C[0]<expplus(t*J)[0]
            checks2+=1
    print(f"{checks1} exact finite-volume lower/upper time-modulus enclosure checks")
    print(f"{checks2} exact finite-volume pivotal/suppression rate-modulus enclosure checks")

if __name__=="__main__":
    main()
