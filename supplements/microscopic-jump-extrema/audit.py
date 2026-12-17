"""Exact triangular identities and rational mean-field extrema enclosures."""
from fractions import Fraction as F
from math import factorial

def out(a,b):
    # Outward rational rounding prevents explosive denominator growth.
    scale=10**20
    x=a*scale;y=b*scale
    return F(x.numerator//x.denominator,scale), F(-((-y.numerator)//y.denominator),scale)

def exp_range(x):
    if x<0:
        a,b=exp_range(-x)
        return 1/b,1/a
    k=max(1,-((-x.numerator)//x.denominator)); z=x/k
    # 0 <= z <= 1; after degree 24 a geometric majorant bounds the tail.
    s=sum((z**m/factorial(m) for m in range(25)),F(0))
    tail=(z**25/factorial(25))/(1-z/26)
    return out(s**k,(s+tail)**k)

def log_range(x):
    assert x>0
    if x<1:
        l,u=log_range(1/x)
        return -u,-l
    t=(x-1)/(x+1)
    s=2*sum((t**(2*j+1)/(2*j+1) for j in range(50)),F(0))
    return out(s,s+2*t**101/(101*(1-t*t)))

def kappa(c):
    a,b=F(0),c/2+2
    for _ in range(34):
        k=(a+b)/2
        l,u=exp_range(k)
        lo=2*k*(l-1)/(l+1);hi=2*k*(u-1)/(u+1)
        if hi<c:a=k
        elif lo>c:b=k
        else:raise ArithmeticError("need more exp precision")
    return a,b

def prefactor(c):
    l,u=kappa(c)
    a0,a1=l*l/c,u*u/c
    p,_=exp_range(l/2);_,q=exp_range(u/2)
    cosh_lo=(p+1/p)/2; cosh_hi=(q+1/q)/2
    loga0=log_range(a0)[0];loga1=log_range(a1)[1]
    logc0=log_range(cosh_lo)[0];logc1=log_range(cosh_hi)[1]
    lo=1-loga1+2*logc0-a1-c/4
    hi=1-loga0+2*logc1-a0-c/4
    assert lo<=hi<0 and lo>=-c/6
    l,_=exp_range(lo);_,h=exp_range(hi)
    return c*l,c*h

def main():
    checks=0
    for m in range(2,24):
        assert sum(F(2*(m-d),m*(m-1)) for d in range(1,m))==1
        for n in range(1,32):
            for d in range(1,min(n,m)):
                counts=sum((i-offset)//m==(i+d-offset)//m for i in range(n-d)
                           for offset in range(m))
                assert counts==(n-d)*(m-d)
                checks+=1
    print(f"{checks} exact clipped-block/triangular coefficient identities")
    for c in (F(1),F(2),F(5)):
        lo,hi=prefactor(c);scale=10**7
        low=lo*scale;high=hi*scale
        a=low.numerator//low.denominator;b=-((-high.numerator)//high.denominator)
        print(f"c={c}: infimum of limit L*r_c/L in [{F(a,scale)}, {F(b,scale)}]")

if __name__=="__main__":
    main()
