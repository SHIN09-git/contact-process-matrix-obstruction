"""Exact Robin brackets, independent scalar kernel matrix, and scaling checks."""
from fractions import Fraction as F
from math import factorial

def alt_bounds(x,sine):
    # Low odd truncation and high following even truncation.
    m=1 if sine else 0
    term=x if sine else F(1);partial=term
    for j in range(1,18):
        term*= -x*x/((m+2*j-1)*(m+2*j));partial+=term
    return partial,partial+term*(-x*x)/((m+35)*(m+36))

def omega(c):
    lo,hi=F(0),F(3)
    for _ in range(25):
        x=(lo+hi)/2
        sl,sh=alt_bounds(x/2,True);cl,ch=alt_bounds(x/2,False)
        if x*sh-c*cl/2<0:lo=x
        elif x*sl-c*ch/2>0:hi=x
        else:raise ArithmeticError("increase rational sine/cosine precision")
    assert lo>0
    return lo,hi

def eb(x):
    m=max(1,-((-x.numerator)//x.denominator)); v=x/m
    t=p=F(1)
    for j in range(1,16):
        t*= -v/j;p+=t
    return p**m,(p-t*v/16)**m

def radius_box(c,N=80):
    D=10**12
    def ceil(x):return -((-x.numerator)//x.denominator)
    # For uniform equal cells, distance ranges depend only on |i-j|.
    l=[];u=[]
    for k in range(N):
        low,high=eb(c*F(k+1,2*N))[0]*D,eb(c*F(max(0,k-1),2*N))[1]*D
        l.append(low.numerator//low.denominator);u.append(ceil(high))
    def collatz(M):
        v=[1]*N
        for _ in range(12):
            w=[sum(M[abs(i-j)]*v[j] for j in range(N)) for i in range(N)]
            peak=max(w);v=[max(1,x*10**10//peak) for x in w]
        w=[sum(M[abs(i-j)]*v[j] for j in range(N)) for i in range(N)]
        table=[F(x,N*D*y) for x,y in zip(w,v)]
        return min(table),max(table)
    return collatz(l)[0],collatz(u)[1]

def main():
    for c in (F(1),F(2),F(5)):
        lo,hi=omega(c)
        ql=c/(c*c/4+hi*hi);qh=c/(c*c/4+lo*lo)
        bl,bh=radius_box(c)
        assert bl<ql<qh<bh  # independently derived positive matrix enclosure
        rounded_lo=ql*c*10**6;rounded_hi=qh*c*10**6
        lo_n=rounded_lo.numerator//rounded_lo.denominator
        hi_n=-((-rounded_hi.numerator)//rounded_hi.denominator)
        print(f"c={c}: true microscopic limit of L*r_c/L enclosed by {F(lo_n,10**6)}, {F(hi_n,10**6)}")
    j=0
    for k in range(1,31):
        L=F(2*k**3);h=F(1,k*k)
        assert 4/L**2==h**3 and 2/(L*h**2)==L*h/2==k
        j+=1
    # Formal coefficients of the last-point exponential moment:
    # e^-v + integral_0^v e^-v exp((L+1)x) dx.
    c=0
    for L in (F(1,2),F(1),F(13,7),F(4)):
        for n in range(25):
            val=F((-1)**n,factorial(n))
            val+=sum((F((-1)**(n-k),factorial(n-k))*(L+1)**(k-1)/factorial(k)
                      for k in range(1,n+1)),F(0))
            assert val==(L**n+L*(-1)**n)/((L+1)*factorial(n))
            c+=1
    print(f"{j} exact Robin/Airy rescalings, {c} exact Poisson last-point coefficients")

if __name__=="__main__":
    main()
