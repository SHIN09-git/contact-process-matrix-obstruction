"""Exact finite generator coefficients and torus covariance checks."""
from fractions import Fraction as F
from math import factorial

def cov(a,b):
    i,j,v=a; k,l,w=b
    if (i,j)==(k,l):return F(1,18)
    if (i,j)==(l,k):return -F(1,36)
    if i==k or j==l:return F(1,45)
    if j==k or i==l:return -F(7,360)
    return F(0)

def finite(n,edges):
    size=1<<n
    trans=[]
    for a in range(size):
        d={}
        for i in range(n):
            if a>>i&1:d[a^(1<<i)]=F(1)
        for i,j,c in edges:
            if a>>i&1 and not a>>j&1:
                b=a|(1<<j);d[b]=d.get(b,F(0))+c
        d[a]=-sum(d.values())
        trans.append(d)
    weights=[F(0)]*size;weights[-1]=F(1); u=[]
    for t in range(n+3):
        u.append(weights[0]/factorial(t))
        nxt=[F(0)]*size
        for a,c in enumerate(weights):
            if c:
                for b,d in trans[a].items():nxt[b]+=c*d
        weights=nxt
    assert u[:n]==[0]*n and u[n]==1
    summed=sum((e[2] for e in edges),F(0))
    v=sum((a[2]*b[2]*cov(a,b) for a in edges for b in edges),F(0))
    assert u[n+1]==-F(n,2)-summed/6
    assert u[n+2]-u[n+1]**2/2==F(n,24)+summed/12+v/2

def main():
    cases=torus=0
    for rates in ({},{1:F(2),-1:F(1,2)},{-1:F(4,3),1:F(7,4),3:F(5,3)},
                  {2:F(1,2),-2:F(3,5),-4:F(1,8)},{1:F(7)}, {-5:F(2),1:F(3)}):
        for n in range(1,7):
            e=[(i,i+d,c) for i in range(n) for d,c in rates.items() if 0<=i+d<n]
            finite(n,e)
            cases+=1
        for n in (13,17,23):
            e=[(i,(i+d)%n,c) for i in range(n) for d,c in rates.items()]
            v=sum(a[2]*b[2]*cov(a,b) for a in e for b in e)
            L=sum(rates.values(),F(0)); R=sum(a*rates.get(-d,0) for d,a in rates.items())
            S=sum(a*a for a in rates.values())
            assert v/n==L*L/180+(R+S)/90
            torus+=1
    print(f"{cases} exact finite-generator log-series checks through order 2")
    print(f"{torus} exact periodic covariance-sum controls")

if __name__=="__main__":
    main()
