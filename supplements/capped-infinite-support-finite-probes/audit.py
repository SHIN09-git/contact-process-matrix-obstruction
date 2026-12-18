from fractions import Fraction as F
from math import lcm
from itertools import product

def row(r,x,y,n):
    z=x+y
    a=[F(0)]*(n+1)
    a[x]+=r[z]-r[y]
    a[y]+=r[x]-r[z]
    a[z]+=r[x]-r[y]
    return a

def echelon(r):
    n=len(r)-1
    piv={}
    for x in range(1,n+1):
        for y in range(x,n+1-x):
            a=row(r,x,y,n)
            a=[v if r[i] else F(0) for i,v in enumerate(a)]
            for p in sorted(piv):
                if a[p]: a=[v-a[p]*w for v,w in zip(a,piv[p])]
            p=next((i for i,v in enumerate(a) if v),None)
            if p is not None: piv[p]=[v/a[p] for v in a]
    return len(piv)

r=[F(0)]+[F(1,2**i) for i in range(1,7)]
assert echelon(r)==6
r=[F(0)]+[F(1,(i+1)**2) for i in range(1,7)]
assert echelon(r)==6
r=[F(0)]+[F(3,7)**(i//3) for i in range(1,8)]
assert echelon(r)==7
r=[F(0)]+[F(i,7) if i%2 else F(0) for i in range(1,12)]
assert echelon(r)==6
print("four full-rank exact prefix checks")

n=0
for x,v,y in product(range(1,10),range(1,10),range(20,26)):
    p=lcm(x,v)
    if (p//x-p//v)%2!=1: continue
    r=lambda j:F(1,j+1)
    for k,t in [(x,F(3,7)),(v,F(-5,11))]:
        c=F(-13,23)
        initial=c
        for j in range(y,y+p,k):
            c=-(r(k)-r(j+k))/(r(k)-r(j))*(c+t*r(j))-t*r(j+k)
        s=(-1)**(p//k)
        B=(r(k)-r(y+p))/(r(k)-r(y))
        assert c+t*r(y+p)==s*B*(initial+t*r(y))
        n+=1
print(n,"opposite-parity path telescope checks")

for M in range(1,20):
    r=[F(0),F(1)]+[F(0)]*(M-1)
    assert echelon(r)==0
print("19 delayed-support rank failures")
