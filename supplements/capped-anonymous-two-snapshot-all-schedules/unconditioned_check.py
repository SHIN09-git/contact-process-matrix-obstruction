from fractions import Fraction as F
def integrate(poly,a,b):
    c=l=F(0)
    for e,v in poly.items():
        if e==-1:
            assert b==2*a
            l+=v
        else:
            c+=v*(F(b)**(e+1)-F(a)**(e+1))/(e+1)
    return c,l
def combine(*terms):
    return tuple(sum(x*y[i] for x,y in terms) for i in (0,1))
def check(u,v):
    p,q=F(1,2)**u,F(1,2)**v
    early={}
    for a,b in [(v,1),(0,-1),(v-u,-1),(-u,1)]:
        early[a-1]=early.get(a-1,0)+b
    A=integrate(early,1,2)
    d=8*p*p
    I=integrate({v-u-1:F(-5),v-1:d},2,4)
    J=integrate({-u-1:F(-5),-1:d},2,4)
    return combine((1,A),(q*q*(-(1-q)+8*q),I),(-8*q*q,J)),combine(((1-q)*q*q,I))
a,ar=check(1,2)
b,br=check(2,1)
assert a==(F(57,32),-2) and b==(F(51,32),-2)
assert ar==(F(3,32),0) and br==(F(-1,32),0)
D=combine((br[0],a),(-ar[0],b))
assert D==(F(-105,512),F(1,4)) and D[0]+F(3,4)*D[1]<0
print(a,ar,b,br,D)
def det(a):
    return (a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]))
from itertools import combinations
grid=[F(i,17) for i in range(1,17)]
for p,q,r in combinations(grid,3):
    assert det([[1-x,x-x*x,x*x] for x in [p,q,r]])==(q-p)*(r-p)*(r-q)
print("560 exact three-form Vandermonde checks")
