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
def add(poly,e,v):
    poly[e]=poly.get(e,0)+v
def check(u,v):
    p,q=F(1,2)**u,F(1,2)**v
    early={}
    for j,r in [(v,1),(0,-1),(v-u,-1),(-u,1)]:add(early,j-1,r)
    A=integrate(early,1,2)
    c=6*p*p+8*(p*p-p**3)
    I=integrate({v-u-1:F(-6),v-1:c},2,4)
    J=integrate({-u-1:F(-6),-1:c},2,4)
    end={}
    for j,r in [(-u,1),(0,-p**3),(v-u,-q**3),(v,q**3*p**3)]:add(end,j-1,64*q**3*r)
    K=integrate(end,4,8)
    D=8*(1-q)+6
    return combine((1,A),(q*q*(-(1-q)+q*D),I),(-q*q*D,J),(1,K)),combine((q*q*(1-q)**2,I))
a,ar=check(1,2);b,br=check(2,1)
assert a==(F(85,32),-3) and b==(F(77,32),-3)
assert ar==(F(27,256),0) and br==(0,0)
assert b[0]+b[1]*F(3,4)>0
print(a,ar,b,br)
