from fractions import Fraction as F
from itertools import product
from functools import cache
from sparse import jet

def rates(x,y,s,t):
    x,y=F(x),F(y)
    return ((-1,s*(1-x)/2),(1,s*(1+x)/2),(-2,t*(1-y)/2),(2,t*(1+y)/2))

def trim(P):
    P=list(P)
    while P and P[-1]==0:P.pop()
    return P

def rem(P,Q):
    P=trim(map(F,P));Q=trim(map(F,Q))
    while len(P)>=len(Q):
        z=P[-1]/Q[-1];i=len(P)-len(Q)
        for j,a in enumerate(Q):P[i+j]-=z*a
        P=trim(P)
    return P

@cache
def J(n,s,t,x,y,h):return jet(tuple(range(n)),rates(x,y,s,t),h)
def diff(n,s,t,x,y,h):
    return tuple(a-b for a,b in zip(J(n,s,t,x,y,h),J(n,s,t,0,0,h)))

def checks():
    N=K=0
    for n in range(1,5):
      h=7 if n==1 else 5
      de=h-2
      for s in range(de+1):
        for t in range(de+1-s):
          for x,y in ((1,0),(0,1),(1,1)):
            D=diff(n,s,t,x,y,h)
            u=(x-y)**2;v=y*(x-y)
            if n==1: val=F(s*s*t*t,2016)*u
            else:
                c={2:F(s*t*t,252),3:F(s*t*t,224),4:F(37*s*t*t,9072)}[n]
                a=0 if n==2 else F(s*s*t,2016)
                val=a*u+(a-c)*v
            assert D[:h]==(0,)*h and D[h]==val,(n,s,t,x,y,D,val)
            N+=1
      h=8 if n==1 else 6
      de=h-2
      for s in range(de+1):
        for t in range(de+1-s):
          for x in (F(1),F(1,2)) if n==1 else (F(1),):
            D=diff(n,s,t,x,x,h)
            B={1:F(0),2:-F(s*t*(4*s*s-15*s*t-9*t*t),20160),
                 3:F(s*(4*s**3-55*s*s*t+77*s*t*t+138*t**3),181440),
                 4:F(s*(20*s**3-219*s*s*t+281*s*t*t+534*t**3),907200)}[n]
            assert D[:h]==(0,)*h and D[h]==x*x*B
            K+=1
    print(f"{N} exact first directional jet/rate-grid controls")
    print(f"{K} exact common-bias higher-jet/rate-grid controls")
    nn=0
    for s in range(5):
      for t in range(5-s):
        for x,y in ((1,0),(0,1),(1,1),(1,-1),(1,F(1,2))):
            assert diff(1,s,t,x,y,8)[8]==4*diff(1,s,t,F(x,2),F(y,2),8)[8]
            nn+=1
    print(f"{nn} exact degree-eight quartic cancellation controls for the singleton")
    P=[-375,518,-19,4];Q=[-942,2897,-403,20]
    z=rem(Q,P);w=rem(P,z);r=rem(z,w)
    assert r==[F(570459388802688,583062052225)]
    for s,t in ((1,1),(1,4),(4,1),(6,9),(9,6)):
        k2=-F(s*t*(4*s*s-15*s*t-9*t*t),20160)
        k3=F(s*(4*s**3-55*s*s*t+77*s*t*t+138*t**3),181440)
        k4=F(s*(20*s**3-219*s*s*t+281*s*t*t+534*t**3),907200)
        assert k3-F(9*t-s,8*t)*k2==-F(s*sum(P[i]*s**i*t**(3-i) for i in range(4)),1451520)
        assert k4-(F(37,36)-F(s,8*t))*k2==-F(s*sum(Q[i]*s**i*t**(3-i) for i in range(4)),7257600)
    print("exact non-common-zero check of the adjusted cubic polynomials")
if __name__=='__main__':checks()
