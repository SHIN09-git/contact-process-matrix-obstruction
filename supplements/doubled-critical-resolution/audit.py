from fractions import Fraction as F
from engines import Engine
from functools import cache

def rho(s,t):
    return F(240*s**6-6976*s**5*t+20137*s**4*t**2+9778*s**3*t**3+881*s*s*t**4-240*t**6,163459296000)
def gamma(s,t):
    return -F(9792*s**7-73236*s**6*t+159667*s**5*t**2-56340*s**4*t**3+25295*s**3*t**4+89166*s*s*t**5+8976*s*t**6+9792*t**7,16672848192000)
def trim(P):
    P=list(map(F,P))
    while P and not P[-1]:P.pop()
    return P
def rem(A,B):
    A=trim(A);B=trim(B)
    while len(A)>=len(B):
        z=A[-1]/B[-1];q=len(A)-len(B)
        for i,b in enumerate(B):A[i+q]-=z*b
        A=trim(A)
    return A
def ev(P,x):return sum(F(c)*x**i for i,c in enumerate(P))

def algebra():
    Z=(3120,0,34929,-36434,8393,1800,-240)
    P=(-8433360,-9971520,-74485257,-17389696,64382679,-16720454,-4087344,389232,48960)
    remP=(52986960,-212160,624836607,-627653354,110787231,41593196)
    assert rem(P,Z)==[F(13*a,20) for a in remP]
    assert ev(Z,F(193,20))>0>ev(Z,F(483,50))
    assert 41593196*9**2-627653354>0
    assert 624836607*9-212160>0
    for x in map(F,[0,1,2,3,4,5,6,7,8]):
        A=-x*x/2245320-13*x**3/17962560+x**4/9729720
        C=-7*x*x/16679520-79*x**3/233513280
        k=(4*x*x-15*x-1)/130
        assert (A+C)*k*k/2-k*rho(x,1)+gamma(x,1)==ev(P,x)/14088556722240000
    print("exact positive ninth-order Schur correction at the unique critical ratio",flush=True)

def rates(s,t,m,d):
    m,d=F(m),F(d);x=m+d/2;y=m-d/2
    return (s*(1+x)/2,s*(1-x)/2,t*(1+y)/2,t*(1-y)/2)

def grid(n):
    for s in range(n+1):
      for t in range(n+1-s):yield s,t

if __name__=='__main__':
    algebra()
    with Engine() as E:
      @cache
      def q(s,t,m,d,h):return E.pressure(rates(s,t,m,d),h)[h]
      def derivative(s,t,m):
          d,e=F(1,4),F(1,2)
          x=(q(s,t,m,d,8)-q(s,t,m,-d,8))/(2*d)
          y=(q(s,t,m,e,8)-q(s,t,m,-e,8))/(2*e)
          return (x*e*e-y*d*d)/(e*e-d*d)
      n=0
      for s,t in grid(6):
        assert derivative(s,t,1)==rho(s,t),(s,t)
        if s+t<=4:assert derivative(s,t,F(1,2))*2==rho(s,t),(s,t)
        n+=1
      print(f"{n} exact eighth-order mixed-derivative rate grids, including 15 cubic-bias eliminations",flush=True)
      n=0
      for s,t in grid(7):
        b=q(s,t,0,0,9)
        assert q(s,t,1,0,9)-b==gamma(s,t),(s,t)
        if s+t<=5:assert 4*(q(s,t,F(1,2),0,9)-b)==gamma(s,t),(s,t)
        n+=1
      print(f"{n} exact ninth-order common-bias rate grids, including 21 quartic-bias eliminations",flush=True)
