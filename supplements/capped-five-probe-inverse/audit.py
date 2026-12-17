from fractions import Fraction as F
from sparse import jet
from functools import cache

@cache
def D(s,t,x,y,h):
    def r(x,y):return ((-1,s*(1-x)/2),(1,s*(1+x)/2),(-2,t*(1-y)/2),(2,t*(1+y)/2))
    X=jet(tuple(range(5)),r(F(x),F(y)),h)
    Z=jet(tuple(range(5)),r(F(0),F(0)),h)
    return tuple(a-b for a,b in zip(X,Z))

def main():
    a=b=0
    for s in range(4):
      for t in range(4-s):
        for x,y in ((1,0),(0,1),(1,1)):
            u=(x-y)**2;v=y*(x-y);p=F(s*s*t,2016);q=F(37*s*t*t,9072)
            J=D(s,t,x,y,5)
            assert J[:5]==(0,)*5 and J[5]==p*u+(p-q)*v
            a+=1
    for s in range(5):
      for t in range(5-s):
        J=D(s,t,1,1,6)
        K=F(220*s**4-2409*s**3*t+3663*s*s*t*t+5938*s*t**3+220*t**4,9979200)
        compare=F(s*(20*s**3-219*s*s*t+281*s*t*t+534*t**3),907200)
        assert J[:6]==(0,)*6 and J[6]==K
        assert K-compare==F(t*t*(143*s*s+16*s*t+55*t*t),2494800)
        b+=1
    print(f"{a} exact length-five first-jet controls")
    print(f"{b} exact length-five common-bias jets and strictly positive residual formula")
if __name__=='__main__':main()
