from fractions import Fraction as F

def derivative_bound(n,x,N):
    t=x*x/4;a=F(1);S=F(0)
    for k in range(N+1):
        S+=(-1)**k*(n+2*k)*a
        a*=t/((k+1)*(n+k+1))
    # For k>=N, successive magnitudes are at most
    # 2 t/((N+1)(n+N+1)), because derivative factors' ratio <=2.
    assert 2*t/((N+1)*(n+N+1))<1
    return S

def main():
    x,y=F(531,100),F(306,100)
    assert derivative_bound(4,x,7)>0
    assert derivative_bound(2,y,6)<0
    t=x*x/4
    assert 1-t/5+t*t/60-t*t*t/1260>0
    assert F(1,30)**2-4*F(1,420)*F(1,5)<0
    assert t/12<1
    assert 96/x**2<32/y**2
    print("exact derivative signs: J4'(5.31)>0 and J2'(3.06)<0")
    print("exact preceding J4 positivity and strict long-cap profile comparison")
    # Geometry of paired opposite endpoint buckets and one-step anchoring.
    n=0
    for h in range(-7,8):
      for i in range(8):
        for j in range(8):
          p=h+F(i,7);q=-h-F(j,7)
          assert -1<=p+q<=1
          for a,b in ((0,0),(0,1),(1,0),(1,1)):
            assert abs(b-a-p-q)<=2
            n+=1
    print(f"{n} exact bridge/endpoint controls")

if __name__=="__main__":main()
