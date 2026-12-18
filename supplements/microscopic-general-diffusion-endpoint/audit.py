from fractions import Fraction as F
from itertools import product

def main():
    a=0
    for R in range(2,6):
      for x in product(range(-2,3),repeat=R-1):
        xi=[F(i,7) for i in x];xi.append(-sum(xi))
        for k in (F(1,3),F(1,2),F(3,5)):
            h=sum(z/(k*k+z*z) for z in xi)
            v=-sum(z**3/(k*k*(k*k+z*z)) for z in xi)
            assert h==v
            assert sum(F(2,R)/(k*k) for _ in xi)==2/(k*k)
            a+=1
    print(f"{a} exact transverse tilt cancellation and center variance controls")
    for x in (F(0), F(1,10), F(1,2), F(9,10)):
       for y in (F(0), F(1,10), F(1,2), F(9,10)):
           assert max(x,y)<=1-(1-x)*(1-y)<=x+y
    print("16 exact product kinetic symbol comparison controls")
if __name__=='__main__':main()
