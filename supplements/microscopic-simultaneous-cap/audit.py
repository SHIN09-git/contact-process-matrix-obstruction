from fractions import Fraction as F
from itertools import product
from math import comb,factorial

def main():
    tests=0
    paths=list(product((0,1),repeat=6))
    for x,y in product(paths,repeat=2):
        dx=sum(abs(a-b) for a,b in zip(x,y))
        assert dx>=abs(sum(x)-sum(y))
        tests+=1
    print(f"{tests} exact occupancy-duration contraction controls")
    for k in range(18):
        integral=sum((F((-1)**j*comb(k,j),k+j+1) for j in range(k+1)),F(0))
        assert integral/F(factorial(k)**2)==F(1,factorial(2*k+1))
        assert F(1,factorial(k)**2)<=F(1,factorial(k))
    print("18 exact occupation-simplex/Bessel coefficient controls")
    tests=0
    for c in (F(1,100), F(1,2),F(1),F(2),F(7,2),F(22),F(100)):
        mx=(max(c-1,0))**2/4
        for j in range(201):
            u=F(j,200);assert c*c*u*(1-u)-c*u<=mx
            tests+=1
        u=F(0) if c<=1 else (c-1)/(2*c)
        assert c*c*u*(1-u)-c*u==mx
    print(f"{tests} exact single-site bound controls")

if __name__=='__main__':main()
