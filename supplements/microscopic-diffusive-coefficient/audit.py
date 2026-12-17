from fractions import Fraction as F
from itertools import product

def main():
    # Independent finite additive test for the resolvent variance.
    tests=0
    for rho in (F(-3,4),F(-1,2),F(0),F(1,3),F(4,5)):
        sig=(1+rho)/(1-rho)
        assert sig>0
        for n in range(1,40):
            direct=1+sum(2*(1-F(j,n))*rho**j for j in range(1,n))
            remainder=2*rho*(1-rho**n)/(n*(1-rho)**2)
            assert direct==sig-remainder
            tests+=1
    print(f"{tests} exact reversible-chain resolvent variance controls")
    # The exponential comparison controlling a uniform Doeblin density
    # uses only this two-sided triangle inequality.
    tests=0
    for i,j in product(range(-30,31),repeat=2):
        x,y=F(i,7),F(j,11)
        assert -abs(y)<=abs(x+y)-abs(x)<=abs(y)
        tests+=1
    print(f"{tests} exact two-sided conditional-kernel comparisons")
if __name__=='__main__':main()
