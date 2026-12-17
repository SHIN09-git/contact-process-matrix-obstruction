from fractions import Fraction as F
from itertools import product

def main():
    N=0
    # A stationary reversible two-increment test chain with spectral eigenvalue rho.
    for rho in (F(-3,4),F(-1,2),F(0),F(1,3),F(4,5)):
        h=lambda z:z/(1-rho)
        ph=lambda z:rho*h(z)
        for m in range(1,9):
            for Z in product((-1,1),repeat=m+1):
                D=sum(h(Z[j])-ph(Z[j-1]) for j in range(1,m+1))
                assert D+ph(Z[0])-ph(Z[-1])==sum(Z[1:])
                N+=1
        sigma=(1+rho)/(1-rho)
        assert sigma==h(1)**2-ph(1)**2 and sigma>0
    print(f"{N} exact martingale telescoping controls and 5 exact variance controls")
    N=0
    for i,j in product(range(-20,21),repeat=2):
        x,y=F(i,20),F(j,20)
        if x*y>0:continue
        assert abs(x+y)<=1
        N+=1
    print(f"{N} exact reflected anchor-retention controls")
if __name__=='__main__':main()
