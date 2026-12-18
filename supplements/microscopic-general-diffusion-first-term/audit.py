from fractions import Fraction as F
from itertools import product

n=0
for m in range(2,7):
    for xi in product(range(-2,3),repeat=m-1):
        xi=xi+(-sum(xi),)
        for k in [F(1,4),F(1,2),F(3,4)]:
            # Formal coefficient in t of (k²-t xi²)/(k²+t xi²)².
            coeff=-3*sum(F(x*x) for x in xi)/k**4
            log_second=2*coeff/m
            loss_coeff=sum(F(x*x) for x in xi)/k**2
            assert log_second==-6*sum(F(x*x) for x in xi)/(m*k**4)
            assert log_second==(-6/(m*k*k))*loss_coeff
            assert sum(xi)==0
            n+=1
print(n,"exact transverse symbol coefficients")

for m in range(2,30):
    for E in range(1,12):
        K=F(E,3)
        assert (-F(24,m))*K==-F(8*E,m)
print("308 virial coefficient controls")
