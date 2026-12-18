from fractions import Fraction as F
from itertools import product
from math import atan, sqrt

n=0
for m in range(2,33):
    beta=F(4,m)
    projected=[1-F(1,m)]+[-F(1,m)]*(m-1)
    assert sum(projected)==0
    assert sum(x*x for x in projected)==1-F(1,m)
    gamma=4*sum(x*x for x in projected)
    assert gamma/beta==m-1
    for a,k in product(range(1,8),range(2,7)):
        a=F(a,7)
        assert beta*a*a*(1/a-1/(a*k)) + beta*a*a/(a*k)==beta*a
        n+=1
print(n,"exact projected gradient and ray resistance checks")

# The dimensionless reciprocal weight primitive has the stated
# derivative by algebraic simplification; numeric endpoints below
# are only positive controls, not rigorous approximations.
for m in range(2,33):
    for t in map(F,(1,2,5,11)):
        assert 1/t**2 - F(m-1)/(1+F(m-1)*t*t)==1/(t*t*(1+(m-1)*t*t))
    c=1-sqrt(m-1)*atan(1/sqrt(m-1))
    assert 0<c<1
print("124 exact reciprocal-weight decompositions and 31 positivity controls")
