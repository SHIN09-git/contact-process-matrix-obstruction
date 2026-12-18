from fractions import Fraction as F
from itertools import product

def row(r, b, x, y):
    z=x+y
    return (r(z)-r(y))*b(x)+(r(x)-r(z))*b(y)+(r(x)-r(y))*b(z)

def vertices(r,b,x,y):
    s=(0,x,x+y)
    return sum(sum(r(abs(j-i)) for j in s if j!=i)*
               sum((1 if j>i else -1)*b(abs(j-i)) for j in s if j!=i)
               for i in s)

n=0
for x,y,t in product(range(1,8),range(1,8),range(4)):
    r=lambda j:F((j*j+t)%9, j+3)
    b=lambda j:r(j)*F((3*j+t)%7-3,3)
    assert row(r,b,x,y)==vertices(r,b,x,y)
    n+=1
print(n, "vertex-to-triple exact checks")

n=0
for d in range(1,9):
    delta=F(1,2**d)
    r=lambda j: F(1) if j==1 else delta/F(2**(j-1))
    b=lambda j: int(j==1)*2
    for x,y in product(range(1,15), repeat=2):
        assert abs(row(r,b,x,y))<=2*delta
        n+=1
print(n,"infinite-tail instability finite-grid checks")
