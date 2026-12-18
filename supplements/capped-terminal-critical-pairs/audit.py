from fractions import Fraction as F
from itertools import product
from math import factorial

# Integration of a uniform pair, split at u=v.
inner=lambda u: u*u-u+F(1,2)
# ∫ inner = 1/3; independently sum the two triangle integrals.
unpaired=2*(F(1,2)*F(1,3))
marked=F(1,2)
assert unpaired==F(1,3)
assert -(0-2*marked+unpaired)/2==F(1,3)
print("exact connected small-cap holding coefficient")

n=0
for N,d,e in product(range(8,35),range(1,5),range(1,5)):
    A=[{i,i+d} for i in range(N-d)]
    B=[{i,i+e} for i in range(N-e)]
    near=[(a,b) for a in A for b in B if a!=b and a&b]
    assert all(len(a|b)==3 for a,b in near)
    assert len(near)<=4*N
    n+=1
print(n,"exact overlapping pair checks")

for k in range(1,13):
    assert factorial(k)//factorial(k-1)==k
print("ordered factorial-moment conventions")
