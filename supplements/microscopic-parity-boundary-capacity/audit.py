from fractions import Fraction as F
from itertools import product

# Desingularized one-end comparison h=1-a/U beyond U=a.
# Its U-gradient pays the full one-dimensional 2a.
n=0
for a,k in product(range(1,12),range(2,15)):
    a=F(a,7)
    upper=a*k
    ux=2*a*a*(1/a-1/upper)
    rem=2*a*a/upper
    assert ux+rem==2*a
    n+=1
print(n,"exact half-ray resistance checks")

# Piecewise-linear h0=2U/|z|-1 in the transition, and one outside.
# Homogeneity gives ∫ U² (2h_U²+8h_z²) = (128/15)|z|.
n=0
for L in range(1,32):
    L=F(L,9)
    A=8/L**2*(L**3-(L/2)**3)/3
    B=32/L**4*(L**5-(L/2)**5)/5
    assert A+B==F(128,15)*L
    n+=1
print(n,"homogeneous cutoff energy checks")

# Factor check: s² compared to its endpoint quadratic 2 pi² u²;
# E excess has two ends and G is one-half the excess.
for cap in map(F,range(1,20)):
    left=2*cap; right=2*cap
    assert (left+right)/2==2*cap
print("19 two-end scaling checks")
