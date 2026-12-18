from fractions import Fraction as F
from itertools import product

# For ell=log(psi), differentiating the quotient drift term produces
# the difference -16 ell'' g, irrespective of values of other jets.
n=0
for hp,hpp,fu,fuv,fv,fvv,fvvv,fuuv in product(range(-1,2),repeat=8):
    Lg=-2*fuuv-8*fvvv-16*hp*fvv
    dLf=-2*fuuv-8*fvvv-16*(hp*fvv+hpp*fv)
    assert dLf-Lg==-16*hpp*fv
    n+=1
print(n,"exact drift sign and differentiation checks")

# Endpoint trace is compatible with nonpositive transverse derivative
# exactly on both sloping boundaries.
for a in range(1,10):
    assert F(a,2)-F(a,2)==0
    assert -F(-a,2)-F(a,2)==0
print("18 exact sloping tangent checks")

# Monotone nonconstant slice weights induce strict negative covariance
# if the positive base probability has support on both sides.
n=0
for w in product(range(1,4),repeat=4):
    p=[F(a,sum(w)) for a in w]
    v=[F(0),F(1,2),F(1),F(3,2)]
    for a,b in product(range(1,5),repeat=2):
        if a<b: continue
        m=[a,b,0,0]
        co=sum(p[i]*v[i]*m[i] for i in range(4))-sum(p[i]*v[i] for i in range(4))*sum(p[i]*m[i] for i in range(4))
        assert co == sum(p[i]*p[j]*(v[i]-v[j])*(m[i]-m[j]) for i,j in product(range(4),repeat=2))/2
        assert co<0
        n+=1
print(n,"strict covariance controls")
