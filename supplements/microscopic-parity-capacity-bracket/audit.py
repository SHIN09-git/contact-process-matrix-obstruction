from fractions import Fraction as F
from collections import defaultdict
from math import comb

# h coefficients keyed by (power of s,power of z).
h={(0,0):F(1),(3,0):F(-28,5),(4,0):F(36,5),(5,0):F(-13,5),
   (3,1):F(7,5),(4,1):F(-23,10),(5,1):F(9,10)}
dh={(i-1,j):i*v for (i,j),v in h.items() if i}
dcomb={(i,j):(i+j)*v for (i,j),v in h.items() if i+j}
a=defaultdict(F)
for d,offset in [(dh,0),(dcomb,4)]:
    for (i,j),v in d.items():
        for (k,l),w in d.items():
            a[j+l]+=v*w/(1+i+k-offset)
assert dict(a)=={0:F(47156,7875),1:F(-652,375),2:F(3197,10500)}
print("exact primal polynomial integral")

# P(E) after clearing the positive denominator of 41/10-Q(h)/m1.
P=[1150128,-604233,F(41,10)*275625-1650460,383376,-57546]
def coeff(point,step):
    return [sum(P[k]*comb(k,j)*point**(k-j)*step**j
                for k in range(j,5)) for j in range(5)]
for i in range(25):
    A=coeff(F(9,5)+F(i,100),F(1,100))
    B=[sum(A[j]*F(comb(k,j),comb(4,j)) for j in range(k+1))
       for k in range(5)]
    assert min(B)>0
print("125 positive rational Bernstein controls")

Hi=F(41,20);Lo=F(9,5)
assert (1+Lo)**2<8
assert 6/F(314,100)<(Hi-F(2,3))**2
assert (F(8,3)+(16*Hi**3+168)/420)/3 + F(1,3)+F(1,5) < F(5,3)
for e in [Lo,F(2),Hi]:
    m1=F(2,3)*e
    m2=(4*e*m1+8/e)/5
    m3=(6*e*m2+24)/7
    m4=(8*e*m3+96*m1)/9
    k3=(e*m3-m4)/8+3*m1
    assert m3==(16*e**3+168)/35
    assert 4*k3-4*m1==m1*(F(8,3)+(16*e**3+168)/420)
    R=a[0]+a[1]*m2/m1+a[2]*m3/m1
    numer=57546*e**4-383376*e**3+1650460*e**2+604233*e-1150128
    assert R==numer/(275625*e**2)
i=lambda power:F(2)**(power-1)/(power-1)
assert i(2)-i(3)+i(4)/4==F(2,3)
assert i(4)/4==F(2,3)
assert i(6)/4==F(8,5)
assert i(2)-i(3)/2==1
print("exact ODE moment, elementary energy, and dual checks")
