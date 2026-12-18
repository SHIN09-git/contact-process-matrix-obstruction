from fractions import Fraction as F
from itertools import permutations, product

def determinant(A):
    n=len(A); total=F()
    for p in permutations(range(n)):
        term=(-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
        for i in range(n):
            term*=A[i][p[i]]
        total+=term
    return total

for n in range(2,7):
    for forward,slow,s in product((F(1,3),F(2,5)),(F(1,7),F(1,4)),(F(1,2),F(5,4))):
        A=[[s*(i==j) for j in range(n)] for i in range(n)]
        for i in range(n-1):
            A[i][i+1]=-forward
        A[-1][0]=-slow
        assert determinant(A)==s**n-forward**(n-1)*slow
print("40 exact serial-cycle characteristic determinant checks")

# Common anchor 0, one length-three and one length-four return.
# Forward rates both 1, closure weights a*t^12 and b*t^16.
# Under s=z*t^4, the two cycles have equal ratio (4/3 when T=t^3).
for a,b,t,z in product((F(1),F(2),F(3)),(F(1),F(2)),(F(1,2),F(1,3)),(F(1),F(3,2))):
    s=z*t**4
    A=[[s*(i==j) for j in range(6)] for i in range(6)]
    for i,j,c in ((0,1,1),(1,2,1),(2,0,a*t**12),(0,3,1),(3,4,1),(4,5,1),(5,0,b*t**16)):
        A[i][j]-=c
    assert determinant(A)==s**2*t**16*(z**4-a*z-b)
print("24 exact coupled-feedback characteristic determinant checks")
