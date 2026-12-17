from fractions import Fraction as F
from itertools import product

def forward(r,b):
    R=len(r)-1;h=r[R];z=b[R]
    return r[1:],tuple(r[d]*z-h*b[d] for d in range(1,R)),h*h*z

def inverse(U):
    r,V,W=U; h=r[-1];z=W/(h*h)
    return r,tuple((r[d]*z-V[d])/h for d in range(len(V)))+(z,)

def main():
    n=0
    for r in ((F(1),),(F(1,3),F(2)),(F(1),F(0),F(7,3)),(F(0),F(0),F(1,7))):
        rr=(F(0),)+r
        for X in product((F(-1),F(0),F(1,2),F(1)),repeat=len(r)):
            b=tuple(m*x for m,x in zip(r,X))
            assert inverse(forward(rr,(F(0),)+b))==(r,b)
            n+=1
    print(f"{n} exact limiting-triangular inverse controls")
    # The noise conversion is worst at the fourth jet of a triple.
    for T in (F(1,100),F(1,3),F(1,2),F(1)):
        for p in (3,6,7):assert T**(-p)<=T**-7
    print("12 exact one-time raw-to-jet noise scaling controls")
if __name__=='__main__':main()
