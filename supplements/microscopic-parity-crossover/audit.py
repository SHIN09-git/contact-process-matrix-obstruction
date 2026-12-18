from fractions import Fraction as F
from itertools import product

def main():
    grid=[F(x,3) for x in range(-5,6)]
    n=0
    for x,y,p,q in product(grid,repeat=4):
        v=abs(y-p)-(abs(y-x)+abs(q-p))/2
        assert abs(v)<=(abs(p-x)+abs(q-y))/2
        n+=1
    print(f"{n} exact nonsymmetric-to-symmetric pair-edge comparison controls")
    # In coordinates u=(x+y)/2, v=x-y, the gradient quadratic
    # with coefficient 4 is 2 du²+8 dv².
    n=0
    for a,b in product(grid,repeat=2):
        assert 4*((a/2+b)**2+(a/2-b)**2)==2*a*a+8*b*b
        n+=1
    print(f"{n} exact center/difference kinetic form controls")
    # On the half-line -8 d²/dv² + alpha*v, v=2 alpha^(-1/3)z.
    for a in (1,8,64,125):
        p=next(i for i in range(1,10) if i**3==a)
        l=F(2,p)
        assert 8/l**2==a*l==2*p*p
    print("4 exact Airy scaling controls")
if __name__=='__main__':main()
