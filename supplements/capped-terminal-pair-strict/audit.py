from fractions import Fraction as F
from itertools import product

n=0
for a,b,c,x,y,w in product(range(1,5),range(1,5),range(1,5),range(3),range(3),range(3)):
    abc=a*b*c
    d=a*b
    qik=a*c+x
    qjk=b*c+y
    qijk=abc+b*x+a*y+F(x*y,1+c)+w
    assert (1+c)*(d+qijk)-(a+qik)*(b+qjk)==(1+c)*w
    s=qijk-b*qik-a*qjk+a*b*c
    assert s==F(x*y,1+c)+w
    n+=1
print(n,"exact odds-at-equality controls")

n=0
for a,b,d,li,lj,out,bi in product(range(3),range(3),range(3),range(1,3),range(1,3),range(2),range(2)):
    r=out+bi
    from_q= -(2+li+lj-r)*d+(2+li+lj)*a*b+out*a+bi*b
    d0=d-a*b
    assert from_q==-(2+li+lj-r)*d0+r*a*b+out*a+bi*b
    n+=1
print(n,"exact two-site normalized flow checks")
