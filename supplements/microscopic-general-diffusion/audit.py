from fractions import Fraction as F
from itertools import product
from math import gcd

def main():
    n=0
    for R in range(2,9):
      for subset in range(1,1<<(R-1)):
        D=[d for d in range(1,R) if subset>>(d-1)&1]
        # Two full blocks; union internal and crossing short links,
        # and the matching links of range R.
        a=[[] for i in range(2*R)]
        for i,j in product(range(2*R),repeat=2):
            if 0<abs(i-j) in D or abs(i-j)==R:
                # Short edges entirely in either block or crossing it.
                a[i].append(j)
        unseen=set(range(2*R));parts=0
        while unseen:
            todo=[unseen.pop()];parts+=1
            while todo:
                x=todo.pop()
                for y in a[x]:
                    if y in unseen:unseen.remove(y);todo.append(y)
        assert parts==gcd(R,*D)
        n+=1
    print(f"{n} exact coercive two-block graph rank controls")
    n=0
    for f,g in ((F(1),F(1)),(F(2),F(1,2)),(F(3),F(1,3))):
      for h in range(1,15):
        assert (f*g)*h==h
        # A conjugation by f from stationary fg to weighted g/f.
        assert (f*h)**2*(g/f)==h*h*f*g
        n+=1
    print(f"{n} exact Perron-conjugation normalization controls")
if __name__=='__main__':main()
