from fractions import Fraction as F
from itertools import product
from math import comb

def main():
    n=0
    for a,b,c,d in product(range(1,5),repeat=4):
        x=(a,b,c,d)
        for p in (F(0),F(1,8),F(1,2),F(3,4),F(1)):
            raw=(1-p)*x[0]+p*x[-1]
            raw+=sum(p*max(a-b,0)+(1-p)*max(b-a,0) for a,b in zip(x,x[1:]))
            direct=F(x[0]+x[-1]+sum(abs(a-b) for a,b in zip(x,x[1:])),2)
            assert raw==direct
            n+=1
    print(f"{n} exact unrestricted boundary-gauge controls")
    # Finite measure covariance/Gram control: Cauchy--Binet gives
    # the sum of positive Vandermonde terms for shifted moments.
    eigen=[F(1,1+i*i) for i in range(1,8)]
    w=[F(1,j+1) for j in range(len(eigen))]
    from functools import cache
    @cache
    def moment(k):return sum(v*a**k for a,v in zip(eigen,w))
    def det(A):
        if not A:return F(1)
        return sum((-1)**j*a*det([r[:j]+r[j+1:] for r in A[1:]]) for j,a in enumerate(A[0]))
    from itertools import combinations
    n=0
    for d in range(1,6):
      for s in range(5):
        A=[[moment(s+i+j) for j in range(d)] for i in range(d)]
        R=F(0)
        for ix in combinations(range(len(eigen)),d):
          B=F(1)
          for j in ix:B*=w[j]*eigen[j]**s
          for i,j in combinations(ix,2):B*=(eigen[i]-eigen[j])**2
          R+=B
        assert det(A)==R and R>0
        n+=1
    print(f"{n} exact shifted-moment Gram controls")
if __name__=='__main__':main()
