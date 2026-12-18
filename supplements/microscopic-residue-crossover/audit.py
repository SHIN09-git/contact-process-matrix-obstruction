from fractions import Fraction as F
from itertools import product
from math import gcd

def components(R,D):
    seen=set();out=[]
    for i in range(R):
      if i in seen:continue
      stack=[i];seen.add(i);S=[]
      while stack:
        x=stack.pop();S.append(x)
        for d in D:
          for y in ((x+d)%R,(x-d)%R):
            if y not in seen:seen.add(y);stack.append(y)
      out.append(S)
    return out

def main():
    count=0
    for R in range(2,12):
      for k in range(1,1<<(R-1)):
        D=[d for d in range(1,R) if k>>(d-1)&1]
        g=gcd(R,*D);C=components(R,D)
        assert len(C)==g and all(len(x)==R//g for x in C)
        w=[0]*R
        for d in D:
          for i in range(R-d,R):
            w[i]+=1;w[i+d-R]+=1
        assert max(w)<=2*len(D)
        count+=1
    print(f"{count} exact residue Cayley decompositions and boundary multiplicity controls")
    count=0
    for m in range(2,8):
      for signs in product((-1,0,1),repeat=m):
        mu=F(sum(signs),m)
        rel=sum((F(x)-mu)**2 for x in signs)
        assert rel+m*mu*mu==sum(x*x for x in signs)
        count+=1
    print(f"{count} exact mean/transverse kinetic splitting controls")
if __name__=='__main__':main()
