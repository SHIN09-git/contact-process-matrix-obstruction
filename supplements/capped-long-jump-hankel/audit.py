from fractions import Fraction as F
from itertools import combinations
from math import comb

def direct(n,r):
    vals=[F(0)]*(n+1)
    S=set(range(n))
    for j in range(n+1):
        for m in combinations(S,j):
            A=set(m)
            vals[j]+=j+sum(w for x in A for d,w in r.items() if x+d not in A)
    return -sum(v/comb(n,j) for j,v in enumerate(vals))/(n+1)

def det(A):
    if not A:return F(1)
    return sum((-1)**j*a*det([r[:j]+r[j+1:] for r in A[1:]]) for j,a in enumerate(A[0]))

def main():
    R=({1:F(1)},{2:F(1)},{-1:F(1,2),1:F(1,3),2:F(7,5)},
       {-5:F(3,8),2:F(4,7),5:F(8,11)},{-1:F(2),3:F(9,8),7:F(3)},
       {-3:F(2),3:F(2)},{-2:F(1,2),-1:F(1,2),1:F(1,2),2:F(1,2)})
    n=0; q=0
    for lam in R:
      r={d:lam.get(d,F(0))+lam.get(-d,F(0)) for d in range(1,8)}
      a=sum(r.values());M=max(d for d in r if r[d])
      V=[]
      for l in range(15):
        d=direct(l,lam)
        expect=-F(l,2)-l*a/6-sum(w*min(l,k) for k,w in r.items())/3
        assert d==expect
        V.append(d); n+=1
      for k in range(1,M+1):
        s=M-k
        A=[[V[s+i+j]-2*V[s+1+i+j]+V[s+2+i+j] for j in range(k)] for i in range(k)]
        assert A==[[r.get(s+1+i+j,0)/3 for j in range(k)] for i in range(k)]
        assert det(A)==(-1)**(k*(k-1)//2)*(r[M]/3)**k
        q+=1
    print(f"{n} exact first-jet tests by independent generator diagonals")
    print(f"{q} exact finite-range anti-triangular contrast determinants")
    print("all s=R-2, d=3 cases with R>=2 give a negative leading square")

if __name__=='__main__':main()
