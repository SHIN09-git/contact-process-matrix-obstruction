from fractions import Fraction as F
from math import factorial
from collections import defaultdict
from itertools import combinations,product
from functools import cache

@cache
def jet(S,rates,h=3):
    n=len(S);M=n+h;D={frozenset(S):F(1)};out=[]
    for q in range(M+1):
        if q>=n:out.append(D.get(frozenset(),0)/factorial(q))
        if q==M:break
        E=defaultdict(F)
        for A,v in D.items():
            if not v:continue
            rem=M-q-1;z=F(0)
            for u in A:
                z+=1
                if len(A)-1<=rem:E[A-{u}]+=v
                for d,w in rates:
                    if u+d not in A:
                        z+=w
                        if len(A)+1<=rem:E[A|{u+d}]+=w*v
            if len(A)<=rem:E[A]-=z*v
        D=E
    assert out[0]==1
    return out

def log(V):
    E=[F(0)]
    for k in range(1,len(V)):
        E.append(V[k]-sum((j*E[j]*V[k-j] for j in range(1,k)),F(0))/k)
    return E

triple={0,1,3}
EE=(0,1,2,3)
@cache
def local(S,x,y,reflect,kill):
    f=lambda z:F(1+(-z if reflect else z),2)
    q=(f(x),f(y),f(y))
    from collections import Counter
    n=len(S);H=4
    A={frozenset(S):F(1)}
    vals=[]
    for k in range(n+H+1):
        if k>=n:vals.append(F(A.get(frozenset(),0),factorial(k)))
        if k==n+H:break
        B=defaultdict(F)
        for a,w in A.items():
            if not w:continue
            diag=len(a)
            for i in a:
                B[a-{i}]+=w
                for d in (-1,1):
                    j=i+d
                    if j in EE and j not in a:
                        v=q[min(i,j)] if j>i else 1-q[min(i,j)]
                        diag+=v
                        if not kill:B[a|{j}]+=w*v
            B[a]-=diag*w
        A=B
    assert vals[0]==1
    return log(vals)[4]

def odd(x,y):
    out=F(0)
    for k in range(4):
      for V in combinations(sorted(triple),k):
        s=(local(V,x,y,False,False)-local(V,x,y,False,True))-(local(V,x,y,True,False)-local(V,x,y,True,True))
        out+=(-1)**(3-k)*s
    return out

def run():
    allrates=(
        ((1,F(1)),),
        ((-2,F(1,3)),(-1,F(7,2)),(1,F(1,4)),(2,F(9,5))),
        ((-3,F(1)),(-1,F(2)),(1,F(1,3)),(3,F(4,5))),
        ((-4,F(3,5)),(-2,F(2)),(1,F(1)),(2,F(1,2)),(4,F(8,5))),
        ((-6,F(1,2)),(-3,F(1,3)),(3,F(4,3)),(6,F(3,2))),
    )
    n=0; k=0; h4=0
    for rates in allrates:
      W=dict(rates)
      def r(d):return W.get(d,0)+W.get(-d,0) if d else 0
      def b(d):return W.get(d,0)-W.get(-d,0) if d else 0
      L=sum(W.values())
      for S in ((),(0,),(0,1),(0,2),(0,1,2),(0,1,3),(0,2,3),(0,1,4),(0,2,5),
                (0,3,6),(0,1,2,4),(0,1,4,7),(0,1,2,6,7)):
        if not S:continue
        A=jet(S,rates);B=jet(tuple(sorted(-i for i in S)),rates)
        assert A[1]==-len(S)*(1+L)/2+sum((r(j-i) for i,j in combinations(S,2)),F(0))/3
        assert A[:3]==B[:3]
        E=sum((sum(r(k-i) for k in S)*sum(b(j-i) for j in S) for i in S),F(0))
        assert A[3]-B[3]==E/18,(S,rates,A[3]-B[3],E/18)
        n+=1
      R=max(map(abs,W))
      for d in range(1,R):
         S=(0,d,d+R)
         val=jet(S,rates)[3]-jet(tuple(sorted(-i for i in S)),rates)[3]
         assert val==(r(d)*b(R)-r(R)*b(d))/18
         k+=1
      for d in range(1,R+1):
         S=(0,d,d+2*R)
         A=jet(S,rates,4);B=jet(tuple(sorted(-i for i in S)),rates,4)
         assert A[:4]==B[:4] and A[4]-B[4]==-r(d)*r(R)*b(R)/315
         h4+=1
    print(f"{n} exact arbitrary-set first and antisymmetric third generator jets")
    print(f"{k} exact highest-distance third-jet sentinel triple controls")
    print(f"{h4} exact unrestricted fourth-jet sentinel triple controls")
    for x,y in product((F(0),F(1,2),F(1)),repeat=2):
        assert odd(x,y)==-y/315
    print("9 exact isolated-path Möbius controls, including 3 unisolvent odd coefficients")
if __name__=='__main__':run()
