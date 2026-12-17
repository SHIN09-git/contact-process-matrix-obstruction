from itertools import product
from math import factorial
from fractions import Fraction as F

def lattice(k,m):
    if not k:yield ();return
    for j in range(-m,m+1):
        for t in lattice(k-1,m-abs(j)):yield (j,)+t

def power_case(k,K):
    B=[K**i for i in range(k)]
    found={x for x in lattice(k,K+1) if any(x) and sum(a*b for a,b in zip(B,x))==0}
    predicted=set()
    for i in range(k-1):
        x=tuple(K if j==i else -1 if j==i+1 else 0 for j in range(k))
        predicted.update((x,tuple(-y for y in x)))
    assert found==predicted
    d=[sum(abs(x[i]) for x in found)//2 for i in range(k)]
    assert d==[K]+[K+1]*(k-2)+[1]
    m=F(sum(d),k)
    assert d[0]-m==F(K+1-k,k)
    return len(found)//2

def count_words(r):
    m=sum(map(abs,r)); words=0; rotset=set()
    symbols=tuple(i for i,x in enumerate(r) if x)
    a=list(map(abs,r))
    def go(P):
        nonlocal words
        if len(P)==m:
            words+=1;rotset.add(min(P[i:]+P[:i] for i in range(m)));return
        for i in symbols:
            if a[i]:
                a[i]-=1;go(P+(i,));a[i]+=1
    go(())
    exp=F(factorial(m-1))
    for j in r:exp/=factorial(abs(j))
    assert len(rotset)==exp and words==m*len(rotset)
    return len(rotset)

def main():
    n=0
    for k,K in product(range(2,7),range(2,8)):
        n+=power_case(k,K)
    print(f"30 exact geometric-support enumerations and {n} primitive relations")
    s=0
    for r in ((1,1,-1),(1,1,1,-1),(2,1,-1),(2,-3),(1,2,-3),(3,1,1,-1)):
        s+=count_words(r)
    print(f"{s} exact cyclic word classes across six relation patterns")
if __name__=='__main__':main()
