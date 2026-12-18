from itertools import product
from fractions import Fraction as F
from math import comb,ceil
def count(n,m,b):
    A=B=0
    hist={}
    for w in product(range(n+1),repeat=m):
        if 0 in w and any(w[w.index(0)+1:]): continue
        L=sum(abs(x-y) for x,y in zip((n,)+w,w))
        hist[L]=hist.get(L,0)+1
        q=ceil(b-F(L,2))
        if q>0:
            A+=comb(m+q-1,m)
            B+=q
    assert all(k <= 2**m*comb(L+m-1,m-1) for L,k in hist.items())
    return A,B
for n in (8,16,32,64,128):
    def threshold(k):
        lo,hi=0,8*n
        while lo+1<hi:
            j=(lo+hi)//2
            if count(n,2,F(j,2))[k]<n*n: lo=j
            else: hi=j
        assert count(n,2,F(lo,2))[k]<n*n<=count(n,2,F(hi,2))[k]
        return lo
    u,v=threshold(0),threshold(1)
    assert u<=v
    print(f'n={n}: max checked beta={u}/2 unrestricted, {v}/2 fixed ratio; counts={count(n,2,F(u,2))} and {count(n,2,F(v,2))}')
