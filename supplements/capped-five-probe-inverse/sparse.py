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

