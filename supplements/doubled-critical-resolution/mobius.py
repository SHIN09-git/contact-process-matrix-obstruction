"""Induced-set weight construction, copied from the sixth-order companion."""
from fractions import Fraction as F
from math import factorial,lcm
from functools import lru_cache
from collections import Counter

def canon(S):return tuple(x-S[0] for x in S) if S else ()

@lru_cache(None)
def animals(steps,n):
    if n==1:return ((0,),)
    out=set()
    for S in animals(steps,n-1):
        for i in S:
            for d in steps:
                if i+d not in S:
                    out.add(canon(sorted(S+(i+d,))))
    return tuple(sorted(out))

@lru_cache(None)
def components(steps,S):
    remain=set(S);out=[]
    while remain:
        stack=[remain.pop()];here=stack.copy()
        while stack:
            x=stack.pop()
            for d in steps:
                y=x+d
                if y in remain:
                    remain.remove(y);here.append(y);stack.append(y)
        out.append(canon(sorted(here)))
    return out

@lru_cache(None)
def weights(steps,h):
    # Retain one integer linear combination for every order. Expand
    # connected-set Mobius inversion and collapse disconnected F terms.
    C=Counter();ans=[]
    for n in range(1,h+2):
        for S in animals(steps,n):
            for mask in range(1,1<<n):
                V=canon(tuple(i for j,i in enumerate(S) if mask>>j&1))
                sign=(-1)**(n-mask.bit_count())
                for U in components(steps,V):C[U]+=sign
        ans.append({s:c for s,c in C.items() if c})
    return ans

