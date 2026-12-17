#!/usr/bin/env python3
"""Exact crossing-rate, correlated-isolation, and directed-word checks."""
from fractions import Fraction as F
from itertools import product

count=0
for ds in ((-3,1,2),(1,5,11),(-17,-4,1,9),(-9,-1)):
    rates={d:F(j+1,2*j+3) for j,d in enumerate(ds)}
    J=sum(abs(d)*w for d,w in rates.items())
    for cut in range(-7,8):
        s=sum(rates[d] for x in range(-40,41) for d in ds
              if x<=cut<x+d or x+d<=cut<x)
        assert s==J
        count+=1
print("oriented cut rates",count)

tests=0
for masks in [
        ((0,1),(1,2),(2,3)),
        ((0,1,2),(0,3),(0,2,4)),
        ((0,1,2),(2,3,4),(0,4),(1,3)),
        ((0,1),(0,1),(0,1)),
        ((0,),(1,),(2,),(3,),(4,))]:
    for c in (F(1,7),F(2,3),F(7,5)):
        probs=[F(i+2,i+5) for i in range(5)]
        m=[F(0)]*len(masks); actual=F(0)
        for X in product((0,1),repeat=5):
            p=F(1)
            for q,x in zip(probs,X):p*=q if x else 1-q
            I=[all(X[j] for j in row) for row in masks]
            actual+=p*(1+c)**sum(I)
            for j,b in enumerate(I):m[j]+=p*b
        lower=F(1)
        for a in m:lower*=1+c*a
        assert actual>=lower
        tests+=1
print("overlapping directed seam association checks",tests)

count=0
for n in range(3,10):
    for q in range(1,min(4,n)):
        for seed in range(q):
            for tail in product((0,1),repeat=n-q):
                s={seed}
                for j in range(seed+1,n):
                    assert j-1 in s
                    s.add(j)
                W={j+q for j,b in enumerate(tail) if b}
                assert W<=s
                s.intersection_update(W)
                assert s==W
                count+=1
print("prefixed words from right-only seeds",count)
