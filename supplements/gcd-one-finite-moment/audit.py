"""Exact finite boundary tests for the arithmetic padding only."""
from collections import deque
from functools import reduce
from math import gcd
from itertools import combinations

def pad(steps):
    assert reduce(gcd, steps)==1
    if min(steps)>0:
        a=min(steps); reps={0:0}; todo=deque([0])
        while todo:
            r=todo.popleft()
            for d in steps:
                u=(r+d)%a
                if u not in reps:
                    reps[u]=reps[r]+d; todo.append(u)
        assert len(reps)==a
        return max(reps.values()),0
    def egcd(a,b):
        if not b:
            return a,1,0
        h,p,q=egcd(b,a%b)
        return h,q,p-(a//b)*q
    h=0; coeff=[]
    for d in steps:
        h,a,b=egcd(h,abs(d))
        coeff=[a*v for v in coeff]+[b*(1 if d>0 else -1)]
    assert h==1 and sum(c*d for c,d in zip(coeff,steps))==1
    for i,d in enumerate(steps):
        if coeff[i]<0:
            j=next(j for j,e in enumerate(steps) if e*d<0)
            e=steps[j]
            k=(-coeff[i]+abs(e)-1)//abs(e)
            coeff[i]+=k*abs(e); coeff[j]+=k*abs(d)
    assert min(coeff)>=0 and sum(c*d for c,d in zip(coeff,steps))==1
    return 1,sum(c*d for c,d in zip(coeff,steps) if d>0)

def check(steps,H,B,q,D):
    p=q*((q+H+q-1)//q); s=q*((B+q-1)//q); n=p+D+s
    for x in range(1,q+1):
        reached={x}; todo=deque([x])
        while todo:
            y=todo.popleft()
            for d in steps:
                u=y+d
                if 1<=u<=n and u not in reached:
                    reached.add(u); todo.append(u)
        assert all(y in reached for y in range(p+1,p+D+1)),(steps,H,B,q,D,x)
    return q*D

def main():
    kernels=trials=pairs=0
    pool=[-7,-6,-5,-4,-3,-2,2,3,4,5,6,7]
    for k in (2,3):
        for raw in combinations(pool,k):
            if reduce(gcd,raw)!=1 or max(raw)<0:
                continue
            H,B=pad(raw); kernels+=1
            for q in (1,2,5,8):
                for D in (1,2,8,19):
                    pairs+=check(raw,H,B,q,D); trials+=1
    for raw in [(4,7),(-7,4),(-7,-3,6),(6,10,15),(35,77,143)]:
        H,B=pad(raw)
        print(f'{raw}: H={H}, B={B}')
        check(raw,H,B,7,45)
    print(f'{kernels} kernels without unit arrows; {trials} padded boxes; {pairs} seed/target reachability checks')
if __name__=="__main__": main()
