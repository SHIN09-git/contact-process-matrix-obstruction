#!/usr/bin/env python3
"""Read exact fixed-point intervals and verify robust Hankel nonsingularity."""
import argparse
from fractions import Fraction as F
from itertools import product
from pathlib import Path

def parse(path):
    head,*lines=Path(path).read_text().splitlines()
    assert head.startswith("lambda ") and " denominator " in head
    meta=head.split(); out={}
    for line in lines:
        z=line.split()
        if z[0]=="budget":
            k=int(z[1]); out[k]=[]
        else:
            i,l,h=map(int,z)
            assert i==len(out[k]); out[k].append((F(l,int(meta[3])),F(h,int(meta[3]))))
    return int(meta[1]),out

def invert(A):
    n=len(A)
    B=[list(row)+[F(j==i) for j in range(n)] for i,row in enumerate(A)]
    for j in range(n):
        i=next((k for k in range(j,n) if B[k][j]),None)
        if i is None: return
        B[j],B[i]=B[i],B[j]
        q=B[j][j]; B[j]=[x/q for x in B[j]]
        for i in range(n):
            if i==j or not B[i][j]: continue
            q=B[i][j]; B[i]=[x-q*y for x,y in zip(B[i],B[j])]
    return [r[n:] for r in B]

def pd(A):
    n=len(A)
    L=[[F(0)]*n for _ in A]; d=[]
    for j in range(n):
        t=A[j][j]-sum(L[j][k]**2*d[k] for k in range(j))
        if t<=0:return False
        d.append(t)
        for i in range(j+1,n):
            L[i][j]=(A[i][j]-sum(L[i][k]*L[j][k]*d[k] for k in range(j)))/t
    return True

def check(intervals,m):
    # Congruence by the inverse Catalan ballot triangle. Rescale y_n by
    # 4^n first so its large-infection limit is the Catalan number C_n.
    P=[[1]]
    if m>1: P.append([-1,1])
    for j in range(2,m):
        q=[0]*(j+1)
        for i,a in enumerate(P[-1]): q[i]-=2*a; q[i+1]+=a
        for i,a in enumerate(P[-2]): q[i]-=a
        P.append(q)
    A=[]; E=[]
    for p in P:
        row=[]; rad=[]
        for q in P:
            weights=[0]*(len(p)+len(q)-1)
            for i,j in product(range(len(p)),range(len(q))):
                weights[i+j]+=p[i]*q[j]*4**(i+j)
            row.append(sum(a*(l+h)/2 for a,(l,h) in zip(weights,intervals)))
            rad.append(sum(abs(a)*(h-l)/2 for a,(l,h) in zip(weights,intervals)))
        A.append(row); E.append(rad)
    B=invert(A)
    if not B: return
    # Entrywise inverse/error multiplication is sharper than the
    # product of two induced norms, and still bounds ||B Delta||_inf.
    radii=[sum(r) for r in E]
    ratio=max(sum(abs(a)*e for a,e in zip(row,radii)) for row in B)
    return ratio,pd(A)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("file")
    p.add_argument("--all",action="store_true")
    z=p.parse_args()
    lam,data=parse(z.file)
    histories={}
    for r,iv in data.items():
        for m in range(1,(len(iv)+1)//2+1):
            result=check(iv,m)
            if result is None: continue
            ratio,base_pd=result
            if ratio<1 and m not in histories:
                histories[m]=(r,ratio,base_pd)
            if z.all or (ratio<1 and histories[m][0]==r):
                print("lambda",lam,"order",m,"budget",r,
                      "ratio",format(float(ratio),".9g"),
                      "positive definite",base_pd and ratio<1,
                      "rigor",ratio<1)
    if histories:
        m=max(histories)
        r,ratio,base_pd=histories[m]
        print("best",m,"budget",r,"ratio",format(float(ratio),".9g"),
              "positive definite",base_pd)
    else: print("no certified order")
if __name__=="__main__": main()
