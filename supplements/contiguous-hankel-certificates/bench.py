#!/usr/bin/env python3
"""Exact invertibility/positive-definiteness margins for the published rows."""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import product
from subprocess import check_output
from tempfile import NamedTemporaryFile
from pathlib import Path
from verify import invert,parse,pd

ROWS=[
  (3,20,4,256),
  (4,20,5,128),
  (5,20,5,128),
  (8,20,6,64),
  (12,20,7,64),
  (20,20,8,64),
  (70,20,8,32),
  (200,20,9,32),
]

def congruence(m):
    P=[[1]]
    if m>1:P.append([-1,1])
    for j in range(2,m):
        row=[0]*(j+1)
        for i,a in enumerate(P[-1]):row[i]-=2*a;row[i+1]+=a
        for i,a in enumerate(P[-2]):row[i]-=a
        P.append(row)
    return P

def certificate(lam,it,m):
    P=congruence(m)
    A=[]; E=[]
    for p in P:
        values=[]; errors=[]
        for q in P:
            weights=[0]*(len(p)+len(q)-1)
            for a,b in product(range(len(p)),range(len(q))):
                weights[a+b]+=p[a]*q[b]*4**(a+b)
            values.append(sum(c*(L+U)/2 for c,(L,U) in zip(weights,it)))
            errors.append(sum(abs(c)*(U-L)/2 for c,(L,U) in zip(weights,it)))
        A.append(values); E.append(errors)
    inv=invert(A)
    assert inv is not None and pd(A)
    d=[sum(r) for r in E]
    ratio=max(sum(abs(x)*e for x,e in zip(row,d)) for row in inv)
    assert ratio<1
    raw_rows=[sum(abs(a)*(2*lam)**i for i,a in enumerate(p)) for p in P]
    amplification=sum(raw_rows)*max(sum(abs(a)*b for a,b in zip(row,raw_rows)) for row in inv)
    eps=(1-ratio)/amplification
    k=0
    while F(1,10**k)>=eps:k+=1
    return ratio,k

def main():
    p=ArgumentParser()
    p.add_argument("--existing",action="store_true",
                   help="read published exact enclosure rows instead of rerunning")
    p.add_argument("--emit",action="store_true",
                   help="emit the selected exact enclosure rows")
    z=p.parse_args()
    P=Path(__file__).resolve().parent
    print("lambda span order sweeps outward_inverse_error_ppm strict_raw_robustness")
    for lam,M,m,s in ROWS:
        filename=P/"enclosures"/f"lambda{lam}.txt"
        if z.existing:
            _,data=parse(filename)
        else:
            raw=check_output(["./span",str(lam),str(M),str(2*(m-1)),str(s),"1"],text=True)
            with NamedTemporaryFile("w+",encoding="ascii") as f:
                f.write(raw);f.flush()
                _,data=parse(f.name)
        it=data[s][:2*m-1]
        if filename.exists():
            _,frozen=parse(filename)
            assert it==frozen[s], (lam,"raw enclosures differ")
        ratio,k=certificate(lam,it,m)
        bound=(10**6*ratio.numerator+ratio.denominator-1)//ratio.denominator
        print(lam,M,m,s,bound,f"1e-{k}")
        if z.emit:
            Q=1<<104
            print("lambda",lam,"denominator",Q,"scale (lambda/2)^number_of_seeds")
            print("budget",s)
            for j,(l,u) in enumerate(it):
                print(j,int(Q*l),int(Q*u))

if __name__=="__main__":main()
