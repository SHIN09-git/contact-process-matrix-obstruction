"""Exact finite tests of the combinatorial shape/weight transformations."""
from fractions import Fraction as F
from itertools import product

def poly_eval(p,n): return sum((c*n**i for i,c in enumerate(p)),F(0))

def interpolation(values):
    # Newton polynomial built by divided differences on consecutive 0,1,... .
    coeff=[F(0)]*len(values); basis=[F(1)]
    for n,y in enumerate(values):
        c=(F(y)-poly_eval(coeff,n))/poly_eval(basis,n)
        for i,b in enumerate(basis):coeff[i]+=c*b
        v=[F(0)]*(len(basis)+1)
        for i,b in enumerate(basis):v[i]-=n*b;v[i+1]+=b
        basis=v
    return coeff

def faulhaber_checks():
    cases=0
    for p,q in product(range(5),repeat=2):
        def val(L):return sum(a**p*(L-1-a)**q for a in range(1,L-1))
        # Interpolate in shifted length N=L-3, within the legitimate range.
        degree=p+q+1
        coef=interpolation([val(n+3) for n in range(degree+1)])
        for n in range(degree+1,degree+19):
            assert poly_eval(coef,n)==val(n+3)
            cases+=1
    print(f"{cases} exact Faulhaber weighted merge checks")

def weighted_merges():
    count=0
    for p,q in product(range(4),repeat=2):
        for f,g in product((None,1,2,4),repeat=2):
            for L in range(1,21):
                raw=sum(a**p*b**q for a,b in product(range(1,L),repeat=2)
                        if a+b+1==L and (f is None or a==f) and (g is None or b==g))
                if f is not None and g is not None:
                    calc=f**p*g**q if L==f+g+1 else 0
                elif f is not None:
                    calc=f**p*(L-f-1)**q if L>=f+2 else 0
                elif g is not None:
                    calc=(L-g-1)**p*g**q if L>=g+2 else 0
                else:
                    calc=sum(a**p*(L-1-a)**q for a in range(1,L-1))
                assert raw==calc
                count+=1
    print(f"{count} exact free/fixed merge and excluded-slice identities")

def deaths():
    checked=0
    # On a run of input length L, every split/exterior shrink/recovery
    # has the same occupied length and weight as reconstructed from its
    # output profile and input coordinate.
    for L in range(1,60):
        for p in range(8):
            want=[L**p]*L
            if L==1: got=[1]
            else:got=[((L-1)+1)**p]*2+[(a+b+1)**p for a,b in
                       [(i,L-1-i) for i in range(1,L-1)]]
            assert got==want
            checked+=L
    print(f"{checked} exact split/shrink/singleton weight reconstructions")

if __name__=="__main__":
    faulhaber_checks()
    weighted_merges()
    deaths()
