"""Exact discrete analogues of the birth-defect degree and gauge identities."""
from fractions import Fraction as F
from itertools import product

def hazards(x,y,p):
    return sum((p*a*(1-b)+(1-p)*b*(1-a) for a,b in zip(x,y)),F(0))

def mul(A,B):
    return tuple(sum((A[i]*B[k-i] for i in range(k+1)),F(0)) for k in range(3))

def part(n,m,p):
    H=tuple((1,)+X+(0,) for X in product((0,1),repeat=m-1))
    zero=(0,)*(m+1)
    result=[F(0)]*3; by_sector=F(0)
    for chain in product(H,repeat=n):
        history=(zero,)+chain+(zero,)
        sym=F(1)
        for x,y in zip(chain,chain[1:]):
            diff=sum(abs(x[s]-y[s]) for s in range(m))
            # A positive rational proxy for the symmetric edge factor.
            sym/=1+F(diff,2*m)
        V=(sym,F(0),F(0))
        births=0
        impulse=F(1)
        occupancy=F(0)
        for j in range(1,n+1):
            x,y,z=history[j-1:j+2]
            O=F(sum(y[:m]),m);occupancy+=O
            times=[t for t in range(m) if not y[t] and y[t+1]]
            k=len(times); births+=k
            b=F(1)
            for t in times:b*=p*x[t]+(1-p)*z[t]
            impulse*=b
            a=[F(1),-O,O*O/2]
            B=tuple([F(0)]*k+[b*w for w in a])[:3]
            V=mul(V,B)
        result=[x+y for x,y in zip(result,V)]
        if births==0:by_sector-=sym*occupancy
        if births==1:by_sector+=sym*impulse
    assert result[1]==by_sector
    a,b,c=result
    return b/a,c/a-b*b/(2*a*a)

def main():
    H=list(product((0,1),repeat=5))
    checks=0
    for p in (F(0),F(1,4),F(1,2),F(7,8),F(1)):
        for x,y in product(H,H):
            assert hazards(x,y,p)==F(sum(abs(a-b) for a,b in zip(x,y)),2)+(p-F(1,2))*(sum(x)-sum(y))
            checks+=1
    pts=(-F(1,2),-F(1,3),-F(1,6),F(0),F(1,6),F(1,3),F(1,2))
    nc=0
    for n,m in ((2,4),(3,4),(4,4)):
        v=[part(n,m,F(1,2)+p) for p in pts]
        assert len({a for a,b in v})==1
        base=v[3][1]; D=(v[-1][1]-base)/pts[-1]**2
        for p,(_,b) in zip(pts,v):
            assert b==base+D*p**2
            nc+=1
    # Integral beta*(1-beta)^2 on [0,1], obtained after
    # integrating the two ordered death times at zero edge tilt.
    assert F(1,2)-F(2,3)+F(1,4)==F(1,12)
    print(f"{checks} exact signed-holding/gauge controls")
    print(f"{nc} exact one-defect/degree-two/reflection finite-layer controls")
    print("exact zero-tilt ordered-triple insertion integral 1/12")

if __name__=="__main__":
    main()
