"""Exact finite path-stage and comparison recurrences; no numerical Airy inputs."""
from fractions import Fraction as F

def denominator(n,t):
    if n==1: return 1+t
    return 1+n*t-t*(F(n-2)/(2+(n-1)*t)+1/(1+(n-1)*t))

def redo_from_mask(n,i,t):
    A=set(range(n))-{i}
    exposed=sum(y not in A for x in A for y in (x-1,x+1))
    incoming=sum(y in A for y in (i-1,i+1))
    if not A: return F(0)
    return F(incoming)/(2*t*len(A)+exposed)

def seq(t,N,redo):
    d=[F(1)]
    for n in range(1,N+1):
        e=denominator(n,t) if redo else 1+n*t
        d.append(sum(d[i]*d[n-1-i] for i in range(n))/e)
    return d

def main():
    ntests=proofchecks=0
    for t in (F(1,4),F(1,8),F(1,14),F(1,60),F(1,100),F(1,240)):
        for n in range(1,49):
            v=[redo_from_mask(n,i,t) for i in range(n)]
            assert denominator(n,t)==1+n*t-t*sum(v)
            assert denominator(n,t)>0 and denominator(n,t)<=1+n*t
            if n>1: assert denominator(n,t)<1+n*t
            ntests+=n
        for N in (8,16,36,58):
            that=t/2+N*t*t/2
            c=min(F(1),(1+that)/(1+t))
            d=seq(t,N,True)
            pure=seq(t,N,False)
            comp=seq(that,N,False)
            for j in range(N+1):
                assert d[j]>=pure[j] and d[j]>=c**j*comp[j]
                if j>=2: assert d[j]>pure[j]
                proofchecks+=1
    print(f"{ntests} exact local refill rates via independent occupied-neighbor counts")
    print(f"{proofchecks} exact finite recurrence comparisons (refill against death-only and adjusted time)")
if __name__=="__main__":
    main()
