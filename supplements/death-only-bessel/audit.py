"""Exact shape, Riccati, moment, and root-bracket checks (no special-function floats)."""
from fractions import Fraction as F
from functools import lru_cache

def ds(t,N):
    d=[F(1)]
    for n in range(1,N+1):
        d.append(sum(d[i]*d[n-1-i] for i in range(n))/(1+n*t))
    return d

def lens(A):
    r=[]
    if not A: return r
    prev=-2
    for x in A:
        if x==prev+1:
            r[-1]+=1
        else:
            r.append(1)
        prev=x
    return r

def canon(A):
    if not A: return ()
    c=min(A)
    return tuple(sorted(x-c for x in A))

def det(a):
    a=[list(row) for row in a]; ans=F(1)
    for j in range(len(a)):
        p=next((i for i in range(j,len(a)) if a[i][j]),None)
        if p is None: return F(0)
        if p!=j: a[p],a[j]=a[j],a[p]; ans=-ans
        ans*=a[j][j]
        for i in range(j+1,len(a)):
            v=a[i][j]/a[j][j]
            for k in range(j,len(a)): a[i][k]-=v*a[j][k]
    return ans

def upper_root(p,n,den):
    l=0; u=den
    while u-l>1:
        m=(l+u)//2
        if F(m,den)**n>=p: u=m
        else: l=m
    return u

def fmt(x):
    return f"{x//10**12}.{x%10**12:012d}"

def main():
    shapes=identities=minors=0
    for lam in [F(1,2),F(1),F(2),F(3),F(5),F(10),F(70),F(200)]:
        t=1/(2*lam); d=ds(t,64); h=[t**n*a for n,a in enumerate(d)]
        @lru_cache(None)
        def direct(A):
            if not A: return F(1)
            return sum(direct(canon(set(A)-{x})) for x in A)/(len(A)+len(lens(A))/t)
        for j in range(1,128,2):
            A=tuple(i for i in range(j.bit_length()) if (j>>i)&1)
            v=t**len(A)
            for k in lens(A): v*=d[k]
            assert v==direct(A)
            shapes+=1
        Y=[F(1)]
        for n in range(65):
            Y.append(-Y[n]/(t*(n+1)*(1+t*n)))
        for n in range(65):
            assert sum(d[i]*Y[n-i] for i in range(n+1)) == -t*(n+1)*Y[n+1]
            identities+=1
        for n in range(1,7):
            assert det([[h[i+j] for j in range(n)] for i in range(n)])>0
            minors+=1
        lower=h[64]/h[63]; den=10**12
        floor=(lower*den).numerator//(lower*den).denominator
        ceil=upper_root(h[64],65,den)
        assert F(floor,den)<=lower and F(ceil,den)**65>=h[64]
        assert 0<floor<=ceil<den
        print(f"lambda={str(lam):>3}: [{fmt(floor)}, {fmt(ceil)}] contains the no-birth exponent")
    print(f"{shapes} exact shape factorizations, {identities} Riccati/convolution coefficients, {minors} positive no-birth minors")
if __name__=="__main__":
    main()
