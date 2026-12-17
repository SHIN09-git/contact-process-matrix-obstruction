"""Exact fixed-order coefficient and universal divided-difference controls."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb

def C(n):return comb(2*n,n)//(n+1)

@lru_cache(None)
def coeff(a,b,g,j):
    if not a or not b or j<0 or j>g:return F(0)
    d=sum((C(i-1)*coeff(a-i,b,g,j) for i in range(1,a+1)),F(0))
    d+=sum((C(b-i)*coeff(a,i-1,g,j) for i in range(1,b+1)),F(0))
    if g==1:
        if j==0:d+=C(a+b+1)-C(a)*C(b+1)
        else:d+=C(a+b+1)-C(a+1)*C(b)
    else:d+=coeff(a,b+1,g-1,j)+coeff(a+1,b,g-1,j-1)
    return d/2

def mul(a,b,N):
    return [sum((a[i]*b[k-i] for i in range(k+1)),F(0)) for k in range(N)]
def power(a,n,N):
    v=[F(1)]+[F(0)]*(N-1)
    for _ in range(n):v=mul(v,a,N)
    return v
def reciprocal(a,N):
    v=[1/a[0]]
    for k in range(1,N):
        v.append(-sum(a[i]*v[k-i] for i in range(1,k+1))/a[0])
    return v

def main():
    N=16
    u=[F(0)]*N
    for k in range(1,N):
        u[k]=(int(k==1)+3*mul(u,u,N)[k]-power(u,3,N)[k])/2
    w=[F(1)]+[-x for x in u[1:]]
    wp=[power(w,j,N) for j in range(6)]
    num=[18*wp[5][i]+24*wp[4][i]-3*wp[3][i]-19*wp[2][i]+wp[1][i]+3*wp[0][i]
         for i in range(N)]
    k=[3*v-int(i==0) for i,v in enumerate(wp[2])]
    plus=[w[0]+1]+w[1:]
    den=mul(mul(wp[4],plus,N),power(k,3,N),N)
    W=mul(num,reciprocal(den,N),N)
    for g,v in enumerate(W,1):
        assert v==coeff(1,1,g,1)
    controls=0
    for g in range(1,17):
        for j in range(g+1):
            assert coeff(1,1,g,j)==coeff(1,1,g,g-j)
            assert coeff(1,1,g,j)>0
            controls+=1
    # f_ell as polynomial in w=(1-h)^-1; apply divided difference
    # about w=1/2 followed by multiplication by w²/2.
    poly=[F(0),F(1)]
    for ell in range(1,25):
        assert sum(c*F(1,2)**i for i,c in enumerate(poly))==F(C(ell-1),2**(2*ell-1))
        q=[sum((poly[j]*F(1,2)**(j-1-i) for j in range(i+1,len(poly))),F(0))/2
           for i in range(len(poly)-1)]
        poly=[F(0),F(0)]+q
    @lru_cache(None)
    def paths(a,j):
        if a<1 or j<0:return 0
        if a==1 and j==0:return 1
        return paths(a-1,j)+paths(a+1,j-1)
    from math import factorial as fact
    for a in range(1,11):
        for j in range(13):
            paths_formula=F(a,a+j)*comb(a+2*j-1,j)
            assert paths(a,j)==paths_formula
            assert paths_formula/fact(a+2*j-1)==F(a,fact(j)*fact(a+j))
    reflected=0
    for a,b in ((1,2),(2,4),(5,1),(3,3)):
        for g in range(1,11):
            for j in range(g+1):
                assert coeff(a,b,g,j)>0
                assert coeff(a,b,g,j)==coeff(b,a,g,g-j)
                reflected+=1
    for k in range(1,24):
        gamma_over_sqrt_pi=F(1)
        for i in range(1,k): gamma_over_sqrt_pi*= F(2*i-1,2)
        assert 2*F(C(k-1),2**(2*k-1))/gamma_over_sqrt_pi==F(1,fact(k))
    print(f"130 ballot-profile checks, {reflected} non-singleton positivity/reflections, 23 gamma simplifications")
    print(f"{N} exact first rare-direction coefficients, {controls} symmetry/positivity controls, 24 divided-difference Catalan values")

if __name__=="__main__":
    main()
