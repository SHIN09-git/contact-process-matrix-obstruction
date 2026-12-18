from fractions import Fraction as F
from math import comb
def newton(a):
    n=len(a)-1
    S=[n]
    for k in range(1,n+1):
        S.append(-sum(a[j]*S[k-j] for j in range(1,k))-k*a[k])
    return S
for n in range(1,21):
    a=[1]
    for d in range(1,n+1):a=[a[0]]+[(a[j] if j<len(a) else 0)-d*a[j-1] for j in range(1,len(a)+1)]
    b=a[:];b[-1]+=F(1,100)
    u,v=newton(a),newton(b)
    assert u[:-1]==v[:-1]
    assert u[-1]-v[-1]==n*F(1,100)
    def ev(p,x):
        z=0
        for y in p:z=z*x+y
        return z
    for i in range(1,n+1):
        l,r=i-F(1,4),i+F(1,4)
        assert ev(b,l)*ev(b,r)<0
print('exact ideal real-root moment pairs for n=1..20')
for n in range(1,15):
    x=[F(j+1,2*n+1) for j in range(n)]
    c=lambda y:1/(n*sum(y**k for k in range(2*n)))
    B=[sum(c(z)*z**j for z in x) for j in range(2*n)]
    assert sum(B)==1
print('exact conditional-bin normalization for n=1..14')
