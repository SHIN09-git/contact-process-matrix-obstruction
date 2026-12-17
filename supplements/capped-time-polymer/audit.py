"""Exact degree-eight directional certificate, with independent path replay."""
from fractions import Fraction as F
from math import factorial, lcm

def ring_forward(n,a,b,h=8):
    states=1<<n
    # Integer rescaling lets the forward power action use exact integers.
    a,b=F(a),F(b);scale=lcm(a.denominator,b.denominator)
    a=int(a*scale);b=int(b*scale)
    rows=[]
    for m in range(states):
        d={}
        for i in range(n):
            if not(m>>i&1):continue
            d[m^(1<<i)]=scale
            for j,w in (((i+1)%n,a),((i-1)%n,b)):
                if w and not(m>>j&1):
                    u=m|(1<<j);d[u]=d.get(u,0)+w
        d[m]=-sum(d.values());rows.append(tuple(d.items()))
    x=[0]*states;x[-1]=1;out=[]
    for t in range(n+h+1):
        out.append(x[0])
        y=[0]*states
        for m,v in enumerate(x):
            if v:
                for u,w in rows[m]:y[u]+=v*w
        x=y
    assert out[:n]==[0]*n and out[n]==scale**n*factorial(n)
    return tuple(F(out[n+k],scale**(n+k)*factorial(n+k)) for k in range(h+1))

def path_backward(n,a,b,h=8):
    # Independent backward-generator action, no modulo edges or transition rows.
    a,b=F(a),F(b);scale=lcm(a.denominator,b.denominator)
    w=(int(b*scale),int(a*scale))
    full=(1<<n)-1
    f=[0]*(full+1);f[0]=1;out=[]
    for t in range(n+h+1):
        out.append(f[full]);g=[0]*(full+1)
        for mask in range(1,full+1):
            occupied=mask; q=0
            while occupied:
                u=occupied&-occupied;occupied-=u
                q+=scale*(f[mask-u]-f[mask])
                for v,r in ((u>>1,w[0]),((u<<1)&full,w[1])):
                    if v and not mask&v:
                        q+=r*(f[mask|v]-f[mask])
            g[mask]=q
        f=g
    assert out[:n]==[0]*n and out[n]==scale**n*factorial(n)
    return tuple(F(out[n+k],scale**(n+k)*factorial(n+k)) for k in range(h+1))

def log_series(v):
    assert v[0]==1
    f=[F(0)]
    for k in range(1,len(v)):
        f.append(v[k]-sum((j*f[j]*v[k-j] for j in range(1,k)),F(0))/k)
    return tuple(f)

def main():
    n=10
    base=[ring_forward(n,i,0) for i in range(9)]
    checks=0
    for x in range(9):
        for y in range(9-x):
            c=ring_forward(n,x,y);alt=base[x+y]
            assert c[:8]==alt[:8]
            L=F(x+y)
            assert (c[8]-alt[8])/n==-x*y*L**4/170270100
            assert log_series(c)[3]/n==-L/90-L**2/180-L**3/2835
            checks+=1
    print(f"{checks} triangular-grid exact identities through order 8; common cubic also reproduced")
    tests=0
    nonzero=0
    for a,b in ((0,0),(F(1,11),F(6,5)),(F(21,5),0),(F(11,7),F(11,7)),
                (F(5,9),F(9,5)),(F(10,3),F(8,7))):
        c=log_series(ring_forward(n,a,b))
        p=log_series(path_backward(9,a,b))
        q=log_series(path_backward(8,a,b))
        assert all(u/n==v-w for u,v,w in zip(c,p,q))
        alt=log_series(ring_forward(n,a+b,0))
        assert c[:8]==alt[:8]
        assert (c[8]-alt[8])/n==-F(a)*F(b)*(a+b)**4/170270100
        tests+=1
        nonzero+=(a>0 and b>0)
    print(f"{tests} independent backward path-vs-ring controls at rational rates, {nonzero} nonzero eighth-order contrasts")

if __name__=="__main__":
    main()
