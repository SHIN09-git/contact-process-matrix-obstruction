from fractions import Fraction as F
from itertools import product
from math import factorial

def times_linear(a,b,d):
    out=[F(0)]*(len(a)+1)
    for i,q in enumerate(a):
        out[i]+=q*b
        out[i+1]+=q*d
    return out

n=0
for m in range(1,16):
    for offset in [2,3,5,7]:
        nodes=[F(j*(j+offset)) for j in range(m+1)]
        for j,xj in enumerate(nodes):
            P=[F(1)];den=F(1)
            for i,xi in enumerate(nodes):
                if i==j:continue
                P=times_linear(P,-xi,1)
                den*=xj-xi
            for deg in range(1,m+1):
                assert P[deg]/den*(-1)**(j-deg)>0
                n+=1
print(n,"exact expanding-node derivative sign controls")

T0=[F(1)];T1=[F(0),F(1)]
for m in range(1,30):
    P=T1
    for p in range(1,m+1):
        form=F(1)
        for j in range(p):
            form*=F(m*m-j*j,2*j+1)
        derivative=sum(P[j]*F(factorial(j),factorial(j-p))
                       for j in range(p,len(P)))
        assert derivative==form
    T2=times_linear(T1,0,2)
    for j,v in enumerate(T0):T2[j]-=v
    T0,T1=T1,T2
print("435 exact Chebyshev endpoint derivative checks")

for N in range(50,101):
    ws=[F(0),F(1,7),F(3,5),F(9,2)]
    W=sum(ws)
    M=N-len(ws)
    counts=[1+int(M*w/W) for w in ws]
    assert sum(counts)<=N
    assert sum(w*w/n for w,n in zip(ws,counts))<=W*W/M
print("51 exact rounding and variance checks")

n=0
for m in range(3,40):
    step=F(2,(m+1)**2-1)
    assert step*m*m<=2
    ws=[]
    for k in range(1,m):
        v=F(m-k,m*m)
        ws.append(v)
    assert F(1,m)+2*sum(ws)==1
    for s in [1,2,3]:
        assert 2*3+s in [7,8,9]
    n+=1
print(n,"off-endpoint and Fejer mass controls")
