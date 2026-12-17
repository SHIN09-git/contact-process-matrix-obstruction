"""Exact arithmetic stress tests for the rank and TV-entropy inequalities."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from random import Random

def rank(M):
    A=[list(row) for row in M]
    m=len(A); n=len(A[0]); r=0
    for j in range(n):
        i=next((i for i in range(r,m) if A[i][j]), None)
        if i is None:
            continue
        A[i],A[r]=A[r],A[i]
        v=A[r][j]; A[r]=[x/v for x in A[r]]
        for i in range(r+1,m):
            v=A[i][j]
            if v:
                A[i]=[x-v*y for x,y in zip(A[i],A[r])]
        r+=1
    return r

def core_log(x):
    """Exact rational enclosure for 1 <= x <= 2 using the atanh series."""
    assert 1<=x<=2
    z=(x-1)/(x+1); d=z*z; power=z; a=F(0); K=30
    for i in range(K):
        a+=2*power/(2*i+1)
        power*=d
    return a,a+2*power/((2*K+1)*(1-d))

LOG2=core_log(F(2))

@lru_cache(None)
def log(x):
    assert x>0
    k=0
    while x>2: x/=2; k+=1
    while x<1: x*=2; k-=1
    a,b=core_log(x)
    lo,hi=LOG2 if k>=0 else LOG2[::-1]
    return a+k*lo,b+k*hi

def marg(M):
    return [sum(a) for a in M],[sum(a) for a in zip(*M)]

def info(M):
    r,c=marg(M); a=b=F(0)
    for i,row in enumerate(M):
        for j,p in enumerate(row):
            if p:
                lo,hi=log(p/(r[i]*c[j])); a+=p*lo; b+=p*hi
    return a,b

def test_ranks():
    rng=Random(4828031); total=lower=0
    for n in range(2,9):
        for k in range(1,n+1):
            for _ in range(12):
                u=[[rng.randrange(0,10) for _ in range(k)] for _ in range(n)]
                v=[[rng.randrange(0,10) for _ in range(n+1)] for _ in range(k)]
                w=[[sum(a*b for a,b in zip(row,col)) for col in zip(*v)] for row in u]
                z=sum(map(sum,w)); M=[[F(x,z) for x in row] for row in w]
                r,c=marg(M); rr=rank(M); total+=1
                f=sum(p*p/(r[i]*c[j]) for i,row in enumerate(M) for j,p in enumerate(row) if p)
                assert f<=rr<=k
                lo,hi=info(M)
                if rr==1:
                    assert lo==hi==0
                else:
                    assert hi<log(F(rr))[0]
                    lower+=1
    print(f"{total} exact rational rank/Frobenius checks; {lower} strict rational-log information bounds")

def ent_hi(p):
    return -p*log(p)[0]-(1-p)*log(1-p)[0]

def test_noise():
    base=info([[F(3,8),F(1,8)],[F(1,8),F(3,8)]])[0]
    for delta in (F(1,200),F(1,100),F(1,50),F(1,25)):
        for k in (2,3,4,5,8,12,20,28):
            # Q=(1-delta)P+delta uniform; q_xor(W) depends on Hamming weight.
            tv=F(0); iq=F(0)
            for j in range(k+1):
                p=F(3,4)**(k-j)*F(1,4)**j
                q=(1-delta)*p+delta*F(1,2)**k
                mult=comb(k,j)
                tv+=mult*abs(p-q)/2
                iq+=mult*q*log(q*2**k)[0]
            assert tv<=delta
            assert iq>=k*base-4*delta*k*LOG2[1]-3*ent_hi(delta)
    print("32 exact rational-log TV checks on noisy paired-bit products")

def test_bit_errors():
    base=info([[F(3,8),F(1,8)],[F(1,8),F(3,8)]])[0]
    for a in (F(1,200),F(1,100),F(1,25)):
        for b in (F(1,500),F(1,250),F(1,30)):
            parity=a+b-2*a*b
            match=(1-parity)*F(3,4)+parity*F(1,4)
            q=info([[match/2,(1-match)/2],[(1-match)/2,match/2]])[0]
            assert q>=base-2*ent_hi(a)-2*ent_hi(b)
    print("9 exact rational-log bit-coupling checks with asymmetric error probabilities")

if __name__=="__main__":
    test_ranks()
    test_noise()
    test_bit_errors()
