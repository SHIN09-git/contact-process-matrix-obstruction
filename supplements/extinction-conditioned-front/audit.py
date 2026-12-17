"""Rational controls for endpoint drift and conditioned finite chains."""
from fractions import Fraction as F

def harmonic(rates,n):
    # Finite killed chain, separate absorbing extinction 0 and escape.
    full=(1<<n)-1; R=[]
    for m in range(1,full+1):
        row={};kill=F(0)
        for i in range(n):
            if not(m>>i&1):continue
            d=m^(1<<i);row[d]=row.get(d,F(0))+1
            for k,w in rates.items():
                j=i+k
                if not 0<=j<n:kill+=w
                elif not m>>j&1:
                    d=m|(1<<j);row[d]=row.get(d,F(0))+w
        R.append((row,kill))
    M=[]
    for m,(row,kill) in enumerate(R,1):
        z=[-row.get(k,F(0)) for k in range(1,full+1)]+[row.get(0,F(0))]
        z[m-1]+=sum(row.values())+kill;M.append(z)
    for i in range(full):
        j=next(j for j in range(i,full) if M[j][i]);M[i],M[j]=M[j],M[i]
        v=M[i][i];M[i]=[x/v for x in M[i]]
        for j in range(full):
            if j!=i and M[j][i]:
                v=M[j][i];M[j]=[x-v*y for x,y in zip(M[j],M[i])]
    h=[F(1)]+[row[-1] for row in M]
    for m,(row,kill) in enumerate(R,1):
        assert h[m]>0
        assert sum(v*h[k]/h[m] for k,v in row.items())==sum(row.values())+kill
    return full

def main():
    count=0; moment=0
    for rates in ({1:F(9),-1:F(8)},{1:F(3,2),-3:F(7,4),4:F(1,5)},
                  {2:F(5,3)}, {-2:F(7),-4:F(1,2)}):
        for n in range(1,6):count+=harmonic(rates,n)
        for sg in (-1,1):
            p={sg*d:v for d,v in rates.items() if sg*d>0}
            u=sum(j*sum(v for d,v in p.items() if d>=j)
                    for j in range(1,1+max(p,default=0)))
            assert u==sum(F(d*(d+1),2)*v for d,v in p.items())
            moment+=1
    hit=0
    for r,A in ((F(1,4),F(3)),(F(1,5),F(19,2)),(F(1,8),F(36))):
        v=A*r*r;w=1/v
        assert A*r*(w-1)==(1/r)*(1-1/w)
        for N in (2,4,9):
            for m in range(1,7):
                end=lambda i:(w**(i+N)-1)/(w**(m+N)-1)
                assert 0<=end(0)<=v**m
                for i in range(-N+1,m):
                    assert A*r*(end(i+1)-end(i))+(1/r)*(end(i-1)-end(i))==0
                    hit+=1
    print(f"{count} exact killed-chain Doob total-rate identities, {moment} signed jump-moment controls")
    print(f"{hit} exact drift/hitting recurrence checks")

if __name__=="__main__":
    main()
