"""Exact finite protected-chain and seam-count checks (not asymptotic tests)."""
from fractions import Fraction as F

def hits(m,rates):
    # Finite killed chain: any effective outbound arrow is immediate failure.
    n=(1<<m)-1
    M=[[F(0)]*(n+1) for _ in range(n)]
    frozen=[]
    for mask in range(1,n+1):
        row=M[mask-1]; total=F(0)
        for i in range(m):
            if not mask>>i&1:continue
            j=mask^(1<<i);total+=1
            if j:row[j-1]-=1
            else:row[-1]+=1
            for d,v in rates.items():
                y=i+d
                if not 0<=y<m:total+=v
                elif not mask>>y&1:
                    j=mask|(1<<y);total+=v;row[j-1]-=v
        row[mask-1]+=total
        frozen.append(row.copy())
    for i in range(n):
        j=next(j for j in range(i,n) if M[j][i])
        M[i],M[j]=M[j],M[i]; pivot=M[i][i]
        M[i]=[x/pivot for x in M[i]]
        for j in range(n):
            if j==i or not M[j][i]:continue
            a=M[j][i];M[j]=[x-a*y for x,y in zip(M[j],M[i])]
    v=[F(1)]+[row[-1] for row in M]
    for row in frozen:
        assert sum(x*y for x,y in zip(row[:-1],v[1:]))==row[-1]
    return v

def seams(rates,m,side):
    total=F(0)
    for d,rate in rates.items():
        win=range(m)
        if side=="out": edges=sum(i+d not in win for i in win)
        else: edges=sum(i-d not in win for i in win)
        total+=rate*edges
    return total

def main():
    tests=products=reflections=boundaries=0
    for rates in ({1:F(5,2),-1:F(1,2)}, {1:F(7,4),-3:F(4,3),5:F(9,8)},
                  {-2:F(4),4:F(1,2)}, {3:F(2,5)}):
        L=sum(rates.values()); H=[F(1)]
        for m in range(1,6):
            v=hits(m,rates); vr=hits(m,{-d:lam for d,lam in rates.items()})
            assert 0<v[-1]<=1
            for state,u in enumerate(v):
                mirror=int(f"{state:0{m}b}"[::-1],2)
                assert vr[mirror]==u
                reflections+=1
                for x in range(m):
                    if state>>x&1:
                        assert v[state^(1<<x)]>=u
                        tests+=1
            H.append(v[-1])
            assert H[1]==1/(1+L)
            for j in range(1,m):
                assert H[j]*H[m-j]<=H[m]
                products+=1
        for m in range(1,71):
            K=sum(min(m,abs(d))*v for d,v in rates.items())
            assert seams(rates,m,"out")==seams(rates,m,"in")==K
            boundaries+=1
    print(f"{tests} subset monotonicity controls, {reflections} exact directional-reflection controls")
    print(f"{products} exact tile-product comparisons, {boundaries} in/out seam counts")

if __name__=="__main__":
    main()
