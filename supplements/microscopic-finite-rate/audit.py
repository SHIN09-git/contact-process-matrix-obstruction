from fractions import Fraction as F
from itertools import product

def part(N,s,eta):
    M=3
    H=tuple((1,)+x+(0,) for x in product((0,1),repeat=M-1))
    X=(0,)*(M+1)
    vals=[F(0)]*3;sector=F(0)
    for paths in product(H,repeat=N):
        weight=F(1)
        for d,w in s.items():
            for x,y in zip(paths,paths[d:]):
                rho=F(sum(a!=b for a,b in zip(x[:M],y[:M])),M)
                weight/=1+w*rho
        total=sum((F(sum(x[:M]),M) for x in paths),F(0))
        b=F(1); K=0
        for i,x in enumerate(paths):
            for j in range(M):
                if x[j] or not x[j+1]:continue
                K+=1
                h=F(0)
                for d,w in s.items():
                    l=paths[i-d] if i>=d else X
                    r=paths[i+d] if i+d<N else X
                    h+=(w/2+eta.get(d,0))*l[j]+(w/2-eta.get(d,0))*r[j]
                b*=h
        if K<=2:
            for m in range(K,3):
                vals[m]+=weight*b*(1,-total,total*total/2)[m-K]
        if K==1:sector+=weight*b
    A,B,C=vals
    return B/A,C/A-B*B/(2*A*A),sector

def main():
    checks=0
    for R in range(1,21):
      S=2*R
      for n in range(2*S,4*S+1):
        centers=set(range(R+1,n+R+1))
        for j in (S,n-S):
            assert set(range(j+1,j+S+1))<=centers
        checks+=1
    print(f"{checks} exact center-strip inclusion controls")
    checks=0
    for N,s in ((3,{1:F(1,4),2:F(3,4)}),
                (4,{1:F(1,2),3:F(1,2)})):
        O=part(N,s,{})
        p=F(1,8);q=F(1,10)
        def g(x,y):
            nonlocal checks
            r=part(N,s,dict(zip(s,(x,y))))
            assert r[0]==O[0] and r[2]==O[2]
            checks+=1
            return r[1]-O[1]
        A=g(p,0)/(p*p);C=g(0,q)/(q*q)
        B=(g(p,q)-A*p*p-C*q*q)/(p*q)
        for x,y in ((p,-q),(-p,q),(-p,-q),(p/2,q/3),(-p/3,0),(0,-q/2)):
            assert g(x,y)==A*x*x+B*x*y+C*y*y
    print(f"{checks} exact finite path direction-polynomial controls")
    print("exact zero-tilt one-birth defect integral:",F(1,2)-F(2,3)+F(1,4))

if __name__=="__main__":main()
