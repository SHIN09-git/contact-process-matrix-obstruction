from fractions import Fraction as F
from itertools import product

def var(exact):
    s=sum(w for w,x in exact)
    m=sum(w*x for w,x in exact)/s
    return sum(w*(x-m)**2 for w,x in exact)/s

def main():
    # Continuous reference Q(x,y)=2y-x²-y²-2/3 on x <= y.
    q=[(0,1,F(2)),(2,0,F(-1)),(0,2,F(-1)),(0,0,F(-2,3))]
    def simplex(a,b):
        return F(1,(a+1)*(a+b+2))
    e=2*sum(v*w*simplex(a+c,b+d) for a,b,v in q for c,d,w in q)
    assert e==F(2,45)
    print("exact continuous centered-kernel variance 2/45")
    P=(F(0),F(1,2),F(1))
    m={x:sum(abs(x-y) for y in P)/len(P) for x in P}
    mean=sum(m.values())/len(P)
    Q={(x,y):abs(x-y)-m[x]-m[y]+mean for x,y in product(P,repeat=2)}
    q2=sum(x*x for x in Q.values())/len(Q)
    n=0
    for R in (1,2):
      L=R+1
      for before in product(P,repeat=R):
        for after in product(P,repeat=R):
          for ds in ((1,),(-2,), (1,-1), (3,2)):
            if len(ds)!=R:continue
            ref=[]; reweighted=[]
            for values in product(P,repeat=L):
                spins=before+values+after
                b=[sum(abs(spins[i]-spins[i+d])
                         for i in range(len(spins)-d)
                         if R<=i<R+L or R<=i+d<R+L)
                   for d in range(1,R+1)]
                v=sum((F(d,2)*w for d,w in zip(ds,b)),F(0))
                w=1/((1+sum(b))**2)
                ref.append((F(1),v));reweighted.append((w,v))
            bound=sum((L-d)*z*z for d,z in enumerate(ds,1))*q2/4
            assert var(ref)>=bound
            floor=min(w for w,_ in reweighted)*len(ref)/sum(w for w,_ in reweighted)
            assert var(reweighted)>=floor*var(ref)
            n+=1
    print(f"{n} exact finite-alphabet boundary and density-minorization controls")

if __name__=="__main__":main()
