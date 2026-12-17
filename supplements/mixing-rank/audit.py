"""Exact coordinate checks with a signed similarity transform and a periodic control."""
from fractions import Fraction as F
from itertools import product

def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]

def mv(a,v):
    return mm(a,[[x] for x in v])

def value(ell,a,v):
    return mm([ell],mv(a,v))[0][0]

I=[[F(1),F(0)],[F(0),F(1)]]
J=[[F(1),F(2)],[F(3),F(1)]]
Ji=[[F(-1,5),F(2,5)],[F(3,5),F(-1,5)]]
assert mm(J,Ji)==I
P=[[F(3,4),F(1,4)],[F(1,3),F(2,3)]]
ell=[F(4,7),F(3,7)]; r=[F(1),F(1)]
T=[mm(P,[[F(1),F(0)],[F(0),F(0)]]),mm(P,[[F(0),F(0)],[F(0),F(1)]])]
sP=mm(mm(Ji,P),J); sT=[mm(mm(Ji,t),J) for t in T]
sr=[row[0] for row in mv(Ji,r)]; sell=mm([ell],J)[0]
assert any(x<0 for t in sT for row in t for x in row)

def powers(t,n):
    a=I
    for _ in range(n): a=mm(a,t)
    return a

def weight(word,t,s,l,v):
    a=I
    for b in word:
        a=mm(a,s if b<0 else t[b])
    return value(l,a,v)

def main():
    words=[()] + [w for n in range(1,5) for w in product((0,1),repeat=n)]
    tested=0
    for n in (0,1,2,4,8,16):
        E=powers(sP,n); eps=F(4,3)*F(5,12)**n
        assert E==mm(mm(Ji,powers(P,n)),J)
        # Entrywise ratio for the original two-state chain, however the
        # exact probabilities tested below use signed-coordinate matrices.
        for i,j in product(range(2),repeat=2):
            assert abs(powers(P,n)[i][j]-ell[j])<=eps*ell[j]
        for u,v in product(words,repeat=2):
            p=weight(u,sT,sP,sell,sr)*weight(v,sT,sP,sell,sr)
            z=weight(u+(-1,)*n+v,sT,sP,sell,sr)
            assert z==weight(u+(-1,)*n+v,T,P,ell,r)
            assert abs(z-p)<=eps*p
            tested+=1
    print(f"{tested} signed-coordinate gap comparisons")
    tested=0
    for n,k in ((1,2),(2,2),(3,5),(5,4)):
        eps=F(4,3)*F(5,12)**min(n,k)
        for u,v in product(words,repeat=2):
            sep=(-1,)*n+(1,)+(-1,)*k
            num=weight(u+sep+v,sT,sP,sell,sr)
            den=weight(u+(-1,)*len(sep)+v,sT,sP,sell,sr)
            x=num/(den*ell[1])
            assert (1-eps)**2/(1+eps)<=x<=(1+eps)**2/(1-eps)
            tested+=1
    print(f"{tested} exact two-flank conditional comparisons")
    # Periodic stationary process 0101… with random phase: finite dimension
    # and ergodic, but no mixing and absolute single-site correlation 1/4.
    flip=[[F(0),F(1)],[F(1),F(0)]]
    fT=[mm(flip,[[F(1),F(0)],[F(0),F(0)]]),mm(flip,[[F(0),F(0)],[F(0),F(1)]])]
    for n in range(20):
        assert abs(weight((1,)+(-1,)*n+(1,),fT,flip,[F(1,2)]*2,r)-F(1,4))==F(1,4)
    print("20 exact periodic phase controls (ergodic does not imply mixing)")

if __name__=="__main__":
    main()
