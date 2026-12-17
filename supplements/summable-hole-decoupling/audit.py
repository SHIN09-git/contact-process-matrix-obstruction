"""Exact finite stress tests for the isolation argument, not a simulation of the theorem."""
from fractions import Fraction as F
from itertools import product
from math import comb

def test_thinning():
    cases=0
    for k in range(1,25):
        for m in range(k+1):
            for p in [F(1,20),F(3,8),F(1,2),F(3,4),F(9,10),F(99,100)]:
                prob=[F(comb(m,j))*p**j*(1-p)**(m-j) for j in range(m+1)]
                assert sum(prob)==1
                if m:
                    assert prob[1]>=p*(1-p)**(k-1)*(1-prob[0])
                cases+=1
    print(f"{cases} exact binomial thinning bounds")

def event(I,E):
    return I and E

def test_gates():
    # Three sites, H={1}; two exterior-conditioned arrows, one exterior
    # arrow, and one recovery of each site. Ordered Bernoulli gates are
    # used only to audit conditioning and monotone deletion identities.
    gates=[(False,1,1),(True,1,3),(False,1,3),(True,3,1),
           (True,2,1),(False,2,3)]
    H=1
    init_weights=[1,2,3,5,7,11,13,17]
    tested=0; conditioned=0
    for popt in (F(1,5),F(3,7),F(4,5)):
        for B in (2,4,6):
            P_I=P_E=P_IE=P_REC_IE=F(0)
            for initial,w in enumerate(init_weights):
                for bits in product((0,1),repeat=len(gates)):
                    exact=initial; removed=initial
                    I=True; p=F(w,sum(init_weights))
                    for bit,(birth,x,y) in zip(bits,gates):
                        p*=popt if bit else 1-popt
                        source=1<<(x-1); dest=1<<(y-1)
                        touching=birth and ((source|dest)&H)!=0
                        if bit and touching:
                            I=False
                        if not bit:
                            continue
                        if birth:
                            if exact&source: exact|=dest
                            if not touching and removed&source: removed|=dest
                        else:
                            exact&=~source
                            removed&=~source
                    assert removed&~exact==0
                    E=not bool(exact&B)
                    P_I+=p*I; P_E+=p*E; P_IE+=p*event(I,E)
                    P_REC_IE+=p*event(I,E)*bits[0]
                    tested+=1
            assert P_IE>=P_I*P_E
            assert P_REC_IE==popt*P_IE
            conditioned+=1
    print(f"{tested} exact gate trajectories; {conditioned} isolation and recovery-independence controls")

def test_surface():
    count=0
    for d in range(1,4):
        for m in range(1,5):
            D=set(product(range(m+1),repeat=d))
            for z in product((-5,-2,0,1,4),repeat=d):
                if not any(z): continue
                shifted={tuple(x_i+z_i for x_i,z_i in zip(x,z)) for x in D}
                expected=(m+1)**d
                inside=1
                for dz in z: inside*=max(0,m+1-abs(dz))
                assert len(D-shifted)==expected-inside
                count+=1
    print(f"{count} exact shifted-cube incidence counts")

if __name__=="__main__":
    test_thinning()
    test_gates()
    test_surface()
