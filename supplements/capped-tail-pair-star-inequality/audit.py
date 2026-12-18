from fractions import Fraction as Q
from itertools import product

# Association reduction: at the exact lower association determinant,
# p_ijk/p_ij is at least p_k whenever both linked pair bounds hold.
assoc=0
for a,b,c,x,y in product((Q(0),Q(1,2),Q(2)), repeat=5):
    pik=a*c+x; pjk=b*c+y
    assert (c+pik+pjk)/(1+a+b)==c+(x+y)/(1+a+b)
    assoc+=1

# Positive rational subsolution on exact finite star. The spectral
# test is reinforced by independent direct matrix-vector products.
stars=0
for rates in [(Q(1,11),),(Q(1,2),Q(2,3)),(Q(3),Q(1),Q(1,10)),tuple(Q(1,i) for i in range(2,20))]:
    for unused in (Q(0),Q(1),Q(11)):
        L=sum(rates)+unused; b=1+L
        f=lambda v: sum(2*r/(b-r+v) for r in rates)-v
        assert f(0)>0 and f(b)<0
        lo,hi=Q(0),b
        for _ in range(36):
            z=(lo+hi)/2
            if f(z)>=0: lo=z
            else: hi=z
        v=[Q(1)]+[r/(b-r+lo) for r in rates]
        mv=[-b+2*sum(v[1:])]+[r-(2*b-r)*t for r,t in zip(rates,v[1:])]
        assert lo>0 and all(x>0 for x in v)
        assert all(x>=(-b+lo)*y for x,y in zip(mv,v))
        if not unused:
            assert all((b-r+lo)>Q(0) for r in rates)
            assert lo*lo+lo < 2*L
            assert hi*hi+b*hi >= 2*L
        stars+=1
print("Exact association reductions:",assoc)
print("Exact finite-star positive subsolutions:",stars)
