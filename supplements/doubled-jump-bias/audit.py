from fractions import Fraction as F
from functools import cache
from engines import Engine,batch
from pathlib import Path
from importlib.util import spec_from_file_location,module_from_spec
from argparse import ArgumentParser

def tuples(m,k):
    if not k:yield ();return
    for i in range(m+1):
        for tail in tuples(m-i,k-1):yield (i,)+tail

def coeff7(a,b,c,d):
    s=a+b;t=c+d
    ax=-t**3/F(2245320)-13*s*t**2/F(17962560)+s*s*t/F(9729720)
    cy=-7*s*s*t/F(16679520)-79*s**3/F(233513280)
    mixed=-(s*ax/t+t*cy/s) if s and t else 0
    # After expansion the complete polynomial vanishes on the two
    # physical one-magnitude axes; its mixed coefficient extends too.
    return ax*(a-b)**2+cy*(c-d)**2+mixed*(a-b)*(c-d)

def numerator(s,t):
    return 240*s**6-1800*s**5*t+4151*s**4*t**2-2318*s**3*t**3+2703*s*s*t**4+240*t**6

def schur(s,t):
    return -240*s**6+1800*s**5*t+8393*s**4*t**2-36434*s**3*t**3+34929*s*s*t**4+3120*t**6

def commute(s,t):
    return s*s*t*(4*s*s-15*s*t-t*t)/F(38918880)

def trim(P):
    P=list(P)
    while P and P[-1]==0:P.pop()
    return P

def rem(P,Q):
    P=trim(P);Q=trim(Q)
    while len(P)>=len(Q):
        c=P[-1]/Q[-1];i=len(P)-len(Q)
        for j,q in enumerate(Q):P[i+j]-=c*q
        P=trim(P)
    return P

def vari(terms):
    L=[x for x in terms if x]
    return sum(a*b<0 for a,b in zip(L,L[1:]))

def sturm(P):
    P=list(map(F,P));S=[P,[i*P[i] for i in range(1,len(P))]]
    while S[-1]:
        R=[-x for x in rem(S[-2],S[-1])]
        if not R:break
        S.append(R)
    return len(S[-1])==1,vari(Q[0] for Q in S)-vari(Q[-1] for Q in S)

def algebra():
    for s,t in ((1,1),(2,1),(1,2),(11,1),(13,2),(7,3)):
        A=coeff7(s,0,F(t,2),F(t,2))
        C=coeff7(F(s,2),F(s,2),t,0)
        assert A-C==commute(s,t)
        alpha=F(s*s*t*t,598752)
        assert F(numerator(s,t),163459296000)-commute(s,t)**2/(4*alpha)==F(schur(s,t),2124970848000)
    assert sturm((240,0,2703,-2318,4151,-1800,240))==(True,0)
    assert sturm((3120,0,34929,-36434,8393,1800,-240))==(True,1)
    assert schur(F(193,20),1)>0>schur(F(483,50),1)
    print("exact Schur complement; common coefficient positive; unique transition in (9.65, 9.66)",flush=True)

def check7(E):
    @cache
    def base(s,t):return E.pressure((F(s,2),F(s,2),F(t,2),F(t,2)),7)
    n=0
    for a,b,c,d in tuples(7,4):
        v=E.pressure((a,b,c,d),7);u=base(a+b,c+d)
        diff=tuple(x-y for x,y in zip(v,u))
        assert diff[:6]==(0,)*6
        assert diff[6]==F((a*d-b*c)**2,149688)
        assert diff[7]==coeff7(a,b,c,d),(a,b,c,d,diff[7],coeff7(a,b,c,d))
        n+=1
    print(f"{n} exact degree-seven four-rate Newton grid controls",flush=True)

def check8(E):
    n=0
    for s,t in tuples(8,2):
        u=E.pressure((F(s,2),F(s,2),F(t,2),F(t,2)),8)
        for eta in (F(1,4),F(1,2),F(3,4),F(1)):
            X=E.pressure((s*(1+eta)/2,s*(1-eta)/2,t*(1+eta)/2,t*(1-eta)/2),8)
            diff=tuple(x-y for x,y in zip(X,u))
            assert diff[:8]==(0,)*8
            assert diff[8]==eta*eta*F(numerator(s,t),163459296000)
            n+=1
    print(f"{n} exact degree-eight common-bias tensor grid controls",flush=True)

def direct(E):
    # Difference of two long interval logarithms gives the per-site
    # coefficient once their lengths reach the maximum span.
    for a,b,c,d,h in ((F(1),F(0),F(2),F(0),8),
                      (F(5,4),F(3,4),F(1,6),F(5,6),7)):
        rates=(a,b,c,d)
        u,v=batch(((tuple(range(n)),h,rates) for n in (2*h+1,2*h)),E.p)
        assert tuple(x-y for x,y in zip(u,v))==E.pressure(rates,h)
    print("2 exact independent long-interval increment controls",flush=True)

if __name__=='__main__':
    p=ArgumentParser();p.add_argument('--part',choices=['all','algebra','seven','eight','direct'],default='all');args=p.parse_args()
    if args.part in ('algebra','all'):algebra()
    if args.part!='algebra':
      with Engine() as E:
        if args.part in ('seven','all'):check7(E)
        if args.part in ('eight','all'):check8(E)
        if args.part in ('direct','all'):direct(E)
