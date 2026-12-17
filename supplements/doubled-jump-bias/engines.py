from pathlib import Path
from fractions import Fraction as F
from functools import cache
from math import factorial,lcm
import subprocess

here=Path(__file__).resolve().parent
import mobius as mod

def batch(data,engine):
    # Each line is an induced set and one rational rate profile.
    for S,h,rates in data:
        sc=lcm(*(z.denominator for z in rates))
        line=(len(S),h,sc,*(int(rates[j]*sc) for j in (3,1,0,2)),*S)
        engine.stdin.write(' '.join(map(str,line))+'\n')
        engine.stdin.flush()
        R=list(map(int,engine.stdout.readline().split()))
        assert len(R)==h+1
        n=len(S)
        V=[F(v,sc**(n+i)*factorial(n+i)) for i,v in enumerate(R)]
        assert V[0]==1
        E=[F(0)]
        for k in range(1,h+1):
            E.append(V[k]-sum((j*E[j]*V[k-j] for j in range(1,k)),F(0))/k)
        yield E

class Engine:
  def __enter__(self):
    self.p=subprocess.Popen([str(here/'matrix')],text=True,stdin=subprocess.PIPE,stdout=subprocess.PIPE)
    return self
  def __exit__(self,*_):
    self.p.stdin.close()
    assert self.p.wait()==0
  def pressure(self,rates,h=8):
    C=mod.weights((-2,-1,1,2),h)
    needed={U:j for j,cl in enumerate(C) for U in cl}
    seq=list(needed)
    ans=dict(zip(seq,batch(((S,needed[S],tuple(map(F,rates))) for S in seq),self.p)))
    return tuple(sum((c*ans[U][j] for U,c in cl.items()),F(0)) for j,cl in enumerate(C))
