from itertools import combinations,product
def arc(D,i,j,n):return (j-i)%n in D
def pairhist(D):
 u={}
 for i,j in combinations(range(7),2):
  k=sum(arc(D,i,m,7) and arc(D,j,m,7) for m in range(7))
  u[k]=u.get(k,0)+1
 return u
assert pairhist({1,2,4})=={1:21}
assert pairhist({1,2,3})!={1:21}
checks=0
for DS in ({1,2,4},{1,2,3}):
 for state in product((0,1,2),repeat=7):
  S=[i for i,x in enumerate(state) if x]
  P=[i for i,x in enumerate(state) if x==2]
  assert 2*sum(arc(DS,i,j,7) for i in S for j,x in enumerate(state) if not x)==len(S)*(7-len(S))
  assert len(P)<=len(S)
  checks+=1
print('n=7 pair common-out-neighbor histograms',pairhist({1,2,4}),sorted(pairhist({1,2,3}).items()))
print('exact occupancy/never-removed cut-state checks',checks)
