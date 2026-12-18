import sympy as s
from itertools import combinations
z,A,B,a,b,r=s.symbols('z A B a b r')
e,f=A-a,B-b
L=s.Matrix([[-e-f,e,f,0],[r,-r-B,0,B],[r,0,-r-A,A],[0,r,r,-2*r]])
p=(z*s.eye(4)-L).det()
assert s.simplify((-s.diff(p,r)/s.diff(p,z)).subs({r:0,z:-A})+1-a/(B-a-b))==0
K=L[1:,1:]
u=(z*s.eye(3)-K).inv()*s.Matrix([r,r,0])
q1=s.factor(1-u[0]);q2=s.factor(1-u[1])
D=(z*s.eye(3)-K).det()
assert s.factor(q1*s.diff(q2,z)-q2*s.diff(q1,z)+r*z*z*(A-B)*(A+B+3*r+2*z)/(D*D))==0
for mark in (A,B):
  assert s.simplify((-s.diff(D,r)/s.diff(D,z)).subs({r:0,z:-mark})+2)==0
print('symbolic shared pure-birth pair/K slopes and Wronskian verified')
for n in (3,4,5):
  W={(i,j):2**(i*n+j) for i in range(n) for j in range(n) if i!=j}
  AA=[sum(W[i,j] for i in range(n) if i!=j) for j in range(n)]
  ps=[]
  for i,j in combinations(range(n),2):
      pars={A:AA[i],B:AA[j],a:W[j,i],b:W[i,j],r:1}
      v=s.Poly(s.div(p.subs(pars),z,z)[0],z)
      assert v.degree()==3 and s.discriminant(v)!=0
      kp=s.Poly(D.subs(pars),z)
      wr=s.Poly((z*(A+B+3*r+2*z)).subs(pars),z)
      shapes=s.Poly(((A+2*r+z)*(B+r+z)*(A+r+z)*(B+2*r+z)).subs(pars),z)
      assert s.rem(kp*wr*shapes,v)!=0
      assert s.resultant(kp*shapes,v)!=0
      for f in ps:assert s.resultant(v,f)!=0
      ps.append(v)
  print('exact nonzero common-clock spectrum resultants: n',n,'pairs',len(ps))
