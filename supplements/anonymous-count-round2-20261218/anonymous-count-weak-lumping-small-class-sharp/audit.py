import sympy as s
k,j,l,a,b,t=s.symbols('k j l a b t',positive=True)
C=lambda x:s.sympify(x)*(x-1)/2
U,V,W,X,Y,Z,P,Q,R=vars=s.symbols('U V W X Y Z P Q R')
def holding(m,u,v,i,j,clock=True):return (a*i+b*j if clock else 0)+(m-i)*u(i,j)+(l-j)*v(i,j)
def linkage(m,u,v,i,j,clock=True):return a*i*u(i-1,j)+b*j*v(i,j-1)
def diffs(m,u,v,clock=True):
    return [s.expand(f(m,u,v,0,k,clock)-f(m,u,v,i,k-i,clock)) for f in [holding,linkage] for i in range(1,m+1)]
u=lambda i,j:U*i+V*j+W*i*j+X*C(j)
v=lambda i,j:Y*i+Z*j+P*C(i)+Q*i*j+R*C(j)
E,y=s.linear_eq_to_matrix([s.Poly(z,k).nth(i) for z in diffs(2,u,v) for i in [2,1,0]],vars)
assert s.factor(E[[0,1,2,4,5,6,7,10,11],:].det()-2*a*(a-b)**3*(l+1)*(l+2))==0
K=(b-a)/(l+2);H=K*K*(l+2)/(a*(l+1))
quad=dict(zip(vars,[2*b*K/a,b*K/a,0,0,3*K,2*K,6*H,3*H,2*H]))
assert E.subs({})*s.zeros(9,1)==s.zeros(12,1)
assert all(s.factor(x)==0 for x in E*s.Matrix([quad[x] for x in vars])-y)
u1=lambda i,j:t*b*(l+1)*j
v10=lambda j:t*j*(a*(l+1-j)+b*j)+(b-a)*j/(l+1)
v11=lambda j:t*(j+1)*(a*(l-1-j)+b*(j+2))+(b-a)*(j+2)/(l+1)
v1=lambda i,j:v10(j)+i*(v11(j)-v10(j))
assert all(s.factor(x)==0 for x in diffs(1,u1,v1))
def u0(i,j):
    M=a*(l-j)+b*j
    return b*(l+1)*(j*(M+2*a)+i*((j+1)*(M+2*b)-j*(M+2*a)))
def v0(i,j):
    M=a*(l-j)+b*j;c=a-b
    v0=j*((M+a)*(M+2*a)+b*c*j)
    v1=(j+1)*((M+b)*(M+2*b)+b*c*j-c*(a-2*b))
    v2=(j+2)*((M-a+2*b)*(M-2*a+4*b)+b*c*(j+2))
    return v0+i*(v1-v0)+C(i)*(v2-2*v1+v0)
assert all(s.factor(x)==0 for x in diffs(2,u0,v0,False))
i=s.symbols('i')
assert s.Poly(u0(i,j),i,j).total_degree()<=2
assert s.Poly(v0(i,j),i,j).total_degree()<=3
N=0
for L in range(3,12):
 for A,B in [(2,1),(7,1),(31,3),(5,4)]:
    S={a:A,b:B,l:L}
    for i in (0,1):
      for j in range(L+1):
        if i+j: assert u0(i,j).subs(S)>0; N+=1
    for i in (0,1,2):
      for j in range(L):
        if i+j: assert v0(i,j).subs(S)>0; N+=1
print('exact symbolic linear system, all identities, cubic degree, and',N,'positive rational grid entries')
