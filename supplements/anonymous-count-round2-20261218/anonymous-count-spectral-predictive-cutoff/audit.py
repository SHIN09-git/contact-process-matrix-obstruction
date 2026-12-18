from decimal import Decimal as D, localcontext
def mul(A,B):
    return [[sum(A[i][k]*B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
def power(A,n):
    I=[[D(i==j) for j in range(3)] for i in range(3)]
    while n:
        if n%2:I=mul(I,A)
        A=mul(A,A);n//=2
    return I
with localcontext() as ctx:
    ctx.prec=80
    A=D(4)/5;B=D(16)/25
    delta=A*A-D(7)/16
    R=(D(7)/20+A*B)/delta
    for den in [10,30,100,300,1000,3000]:
        r=1/D(den)
        t=r*r;z=t*t
        M=[
            [1+D(7)/25*z,D(7)/20*r**3,A*r],
            [D(7)/20*r**3,1+D(7)/16*t,B*r*r],
            [A*r,B*r*r,A*A*t+B*B*z],
        ]
        worst=D(0)
        for s in map(D,[-2,-1,0,1,2]):
            k=int((D(den).ln()+s)/(delta*t)+D('0.5'))
            rows=power(M,k)
            q=rows[1][0]/sum(rows[1])
            q0=rows[0][0]/sum(rows[0])
            expected=R*s.exp()/(1+R*s.exp())
            worst=max(worst,abs(q-expected),abs(1-q0))
        assert worst < D(30)/den
        print(den,format(worst,'.12E'))
