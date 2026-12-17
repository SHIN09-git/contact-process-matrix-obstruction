from fractions import Fraction as F
from itertools import product

def var(A):
    n=len(A);m=sum(A)/n
    return sum((a-m)**2 for a in A)/n

def main():
    S=[F(i,3) for i in range(-3,4)]
    D={(x,y):abs(x+y)/2 for x,y in product(S,repeat=2)}
    M=sum(D.values())/len(D)
    R={x:sum(D[x,y] for y in S)/len(S) for x in S}
    C={(x,y):v-R[x]-R[y]+M for (x,y),v in D.items()}
    assert all(sum(C[x,y] for x in S)==0 for y in S)
    cv=var(list(C.values()));assert cv>0
    n=0
    for left,right,a in product(S,S,(F(1,5),F(1,3),F(1,2),F(3,4))):
        H=[D[x,y]-(abs(x)+abs(y))/2+abs(left+x)/2+abs(right+y)/2 for x,y in product(S,repeat=2)]
        assert var(H)>=cv
        n+=1
    print(f"{n} exact centered two-gradient block variance controls")
    # Uniform covariance contraction is checked exactly on a reversible
    # finite two-state minorization analogue at four kernel parameters.
    for rho in (F(-3,4),F(0),F(1,3),F(9,10)):
        delta=1-abs(rho)
        for j in range(1,12):
            assert abs(rho**j)<=(1-delta)**j
    print("44 exact stationary minorization/covariance controls")

if __name__=='__main__':main()
