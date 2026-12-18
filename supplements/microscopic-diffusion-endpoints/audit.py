from fractions import Fraction as F
from itertools import product

def main():
    k=F(1,2)
    mass=2/k;m2=F(4)/k**3
    assert mass==4 and m2==32 and m2/mass==8 and m2/(4*mass)==2
    print("exact Laplace mass, variance, and weak-coupling coefficient controls")
    n=0
    for size in range(2,10):
        # Constant Perron vector for a positive symmetric convolution
        # on a finite ring; use the uniform inner product.
        K=[[F(1,1+min((i-j)%size,(j-i)%size)) for j in range(size)] for i in range(size)]
        scale=sum(K[0]);A=[[x/scale for x in row] for row in K]
        x=[F(j) for j in range(size)]
        D=[x[i]-sum(A[i][j]*x[j] for j in range(size)) for i in range(size)]
        assert sum(x[i]*D[i] for i in range(size))/size==sum(A[i][j]*(x[i]-x[j])**2 for i,j in product(range(size),repeat=2))/(2*size)
        for i in range(size):
            assert D[i]==sum(A[i][j]*(x[i]-x[j]) for j in range(size))
            n+=1
    print(f"{n} exact commutator and Dirichlet energy controls")

if __name__=='__main__':main()
