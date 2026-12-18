from fractions import Fraction as F

def main():
    n=0
    for j in range(1000):
        x=F(j,1000)
        assert 1/(1-x)**2>=1+2*x
        n+=1
    print(f"{n} exact center Dirichlet width inequality controls")
    # E|X-Y|=2 integral F(1-F), F=u-sin(2 pi u)/(2 pi).
    # The pairs below are coefficients of 1 and pi^-2, respectively.
    quadratic=(F(1,6),F(0))
    cross=(F(0),F(-1,2))
    sine_square=(F(0),F(-1,8))
    ans=tuple(2*sum(v) for v in zip(quadratic,cross,sine_square))
    assert ans==(F(1,3),F(-5,4))
    print("exact ground-state small-coupling moment 1/3 - 5/(4 pi^2)")
if __name__=='__main__':main()
