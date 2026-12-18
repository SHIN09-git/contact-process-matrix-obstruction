# Algebraic third-jet nullspace and finite row certificates

Let S={j>0:r_j>0} be infinite and r_j nonnegative with r_j→0. Work
with the oriented coefficient rows C(x,y) in
[the tail-inverse note](../capped-infinite-support-inverse/proof.md),
which are valid for summable r. For the algebraic argument consider an
*arbitrary real sequence* c on S, set c=0 off S, and impose the zero
C rows. We make no boundedness, convergence or box assumption on c.

## 1. The odd-only case

Let h be the greatest common divisor of S. If all members of S/h
are odd, their pairwise sums and nonzero differences are outside S.
For distinct a<b in S the two rows at successive gaps (a,b) and
(a,b-a) give
```
 -r_b c_a + r_a c_b=0,        r_b c_a+r_a c_b=0.
```
Thus c_a=c_b=0. In this case these two rows already certify any target
in S with any other supported anchor. This argument needs no tail
decay (or full knowledge of h when the supports of both sum and
difference have been checked directly).

## 2. The mixed-divisibility case

If S/h contains an even and an odd, choose x,v in S with those
respective reduced parities. Write g=gcd(x,v) and
p=lcm(x,v)=x(v/g)=v(x/g). The two positive repeat counts p/x,p/v
have opposite parity, since g/h is odd. Take y beyond a fixed
threshold ensuring r_j<min(r_x,r_v)/2 at every j>=y. For each anchor
k in {x,v}, write t_k=c_k/r_k. The exact single-step relation proved
in the previous note gives, by iteration,
```
 c_(y+p) + t_k r_(y+p)
    = s_k B_k(y) (c_y+t_k r_y),
 s_k=(-1)^(p/k), B_k(y)=(r_k-r_(y+p))/(r_k-r_y)>0.
```
This is an identity from the finitely many rows C(k,y+ik), for
0<=i<p/k. The coefficients are defined since the denominators are
strictly positive. The two signs differ; equating the expressions
for c_(y+p) makes the absolute coefficient at c_y equal to B_x+B_v.
Each B lies between 1/2 and 2, uniformly in the tail. Consequently
```
 |c_y| <= 2(|t_x|+|t_v|)(r_y+r_(y+p)).
```
In particular c_y→0. The ordinary tail argument now applies without
any box bound: along each residue class the modulus of
(c_y+t_k r_y)/(r_k-r_y) is constant and tends to zero. This holds
for every supported k by taking its own sufficiently large
threshold. Hence c_y/r_y=-t_k for all sufficiently large supported
y. Infinitely many such y make all t_k coincide, and the tail
identity then negates this common value. Thus c=0.

## 3. From algebraic uniqueness to finite reconstruction

In the real vector space V of finitely supported coefficient
vectors on S let W be the span of all restricted rows C(x,y).
If e_d were not in W, the nonzero element e_d+W of the quotient
would admit a linear functional taking value 1 there: extend that
one element to a basis (the space is countably generated). Pulling
the functional back to V gives a real sequence on S by evaluating
the coordinate vectors. It annihilates all C rows but has c_d=1,
contradicting Sections 1–2. Therefore e_d is a linear combination
of finitely many probe rows. For finitely many target distances
one may take the union of their finite certificates.

The existence is constructive at the level of exact rank queries:
for M≥target, measure r_j for j≤M; include rows with x+y≤M restricted
to these nonzero columns; Gaussian elimination tests whether each
target coordinate functional is in their span. The zero
restricted columns are not included, and no row contains an
unmeasured larger distance. When all target vectors enter the span,
the same row computations applied to measured C values recover the
biases. A zero target total already gives zero bias. Enlarging M
must terminate for the requested targets by finiteness of each
combination. This is a protocol for exact real data, not a claim of
numerically certified zero tests or stability when the data are noisy.

## 4. No uniform finite prefix or error bound

For arbitrary M≥1 take r_1=1 and all other positive weights at
indices ≥M+2, geometrically summable. Change b_1 between ±1 and set
all other biases zero. The exact first and third data within the
tested prefix are identical: a nonzero coefficient at coordinate
1 would require another supported magnitude there. Thus no fixed
prefix length recovers even b_1 uniformly on the infinite-support
class. A disjoint obstacle, the previous note's arbitrarily
small positive tail, shows no uniform modulus for errors even with
all triples. Neither observation contradicts the finite-probe
pointwise reconstruction.
