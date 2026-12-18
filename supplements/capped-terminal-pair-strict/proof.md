# Strict pair excess from a normalized forward identity

For the finite-range abstract process use the exact terminal
pattern coefficients of [the critical pair theorem](../capped-terminal-critical-pairs/proof.md)
and κ_T from [the terminal layer theorem](../capped-terminal-poisson/proof.md).
We use one classical external input: van den Berg, Häggström
and Kahn, *Some conditional correlation inequalities for
percolation and related processes*, Theorem 3.3
([published DOI](https://doi.org/10.1002/rsa.20102),
[open text](https://arxiv.org/abs/math/0408176)).
It gives positive association of the finite-time occupation
variables given specified zeros, for deterministic initial
state, including finite directed weighted graphs. Use it
only in finite restricted intervals and by limits below.

## 1. A finite normalized identity

Work first on a finite unpadded interval with all sites
initially occupied. Write q_A for the probability at time
t of exact occupied set A, q0=q_empty, and p_A=q_A/q0.
For distinct i,j put a=p_i, b=p_j, d=p_ij, D=d-ab.
The conditional association with all other sites vacant
implies D≥0. For a third site k use
```
 c=p_k, x=p_ik-a c≥0, y=p_jk-b c≥0.
```
The inequalities use the same theorem applied to the
respective pairs. Also condition on all sites except
i,j,k vacant, and marginalize site k: the resulting
two-site odds determinant is nonnegative:
```
 (1+c)(d+p_ijk) ≥ (a+p_ik)(b+p_jk).
```
In particular if D=0, this implies
```
 S_k:=p_ijk-b p_ik-a p_jk+(2ab-d)c ≥ x y/(1+c).
```
This is a constraint on the combination of triple
terms at equality; it does not presume association
when conditioning a site occupied.

Let λ_ij be the arrow rate i→j, r_ij=λ_ij+λ_ji,
and L_i the total outgoing rate from i. The absorbing
transition, state-one and state-two forward equations are
```
 q0'=∑_k q_k,
 q_i'=∑_(k≠i) q_ik-(1+L_i)q_i,
 q_ij'=∑_(k≠i,j) q_ijk + λ_ij q_i + λ_ji q_j
                        -(2+L_i+L_j-r_ij)q_ij.
```
Normalize and subtract the derivative of ab. The exact
result is
```
 D' = ∑_(k≠i,j) S_k -[2+L_i+L_j-r_ij+2(a+b)]D
                      + r_ij ab + λ_ij a+λ_ji b .
```
For example k=i,j terms from the derivative of q0
combine with the extra pair terms in the one-site
derivatives to contribute -2(a+b)D. The remaining
disjoint k terms have exactly the displayed S_k.

## 2. Bulk limit and strict sign

Take i,j in the bulk of a growing unpadded interval
with fixed separation d0. By the finite range path
transfer and a bounded block enforcing even
terminal paths at marked sites, p_i,p_j→κ_T and
p_ij→d_2,d0(T). These limits are differentiable
locally in T: the insertion formula is analytic
near every T>0, with the finite-volume bulk
convergence and its derivatives following from
the same isolated spectral contour. Finite-volume
outgoing rates in the bulk equal L. For k far from
both marks, the same separated insertion factorization
gives exponentially small deviation from
```
 p_ijk = p_ij p_k,  p_ik=a p_k,  p_jk=b p_k
```
uniformly in k, including boundary k. For this uniform
statement take the spectral split across the gap
separating k from the fixed pair; both finite
un-padded boundary vectors have bounded norms, and
the normalized single, pair and combined insertions
have bounded norms. Expanding the connecting
ordinary transfer as leading rank-one plus its
exponentially small remainder shows the product
factorization up to exponentially small errors
in that gap (and the exponentially small error
from normalizing q0). The terms are zero in S_k
under the exact product. This gives a uniformly
summable tail in the separation from the fixed pair
and permits passage of its sum to the bulk
identity, with k indexed now by all integers.
All conditional association inequalities pass
through the same finite-pattern limits.

Consider the nonnegative analytic function
`D_d0(t)=d_2,d0(t)-κ_t²` on t>0. At a hypothetical
zero it has derivative zero, while each S_k in
the bulk equation is nonnegative by Section 1.
If r_d0>0 the remaining direct term
r_d0 κ²+λ_ij κ+λ_ji κ is strictly positive
(κ>0); contradiction. So there is strictness at
every t>0 for any directly linked distance.

Induct on graph distance in the **undirected**
graph obtained by forgetting the orientation
of nonzero jump edges. If i,j in the same component
are linked by a path of length at least two, take
a first intermediate site k on a shortest path.
The i,k and j,k graph distances are smaller, hence
their pair deviations x,y are both strictly positive
at any proposed zero time for i,j. Then S_k>0 by
Section 1, again a contradiction. The components
are exactly the residue classes modulo the gcd g.
For distinct components the whole graphical process
factorizes in finite intervals; the exact normalized
two-site pattern is the product of the two one-site
ratios, proving equality at those distances.
No uniform strict lower bound in T or distance is
claimed.

## 3. A positive pair sum rule and the cap-root bound

Let (F(t,z)=loglambda(t,z)) for the finite-range
terminal fugacity transfer of the critical pair
proof; at z=0 it is log r_t. The finite unpadded
generating (Z_n(t,z)=E z^{|X_t|}) has uniformly
analytic normalized log in a neighborhood of (T,0)
converging locally to F by the dominant transfer.
In particular
```
 F_zz(T,0)= -κ_T² +2∑_(d>=1)(d_2,d(T)-κ_T²).
```
Indeed the finite log's second z derivative at 0 is
`2∑_(i<j)(p_ij-p_i p_j)-∑_i p_i²`. Divide by n,
use bulk limits and a summable uniform bound in
|i-j| by rank-one factorization across the gap,
as in Section 2. Endpoint sites are negligible
for fixed distances. On the other hand the
un-padded generator yields
```
 q0'' = 2∑_(i<j)q_ij -∑_i (1+L_i)q_i .
```
Consequently the same normalized second derivative
satisfies (F_zz(T,0)=κ'_T+(1+L)κ_T); the
finitely many boundary corrections L_i≠L vanish
after dividing by n, by the uniformly bounded terminal
insertion coefficients. This proves
```
  2∑_(d>=1)(d_2,d(T)-κ_T²)
                 = κ'_T+(1+L)κ_T+κ_T² >=0.
```

Write b0=1+L. Since κ_T>0 and κ_T~1/T from
the one-recovery small-cap expansion, the inverse
y(T)=1/κ_T starts at zero and obeys
y'<=b0 y+1. Integration of the scalar inequality
gives the stated lower bound for κ_T.
Integrate it from T to infinity, using that r_t
monotonically tends to the eventual vacancy root
r (sup over t commutes with sup over finite sizes
by supermultiplicativity). Since
(∫_T^∞ b0/(e^(b0t)-1)dt=-log(1-e^-b0T)),
the cap-root upper inequality follows. For L=0
everything reduces to independent unit recoveries
with equality in the sum rule and the cap bound.
All results here are about this abstract finite-
range mathematical model.
