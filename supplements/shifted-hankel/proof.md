# Quantitative strict vacancy correlations and shifted Hankel minors

Use the symmetric nearest-neighbor abstract contact process on Z, with
recovery rate one and infection rate λ per oriented edge. Assume the
upper stationary law is nontrivial. Write q(U) for its probability
that all sites in a finite set U are vacant and put q=q({0}), p=1−q,
a=1+2λ. Thus p>0, q(U)>0: suppress incoming arrows to U for one
unit of time and require a recovery at each of its sites. Define, for
distinct x,y outside a finite B,
\[
D_B(x,y)=q(B)q(Bxy)-q(Bx)q(By).
\]
Juxtaposition denotes set union. We prove
\[
D_B(x,y)\ \ge\
\frac{q(B)}{(|B|+1)(2a)^{|B|}}\,
\frac{\lambda q^2p}{2a}
       \left(\frac{\lambda}{8a^2}\right)^{|x-y|-1}>0.
\tag{1}
\]
In particular all contiguous 2×2 Hankel minors shifted equally on the
row and column indices are positive definite, including shifts not
covered by the unshifted order-two computation in
[the interval notes](../contiguous-hankel-certificates/proof.md).
This is not a claim of infinite rank for the contiguous sequence.

The non-strict inequality and its local-generator proof are classical:
[Belitsky–Ferrari–Konno–Liggett, Theorem 1.4 and §2](https://mate.dm.uba.ar/~pferrari/reprints/051.pdf).
The graphical result and the preservation theorem for downward FKG
are discussed in [Liggett, Theorem 1.8(a)](https://arxiv.org/abs/math/0507392).
Below we keep explicit positive source terms from such a local
decomposition at stationarity, and sum over all possible deletions
of conditioning sites. We make no priority claim about strictness.

## 1. Keep the positive source of a stationary derivative

For a conditioning event E that a fixed set is vacant, let a_E,b_E
be the two conditional vacancy probabilities and k_E their
covariance. Downward FKG gives k_E≥0 and ensures that adding a
condition of vacancy at one more site increases both a_E and b_E.
This includes conditions at x or y themselves; then that variable
is constant under the enlarged condition.

For two nested conditioning sets with positive probabilities Q,R,
write their vacancy-cylinder 2×2 arrays as Q(1,a_0,b_0,j_0) and
R(1,a_1,b_1,j_1). Take their mixture with weights 1-e,e.
The determinant of the mixture is
\[
 (1-e)^2 Q^2 k_0+e^2 R^2 k_1+
 e(1-e)QR\big[k_0+k_1+(a_0-a_1)(b_0-b_1)\big].
\tag{2}
\]
This follows by multiplying the four entries, and all the terms in
brackets are nonnegative. Differentiation below is per unit event
rate, at e=0 (where e=1−exp(−rate·t) for the single-clock dynamics).

For a recovery at u∈B, each q event in the four entries changes
from the B conditioning set to C=B\{u} on the recovery event, with
x,y unchanged. Thus the single-clock derivative is −2D_B plus a
nonnegative term at least q(B)D_C/q(C), by (2). For an arrow whose
destination is in B, the change is from B to B with its source
adjoined (the source must also be vacant after considering that
single arrow). Its derivative is likewise −2D_B plus a nonnegative
term by (2). If the source already lies in B, the result is just
zero and the decomposition remains valid. All terms for clocks
whose destination is outside B∪{x,y} vanish.

A recovery at x or y instead gives exactly −D_B. An arrow z→x
changes only the two entries involving the event x vacant:
they are replaced on the arrow occurrence by vacancy also at z.
Its derivative is −D_B plus
\[
T_B(z;x,y)=q(B)q(Bxyz)-q(Bxz)q(By)\ge0,
\tag{3}
\]
where nonnegativity follows from association in the B-vacant law
for the two decreasing events “x and z vacant” and “y vacant.”
The arrow into y is symmetric. Formula (3) applies also to z=y.

Each derivative's negative coefficient is two times the clock rate
for a destination in B and one times the clock rate for a destination
in {x,y}. Their sum is exactly 2a(|B|+1). The derivative of each of
the four cylinders is a finite local generator sum, and its full
value is zero by stationarity. The product rule is linear in those
cylinder derivatives, so the individual determinant derivatives
sum to zero as well. Hence, discarding nonnegative sources except
the recoveries in B, we obtain for m=|B|≥1
\[
\frac{D_B(x,y)}{q(B)}
\ \ge\ \frac{1}{2a(m+1)}
             \sum_{u\in B}\frac{D_{B\setminus\{u\}}(x,y)}
                                  {q(B\setminus\{u\})}.
\]
Induction gives D_B/q(B)≥ D_empty/[(m+1)(2a)^m]:
the m deletion terms cancel the denominator m in the previous
inductive bound. This step is uniform in the location of the
conditioned sites.

## 2. Propagate positivity along a path of edges

For neighboring x,y use the arrow y→x and retain its source term
in (3), with B empty. It is q(xy)(1−q(y))≥q²p by association.
The stationary negative coefficient is 2a, so
D_empty(x,y)≥λ q²p/(2a).

For distance at least two let z be the neighbor of x on the path
to y (in particular z≠y). In the same unconditioned calculation,
\[
T_\emptyset(z;x,y)
=\frac{D_{\{x\}}(z,y)}{q(x)}
+\frac{q(xz)}{q(x)}D_\emptyset(x,y).
\]
The second term is nonnegative. Apply §1 with a single conditioning
site to the first term to get
\(T_\emptyset \ge D_\emptyset(z,y)/(4a)\).
Retaining this single arrow source, the same stationary coefficient
2a now gives \(D_\emptyset(x,y)\ge\lambda D_\emptyset(z,y)/(8a^2)\).
Iterate to neighboring sites and apply §1 to obtain (1).

## 3. Consecutive intervals

With a_n=q([1,n]) (a_0=1), duality identifies a_n with finite-seed
extinction probability for the symmetric model. Set x=0, y=n and
B=[1,n−1]. Translation invariance gives, for n≥1,
\[
a_{n-1}a_{n+1}-a_n^2
\ \ge\ \frac{a_{n-1}\lambda q^2p}{n(2a)^n}
      \left(\frac{\lambda}{8a^2}\right)^{n-1}>0.
\]
All diagonals are positive. Thus the successive ratios a_{n+1}/a_n
strictly increase and are never eventually constant. This does not
exclude rational sequences of higher order. The order-two bound in
the interval notes is sharper for n=1; the present result covers all
indices. We do not infer any critical rate, large-n leading exponent,
general strict association for arbitrary functions, or independent
external peer review.

## 4. Finite sets, not just pairs of sites

For disjoint nonempty finite P,Q outside B, write the conditional
vacancy of Q as a product of successive one-site conditional
vacancies, listing any chosen y∈Q first. The ratio of that product
conditioned on BP to the same product conditioned on B has each
factor at least one by downward FKG. For the first factor, conditioning
on BP increases vacancy probability at least as much as conditioning
on B together with any chosen x∈P. Consequently,
\[
\frac{q(B)q(BPQ)}{q(BP)q(BQ)}-1
  \ \ge\ \frac{D_B(x,y)}{q(Bx)q(By)}>0.
\]
Taking B the intersection of two incomparable finite sets gives this
strict and quantitative version of the classical vacancy
log-supermodularity inequality. For comparable sets equality is exact.
