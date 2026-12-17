# Explicit finite Hankel witnesses for the contiguous-interval extinction sequence

The [all-word theorem](../finite-state-exclusion/proof.md) does **not**
by itself say that the one-parameter sequence
\[
a_n(\lambda)=\mathbb P_{\{1,\ldots,n\}}(\tau<\infty),\qquad a_0=1,
\]
has infinite Hankel rank at any particular \(\lambda\). We instead
give two explicit, separate results on its consecutive square
Hankel matrices \(H_d=(a_{i+j})_{0\le i,j\le d}\):
an analytic large-infection threshold for every prescribed \(d\),
and exact finite interval certificates at several fixed parameters.
Below \(\lambda\) is the infection rate per directed nearest-neighbor
edge, and recovery rate is one.

## 1. A strict order-two result throughout survival

Write \(p=\bar\nu(\eta(0)=1)>0\), \(q=1-p=a_1\),
\(b=\bar\nu(01)=\bar\nu(10)\), \(u=\bar\nu(11)=p-b\), and
\(t=\bar\nu(101)\). Singleton and adjacent-pair stationarity give
\[
p=2\lambda b,\qquad u=\lambda(b+t).
\]
The second identity counts both neighboring ways to create a pair
and both recoveries destroying it. Thus
\(t=p(\lambda-1)/(2\lambda^2)\). The upper contact-process law is
downward FKG; conditioning the middle site to be vacant gives
\(tq\ge b^2\). This property and the parameter convention are
recorded in [Liggett–Steif, *Stochastic domination*, eq. (5)](https://arxiv.org/pdf/math/0504530#page=7).
Substitution gives \(q\ge 1/(2\lambda-1)\). Since
\(a_2=a_1-(1-a_1)/(2\lambda)\) by the singleton generator equation,
\[
\det H_1 = p\bigl(q-1/(2\lambda)\bigr)
      \ \ge\ \frac{p}{2\lambda(2\lambda-1)} >0.
\]
This uses the abstract law and its stationarity, not a numerical
estimate of \(p\) or the critical value.

## 2. Catalan leading minors and an explicit growing threshold

Let \(c(\emptyset)=1\) and
\[
c(A)=\frac{1}{\beta(A)}\sum_{x\in A}c(A\setminus x),
\quad \beta(A)=2\,\#\text{occupied runs of }A.
\]
These are the leading coefficients of paths that recover all sites
before any birth. Writing \(\mathsf C_n=\frac1{n+1}\binom{2n}{n}\),
the Catalan convolution gives exactly
\(c(A)=\prod_{\rm runs}\mathsf C_l/2^l\), where \(l\) is run length.
Removing a site splits one run into two, and summing its possible
positions contributes \(2c(A)\) per run, as required. For a dense
interval, multiplying the stated death-only path weights shows
\[
(2\lambda)^n a_n\ \ge\
\mathsf C_n\prod_{j=1}^n(1+j/(2\lambda))^{-1}
\ \ge\
\mathsf C_n\bigl(1-n(n+1)/(4\lambda)\bigr).
\]
Indeed in any death permutation the first-step denominator is
\(j+\lambda\beta\) at count \(j\), with \(\beta\ge2\);
the product error is at most the sum of its factor errors.

For the upper bound use the classical renewal avoidance witness
of [Holley–Liggett](https://doi.org/10.1214/aop/1176995567).
Its inter-renewal tail is
\(F(j+1)=\mathsf C_j/(2\lambda)^j\), as in
[Liggett–Steif, eqs. (10)–(12)](https://arxiv.org/pdf/math/0504530#page=8)
and [Konno, §2.2.1](https://www.math.kobe-u.ac.jp/publications/rlm03.pdf#page=39).
Its empty-\(n\) cylinder has probability
\(\varrho\sum_{j\ge n}F(j+1)\), with stationary renewal density
\(\varrho\le1\), and upper-bounds \(a_n\).
Since the consecutive tail ratio is \(<2/\lambda\),
\((2\lambda)^n a_n\le \mathsf C_n/(1-2/\lambda)\) for \(\lambda>2\).
In particular for \(\lambda\ge4\),
\[
\big|(2\lambda)^n a_n-\mathsf C_n\big|
 \ \le\ \mathsf C_n \max\{4,n(n+1)/4\}/\lambda .
\tag{1}
\]

The Catalan Hankel matrix of order \(d+1\) is \(LL^\top\),
where \(L_{ij}\) counts nonnegative Dyck prefixes of length \(2i\)
ending at height \(2j\). Split a Dyck path at time \(2i\) and
reverse its suffix to see the identity. Its unit lower-triangular
inverse \(P\) has the coefficients of the monic polynomials
\(p_0=1,\ p_1=x-1,\ p_{n+1}=(x-2)p_n-p_{n-1}\) for \(n\ge1\).
For a direct verification let \(J\) be the tridiagonal matrix
with off-diagonals one and diagonal \(1,2,2,\ldots\), counting
two-step even-height Dyck transitions. Then \(L_{ij}=(J^i)_{0j}\)
and \(p_j(J)e_0=e_j\). The coefficient \(\ell^1\) norm of \(p_j\)
is at most \(4^j\); therefore the Catalan Hankel minimum eigenvalue
is at least \(1/((d+1)16^d)\). By (1) and diagonal scaling of \(H_d\),
the following sufficient (not optimal) condition makes it
positive definite:
\[
\lambda\ge \max\!\left\{4,\,
2(d+1)^2 16^d \mathsf C_{2d}
       \max\{4,d(2d+1)/2\}\right\}.
\]
In particular this proves leading-order Catalan structure as
\(\lambda\to\infty\). It does **not** prove infinite rank of
the *contiguous* sequence at a fixed arbitrary \(\lambda\).

## 3. Exact fixed-parameter certificates

Work with \(y(A)=(\lambda/2)^{|A|}g(A)\), where \(g\) is extinction
probability. For \(\lambda\ge2\), \(0\le y(A)\le1\) by
[Liggett–Steif, Theorem 2.1](https://arxiv.org/pdf/math/0504530#page=9)
(their \(\beta=2\lambda\)); this domination bound also follows
from the classical renewal tail hazard. The exact first-jump
equation is
\[
y(A)=\frac{\lambda\sum_{x\in A} y(A\setminus x)
     +4\sum_{x\notin A}n_A(x)y(A\cup x)}{2(|A|+\lambda\beta(A))},
\qquad y(\emptyset)=1
\]
where \(n_A(x)\) counts occupied neighbors. Translation and
reflection allow canonical bitmasks. The supplied solvers use
integer interval arithmetic at denominator \(2^{104}\), divide
outward, and bound \(\lambda\le10000\) and span \(\le60\) so
the weighted sums fit in unsigned 128 bits.

* The birth-budget solver cuts after one more birth than the
  budget, bounding the continuation by \([0,1]\). Death moves
  decrease cardinality at fixed budget; births decrease the
  budget. This gives finite exact recursive enclosures.
* The spatial solver cuts when occupied span first exceeds a
  cap. Interior updates start at \([0,1]\), and replace each
  endpoint by the monotone tightening from the first-jump
  equation. Every finite number of such sweeps encloses the
  true value without needing convergence or a floating-point
  calculation. At escape, the upper endpoint can be tightened
  by the Holley–Liggett renewal probability of avoiding the
  mask; the lower endpoint is zero.

For the renewal upper cutoff the code uses \(q_0=2/\lambda<1\)
and \(B_j=\mathsf C_j/4^j\), so \(F(j+1)=q_0^j B_j\).
Take a frame of length \(L\) containing \(k\) forbidden
(occupied test) sites, let \(m(j)\) count those strictly
before \(j\), and let \(a_j\) be the probability that \(j\)
is a renewal and prior tested sites were avoided, divided
by \(\varrho q_0^{m(j)}\). It is zero on forbidden sites.
For allowed \(j\) it is the sum of a first arrival
\(q_0^{j-m(j)}B_j\) and contributions from allowed \(i<j\):
\[
a_i q_0^{j-i-1-(m(j)-m(i))}
                (B_{j-i-1}-q_0 B_{j-i}).
\]
The normalized probability of no renewal in the frame is at
most \(q_0^{L-k}B_L/(1-q_0)\) after dropping the factor
\(\varrho\le1\). Each last allowed renewal contributes at
most \(a_i q_0^{L-i-1-(k-m(i))}B_{L-i-1}\).
All exponents are nonnegative. Also \(a_i\le1/\varrho\le2\)
by the conditional zero hazard and \(\varrho\ge1/2\).
The code uses \(2^{56}\)-precision directed upper bounds for
this auxiliary calculation, then embeds them into the main
\(2^{104}\) precision. The separate Fraction replay checks
both interval algorithms on small cases and the renewal
cutoff against an independent inclusion-exclusion formula.

The enclosed contiguous values form a Hankel interval.
Congruence by the Catalan inverse, after the scaling
in (1), gives an exact rational midpoint \(A\) and
entrywise absolute error matrix \(E\). The code checks that
\(A\) is positive definite and
\(\max_i\sum_j |(A^{-1})_{ij}|\sum_k E_{jk}<1\).
By the Neumann criterion the whole symmetric segment from the
midpoint to any enclosed Hankel matrix is nonsingular and its
inertia stays positive. An additional arbitrary error of at
most the reported robustness in **unscaled extinction
probabilities** still keeps the corresponding matrix
nonsingular (that weaker conclusion does not require an
approximation to preserve symmetry). The code propagates that
error through the same diagonal and Catalan congruence and
checks a strict inverse-norm margin.

| Infection rate | Certified Hankel order | Span cap | Sweeps | Extra raw-entry error allowed |
|---:|---:|---:|---:|---:|
| 3 | 4 | 20 | 256 | \(10^{-6}\) |
| 4 | 5 | 20 | 128 | \(10^{-9}\) |
| 5 | 5 | 20 | 128 | \(10^{-9}\) |
| 8 | 6 | 20 | 64 | \(10^{-13}\) |
| 12 | 7 | 20 | 64 | \(10^{-18}\) |
| 20 | 8 | 20 | 64 | \(10^{-24}\) |
| 70 | 8 | 20 | 32 | \(10^{-31}\) |
| 200 | 9 | 20 | 32 | \(10^{-42}\) |

These are positive lower witnesses for the order, not maximality
claims where a wider interval or bigger matrix did not certify.
No numerical probability is treated as an unrounded value.
The computational result concerns this contiguous subseries; the
[global finite-state result](../finite-state-exclusion/proof.md)
concerns all masks. Neither changes a critical infection rate.
