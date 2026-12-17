# Death-only intervals, Bessel moments, and the true exponential rate

On the abstract symmetric nearest-neighbor line, take unit
recoveries and λ>0 per oriented edge. Write \(t=1/(2\lambda)\).
For a finite occupied set A let h(A) be the probability that
the process reaches the empty set before any effective birth
(arrow changing the state). Clocks aimed at already occupied
sites do not count as effective births. This is a subset of
extinction, not the stationary extinction probability.

## 1. Exact run factorization

For nonempty A with |A|=k and R(A) runs, the first jump gives
\[
(k+R(A)/t)h(A)=\sum_{i\in A} h(A\setminus i),\qquad h(\emptyset)=1.
\tag{1}
\]
The remaining rate leads to failure of the event. In particular
the total *effective* birth rate is 2λ per run irrespective
of gaps (two arrows aiming at a shared vacancy still count
two distinct clocks). Let \(d_0=1\) and define
\[
(1+nt)d_n=\sum_{i=0}^{n-1}d_i d_{n-1-i},\qquad n\ge1.
\tag{2}
\]
Then \(h(A)=t^{|A|}\prod_{\text{runs}}d_\ell\). To verify, use
\(\sum_{\ell\text{ run}}(1+t\ell)=R(A)+t|A|\) in (1);
deleting a site from a run multiplies by the two fragment
coefficients relative to the original run coefficient. All
other runs are unchanged, and the per-run sum is (2).
The result follows by the uniqueness in cardinality of (1).

## 2. The Riccati equation and positive moments

With \(D(x)=\sum_{n\ge0}d_n x^n\), (2) gives the formal identity
\(D+t x D'=1+xD^2\). Substituting \(D=-t\,Y'/Y\) gives
\[
t^2 xY''+tY'+Y=0,\qquad Y(0)=1.
\]
Its power series coefficients satisfy
\(y_{n+1}=-y_n/[t(n+1)(1+tn)]\), so
\(Y={}_0F_1(;1/t;-x/t^2)\).
Equivalently this series is
\(\Gamma(\nu+1)(\sqrt{x}/t)^{-\nu}J_\nu(2\sqrt{x}/t)\)
with \(\nu=1/t-1\), by the
[standard Bessel series](https://dlmf.nist.gov/10.2.E2).
The branch factors cancel in the entire normalized series Y.

For λ≥1/2 order \(\nu\ge0\), so the
[NIST DLMF Bessel product, (10.21.15)](https://dlmf.nist.gov/10.21.E15)
gives \(Y(x)=\prod_{j\ge1}(1-x/x_j)\), with
\(x_j=t^2 j_{\nu,j}^2/4\) and \(j_{\nu,j}\) the increasing positive
zeros of \(J_\nu\). Logarithmic differentiation and expansion
near zero are justified by local uniform convergence of the
product and \(\sum_j x_j^{-1}<\infty\) (also evident from the
\(1/j^2\) tail of the inverse-square zeros). Put
\(q_j=t/x_j=4/(t j_{\nu,j}^2)\). Then for every n≥0,
\[
h_n:=h([1,n])=t^n d_n
 =t^{n+1}\sum_{j\ge1} x_j^{-n-1}
 =\sum_{j\ge1}q_j^{n+1}.
\tag{3}
\]
At n=0 this gives \(\sum_j q_j=1\); strictly ordered \(q_j>0\)
then imply \(q_1<1\). Thus h_n itself is the moment of a
probability measure with atoms of mass q_j at q_j. Its consecutive
Hankel matrices of all orders are positive definite: the squared
polynomial associated to any nonzero coefficient vector cannot
vanish at infinitely many distinct q_j. This statement concerns
h_n only, not the actual extinction sequence a_n.

In particular \(a_n\ge h_n\ge q_1^{n+1}\).
The recurrence (2) evaluates every h_n at rational t exactly;
from (3), \(h_{n+1}/h_n\le q_1 \le h_n^{1/(n+1)}\).
Both bounds tend to q_1 because the largest atom is strictly
larger than the remaining atoms. This gives elementary rational
certificates for any desired fixed numerical enclosure of q_1,
without evaluating a floating-point Bessel function.

## 3. Bounds for the actual interval exponent

Let \(r=\lim a_n^{1/n}\), which exists by the interval
log-convexity argument in
[the true contiguous-rank note](../contiguous-infinite-rank/proof.md).
At a fixed supercritical rate in this range, \(r>q_1\):
if equality held, (3) would force \(a_n/r^n\ge q_1>0\),
contradicting the vanishing normalized prefactor proved in
that note. For λ≥2 the
[Liggett–Steif product domination bound, Theorem 2.1 and §3(a)](https://arxiv.org/pdf/math/0504530#page=9)
gives \(a_n\le(2/\lambda)^n\), so that \(r\le4t\).
These are bounds on an exponential-in-length rate, not a threshold
in λ and not finite-system mean extinction times.

Use the [large-order fixed-index Bessel-zero expansion, (10.21.32)](https://dlmf.nist.gov/10.21.E32):
\(j_{\nu,1}=\nu+\alpha\nu^{1/3}+O(\nu^{-1/3})\), with
\(\alpha=2^{-1/3}|\mathrm{AiZero}_1|>0\).
As \(t\downarrow0\), \(\nu=t^{-1}-1\), and hence
\[
\frac{q_1}{4t}=\big(tj_{\nu,1}\big)^{-2}
         =1-2\alpha t^{2/3}+2t+O(t^{4/3}).
\]
Together the upper and lower comparisons show
\(r/(4t)\to1\) and \(0\le 1-r/(4t)=O(t^{2/3})\).
Only q_1 has the displayed fractional-order expansion. We do
not conclude that the actual correction has order \(t^{2/3}\)
or the same coefficient. No critical-rate improvement, real-world
propagation implication, priority, or external review is claimed.
