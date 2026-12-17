# Infinite Hankel rank even for the contiguous extinction sequence

For the symmetric nearest-neighbor abstract contact process on Z,
with unit recovery and any fixed per-oriented-edge rate λ>λ_c,
let \(a_0=1\) and
\[
a_n=\mathbb P_{[1,n]}(\tau<\infty)
    =\bar\nu\{X=0\text{ on }[1,n]\},\qquad n\ge1.
\]
The equality is graphical self-duality of the symmetric process.
We prove that \(r=\lim a_{n+1}/a_n\) is in (0,1), that
\(a_n/r^n\to0\), and that \((a_n)\) and every fixed arithmetic
subsequence \((a_{jn+k})_{n\ge0}\), j≥1 and k≥0, have infinite
Hankel rank. This is a one-parameter sequence at each fixed
supercritical λ. Contrast the
[earlier general-shape result](../upper-law-hankel/proof.md),
which by itself did not settle the consecutive sequence, and the
[order bounds from finite interval certificates](../contiguous-hankel-certificates/proof.md).

## 1. Ratios and the exponential rate

All a_n are positive: it has positive probability that the
initially occupied sites all recover within one time unit while
all their outgoing arrows are silent. The upper law is
downward FKG. For two sites separated by a length n−1 vacant
interval apply conditional association to these sites being
vacant; translation invariance gives
\(a_{n-1}a_{n+1}\ge a_n^2\). This standard special case is also
explicit after (1.3) in
[Belitsky–Ferrari–Konno–Liggett (1997)](https://mate.dm.uba.ar/~pferrari/reprints/051.pdf#page=3).
Thus \(r_n=a_{n+1}/a_n\) is nondecreasing, bounded by one, and
\(r_n\ge a_1>0\). Its limit r equals \(\lim a_n^{1/n}\) by
averaging log ratios.

The one-dimensional supercritical finite-seed extinction bound
of [Durrett–Griffeath (1983), Theorem 3](https://doi.org/10.1214/aop/1176993655),
also given as
[Durrett's accompanying notes, Theorem 2.2.9](https://sites.math.duke.edu/~rtd/PASTA/IPSch2.pdf#page=21),
gives \(a_n\le C e^{-\gamma n}\) with γ>0 for the fixed λ>λ_c.
It follows that \(r<1\). This uses the supercritical exponential
bound, not a high-rate-only product-domination estimate.
Define \(b_n=a_n/r^n\). Because \(r_n/r\le1\), \(b_n\)
decreases to a finite \(b\ge0\).

## 2. The prefactor must vanish

For each fixed J≥1 let k=2J+1 and let
\[
c_{n,k}=\bar\nu\{X=0\text{ on }[-J-n,-J-1]\cup[J+1,J+n]\}.
\]
Ordinary association of the two decreasing void events gives
\(c_{n,k}\ge a_n^2\). By
[Bethuelsen–Forsström (2026), Theorem 2.6(b)](https://doi.org/10.1016/j.spa.2025.104831),
or its
[open published manuscript, PDF pp. 5–6](https://research.chalmers.se/publication/549341/file/549341_Fulltext.pdf#page=6),
conditionally on these two void events the probability that
the **entire** inner interval [-J,J] is vacant tends to one as
\(n\to\infty\). The theorem is stated for d≥1 and λ>λ_c;
use d=1, its fixed inner radius J, and its outer radius m=J+n.
For fixed J the conditional probability is exactly
\(a_{2n+k}/c_{n,k}\), by translation invariance. Therefore
\(\liminf_{n\to\infty}a_{2n+k}/a_n^2\ge1\).

Suppose b>0. For every fixed k of this form,
\[
\frac{a_{2n+k}}{a_n^2}
  =r^k\,\frac{b_{2n+k}}{b_n^2}\ \longrightarrow\ r^k/b.
\]
It would follow that \(b\le r^k\) for arbitrarily large odd k,
contradicting r<1. Thus \(b=0\). The two limits are ordered:
first the lengths n of the two exterior blocks go to infinity
for a fixed k; only after that is k chosen arbitrarily large.

## 3. Vanishing prefactor with unchanged root excludes rationality

Write \(B(z)=\sum_{n\ge0}b_n z^n\). Its radius of convergence is
one, since \(b_n^{1/n}=a_n^{1/n}/r\to1\). For any |\zeta|=1 and
0≤t<1,
\[
(1-t)|B(t\zeta)|\le(1-t)\sum_{n\ge0}b_n t^n\longrightarrow0.
\]
To see the limit, split off the finite initial segment and use
\(b_n\le\epsilon\) for all remaining n, then let \epsilon
decrease to zero. If B were rational and had radius one, its
reduced denominator would have a pole on the unit circle.
Radial approach to any pole of order m≥1 would make
\((1-t)|B(t\zeta)|\) approach a nonzero limit or diverge,
a contradiction. Hence B and \(\sum a_n z^n=B(rz)\) are
nonrational. This argument also excludes nonreal dominant poles;
no assumption about the sign of a putative recurrence is needed.

For clarity, finite Hankel rank is equivalent to a rational
generating series. If the span of the Hankel columns
\(v_j=(a_{i+j})_{i\ge0}\) is finite, it is invariant under the
left shift \(v_j\mapsto v_{j+1}\); its characteristic polynomial
gives a constant-coefficient recurrence, hence rationality.
Conversely a rational series gives an eventual constant-coefficient
recurrence by multiplying its polynomial denominator. All
columns beyond a finite start then lie in the span of finitely many
earlier columns, because every component index is beyond the
recurrence start. Thus the entire Hankel array has infinite
rank. Finite square truncations have unbounded ranks (every
finite nonzero minor occurs in some leading square).

For \(j\ge1,\ k\ge0\), the geometric rate of the decimated
sequence \(a_{jn+k}\) as a function of n is \(r^j\), and
\(a_{jn+k}/(r^j)^n=r^k b_{jn+k}\to0\). The same rationality
contradiction applies to every such subsequence. This is a
sampling statement for lengths, not a claim about the stationary
law observed on a spatial sublattice. Also
\(\sum_{n\ge0}(r-r_n)=\infty\): the product of \(r_n/r\) is
zero, and on \([a_1/r,1]\) the quantity \(-\log(x)\) is
comparable to \(1-x\).

There is no conclusion about the speed of prefactor decay,
a particular asymptotic power, full positive definiteness, the
critical rate, or external peer review. This application combines
published results with the elementary limiting argument above;
no novelty priority is asserted.
