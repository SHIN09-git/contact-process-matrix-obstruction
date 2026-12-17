# Analytic short-time pressure and the first directional term

Consider the abstract line process with unit recoveries and
summable jumps \(\lambda_d\) at total rate \(L\). From a full
interval of length n let \(a_n(T)\) be extinction by time T
in the unrestricted system, and \(r_T=\lim_n a_n(T)^{1/n}\)
as in the [protected-block note](../protected-block-tail/proof.md).
We prove that \(\log(r_T/T)\) extends analytically to a neighborhood
of \(T=0\). For nearest-neighbor right/left rates \(a,b\ge0\),
both at fixed \(L=a+b>0\), that extension obeys
\[
 \log\frac{r_T(a,b)}{r_T(L,0)}
 =-\frac{abL^4}{170270100}\,T^8+O_L(T^9).
\tag{1}
\]
The seven earlier directional differences vanish exactly.
The all-positive small-time ordering below follows from a
uniform derivative estimate, not just a comparison of two
fixed biases. This is a result about a short time cap, not
about the eventual rate or criticality.

## 1. An exact partition by connected arrow components

On a finite interval, first discard arrows that leave the
interval. Write \(A_I(T)\) for extinction by T in the resulting
finite process. For real T>0, suppression of all outbound
arrows and monotonicity give
\[
 e^{-T\kappa(|I|)} A_I(T)\le a_{|I|}(T)\le A_I(T),
 \qquad \kappa(n)=\sum_d\lambda_d\min(n,|d|)=o(n).
\tag{2}
\]
For the left inequality the suppression is independent of the
remaining clocks and no site outside I is initially occupied.
For the right inequality deletion of arrows only removes paths.

An extinction event requires at least one recovery at each
initially occupied site. Conditional on this, the recovery
counts at individual sites are independent, and at each site
a count \(j\ge1\) has weight \(T^j/[j!(e^T-1)]\). Given
the counts, rescale times to \([0,1]\); all event times can
be sampled as independent uniforms, with the specified mark
for each occurrence. The arrow clocks have a common zero-arrow
factor \(e^{-T\Lambda_I}\), where \(\Lambda_I\) is the sum of
directed rates internal to I. After removing this factor,
the weight of an edge with count \(u\) is
\((T\lambda_e)^u/u!\).

Partition the occupied-arrow graph (an undirected graph whose
edges are the pairs carrying at least one arrow in either
direction) into components. With times and recovery counts
averaged, the extinction indicator factors across components:
with no arrows between them they evolve independently. An
isolated vertex contributes one under its conditioned recoveries.
For a set \(S\subset I\), \(|S|\ge2\), define \(z_S(T)\) by
summing the above arrow count weights over all arrow graphs
connected on S, times the conditioned finite-system probability
of extinction on S for those given arrow counts. In \(z_S\)
the only arrows are internal to S. Different sets are compatible
exactly when disjoint; adjacency does not cause incompatibility.
The exact formula is
\[
 A_I(T)=(1-e^{-T})^{|I|} e^{-T\Lambda_I} Z_I(T),
 \qquad Z_I(T)=
  \sum_{\mathcal S\ {\rm pairwise\ disjoint}}\prod_{S\in\mathcal S}z_S(T).
\tag{3}
\]
In particular \(z_S(T)\) vanishes to order at least \(|S|-1\).
Nothing in (3) is a closure approximation for the true process.

## 2. Convergence independent of system size

The definition extends analytically near T=0 by the recovery
count weights just given, whose singularities there are removable.
For complex variables use absolute rates in the estimates.
Let \(L_*\) bound the sum of their absolute values in a complex
parameter region, and put \(w_{ij}=|\lambda_{j-i}|+|\lambda_{i-j}|\)
for an unordered pair of distinct sites. The total \(w\)-weight
incident to a vertex is at most \(2L_*\), and the total internal
\(w\)-weight on S at most \(L_*|S|\). The summed absolute
conditional recovery-count weights per site satisfy
\[
 D(T)=\frac{e^{|T|}-1}{|e^T-1|}\le2\quad(0<|T|\le1/4).
\]
For example both numerator divided by \(|T|\) and the denominator's
distance from 1 after dividing by T are bounded by summing the
Taylor tail of degree at least two. At zero use its limiting value.

For any unordered edge that is required to be present, sum the
nonzero count weights, bounded by
\(e^{|T|w_{ij}}-1\le |T|w_{ij}e^{|T|w_{ij}}\).
For other edges sum all counts. Every connected support contains
a tree, so a union bound of absolute weights gives
\[
 |z_S(T)|\le D(T)^{|S|} e^{|T|L_*|S|}
               |T|^{|S|-1}\sum_{\text{trees }t\text{ on }S}
                         \prod_{\{i,j\}\in t}w_{ij}.
\tag{4}
\]
The possible overcount of supports is harmless in this upper bound.
For fixed vertex i the sum over all s-site S containing i of the
tree term is at most
\(s^{s-2}(2L_*)^{s-1}/(s-1)!\). To see this label i as root,
divide by the \((s-1)!\) labelings of the other vertices, and
for each labeled tree relax the distinct-vertex constraint and
sum the successive child labels at cost at most \(2L_*\) per
edge.

Take for instance \(|T|\le R_0=1/[1000(1+L_*)]\).
Using \(s^{s-2}/(s-1)!\le e^{s-1}\) and
\(D(T)e^{1+|T|L_*}\le6\), (4) yields
\(\sum_{S\ni i}|z_S(T)|e^{|S|}<1\) uniformly in i,I.
Indeed the series is bounded by
\(6\sum_{s\ge2}(12e L_*|T|)^{s-1}<1\).
The elementary factorial inequality used here follows from
\((s-1)!\ge((s-1)/e)^{s-1}\) for \(s\ge3\), and s=2 is direct.
The [original Kotecký–Preiss cluster expansion](https://www.math.ucla.edu/~biskup/290k.1.24w/PDFs/Kotecky-Preiss.pdf)
applies with size function \(|S|\), since the sum over
incompatible sets (sets intersecting S) is at most \(|S|\).
Hence the cluster-series log of \(Z_I\) is analytic and the
absolute sum is bounded by
\(\sum_{S\subset I}|z_S(T)|e^{|S|}\le |I|\).
It involves only finite tuples of polymers whose overlap graph
is connected (with the standard connected graph coefficients).

The normalized log \( |I|^{-1}\log(A_I(T)/T^{|I|})\) defined
by (3) is therefore analytic and locally bounded uniformly
over I on this disk; \((1-e^{-T})/T\) has analytic nonzero
extension there. On the positive real interval (2) gives
its limit \(\log(r_T/T)\). Vitali's theorem gives the claimed
analytic extension and convergence of each Taylor coefficient.
The argument is for any summable real rates; below for
nearest-neighbor rates we also use the common analytic bound
over arbitrary bounded complex parameter sets.

## 3. Exact coefficient transfer for nearest-neighbor jumps

For nearest-neighbor rates, the union of any nonzero connected
cluster is a consecutive interval (a path, or a cyclic arc on
a ring). If a cluster has weight that can contribute to degree m,
then
\[
       |\cup_j S_j|\le 1+\sum_j(|S_j|-1)\le m+1 .
\]
The first inequality follows by ordering a connected overlap
graph so that each new set intersects an earlier one; the
second follows from the order bound on every \(z_{S_j}\).
Thus for a nearest-neighbor ring of length \(N\ge m+2\),
each contributing support is a proper arc, not the whole ring.
Its activities and cluster coefficient agree with those of
the corresponding path: they use only edges inside the support.
There are exactly N placements of each cluster up to translation,
anchored at the unique first site of the proper arc in the
positive orientation. For an interval of length n, a given
support size s has \(n-s+1\) placements when \(n\ge s\), none
otherwise. Therefore the per-site ring log coefficient equals
the infinite-volume coefficient at degree m. Equally, the
difference of unnormalized log coefficients for the restricted
paths of lengths \(m+1\) and m equals that coefficient: each
support of size at most \(m+1\) gains precisely one placement.
The elementary factors in (3) obey the same comparisons,
since the per-site internal rate on the ring is L and the
rate increment between those paths is L. This proves the
coefficient transfer without treating a finite ring as the
infinite process at fixed positive time.

For fixed complex a,b the coefficient equality just proved,
together with the common small-T bound from section 2, also
gives uniform convergence of the ring series on smaller
T-disks, locally uniformly on bounded complex parameter
neighborhoods. One can see this directly by using Cauchy
bounds for all coefficients and the equality for each fixed
degree once the ring is large. Hence the limiting nearest-
neighbor pressure is jointly analytic in T and the rates
in these local regions.

## 4. An exact polynomial certificate through degree eight

For a finite graph of N sites use the exact generator Q with
unit death transitions, linear birth rates, and diagonal
equal to minus the row exit rate. Then
\[
 [T^{N+j}] A(T)=
           \frac{(Q^{N+j})_{\rm full,empty}}{(N+j)!}.
\]
To reach empty from full any nonzero term in the matrix
product has at least N death transitions, so this coefficient
is a polynomial of total degree at most j in a,b. The
coefficient at j=0 is one (there are \(N!\) death orders).
Consequently \(A(T)/T^N\) has constant coefficient one.
The exact standard-library replay uses a ten-site ring
and checks, for all nonnegative integers x,y with x+y≤8,
that the difference of its normalized raw coefficients
\[
 \frac1N [T^j]
 \left(\frac{A(T;x,y)}{T^N}-\frac{A(T;x+y,0)}{T^N}\right)
\]
is zero for j=1,…,7 and equals
\(-xy(x+y)^4/170270100\) for j=8. Both sides have total
degree ≤8. Evaluation on this triangular grid is injective
on that polynomial space: in the basis
\(\binom{x}{i}\binom{y}{j}\), \(i+j\le8\), evaluate in
increasing total degree. At \((x,y)=(i,j)\) the new diagonal
basis element is one and all other terms of equal or higher
total degree vanish. The grid check therefore proves exact
identities for all rates. Since lower raw coefficients agree
and both constant terms equal one, the log coefficient
differences through degree eight are identical to the raw
differences. Section 3 transfers them to the infinite line.
The replay also checks independent backward generator
calculations on paths (their log difference) and unseen
rational rates, and the common nearest-neighbor cubic coefficient
\(-L/90-L^2/180-L^3/2835\) by the same polynomial-degree test.
The cubic identity is not needed for (1).

## 5. Uniform small-time comparison across all biases

Set \(\eta=a/L-1/2\). Reflection makes the pressure even
in \(\eta\), and it is analytic in \(\eta\) in a complex
neighborhood of \([-1/2,1/2]\) with uniform small-T bounds,
by section 3 and its complex weight estimate. Subtracting
its value at \(\eta=0\), (1) gives
\[
 \log\frac{r_T(L(1/2+\eta),L(1/2-\eta))}
                {r_T(L/2,L/2)}
 =\frac{L^6}{170270100}\eta^2 T^8 + T^9 E(T,\eta).
\]
The remainder E is even, analytic, and has bounded second
\(\eta\)-derivative uniformly on the real bias interval for
sufficiently small T, by Cauchy's estimates on a common
complex neighborhood. Its first derivative is consequently
\(O_L(|\eta|)\). The derivative of the displayed log
with respect to \(\eta>0\) is therefore
\(\eta T^8[2L^6/170270100+O_L(T)]>0\)
for all \(0<\eta\le1/2\) at once when T is small enough.
The same result in terms of \(|\eta|\) follows by reflection.
No ordering for all positive T, no assertion about the
eventual root \(r=\sup_T r_T\), and no critical-rate
comparison is implied.
