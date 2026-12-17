# Short-time pressure from first and last recoveries

Use the abstract line process with unit recoveries, signed rates
\(\lambda_d\ge0\) for \(d\ne0\), and \(L=\sum_d\lambda_d<\infty\).
Write \(a_n(T)\) for extinction by T from a full interval
of length n in the unrestricted process, and
\(r_T=\lim_n a_n(T)^{1/n}\), as in the
[protected-block note](../protected-block-tail/proof.md).
The limit exists from graphical additivity and association.
Put \(S_2=\sum_d\lambda_d^2\) and \(R_2=\sum_d\lambda_d\lambda_{-d}\).
We prove
\[
 \log r_T=
 \log T-\left(\tfrac12+\tfrac L6\right)T
 +\left(\tfrac1{24}+\tfrac L{12}+\tfrac{L^2}{360}
                    +\tfrac{S_2+R_2}{180}\right)T^2
 +O_L(T^3)
\tag{1}
\]
as \(T\downarrow0\). Every estimate controlling the remainder
is uniform in n. If \(L=0\) the formula follows from the exact
\(r_T=1-e^{-T}\); otherwise the proof below uses \(T\) sufficiently
small depending on L.

## 1. Replace the evolution by a clock energy up to a cubic error

Let \(I=[1,n]\). Each site of I must recover at least once by T
for extinction. This event has probability \((1-e^{-T})^n\);
given it, the recovery point processes are independent conditioned
positive Poisson processes. Denote each site's first and last
recovery times by \(F_i\) and \(B_i\), respectively, and let
\(M=\#\{i:F_i<B_i\}\).
For \((i,j)\in I^2,\ i\ne j\), an arrow from i to j in
\((B_j,F_i)\) if this interval is nonempty would force failure:
i is certainly occupied up to its first recovery, and j has no
later recovery after the arrow. Conditional on the recovery clocks,
the probability of excluding all these necessary forbidden arrows is
\(e^{-U}\), where
\[
 U=\sum_{i\ne j\in I}\lambda_{j-i}(F_i-B_j)_+.
\tag{2}
\]
Dropping all external restrictions gives an upper bound on extinction.

Conversely suppress outgoing arrows from I for the whole time
T, costing \(\exp[-\kappa(n)T]\), where
\(\kappa(n)=\sum_d\lambda_d\min(n,|d|)\).
This uses clocks disjoint from all internal arrows and recoveries.
There can then be no occupied exterior site from this initial set.
After excluding the necessary arrows in (2), also exclude for every
triple \(i,j,k\in I\) with \(i\ne j,\ j\ne k\) and \(F_j<B_j\)
the simultaneous occurrence of an internal \(i\to j\) arrow and
a \(j\to k\) arrow, both in \((F_j,B_j)\). We allow \(i=k\).
These are pair exclusions; we do not have to restrict the relative
times of the two arrows. This is sufficient for final extinction:
otherwise take the earliest effective arrow into any site that
has already experienced its last recovery. Its source i is either
before its first recovery, contradicted by (2), or occupied
strictly between its first and last recoveries. The latter requires
an earlier reinfecting arrow after its first recovery, so the two
arrows are an excluded pair. A source after its own last recovery
would contradict earliest choice. A site that never experiences
such an effective arrow remains vacant after its last recovery.
Simultaneous graphical events have probability zero in the finite
system under consideration.

Conditioned on recovery times and exclusion of the arrows in (2),
the remaining internal arrow processes are independent Poisson
processes restricted to their respective allowed time sets. For
each excluded pair the probability of both arrows is at most
\(\lambda_{j-i}\lambda_{k-j}T^2\); the two directed clocks are
distinct even if \(i=k\). The events excluding these pairs are
decreasing in the available point configurations. Poisson
association gives a lower bound by the product of their
probabilities. Since each failure probability is at most \(L^2T^2
\le1/2\), the product is at least \(\exp(-2L^2T^2 M)\):
for each middle j, the sum of incoming/outgoing product rates
is at most \(L^2\).

Now tilt the independent conditional recovery law by \(e^{-U}\).
Changing all recovery times at one site changes U by at most
\(2LT\), because the site contributes at most L total rate as
source and at most L as destination and the lengths change by
at most T. Its one-site conditional tilted density relative to
the base conditional Poisson law is therefore bounded above by
\(e^{2LT}\). Since the base conditional probability of at least
two recoveries is \(O(T)\), the tilted expectation of M is
\(O_L(nT)\). By Jensen's inequality the extra pair exclusions
cost at most a factor \(e^{-C_L nT^3}\) in the lower bound after
integrating. Thus, with expectation over the independent
conditioned recovery clocks,
\[
 \log a_n(T)
 = n\log(1-e^{-T})+\log\mathbb E e^{-U}
              +O_L(nT^3+\kappa(n)T).
\tag{3}
\]
In particular the boundary error vanishes after division by n
and the spatial limit, even without a first jump moment.

## 2. Expand the pressure of the clock energy uniformly

For each internal directed edge e, put \(X_e=(F_i-B_j)_+/T\in[0,1]\)
and \(V=U/T=\sum_e \lambda_e X_e\).
Two groups of such variables are independent when they use
disjoint site sets, so edges sharing an endpoint form a
dependency graph. We use the elementary joint-cumulant
spanning-tree bound of
[Féray–Méliot–Nikeghbali, Mod-phi convergence I, dependency graphs](https://arxiv.org/abs/1304.2934):
the order-s joint cumulant on variables of sup norm at most 1 is
at most \(2^{s-1}\) times the number of spanning trees of their
induced graph on the s tuple positions. Distinct positions for
repeated edge variables are adjacent, since their endpoints
coincide. In the cumulant of V sum this bound over edge tuples with
their weights. For each of the \(s^{s-2}\) labeled trees, root it
at position 1. The sum of weights for the root edge is at most nL;
for every subsequent tree edge, summing over the new indexed
edge sharing an endpoint with its parent costs at most 4L.
This bounds the order-s cumulant of V by
\(nL(8L)^{s-1}s^{s-2}\) for \(s\ge2\).
Consequently the cumulant power series for \(\log\mathbb E e^{z V}\)
has a uniform positive radius (via \(s!\ge(s/e)^s\)); it is the
actual log for sufficiently small real z, since the exponential
of that convergent local Taylor series agrees with the mgf by
analytic identity. At \(z=-T\), the terms of order at least three
are bounded by \(O_L(nT^3)\), and
\[
 \log\mathbb E e^{-U}
  =-T\mathbb E V+\tfrac12 T^2\operatorname{Var}(V)
                       +O_L(nT^3).
\tag{4}
\]

Conditional on a single recovery the scaled time is uniform
on \([0,1]\). For two recoveries the first is the smaller
and last the larger of two iid uniforms. The probabilities of
one and two conditional on at least one are \(1-T/2+O(T^2)\)
and \(T/2+O(T^2)\); more than two has probability \(O(T^2)\).
For an edge with two single recovery endpoints the mean of X
is \(1/6\). With one double endpoint, either source or destination,
the mean is \(1/12\) (condition on the minimum of two uniforms
at the source, or on one minus the maximum at the destination).
Thus
\[
 \mathbb E V=
   (1/6-T/12+O(T^2))\sum_e\lambda_e .
\]
The total internal rate divided by n tends to L. For the variance
in (4) it suffices to replace all endpoint clocks by single
uniform recoveries with error \(O_L(nT)\): for any pair of
dependent edge variables, at most four conditional clocks are
involved, with probability \(O(T)\) of a multiple recovery,
and the sum of products of weights over dependent pairs is
at most \(4nL^2\).

With single uniforms the edge variable is \((Y_i-Y_j)_+\).
The table gives covariances for all ordered pairs:
\[
\begin{array}{c|ccccc}
\text{relation}&\text{identical}&\text{reversed}&
 \text{only same source}&\text{only same target}&
 \text{only head-to-tail}\\ \hline
\text{covariance}&1/18&-1/36&1/45&1/45&-7/360
\end{array}
\]
Disjoint pairs have zero covariance. For example, the conditional
mean outgoing from an endpoint of value y is \(y^2/2\), and
incoming to it is \((1-y)^2/2\). Their mean-product integrals
are \(1/20\) for a common source or target and \(1/120\)
for head-to-tail, before subtracting \(1/36\). Identical
edges have second moment \(1/12\), and reversed edges have
zero product.

In the spatial limit the per-site total rate products in those
five categories are \(S_2,\ R_2,\ L^2-S_2,\ L^2-S_2,\ 2(L^2-R_2)\).
This follows by counting a translated local pair with each fixed
choice of offsets and using dominated convergence with summable
rate products. The two head-to-tail orderings are counted once
each and exclude exact reversal. The variance per-site coefficient
is therefore \(L^2/180+(S_2+R_2)/90\). Insert all these values in
(3)–(4), and use
\(\log(1-e^{-T})=\log T-T/2+T^2/24+O(T^3)\).
This proves (1).

For nearest-neighbor jumps with fixed total L,
\(S_2+R_2=L^2\) at every bias, so the displayed first two
corrections are bias-independent. In general
\(S_2+R_2=\tfrac12\sum_d(\lambda_d+\lambda_{-d})^2\).
There is no claim at cubic order, at fixed positive T
outside the asymptotic regime, or about the eventual rate r.
