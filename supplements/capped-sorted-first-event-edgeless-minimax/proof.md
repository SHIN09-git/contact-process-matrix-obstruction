# Sharp clock-collision rate for the edgeless conditional sorted experiment

Fix n>=1, T>0 and a nontrivial compact interval [a,b] with 0<a<b. At each
vertex independently one initially occupied site removes at unknown
rate r_i in [a,b], with no possible activations. Only observe the
sorted removal times conditional on all sites removed by T. For N
independent such observations, the minimax RMS error for the unknown
multiset of rates, in the maximum distance of the increasing
rearrangements, is Theta(N^(-1/(2n))) for fixed n,a,b,T. The theorem
allows rate coincidences and does not impose a separation margin.

## Upper bound from a finite histogram

Conditional on endpoint vacancy, the labeled times are independent
truncated exponentials with densities r_i exp(-r_i t)/(1-exp(-r_i T))
on [0,T]. Let h=T/(2n), x_i=exp(-h r_i), and let b_j be the
expected fraction of times in the jth bin [j h,(j+1)h),
j=0,...,2n-1. The sorted observation determines these bin counts.
Then

    b_j = sum_i c(x_i) x_i^j,
    c(x)=1/[n(1+x+...+x^(2n-1))].

To compare two clock multisets, consider the difference of their
weighted atomic measures on the x_i. Their combined support has
<=2n distinct points on an interval inside (0,1). To extract the
difference of unweighted power sums s_k=sum_i x_i^k, k<=n, integrate
the fixed smooth function f_k(x)=x^k/c(x) against this signed measure.
Interpolate f_k on the union support by a Newton polynomial of
degree <=2n-1. Its divided differences are uniformly bounded by the
suprema of the derivatives of f_k on the compact interval, divided
by factorials. The usual expansion of products of factors (x−x_j)
therefore bounds its power-coefficient l1 norm uniformly. The signed
measure integrates this polynomial exactly using the b_j, so all
differences in s_1,...,s_n are bounded by a constant times the
maximum bin-expectation difference. Newton identities then bound
the coefficient difference of the two monic root polynomials
prod_i (z-x_i) linearly by the same data difference.

For completeness, on any compact real root range, if the monic
coefficient difference is <=delta, roots sorted with multiplicity
differ at most C delta^(1/n). For small delta choose a radius
zeta=(C0 delta)^(1/n) with C0 sufficiently large, and surround the
roots of the first polynomial by the union of disks of radius
zeta. On its boundary the modulus of the first polynomial is
>=zeta^n, while the polynomial perturbation there is <zeta^n
by the coefficient bound. Rouché gives equal multiplicity in each
connected component (a generic arbitrarily small radius adjustment
avoids tangencies); all roots of the second polynomial lie in these
components. The diameter of each component is <=2n zeta. Its real
intersection is disjoint from those of other components and ordered;
all roots are real here, so sorted matching has that bound. For
larger delta compactness supplies the same inequality with enlarged
constant. The map x→−log(x)/h is Lipschitz on the compact x interval,
with reversal of order, preserving the bound for rates.

Each histogram fraction is in [0,1] and can be averaged over N
independent observations. Mean squared histogram sup error is O(1/N)
by summing coordinate variances, regardless of within-observation bin
dependence. Fit a rate multiset within 1/N of the optimal histogram
sup error (a finite sufficiently fine compact grid suffices for
measurable fitting). The resulting true histogram difference is
at most twice the empirical histogram error plus 1/N. The inverse
bound and Jensen applied to the squared rate error give RMS
O(N^(-1/(2n))).

## Matching lower bound from real-root moment matching

Take a monic polynomial P of degree n with n distinct real roots d_i
(for example 1,...,n). For sufficiently small fixed nonzero rho,
P+rho has n distinct real roots e_i, close to their counterparts and
a different multiset; this follows by each simple root's continuous
local inverse, or endpoint sign persistence in disjoint small
intervals. Their power sums agree through order n−1 by the Newton
identities. Pick any r_* in (a,b) and compare the two rate vectors
r_*+epsilon d_i and r_*+epsilon e_i, for sufficiently small positive
epsilon. Their sorted graph-free rate distance is a strictly
positive constant times epsilon.

The sorted truncated-exponential density is an analytic symmetric
function of the clock vector for each sorted time vector, with
uniform Taylor bounds on the closed sorted time simplex and on
a neighborhood of the constant clock vector. Each homogeneous
Taylor polynomial of degree k<n in the clock increments is symmetric
and determined by the power sums through order k (elementary symmetric
polynomials and Newton identities). Therefore the density difference
is uniformly O(epsilon^n). Both densities are uniformly bounded away
from zero on the same simplex, by their positive explicit formula on
a compact parameter set. Squared Hellinger distance consequently is
O(epsilon^(2n)); choose epsilon=c N^(-1/(2n)) with c small. The product
laws have total variation bounded away from one and any estimator
has RMS at least a constant times epsilon by two-point testing.

In fact the leading order for this pair cannot vanish at every point:
the ratio of density with one early clock fraction, relative to the
all-late boundary, is (1/n) sum_i exp(r_i t), 0<t<=T, and these
two ratios first differ at order epsilon^n by the nonzero n-th
power sum difference. Continuity and uniform Taylor control imply
squared Hellinger Theta(epsilon^(2n)) for this explicit pair. This
additional calculation is not needed for the minimax lower bound.
