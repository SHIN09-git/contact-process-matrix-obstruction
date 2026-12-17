# Duration projection gives a polynomial joint cap error

Let the total jump rate L>0 have any normalized nonnegative
summable direction profile p_d (over nonzero signed integer
d), and put s_d=p_d+p_-d for positive d. For every c>0 set
T=c/L and Phi=log(r_T/T), for the true unrestricted-line
fixed-cap root. Let P_c(s) be the recovery-time pressure of
[the microscopic profile theorem](../microscopic-jump-extrema/proof.md).
Then, with x_+=max(x,0),

    - c/(2L) <= Phi-P_c(s) <= ((c-1)_+)^2/(4L).

In particular the constants are independent of both the range
and the direction profile.

## 1. Normalize and remove direction from the holding factor

Work on the restricted finite interval [1,n]. Its odd site
paths on normalized time [0,1] start occupied and end vacant.
Write O(x) for the total occupied time of a path and D(x,y)
for its disagreement duration with another path. In its path
density divided by T^n, a site with k births contributes
(c^2/L)^k times the product of normalized birth propensities,
along with a recovery holding factor exp(-c O(x)/L).
Each birth propensity lies in [0,1]. This is the same finite
path expansion as in
[the finite-range analysis](../microscopic-finite-rate/proof.md):
there are k more deaths past the compulsory initial death,
hence one T^2 L factor per birth. Although the allowed profile
can be infinite, each finite restricted interval has only
finitely many internal distances.

The holding exponent on a present edge of positive length d
is the symmetric c s_d D(x_i,x_(i+d))/2 plus the signed term
c(p_d-p_-d)(O(x_i)-O(x_(i+d)))/2. Summing the signed terms
for each d leaves a boundary term bounded absolutely by
c sum_d s_d min(n,d). After division by n it vanishes by
summability of the nonnegative s_d, with no first-moment
requirement. The restricted partition root agrees with the
unrestricted one: suppressing every outgoing arrow from the
interval results in the restricted trajectories, and this
suppression has probability exp(-T L sum_d s_d min(n,d)).
It is independent of the internal dynamics; deletion of
arrows on its own can only make extinction easier. Thus the
restricted and unrestricted n-th roots have the same limit.
These two comparisons permit using the symmetric gauged
path weights in the spatial pressure.

## 2. Push forward the paths to durations

A path with k births has k+1 occupied intervals and k+1
vacant intervals. The ordered simplex of its 2k+1 flip
times, with its Lebesgue reference weight, pushes forward
under u=O(x) to

    [u^k (1-u)^k/(k!)^2] du   for 0<=u<=1.

Indeed use successive interval lengths instead of times
(unit Jacobian), then take their occupied and vacant
sums. For fixed u the two independent simplexes of the
k+1 lengths have volumes u^k/k! and (1-u)^k/k!.
For k=0 this is just uniform Lebesgue measure.

Every path pair obeys D(x,y)>=|O(x)-O(y)| by the integral
triangle inequality. Accordingly replace the pair
disagreement by the duration difference to bound the
partition from above, bound each birth propensity by 1,
and sum the path-count densities independently at each
site. The resulting scalar site weight, in addition to
the recovery-time pair weight, is

    exp(-c u/L) sum_{k>=0} [(c^2/L) u(1-u)]^k / (k!)^2.

All terms are nonnegative, so the comparison and summation
are valid without any smallness assumption on c^2/L.
The sum is bounded by exp(c^2 u(1-u)/L), by (k!)^-2<=(k!)^-1.
The resulting exponent is at most ((c-1)_+)^2/(4L),
by maximizing the quadratic over u in [0,1].
This multiplies the scalar partition by at most the n-th
power of that upper factor.

For the lower bound retain only the all-one-flip sector.
Here path disagreement equals the absolute duration
difference exactly, and the only extra bulk weight is
exp(-c sum_i u_i/L). The base finite-volume recovery-time law
is invariant under the simultaneous reflection u_i -> 1-u_i,
so the mean of the sum of the durations is n/2. Jensen's
inequality multiplies its partition by at least exp(-cn/(2L)).
Pass to spatial pressures, using the vanishing boundary
terms from section 1, to obtain the asserted bounds.

## 3. Joint-limit consequences (time still decreases)

Write H_c(s)=c exp(P_c(s)). Then
log(L r_{c/L}/H_c(s)) has the bounds displayed above.
For fixed interior weights at consecutive magnitudes 1 and 2,
the [long-cap coefficient](../microscopic-diffusive-coefficient/proof.md)
gives c^2 log(lambda/H_c(s)) -> pi_math^2 sigma^2/2.
It follows that the **true** fixed-cap root satisfies

    c^2 log(lambda/(L r_{c/L})) -> pi_math^2 sigma^2/2

whenever c -> infinity and c^4/L -> 0, for any choices of
directional split (even varying with L). Here lambda and
sigma refer only to those fixed magnitude weights; pi_math
is the circle constant. This asserts a joint limit and is
distinct from the earlier iterated limit.

Secondly, if c -> infinity and c^2/L -> 0, the same comparison
has a vanishing multiplicative error uniformly over all
summable normalized direction profiles. The earlier exact
unrestricted infimum and supremum of H_c tend to e and 4,
respectively, so the corresponding infimum and supremum
of the true L r_{c/L} do too in this joint regime. One need
not assert that the finite-rate extrema are attained.

Neither conclusion concerns actual time tending to infinity,
the eventual extinction root, or the critical rate.
