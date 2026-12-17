# Sharp one-cap inverse stability from labeled small probes

Fix R>=1 and constants 0<delta<=M. Let Theta consist of
all finite-range profiles in coordinates (r_1,...,r_R,b_1,...,b_R)
with r_j>=0, |b_j|<=r_j, sum_j r_j<=M and r_R>=delta.
Then actual signed rates are (r_j+b_j)/2 and (r_j-b_j)/2.
Theta is a fixed compact convex set. There exist constants
T0,c,C>0 depending only on R,delta,M such that for each
one time 0<T<T0, a finite explicit list of true vacancy
probabilities from one, two, or three sites determines the
whole parameter uniquely. With each requested raw probability
reported to deterministic absolute accuracy epsilon, there
is an inverse estimator with sup-norm rate error at most

    C min(1, epsilon/T^7).

Up to constants depending on the parameter class this exponent
is optimal: even if all labeled initial sets of size <=3
can be queried adaptively at that same time, any estimator
can be forced to make sup-norm signed-rate error at least

    c min(1, epsilon/T^7).

Here noise is adversarial bounded absolute error on each raw
probability; repeated queries are not assumed to provide an
independent sampling distribution. In particular the statement
does not claim a statistical sampling lower bound.

## 1. A triangular limit of the finite-time inverse map

For the actual probabilities write A_S=a_S(T)/T^|S|. Use a
singleton, the R pairs {0,d}, the R-1 triples
U_d={0,d,d+R} and their reflections, and the triple
W={0,R,3R} and its reflection. Form the rescaled observations

    F_T^{(r)}(d) = 3[(A_{0,d}-1)-2(A_{0}-1)]/T,
    F_T^{(V)}(d) = 18(A_{U_d}-A_{-U_d})/T^3,
    F_T^{(W)}    = -315(A_W-A_{-W})/T^4.

By [the exact short-time reconstruction identities](../capped-directed-identifiability/proof.md),
their limiting map F_0 has components

    (r_d)_{d=1}^R, (r_d b_R-r_R b_d)_{d=1}^{R-1}, r_R^2 b_R.

Its inverse first divides the final component by r_R^2,
and then each remaining b_d is
(r_d b_R-F_0^{(V)}(d))/r_R. Thus F_0 is globally lower
Lipschitz on Theta, in the sense that
||F_0(theta)-F_0(theta')||_infty >= m ||theta-theta'||_infty
for some m>0. For example this follows directly by subtracting
the rational expressions and using r_R,r'_R>=delta and
uniform bounds on all observed components over Theta.
No lower bounds on smaller r_d are needed.

On a fixed small complex neighborhood of Theta, the true
normalized finite-seed Taylor series have a uniform
positive radius at T=0. To see this use the absolute
generator row-sum bound C(|S|+k) after k operations,
where the absolute sum of the complex rates is uniformly
bounded on the neighborhood, and use stabilization as
padding grows for the finite-range full line. Dividing
by T^|S| only removes the exact initial zero coefficients.
The bound depends on |S|<=3, R and the rate bound, not on
the chosen coordinates of the probes. All the lower jets that
are divided out in F_T vanish as polynomial identities in
the rates, so uniform analyticity/Cauchy bounds show

    ||F_T-F_0||_(C^1(Theta)) <= C' T.

The bound on the derivative also applies across zero
coordinates via the stated analytic extension. Since Theta
is convex, subtract the remainder between two points
and integrate the derivative on their connecting segment.
For T small enough this proves
||F_T(theta)-F_T(theta')||>= (m/2)||theta-theta'||.
Thus noiseless observations at that one T are exactly
injective; there is no systematic truncation error if one
uses the true forward map. This is an existence theorem
for the inverse, with no claim of a fast algorithm for
evaluating the forward probabilities to arbitrary precision.

If raw probability errors are bounded by epsilon, the
rescaled observation errors are bounded by C epsilon/T^7
for T<=1 (the denominators from pairs, the third jet and
the fourth triple jet have powers at most 3,6,7 respectively).
For an estimator choose a minimizer in the compact Theta
of the distance of F_T to the reported vector. Since the
true parameters have residual bounded by that error,
the lower Lipschitz estimate bounds the estimator's
parameter difference by 2/m times twice the error bound.
The trivial diameter bound gives the asserted min formula.
The signed rate coordinates are linearly equivalent in
sup norm to the (r,b) coordinates, changing only constants.

## 2. Lower bound from a mirror ambiguity at early order

For the opposite inequality it suffices to use two
profiles of a single jump magnitude R and total kappa,
where delta<=kappa<=M. Let their common normalized biases
be eta and -eta, with |eta|<=1/2. Every singleton or pair
has exactly equal probability under these profiles at
every T, since its reflected initial set is a translate
of itself. On any labeled triple, normalized reflected
differences have zero coefficients through degree three.
Indeed the three-gap formula of the reconstruction proof
is zero for the pure R support: if the summed gap is R
both component gaps have zero unsigned rates, and otherwise
the common-bias cubic term has zero summed-gap rate.
The lower degrees always cancel by that theorem.

The uniform analytic bound used above, now also for
derivatives in eta for all triples regardless of geometry,
therefore gives

    |a_S(T;eta)-a_S(T;-eta)| <= K |eta| T^7  (|S|<=3).

In detail, the odd normalized remainder begins in T^4
and vanishes at eta=0; its eta derivative is uniformly
O(T^4) by analyticity and Cauchy bounds. Multiplication
by the obligatory T^3 gives the estimate. Singleton and
pair differences are exactly zero, as noted.
Choose positive eta equal to the smaller of 1/2 and
2 epsilon/(K T^7) (enlarge K to a positive constant if
needed). The midpoint of the two models' probabilities is
within epsilon of both, simultaneously for every eligible
probe. Such a transcript cannot distinguish the two
parameters even under adaptive query choice. Their signed
rates at magnitude R differ by kappa eta in sup norm,
so at least half that difference must be incurred by
any one output in the worst case. This proves the claimed
sharp rate on the full class Theta.

The result uses fixed R, fixed total-rate bounds, and
a single sufficiently small cap T. It neither interprets the
probes as measurements of a real spreading system nor
claims accuracy at larger, multiple, or eventual times.
