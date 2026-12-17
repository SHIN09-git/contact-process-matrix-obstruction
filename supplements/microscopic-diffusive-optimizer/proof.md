# Uniform diffusive correction and the optimized Bessel limit

For allowed magnitudes 1 and 2, write a for the first weight
and 1-a for the second. Let H_c(a) and lambda(a) be
[the finite height-cap and Bessel roots](../microscopic-long-cap-bessel/proof.md).
The unique minimizer a_* of lambda is interior. Write
D(a)=pi_math^2 sigma(a)^2/2 using the
[gradient-chain variance](../microscopic-diffusive-coefficient/proof.md).
For every compact I inside (0,1),

    c^2 log(lambda(a)/H_c(a)) -> D(a) uniformly for a in I.

Consequently, denoting the unique finite-c minimizing weight
of H_c by a_c,

    a_c = a_* + o(1/c),
    log min_a H_c(a) = log lambda(a_*) - D(a_*)/c^2 + o(c^-2).

With c -> infinity and c^4/L -> 0 this also holds for the
minimum of the **true** log(L r_(c/L)) over magnitude and
directional weights of these two magnitudes, and every
possibly nonunique optimal first-magnitude weight satisfies
a_{L,c}=a_*+o(1/c). This assumes a fixed two-magnitude list;
actual time T=c/L decreases in this regime.

## 1. Uniform Brownian block limit

We first justify a uniform version of the exact-coefficient proof.
On any compact interior I, the symmetric gradient transfer
K_a is locally analytic in a as a Hilbert-Schmidt operator,
by its exponential kernel and the positive lower bounds
on a,1-a. Its positive normalized Perron vector f_a and
lambda(a)>0 depend locally analytically in L^2 and continuously
pointwise (apply the integral eigen-equation on compact z).
In the Bessel expression for h_B=f_a exp(a|z|/4),
the order nu, its first positive stationary argument, and
its positive multiplier are continuous in a. The power
series of J_nu near zero gives
h_B(z) comparable to exp(-(1-a)|z|/2), uniformly over a in I:
the normalized small-argument limit is uniform for nu in
a compact positive interval, and compact z uses positivity.
Thus the Doeblin minorization and the dominating exponential
velocity density from the exact-coefficient proof apply
with constants independent of a. In particular all moments
of a next velocity are bounded uniformly in its current
velocity and a in I. The invariant pi_a distributions have
the same uniform moment bounds.

The Poisson solution h_a=(I-P_a)^(-1)g with g(z)=z is
z plus a uniformly bounded function. Indeed P_a g is uniformly
bounded and centered; from the minorization, its further
iterates decay geometrically in supremum norm with a uniform
rate. This also shows that P_a h_a=h_a-g is uniformly bounded.
The martingale decomposition of the exact-coefficient proof
then has a uniformly bounded endpoint remainder, and the
martingale differences have uniformly bounded conditional
fourth moments.

Take any sequence of a values in I converging to a_0 along a
sequence of c tending to infinity. In stationarity the bounded
conditional variance functions
v_a(z)=P_a(h_a^2)(z)-(P_a h_a(z))^2
have uniformly exponentially decaying time covariances by
Doeblin. Hence sums of their centered versions divided by c^2
go to zero in L^2 at each fixed rescaled time (variance of a
sum is O(c^2), uniformly). Uniformity over compact rescaled
times follows by monotonicity of the uncentered sums and a
fine finite time grid. Their mean sigma(a)^2 is continuous
at a_0: kernel densities converge pointwise along the sequence,
the exponential bounds give dominated convergence, and the
uniform series for h_a-g gives pointwise and dominated
convergence of the Poisson solution. Then the conditional
variance sums tend to t sigma(a_0)^2. The uniformly bounded
conditional fourth moments give the martingale functional
Lindeberg condition; apply the triangular-array martingale
invariance principle (equivalently the conditional variance
and Lindeberg version in [Brown](https://doi.org/10.1214/aoms/1177693494)).
Use the common coupling as in the exact-coefficient proof
to remove the stationary-start restriction uniformly in the
initial velocity. We obtain Brownian path convergence along
every such parameter sequence.

For each fixed rescaled t>0, Brownian survival and terminal
anchor probabilities are continuous in the starting height
and positive variance, with zero probability of the tested
boundary equalities. Compactness of I and of the starting
height sets therefore gives uniform convergence of the
upper and lower block survival bounds by the same subsequence
argument as in the exact-coefficient proof. After iterating
the blocks, their Brownian exponent bounds converge with t
to D(a) uniformly on I by the sine kernel expansion:
sigma(a)^2 is positive and continuous, with a positive minimum
there. The positive first-eigenfunction integrals on the
fixed anchor interval are independent of a, and the error
rates are uniformly controlled by that minimum variance.
This proves the asserted uniform correction.

## 2. A strict quadratic Bessel optimizer

Strict convexity was proved in the Bessel analysis. A
quantitative local version follows from conditional variances.
The n-increment unrestricted partition uses transfer K_a
and endpoint factors exp(-a|z|/4); its second log derivative
is exactly the variance of the derivative of its log density,
because log density is affine in a. Isolate disjoint active
blocks of two adjacent gradients separated by one frozen
gradient. Condition on all frozen values, so the blocks are
independent. If the two immediate exterior neighbors of an
active block are in [-1,1], its conditional density on the
square [-1,1]^2 has a fixed positive lower bound against
the uniform law, uniformly for a in any interior compact I.
Indeed discard the nonnegative pair costs to upper-bound
the normalizing integral by (4/a)^2, and on that square
with bounded neighbors the energy is bounded above.
This applies to interior active blocks, ignoring endpoints.

In the conditional score function for such an active block,
the only genuinely two-coordinate term is |z+w|/2,
from derivative of the mixed pair energy. All other terms
are either constant or functions of individual block
coordinates (including the frozen-neighbor terms).
Under the uniform product law its centered two-coordinate
part is orthogonal to all the latter and has strictly
positive variance: after reflecting one coordinate and
scaling [-1,1] to [0,1], this is the nonzero centered
distance-kernel variance. For example continuous product
variance of that centered part is 2/45 as in
[the convexity proof](../microscopic-profile-convexity/proof.md).
Hence the conditional variance of the score of this block
is uniformly bounded below on the indicated exterior event,
by density minorization and the infimum formula for variance.
The exterior event has positive probability in the
stationary gradient transfer state (all positive kernels),
uniformly on a compact I by spectral and kernel continuity.
The finite partition state converges locally in the bulk to
this state with exponentially small boundary-distance error,
by the simple dominant transfer eigenvalue. Averaging the
conditional variances over the positive density of active
blocks bounds the normalized finite log partition's second
derivative below by a positive constant in the limit.
Analytic transfer convergence of the normalized log partition
gives (log lambda)''>0, locally uniformly in every interior
compact I. This argument requires only fixed finite range
in gradient coordinates and does not assert uniform curvature
as a approaches either endpoint.

## 3. Pass the coefficient through the optimizer

The Bessel theorem already gives uniform convergence H_c to
lambda on [0,1], which together with a unique interior
minimizer implies a_c -> a_*.
Apply the uniform correction on a compact neighborhood of
a_* and compare the value of the optimized finite-cap pressure
to its value at a_*. Then

    0 <= log lambda(a_c)-log lambda(a_*)
         <= [D(a_c)-D(a_*)]/c^2 + o(c^-2) = o(c^-2),

by continuity of D. Strict local quadratic growth of
log lambda yields a_c-a_*=o(1/c), and substitution gives
the claimed optimal value.

Finally, the [duration comparison](../microscopic-simultaneous-cap/proof.md)
uniformly in a and the two directional splits gives
log(L r_(c/L))=log H_c(a)+o(c^-2) when c^4/L -> 0.
This ensures that all magnitude weights of any true
minimizers converge to a_* (compactness and uniform leading
convergence). Then the same comparison and quadratic growth
argument gives their o(1/c) proximity and the value formula.
At a fixed L the minimum exists by continuity on the compact
simplex, from the [finite-range analytic transfer](../finite-range-transfer/proof.md).
No directional uniqueness is needed or claimed.

These are microscopic optimal profiles, not actual long-time
or physical spreading statements.
