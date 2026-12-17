# Exact leading long-cap coefficient

Fix 0<a<1 and b=1-a, as in
[the Bessel gradient-limit theorem](../microscopic-long-cap-bessel/proof.md).
Let H_c be the high-rate limiting recovery-time root with height
cap c and lambda its unrestricted gradient root. For the gradient
Perron vector f, gradient Markov kernel P, and stationary pi
described [in the diffusive-order proof](../microscopic-diffusive-cap/proof.md),
put g(z)=z and

    sigma^2 = <g,(I+P)(I-P)^(-1)g>_{L^2(pi)} > 0.

Then the exact coefficient is

    lim_{c -> infinity} c^2 log(lambda/H_c) = pi_math^2 sigma^2/2,

where pi_math is the circle constant. The variance expression is
an exact convergent resolvent, not an inferred numerical constant.
No uniformity near a,b=0 and no assertion about a simultaneous
rate-cap limit is intended.

## 1. Uniform control of starting velocities

Write k=b/2, w(y)=exp(-a|y|/4), and h_B=f/w (not the Poisson
solution h below). The Bessel formula gives positive h_B and
h_B(z) comparable to exp(-k|z|) uniformly in z: the tail follows
from J_nu(t) being a positive constant times t^nu as t tends to
zero, with nu=4k/a; on a compact set use positivity and
continuity. Accordingly w(y)f(y) is comparable to
exp(-(a/2+k)|y|). The velocity transition is

    P(z,dy) = exp(-k|z+y|) w(y)f(y) dy/[lambda h_B(z)].

The two-sided triangle inequality bounds its density uniformly
in z between positive constants times
exp(-(a/2+2k)|y|) and exp(-a|y|/2), respectively.
In particular there is a common probability measure and a
constant delta>0 such that every transition is at least delta
times that measure, and all one-step first moments are uniformly
bounded. A copy from arbitrary Z_0=z and a stationary copy may
therefore use a common coin at every transition and a common
state from that measure at the first success. Before that use
the residual kernels, and thereafter use identical transitions.
The residual first moments are bounded by a fixed constant
(the original first-moment bound divided by 1-delta, choosing
delta<1 if needed). The expected total absolute difference of
all increments before the coupling is bounded uniformly in z
by the geometric tail and this moment bound. The partial-sum
paths, after division by c, are thus uniformly close in probability
in supremum norm over any fixed rescaled time interval.

Under stationarity let h=(I-P)^(-1)g and use the martingale
decomposition S_m=sum D_j+(P h)(Z_0)-(P h)(Z_m) established
in the preceding proof. The conditional variance sums divided
by c^2 converge, uniformly over compact time intervals, to
sigma^2 times time by stationarity, ergodicity and monotonicity
of those sums. The conditional Lindeberg sums converge in
probability by square integrability and stationarity.
The stationary remainder is negligible uniformly on O(c^2)
steps: by a union bound its probability after division by c
is bounded by a fixed multiple of
E[(P h)^2 1_{|P h|>eps c}], which tends to zero.
The square-integrable martingale invariance principle
([Brown, 1971](https://doi.org/10.1214/aoms/1177693494))
gives convergence of the polygonal partial-sum path divided
by c, at time scale c^2, to Brownian motion with variance
rate ||h||^2-||P h||^2. By reversibility and g=(I-P)h,
this variance equals the displayed resolvent. It is strictly
positive since P has centered operator norm theta<1 and
h is nonzero. The preceding coupling makes the weak convergence
uniform over all starting velocities in the sense needed below.

## 2. Fixed macroscopic blocks retain the Brownian killing rates

Consider the gradient Markov process on a height x and the
previous increment z, with x updated by the next increment.
It is killed upon leaving [0,c]. Fix t>0 and let
m=floor(t c^2). Fix closed anchor interval A=[d,1-d] with
0<d<1/2 in rescaled heights. Define

    U_c(t)=sup_{x in [0,c], z in R} Pr_(x,z)(survive m steps),
    L_c(t)=inf_{x in cA, z in R}
             Pr_(x,z)(survive m steps and X_m in cA).

Then these converge to the analogous Brownian quantities
U(t), L(t) on [0,1], with absorbing endpoints. To see uniformity
without a rate, take any sequence of parameters over which
convergence might fail and a subsequence with x/c converging
in the compact allowed interval. The uniform coupling and
stationary invariance principle imply weak path convergence
on that subsequence to Brownian motion at that starting height.
The survival event is determined by the minimum and maximum
of the polygonal interpolant because the interval is convex.
The Brownian extrema and terminal position have no atoms at
the tested boundaries at positive time (reflection principle
and the normal terminal law), including starts at an endpoint,
where survival has probability zero. Hence both event probabilities
converge. The Brownian quantities are continuous in the starting
height by the same boundary observation. This gives uniform
convergence and then convergence of the extrema. In particular
L(t)>0 by positivity of the killed Brownian kernel.

For fixed c, the actual height integrals defining H_c are
stationary killed-chain probabilities multiplied by lambda per
increment in the exponential rate. Specifically, with m'
increments the partition is lambda^(m'-1) times the integral
over the initial height of the stationary expected survival
indicator multiplied by G(Z_1)G(Z_(m')), where G=w/f=1/h_B.
On survival all increments have absolute value at most c, so
these endpoint factors are bounded above and below by positive
constants depending on c but not on m'. Stationarity can be
implemented by drawing Z_0 from pi before the first step.
The partition can thus be bounded above by using U_c(t) for
each successive block of m steps, regardless of the current
velocity. It can be bounded below by integrating the first
height over cA, then requiring survival and return to cA
at each block end, using L_c(t). After taking the spatial
root along whole blocks the positive length and endpoint
constants vanish, leaving

    L_c(t)^(1/m) <= H_c/lambda <= U_c(t)^(1/m).

At fixed t take c to infinity in this inequality and use
m/c^2 -> t; then

    -log U(t)/t <= liminf c^2 log(lambda/H_c)
                 <= limsup c^2 log(lambda/H_c) <= -log L(t)/t.

## 3. Brownian endpoint loss

The killed heat kernel on (0,1) for generator
(sigma^2/2) d^2/dx^2 is the Dirichlet sine expansion
2 sum_{n>=1} exp(-n^2 pi_math^2 sigma^2 t/2) sin(n pi_math x)
sin(n pi_math y). It follows by the sine-basis solution of
the heat equation with zero endpoint values. The first term
has positive integrals in y over (0,1) and over A, and
sin(pi_math x) has a positive minimum on A. The remaining
terms are uniformly bounded in absolute value by a constant
times exp(-4 pi_math^2 sigma^2 t/2) for large t. Consequently
both -log U(t)/t and -log L(t)/t converge to
pi_math^2 sigma^2/2 (for the lower bound on U take x=1/2).
Let t tend to infinity in the two-sided bound. This is a limit
with the order of the three operations fixed: first the initial
high-rate microscopic limit, then large cap c at fixed t,
then large auxiliary Brownian block time t.
