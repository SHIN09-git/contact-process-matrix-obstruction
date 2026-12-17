# The two-jump Bessel limit and long-cap selection

Put weight a on magnitude 1 and b=1-a on magnitude 2, and
let H_c(a)=c exp(P_c(a,b)) for the recovery-time pressure of
[the high-rate limit](../microscopic-jump-extrema/proof.md).
For 0<a<1 put nu=2b/a. Then

    lambda(a) := lim_{c -> infinity} H_c(a)
               = 16 b/[a^2 (j'_(nu,1))^2],

where j'_(nu,1) is the first strictly positive root of
the derivative with respect to the argument of J_nu.
The endpoint values are lambda(0)=lambda(1)=4.
There is a unique global minimizing a in (0,1/2).
Moreover the unique minimizer of H_c is below 1/2 for all
sufficiently large c and converges to this minimizer as c grows.
The small positive c comparison was shown independently by
[primitive cycle resonance](../microscopic-resonance/proof.md).
The intermediate c range is not decided here.

## 1. From a height cap to a gradient operator

After change of variables x_i=c U_i, H_c is the spatial root of
the unnormalized integral over x_i in [0,c] with energy

    (a/2) sum_i |x_(i+1)-x_i| + (b/2) sum_i |x_(i+2)-x_i|.

These integrals are monotone in c. On increments z_i=x_(i+1)-x_i
the energy is (a/2) sum |z_i| + (b/2) sum |z_i+z_(i+1)|.
If increments are unrestricted but the initial x_1 is integrated
over [0,c], the latter factor only contributes prefactor c.
The increment integral then has transfer kernel

    K_a(z,w) = exp(-a(|z|+|w|)/4 - b|z+w|/2)

on L^2(R), and endpoint factor exp(-a|z|/4) at each end.
K_a is symmetric, Hilbert-Schmidt, and strictly positive, with
simple positive leading eigenvalue lambda_grad (strictly dominant
in modulus). The endpoint factor is in L^2 and positive, so its
overlap is nonzero. This proves H_c<=lambda_grad.

For the reverse inequality fix a truncation M>0 on |z|. Let
Z_m^M be the unrestricted increment integral over m such truncated
increments, with only their internal interaction terms. Partition
the total increment into unit-width intervals and choose a bin
[h,h+1] containing at least Z_m^M/[2mM+3] integral weight. Reflect
all increments to get the same weight in [-h-1,-h]. From a height
in a fixed unit anchor interval, choose an independent increment
block from each of the two bins, and then one bridge increment
returning to any height in the anchor interval. Their sum before
the bridge has absolute value at most 1, so the bridge has absolute
value at most 2 and the returning height integrates over width 1.
For c sufficiently large depending on m,M, both blocks of heights
stay in [0,c], by centering the anchor and bounding the absolute
partial sums by 2mM. Across two successive pairs of blocks, at most
three nearest-increment interaction factors per pair were omitted
from the product of internal weights (middle interface, bridge
entrance, and bridge exit); all have exponents bounded in absolute
value by a constant depending on M, uniformly in m. The single
bridge site factor is also bounded below uniformly. The change
from the last increment to the returning height has Jacobian 1.
Consequently repeating this pattern for q pairs lower-bounds
the full integral along its length subsequence by

    [exp(-C_M) (Z_m^M/[2mM+3])^2]^q.

Taking the spatial root then c -> infinity, then m -> infinity,
gives lim H_c >= leading eigenvalue of K_a restricted to [-M,M].
Let M -> infinity. The truncated operators converge to K_a
in Hilbert-Schmidt norm, so their largest real eigenvalues
converge by the Rayleigh principle. This proves equality. It does
not interchange the long-cap limit with the earlier high-rate limit.

## 2. Exact Bessel evaluation

Reflection commutes with K_a, so its positive Perron eigenfunction
f is even. On this subspace replace |z+w| by |z-w|. Put
k=b/2, w(z)=exp(-a|z|/4) and h=f/w. Then

    lambda h(z) = integral exp(-k|z-y|) w(y)^2 h(y) dy.

The right side is the convolution of an L^1 function with the
exponential kernel; it tends to zero at infinity (w f is L^1 by
Cauchy-Schwarz). Differentiating the standard one-dimensional Green
kernel identity gives, for z>0,

    h''(z) = k^2 h(z) - (2k/lambda) exp(-az/2) h(z),  h'(0)=0.

With t=(4/a) sqrt(2k/lambda) exp(-az/4) this becomes the Bessel
equation of order nu=4k/a. The decaying solution as z tends to
infinity is proportional to J_nu(t), since nu>0; the independent
solution grows at t=0. These are the usual Bessel equation and
small-argument solutions (NIST DLMF [10.2](https://dlmf.nist.gov/10.2)
and [10.7](https://dlmf.nist.gov/10.7)). The condition at zero is
J_nu'(t_0)=0. Conversely every strictly positive derivative zero
yields an even decaying solution and, by uniqueness of the decaying
solution of (-d^2/dz^2+k^2) on R, the integral eigen-equation,
with f=w h in L^2. The largest eigenvalue thus corresponds to
the first positive derivative zero. Substitution yields the formula.

## 3. Unique minimizing profile and its side

The pure-magnitude endpoints have limit 4 by the single-magnitude
case of the same pressure (the two residue classes at magnitude 2
give the same per-vertex root). Equivalently the unrestricted
gradient kernels at a=1 and a=0 have operators of norm 4 (at a=1
rank one, and at a=0 convolution with exp(-|x|/2) composed with
reflection). On any nonzero even f in L^2 with nonnegative
coordinates, the latter quadratic form is strictly less than
4||f||_2^2: the difference is one half the integral over h of
exp(-|h|/2)||f-f(.+h)||_2^2, which is strictly positive since
a nonzero L^2 function cannot be invariant under nonzero
translation. Apply Hölder to the positive Perron test vector of
K_a and the pointwise identity K_a=K_1^a K_0^(1-a);
this proves lambda(a)<4 at every interior a.
Continuity at a=0 follows by testing bounded-support even
Rayleigh vectors, approaching the norm 4 via intervals of
increasing size, and bounding above by 4. At a=1 it follows by
dominated convergence in Hilbert-Schmidt norm for a>=1/2.

In the interior, log(lambda(a)) is strictly convex. For any
distinct a_1,a_2 in (0,1), let f_1,f_2 be their positive Perron
eigenfunctions. The geometric mean F=f_1^(1-t) f_2^t lies in
L^2 by Hölder. Applying Hölder to K_{(1-t)a_1+ta_2} F pointwise
gives a bound by lambda_1^(1-t) lambda_2^t F, and it is strict
on a set of positive z measure. If equality held almost everywhere,
the two positive integrands in w would be proportional for almost
every w for almost every z. This forces the logarithm of the
kernel ratio to separate as a sum of functions of z and w,
contradicted by the |z+w| term (use rectangles around z,w = ±1).
Integration against the positive Perron eigenfunction at the
interpolated a gives strict convexity. Together with the endpoint
values this proves existence and uniqueness of the interior minimizer.

For a certified side comparison, a=1/3 gives nu=4 and
lambda=96/(j'_(4,1))^2, while a=1/2 gives nu=2 and
lambda=32/(j'_(2,1))^2. The exact replay proves J_4'(5.31)>0
and J_2'(3.06)<0 using the alternating series. It also
proves J_4>0 through 5.31: for t=x^2/4 the lower truncation
of the normalized series 1-t/5+t^2/60-t^3/1260 is positive
and decreasing throughout this interval. Thus J_4' stays
positive up to order 4 since (x J_4')'=(16/x-x)J_4
is nonnegative there. Above 4, at any derivative zero J_4''
is strictly negative while J_4 remains positive; after a first
zero it could not become positive again on this interval.
Therefore j'_(4,1)>5.31. The J_2 derivative starts positive at
small x and hence j'_(2,1)<3.06. Since 96/5.31^2 < 32/3.06^2,
this proves lambda(1/3)<lambda(1/2), which by convexity forces
the minimizer below 1/2. The same strict comparison at 1/3 and
1/2 holds for H_c for all sufficiently large c by their pointwise
limits, forcing its minimizer to the same side by convexity of
log H_c. Finally H_c increases pointwise to a continuous function
on [0,1]; monotone compact convergence (apply Dini along the
positive integers and use monotonicity) is uniform. Uniqueness of
the limiting minimizer then gives convergence of the minimizers.

This concerns an abstract sequential high-rate-then-long-microcap
limit. No conclusion about T at fixed L, jointly growing c and
L, or any physical process follows.
