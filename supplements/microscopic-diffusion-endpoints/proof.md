# The weak-coupling endpoint of the two-jump diffusion coefficient

Let a and b=1-a be the weights at magnitudes 1 and 2. For
0<a<1, let sigma(a)^2 be the reversible gradient asymptotic
variance from [the exact diffusive coefficient](../microscopic-diffusive-coefficient/proof.md):
the logarithmic finite-cap gap after the high-rate limit is
asymptotic to pi_math^2 sigma(a)^2/(2c^2).
We prove

    lim_{a -> 0+} sigma(a)^2=2,
    lim_{a -> 1-} sigma(a)^2=8.

At a=0 or a=1 the cap pressure itself is the ordinary
one-magnitude scalar pressure, with logarithmic gap coefficient
4 pi_math^2. Thus at a=0 the interior-coefficient limit is
pi_math^2 instead of the endpoint 4 pi_math^2.

## Gradient commutator formula

Write k=b/2 and w(z)=exp(-a|z|/4). Let C_k be convolution
with e^(-k|z|), and A=M_w C_k M_w, a positive semidefinite
self-adjoint operator (the convolution Fourier multiplier is
2k/(k^2+xi^2)>0). The gradient transfer is A times reflection,
with largest eigenvalue lambda(a) and positive even normalized
eigenvector f. A has the same operator norm lambda and its
even positive eigenvector agrees. On odd functions the
stationary-gradient operator conjugated into ordinary L^2 is
-A/lambda. Write phi(z)=z f(z), an odd L^2 function, and
D=I-A/lambda, so 0<=D<=I. The variance resolvent then reads

    sigma(a)^2 = <phi, D(2I-D)^(-1) phi>.

Commuting the multiplication by z with A and using A f=lambda f
gives, after putting v=w f,

    (D phi)(z)=(w(z)/lambda)
              integral h e^(-k|h|) v(z-h) dh,
    <phi,D phi>=(1/(2lambda))
              integral h^2 e^(-k|h|) <v,v(. -h)> dh.

The second identity is the symmetric Dirichlet energy: use
pair symmetry to express the integrand as half the squared
coordinate difference. All integrals are justified by
exponential decay of f at fixed interior a (already from
the integral equation). Also

    0 <= D(2I-D)^(-1) - D/2 <= D^2/2,

by scalar spectral calculus on [0,1].

## Approach to a=0

As a ->0+, k ->1/2 and lambda(a)->4, by the
[Bessel limit and endpoint continuity](../microscopic-long-cap-bessel/proof.md).
Since <v,C_k v>=lambda and ||v||_2<=1 while ||C_k||=2/k,
we have ||v||_2 ->1 and

    integral e^(-k|h|) ||v(. -h)-v||_2^2 dh
       = 2 [(2/k)||v||_2^2 - lambda] ->0.

The odd kernel in D phi integrates to zero, so replace
v(z-h) by v(z-h)-v(z) in its commutator formula. Cauchy--
Schwarz in h bounds ||D phi||_2 by lambda^(-1) times
the square root of the last integral times the square
root of integral h^2 e^(-k|h|) dh, hence it goes to zero.
In the quadratic energy formula,
<v,v(. -h)>=||v||^2-||v(. -h)-v||²/2.
For bounded |h| the h^2 factor is bounded, so the difference
contributes vanishing integral by the displayed Dirichlet sum;
for large |h| the uniform exponential tail and ||v||<=1
give a uniform small error. Thus the energy tends to
(1/8) integral h² e^(-|h|/2) dh=4. The spectral inequality
shows sigma(a)^2 differs from half this energy by at most
||D phi||²/2, which proves the first limit.

## Approach to a=1 and pure endpoints

As a ->1-, k ->0 and A converges in Hilbert-Schmidt norm to
the rank-one kernel exp(-(|z|+|z'|)/4); for a>=1/2 a fixed
integrable square envelope follows from w(z)w(z').
Hence the odd restriction of A/lambda tends to zero in
operator norm and f tends in L^2 to the positive normalized
eigenvector proportional to exp(-|z|/4). The eigen-equation
gives uniform exponential decay for f_a with a>=1/2 by
Cauchy--Schwarz, so z f_a converges in L^2 as well. It follows
that the variance tends to the variance of the Laplace
density (1/4) exp(-|z|/2), namely 8.

At the pure magnitude-2 endpoint the even and odd spatial
classes produce two independent ordinary scalar recovery-time
chains; the per-site root is precisely the same as at
pure magnitude 1. That scalar Robin kernel has
c^2 log(4/H_c) ->4 pi_math^2 by
[the Robin high-rate crossover](../high-rate-time-crossover/proof.md).
Thus taking the large-cap limit first and approaching a=0
from above gives pi_math^2, whereas fixing a=0 before
taking that limit gives 4 pi_math^2. This proof does not
give an interchange criterion or any statement about
actual long times.
