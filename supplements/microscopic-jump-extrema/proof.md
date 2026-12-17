# Extremal jump mixtures in the true microscopic-time limit

In the abstract line process use unit recoveries and summable
signed jump rates with total L. Write \(\pi_d=\lambda_d/L\)
and \(s_d=\pi_d+\pi_{-d}\) for d≥1, so \(\sum_{d\ge1}s_d=1\).
Keep c>0 fixed and let \(T=c/L\). For an infinite signed rate
profile, and even uniformly over profiles that vary with L,
\[
               Lr_{c/L}=c\,e^{P_c(s)}+O_c(L^{-1}),
\tag{1}
\]
where \(r_T\) is the true spatial root of extinction by T and
\(P_c(s)\) is the pressure
\[
 P_c(s)=\lim_{n\to\infty}\frac1n\log
  \int_{[0,1]^n}\exp\left[-\frac c2
   \sum_{d\ge1}s_d\sum_{i=1}^{n-d}|u_i-u_{i+d}|\right]du.
\tag{2}
\]
Terms with d≥n are empty. Let \(\rho_c\) be the positive top
eigenvalue of the unit-interval kernel
\(\exp(-c|u-v|/2)\). The exact maximum of \(P_c\) over
probability vectors s is \(\log\rho_c\), attained precisely
for vectors supported at one magnitude. Its exact infimum is
\[
 \mathcal F_c=
  1-\log(\kappa^2/c)+2\log\cosh(\kappa/2)-\kappa^2/c-c/4,
 \qquad 2\kappa\tanh(\kappa/2)=c,\quad\kappa>0 .
\tag{3}
\]
For c>0 no fixed s attains this infimum. The explicit
triangular family \(s^{(m)}_d=2(m-d)/[m(m-1)]\) for
\(1\le d<m\), zero otherwise, tends to the infimum
(m≥2). The order of limits here is a high total rate at
fixed c, not eventual extinction.

## 1. The leading pressure is genuinely the true capped root

Let \(q_T\) be the same capped spatial root with no effective
births. The
[first/last recovery comparison](../high-rate-time-crossover/proof.md)
gives, for summable rates and all fixed T,
\[
       1\le r_T/q_T\le (e^{LT}+L e^{-T})/(L+1).
\]
For the no-birth event, the first recovery times of sites in
the starting interval are independent at density \(e^{-x}\)
prior to the exclusions, and no full-path births occur.
Rescale each time to \(x=T u\) on \([0,1]\).
The no-birth energy between sites i and i+d is
\[
 c\{\pi_d(u_i-u_{i+d})_++\pi_{-d}(u_{i+d}-u_i)_+\}
 =\frac c2 s_d |u_i-u_{i+d}|
    +\frac c2(\pi_d-\pi_{-d})(u_i-u_{i+d}).
\]
For fixed d the signed sum over i telescopes to boundaries
and has absolute value at most \(\min(d,n)\).
The sum of these boundary costs divided by n tends to zero
by summability even without a first moment. The same holds
for the outbound no-birth clocks (at most \(T\kappa(n)\) in
energy, with \(\kappa(n)=\sum_d\lambda_d\min(n,|d|)=o(n)\)).
The remaining recovery density is \(T^n e^{-T\sum_i u_i}\).
Therefore
\[
       T e^{-T}e^{P_c(s)}\le q_T\le T e^{P_c(s)} .
\]
The pressure exists because the finite partition function is
submultiplicative under joining spatial intervals: cross
terms only increase energy. It lies in \([-c/2,0]\).
Combining the two bracket inequalities yields (1) uniformly;
indeed \((e^c+L e^{-c/L})/(L+1)=1+O_c(L^{-1})\).

## 2. The unique types of maximizing jump mixtures

By Hölder, \(P_c\) is convex in s. It is continuous for the
\(\ell^1\) norm since differences in energy are bounded pointwise
by \(cn\|s-\tilde s\|_1/2\). For a single active magnitude
d the integral separates into the d residue classes, each
a copy of the nearest-neighbor scalar transfer problem.
Thus \(P_c(\delta_d)=\log\rho_c\) for every d, and
convexity/continuity give \(P_c(s)\le\log\rho_c\) for all s.
By the Robin calculation in
[the microscopic cap note](../high-rate-time-crossover/proof.md),
\(c\rho_c=4c^2/(c^2+4\omega_c^2)\) with
\(\omega_c\tan(\omega_c/2)=c/2\).

To prove strictness for finite support, vary s on any
nonconstant segment \(s(t)\) of finite-support probability
vectors with direction \(\delta=(\delta_d)\ne0\) and
maximum allowed distance D. The second derivative of \(\log Z_n\)
is \(c^2/4\) times the variance of
\(H_\delta=\sum_d\delta_d\sum_i |u_i-u_{i+d}|\)
under the tilted finite-volume density. We show this variance
is at least a positive constant times n, uniformly over
the chosen segment. Take test positions separated by
\(2D+1\), away from boundaries, and condition on every other
coordinate. Selected positions are independent because the
energy has only pair terms of range at most D. The contribution
of selected position i to \(H_\delta\) conditional on its
neighbors is
\[
 V_i(x)=\sum_d\delta_d(|x-u_{i-d}|+|x-u_{i+d}|).
\]
Choose \(d_0\) with \(\delta_{d_0}\ne0\).
Require \(u_{i+d_0}\in[0.45,0.55]\) and all other neighbors
to lie in \([0,0.1]\). This has probability bounded below
independent of n and t: condition on the rest and bound
the variation of the energy terms involving the finite
neighbor set by c times its size, using \(\sum s_d(t)=1\).
The same finite-energy bound gives upper and lower positive
density bounds for the selected x on \([0,1]\).
On \([1/4,3/4]\), \(V_i(x)\) is an affine function plus
\(\delta_{d_0}|x-u_{i+d_0}|\), with a nonzero kink in
the interior. The affine slope does not depend on the
other neighbors once they are below 0.1, and variance
against uniform x on this interval has a strictly positive
minimum over the compact range of central neighbor values.
Conditional variance is therefore uniformly bounded below
on the chosen neighboring event. Summing expected conditional
variances gives the asserted linear bound. It makes the
finite-volume normalized pressures uniformly strongly convex
on the segment for large n. Passing to the limit gives strict
convexity and hence a strict maximum gap for any finite
mixture of distinct active magnitudes.

For arbitrary s with at least two positive coordinates,
split off a positive-weight finite mixture supported on
two of them. Convexity bounds \(P_c(s)\) by the same mixture
of its strict pressure and the upper bound \(\log\rho_c\)
for the remainder. This proves the claimed strictness for
every such s without a finite-range assumption.

## 3. Exact lower envelope from a triangular block mixture

Let U denote uniform probability on \([0,1]\). Write
\[
 \mathcal F_c=\sup_{\mu\in{\cal P}([0,1])}
 \left[-D(\mu\|U)-\frac c2
                  \iint |x-y|\,d\mu(x)d\mu(y)\right].
\tag{4}
\]
For the proposed product measure \(\mu^n\), change measure
and use Jensen on the exponential in (2), or use the Gibbs
variational inequality. Its entropy per site is \(D(\mu\|U)\)
and each internal edge has independent \(\mu\) values.
Since the number of edges of any fixed length divided by n
tends to one, summability gives \(P_c(s)\ge\mathcal F_c\)
for every s.

For triangular \(s^{(m)}\), partition the integer line into
blocks of length m with each of the m offsets. A pair at
distance \(d<m\) belongs to the same block in exactly
\(m-d\) offsets. Thus the energy in (2) is the average
of the m block-system energies, with each block carrying
every unordered pair at rate \(c/(m-1)\). This identity
also holds after restricting all pairs to a finite interval
(the boundary blocks are just clipped). By Hölder the
per-site pressure is at most \(m^{-1}\log Z_m^{\rm mf}\),
where
\[
   Z_m^{\rm mf}
       =\int_{[0,1]^m}\exp\left[-\frac{c}{m-1}
                          \sum_{i<j}|u_i-u_j|\right]du .
\]
The limit is (4). For a self-contained bound, quantize
\([0,1]\) into k equal bins and replace each value by its
bin center, changing the energy per site by at most \(c/k\).
There are at most \((m+1)^k\) empirical-bin types. A type p
under the uniform bins has probability at most
\(\exp[-m D(p\|U_k)]\): its multinomial coefficient times
\(\prod_j p_j^{mp_j}\) is at most one. Spread p uniformly
inside each bin; the resulting density has entropy exactly
\(D(p\|U_k)\) and its energy expectation differs from that
of the bin centers by at most \(1/k\). Also the empirical
pair coefficient \(m/(m-1)\) only increases the nonnegative
energy. Thus
\[
 \mathcal F_c\le m^{-1}\log Z_m^{\rm mf}
 \le \mathcal F_c+\frac{2c}{k}
                      +\frac{k\log(m+1)}m .
\]
The lower bound is the product-measure Jensen argument:
there are \(m(m-1)/2\) unordered pairs exactly.
Let k tend to infinity slowly with m, proving the infimum.

## 4. Mean-field optimizer and strict nonattainment

A maximizing measure for (4) exists by compactness of
probability laws, continuity of the bounded pair energy,
and lower semicontinuity of relative entropy; its entropy
is finite by comparison with U. It must be the Gibbs density
\(f(x)\propto\exp[-c V(x)]\), \(V(x)=\int |x-y|\,d\mu(y)\).
Indeed compare \(\mu\) with the Gibbs law \(\nu\) for its own
potential along \((1-t)\mu+t\nu\). The entropy plus linearized
energy becomes relative entropy to \(\nu\) plus a constant.
Convexity of entropy improves this by at least
\(tD(\mu\|\nu)\), while the remaining quadratic energy change
is \(O(t^2)\). Optimality forces that relative entropy to be zero.
In particular the optimizer has a smooth strictly positive
density. Its logarithm satisfies
\(u''=-2c e^u\), \(u'(0)=c\), \(u'(1)=-c\).
The first integral \(u'^2+4c e^u\) is constant. At the
unique interior maximum \(u'=0\), solve this elementary
initial value problem to obtain the translated
\((\kappa^2/c)\operatorname{sech}^2(\kappa(x-x_*))\) density.
The two derivative boundary conditions force
\(x_*=1/2\) and \(2\kappa\tanh(\kappa/2)=c\).
This equation is strictly increasing in \(\kappa>0\);
the resulting density integrates to one. Thus the
optimizer is unique. Direct evaluation gives (3):
writing \(w=\tanh(\kappa/2)\), the expectation M of
\(\log\cosh(\kappa(x-\tfrac12))\) under f is
\[
 M=-\frac{\kappa}{c}\int_0^w\log(1-z^2)\,dz
  =1+\log\cosh(\kappa/2)-\kappa^2/c .
\]
Also \(V(x)=\tfrac12+(2/c)[\log\cosh(\kappa(x-\tfrac12))
-\log\cosh(\kappa/2)]\), since \(V(0)=1/2\) by symmetry.
Now substitute \(D(\mu\|U)=\log(\kappa^2/c)-2M\)
and this potential into (4).

Finally take any fixed s and a magnitude d with \(s_d>0\).
Let \(\mu\) be the just-derived optimizer and
\(m_0=\iint |x-y|d\mu(x)d\mu(y)\). Define
\(H(x,y)=|x-y|-V(x)-V(y)+m_0\).
Its conditional means at x or y are zero. It has nonzero
squared integral under \(\mu^2\), since \(|x-y|\) is not
a sum of single-coordinate functions on a full-support
product (vary x on opposite sides of a fixed y).
For small \(\alpha>0\), the pair law
\(d\nu=(1-\alpha H)d\mu^2\) shares both marginals with
\(\mu^2\), reduces expected distance by
\(\alpha\int H^2d\mu^2\), and costs
\(D(\nu\|\mu^2)=O(\alpha^2)\).
Match sites in disjoint d-edges by pairing consecutive sites
of each of the d residue chains, and put independent copies
of \(\nu\) on the pairs. Leftover boundary sites may be
independent \(\mu\). Every non-matched edge keeps the product
two-site law, while matched length-d edges have density
\(1/2\) per site as n tends to infinity. The entropy per site
is \(D(\mu\|U)+D(\nu\|\mu^2)/2\).
Thus the Gibbs lower bound on \(P_c(s)\), using this
trial law, exceeds \(\mathcal F_c\) by at least
\[
  \frac{c s_d}{4}\alpha\int H^2d\mu^2
                      -\frac12 D(\nu\|\mu^2)>0
\]
for sufficiently small \(\alpha\). This proves strict
nonattainment for every fixed s, including infinite support.
The result concerns the leading fixed-c high-rate root only.

As a scale check, if c subsequently tends to infinity, the
minimum of the limiting quantity in (1) tends to \(e\),
while its maximum tends to 4. Indeed
\(\kappa=c/2+O(c e^{-c/2})\), and in (3)
\(\kappa-\kappa^2/c-c/4=-(\kappa-c/2)^2/c\), so
\(\mathcal F_c=1-\log c+o(1)\).
For the maximum use \(c\rho_c=4c^2/(c^2+4\omega_c^2)\)
and \(0<\omega_c<\pi\). These are the iterated high-rate
then large-c extrema of the microscopic model; no exchange
with the eventual extinction limit is asserted.
