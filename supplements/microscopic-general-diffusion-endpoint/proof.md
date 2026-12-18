# The all-finite-range weak-coupling variance limit

Let a be the weight of a fixed probability profile q of shorter
magnitudes j<R, and 1-a the weight of magnitude R. Put
g=gcd(R,{j:q_j>0}), and let m=R/g. After splitting residue
components and rescaling, reduce to gcd one and denote the block
width by m. In the fixed-profile
[diffusion theorem](../microscopic-general-diffusion/proof.md)
let sigma(a)^2 be the orthonormal center's variance per block.
We prove

    sigma(a)^2 -> 8 as a -> 0+,

and hence the iterated finite-height deficit coefficient tends
to 4 pi_math^2/m^2. At weight exactly zero the pure-magnitude
coefficient is 4 pi_math^2. This agrees, without interchanging
limits, with the large-alpha end of the
[residue-coupling crossover](../microscopic-residue-crossover/proof.md).

## 1. The tilted original and symmetric comparison operators

Group m height coordinates. Use orthonormal center unit e and
transverse space H=e^perp. If the transverse shift is z'-z and
the center increment is h, write the total displacement as
Delta=z'-z+h e. The true block energy E differs from the
symmetric comparison energy

    E0=k ||Delta||_1 + a[V(z)+V(z')]/2,  k=(1-a)/2,

by at most (a/2)||Delta||_1, as in the block comparison proof.
V is the residue interaction, positive homogeneous and
coercive on H. Tilt the kernels by exp(theta h) before
integrating in h, and normalize both by (2/k)^m. Write these
operators on L^2(H) as A(theta), S(theta). At real theta=0
their kernels are positive, and for each interior a coercivity
gives compactness and a simple leading eigenvalue. The same
tilt analytic family exists for small complex theta. For
j=0,1,2 the energy-difference bound gives

    ||A^(j)(0)-S^(j)(0)|| <= C a.

Indeed the absolute difference before marginalization is
bounded by a times a fixed polynomial in ||Delta||_1
(including |h|^j) times exp(-k0 ||Delta||_1), multiplied
by the two endpoint weights <=1, with k0>0 uniform
as a->0. Marginalize in h and use its fixed L^1 convolution
bound on H. This does not rely on the transverse compact
spectral gap being uniform in a.

Write w(z)=exp(-a V(z)/2). The symmetric operator
S(theta)=M_w C(theta) M_w has transverse Fourier
multiplier for C(theta) given by the product of normalized
one-dimensional Laplace multipliers tilted by theta/sqrt(m).
At theta=0 it is

    M0(xi)=prod_i (1+xi_i^2/k^2)^(-1),  xi in H.
    M1(xi)=M0(xi) times (+ or -) (2 i/sqrt(m))
                              sum_i xi_i/(k^2+xi_i^2).

The sign depends on the Fourier convention and is immaterial.
The sum of xi_i is zero, so the first multiplier is
O(||xi||^3) near zero, uniformly for k near 1/2.
In particular |M1|^2/(1-M0) is bounded globally and tends
to zero at zero. The second tilted multiplier M2 is
uniformly bounded, and at xi=0 has value 2/k^2 tending
to 8; it tends uniformly to that value as xi tends to
zero and k tends to 1/2. These assertions also follow
by integrating the first and second center moments of the
exponential product convolution. Finally S'(0) is
skew-adjoint for the real tilt (reverse the displacement),
and S(0) is self-adjoint and positive semidefinite.

## 2. The small-a ground state and gap

Put eps=a^(1/3), and scale z=Z/eps. The scaled variational
loss eps^-2(I-S(0)) has limiting quadratic form
-4 Delta_H+V(Z), exactly as in
[the continuum transverse proof](../microscopic-residue-crossover/proof.md)
with alpha=1. In particular its first two variational
eigenvalues converge to the first two continuum energies.
For clarity, the argument for the second as well as the
first uses min-max: smooth compact trial spaces give
the upper bounds using the multiplier estimates; an
orthonormal pair of approximate low-energy eigenvectors
is precompact by their common frequency-tail and
coercive potential bounds, and the limiting orthonormal
pair and every linear combination satisfy the lower
form bound. The continuum ground state is simple by
positivity and has a strictly positive gap, since
the coercive confining potential gives compact resolvent.
Thus the largest eigenvalue lambda_0 of S(0) tends to
one, 1-lambda_0=O(eps^2), and its gap is at least c eps^2.

Let phi be its positive normalized ground state. For v=w phi,
the Fourier-energy terms of eps^-2(1-lambda_0) do not
lose positive mass to large scaled frequencies. Indeed the
scaled variational values converge, the ground states
converge after rescaling, and the potential and kinetic
pieces each satisfy their respective lower bounds by
truncation. Their limiting lower bounds add to the
limiting minimum, so the two pieces converge individually.
In particular the Fourier energy divided by eps^2 outside
any fixed original-frequency neighborhood of zero tends
to zero (first remove a large compact region in scaled
frequencies). Splitting at that neighborhood and using
the bound on |M1|^2/(1-M0) proves

    ||S'(0) phi|| = o(eps).

The same reasoning with the bounded second multiplier
shows <phi,S''(0) phi> ->8: the unscaled Fourier mass
of v concentrates at zero and ||v||->1.

## 3. Transfer the derivative through the nonsymmetric perturbation

The O(a)=O(eps^3) perturbation is smaller than the gap.
A contour at distance proportional to eps^2 around lambda_0,
and the Neumann bound for the perturbed resolvent on that
contour, give the Perron projector displacement O(eps).
The reduced resolvent of A(0) at its Perron eigenvalue
is O(eps^-2); this follows by the same contour applied to
the analytic complementary resolvent. The eigenvalue
lambda of A(0) is within O(eps^3) of lambda_0 (by the
self-adjoint reference resolvent bound and separation of
the remaining contour spectrum). Choose right and left
vectors f,g close to phi with O(eps) differences and
<g,f>=1.

For either error r=f-phi or r=g-phi,
the eigen-equation and its adjoint give
||(lambda_0-S(0))r||=O(eps^3). Hence
<r,(I-S(0))r>=O(eps^4), using ||r||=O(eps) and
1-lambda_0=O(eps^2). The Fourier part of this energy
is nonnegative and bounds ||S'(0)r||^2 up to a constant
by the bounded symbol ratio above. The same holds with
the adjoint first derivative since it is skew-adjoint.
Including the O(eps^3) derivative perturbation gives

    ||A'(0)f||=o(eps),  ||A'(0)^*g||=o(eps),
    <g,A''(0)f> ->8.

The tilted Perron eigenvalue has derivative zero by
global height-sign symmetry. Its second derivative is
the last direct term plus a reduced-resolvent term
2<g,A'(0) Res A'(0) f>, which is o(1) by the O(eps^-2)
bound and both little-oh estimates. Thus lambda''(0)->8
and lambda(0)->1 in our mass normalization.
For fixed a its second logarithmic derivative is exactly
the stationary variance sigma(a)^2: the marked chain
moment generating function is
<g,A(theta)^n f>/lambda(0)^n, and the fixed-a spectral
gap gives analytic convergence per block near theta=0
with its first two derivatives. Equivalently its second
derivative converges to the long-run variance from the
martingale theorem. This proves the asserted limit.

The argument does not give a uniform remainder for
simultaneous a,c or L. In particular the a->0+ limit
here is after the large-cap coefficient for each fixed
interior a has been taken, and says nothing about actual
long times.
