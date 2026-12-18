# A square Schrödinger crossover between uncoupled and coupled parities

For jump magnitudes 1,2 use short magnitude weight a and
long magnitude weight b=1-a. Let H_c(a) be the high-rate
limiting [recovery-time root](../microscopic-long-cap-bessel/proof.md)
in a height box [0,c], and lambda(a) its unrestricted
gradient limit at fixed a. For alpha>=0 define E_square(alpha)
as the bottom Dirichlet eigenvalue on (0,1)^2 of

    -4 (partial_x^2+partial_y^2) + alpha |x-y|,

and E_rel(alpha) as the bottom energy on the real line of

    -8 d^2/dv^2 + alpha |v|.

For any a=a(c)>=0 with c -> infinity and c^3 a(c) -> alpha,
one has

    c^2 log(4/H_c(a)) -> E_square(alpha)/2,
    c^2 log(4/lambda(a)) -> E_rel(alpha)/2.

Consequently the normalized log deficit between H_c and its
corresponding fixed-a gradient root in this regime is
(E_square(alpha)-E_rel(alpha))/2, which equals 4 pi_math^2
at alpha=0 and tends to pi_math^2 as alpha -> infinity.
The order of operations differs from
[fixing a first](../microscopic-diffusion-endpoints/proof.md).
For alpha>0, E_rel(alpha) is exactly
2 alpha^(2/3) times the absolute first negative zero of Ai'.

## 1. Pair the spatial parities and compare with symmetric kernels

Group two consecutive heights U=(v,w) and the next pair
U'=(v',w'). Their two magnitude-2 bonds have weight
(b/2)(|v-v'|+|w-w'|). The short bonds consist of the
internal pair weight a|v-w|/2 and the edge a|w-v'|/2
between pairs. Split the internal pair cost equally
between neighboring transfer factors, with bounded endpoint
compensators. The original pair root is H_c(a)^2:
taking the spatial growth along even lengths is legitimate
because the scalar pressure exists, and the pairing has
exactly two sites per transfer step.

For every U,U',

    ||w-v'| - (|v-w|+|v'-w'|)/2|
        <= (|v-v'|+|w-w'|)/2.

Thus the original positive kernel is bounded entrywise
by the two symmetric kernels with long-bond coefficients
k_+=(b/2+a/4) and k_-=(b/2-a/4), and with each endpoint
factor exp(-a|v-w|/2). Both k_± are positive for all
sufficiently large c in the claimed regime. These kernel
comparisons also bound the spatial roots: integrate
positive chain products, take roots, and ignore endpoint
factors bounded above and below for each fixed a,c.
Each symmetric kernel has positive spectral radius with
nonzero positive boundary overlap. The use of symmetric
bounds does not require the original kernel to be
self-adjoint.

Rescale heights by c into the unit square and divide
the symmetric kernels by (2/k)^2, the whole-space mass
of their independent two-coordinate exponential convolution.
The resulting operator is the zero-extended normalized
Laplace convolution in each coordinate, multiplied at
both endpoints by exp(-alpha_c|x-y|/(2c^2)), where
alpha_c=c^3 a. Its one-coordinate Fourier multiplier
is (1+xi^2/(c^2 k^2))^(-1). Since
k=1/2+O(c^-3), the mass renormalization relative to 16
contributes only O(c^-3) to the log and disappears after
multiplication by c^2. Thus convergence of the bottom
energy for either comparison operator to E_square
will give the first displayed claim.

## 2. Variational convergence

Let f be normalized in L^2 on the square and extend it
by zero. Write g_c=W_c f, where W_c is the indicated
endpoint factor. For the mass-normalized symmetric
operator B_c its variational quadratic loss is

    c^2(1-<f,B_c f>)
      = c^2 integral (1-W_c^2)|f|^2
        + integral c^2[1-m_c(xi)m_c(eta)] |hat g_c(xi,eta)|^2.

Here m_c is the one-coordinate Laplace Fourier multiplier.
The potential multiplier converges uniformly on the
square to alpha|x-y|. The kinetic multiplier converges
on each bounded frequency region to 4(xi^2+eta^2),
and is uniformly bounded above by a fixed multiple of
xi^2+eta^2. For its lower control, use
1-m_c(xi)m_c(eta) >= 1-m_c(xi), and the same for eta:
with k bounded above/below, c^2 times the left side is at
least a positive constant times min(c^2,xi^2+eta^2).

These estimates prove convergence of the variational minima.
The limsup follows by testing smooth compactly supported
functions in the open square: W_c f tends to f in H^1
(its derivative adjustment is O(c^-2)), then use the
stated upper multiplier bound. For the liminf take
normalized near-minimizers. Bound their tail Fourier
mass beyond |(xi,eta)|>=M by O(M^-2) once c>=M,
using the kinetic lower bound; g_c and f differ by
o(1) in L^2 and are supported on a fixed square.
The L^2 compactness criterion gives strong subsequential
convergence, and truncating frequencies gives the
kinetic lower bound in the limit. The finite limiting
gradient of the zero-extended limit means it lies in
H^1_0 of the square, whose trace is zero. Taking the
infimum gives E_square. If the mass-normalized spectral
radius is mu_c, its variational loss is c^2(1-mu_c),
and because mu_c ->1 its logarithmic loss has the same
limit. Taking the square root of the pair root and
using the mass factor proves the claim for H_c.

For lambda(a) at 0<a<1 use the even Bessel Perron
operator from [the same theorem](../microscopic-long-cap-bessel/proof.md),
namely exponential convolution with k=b/2 multiplied
on either end by exp(-a|v|/4). Its top eigenvector is
positive and even, so this operator gives exactly the
gradient spectral radius. Now rescale the unrestricted
variable as c times v. In one dimension the same
normalized comparison has potential (alpha/2)|v| and
kinetic coefficient 4, half of the operator defining
E_rel. For alpha>0 near-minimizers are tight in space as
well as frequency: the potential multiplier
c^2[1-exp(-alpha_c |v|/(2c^2))] is at least a positive
multiple of min(|v|,c^2) for all large c. This supplies
the spatial compactness used above; on compact v
the potential converges and the cutoff argument gives
the liminf. The limsup again follows by compactly
supported smooth tests. If alpha=0 use nonnegativity
for the liminf and then arbitrarily large fixed compact
test intervals of small kinetic energy for the limsup.
The mass 2/k differs from 4 by O(c^-3), as before.
At exactly a=0 use lambda(0)=4, consistent with the same
limit. This proves the unrestricted claim.

## 3. The continuum crossover endpoints

At alpha=0 the two Dirichlet coordinates have ordinary
first sine energies, E_square(0)=8 pi_math^2, while
E_rel(0)=0. For alpha>0 scaling v=2 alpha^(-1/3) z
turns the relative operator into
2 alpha^(2/3)(-d^2/dz^2+|z|). Its ground state is even
by positivity and uniqueness of the one-dimensional
ground state, and on the half-line the decaying
solution is Airy with derivative zero at the origin,
giving the asserted eigenvalue.

For large alpha set u=(x+y)/2, v=x-y. The kinetic form
becomes 2 partial_u^2 plus 8 partial_v^2 with negative
signs, on the diamond |v|/2<u<1-|v|/2 (Jacobian one).
For each v the first Dirichlet sine energy in u is
2 pi_math^2/(1-|v|)^2>=2 pi_math^2. The relative form
at fixed u is bounded below by E_rel on extending by
zero to the line. Thus E_square>= E_rel+2 pi_math^2.

For the reverse limit take a product trial function,
with its relative factor the even Airy ground state
smoothly cut off to |v|<=w=alpha^(-1/6), and the center
factor the first sine on the shortened interval
(w/2,1-w/2), extended by zero. Its support is inside
the diamond and its center cost tends to 2 pi_math^2.
The relative truncation adds o(1) energy: by the
ground-state cutoff identity the increment equals
8 integral |chi'|^2|psi|^2 / integral |chi psi|^2,
and in the scaled coordinates the cutoff begins at
a distance of order alpha^(1/6); the Airy
exponential decay there beats the cutoff-power cost.
(See [NIST DLMF 9.7](https://dlmf.nist.gov/9.7) for the
decaying Airy asymptotic.) Hence the energy difference
tends to 2 pi_math^2, proving the crossover assertion.

## 4. Transfer to true microscopic probabilities

The [profile-uniform duration comparison](../microscopic-simultaneous-cap/proof.md)
applies also to the varying a(c) here. If total rate L
grows with c^4/L -> 0, then for any directional splits

    c^2 log(4/(L r_(c/L))) -> E_square(alpha)/2,

and likewise the gradient-normalized deficit has the
subtracted relative energy. The actual cap T=c/L still
goes to zero. This is neither an eventual extinction
limit nor a physical propagation statement.
