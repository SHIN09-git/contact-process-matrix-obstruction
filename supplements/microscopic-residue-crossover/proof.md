# Weak coupling of R residue classes: a cube and transverse limit

Fix R>=2 and a probability vector q on lengths 1,...,R-1.
Let the magnitude-R weight be 1-a and all shorter weights
be a q_j. Let g=gcd(R,{j:q_j>0}) and m=R/g.
Define the residue interaction on R heights by

    V_q(x) = (1/2) sum_{j=1}^{R-1} q_j
                     sum_{i=0}^{R-1} |x_i-x_(i+j mod R)|.

The underlying residue components are the g cosets modulo g
in Z/RZ, all of size m. Let H be the orthogonal complement
of the vectors constant on each component. Let E_cube(alpha)
be the bottom Dirichlet energy of -4 Delta+alpha V_q on
(0,1)^R, and E_perp(alpha) the bottom energy of the same
differential expression restricted to the Euclidean space H.
Set E_perp(0)=0. Let H_c(a) be the scalar recovery-time root
and Lambda(a)=lim_{c->infinity} H_c(a). The latter exists by
monotonicity in the height box and the
[uniform upper bound](../microscopic-jump-extrema/proof.md).
If a=a(c) and c^3 a(c)->alpha>=0 then

    c^2 log(4/H_c(a)) -> E_cube(alpha)/R,
    c^2 log(4/Lambda(a)) -> E_perp(alpha)/R.

In particular the scaled deficit is
G_q(alpha)=(E_cube(alpha)-E_perp(alpha))/R. It begins at
4 pi_math^2 at alpha=0, and for alpha growing

    G_q(alpha)=4 pi_math^2/m^2 + Theta_q(alpha^(-1/3)).

Its weak-coupling expansion is

    G_q(alpha)=4 pi_math^2 - (E_perp(1)/R) alpha^(2/3)
                    + (1/6-5/(8 pi_math^2)) alpha + O_q(alpha^2).

The case R=2 is [the square/Airy theorem](../microscopic-parity-crossover/proof.md).
No global monotonicity or exact large-alpha correction constant
is asserted.

## 1. Positive block comparison

Group R consecutive heights into X and its successor Y. The
magnitude-R edges carry (1-a)/2 times sum_i |X_i-Y_i|.
Short edges inside a block contribute the corresponding terms
of V_q. A short edge crossing the block boundary, from
i to i+j-R, originally has cost (a q_j/2)|X_i-Y_(i+j-R)|.
Replace its distance by half the sum of the same residue-pair
distances within X and within Y. The error is at most
(|X_i-Y_i|+|X_(i+j-R)-Y_(i+j-R)|)/2,
by the triangle inequality. For each j, each coordinate
can occur at most twice in this error sum. The summed
absolute error is thus at most (a/2) sum_i |X_i-Y_i|.
Split all internal block costs across consecutive transfer
factors, with bounded endpoint corrections. The actual
positive pair transfer is then bounded above and below by
the symmetric kernels

    exp(-k sum_i |X_i-Y_i|)
      exp(-(a/2)(V_q(X)+V_q(Y))),

with k=(1-a)/2 plus or minus a/2, respectively.
Both k are positive in the regime a->0. Taking spatial
roots bounds H_c(a)^R by the two corresponding spectral
radii on [0,c]^R. The same bounds for Lambda(a)^R
use the full-space symmetric norms: restriction of a
symmetric positive kernel to [0,c]^R tends in Rayleigh
supremum to its full-space norm, since compactly
supported trial functions are dense and can be shifted
in the all-heights direction without changing the kernel.
Positive Perron overlaps on each finite box ensure equality
of its partition root and top eigenvalue.

After rescaling all heights by c and dividing out the mass
(2/k)^R, the kernel is Laplace product convolution,
with Fourier multiplier product_i (1+xi_i^2/(c^2 k^2))^-1,
and endpoint factors exp[-alpha_c V_q/(2c^2)],
alpha_c=c^3 a. The normalization (2/k)^R differs from 4^R
only by O(c^-3), immaterial at order c^-2.

For the full-space norm one may take the Fourier fiber of
all component-center coordinates at frequency zero. The weight
depends only on the transverse coordinates H, and the
convolution is invariant under translations in H-perp.
Each Fourier fiber kernel is in absolute value at most
the nonnegative zero-frequency fiber, so its operator norm
does not exceed the latter. Conversely slowly varying
normalized center test functions tensored with an arbitrary
transverse trial yield, by dominated convergence against
the integrable convolution density, the zero-frequency
fiber Rayleigh quotient. Thus the full-space norm equals
the transverse positive norm, whose convolution Fourier
multiplier is the displayed product restricted to xi in H.

## 2. Variational continuum convergence

For a unit vector f supported on the cube (zero extended),
or on the unrestricted H in the zero-frequency fiber, let
w_c=exp(-alpha_c V_q/(2c^2)). The mass-normalized
Rayleigh loss times c^2 is

    integral c^2(1-w_c^2)|f|^2
      + integral c^2(1-product_i m_c(xi_i)) |hat(w_c f)|^2,

where m_c(q)=(1+q^2/(c^2 k^2))^-1. The first multiplier
converges locally uniformly to alpha V_q; the second
converges on bounded sets to 4 ||xi||^2. It lies between
a fixed positive constant times min(c^2,||xi||^2)
and a fixed multiple of ||xi||^2, by applying the
one-coordinate lower bound at the largest coordinate and
summing the one-coordinate upper bounds. These facts hold
as well on H. On the cube the bounded spatial support
and this spectral tail control give compactness for near
minimizers. On H when alpha>0 it is supplied by the
potential as well: V_q is continuous homogeneous and
positive away from zero on H, hence at least a positive
multiple of ||z|| there, so
c^2(1-w_c^2) bounds min(c^2,||z||) below uniformly for
large c. Frequency and spatial tightness then give
strong L^2 subsequential limits. Truncated frequency and
potential estimates pass the lower bound to their
continuum Dirichlet form; in the cube the H^1 zero-extension
criterion supplies zero boundary values. Smooth compactly
supported test functions give the upper bound (w_c f
also converges in H^1). At alpha=0 on H use
nonnegativity below and test functions with arbitrarily
small kinetic energy above. This proves convergence to
the claimed square/cube and transverse energies.
The log and linear losses are asymptotically the same
since the normalized roots tend to one; the original
per-vertex log divides by R. This proves both limits.

## 3. Coupling component endpoints

At alpha=0 the independent cube coordinates have
energy 4 R pi_math^2. Its ground eigenfunction is the
product of first sines; the derivative in alpha is
the expectation of V_q. Each pair has
E|X-Y|=1/3-5/(4pi_math^2) by
[the two-coordinate calculation](../microscopic-parity-gap-asymptotics/proof.md),
so this derivative equals R/2 times that expectation,
independent of q. The bounded cube potential gives an
analytic remainder O(alpha^2). On H, scaling coordinates
by alpha^-1/3 gives E_perp(alpha)=alpha^(2/3)E_perp(1).
This proves the weak-coupling expansion.

For large alpha it suffices to treat one component of m
coordinates: all g components give identical additive
energies, and the domain/potential separate over them.
Write u for the mean of the component heights and z
for their mean-zero differences. The kinetic energy
is (4/m)|partial_u f|^2+4||grad_z f||^2, with constant
Jacobian. For fixed z the allowed center interval has
width 1-osc(z), with osc=max_i z_i-min_i z_i.
Use the center Dirichlet lower bound

    (4 pi_math^2/m)/(1-osc)^2
       >= 4 pi_math^2/m + (8 pi_math^2/m) osc.

On the component subspace V_q(z) is bounded above by
a fixed multiple of osc(z), and strictly positive away
from zero. Thus some fixed d>0 makes the center's extra
term dominate d V_q(z). Extending the relative functions
by zero gives the lower bound
4 pi_math^2/m + E_rel_component(alpha+d).
Subtract E_rel_component(alpha) and use its exact
alpha^(2/3) scaling to obtain a positive lower correction
of order alpha^-1/3.

For the upper bound the component transverse operator
has a positive normalized ground state psi_alpha and
E||z||=O(alpha^-1/3), by scaling and its coercive
potential form. In the same style as the
[two-coordinate endpoint estimate](../microscopic-parity-gap-asymptotics/proof.md)
test psi_alpha(z) times the normalized center sine
on (0,1), cut to zero when u<||z|| or 1-u<||z|| and
smoothly restored by u>=2||z|| and 1-u>=2||z||;
also use a fixed radial cutoff supported in ||z||<=1/8
and equal to one in ||z||<=1/16. This support is inside
the actual domain since |z_i|<=||z||. On each center
boundary strip of width O(||z||), sine is O(||z||)
and its derivative is bounded. Derivatives of the
cutoffs in u or z are at most C/||z||, so the changes
of center gradient energy and the extra integrated
relative gradient cost are O(||z||), the norm loss
also O(||z||) (in fact cubic before the fixed cutoff).
Terms at the fixed radial cutoff are bounded by
C times the transverse tail probability, which is
O(alpha^-1/3) by the first moment. The usual ground-state
transform subtracts E_rel_component exactly and leaves
only the weighted center/relative derivative costs.
Thus the component energy difference is at most
4 pi_math^2/m+O(alpha^-1/3). Multiplying by g and
dividing by R gives 4 pi_math^2/m^2 and the sharp
correction order.

The profile-uniform [true microscopic comparison](../microscopic-simultaneous-cap/proof.md)
transfers the cube constant and the normalized deficit
to actual short caps T=c/L whenever in addition
c^4/L->0, without any constraints on the directional splits.
This does not assert simultaneous universality outside
these scalings or any eventual-time result.
