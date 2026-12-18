# First large-coupling correction for a residue component

Fix the finite parameters R and q, the potential V_q, and the
decomposition into g residue components of size m=R/g as in
[the cube/transverse theorem](../microscopic-residue-crossover/proof.md).
Each component has the same potential by cyclic translation.
Both the cube kinetic energy and potential decompose as sums
over the components on a product domain; the same is true of
the transverse problem. Thus the two lowest energies are g
times the corresponding component energies; their normalized
difference G_q is the component difference divided by m.

In one component write x_i=u+eps z_i, u the mean, eps=alpha^-1/3,
and z∈H={sum z_i=0} with Euclidean metric. The differential
expression becomes -beta ∂_u² plus eps^-2 times the transverse
Schrödinger expression H_z=-4Δ_H+V(z), beta=4/m. Rescale
the constant Jacobian into the normalization. Define A(z)=-min_i z_i;
then the domain is eps A(z)<u<1-eps A(-z). Let psi>0 be the
normalized ground state of H_z, and w=psi². Since the component
is connected, V(z)>=c||z|| on H for some c>0, so H_z has
compact resolvent; the ground state is simple, positive,
even under z→-z, and has a positive spectral gap. Positivity
and continuity imply that w is bounded below on each compact
set. For the needed moment bounds one can use the elementary
weighted energy identity on psi with the exponential multiplier
exp(t min(||z||,N)), for any fixed t>0. The identity bounds
the integral of (V-E-4t²) times the weighted square by zero.
Outside a fixed large ball this factor is at least 1, and
inside that ball the weight is uniformly bounded in N.
Monotone convergence gives all moments. These facts suffice
in place of the explicit Airy representation in the two-height case.

Define the left obstacle capacity by
```
 Q_q(h)=∫_{U>0,z∈H} U² w(z) [beta |h_U|²+4|∇_H h|²] dU dz,
 Cap_q=inf Q_q(h),
```
over locally H¹ profiles zero for U<=A(z) and tending to
one in L²(w) as U→infinity. The right obstacle U<=A(-z)
has the same capacity by global inversion of z.

## 1. Bounds, attainment, and admissibility

The function A is nonnegative homogeneous, positive away
from zero on H, and Lipschitz. Except on the measure-zero tie
hyperplanes it has |∇_H A|²=1-1/m (the projection of a
coordinate vector on H). The bounded cutoff h0=chi(U/A(z))
with chi zero up to 1 and one from 2 onward has Q_q(h0)<infinity:
its gradients in U and z are bounded by a constant/A(z)
on the transition, and the U²-weighted integral there is
O(A(z)). The weighted volume loss is O(∫A(z)³w), finite.
The usual local compactness/trace argument of
[the two-height capacity](../microscopic-parity-boundary-capacity/proof.md)
uses only the positivity of w on compact sets and the
derivative resistance ∫_U^infty V^-2 dV=1/U, so applies on H
in any fixed dimension. Explicitly clip a minimizing sequence
to [0,1]; on compact rectangles bounded away from U=0 its
H¹ norms are bounded, and diagonal strong L²/local weak H¹
limits inherit the obstacle. The bound
```
 ||h(U,.)-1||²_w ≤ U^-1 ∫_U^infty V² ||h_U(V,.)||²_w dV
```
passes to almost every slice and ensures the trace at infinity.
This proves attainment. Interpolating with h0 on R'<U<2R'
changes the energy by a term vanishing as R'→infinity,
using the same inequality with the two tail energies; a
near-minimizing clipped profile can therefore be chosen to
equal h0 for large U.

Integrate the scalar ray resistance separately at each z
to obtain Q_q≥beta∫A w. Equality for a minimizer would
force ∇_H h=0 almost everywhere; a.e. U-slice would then be
constant in z, yet zero on the nonempty exterior obstacle
A≥U, contradicting matching. Thus this bound is strict.
For an upper bound use profiles h=F(U/A), zero for t=U/A≤1
and tending to 1 at infinity. Their energy is E_w A times
the integral of (beta t²+gamma t⁴)|F'(t)|² for t>1,
gamma=4(1-1/m). Minimizing in this class gives the reciprocal
of the integral of 1/(beta t²+gamma t⁴); this integral is
```
 beta^(-1)[1 - sqrt(m-1) arctan(1/sqrt(m-1))].
```
Hence, writing c_m=1-sqrt(m-1) arctan(1/sqrt(m-1)),
```
 beta E_w A < Cap_q <= beta E_w A / c_m .
```
Here m≥2 for the nonzero shorter-mass profiles under discussion.

## 2. Matching the two boundary costs

Let s(u)=sqrt(2) sin(pi u). For a normalized nonnegative
component ground state extended by zero to (0,1)×H,
divide by s psi to get f. The double ground transform gives
the excess J_eps over beta pi² plus the isolated transverse
energy eps^-2 E_z, as the weighted energy with norm one:
```
 ∫ s(u)² w(z) (beta |f_u|²+4 eps^-2 |∇_H f|²) du dz .
```
The integration-by-parts and companion trial identity apply
as in the two-height proof. In particular finite-energy
bounded quotient trials multiplied by s psi give H¹_0
functions on the rescaled polyhedral domain by zero extension.

For completeness the two-end proof extends with separate
left/right profiles. Insert a clipped near-minimizer h
eventually equal to h0, and its reflected counterpart:
f_trial=h(u/eps,z)h((1-u)/eps,-z). Their weighted norm tends
to 1. On each cap half, after division of the energy
by eps, the corresponding near-end profile's gradient has
squared norm at most 2pi² Q_q(h), since
s(eps U)²/eps²≤2pi² U². The other gradient contributes
only the tail U≥1/(2eps) of its square-integrable Q_q
energy by sine symmetry, so the cross term is o(1).
This gives J_eps=O(eps) and limsup J_eps/eps≤4pi² Cap_q.

For the lower bound the normalized cylindrical ground mode
s psi has a spectral gap bounded below independently of eps
relative to the next center or transverse eigenvalue. The
O(eps) excess implies ∫s²w|f-1|²=O(eps), and there is a
central u_eps∈[1/3,2/3] where the L²(w) squared error is
O(eps). Integrating f_u from that point to eps U and to
1-eps U and using the inverse weight s^-2 yields
||f(eps U)-1||²_w and ||f(1-eps U)-1||²_w both bounded by
C/U+C eps. On compact U,z sets bounded away from U=0,
rescaling the weighted energies and clipping give
local H¹-weak/L²-strong limit profiles. Their respective
obstacles are U<=A(z) and U<=A(-z), and the slice estimates
ensure both traces match to 1 at infinity. For any fixed
rescaled U-range the left and right strips are disjoint,
and s(eps U)²/eps² tends to 2pi² U² uniformly there.
Lower semicontinuity and exhaustion force both capacities
into the liminf, giving liminf J_eps/eps≥4pi² Cap_q.

The result follows by dividing the component energy gap
by m. For m=2, coordinates v=x_1-x_2 in the transverse
line give -8 d_v² and A=|v|/2, so Q_q is exactly the earlier
two-height capacity and the coefficient reduces to 2pi² Cap_q.
No argument treats varying q, diverging m, a microscopic
finite-rate joint limit, or a long-time stochastic quantity.
