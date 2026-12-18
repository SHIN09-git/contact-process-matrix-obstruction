# Half-diamond capacity and the first correction beyond pi^2

Let G(alpha)=(E_square(alpha)-E_rel(alpha))/2 be the two-height
continuum gap of [the parity crossover](../microscopic-parity-crossover/proof.md).
Take psi to be the positive normalized relative ground state
for -8 d_z²+|z| on the real line and w=psi². It is positive,
integrates to one, and has finite moments of all orders. Define
```
 Q(h) = ∫_{U>0,z∈R} U² w(z)(2|h_U|²+8|h_z|²) dU dz ,
 Cap = inf Q(h),
```
over h locally in H¹ on (0,infinity)×R, with h=0 almost
everywhere on U<=|z|/2 and h(U,.)→1 in L²(w dz) as U→infinity.
Use the locally absolutely continuous Hilbert-space trace in U
on intervals bounded away from 0 for profiles of finite Q and
bounded h (as can always be obtained by clipping). More
generally the matching requirement refers to the corresponding
L²(w) representative where defined. Clipping h to [0,1] does
not increase Q or impair either boundary condition.

## 1. Capacity is attained and is strictly above the section bound

A convenient finite-energy comparison h0(U,z)=chi(U/|z|), with
h0(U,0)=1, uses a Lipschitz chi equal to zero up to 1/2 and
one from 1 onward. Its derivatives are supported on
|z|/2<U<|z| and bounded by constants/|z|, so Q(h0) is at
most a constant times ∫|z| w(z) dz. In addition
∫ U² w(1-h0²) dU dz is finite by the third moment of w.
For every admissible clipped h, Cauchy–Schwarz and the trace
at infinity give, for each U>0,
```
 ||h(U,.)-1||²_(L²(w)) <= [1/U] ∫_U^infty V² ||h_U(V,.)||²_(L²(w)) dV.
```
On a compact rectangle bounded away from U=0 the weights
are bounded above and below by positive constants. A clipped
minimizing sequence admits a diagonal local H¹-weak/L²-strong
limit; the obstacle persists and the displayed uniform estimate
passes by local convergence and Fatou to almost every slice.
It supplies matching at infinity, also for the corresponding
continuous trace. Lower semicontinuity gives a minimizer.

For almost every fixed z, by slicing and the trace criterion,
h is zero up to |z|/2 and tends to one as U→infinity:
the derivative has finite U²-weighted norm there, so the scalar
limit exists by Cauchy–Schwarz, and a subsequence of the L²(w)
traces yields value one almost everywhere. Integrating the
scalar Cauchy–Schwarz estimate gives
```
 ∫_{|z|/2}^infty 2U²|h_U(U,z)|² dU >= |z| .
```
Thus Cap>=∫|z| w(z)dz. Equality for the minimizer would require
h_z=0 almost everywhere. Then for a.e. U>0 each slice is
constant in z but is zero for |z|>=2U, contrary to matching
to one. Hence the lower bound is strict.

One explicit upper bound follows by taking h(U,z)=H(U/|z|),
H=0 up to t=1/2 and H(infinity)=1. Its energy is
(∫|z| w(z)dz) times the one-dimensional integral of
(2t²+8t⁴)|H'(t)|². The minimum in this restricted family is
the inverse of ∫_(1/2)^infty (2t²+8t⁴)^(-1)dt, attained by
integrating the reciprocal weight and normalizing. The
integral equals 1−pi/4 (primitive -1/(2t)-arctan(2t)).
Consequently, writing m1=∫|z| w(z)dz, one has the explicit
bracket m1<Cap<=m1/(1−pi/4). The actual minimizer need not
have this one-variable ratio form.

For later upper trials one may approximate Cap arbitrarily
closely by clipped profiles h_R which equal h0 for U>=2R:
interpolate h and h0 with a smooth cutoff on [R,2R].
The energy on the tail of either original profile tends to
zero. The derivative of the interpolation costs at most a
constant times the sum of the two original U-derivative tail
energies, by integrating the preceding trace estimate against
U²/R² on [R,2R]. Thus Q(h_R)→Q(h), with the obstacle and
matching unchanged. No assumption that the half-domain is
bounded or cylindrical is used.

## 2. Exact transformed excess on the finite cap

Write eps=alpha^(-1/3), v=eps z, u=(x+y)/2. The original
coordinate transformation has absolute Jacobian one in
(u,v), and the normalization in z absorbs the factor eps.
In (u,z) the diamond is
```
 D_eps={eps |z|/2<u<1-eps |z|/2}.
```
The transverse contribution is eps^(-2)(-8 d_z²+|z|).
Let s(u)=sqrt(2) sin(pi u) on (0,1). For a positive normalized
square ground state in these variables write Phi=psi(z)s(u) f.
Extend f by zero in the rest of (0,1)×R. The two ground-state
transforms (in z and u) yield exactly
```
 J_eps := E_square-E_rel-2pi²
     = ∫ s(u)² w(z)(2|f_u|²+8 eps^(-2)|f_z|²) du dz,
 ∫ s² w f²=1 .
```
For trial f the same weighted integral divided by its weighted
norm gives a variational upper bound. These identities follow
first by integration by parts on compactly supported test
functions (using the ground equations for psi and s), then by
the closed form and zero extension. In particular the zero
extension of the eigenfunction quotient has the usual local
weak derivatives on compact sub-strips with u strictly between
0 and 1; no boundary division at s=0 is required. Conversely
the bounded trial below gives an H¹ function after multiplication
by psi s, vanishes outside the transformed diamond, and its
weighted expression is obtained by the same identity. Its
trace at u=0,1 vanishes since s does and the quotient is bounded.

The upper bound J_eps=O(eps) is already known from
[the boundary-adapted sine trial](../microscopic-parity-gap-asymptotics/proof.md).
On the full cylinder (0,1)×R, after subtracting E_rel+2pi²,
the normalized mode s psi has a spectral gap bounded below
independently of sufficiently small eps: the first excited
center energy is separated by 6 pi², and the transverse
gap is a fixed positive number times eps^(-2). The normalized,
nonnegative, zero-extended ground state Phi with energy
J_eps=O(eps) thus satisfies
```
 ∫ s² w |f-1|² = ||Phi-s psi||² = O(eps).
```
This estimates the squared norm and uses nonnegative overlap
to choose the sign of the ground state.

## 3. Liminf: both ends must pay the capacity

For each eps choose u_eps∈[1/3,2/3] where
||f(u_eps,.)-1||²_(L²(w)) <= C eps from the last estimate.
The numerator controls ∫s² ||f_u||² = O(eps).
Integrate in u between eps U and u_eps, and from u_eps
to 1-eps U, for fixed U>0 and small eps. The inverse weight
integral is O((eps U)^(-1)), giving
```
 ||f(eps U,.)-1||²_(L²(w)) <= C/U+C eps,
 ||f(1-eps U,.)-1||²_(L²(w)) <= C/U+C eps.
```
These inequalities use the weighted L² trace along u;
on compact subintervals it follows from the finiteness
of the weighted norms and derivative. The same estimates
for the two clipped profiles min(1,max(0,f)) hold since
clipping contracts distance from one.

Define h_eps^left(U,z)=f(eps U,z) and right by 1-eps U,
then clip both. After the change of variables, on every
fixed compact U-interval bounded away from zero,
J_eps/eps bounds the local H¹ energies, because
s(eps U)²/eps²→2pi² U² locally uniformly. Extract local
H¹-weak and L²-strong limits on two copies of the half-plane
along a subsequence realizing the liminf. They vanish on the
fixed obstacle U<=|z|/2. The preceding slice estimate passes to
the limits for almost every U by subsequence convergence and
Fatou, ensuring matching to one. Their trace representatives
satisfy the same matching. The physical endpoint strips of
any fixed bounded rescaled U-range are disjoint for small eps.
By lower semicontinuity, on expanding compact rectangles
the two energies therefore add; let the rectangles exhaust
the half-planes to obtain
```
 liminf J_eps/eps >= 2pi² (Q(h^left)+Q(h^right)) >= 4pi² Cap.
```
The estimates do not identify or count a central bulk error
as an endpoint energy.

## 4. Limsup: two half-domain trials suffice

Fix a clipped h_R equal to h0 beyond 2R. Use
```
 f_trial(u,z)=h_R(u/eps,z) h_R((1-u)/eps,z).
```
It obeys both obstacles. Its weighted norm tends to one by
dominated convergence: for fixed 0<u<1 and z both arguments
eventually exceed 2R and |z|. Its weighted derivatives are
square integrable by Q(h_R)<infinity and the elementary bound
s(eps U)²<=2pi² eps² U². Hence the claimed admissibility
after multiplication by psi s follows as in Section 2.

On u<=1/2 the scaled gradient of the left profile contributes
to J_eps/eps at most 2pi² Q(h_R), since the multiplying
right profile is at most one and s(eps U)²/eps²<=2pi²U².
The scaled gradient of the right profile contributes on
that same half at most 2pi² times the tail of Q(h_R)
from U>=1/(2eps): use its coordinate U=(1-u)/eps and
s(1-eps U)=s(eps U). The square root triangle inequality
for this two-component weighted gradient shows that the
cross term is o(1) in J_eps/eps. The other half contributes
at most the identical leading bound with roles reversed.
Therefore limsup J_eps/eps<=4pi² Q(h_R); send R→infinity
and approximate Cap. Together with the liminf this yields
J_eps=4pi² Cap eps+o(eps), and gives the claimed coefficient
2pi² Cap for the half-gap G.

The exact capacity is given for fixed relative potential
|z| and the continuum two-height diamond. This neither
gives a closed numerical value nor interchanges alpha with
any finite-microscopic-rate limit.
