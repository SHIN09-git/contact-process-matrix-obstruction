# Weighted moving-section comparison in the parity crossover

Let E_square(alpha) and E_rel(alpha) be the two energies in
[the earlier result](../microscopic-parity-crossover/proof.md).
In coordinates u=(x+y)/2, v=x-y, the square becomes the diamond
D={|v|<1, |v|/2<u<1-|v|/2}; the Jacobian in absolute value is
one. The Dirichlet operator has differential expression
-2 ∂_u² - 8 ∂_v² + alpha |v|. The isolated relative operator on
the real line is -8 ∂_v²+alpha |v|. For every alpha>0 let
phi(u,v)>0 be the normalized zero-boundary square ground state
and let psi(v)>0 be the normalized line ground state, both taken
even in v by simplicity and reflection. Put nu=E_square-E_rel,
f=phi/psi, and ell=log psi.

## 1. The line ground state is strictly log-concave

On v>0 the ODE gives
```
 ell''=(alpha v-E_rel)/8 -(ell')²,
 ell'''=alpha/8-2 ell' ell''.
```
At 0, ell'(0)=0 and ell''(0)=-E_rel/8<0; positivity of E_rel
also follows from the exact Airy energy. At any positive zero of
ell'', its derivative ell''' is strictly positive. A first zero,
if one exists, thus makes ell'' positive thereafter (a subsequent
crossing in the other direction is impossible). Then ell' is
nondecreasing from that point, giving an eventual exponential
lower bound on psi, contrary to the decaying Airy asymptotic.
Therefore ell''<0 for v>0. At v=0 the right second derivative
is strictly negative as well. The proof uses the isolated ground
state's Airy representation from the earlier crossover result;
no property of the square ground state has been assumed here.

## 2. The quotient decreases in the positive transverse variable

The ground-state transform of the square operator gives on D
```
 L f := -2 f_uu -8 f_vv -16 ell' f_v = nu f.
```
It is the self-adjoint divergence-form operator with weight
psi²; its lowest Dirichlet eigenvalue is nu. For v>0,
g=f_v solves
```
 L g + (-16 ell'') g = nu g.
```
On the base v=0 its trace is zero by reflection. On
u=v/2 the tangential derivative of the zero trace of f is
f_u/2+f_v=0, and f_u≥0 there because increasing u enters the
positive domain. On u=1-v/2 similarly -f_u/2+f_v=0 and
f_u≤0. Thus g has nonpositive trace along both sloping sides.

The needed weak regularity is available directly in the original
square coordinates: the Dirichlet eigenfunction belongs to H²
and is continuously differentiable on the closed square. For
example, reflect it oddly and reflect the Lipschitz potential
evenly across the square's coordinate sides. These reflections
give a weak interior equation also across a corner (the zero
trace removes the reflected interface term in the weak equation).
Local elliptic regularity and bootstrap with bounded coefficients
give the asserted C¹ and H². On the closed transformed diamond
psi is positive with bounded inverse and bounded derivatives
through order two; hence g belongs to H¹, the traces above exist,
and differentiation on v>0 is valid weakly. The corner points
are immaterial for the trace.

Test the differentiated equation with g_+=max(g,0) on the upper
half of D. This has zero boundary trace and its extension by zero
to all of D belongs to H¹_0(D). The Rayleigh inequality for L
on D bounds the integral of
psi²(2|∂_u g_+|²+8|∂_v g_+|² - nu |g_+|²) below by zero.
The remaining term is the integral of
psi²(-16 ell'') |g_+|², which is strictly positive unless
g_+=0. The weak equation gives zero for their sum, whence
g=f_v≤0. The same argument applies on every fixed alpha>0.

## 3. The marginal comparison is strict

At a fixed u, extend f(u,v) by zero past its section endpoint
for v≥0. Its square is nonincreasing in v. Let
M(v)=integral_0^1 f(u,v)^2 du for v≥0, using this extension.
Then M(v)>0 for 0≤v<1 and M(v)=0 for v≥1, so M is
nonincreasing and is not constant. Under the probability
law on [0,infinity) with density 2 psi(v)^2 the covariance
of v and M(v) is strictly negative: it is one-half the mean
of (v-w)(M(v)-M(w)) for independent v,w, nonpositive everywhere
and negative on the product of a nonempty subinterval
inside [0,1) and one beyond 1. The normalizing mean of M
is one, by the normalization of phi, evenness, and unit
Jacobian. Hence the square expectation of |v| is strictly
less than the relative expectation.

The Feynman–Hellmann formula for the simple square eigenvalue
gives E_square'(alpha) as the square expectation. For the
relative eigenvalue it gives E_rel'(alpha) as the relative
expectation: locally at positive alpha the operators have common
closed form domain, and their linear forms in alpha are
analytic, with compact resolvent and isolated simple ground
energy. Equivalently one can derive this derivative from Airy
scaling and the virial identity. Thus nu'(alpha)<0 for all
alpha>0. Continuity from the endpoint formulas and the limits
in [the gap-asymptotic note](../microscopic-parity-gap-asymptotics/proof.md)
give the stated strict decrease of G=nu/2 from 4 pi² to pi².
