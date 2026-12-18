# One further order in the weak-profile variance limit

Use the notation of
[the endpoint diffusion theorem](../microscopic-general-diffusion-endpoint/proof.md),
after splitting into independent residue components and writing
m for the width of a single component. Put h=a^(1/3),
k=(1-a)/2, and let A(theta), S(theta) be the true and
symmetric tilted transfers in their common mass normalization.
Let S0=S(0), lambda0 its top eigenvalue, phi its normalized
ground vector, and D=I-S0 a positive operator (D here
denotes an energy operator, not a path metric). The endpoint
proof gives
```
 ||A^(j)(0)-S^(j)(0)||=O(h³)  (j=0,1,2),
 1-lambda0 ~ E0 h²,      gap(S0) >= c h²,
 D >= c h² I .
```
It also gives normalized true right and left vectors f,g
with <g,f>=1, errors f-phi and g-phi of ordinary norm
O(h) and squared D energy O(h^4). Write lambda for
the true Perron eigenvalue and P for its rank-one
spectral projector; P0 denotes the symmetric ground
projector. Then lambda-lambda0=O(h³) and ||P-P0||=O(h).
The Fourier kinetic energy of v=w phi, w=exp(-aV/2),
divided by h² converges to the continuum ground kinetic
energy; its contribution outside any fixed neighborhood
of zero tends to zero after division by h². These are
the strong energy conclusions of the same proof.

## 1. Center second derivative relative to its mass

In the transverse Fourier plane sum xi_i=0, the tilted
Laplace multiplier can be written, up to the sign convention
for xi, as
```
 M(theta,xi)=prod_i k²/[k²+(xi_i-i theta/sqrt(m))²].
```
Its first logarithmic derivative at theta=0 is cubic
in xi near zero by the transverse cancellation. The second
logarithmic derivative is
```
  (2/m) ∑_i (k²-xi_i²)/(k²+xi_i²)².
```
Thus the multiplier Q of S''(0)-(2/k²)S0 between the
endpoint weights is M0 times
```
 -(6/(m k⁴)) ||xi||² + O(||xi||⁴)
```
at zero (the square of the first log derivative is
O(||xi||^6)). Globally |Q|<=C(1-M0): this follows
from the local expansion and bounded multipliers away
from zero. Uniformly as k→1/2, the ratio Q/(1-M0)
tends to -24/m at zero, since
1-M0=k^-2 ||xi||²+O(||xi||^4).
By the kinetic energy convergence and tail control,
```
 <phi,(S''(0)-(2/k²)S0) phi>/h² -> -(24/m) K0,
```
where K0 is the continuum ground kinetic energy
4∫|∇psi|². The mixed errors replacing the two phi by
g,f are O(h³), by the multiplier relative bound,
Cauchy–Schwarz in the D form and the error energy O(h^4).
Changing S^(j) to A^(j) also costs O(h³).
For the continuum operator -4 Δ+V, scaling its normalized
ground trial spatially by a dilation gives the virial
identity potential energy=2K0: the dilation's Rayleigh
quotient is t² K0+t^(-1) potential and is minimized at
t=1. Thus K0=E0/3 and
```
 <g,(A''(0)-(2/k²)A(0)) f>/h² -> -8 E0/m .
```

## 2. The resolvent correction is smaller than h²

The ordinary norm O(h^-2) of the reduced resolvent by
itself is not enough at this order. Instead use
the D-energy norm and its dual. If M1 is the first
tilted multiplier, then
```
 |M1| <= C(1-M0),
 |M1|²/(1-M0) = o(1-M0) as xi->0.
```
The first inequality is global by boundedness and the
cubic cancellation, and the second follows from the
same cancellation and quadratic loss. For arbitrary test
r the kinetic Cauchy–Schwarz inequality therefore bounds
|<r,S'(0)phi>| by
```
 [∫ |M1|²/(1-M0) |hat(w phi)|²]^(1/2) ||D^(1/2)r||.
```
The square bracket is o(h²): split original frequencies
near and away from zero and use the strong kinetic
energy conclusion. For input f-phi the same bound
with the global relative estimate gives O(h²) in the
dual norm. Also ordinary operator errors O(h³) paired
against r cost O(h²) in that norm since D>=c h².
Therefore
```
 ||D^(-1/2) A'(0) f||=o(h),
 ||D^(-1/2) A'(0)* g||=o(h),
```
using the skew-adjointness of S'(0) for the adjoint case.

The reference positive operator
`L0=lambda0-S0+h² P0` is comparable as a form to D:
on the ground vector both terms are of order h²,
and on the other spectral subspace the gap and
1-lambda0=O(h²) give this comparability. Now
`L=lambda-A(0)+h² P` differs from L0 by O(h³) in
ordinary norm. In energy-normalized coordinates,
D^(-1/2) (L-L0) D^(-1/2) is O(h), so the normalized
perturbed inverse is bounded, i.e.
`||D^(1/2) L^(-1) D^(1/2)||=O(1)`.
The perturbation argument does not require L to be
self-adjoint. Global sign symmetry gives
<g,A'(0) f>=0, so L^(-1) agrees with the reduced
resolvent acting on A'(0) f. Therefore the usual
second Perron derivative resolvent term is o(h²) by
the two dual bounds. This estimate is the extra
step beyond the endpoint variance convergence.

## 3. Read off the variance

At fixed a the logarithmic second Perron derivative
is the stationary center variance (as proved in the
endpoint result), and the first derivative is zero.
With <g,A(0) f>=lambda and lambda→1, the preceding
steps give
```
 sigma(a)^2 = 2/k² - (8 E0/m) h² + o(h²).
```
The difference 2/k²-8 is O(a)=o(h²), proving the
announced formula. E0 is strictly positive since
the continuum transverse potential confines and
the kinetic form is nonnegative; a nonzero normalized
state cannot have zero kinetic and potential energy.
In particular the correction coefficient is
strictly negative for every fixed shorter profile.
This is not a convergence rate in a simultaneous
height or finite-time limit.
