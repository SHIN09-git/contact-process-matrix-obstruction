# Quantitative endpoint asymptotics for the parity crossover

Use E_square(alpha) and E_rel(alpha) from
[the square/Airy crossover theorem](../microscopic-parity-crossover/proof.md).
Write G(alpha)=(E_square(alpha)-E_rel(alpha))/2 and let
a_Airy>0 be the absolute first negative zero of Ai'. Then

    G(alpha) = 4 pi_math^2 - a_Airy alpha^(2/3)
                 + (1/6-5/(8 pi_math^2)) alpha + O(alpha^2)
                   as alpha -> 0+,

and

    G(alpha) = pi_math^2 + Theta(alpha^(-1/3))
                   as alpha -> infinity.

In particular G(alpha)>pi_math^2 at every finite alpha>=0.
No monotonicity of the entire crossover graph, nor an exact
coefficient of the large-alpha correction, is asserted.

## 1. Weak coupling

On the unit square the perturbation |x-y| is bounded, and
the first Dirichlet eigenvalue at alpha=0 is simple.
Analytic eigenvalue perturbation gives its first derivative
as the expectation of |X-Y| for independent variables
with density 2 sin^2(pi_math x) on (0,1). Its distribution
function is F(x)=x-sin(2pi_math x)/(2pi_math). The expectation
of the absolute difference is 2 integral_0^1 F(x)(1-F(x)) dx.
Expanding gives 1/3-5/(4pi_math^2). Combine the first
eigenvalue Taylor expansion with the exact relative energy
2 a_Airy alpha^(2/3), and divide by two.

## 2. A strengthened lower bound at any coupling

In center/difference coordinates u=(x+y)/2, v=x-y, the
kinetic terms are -2 d_u^2 and -8 d_v^2. At fixed v the
center coordinate has Dirichlet interval
(|v|/2,1-|v|/2), so its first energy is at least

    2 pi_math^2/(1-|v|)^2 >= 2 pi_math^2 + 4 pi_math^2 |v|.

By integrating this inequality and then enlarging the
relative coordinate domain to the real line at each u,
the variational principle gives

    E_square(alpha) >= 2 pi_math^2 + E_rel(alpha+4 pi_math^2).

Its difference with E_rel(alpha) is strictly larger than
2 pi_math^2 for finite alpha, and the additional positive
term is asymptotic to
(16 pi_math^2 a_Airy/3) alpha^(-1/3), using E_rel's
exact fractional power. This is an explicit lower bound
on the unhalved gap correction; it need not be an exact
asymptotic coefficient of that correction.

## 3. A boundary-adapted upper bound without a logarithm

Set eps=alpha^(-1/3) and let psi_alpha(v) be the normalized
relative ground state. By Airy scaling its fixed absolute
moments are O(eps^j) in degree j and its tail outside any
fixed positive radius decays faster than a power of eps.
Use the normalized sine s(u)=sqrt(2) sin(pi_math u), and
choose a Lipschitz cutoff chi that is zero on [0,1/2]
and one on [1,infinity). Let eta(v) be a fixed smooth even
cutoff equal to one on |v|<=1/8 and zero at |v|>=1/4.
On (0,1) times the relative line form the trial shape

    F(u,v)=s(u) eta(v) chi(u/|v|) chi((1-u)/|v|),

with value s(u) at v=0. Then psi_alpha(v) F(u,v) vanishes
on the diamond boundary and belongs to H^1_0 there.
For instance the derivative estimates below are square
integrable on either side of v=0, the traces across zero
agree in L^2, and the function vanishes outside the diamond.

For fixed |v|<1/4 the two boundary strips have width at
most |v|, each with |s|=O(|v|) and |s'|=O(1).
Thus loss of squared center norm from 1 where eta=1 is
O(|v|^3), and the center derivative squared energy grows
from pi_math^2 by at most O(|v|). The additional relative
derivatives from chi are O(1) on their strips, because
their chain-rule factor O(1/|v|) is multiplied by
s=O(|v|); their squared integral over u is O(|v|).
The fixed eta derivative terms are supported in the
superpolynomial relative tail. It follows that the trial
norm squared is 1-O(eps^3) and that, after subtracting
the relative ground energy, its numerator is at most
2 pi_math^2+O(eps). For this last subtraction use the
ground-state transform exactly:

    form(psi_alpha F) - E_rel ||psi_alpha F||^2
       = integral psi_alpha(v)^2 [2|partial_u F|^2
                                     +8|partial_v F|^2] du dv.

It follows by integration by parts from the relative
eigen-equation; the boundary cutoffs or standard density
in H^1 justify the calculation. Dividing by the norm
proves E_square-E_rel <=2 pi_math^2+O(alpha^-1/3).
This matches the lower bound in order and completes the
strong-coupling asymptotic claim.

These are limits of the continuum crossover energy. They
are not a uniform error estimate in a second microscopic
rate, and do not assert a physical or eventual-time result.
