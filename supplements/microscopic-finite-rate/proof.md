# Fixed-cap stability from a normalized analytic path transfer

Fix a nonempty finite list B of magnitudes bounded by R and c>0.
Let p_(+d),p_(-d)>=0 sum to one over d and signs, and let
s_d=p_(+d)+p_(-d), eta_d=(p_(+d)-p_(-d))/2. Put epsilon=1/L
and T=c epsilon. The true (unrestricted line) time-capped
extinction root r_T at rates L p has normalized pressure
Phi=log(r_T/T). For p in the whole simplex we prove

    Phi(c,epsilon,p) = P_c(s) + epsilon F_1(c,s)
                     + epsilon^2 F_2(c,s,eta) + O_c,B(epsilon^3),

locally analytic in epsilon and p near epsilon=0, with uniform
remainders and bounded derivatives of fixed order on the real
simplex. P_c is the [limiting recovery-time pressure](../microscopic-jump-extrema/proof.md).
F_1 is independent of eta. F_2 is even under simultaneous reversal
of all eta and has total degree at most two in them. In particular
directional response is quadratic at order epsilon^2 and there is
no assertion of an individual-coordinate reflection or its sign.

## 1. Gauge and normalization

For an odd path x from occupied to vacant on time [0,1], let
O(x) be its occupied duration, D(x,y) the duration on which
two paths disagree, and k(x) the number of births. Dividing
a path-integrated extinction probability on n initially occupied
sites by T^n leaves each local birth insertion with a factor
epsilon c^2 times the normalized incoming propensity. Indeed a
path with k births has 2k+1 flips, with each paired birth-death
contributing T^2 L=epsilon c^2 after normalization by T.
The recovery holding factor at a site is exp(-epsilon c O(x)).
At each internal unordered edge joining i and i+d the integrated
birth holding exponent is
c[s_d D(x_i,x_(i+d))/2+eta_d(O(x_i)-O(x_(i+d)))].
The sum of the signed terms of each distance telescopes into at
most 2d endpoint durations. Exterior missing sites may simply
be set to zero in the restricted interval. Their only impact
on this holding-factor comparison is a bounded endpoint factor.
For real p and fixed c the overall change is bounded above and
below uniformly in n, so the per-site pressure equals that of
the gauged model with symmetric edge weight
exp(-c s_d D(x_i,x_(i+d))/2).
The birth propensity at a birth time beta is still
sum_d [p_(+d) x_(i-d)(beta-) + p_(-d) x_(i+d)(beta-)].

The transfer uses S=2R path coordinates and centers each local
weight when all R neighbors on either side are present. Split
the symmetric incident bond energy equally between endpoints.
The resulting bounded local weights, like the original
[finite-range path transfer](../finite-range-transfer/proof.md),
define an analytic bounded shift-integral operator K on the
finite path-reference space in a complex neighborhood of
(epsilon=0,p real). The path-count reference scale can be held
fixed because the geometric birth factor is small in this
neighborhood; each birth multiplies by a bounded propensity
and the holding exponential is bounded independently of flip
count. K^S is Hilbert-Schmidt. For epsilon>0 the per-site
pressure on finite restricted intervals is the true line
pressure by the restricted-versus-unrestricted bound in that
transfer result, or by suppressing the outgoing jumps and
bounding their probability with exp(-JT), independent of n.
The endpoint gauge and boundary splitting do not change it.

There is a nonzero isolated simple leading eigenvalue at epsilon=0.
To check it without assuming positivity on birth paths, let P
project the memory onto tuples consisting entirely of one-flip
paths. At zero each evaluated center is necessarily one-flip.
In n steps the evaluated centers are R+1 through n+R.
At every shift between steps S and n-S (when n>=2S) the whole
memory window lies in these centers. Thus exactly at zero
one has the operator identity
K^n=K^S P (PKP)^(n-2S) P K^S,
where the middle acts on the one-flip subspace. The one-flip
compression has a strictly positive continuous kernel after S
steps. It is the usual finite-memory recovery-time transfer,
possibly with symmetric splitting of edge weights; splitting
leaves finite-volume exponents unchanged up to bounded endpoint
weights. Its leading eigenvalue is exp(P_c(s)), simple with a
gap. Sandwiching its leading rank-one term in the identity
does not annihilate it: on the all-one-flip input and output
windows separated by S steps, every path occurring in these
S steps is necessarily one-flip, and PK^S P=(PKP)^S.
It follows that K^n has a nonzero leading rank-one term with
an exponentially smaller remainder, proving the claimed simple
leading eigenvalue and gap for K. The boundary integrals at
epsilon=0 have positive contraction with that term since their
one-flip restrictions are strictly positive. Analytic spectral
perturbation therefore gives analytic local convergence of the
normalized log gauged partition, with all Taylor coefficients.
Compactness of the simplex gives uniform neighborhoods and
derivative bounds for fixed c,B. The same argument is jointly
analytic locally in c, including near c=0.

## 2. The first correction and directional degree

After gauging, directions enter only in the birth factors.
A term at order epsilon^j has total birth number at most j:
its coefficient is a polynomial of total degree at most j
in eta at fixed s. Taking the log does not increase this bound,
since the zero-order coefficient is eta independent. Analytic
per-site convergence passes this polynomial degree to the limit.
Spatial reflection sends eta to -eta and leaves the pressure
unchanged. Hence F_1 is direction independent, and the part
of F_2 differing from eta=0 is precisely a homogeneous quadratic.

A useful complete formula for F_1 comes from the one-birth
defect. Let E_{c,s} denote the infinite-volume finite-range Gibbs
law of the one-flip times U_j, with pair interaction
c s_d |U_i-U_(i+d)|/2 (it is the unique transfer state by the
positive spectral gap). Write x_u for the one-flip path dying
at u, and y for the three-flip path with death times alpha,gamma
and birth time beta, where 0<alpha<beta<gamma<1. Then

    F_1(c,s) = -c/2 + c^2 E_{c,s} integral [
      exp(-c sum_{d,|j|=d} s_d [D(y,x_(U_j))-|U_0-U_j|]/2)
          sum_d s_d 1_{U_d>beta} ] d alpha d beta d gamma.

Indeed in the all-one-flip sector insert recovery holding
-c U_0 at one site, whose mean is -c/2 by the global reflection
of recovery times U_j -> 1-U_j. In the other first-order term
one replaces a single one-flip path by a three-flip path and
thereby multiplies each incident bond by its displayed ratio.
Integrating also the old reference coordinate apart from the
ratio precisely cancels its old bonds; thus keeping it inside
the expectation gives the correct change of site measure.
Spatial reflection makes the expectation with each signed
neighbor equal to the opposite one, yielding s_d. Boundary
defects vanish after dividing by n, by uniform interior transfer
convergence away from the boundaries, and the analytic convergence
already justifies passing the derivative. At c=0 the one-flip
law is product uniform and the defect expectation is
integral (1-beta) = 1/12, so F_1=-c/2+c^2/12+O_B(c^3).

## 3. A unique corrected optimizer for magnitudes

For each orientation split alpha_d in [0,1] set
p_(+d)=alpha_d s_d, p_(-d)=(1-alpha_d)s_d. Holding alpha fixed,
Phi is a function of s. The [strong convexity bound](../microscopic-profile-convexity/proof.md)
for P_c and the uniform analytic derivative estimates imply that
Phi is strongly convex in s for all sufficiently small epsilon,
uniformly in alpha. Thus each fixed split has exactly one
minimizer in the magnitude simplex. The split-independent
P_c+epsilon F_1 likewise has a unique minimizer s_corr(epsilon).

For completeness, if f is m-strongly convex on a simplex and
g is differentiable with ||grad g-grad f|| uniformly at most d,
a minimizer x of f and a minimizer y of g satisfy
m||x-y||^2 <= <grad f(y)-grad f(x),y-x> <= d ||x-y||.
The second step uses both minimizing variational inequalities;
no interior assumption is needed. Here d=O(epsilon^2) by the
uniform expansion, so every minimizer of Phi for a fixed split
is within O(epsilon^2) of s_corr. Compactness yields a joint
minimizer over (s,alpha); each of its possible magnitude vectors
is itself a minimizer at its chosen fixed split, so the same
conclusion holds for every joint minimizer. This does not imply
uniqueness of the full directional optimizer. Likewise
s_corr is within O(epsilon) of the unique limiting optimizer.
If the latter is interior (as it is for sufficiently small c),
the corrected magnitude vector has the usual implicit-function
first derivative: minus the inverse of the tangent Hessian of
P_c applied to the tangent gradient of F_1 at the limiting
optimizer. This also describes the first-order displacement
of every joint minimizer, independently of its directions.

Only fixed finite B and fixed c are involved. No assertion is
made about uniformity as c increases, the eventual extinction
root, a critical rate, or physical spreading.
