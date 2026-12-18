# Diffusive finite-height cap coefficient for an arbitrary finite jump support

Fix nonnegative magnitude weights of sum one on a finite nonempty
set B. First divide all active magnitudes by their common gcd,
which leaves the per-vertex root unchanged by decomposition into
independent residue classes. Let R=max B after this reduction.
Write H_c for the limiting recovery-time root on height box
[0,c] and Lambda=lim_c H_c. We construct a stationary transverse
block chain whose orthonormal center's additive increment h has
strictly positive, finite long-run variance sigma^2 per block.
Then

    lim_{c -> infinity} c^2 log(Lambda/H_c)
       = pi_math^2 sigma^2/(2 R^2).

The statement is for each fixed profile. The directions do not
enter the limiting recovery-time model. When R=1 the transverse
space is a point and the ordinary increment variance is 8,
recovering the scalar coefficient 4 pi_math^2.
The argument generalizes the two-jump Brownian coefficient
without requiring a uniform Doeblin minorization over all
transverse starting states.

## 1. Block kernel, Perron state, and additive invariance principle

Group R consecutive heights into a block X; for the next
block Y, put each internal magnitude-bond energy half in its
left and half in its right transfer, and include each cross-edge
energy once. Thus the one-block transfer is exp(-E(X,Y)),
with E a positive sum of height differences in absolute value.
The endpoints of a free chain have bounded positive compensators
on each fixed cap. Let x=sum_i X_i/sqrt(R) be the orthonormal
center and z its perpendicular projection, and similarly put
y=x+h, z' for Y. The change of coordinates has Jacobian one,
and E(X,Y)=E(z,z',h) by common-height translation invariance.

The graph of positive costs on two adjacent blocks is connected.
The R edges joining equal residue indices link the two copies
of each residue; after contracting them, all jumps in B give
the usual Cayley graph on residues modulo R, connected by the
gcd reduction. Thus the zero set of E is only common-height
translations. Once the initial center is zero, homogeneity and
compactness of the unit sphere give
E>=c0(||z||+||z'||+|h|) with c0>0 (fixed profile). Put

    A(z,z') = integral exp(-E(z,z',h)) dh.

This is a continuous, everywhere positive Hilbert-Schmidt
kernel on the transverse Euclidean space. Its compact positive
operator has strictly dominant simple eigenvalue lambda_b>0,
positive continuous right and left eigenvectors f,g normalized
by integral fg=1, and
||(A/lambda_b)^q - f tensor g|| <= C theta^q (theta<1).
Here f tensor g maps v to f times its inner product with g.
The vectors have exponential upper envelopes by the kernel
bound and their eigen-equations, and positive minima on each
compact set. Define the marked probability transition

    P(z,dz' dh) = exp(-E(z,z',h)) f(z')/(lambda_b f(z)) dz' dh.

The transverse chain is stationary under pi(dz)=f(z)g(z)dz.
The full stationary marked law has exponential moments of
z,z',h by the coercive energy and exponential eigenvectors.
It is invariant under (z,z',h)->(-z,-z',-h), since kernel
symmetry and Perron simplicity make f,g even, so the increment
has mean zero.

Stationary past/future events separated by q blocks have
covariance O(theta^(q-1)). Indeed condition on the two
transverse endpoints of the separating segment; the two
conditional probability functions have values in [0,1], and
the difference of the joint expectation from product is a
matrix element of (A/lambda_b)^(q-1)-f tensor g between
those bounded functions times g and f. This proves strong
mixing, including the increment marks, and ergodicity.
If g_1(z)=E[h_1|Z_0=z], the series
h_0=sum_{j>=0} P_z^j g_1 converges in L^2(pi):
truncate the future h whose conditional mean is in question
at a level growing geometrically in j, use the above mixing
bound on its bounded part and exponential tails on the rest
to obtain geometrically decaying L^1 conditional norm.
The L^p norms for any fixed p>2 are uniformly bounded by
conditional Jensen; interpolation gives L^2 decay. This
constructs the Poisson solution (I-P_z)h_0=g_1.

Now D_j=h_j+h_0(Z_j)-h_0(Z_(j-1)) are stationary square-
integrable martingale differences, and their variance
sigma^2 is strictly positive because even conditional on
(Z_(j-1),Z_j), h_j has an everywhere positive continuous
density. Additive sums of h_j differ from the martingale
sum by endpoint values of h_0. The square-integrable
martingale invariance principle applies: ergodicity gives
the scaled conditional variance sums, Lindeberg follows
from square integrability, and the maximum of the
stationary endpoint remainders over O(c^2) times divided
by c goes to zero by the L^2 tail union bound. This yields
Brownian center increments of variance rate sigma^2 on the
c^2 time scale. In addition max ||Z_j||/c goes to zero over
this time scale by the exponential stationary tails.
This definition is also the long-run variance of the sums,
by the martingale decomposition and the bounded L^2 endpoint
norms.

Both conclusions are uniform over transverse starts z in
each fixed compact set. Indeed the q-step transverse
transition relative to pi differs in total variation by
O_K(theta^(q-1)) there: use the L^2 row A(z,.) uniformly
bounded on the compact set, apply the spectral expansion to
the remaining q-1 steps, then multiply by f and divide by the
positive minimum of f(z). Couple to a stationary chain
after large fixed q. The first such q steps have uniformly
tight increments and relative states on the compact set
(by coercivity and telescoping the f factors in their path
density), so they are negligible after dividing by c.
Let the coupling error go to zero after the large-c limit.
The reversed marked transition has the same properties and
the same diffusivity (reverse the signed center increments
in stationary blocks). This applies independently on each
fixed compact set; no arbitrary-start Doeblin assertion is
made.

## 2. Identify the cap operator and lower-bound its radius

Let U be the unrestricted block kernel exp(-E)/lambda_b on
(center, transverse) coordinates with Lebesgue measure.
Calling it normalized does not signify it is itself Markov;
the conjugation by f gives P. Kill U whenever any block
height is outside [0,c]; write U_c for this killed
operator, so rho(U_c)=H_c^R/lambda_b. This follows from
the positive block kernel and the nonzero positive
boundary overlap on the bounded cap domain. The positive
unrestricted kernel will also give rho(U_c)<=1 below.

For fixed rescaled t>0 take m=floor(t c^2). Fix a center
anchor interval J contained strictly in (0,sqrt(R)),
and then fix a positive margin epsilon so J lies inside
(epsilon,sqrt(R)-epsilon). The initial cap centers in
cJ and transverse z in compact K are permissible for
large c. By the invariance principle, the probability of
the center staying in the margin up to m and ending
in cJ tends uniformly over these starts to the
corresponding Brownian probability, which has a positive
minimum L_epsilon(t) on J. The maximal relative height
displacement is o(c) in probability, so imposing that
extra condition keeps all individual heights in the cap.
The Brownian running extremes and terminal position have
no atoms at the tested thresholds, permitting these
event comparisons. The terminal transverse distribution
is uniformly close to pi on K. Choose K sufficiently
large that pi(K^c)<delta, for any fixed delta in
(0,L_epsilon(t)); then additionally require return to K.
The resulting probability is at least
L_epsilon(t)-delta-o(1), for each fixed t,K.

Iterate these anchor returns using the killed Markov
kernel. Its radius, equal to rho(U_c) by bounded
similarity on the compact cap domain, is at least
(L_epsilon(t)-delta-o(1))^(1/m). Let c grow, then
delta tend to zero, then t grow. The Brownian
Dirichlet kernel on the margin interval of length
sqrt(R)-2 epsilon gives rate
pi_math^2 sigma^2/[2(sqrt(R)-2 epsilon)^2].
Finally let epsilon tend to zero. This provides the
upper bound pi_math^2 sigma^2/(2R) on
limsup c^2 log(1/rho(U_c)).

## 3. Upper-bound the cap radius without uniform initial coupling

We work in unweighted L^2 of center and relative coordinates
for operator bounds. If a positive translation-invariant
center kernel is raised to a power, the L^2 norm in the
center of its result at a given z is bounded by applying
its integrated relative kernel to the vector of input
center norms, by Minkowski and translation isometry.
Consequently ||U^q|| is bounded uniformly by
||(A/lambda_b)^q||, and similarly ||U_c^m|| is uniformly
bounded by unit-kernel domination for these powers.
In particular rho(U_c)<=1.
Also the norms of U^q(1-Q_K) and (1-Q_K)U^q,
with Q_K the coordinate projection to z in K, are bounded
by the corresponding relative norms. In the limit q->infty
their limsup is at most
||f|| ||1_(K^c)g|| and ||g|| ||1_(K^c)f|| respectively.
These go to zero as K grows.

Take q=floor(c), so q=o(c^2) but tends to infinity.
By positive kernel comparison
U_c^(m+2q) <= U^q U_c^m U^q. Split the middle transfer
with Q_K on both sides, and bound the two positive tail
terms (counting a doubly omitted term twice is harmless)
by the preceding relative tail norms times the uniform
power norms. It remains to bound
||U^q Q_K U_c^m Q_K U^q||. For this use the natural
weighted space of functions with density g/f times
Lebesgue. The conjugation by f is unitary from
L^2(center x pi) to this weighted space. Under it
U_c^m is the killed P kernel. Its restriction by Q_K
has weighted norm at most the square root of the
product of its maximal row mass under P and its maximal
row mass under the reversed P (Schur test).
On K both survival bounds converge in limsup to at
most U(t), the maximal Brownian survival over
[0,sqrt(R)] for rescaled time t: any admissible sequence
has its center in that interval. Uniformity follows by
compactness of the rescaled starting center and the
earlier compact-start invariance principle, for both
time directions.

Now Q_K U^q maps unweighted L^2 to the weighted space with
norm at most ||g||+o_K(1). Indeed the mixed center-norm
inequality bounds it by Q_K (A/lambda_b)^q into
L^2(K,g/f); its leading rank-one norm is
||f 1_K||_(g/f) ||g|| <= ||g|| because integral fg=1,
and the weight is bounded on K for the spectral error.
Likewise Q_K (U^*)^q maps into the reciprocal weighted
space with norm at most ||f||+o_K(1). In the bilinear
pairing these two outer bounds surround the weighted
middle Schur bound. In particular the multiplicative
constants on U(t) are independent of K; this removes
the loss that a direct comparison of unweighted
transition probabilities on a large K could produce.
It follows that

    limsup_{c->infty} ||U_c^(m+2q)|| <= ||f|| ||g|| U(t),

after taking K->infty in the tail estimates, with t fixed.
Use the radius bound and m/c^2->t. Then let t grow, using
the Brownian Dirichlet sine kernel with interval length
sqrt(R); the constant ||f||||g|| disappears after
logarithm and division by t. This gives the matching
liminf pi_math^2 sigma^2/(2R) for the block deficit.

The lower bound also gives rho(U_c)->1, so Lambda is
lambda_b^(1/R). Dividing the block coefficient by R
proves the theorem. The fixed-profile result transfers
to the true microscopic logarithmic deficit for joint
c->infinity, c^4/L->0 by
[the profile-uniform duration comparison](../microscopic-simultaneous-cap/proof.md).
This final transfer still has T=c/L->0.
