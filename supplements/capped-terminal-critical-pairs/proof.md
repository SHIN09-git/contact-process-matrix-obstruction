# Critical square-root close pairs under fixed-cap conditioning

Use the abstract finite-range model and exact terminal insertion
of [the terminal layer theorem](../capped-terminal-poisson/proof.md).
Fix T>0, γ>0, set Delta=γ/sqrt(n), t=T-Delta, and
use padding M=ceil(C log n/log log n) as in the
[growing terminal window theorem](../capped-terminal-poisson-mesoscopic/proof.md).
Relative padding changes the conditioned path law by o(1).
Let d_2,d(T)>0 be the two-site normalized insertion coefficient
for marks at positions i,i+d in the bulk at terminal time T.
Concretely, retain the two even-terminal path coordinates in
one bounded-length transfer block at that fixed d; its scalar
between Perron vectors, divided by the ordinary powers of r_T,
is d_2,d, just as the one-site scalar is d_1=κ_T. The two-site
block need not factor because the two positions stay at
fixed separation. Strict positivity follows from a one-flip
environment with the specified even paths making no flips.

## 1. A small fugacity transfer

At time t let Z_(n,M)(t,z)=E[z^|X_t|] in the padded process.
Allow both odd and even terminal paths at every initially full
site, assigning a factor z for the even paths; use the
corresponding reversed parity convention in initially empty
padding. The bounded finite-memory transfer is analytic
in z near zero. At z=0 only the odd terminal sector is
used at each central site, so the same nonzero spectrum as
the original transfer follows by taking sufficiently many
powers: their central memory contains only evaluated odd
paths, and leading projections agree under the compression.
Thus the top λ(t,z) is simple with a uniform local spectral
gap near (T,0). For z≥0 this is the leading positive
root by perturbation and positive overlaps. The two
boundary vectors in the same local complex neighborhood
have norms O(D^M). Consequently
```
 Z_(n,M)(t,z)=λ(t,z)^n[C_M(t,z)+O(D^M θ^n)].
```
The leading coefficient at z=0 is bounded below above zero
uniformly near T by the usual relative padding comparison.
Analyticity in a fixed z-neighborhood bounds its derivative
by O(D^M). Thus throughout z=O(n^-1/2) it differs from
C_M(t,0) by o(1). In particular if z1,z0 are such fugacities
and z1-z0=O(1/n), their partition ratio is O(1).

Under the tilted law with density z^|X_t|/Z on padded
trajectories, insert marks at any fixed number v of sites
by enforcing an even-terminal path there (or odd in padding),
with factor z at each. After factoring out these z's the
bounded transfer insertion argument gives a joint occupancy
bound O_v(z^v) if all marked sites are in the bulk at
distance at least ell=ceil(C_1 log n) from the ends, and
O_v(D_1^M z^v) otherwise. For groups separated by ell in the
bulk, their projection scalars multiply with an exponentially
small error: divide each ordinary gap by λ(t,z)^gap and
use its projection plus O(θ^gap), as in the terminal and
mesoscopic proofs. The projection scalar of a fixed motif
converges to its z=0 scalar at T by analyticity. These facts
give E_z|X_t|=O(sqrt(n)), expected occupied pad sites o(1),
and expected occupied pairs within a fixed jump range O(1).
Only fixed v<=2 is used for these three bounds.

## 2. The actual conditional state is close to the small fugacity tilt

Set q=1-e^-Delta and
`q0=(1-e^(-(1+L)Delta))/(1+L)`.
These are O(n^-1/2), differ by O(1/n), and
q0 sqrt(n)→γ. Given the state S of size m at t, every
site in S must experience its own first recovery by T.
To bound continuations with a birth and extinction, use the
first effective birth, whose source before it occurs is
in S. Its target must recover **after** that birth.
Condition on the first recovery of each member of S
being in the window, and on those first times. If a
target from S is vacant at the first birth it has
already made its first recovery; its later recovery
increments are independent, with probability <=Delta
of a recovery following any candidate arrow. For a
target outside S the same bound holds without conditioning
its clock. Union bound over all proposal arrows from S
(the expected count <=L m Delta under the conditioned
first recoveries, since arrows are independent) gives
```
 P(empty by T and at least one birth | S) <= q^m L m Delta² .
```
Thus after integration its mass divided by Z(t,q0) is
O(Delta² E_q m)=o(1), using the bounded partition ratio.

The no-birth continuation has exact weight q0^m times
```
 E exp[∑_(i∈S)(L-L_i)s_i
              +∑_(i,j∈S) λ_(j-i) min(s_i,s_j)] ,
```
where s_i are independent on [0,Delta] with density
e^(-(1+L)s)/q0, and L_i is the outgoing rate in the
padded graph. Indeed the density of first recovery
and no births is the independent unit-recovery
density times exp of the integrated negative effective
birth hazard, which equals the independent −L sum
of occupied durations with the indicated corrections.
The exponent is nonnegative, and bounded by a
constant times Delta times the number of occupied
fixed-range pairs plus occupied boundary sites.
On the good configurations where those counts are
<=n^(1/8) its exponential tends uniformly to 1.
On their complement, the cap probability is bounded
by q^m, and the relative total mass is o(1) by the
tilted q expectation bounds and bounded partition ratio.
Therefore the tilted q0 law is within o(1) in TV
of the true cap-conditioned state at t, and births
in the terminal window have vanishing probability.
The recovery locations in that window thus agree
with S with probability tending to one. No claim
about the exact time-mark law at this critical scale
is needed here.

## 3. Critical pair counts

For fixed distinct positive distances d, let
N_d=∑_(i=1)^(n-d) 1_{i,i+d∈S}. In a mixed factorial
moment with a total of m pair objects, the leading
terms are m distinct pairs separated from one
another and the boundary by ell. Their number is
n^m(1+o(1)); the leading tilted insertion
probability is q0^(2m) times the product of their
d_2,d(T) factors, with relative o(1). Thus these
terms yield the desired product of (γ² d_2,d)^order.

For completeness, group other selected pair objects
by distances <=ell plus the largest fixed d. If
there are c groups, their positions are counted
by O(n^c polylog(n)^m). A group with a single pair
uses two distinct vertices. Any group with at
least two distinct pair objects uses at least
three vertices: the factorial moment forbids
duplicates for the same d, and different positive
distances cannot specify the same two vertices.
Thus if any group is nonsingleton there are
v>=2c+1 distinct occupied sites, and the tilted
bound O(D_1^M q0^v) makes its total contribution
at most n^-1/2+o(1) times a fixed polylog factor.
Groups near the boundary cost an independent power
of n in placement and likewise vanish. All mixed
factorial moments therefore converge to those of
independent Poisson counts. The Poisson vector is
moment determinate; bounded higher factorial
moments give tightness and identify every
subsequential limiting distribution. The tilted
TV comparison transfers this joint law to the
true terminal recoveries.

## 4. Detect a non-independent pair intensity at small T

Rescale path times to [0,1] near T=0. After factoring
T for each unmarked full site, the zeroth-order
paths for unmarked sites have exactly one recovery
at a uniform time U, while a marked site has
no flips and remains occupied (equivalently U=1
for holding durations). Every extra birth requires
an extra matching recovery and costs order T²,
including at a marked site. The normalized
fixed-motif transfer is analytic also at T=0:
the all-single-flip (or no-flip at marked sites)
operator is the constant-weight shift-integrator,
with simple nonzero top eigenvalue after a full
memory shift. This is the same zero-order
normalization as the first/third jet calculation.
Therefore the first derivative of the finite
motif ratio is obtained from the order-T holding
insertion evaluated at independent uniform
unmarked times, and the bulk projection ratio
inherits that coefficient by locally uniform
analytic transfer convergence.

In the logarithm of the dimensionless ratio
d_2,d(T)/d_1(T)^2 all additive single-site
holding changes cancel. The only first-order
interaction that sees both marks is the edge
between them, if distance d is present.
After telescoping signed directional holding
terms its coefficient is r_d/2 times |U_i-U_j|.
The expectations with zero, one and two marked
endpoints are respectively 1/3, 1/2, 0.
Thus the connected change in mean holding on
that edge is (r_d/2)(0-2(1/2)+1/3)=-r_d/3.
The minus exponential gives log-ratio derivative
+r_d/3. As d_1=κ_T, this proves the formula.
No other edge has both marked endpoints.

In particular at a fixed sufficiently small T
with r_d>0, the independent spatial-grid Poisson
(or independent Bernoulli with leading occupation
probability κ_T γ/sqrt(n)) gives the different
pair-count parameter γ² κ_T², by the same elementary
pair factorial moment calculation. A bounded test
such as whether that pair count is zero then
separates the limiting laws, so TV cannot tend to
zero at this scale, even after forgetting duplicate
grid locations. No claim is made about which
distances distinguish every possible parameter at
arbitrary T.
