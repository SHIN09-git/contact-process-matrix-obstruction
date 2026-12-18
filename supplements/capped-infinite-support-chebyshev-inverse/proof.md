# Exploit analytic short-time data rather than a shrinking single cap

The abstract integer-line rates satisfy total mass L<=M,
where M>0 is a known fixed bound. Let a_S(t) be the empty-by-t
probability from a finite occupied seed set S. We use only
|S|<=3. Let r_j and b_j be the unsigned and signed magnitudes
as in [the infinite-support inverse](../capped-infinite-support-finite-probes/proof.md).
Fix a target true unsigned sequence r^* with infinitely many
positive magnitudes and finitely many desired signed coordinates.
The finite row certificates in that earlier result supply a
design whose constants can depend on r^*, uniformly over
admissible biases with exactly that unsigned sequence.

## 1. Uniform analyticity of these raw probabilities

On states having at most |S|+j sites after j generator steps,
the absolute row sum is at most 2(1+M)(|S|+j). Thus the
continuation coefficient at power k in a_S is bounded by
`[2(1+M)]^k binom(k+|S|-1,k)`, for a nonempty S.
Summing on the disk of radius rho=1/[4(1+M)] gives
the bound 2^|S|<=8. To identify the continuation
with the real probability near zero, first use the
finite restricted-clock generator expansion, with these
uniform bounds. Truncating the jump set and enlarging the
spatial box converges by the same absolutely summable
path/generator argument used in the jet calculation.
The matched real probability continues analytically on
this disk. Equivalently the power series coefficients
are uniformly controlled there by the resulting standard
Cauchy bound. Take t0=rho/2 throughout; it does not shrink
with the noise level.

## 2. Endpoint interpolation with no Lebesgue loss

Let n>=p>=1 and take n+1 Chebyshev–Lobatto nodes,
ordered increasingly, on [0,t0]. They include zero,
where a_S(0)=0 is known exactly for nonempty seeds.
For the pth derivative at zero, let w_j be the
differentiated Lagrange weight of node j (0<=j<=n).
These weights alternate in sign, namely sign(w_j)=(-1)^(j-p).
For j=0, expand the product of (1-t/t_i), giving
sign (-1)^p. For j>0 there is a factor t and the
remaining positive roots are the other positive
nodes; the numerator coefficient at t^p has sign
(-1)^(n-p), and the Lagrange denominator sign
(-1)^(n-j). This proves alternation including p=n.
The polynomial T_n(2t/t0-1) alternates its values
±1 at exactly these nodes, so the weight sum norm is
the absolute pth derivative of this polynomial:
```
 W_p=∑|w_j|=(2/t0)^p
       n²(n²-1²)...(n²-(p-1)²)/(2p-1)!! = O_p(n^(2p)).
```
The derivative formula follows by repeatedly
differentiating the Chebyshev differential equation
and evaluating at 1. In particular no interpolation
Lebesgue factor is introduced.

Interpolate the noisy a_S data and use this endpoint
functional. The Taylor polynomial of original a_S at
degree n matches the exact pth derivative, and its
remaining sup error on [0,t0] is O(2^-n) by the disk
bound. Therefore with deterministic observation error
eps the derivative error is O(n^(2p)(eps+2^-n)).
Take n comparable to log(1/eps) to obtain the stated
error exponent at p<=6. The corresponding jet uses
the derivative divided by p!.

## 3. Bernoulli variance: recover the normalized analytic function

For s=|S|≥1, a_S has zero coefficients below degree s,
since each generator step removes at most one occupied site.
Therefore A_S(t)=a_S(t)/t^s is analytic and uniformly
bounded on the same small disk (e.g. the maximum modulus
bound for the removable quotient on its circle). In
particular 0≤a_S(t)≤C t^s on [0,t0]. Use n+1 Lobatto
nodes in [t_min,t0] with t_min=t0/(n+1)^2 and interpolate
a_S(t_j)/t_j^s, estimating the normalized derivative of
order r at zero. This evaluates at a point just outside
the interpolation interval, at Chebyshev coordinate
-1-O(n^-2). Its derivative weights w_j still alternate:
the numerator product and all its differentiated terms
at zero have sign (-1)^(n-r), since all positive
nodes are greater than zero, and denominator sign
is (-1)^(n-j). Thus their absolute sum is again the
appropriate Chebyshev derivative. Its bound remains
O(n^(2r)) just outside the interval: expand the Chebyshev
rth derivative about 1, use T_n^(r+l)(1)<=n^(2r+2l)
from Section 2, and sum the resulting exponential with
argument O(n^-2) times n². Taylor approximation of A_S
on the sampled interval gives bias O(n^(2r) 2^-n).

At each node the normalized empirical mean has
variance <=C/(n_j t_j^s), where n_j is the number of
independent Bernoulli observations. Let
W=∑ |w_j| t_j^(-s/2)=O(n^(2r+s)).
Fix n=ceil(log_2 N) and N'=N-n-1>=N/2 for large N.
Take n_j=1+floor(N' |w_j| t_j^(-s/2)/W), so the total
is at most N and the estimator variance is <=C W²/N'
by summing independent node variances. Thus the rms
error is O(N^-1/2 [log N]^(2r+s)). The worst probe here
is r=3,s=3, giving exponent 9 rather than 12.
If one shape needs more than one derivative it can
use separate allocations (a fixed factor in number
of repetitions). These are independent repeated
trials, not observations along one realization.

## 4. Convert finite first and third jets to signed coordinates

From raw probabilities the unsigned first jets of
the normalized a_S/t^|S| use raw derivatives of
order two for a singleton and three for a pair.
The reflected cubic triple jet uses order six for
each triple and its reflection. Equivalently, their
normalized derivatives have orders one and three,
respectively, as used in Section 3. The first-jet and
cubic formulas directly turn their estimates into
estimates of the finitely many unsigned coordinates
and cubic rows with errors of the order for p<=6.
Include every unsigned coordinate appearing in these
rows and the targets.

For clarity, let J be this finite coordinate set and
write C_e(r,b) for a selected cubic row with its factor
18 and the three coordinates from the earlier formula.
The earlier finite row theorem at r^* says that for
each desired d with r^*_d>0, the e_d functional on
the supported coordinates is a fixed linear combination
of those rows with r=r^*. Any candidate r',b' with
0<=r'_j<=M, |b'_j|<=r'_j and matching finite data to
error E has |r'_j-r^*_j|=O(E) for j∈J. Hence
r^*_j=0 implies |b'_j|=O(E) there, and
|C_e(r^*,b')-C_e(r',b')|=O_M(E) by the finite
bilinear formula. Apply the fixed row combination to
b'-b on the positive coordinates (the omitted zero
coordinates just cost O(E)) to bound each target
error by C_(r^*,design) E. A zero target total
already implies error O(E). This is a pointwise
inverse estimate at the unsigned sequence r^*, not
a claim of common conditioning across different
infinite supports.

One concrete estimator chooses any finite parameter
vector in the compact box, with |b'_j|<=r'_j,
minimizing the maximum residual of all estimated
coordinates and rows. Existence follows by compactness;
the true restricted vector is feasible and bounds the
minimum by the actual maximum observation error.
The preceding stability bound thus applies with at
most twice that maximum. For rms performance over
the finitely many measured quantities, use
E(max_i |error_i|²)<=sum_i E|error_i|². This proves
the announced bounds without a uniform rank test
on noisy unsigned data.

## 5. Analytic-class calibration, not a process lower bound

The deterministic interpolation exponent for a **generic analytic
function** at a real interval endpoint cannot in general
be improved under uniform value noise: take a scaled
Chebyshev extremal of degree n comparable to log(1/eps)
and amplitude eps on the interval. It is bounded on the
fixed larger disk for a sufficiently small constant in
that degree choice (its complex growth on the fixed
disk is at most C^n), yet its pth derivative is of
order eps n^(2p). This last observation is only an
analytic-class illustration; it is not a minimax
lower bound for the abstract process or its probabilities.


The Bernoulli log exponent also has a generic calibration.
Let s≥1 and r≥1 be fixed. For x∈[0,t0], put
`cos(theta)=1-2x/t0`, and use the normalized Fejér
polynomial
```
 F_m(x) = [sin(m theta/2)/(m sin(theta/2))]^2
        = [m+2∑_(j=1)^(m-1)(m-j) T_j(1-2x/t0)]/m² .
```
Then F_m(0)=1 and 0<=F_m(x)<=min(1,t0/(m² x)).
For fixed r, F_m^(r)(0) has sign (-1)^r and
absolute order m^(2r): all summands have that sign
by the endpoint derivative formula, and the terms
m/3<=j<=m/2 alone give the matching lower order.
For any fixed integer q>=s/2, derivatives of F_m^q
at 0 have the same sign by the product rule, and
the rth has absolute order at least m^(2r).
Let g(x)=eta m^s F_m(x)^q. Then sup x^(s/2)|g(x)|
is O(eta), and |g^(r)(0)|≥c eta m^(2r+s).
The normalized perturbation g is bounded on the fixed
complex disk if m is a sufficiently small constant
multiple of log(1/eta), since each fixed-degree
Chebyshev polynomial grows at most exponentially in
its degree there. Take two generic analytic mean
functions a0(x)=a x^s and a1(x)=x^s (a+g(x))
with small fixed a>0. They lie in [0,1] for all
real observed x for eta sufficiently small, and
have variance scale x^s. Their one-trial Bernoulli
relative entropy is O(eta²) uniformly in x, by
the bound (a1-a0)^2/[a0(1-a0)] for x>0 (at x=0 both
are zero). For arbitrary adaptive choices of these
observation times, the relative entropy for N
independent conditional trials is O(N eta²) by its
chain rule. Choosing eta a sufficiently small
constant times N^-1/2 and the usual two-point test
inequality gives the equivalent lower order
N^-1/2 (log N)^(2r+s) for these generic analytic
mean functions. Nothing here shows that either
chosen mean function is a realizable kernel of
the abstract process.
