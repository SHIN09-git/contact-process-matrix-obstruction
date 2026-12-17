# Quantitative convexity at every positive microscopic cap

Fix a nonempty set of allowed magnitudes B contained in {1,...,R},
and c>0. Let s=(s_d) be a probability vector on B. For the uniform
recovery-time [high-rate pressure](../microscopic-jump-extrema/proof.md)
P_c, every simplex direction delta satisfies

    D_delta^2 P_c(s)
       >= c^2 exp(-c l) / [90(l+R)] sum_{d in B} (l-d) delta_d^2,

for every integer l >= R+1. At boundary points interpret the
derivative using the analytic extension from the transfer
construction below. In particular choose l=R+1. This gives the
global Jensen inequality with strict quantitative gap

    P_c((1-t)s+t s') <= (1-t)P_c(s)+t P_c(s')
       - c^2 exp(-c(R+1)) t(1-t) ||s-s'||_2^2/[180(2R+1)].

The simplex is compact, and so there is a unique minimizer.
A simplex consisting of a single point is understood in the usual
trivial sense. This makes no assertion of an interior minimizer at
general c; the small-c results have this extra property.

## Conditional variance in disjoint active blocks

For the free finite interval [1,n] let the Gibbs law have density
proportional to exp(-c V_s), with

    V_s=(1/2) sum_{d in B} s_d sum_{i=1}^{n-d}|U_i-U_{i+d}|

relative to n independent uniforms. The second directional derivative
of its log partition function is exactly c^2 Var_s(V_delta).
Take disjoint complete active blocks of length l regularly spaced
with a gap of R frozen sites between each successive pair; freeze
all sites outside the active blocks (including any leftover end).
No edge touches two distinct blocks. Conditioned on the frozen spin
values the active blocks are therefore independent, and V_delta is
a sum of their separate functions plus a frozen constant.

In a block C, relative to the product uniform law, its conditional
density is proportional to exp(-c W_s); here W_s is the energy of
all edges touching C with the other endpoints frozen as necessary.
Every spin is incident to total edge weight at most
(1/2) sum_d 2s_d=1. Counting incidences from C, possibly twice for
internal edges, bounds 0<=W_s<=l. Consequently the density is at
least exp(-cl), since its normalizing integral is at most one.
For any random variable f the conditional variance can be written
inf_z E[(f-z)^2], and hence it is at least exp(-cl) times the
product-uniform variance of the same block function.

For that product law split each internal distance function into
a constant, a term of each endpoint separately, and its centered
pair term Q (as defined in [the resonance proof](../microscopic-resonance/proof.md)).
Frozen-crossing edges give only one-site terms in the block. Every
pair term is orthogonal to any one-site term, and distinct internal
pair terms are pairwise orthogonal, even if they share an endpoint,
since integrating over an unshared spin gives zero. The variance
of Q is exactly 2/45 (either integrate the quadratic on x<=y, or
use Var(|x-y|)=1/18 and subtract 2/180 from the two
one-site projections).
The component of V_delta along the internal pair terms hence has
variance exactly sum_d (l-d) delta_d^2/90. The other terms cannot
decrease this variance. Apply this bound to each conditional
independent block and use the law of total variance. At least
floor(n/(l+R)) complete blocks can be chosen, making the Hessian
of n^(-1) log Z_n bounded below by the stated quantity with
1/(l+R) replaced by floor(n/(l+R))/n.

## Pass to the limit

The finite-volume result already passes to the global Jensen
inequality by interpolation and direct passage to the limit.
For the Hessian statement, P_c is real analytic locally at every
fixed real (c,s): use the finite-memory transfer from the
[small-cap proof](../microscopic-optimal-profile/proof.md).
Its R-th power integrates over R new spins with a strictly positive
continuous kernel on the compact memory cube. It is compact and
strictly positive, and its largest eigenvalue is positive simple
and strictly separated in modulus from the rest by the positive
compact operator theorem. The underlying one-step operator has
the corresponding simple positive eigenvalue (the positive R-th
root); its other eigenvalues have smaller modulus. The usual
isolated spectral projection gives analytic dependence in a complex
neighborhood and locally analytic convergence of the normalized
log partitions, since the two real positive boundary functions
have nonzero leading overlap. This passes the finite-volume
derivatives to the claimed bound. Alternatively the limiting
Jensen gap for each l and the analyticity yield the Hessian by
a centered difference quotient.

All estimates concern the fixed recovery-time pressure. The
exponential constant here is a sufficient lower bound, not a
sharp high-c estimate.
