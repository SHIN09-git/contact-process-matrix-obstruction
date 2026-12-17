# The shortest lattice-relation polynomial

Let B={d_1,...,d_k} be distinct positive magnitudes with k>=2.
Define phi:Z^k -> Z by phi(v)=sum_i d_i v_i and let m be the
least l1 length of a nonzero integer vector in ker(phi). Thus
m>=3. Let R_m contain one representative from each pair {r,-r}
with r in ker(phi), ||r||_1=m. Define the homogeneous polynomial

    Q_m(s) = zeta(2m)/pi^(2m)
             sum_{r in R_m} [ (m-1)! / prod_i |r_i|! ]
                            prod_i s_i^|r_i|.

Then the Taylor expansion at c=0 of the
[recovery-time pressure](../microscopic-jump-extrema/proof.md) for
these weights agrees through degree m-1 with that of the
formal pressure on the coordinate lattice Z^k. The latter is
defined through its per-vertex cumulants, with axis i weighted
by s_i, and is symmetric under all axis permutations.
At degree m the difference is exactly Q_m(s). In particular,
it is strictly positive when all weights are positive.

Let s_bar=(1/k,...,1/k) and let Pi be orthogonal projection
onto the tangent plane of the simplex. For the unique
small-c minimizing profile,

    s_*(c)=s_bar - 90 c^(m-2) Pi grad Q_m(s_bar) + O_B(c^(m-1)).

This is an expansion statement even if the projected gradient
vanishes. It gives no higher relation correction or uniform
error over changing supports.

## 1. Expand in centered bonds and lift to the coordinate lattice

Use the constant, site and centered-pair decomposition of
the distance kernel from [the two-magnitude proof](../microscopic-resonance/proof.md).
Specifically the centered kernel Q(x,y) integrates to zero
in either variable, and the centered edge interaction has
coefficient s_i/2. Its eigenvalues off the constants are
-2/(pi n)^2, n>=1; hence trace(Q^m)=(-2)^m zeta(2m)/pi^(2m).
The one-site terms have total weight sum_i s_i and are
independent of the lattice relation. The cumulant sum at
each fixed order contains only connected supports in the
underlying graph. For comparing per-vertex sums, split an
ordered support's coefficient evenly among its distinct
vertices and consider supports with their anchor at zero,
as in the two-magnitude proof.

The connected line supports live in the component phi(Z^k);
dividing out a common gcd is only a relabeling of that
component. Each directed edge uniquely lifts to a signed
coordinate edge. Until there are m distinct edges, all
circuits lift to circuits since any nontrivial kernel
displacement would need at least m steps. The lift is then
consistent, independent of the spanning tree. In reverse a
connected coordinate support with fewer than m edges
projects injectively, since any two of its vertices have
connected graph distance below m. This matches all marked
site positions, edge repetitions and orderings, so the
formal coefficients agree through degree m-1.

At degree m, only supports with m distinct edges can
differ. These have no site inserts or repeated edges.
A line support failing to lift must be a simple cycle
of length m with nonzero displacement: otherwise its
closed circuits can be decomposed into simple circuits
and none can have a nonzero displacement. Conversely,
a coordinate support can fail to project injectively
only if vertices at graph distance m are identified, so
the entire support is their simple m-edge path. Such a
path contributes zero because any moment containing a
leaf edge integrates to zero in the leaf spin, which
annihilates all partitions in the joint cumulant.
This proves that precisely the first nontrivial line
cycles give the difference.

For each selected vector r, a minimal word has exactly
|r_i| steps on axis i, all of sign sign(r_i). No proper
nonempty subword can project to a closed walk: it would
then be a shorter nonzero kernel displacement, since the
signs on every axis are fixed in the word. Each word
therefore projects to one simple cycle. Conversely each
cycle of this kind yields a unique selected orientation
r rather than -r, and m different choices of starting
vertex. Thus the number per line vertex is the multinomial
word count divided by m, namely (m-1)!/prod_i |r_i|!.
The cumulant of the centered edges along each cycle is the
full cyclic trace (every proper subset has a leaf);
its sign and factors 2 cancel the Taylor sign and
half-bond weights. Ordering the edge factors cancels m!,
giving exactly Q_m(s).

The finite-support line pressure is analytic around c=0
by its positive finite-memory transfer. All arguments on
the coordinate side are coefficientwise, since finite
connected supports determine each coefficient; there is
no convergence assumption on a formal series.

## 2. Optimization and geometric examples

At the uniform point the tangent gradient of every
axis-permutation-invariant coefficient is zero. The first
possible tangent term is therefore c^m Pi grad Q_m(s_bar).
The leading Hessian is c^2 I/90 on the tangent space,
by the [cubic calculation](../microscopic-optimal-profile/proof.md).
The optimizer is unique, analytic near c=0 and interior.
Use the integrated tangent Hessian along the segment from
s_bar to s_*(c), with c^(-2) times it converging to I/90,
to obtain the asserted leading displacement (including
its O_B(c^(m-1)) error).

For example let B={1,K,K^2,...,K^(k-1)} for any integer
K>=2. Its shortest relations have length exactly K+1 and
are precisely adjacent, K e_i-e_(i+1) and their negatives.
Indeed if a nonzero relation of length <=K+1 has largest
occupied exponent j, then
|r_j| K^j <= (K+1-|r_j|) K^(j-1).
It follows that |r_j|=1 and equality holds throughout.
Hence all other mass is K times the coordinate j-1 with
opposite sign. In this family Q_(K+1) is the single positive
constant zeta(2K+2)/pi^(2K+2) times
sum_{i=1}^{k-1} s_i^K s_(i+1). At the uniform point its
gradient, aside from that constant and k^(-K), has entries

    K, K+1, ..., K+1, 1.

Subtract their average (k-1)(K+1)/k and reverse signs for
the first displacement, which has power c^(K-1).
The longest magnitude gains, the interior magnitudes lose,
and when k>K+1 the shortest magnitude gains as well.
At k=K+1 its first displacement is zero, not predicted
at higher order. In particular the first departure from
uniform can be postponed to arbitrarily high order by
choosing K while keeping k fixed.

Neither this example nor the general formula asserts a
finite-rate or eventual optimization result.
