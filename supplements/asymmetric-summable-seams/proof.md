# Asymmetric and long-range contact processes with finite seam rate

The [finite-dimensional fixed padded obstruction](../finite-state-exclusion/proof.md)
also holds for this homogeneous directed process on \(\mathbb Z\).
Recoveries have rate one, and an occupied \(x\) infects \(x+d\) across
an independent clock of rate \(\lambda_d\ge0\), \(d\ne0\). Assume
\[
\lambda_1>0\quad\text{or}\quad \lambda_{-1}>0,\qquad
J=\sum_{d\ne0}|d|\lambda_d<\infty.
\]
The offsets can be unbounded and the opposite nearest-neighbor rate
may be zero. Thus totally one-sided nearest-neighbor arrows and
directed long-range rates with finite first moment are included.
The claim concerns the same fixed padded certificate class, not a
survival threshold. The generator inequality is on finite states;
a divergent nonnegative off-diagonal sum cannot meet it.

Reflect if necessary to assume \(\lambda_1>0\).
Write \(\Lambda=\sum_d\lambda_d<\infty\). Finite-seed processes are
nonexplosive because total rates are at most linear in occupied
cardinality. Exactly \(|d|\) directed arcs of increment \(d\) cross
one cut between neighboring integers. The total crossing rate is
thus \(J\), and sealing a group of \(c\) cuts to time \(t\) has
probability at least \(e^{-cJt}\). This is valid for a countable
summable union of clocks by taking finite unions increasingly.

## 1. The near-minimum limit survives one-sided propagation

In the [near-minimum construction](../three-state-exclusion/near-minimum.md)
the occupied count tends to infinity as before. From at most \(k\)
initial sites, suppress all outgoing arrows and recover those sites
by time \(t\), at probability at least
\(e^{-k\Lambda t}(1-e^{-t})^k\). Nonnegative shifting and the stopped
Dynkin/Fatou inequality imply the same uniform strict difference
from the infimum at bounded cardinality.

For the two end tests choose one length-\(D\) cell **starting at**
the leftmost occupied site and the other **starting at** the rightmost
occupied site, extended into the initially empty right exterior.
For large span they are disjoint. Seal their four boundary cuts.
This prevents even arrows that would jump entirely over a cell
and into the empty exterior. The end cells and intervening region
have independent internal clocks. Each end cell starts with an
occupied seed at its left endpoint; the positive \(+1\) arrows
can fill it to the right, after which unwanted sites can be recovered.
Requiring the finite path of events has uniformly positive
probability for every fixed length-\(D\) target word. The same
matrix extraction gives a common limit \(X\) of actual middle word
matrices, rank one at a nonzero infimum and zero at zero infimum.
Subtract the scalar rank-one block if needed. The resulting positive
normalized series has zero infimum and zero in its word closure.

The [finite-state cone/tensor reductions](../finite-state-exclusion/proof.md)
depend only on word matrices, not on the dynamics. They still give
finitely many positive terminal cones, a common aligned block
length \(q\), and the same polynomially normalized leading
vacancy matrices \(L_i\).

## 2. Reflecting seams and accessible nonempty shapes

Keep the scaled word matrices and leading gap means from the
[four-state dynamical proof](../four-state-exclusion/proof.md).
For \(m\) copies of an aligned word, sealing their two boundary
cuts, and freezing outside anchors, costs a fixed positive anchor
factor times at least \(e^{-2Jtm}\). No clock internal to a copy
is suppressed. The copies then evolve independently as reflecting
finite-interval processes, with the gaps and exterior empty.
Taking \(m\)-th spectral roots and then the leading gap limit on
visible pieces gives
\[
\max_i \rho(L_i F(W)_i)\le e^{2Jt}
                       \max_i \rho(L_i(\widehat N_W)_i)
\]
with \(F(W)\) the mean scaled transfer at time \(t\) of the
reflecting process for these directed rates.

For a nonempty positive-radius target \(W_*\), align a fixed box
of length \(|W_*|+q\) with some initial seed in its first \(q\)
positions. Extend the original aligned frame to the right by
vacant blocks if necessary; this does not change its radius
since \(L_i\) is fixed on both sides by aligned vacancies.
Seal the chosen box, propagate to the right of the seed and
drive it to \(0^q W_*\). Suppress all outgoing arrows of
initially occupied sites outside that box while recovering them.
For a bounded occupied count, the probability is uniform:
the target box has fixed finite size, finite cut rate and finitely
many internal patterns, and there are at most that many exterior
sites to constrain. If the positive-radius test is empty, use
uniform extinction instead. This gives the same positive lower
bound on radii of nonempty configurations of bounded cardinality;
the aligned length minimizers tending to zero still have occupied
count tending to infinity.

## 3. Prefix the edit and handle correlated isolations

Take one common source mixture and one deterministic nonempty
same-length target \(W'\) from the primitive piece comparison,
with target at most \(\alpha<1\) times source on every active
piece. Prefix **both** by \(q\) vacant letters. The operator
order survives by positive composition. Every prefixed source
word is accessible from any initial cell having an occupied
site in the first \(q\) locations: propagate to the right
of that seed, and then recover unwanted sites. The target is
still nonempty and exactly the source length.

Select disjoint aligned cells in a reflecting length-minimizer
frame, each starting with an initially nonempty aligned \(q\)-block.
Since the physical cell length is fixed, greedy selection loses
at most a bounded number of candidate starts per cell, and
a bounded number near the right endpoint do not fit.
Thus the number \(m\) of selected cells tends to infinity.

Long-range arrows can make disjoint cells share required silent
clocks. This helps rather than hurts the lower bound.
Declare a cell isolated when every reflecting-frame clock
with exactly one endpoint in it is silent to time \(t\).
For each cell the probability is at least \(e^{-2Jt}\).
Its indicator \(I_j\) is increasing in independent Bernoulli
variables indicating arrow-clock silence. For \(c\ge0\),
product association gives
\[
\mathbb E\prod_{j=1}^m(1+cI_j)\ \ge\
\prod_{j=1}^m(1+c\,\mathbb E I_j)\ \ge\
(1+c e^{-2Jt})^m .
\]
This uses finitely many variables inside the reflecting
frame, or follows directly by induction on independent binary
coordinates for increasing functions.

Expose all candidate boundary histories. No clock internal to
an isolated cell is in another disjoint cell's boundary, so
isolated interiors remain conditionally independent of each
other and the complement. Sample the fixed-source submixture
flags conditionally independently, with uniform probability
\(\epsilon>0\) within every isolated cell, by full support
over the prefixed source words. If \(s\) is their total, the
conditional expectation of \(\alpha^{-s}\) is the product
above with \(c=\epsilon(\alpha^{-1}-1)\). Discard at most one
from its expectation for \(s=0\). The resulting lower bound
still grows exponentially in \(m\). Nonempty-target
substitution on all active pieces and the dimension-only
mean-radius bound then contradict the fixed factor
\(e^{2Jt}\) of the reflecting estimate. This proves the extension.

Kernels with no positive nearest-neighbor direction or with
infinite first moment are not asserted. No external peer review,
critical-rate bound or Lean verification is claimed.
