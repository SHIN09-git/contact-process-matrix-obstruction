# Complete exclusion of four-state fixed padded survival certificates

For the nearest-neighbor line contact process with recovery rate one and
any finite per-edge infection rate \(\lambda>0\), consider a real word
representation \(G(W)=\ell N_Wr\) with \(N_0=C,N_1=M\) and
\(\ell C=\ell,\ Cr=r\). If the dimension is at most four, the three
conditions
\[
\inf_{A\ {\rm finite}}G(A)>-\infty,\qquad LG(A)\le0
\ \text{for every finite }A,\qquad G(\emptyset)>\inf_A G(A)
\]
cannot all hold. This includes nonsemisimple eigenvalues on the largest
vacancy circle, multiple fixed directions, negative and complex modes,
and all real signed entries. The conclusion is a nonexistence theorem
for this certificate convention, not an estimate of the critical
infection rate.

The new ingredient is to cut **only the seams** between repeated
fragments, not to let their finite-time evolution meet across arbitrary
gaps. This costs a fixed spectral factor. It allows an average of
arbitrarily large vacancy powers to be taken only on the visible
spectral pieces, even when those powers themselves are unbounded.

## 1. Set-up and visible terminal pieces

Minimize the representation. The
[near-minimum lemma](../three-state-exclusion/near-minimum.md) splits
off any nonzero infimum as a stationary scalar block. Remove it,
rescale to \(g(\emptyset)=1\), and minimize if needed. A nontrivial
candidate thus has \(g>0\) on all finite sets, \(\inf g=0\), and a
sequence of actual word products tending to zero. Positivity on
nonempty sets follows by recovery propagation from a zero to the
empty set. Use its full proper intrinsic cone
\(K=\overline{\operatorname{cone}\{N_Wr\}}\), preserved by both
symbols, with \(r\in K\), \(\ell\in K^*\).

Put \(a=\rho(C)\ge1\), \(D=C/a\), and
\(\widehat N_W=a^{-|W|}N_W\). The scaled word sequence still tends
to zero. **The scaled series need not itself satisfy the original
generator inequality.**

Use the [four-dimensional visible cone reduction](../semisimple-periphery-four-states/proof.md),
Section 1 only. That reduction is independent of the vacancy-power
bound: a node is a finite alphabet of common-length scaled words,
its sum is the positive operator \(S\), and the reduction uses only
the cone and \(S\). Reducible nodes split into visible exposed faces
and quotients. For an irreducible sum, the proper simplicial
peripheral cone case descends to the cyclic ray fibers after
blocking; the nonsimplicial proper case in dimension four has
one-dimensional kernel of the peripheral projection and descends
by restriction to the peripheral space or quotient onto it.
Every branch strictly decreases dimension until its sum is
primitive or is a full-peripheral cone automorphism. In a cyclic
fiber restriction spectral visibility follows from the ambient
interior Perron column being a sum of vectors in the fibers, even
if their spans overlap.

Let \(i\) index these finitely many terminal pieces, each with a
proper cone \(K_i\) of dimension \(d_i\), block length \(b_i\), and
sum \(S_i\). Fix a common multiple \(q\) of all block lengths.
Aligned operators are original scaled word products of lengths
divisible by \(q\), their nonnegative sums and their limits.
For them, restriction/quotient maps respect multiplication and
linear combinations wherever defined, and the full spectral
radius is the maximum of the terminal radii. In particular the
vacancy symbol on piece \(i\) for a word of length \(b_i\) is
\(D_i\), and
\[
1=\rho(D^q)=\max_i\rho(D_i^{q/b_i}).
\tag{1}
\]
Thus every \(\rho(D_i)\le1\), with equality on at least one piece.

## 2. The leading averaged vacancy on the visible pieces

Let \(k\) be the largest Jordan block size minus one on the unit
circle among the pieces with \(\rho(D_i)=1\). For \(N\ge1\) form the
positive full-space matrix
\[
J_N=\frac1N\sum_{j=N}^{2N-1}(qj)^{-k}D^{qj}.
\]
We do not assert that \(J_N\) converges on the full original space.
On each terminal piece it converges to a positive \(L_i\), and at
least one \(L_i\neq0\). To check this, apply Jordan form to
\(D_i^{qj/b_i}\): the scaling \((qj)^{-k}\) kills smaller polynomial
orders, and averaging kills all remaining leading phases
\(\omega\) for which \(\omega^{q/b_i}\ne1\).
The maximal peripheral Jordan size of any cone-positive matrix
with spectral radius one is attained at positive eigenvalue one.
For an elementary verification, the norm of \(n^{-k}D_i^n\) on a
maximal Jordan chain is bounded below for all sufficiently large
\(n\). These operators are positive. Testing with a fixed interior
row and column gives at least a uniform positive constant times
their norm, by compactness of the positive operator unit sphere.
If no size-\((k+1)\) block had phase \(1\), their Cesàro means would
tend to zero, a contradiction. Hence at least one visible limit
retains a nonzero block. On every piece
\[
D_i^{q/b_i}L_i=L_i=L_i D_i^{q/b_i}.
\tag{2}
\]
For \(k=0\) each nonzero \(L_i\) is a projection onto the fixed
space of \(D_i^{q/b_i}\). For \(k>0\) each \(L_i^2=0\), from the top
nilpotent power \(J^k\) on each size-\((k+1)\) block (here \(J\)
is the nilpotent part of that block).

Call the pieces with \(L_i\ne0\) active. If \(k>0\) every active
piece is primitive. Indeed at a full-automorphism terminal each
symbol has the common cone-summand permutation of \(S_i\), acting
as a nonnegative scalar times \(S_i\) on each summand. This follows
from extremality after applying \(S_i^{-1}\), as in the
[canonical cone decomposition](../periodic-cone-four-states/proof.md).
Irreducibility gives a single cycle of summands. If \(\rho(D_i)=1\),
all its cycle weights are nonzero; otherwise it would be nilpotent.
A full cycle of \(D_i\) is a positive scalar times the same power
of \(S_i\), which is peripheral semisimple. Thus \(D_i\) has no
nontrivial unit-circle Jordan block. For an active automorphism
piece (\(k=0\)), the same argument gives uniformly bounded inverse
powers of \(D_i\), and \(D_i^{-m}(\widehat N_W)_i\) is a nonnegative
scalar on each cone summand when \(W\) consists of \(m\) leaf
blocks.

## 3. A reflecting finite-interval spectral estimate

For an aligned word \(W\) of length \(n\), let \(\mathsf A_t\) be
the contact process restricted to those \(n\) sites, with arrows
across the two boundary edges absent. Put
\(F(W)=\mathbb E_W\widehat N_{\mathsf A_t}\) in its fixed length-\(n\)
frame, for any fixed \(t>0\). We claim
\[
\max_i\rho(L_i F(W)_i)\ \le\
e^{4\lambda t}\max_i\rho(L_i(\widehat N_W)_i).
\tag{3}
\]

For fixed \(N\) first use \(m\) copies of \(W\), each preceded by
a gap chosen independently and uniformly from
\(qN,\ldots,q(2N-1)\), with fixed arbitrary anchors \(U,V\) on the
outside. For each gap choice apply the **original** nonnegative
supermartingale inequality. Multiply it by \(a^{-\mathcal L}\)
for the initial full framed length \(\mathcal L\), and by the
product of \((qj)^{-k}\) over the chosen gaps. In the expectation
keep just the event that all seams of the \(m\) copies are closed
in both directions up to \(t\), and the two anchors do not change.
The seam event costs \(e^{-4\lambda tm}\): the two boundary edges
of each copy are distinct and each has two directed clocks.
The external anchor no-change requirements cost at worst another
fixed factor \(p_{U,V}>0\), independent of \(m,N\) and chosen gaps.
They use no internal clocks of the copies. The gaps and the outside
stay empty and all copies evolve independently as reflecting
length-\(n\) processes, in the unchanged overall frame. For
example freeze an anchor by suppressing recoveries and outgoing
arrows at its occupied sites and forbid any additional needed
external boundary crossings; these are a fixed finite set of
requirements. If a seam is shared with an anchor requirement,
it need only be counted once.

Positivity permits discarding the rest of the expectation.
Averaging over gaps, the resulting inequality is
\[
p_{U,V}e^{-4\lambda tm}\,
  \ell\widehat N_U(J_N F(W))^m\widehat N_Vr
\ \le\
  \ell\widehat N_U(J_N\widehat N_W)^m\widehat N_Vr .
\]
Reachable and observable spanning are unaffected by the
positive length scaling. Evaluating all pairs in finite spanning
families and taking matrix norm roots in \(m\) gives
\(\rho(J_NF(W))\le e^{4\lambda t}\rho(J_N\widehat N_W)\).
Both operators are positive aligned operators. By the exact
spectral maximum identity we may now take \(N\to\infty\) **only
on the terminal pieces**, giving (3). This uses no expectation
or limit exchange involving an unbounded full-space vacancy
power.

## 4. Nonempty-word minima and simultaneous comparison

Write \(H(W)=\max_i\rho(L_i(\widehat N_W)_i)\). It does not depend
on aligned outer zero-padding or on the choice of aligned frame.
Equation (2) handles left padding, and right padding uses
\(\rho(AB)=\rho(BA)\) and then (2). Shifts used for this invariance
are by multiples of \(q\), not arbitrary changes of the
alignment of an occupied shape.

There is a target shape \(W_*\) with \(H(W_*)>0\). For \(k=0\) use
the empty word. For \(k>0\) choose an active primitive piece.
Normalized powers of its sum \(S_i\) converge to an interior
Perron rank-one map \(z\phi\). Since
\(\operatorname{tr}(L_i z\phi)=\phi L_i z>0\), some sufficiently
large aligned power of \(S_i\) has \(\operatorname{tr}(L_i S_i^j)>0\).
This power is a sum of actual aligned word matrices, so some
word has positive trace after \(L_i\) and hence positive radius.
It cannot be all vacant because \(L_i^2=0\) and (2) hold.

For every \(K_0\ge1\) there is a positive lower bound for \(H(W)\)
on nonempty words with at most \(K_0\) occupied sites, in any
aligned box at least as long as \(W_*\) (use at least \(q\) sites).
With any one occupied seed, choose a consecutive aligned subbox
of the target length containing the seed. Isolate that subbox,
drive it to the fixed target shape and recover all initial
sites outside it with no outgoing arrows. The probability is
uniformly positive in the frame length and occupied positions:
the subbox has fixed finite size and finitely many nonempty
starting states, and only at most \(K_0\) exterior occupied sites
need be constrained. For an empty target one may simply use
the all-recoveries event. Multiplying the associated expectation
bound by \(L_i\), using the padding invariance of its radius
and (3), gives the claimed lower bound. In particular the minimum
\(h_n\) of \(H\) over **nonempty** words in an aligned box of
length \(n\) is positive. Along a sequence of such lengths
\(h_n\to0\) by the vanishing scaled word matrices padded with fewer
than \(q\) zeros. They can be chosen nonempty and of unbounded
length: \(D^l\) always has radius one, and a zero actual word
matrix would contradict \(g>0\). Along this sequence the
number of occupied sites of the length minimizers tends to
infinity.

Pick a large aligned flank length \(h\) for which the uniform
scaled word mixture \(R=(\widehat N_0+\widehat N_1)^h/2^h\) is
strictly positive on every active primitive piece. The source of
length \(2h+j\) is \(B_j=R D^j R\), with \(j\) a nonnegative
multiple of \(q\). Each active primitive piece has a nonzero
positive column \(r_i\) in the image of \(L_i\), fixed by its
aligned vacancy. As in the earlier source argument
\(R_i\ge \eta_i r_i v_i\) for an interior row \(v_i\), so
\(B_j\) dominates the fixed strictly positive
\(\eta_i R_i r_i v_i\) there, regardless of boundedness of \(D^j\).
On each active automorphism piece the source dominates its
all-vacant term \(2^{-2h}D_i^{(2h+j)/b_i}\).

Choose one sufficiently small actual **nonempty** scaled
target word \(\widehat N_{W'}\) from the same vanishing
sequence, with aligned length \(l\ge2h\) after the bounded
alignment padding, and set \(j=l-2h\). We need no long
target padding. On primitive pieces the target is at most
\(\alpha B_j\) for a fixed \(\alpha<1\) by the strictly positive
floor. On automorphism pieces the nonnegative scalar weights
of \(D_i^{-l/b_i}(\widehat N_{W'})_i\) are arbitrarily small
by the uniform inverse-power bound; hence the target is at
most \(\alpha 2^{-2h}D_i^{l/b_i}\le\alpha B_j\) on those cones
as well. This is one exact same-length edit working on all
active pieces.

## 5. The contradiction at a length minimum

Start a reflecting process from a nonempty length minimizer
in one of the boxes with \(h_n\to0\). Partition into aligned
cells of the fixed source length \(l\), select initially nonempty
interior cells with disjoint boundary edges, and write \(k_n\)
for their number. Then \(k_n\to\infty\). At time \(t\) each
selected cell is independently isolated with positive probability.
Conditional on isolation its output law contains the fixed
source word mixture with probability at least a common
\(\epsilon>0\), by finite-cell full support from any nonempty
start. Flag that submixture with exactly probability \(\epsilon\)
in each isolated cell as in the
[isolated-cell construction](../harmonic-and-mixing-vacancy/mixing-vacancy.md).
Thus the number \(s\) of flagged cells is binomial with parameters
\(k_n,\theta\), where \(\theta=e^{-4\lambda t}\epsilon>0\).
Condition on the flags, unflagged words and the complement
output. Flagged words are then independent with the same
source distribution. There is no exterior loss from the
reflecting box.

On each active piece, take the conditional mean of
\(L_i(\widehat N_{\mathsf A_t})_i\); denote it \(Y_i\).
By preserving cone order at every other factor, under this
conditioning it dominates \(\alpha^{-s}\) times its counterpart
with the deterministic target in all flagged slots.
Whenever \(s\ge1\) that unrandomized target word is nonempty.
It still has length \(n\) and correct alignment, so
\(\max_i\rho(Y_i)\ge\alpha^{-s}h_n\).
For \(s=0\) merely use nonnegativity.

Use the [dimension-only mean-radius inequality](../convergent-vacancy-all-dimensions/proof.md)
on each active cone, and put \(d_*=\sum_{i\ {\rm active}}d_i\).
It yields
\(\mathbb E\max_i\rho(Y_i)\le\sum_i d_i\rho(\mathbb E Y_i)
\le d_*\max_i\rho(\mathbb E Y_i)\).
Thus
\[
\max_i\rho(L_i F(W)_i)\ \ge\
\frac{h_n}{d_*}
 \left[(1+\theta(\alpha^{-1}-1))^{k_n}-(1-\theta)^{k_n}\right].
\]
The square bracket eventually exceeds \(d_*e^{4\lambda t}\).
Equation (3) for the chosen length minimizer gives the opposite
bound. This contradiction completes the full four-dimensional
exclusion.

The dimensional restriction is used only in the visible-cone
reduction, not in any Jordan or dynamical estimate. In larger
dimension a nonsimplicial proper peripheral cone can have
codimension at least two; no blanket higher-dimensional
nonexistence is asserted. No Lean certificate or external
peer review is claimed.
