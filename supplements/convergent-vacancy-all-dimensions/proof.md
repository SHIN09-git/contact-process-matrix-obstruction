# Convergent vacant powers cannot certify survival in any finite dimension

We use the fixed padded real word convention
\(G(W)=\ell N_Wr\), \(N_0=C,N_1=M\), \(\ell C=\ell,Cr=r\), and the
line contact process with recovery rate one and finite per-edge infection
rate \(\lambda>0\). A proposed nontrivial certificate requires \(G\) bounded
below, \(LG\le0\), and \(G(\emptyset)>\inf G\).

**Theorem.** If \(C^n\) converges in the finite-dimensional minimized real
representation, the proposed certificate is impossible. There is no bound
on the rank of the limit, no entrywise sign assumption, and no assumption
that the averaged transfer is irreducible. This includes in particular the
previously unresolved four-dimensional rank-three convergent case.

The proof edits **spectral radii of positive matrix expectations** rather
than constructing a scalar diagonal survival certificate. Two points are
important: distant-copy comparison occurs at a fixed positive time, and in
a reducible cone one need not retain invisible linear blocks that cannot
carry a positive Perron vector.

## 1. Normalize without increasing dimension

By the [near-minimum limit lemma](../three-state-exclusion/near-minimum.md),
a nonzero infimum splits off a stationary rank-one block; subtract that
constant and use the remaining representation. Convergence of vacancy
powers is inherited by an invariant subspace or quotient. Rescale to
\(g(\emptyset)=1\) and \(\inf g=0\), minimize, and apply the same lemma to
obtain \(N_{W_j}\to0\) for actual words. Recovery propagation makes \(g(W)>0\)
on every finite configuration. The full closed pointed intrinsic cone
\(K=\overline{\operatorname{cone}\{N_Wr\}}\) is preserved by \(C,M\);
\(r\in K,\ell\in K^*\). Put \(P=\lim C^n\), a nonzero projection
preserving \(K\), with \(PC=CP=P\). For a finite configuration \(A\) define
the positive matrix
\[
T(A)=P N_A P,\qquad H(A)=\rho(T(A))
\]
where \(\rho\) denotes spectral radius and any enclosing interval can
be used. Both values are independent of the padding and absolute
location of this interval. The empty transfer is \(T(\emptyset)=P\).
Write \(F_t(A)=\mathbb E_A T(A_t)\), with the time range specified next.

## 2. Distant copies give a spectral finite-time inequality

There are constants \(D\ge1,B\ge1\) such that
\(\|N_A\|, |g(A)|,\|T(A)\|\le D B^{|A|}\) in an interval enclosing \(A\),
irrespective of its length: split the product into its \(|A|\) symbols
\(M\) and at most \(|A|+1\) powers of the power-bounded \(C\).
The contact-process population is dominated by a pure birth Yule process
with per-particle rate \(2\lambda\). From one seed its law at time \(t\)
is geometric with parameter \(e^{-2\lambda t}\); from \(a\) seeds it is
a sum of \(a\) independent copies. Choose once and for all a small
\(t>0\) such that \(B^2(1-e^{-2\lambda t})<1\). For a fixed number of
initial seeds the squared norm bounds have a uniform finite expectation,
including a union of any fixed finite number of independently evolved
fragments. The time condition is independent of the number of seeds.

Place \(m\) copies of \(A\) between two fixed anchor words \(U,V\), with
all gaps tending to infinity. For each fixed \(m\), couple the line
evolution with independent fragment evolutions inside mutually disjoint
enlarging boxes: use the same internal clocks and add the crossing clocks
to obtain the full line evolution. If no fragment reaches the boundary of
its box by time \(t\), all the evolutions agree there. The probability of
failure tends to zero because a finite seed set has finite graphical
spread at fixed time. Cauchy–Schwarz and the uniform squared moment
bound make its contribution to the expected scalar values tend to zero.
On the independent fragment samples the changed gap lengths still tend to
infinity, and the word pairing converges to the pairing with \(P\) between
fragments; dominated convergence is justified by the same moment bound.
One can keep each fragment's initial frame in its enlarged output
frame even when it becomes empty.

The nonnegative supermartingale inequality for \(g\), followed by this
limit and by the event of no change in either anchor, now yields
\[
p_{U,V}\,\ell N_U P\,F_t(A)^m\,P N_Vr
\ \le\ \ell N_U P\,T(A)^m\,P N_Vr .
\tag{1}
\]
For the anchor event, simply forbid recovery and all outgoing arrows
from the initially occupied anchor sites to time \(t\) in their two
independent processes. Its probability \(p_{U,V}>0\) does not depend on
\(m\); independent middle-fragment expectations give matrix
multiplication. Positivity lets us discard the complementary anchor
event. In the original process, the supermartingale inequality itself
is the stopped Dynkin/Fatou inequality and needs no upper bound on \(g\).

In \(E=\operatorname{im}P\), projected observable rows
\(\ell N_U P\) and reachable columns \(P N_Vr\) span both spaces.
All the scalar pairings in (1) are nonnegative. Test on finite spanning
families to get \(\|F_t(A)^m|_E\|\le c\|T(A)^m|_E\|\) with a constant
independent of \(m\). Taking \(m\)-th roots proves
\[
\rho(F_t(A))\le H(A).
\tag{2}
\]
Both matrices vanish on \(\ker P\), so their radii in (2) are unchanged
by restricting to \(E\).

Two facts follow. \(H\) has infimum zero by the vanishing word sequence.
On configurations of cardinality at most \(k\), there is a positive
uniform probability \(p_k\) of recovering all sites by time \(t\) with
no outgoing arrows, so \(F_t(A)\ge_K p_k P\), and \(H(A)\ge p_k\).
Here spectral radius is monotone in proper cone order: if \(Q\ge_K R\ge_K0\),
apply \(Q^n\) to a nonnegative Perron vector of \(R\), and take roots.
A positive map has a nonnegative Perron vector even if reducible,
by adding a strictly positive rank-one map, taking its interior Perron
vector on a compact base, and sending the perturbation to zero.
In particular \(H\) is positive on every finite state, and its length
minimizers with value tending to zero have occupation count tending
to infinity.

## 3. A dimension-only bound for a mean of spectral radii

For any integrable random positive operator \(Y\) on a full proper
\(d\)-dimensional cone,
\[
\mathbb E \rho(Y)\ \le\ d\,\rho(\mathbb E Y).
\tag{3}
\]
To prove this, add \(\epsilon J\) to the mean, with \(J\) a strictly
positive rank-one map. Its Perron row \(v\) is interior. On the compact
base \(v x=1\) take a maximum-volume \(d\)-vertex simplex with center
\(z\). All the barycentric coordinates \(b_i\) of any base point \(x\)
satisfy \(|b_i|\le1\) (replace the \(i\)-th vertex and compare volumes).
Thus \(d z-x\) is a nonnegative linear combination of those vertices.
The case \(d=1\) is the singleton base. Taking a Perron vector of each
\(Y\) on this base implies \(\rho(Y)\le d\,vYz\). Integrate and bound
\(v(\mathbb E Y)z\le v(\mathbb E Y+\epsilon J)z=\rho(\mathbb E Y+\epsilon J)\).
Continuity in \(\epsilon\downarrow0\) gives (3). This does not assume
convexity of spectral radius; the factor \(d\) is needed in general.

## 4. Reduce spectral radii to positive irreducible pieces

This construction works for any cone-preserving pair \(C,M\) on a
full proper cone \(K\). Split a reducible \(S=C+M\) along a proper
nonzero invariant face of \(K\); the face is invariant for both
summands. It may be replaced by a proper invariant exposed face \(J\):
for an invariant face \(J_0\), the nonzero dual face of rows vanishing
on \(J_0\) is invariant in the dual. It is nonzero by a supporting
functional at a relative-interior point of \(J_0\). The common zero
face of these rows in \(K\) contains \(J_0\), is invariant and proper,
and is exposed by the sum of any spanning finite set of these
nonnegative rows.

Take \(V_1=\operatorname{span}J\), \(D=\{f\in K^*:f|_{V_1}=0\}\), and
\(V_2=(\operatorname{span}D)^\perp\). Both spaces are common invariant
and \(V_1\subseteq V_2\). On \(V_1\) use cone \(J\); on the quotient
by \(V_2\) use the closure of the image of \(K\), which is full and
pointed since its dual cone is \(D\) and spans the quotient dual.
The projection \(\pi\) has \(\ker\pi\cap K=J\): an exposing row for \(J\)
belongs to \(D\). Any positive operator \(Y\) preserving this flag has
\[
\rho(Y)=\max\{\rho(Y|_{V_1}),\rho(\overline Y)\}.
\tag{4}
\]
Both computed spectra occur in the full linear spectrum. Conversely,
a nonnegative Perron vector \(x\in K\setminus0\) lies in \(J\), or
projects to a nonzero vector in the quotient. One of the two radii
therefore attains \(\rho(Y)\). In particular hidden linear dimensions
between \(V_1\) and \(V_2\) do not affect this comparison. One must not
assume the plain quotient by \(V_1\) is a proper cone.

Recursing on both positive pieces gives finitely many positive pieces
\(i\), each with an irreducible \(S_i=C_i+M_i\). Restriction and quotient
commute with products, real linear combinations and norm limits.
Consequently for positive word products, for \(P N_W P\), and for their
positive conditional averages, the full spectral radius is the maximum
of the radii on these pieces by repeated use of (4). On pieces with
\(P_i=\lim C_i^n=0\) these padded averages vanish. Every remaining
piece has primitive \(S_i\) by the
[nonoscillating vacancy-limit lemma](../three-state-exclusion/near-minimum.md):
that proof uses only cone irreducibility and the positive nonzero limit,
so applies on each piece. There is at least one such piece by
\(\rho(P)=1\) and (4).

## 5. Simultaneous source/target comparison and contradiction

Choose \(h\) so that \(R_i=(S_i/2)^h\) is strictly positive on every
remaining piece. These are the restrictions/quotients of the same
fixed-length uniform word mixture \(R=(S/2)^h\).
Choose a nonzero positive fixed column \(r_i\) of \(C_i\), by applying
\(P_i\) to some cone vector. For an interior row \(v_i\), strict
positivity gives \(R_i\ge\eta_i r_i v_i\) in the cone of that piece
with \(\eta_i>0\). Hence the source mixture
\(B_j=R C^j R\) of length \(2h+j\) uniformly dominates the strictly
positive lower operator \(\eta_i R_i r_i v_i\) on piece \(i\).
Take one actual word \(W\) from the vanishing word sequence with its
restriction/quotient sufficiently small on all these pieces to satisfy
\((N_W)_i\le \alpha(B_j)_i\), say \(\alpha=1/2\). The lower operators
are fixed and strictly positive, so this follows from openness of
strict positivity and continuity of the finitely many restriction and
quotient maps. Increase \(j\) if necessary to make \(W\) no longer
than the source. There is no claimed cone domination on the original
full space; only the piece comparisons are needed.

Let \(H_n\) be the minimum of \(H\) over words of length at most \(n\).
It is positive, tends to zero, and any such minimizing starting word
has occupation count tending to infinity, by Section 2. Pad it to
length \(n\) and use the
[isolated-cell sampling procedure](../harmonic-and-mixing-vacancy/mixing-vacancy.md)
at the fixed small time \(t\) of Section 2. On the event of no arrows
across the two box ends (probability \(b=e^{-4\lambda t}\)), choose
initially nonempty interior cells of length \(2h+j\) with pairwise
disjoint boundary edges. The number \(k_n\) of such cells tends to
infinity. Each is independently isolated with probability \(b\);
its output law, conditional on isolation, has a fixed-source submixture
of probability \(\epsilon>0\) by the finite-cell full-support
argument. Conditional on the flags and the complement output, the
\(s\) flagged cell words have the source law independently. Under the
box event, \(s\) has binomial law with parameters \(k_n,b\epsilon\).

Let \(Y\) be the conditional mean of \(T(A_t)\) given this information,
including whether the box event occurred. On that event the piece
matrices of \(Y\) are exactly the word products with \(B_j\) in the
flagged slots and \(P\) at both ends. Replace those slots by the one
shorter target \(W\), producing a deterministic final word \(W'\) of
length at most \(n\), conditional on the information. On each
remaining piece positivity and the comparisons multiply to give
\(Y_i\ge \alpha^{-s}T(W')_i\); on omitted pieces both operators vanish.
Monotonicity and (4) imply \(\rho(Y)\ge\alpha^{-s}H_n\).
We may discard the complement of the box event since \(\rho(Y)\ge0\).
Using (3) for these conditional mean operators now gives
\[
\rho(F_t(A))=\rho(\mathbb E Y)\ge
\frac{b}{d}\,H_n\bigl(1+b\epsilon(\alpha^{-1}-1)\bigr)^{k_n}.
\]
For sufficiently large \(n\) this exceeds \(H_n\), contradicting (2)
at the minimizing starting state. The proof treats an arbitrary finite
rank of \(P\).

This excludes all **convergent** vacancy powers. It does not itself
exclude bounded nonconvergent powers, oscillating or expanding
transfers with multiple fixed directions, or infinite-dimensional
representations; no critical infection rate, Lean certificate, or
external peer review is claimed.
