# No finite-dimensional real fixed padded survival certificate

On the line contact process, with recovery rate one and any finite
per-directed-edge infection rate \(\lambda>0\), there is **no finite
real dimension** in which a fixed padded representation
\[
G(W)=\ell N_W r,\qquad N_0=C,\quad N_1=M,\quad
\ell C=\ell,\ Cr=r
\]
is bounded below, satisfies \(LG\le0\) on all finite configurations,
and has \(G(\emptyset)>\inf_A G(A)\). No entrywise sign, diagonalizability
or bounded-power hypothesis is imposed on the transfer matrices. The
convention is fixed: one vacant/occupied symbol pair, fixed padded
boundaries, and this bounded supermartingale-based witness. This
does not rule out other forms of survival proof.

The [complete four-state proof](../four-state-exclusion/proof.md)
isolated its sole dimensional input: a finite reduction of positive,
length-aligned word operators to visible primitive or full-automorphism
pieces, preserving the maximum of their spectral radii. We now remove
that dimensional input. The replacement is a finite block-Hankel
factorization: compressing to an irreducible peripheral component
gives **one scalar series times the fixed peripheral automorphism**.
After removing the common phase, the smaller scalar memory keeps
the spectral radius of every positive word mixture.

## 1. The peripheral compression of a positive alphabet

Use the full proper intrinsically generated cone, as in the
[four-state proof](../four-state-exclusion/proof.md), after its
no-dimension-cost positive normalization. At any node use a finite
alphabet \(A_a\) of positive maps for all blocks of a common
original length \(b\), on a full proper cone \(K\). Put \(S=\sum_a A_a\).

If \(S\) is cone-reducible, make the exposed-face restriction and
pointed quotient of the
[visible-piece lemma](../convergent-vacancy-all-dimensions/proof.md).
Both children have smaller dimension, all alphabet maps preserve
the required spaces, and every positive word mixture has ambient
radius equal to the maximum over the two children. If \(S\) is
primitive, keep the node as a terminal.

For the remaining cone-irreducible nonprimitive case normalize \(S\)
by its spectral radius to obtain \(S_0\). Let \(E\) be its peripheral
space and \(Q\) the cone-positive recurrent projection onto it.
The [cone Perron/recurrent projection argument](../periodic-cone-four-states/proof.md)
gives an interior Perron column \(z\in E\), an interior Perron row
vanishing on \(\ker Q\), and the cone automorphism \(S_0|_E\) on
\(K_E=QK=E\cap K\). This automorphism is cone irreducible there:
preimage under \(Q\) of a proper nonzero invariant face gives one
in the original cone. In particular \(K\cap\ker Q=\{0\}\).
By the
[canonical extreme-ray decomposition](../periodic-cone-four-states/proof.md),
\(K_E\) splits as a direct sum of indecomposable cone summands,
cyclically permuted by this automorphism. Write \(p\) for the
number of summands, \(E_i\) for their spans, and \(K_i=K_E\cap E_i\).

For any extreme ray \(\mathcal R\subset K_E\), the face
\(K\cap Q^{-1}\mathcal R\) is sent by every alphabet map into the
next such face under \(S_0|_E\), because \(S\) does and these maps
are its positive summands. A word of length \(l\) in the node
alphabet therefore sends the lift of \(\mathcal R\) into the lift
of \(S_0^l\mathcal R\). Equivalently
\((S_0|_E)^{-l}Q A_W|_E\) has each extreme ray as an eigenray.
It is thus scalar on each indecomposable summand by the canonical
decomposition; the scalar is nonnegative, and may be zero.

Block now by \(p\) of the current letters, so the new letters
are all words of original length \(bp\). On a particular
summand \(E_i\), write \(T=S_0^p|_{E_i}\) and suppress the index \(i\).
Each word \(W\) of these new letters satisfies
\[
Q A_W|_{E_i} = u(W)\,T^{|W|},\qquad u(W)\ge0,\qquad
u(\emptyset)=1.
\tag{1}
\]
The compressed column map in (1) lands in \(E_i\). The automorphism
\(T\) has semisimple unit-modulus spectrum, including the
eigenvalue \(1\) on the nonzero component \(z_i\) of \(z\).
No finite order of \(T\) is assumed.

## 2. Remove unreachable and unobservable directions

On each summand let
\[
V_i=\operatorname{span}\{A_W x:x\in E_i,\ W
                  \text{ a word of the new blocks}\}.
\]
It is invariant under all new letters, and \(K\cap V_i\) is
full proper on \(V_i\): \(K_i\) spans \(E_i\), and its positive
images span \(V_i\). Throughout, a *positive mixture* means a finite
linear combination of word matrices with nonnegative coefficients,
including words of different block lengths. For each such operator
\(Y\), its original radius equals the maximum of the restriction
radii on the \(V_i\). The interior vector \(z=\sum_i z_i\)
belongs to their sum. For any positive map \(B\), its norm is at
most a fixed constant times \(\|Bz\|\) by the order-unit inequality.
Apply this to \(Y^m\) and use the fixed sum to bound its growth by
the maximum growth of the restrictions; the reverse bound is
invariance. No direct-sum or disjointness of the \(V_i\) is needed.

Within \(V_i\), quotient by the common invariant unobservable space
\[
Z_i=\{x\in V_i:Q A_U x=0\text{ for every blocked word }U\}.
\]
It lies in \(\ker Q\), so contains no nonzero positive vector.
Thus restriction to \(V_i\), then passage to this quotient, does
not lose the spectral radius: project a cone Perron vector of
the positive restriction into the quotient, and use the reverse
spectral inclusion. The quotient cone would also be proper,
since \(Z_i\) misses the positive cone and is annihilated by
the interior row; for the next reduction we only need the
original positive Perron vector.

## 3. Block Hankel factorization and untwisting

On a fixed summand define the block columns and rows
\[
B_V=A_V|_{E_i}\,T^{-|V|},\qquad
R_U=T^{-|U|}\,Q A_U|_{V_i}.
\]
Equation (1) gives the exact pairing
\[
R_U B_V=u(UV)I_{E_i}.
\tag{2}
\]
The scalar Hankel array \(u(UV)\) has finite rank \(m\);
for example apply the block pairings to any fixed nonzero
input in \(E_i\) and coordinate that does not annihilate it.
Choose words \(V_1,\ldots,V_m\) giving independent spanning
scalar columns, and \(m\) test rows giving an invertible
scalar pairing matrix. Then the subspaces \(B_{V_j}E_i\) in
the quotient \(V_i/Z_i\) form a basis of copies of \(E_i\).
For independence, test a relation \(\sum_j B_{V_j}x_j=0\)
on those rows and use invertibility to get every \(x_j=0\).
For spanning, express each scalar column of \(V\) as a
linear combination of the chosen columns; by (2) the block
column difference is annihilated by every \(R_U\), so
vanishes in the quotient.

Let \(u_V\in\mathbb R^m\) be the scalar column coordinates.
Prepending a letter gives a well-defined linear map \(H_a\)
with \(H_a u_V=u_{aV}\), since any scalar column identity
continues to hold when the row prefix is extended by that
letter. Let \(r_u=u_\emptyset\), and \(\ell_u\) be the row of
empty evaluations, giving
\(\ell_u H_W r_u=u(W)\).
The above block identification of the quotient is
\(\mathbb R^m\otimes E_i\); the operator \(A_a\) acts on it
as \(H_a\otimes T\), because \(A_a B_V=B_{aV}T\).
Both boundaries of the scalar series are minimal by the
chosen scalar column and row rank.

The scalar memory carries a full proper positive cone
\[
J=\overline{\operatorname{cone}\{H_W r_u\}}.
\]
It spans by construction. All observable rows are
nonnegative on its generators by (1); if a vector lies in
both \(J\) and \(-J\), those rows annihilate it, so it is zero.
The \(H_a\) preserve \(J\). No positive scalar entries in the
chosen basis are required.

For any finite positive mixture of word matrices whose
memory component is \(B=\sum_W p_W H_W\) with \(p_W\ge0\),
the quotient operator is \(\sum_W p_W H_W\otimes T^{|W|}\).
Over the complex numbers its spectral blocks are
\(B_\mu=\sum_W p_W\mu^{|W|}H_W\) for unit-modulus eigenvalues
\(\mu\) of \(T\). The eigenvalue \(1\) gives the untwisted
block \(B\). Every other block has radius at most \(\rho(B)\).
Indeed fix an interior column \(w\in J\) and an interior
row \(\psi\in J^*\). A positive memory map \(Z\) has
\(\|Z\|\le c\,\psi Zw\) by compactness of the positive
unit-norm operators. Expanding powers of \(B_\mu\), taking
the norm triangle inequality, and applying this bound to
each positive product gives
\(\|(B_\mu)^n\|\le c\,\psi B^n w\).
Take \(n\)-th roots. Thus the full quotient radius equals
\(\rho(B)\). This covers positive sums of **unequal word
lengths**, including the weighted random-gap matrices times
a fixed reflecting output mixture. The memory map is
also linear and multiplicative for all aligned operators:
in the tensor identification it is restriction to the
invariant subspace \(\mathbb R^m\otimes\mathbb R z_i\).
So it commutes with the restrictions, quotients, positive
sums, products and limits used later.

## 4. Termination and the same spectral contradiction

Each new memory dimension is strictly smaller than the
parent dimension \(d\). If \(p\ge2\), then
\(Q V_i\subset E_i\) is a proper subspace of \(E\), so
\(\dim V_i<d\). If \(p=1\), nonprimitivity gives
\(\dim E_i=\dim E\ge2\), and
\(m\dim E_i=\dim(V_i/Z_i)\le d\) yields \(m<d\).
Thus the newly obtained positive alphabets can be treated
recursively by the same two reductions. This takes finitely
many branches and ends in only primitive positive alphabets.
A single \(q\) divisible by all their original block sizes
makes every preceding operation well-defined for the
aligned words. For positive aligned word mixtures the
original spectral radius is, through the exact maximum
and untwisting identities, the maximum of the terminal radii.

This is precisely the spectral input of the
[four-state argument](../four-state-exclusion/proof.md);
its Sections 2–5 are not dimension restricted. For clarity,
the ingredients carry over as follows.

* The terminal vacancy radii after dividing the original \(C\)
  by \(\rho(C)\) have maximum one in the corresponding aligned
  powers. Take the largest visible unit-circle Jordan order,
  and average the polynomially normalized vacant powers.
  On each positive terminal they have a positive limit
  \(L_i\), nonzero on some terminal and fixed by the aligned
  vacancy. The largest Jordan order occurs at the positive
  spectral phase on each active cone, by the positive
  test-row argument. No original full-space limit is assumed.
* The reflecting-seam estimate is first applied at finite
  gap range to the original supermartingale, which is never
  replaced by one for a memory space. Nonnegative weighted
  words enter the inequality before any limits. The spectral
  maximum and memory restriction identities just proved apply
  at that step, and only then do we let the gap range grow
  on each terminal. This produces the same finite-time
  bound with factor \(e^{4\lambda t}\).
* Since all terminals are primitive, a nonzero leading
  nilpotent has positive trace after a sufficiently high
  primitive sum power; hence some actual nonempty word
  has positive aligned radius if the Jordan order is
  positive. For order zero one may use the empty state.
  Uniform finite-cell accessibility then bounds the
  nonempty radius below on bounded occupied cardinality.
  The original vanishing word sequence gives small words
  on all terminals because those maps are restrictions and
  quotients (including the invariant memory restriction).
* Primitive terminal flanks around an arbitrary aligned
  vacancy run dominate a fixed strictly positive block on
  every active piece, since the leading limit supplies a
  positive fixed column. A sufficiently small nonempty
  target can be chosen to have the same length as the source
  with no long padding. The fixed-length simultaneous edit,
  dimension-only mean-radius bound and nonempty flagged-cell
  substitution then give the contradictory growth factor
  from the four-state proof.

All traces, limits, expectation comparisons and recursions are in
finite dimensions. This proves the nonexistence theorem for all
finite real dimensions under the fixed padded line certificate
convention. It is not an upper/lower estimate for any critical
parameter, a theorem about arbitrary infinite-state certificates,
a Lean verification, or external peer review.
