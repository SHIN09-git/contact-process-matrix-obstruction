# Four states: semisimple top vacancy modes cannot certify survival

In the fixed padded real matrix-product convention for the line contact
process at positive per-edge infection rate, a minimized certificate of
dimension at most four is impossible whenever
\[
D=C/\rho(C)\quad\hbox{has power-bounded powers}.
\]
Equivalently, all eigenvalues of the vacancy matrix on its largest-modulus
circle are semisimple. No vacancy-fixed-line simplicity, rational phase,
or bound on the **unscaled** vacancy powers is required. This strengthens
the [convergent-power theorem](../convergent-vacancy-all-dimensions/proof.md)
in four dimensions; it does not strengthen that theorem in dimensions
beyond four.

## 1. A blocked positive alphabet and its visible cones

As before, subtract a nonzero infimum via the stationary block if
necessary, and normalize to a positive word series with zero infimum
and \(g(\emptyset)=1\). Removing that common fixed block preserves the
spectral hypothesis: the complement is still minimized, and only a
single eigenvalue \(1\) has been removed. Put \(a=\rho(C)\ge1\) and use
\(\widehat N_w=a^{-|w|}N_w\), so \(\widehat N_0=D\). The normalized symbols
preserve the original intrinsic cone \(K\); the zero word closure also
holds for these scaled matrices. Cone Perron gives eigenvalue \(1\)
of \(D\). We do not assume the scaled word values with the original
boundaries are a contact-process supermartingale.

Start with this positive cone representation of the alphabet of
one-letter blocks. At a node of the reduction below, the alphabet
consists of all original words of a common length \(b\), with images of
the scaled matrices in that node. Its cone is full and proper, and its
symbol sum is \(S\). The distinguished vacancy symbol is the image of
\(D^b\), with bounded powers. We shall produce finitely many terminal
pieces and a common block size \(q\) such that the spectral radius of
each positive matrix from \(q\)-aligned products, sums and limits is
the maximum of its radii on these pieces.

* If \(S\) is cone-reducible, use the exposed-face restriction and
  quotient construction of the
  [visible-piece lemma](../convergent-vacancy-all-dimensions/proof.md).
  Every symbol preserves the flagged spaces since it is a positive
  summand of \(S\). Each restriction or quotient has smaller dimension,
  and the spectral maximum identity holds on the positive pair.
* If \(S\) is primitive, stop at this piece.
* For cone-irreducible \(S\), let \(E\) be its real peripheral space,
  \(Q\) the cone-positive recurrent projection and \(K_E=QK=K\cap E\)
  the peripheral cone. Use the [Perron and recurrent projection
  construction](../periodic-cone-four-states/proof.md). In particular
  \(S|_E\) is an irreducible cone automorphism of \(K_E\), \(E\)
  contains an interior Perron column of the ambient cone, and \(Q\)
  does not annihilate any nonzero positive vector. If \(E\) is the
  whole space, stop at this **full automorphism** piece.

The remaining situation at a node has \(2\le\dim E<d_{\rm node}\le4\),
since \(\dim E=1\) would be primitive.

If \(K_E\) is simplicial, its \(k=\dim E\) extreme rays are permuted
cyclically. The faces \(F_i=K\cap Q^{-1}(\mathcal R_i)\) for those rays
are sent into the next face by every \(b\)-letter symbol. Consequently
the alphabet of all \(bk\)-letter words acts on every \(V_i=\operatorname{span} F_i\)
and preserves its proper cone \(F_i\). Use these smaller-dimensional
restrictions and recurse, increasing the block size to \(bk\).
The ambient spectral radius of any positive aligned operator \(Y\)
is the maximum of its radii on the \(V_i\), even if their spans overlap
or do not exhaust the whole space. Indeed an ambient interior Perron
vector \(z\) of \(S\) lies in \(E\) and is a sum of nonnegative vectors
in the \(F_i\). For a fixed interior \(z\), the norm of a positive
operator \(A\) is at most a constant times \(\|Az\|\): use
\(-c z\le_K x\le_K c z\) for all unit \(x\), and boundedness of
order intervals relative to their order unit in a proper finite cone.
The latter bound follows, for example, by testing \(Az\pm Ax/c\)
with an interior dual row to bound their norms. Apply this norm bound
to \(Y^m\) and the decomposition of \(z\), then take \(m\)-th roots.
The reverse radius inequality follows from invariance of the spans.

If \(K_E\) is nonsimplicial, \(E\) has dimension three and \(\ker Q\)
is a line. Every extreme ray but any one still spans \(E\):
the canonical direct-sum decomposition in the
[periodic cone proof](../periodic-cone-four-states/proof.md)
has no ray summand, since the automorphism is irreducible and the cone
is nonsimplicial. For an extreme ray \(\mathcal R\), its lift
\(F_{\mathcal R}\) has one-dimensional or two-dimensional span.
Each alphabet symbol sends this face into \(F_{S_E\mathcal R}\),
where \(S_E=S|_E\). If one symbol \(A\) has \(QA|_{\ker Q}\ne0\),
there is at most one two-dimensional lift: its span contains \(\ker Q\),
whose image under \(QA\) must lie on the line of \(S_E\mathcal R\).
It follows that *every* symbol sends all extreme rays except at most
one into \(E\), so \(E\) is common invariant. Restriction to \(E\)
with cone \(K_E\) preserves spectral radii of the aligned positive
operators by the interior-order-unit test above. If there is no such
symbol, the line \(\ker Q\) is common invariant, and quotient by it
to \(E\) with cone \(K_E\). No nonzero positive vector lies in
\(\ker Q\), so this quotient also preserves the spectral radius of
every aligned positive operator, by projecting a nonnegative Perron
vector. Either way the child sum is the full automorphism \(S_E\).

All nonterminal branches decrease dimension, so this process gives
finitely many terminal pieces. Choose \(q\) a common multiple of
their block sizes (and hence of all intermediate block sizes).
Each block of original length divisible by \(q\) acts on every
terminal cone. All restrictions and quotients used in the tree
respect multiplication, real linear combinations and limits for
these aligned operators. Every use of a spectral maximum was for
positive such operators; this includes the particular expectations
below.

## 2. Aligned spectral comparison at positive time

Define \(P=\lim_{n\to\infty}n^{-1}\sum_{j=1}^n D^{qj}\), the
cone-positive projection onto the fixed space of \(D^q\).
It is nonzero and satisfies \(P D^q=D^q P=P\).
Use a fixed residue grid for positions: a finite set \(A\) is framed
by an interval starting at residue \(1\) and ending at residue \(0\)
modulo \(q\). Such frames can always be lengthened by multiples of
\(q\). Define \(T(A)=P\widehat N_A P\) using one of these frames;
the choice does not affect \(T(A)\). Evolved local frames are extended
on this same grid. Write \(H(A)=\rho(T(A))\) and
\(F_t(A)=\mathbb E_A T(A_t)\).

The spectral comparison from the
[convergent proof](../convergent-vacancy-all-dimensions/proof.md)
still gives \(\rho(F_t(A))\le H(A)\), with the following changes.
For each fixed copy count \(m\), choose each vacant gap independently
and uniformly from \(qN,q(N+1),\ldots,q(2N-1)\). The outer anchors
\(U,V\) can have arbitrary fixed lengths; every middle fragment has a
frame of length divisible by \(q\), so its placement and local output
grid are consistent. For each gap choice multiply the **original**
supermartingale inequality by \(a^{-L}\), where \(L\) is its initial
total framed length. In the finite-time expectation keep only frozen
anchors and the event that the independent fragment evolutions stay
in disjoint enlarging boxes (radii may be chosen uniformly in the
minimum gap length). On this event the exterior frame is the same
as initially, so scaling by \(a^{-L}\) is exactly evaluation with
the scaled letters. The frozen anchors cost a positive multiplicative
constant independent of \(m,N\). Middle fragment local frames extend
by multiples of \(q\), so each gap exponent changes by a fixed multiple
of \(q\) for each fixed trajectory, and
\[
\frac1N\sum_{j=N}^{2N-1}D^{qj+\delta}\ \longrightarrow\ P
\quad(\delta\in q\mathbb Z\ \text{fixed}).
\]
For such shifts all exponents are eventually nonnegative, and the
bounded powers allow a fixed shift or deletion without changing
the limit. The non-crossing event eventually holds on each fixed
independent fragment sample at fixed time. The scaled matrix products
are bounded by a constant to the total number of particles independent
of the gaps because \(D\) is power bounded, so choose the same small
positive Yule-moment time as in the convergent proof for these scaled
matrices. This justifies dominated convergence on those independent
samples; we need not bound the scaled expectation on discarded
events. Independent gap averages factor even after the frame shifts,
which depend only on the independent trajectories in this construction.

Thus for every \(m\),
\[
p_{U,V}\,\ell\widehat N_U P\,F_t(A)^m\,P\widehat N_Vr
\le \ell\widehat N_U P\,T(A)^m\,P\widehat N_Vr .
\]
Spanning rows and columns are unchanged by the positive word-length
scalings. The same matrix norm and root argument proves
\(\rho(F_t(A))\le H(A)\). The normalized vacancy projection
\(T(\emptyset)=P\) has radius one, so the uniform recovery event from
at most \(k\) sites gives \(H(A)\ge p_k>0\) in that range. As before
\(\inf H=0\) by the vanishing word sequence, padded on the right
with fewer than \(q\) zeros, which preserves the smallness of the
scaled word matrices.

## 3. A common aligned edit on all terminal pieces

Terminal pieces with image \(P_i=0\) contribute zero to every aligned
padded radius, so omit them. At every primitive terminal \(i\), choose
a nonzero positive column \(r_i\) obtained by applying \(P_i\) to a
cone vector. It is fixed by the image of \(D^q\). Choose a large common
\(h\) divisible by \(q\) so that the full uniform scaled word mixture
\(R=(\widehat N_0+\widehat N_1)^h/2^h\) is strictly positive on
each primitive terminal. On a terminal of block size \(b\), it is
exactly \(S_i^{h/b}/2^h\). For \(j\) divisible by \(q\) the source
mixture \(B_j=R D^j R\) has length \(2h+j\), and on each primitive
terminal it dominates a fixed strictly positive operator by the
same \(R_i r_i v_i\) comparison as in the convergent proof.

At a full automorphism terminal, every block symbol \(A\) satisfies
\(S_i^{-1}A\ge0\) and \(I-S_i^{-1}A\ge0\) on that cone. Extremality
therefore makes \(S_i^{-1}A\) a nonnegative scalar on each canonical
cone summand, and all symbols follow the same \(S_i\) permutation.
Irreducibility gives one cycle of summands, say of length \(s\).
Its vacancy \(D_i\) for a block of original length \(b\) has
spectral radius one since \(P_i\ne0\) and its powers are bounded.
Thus no vacancy phase weight vanishes. Moreover
\(D_i^s=c S_i^s\) for a scalar \(c>0\); since \(S_i\) is full
peripheral, all eigenvalues of \(D_i\) have modulus one and its
inverse powers are bounded. For any aligned word of length \(l\),
\(D_i^{-l/b}(\widehat N_W)_i\) is a nonnegative scalar on each
summand, by the common permutation. It is uniformly small
in norm when \((\widehat N_W)_i\) is small. Also \(B_j\) dominates
\(2^{-2h}D_i^{(2h+j)/b}\) on that cone by retaining the all-vacant
choice in each flank.

Take a sufficiently small actual scaled word matrix
\(\widehat N_W\) of length divisible by \(q\) from the vanishing
sequence (using bounded padding), and then pick \(j\) divisible by
\(q\) with \(2h+j\ge|W|\). Pad \(W\) on the right to length \(2h+j\).
On the primitive terminals, the padding has bounded norm uniformly
in \(j\), and the fixed source floor dominates the padded target by
a common factor \(\alpha<1\), using openness of strict positivity.
On the automorphism terminals the phase scalars can all be taken
less than \(\alpha 2^{-2h}\), so the same domination holds by the
all-vacant source term. The target is one deterministic word of
the exact source length.

Minimize \(H\) among framed words in length \(n\) along multiples of
\(q\). Those minima tend to zero with occupation counts tending to
infinity. Partition into aligned cells of length \(2h+j\).
The conditional flagged-source substitution argument of the
[convergent proof](../convergent-vacancy-all-dimensions/proof.md)
applies verbatim to the scaled transfer at both ends \(P\):
all fixed inter-cell word pieces have length divisible by \(q\),
and correlations of \(A_t\) are handled by the same isolation
conditioning. In each terminal, its conditional mean matrix
dominates the deterministic flagged-target substitution by a
factor \(\alpha^{-s}\). The spectral maximum over pieces then
lower-bounds the full conditional-mean radius by
\(\alpha^{-s}H_n\), where \(H_n\) is the length-\(n\) minimum.
The dimension-only mean-radius inequality and the binomial flag
moment again force \(\rho(F_t(A))>H_n\) for large length minimizers.
This contradicts Section 2 and proves the theorem.

The only four-dimensional transfers not covered jointly with the
simple-fixed-line result have a multiple fixed eigenvalue and
a nonsemisimple vacancy eigenvalue on the largest-modulus circle.
No four-state existence, critical-rate estimate, Lean verification
or external peer review is claimed.
