# All real transfers with a mixing vacancy matrix are obstructed

Use the [line contact process and fixed boundary convention](../../two_state_obstruction.tex). Thus \(\ell C=\ell,\ Cr=r,\ G(W)=\ell N_Wr\) with \(N_0=C,N_1=M\). The rate is \(\lambda>0\) per oriented birth edge and each occupied site recovers at rate one.

**Theorem.** Suppose the finite real matrix \(C\) has a simple eigenvalue \(1\), and every other eigenvalue is strictly inside the unit circle. If \(G\) is bounded below and \(LG\le0\) on all finite states, then \(G(A)\ge G(\emptyset)\) on all finite states. The occupied transfer \(M\) and the boundaries may have arbitrary signs. No monotonicity or preassigned common positive cone is required. This includes every fixed finite vacancy reset \(C^k=r\ell/(\ell r)\) for some \(k\), but does not cover general nonmixing \(C\).

The new step beyond the [primitive-cone proof](../primitive-vacancy/proof.md) is to force a **random source word** in each of many isolated cells, rather than requiring a deterministic all-zero source. Its average transfer has positive access to all relevant directions, even when the original fixed boundaries are on the edge of the intrinsic cone.

## 1. The signed problem is positive as a scalar word series

If either boundary vanishes the conclusion is immediate. Otherwise \(b=G(\emptyset)=\ell r\ne0\), since the fixed eigenvalue is simple. Put \(g=G/b\). We have \(C^k\to r\ell/b\). For \(b<0\) the assumed lower bound on \(G\) bounds \(g\) above. For any word \(W\), placing \(q\) copies with successively long gaps gives values tending to \(g(W)^q\); therefore \(g(W)\le1\) and \(G(W)\ge b\).

Take \(b>0\), renormalize \(\ell\) so that \(\ell r=1\), and use \(P=r\ell,\ g(W)=\ell N_Wr\). If \(g(A)<0\) somewhere, take two copies separated by a long gap with room for external births. Their drift tends to \(2g(A)Lg(A)\le0\), hence \(Lg(A)=0\). Using \(A\) beside an arbitrary word \(B\) now gives \(g(A)Lg(B)\le0\), hence \(Lg(B)=0\). In either limit each move changes one word, and replacing the central vacancy power by \(P\) produces the product of the two scalar evaluations. By the [harmonic trace theorem](harmonic.md), a finite matrix series of this type with a single fixed eigenline at eigenvalue 1 must be constant if harmonic. This contradicts the negative value. Thus \(g\ge0\). A zero on a finite nonempty set would propagate to the empty set along recoveries since \(Lg\le0\); hence \(g>0\).

The total rate out of a state with \(j\) occupied sites is at most \((1+2\lambda)j\). The \(j\) recoveries alone and the nonnegativity of all successor values therefore imply, by induction from the empty value one,
\[
g(A)\ge(1+2\lambda)^{-|A|}. \tag{1}
\]
Also \(g(A_t)\) is a nonnegative supermartingale for any finite initial state (stop before exiting boxes, then Fatou and nonexplosion). This use of superharmonicity requires no upper bound on \(g\).

## 2. Intrinsic cone and matched-length source/target mixtures

Minimize the representation by restricting to the span of \(N_Wr\) and quotienting by vectors annihilated by all \(\ell N_U\). The normalized boundaries and scalar word function are preserved, and the vacancy matrix remains mixing at its fixed point. In the minimized space set
\[
\mathcal K=\overline{\operatorname{cone}\{N_Wr : W\text{ a finite word}\}}.
\]
It is full-dimensional by reachability and pointed by observability: if \(x,-x\in\mathcal K\), all the nonnegative functionals \(\ell N_U\) on this cone annihilate \(x\), hence \(x=0\). Nonnegativity of those functionals follows from \(g(UW)>0\) on its generators and closure. Both transfers preserve \(\mathcal K\). In particular every normalized mixture of products of the transfers preserves it.

Choose a convex mixture \(R\) of word matrices such that \(Rr\) is interior to \(\mathcal K\), and a convex mixture \(L\) with \(\ell L\) interior to the dual cone. For example take positive averages of independent reachable columns and independent observable rows. Each family generates a full-dimensional simplicial subcone and its positive average is interior to that subcone. The column words can be padded **on the right** by zeros to a common length within their family (without changing \(N_Wr\)); the row words can be padded **on the left** to a common length (without changing \(\ell N_W\)). The two lengths need not be equal. Thus \(R,L\) can be taken as mixtures **within** fixed lengths.

Suppose \(g(W)<1\) for a particular word of length \(m\). Fix \(g(W)<\alpha<1\) and define
\[
A_s=R C^{2s+m} L,\qquad B_s=R C^s N_W C^s L.
\]
Both are convex mixtures of words of the **same** length \(T\) for each \(s\). The difference \(\alpha A_s-B_s\) tends to
\((\alpha-g(W))(Rr)(\ell L)\), which takes every unit vector of \(\mathcal K\) uniformly strictly into its interior. Compactness of the intersection of \(\mathcal K\) with the unit sphere gives, for some finite \(s\),
\[
B_s\le_{\mathcal K}\alpha A_s . \tag{2}
\]
Here \(X\le_{\mathcal K}Y\) means \((Y-X)\mathcal K\subseteq\mathcal K\). Fix such \(s,T\) and call the corresponding source and target word distributions \(\mu_A,\mu_B\). This comparison may fail for a deterministic all-zero source if the chosen boundary rays are not interior; the two mixtures supply the missing access.

## 3. Minima occur at positive linear occupation density

Let \(g_n\) be the minimum over all words of length \(n\), and choose a minimizing initial word \(W_n\) supported in \([1,n]\). This minimum is positive by Step 1. Since \(N_W C^q\to N_WP\), a rank-one matrix with sole possibly nonzero eigenvalue \(g(W)<1\), for large fixed \(q\) the spectral radius of \(N_W C^q\) is strictly less than one. Repeating that fixed word and padding with zeros gives \(g_n\le K_0 e^{-c n}\) for some \(c>0\), by the matrix power bound. The lower bound (1) then forces the minimizing word to have at least \(c_0 n\) occupied sites for all sufficiently large \(n\), for some \(c_0>0\).

Partition \([1,n]\) into full length-\(T\) cells and a possible short remainder. At least \(c_0 n/T-O(1)\) cells initially contain an occupied site. From these choose one parity of the cell index, losing at most half in the worst case, then drop cells touching the two box ends. This gives \(k\ge c_1 n-O(1)\) initially nonempty candidate cells with disjoint sets of boundary edges, all away from the box ends. In particular there is at least one intervening cell between consecutive candidates. The choice depends only on the deterministic minimizing initial word.

## 4. Isolate cells, substitute their source mixtures in expectation

Fix \(t>0\), independent of \(n\). Require that no arrows cross the two ends of \([1,n]\) in either direction up to \(t\); denote this event by \(H\). It has probability \(e^{-4\lambda t}>0\). On \(H\), the process stays in the box. Each candidate cell is itself isolated if there are no arrows in either direction across its two boundaries in \([0,t]\). The isolation events use disjoint arrow clocks, independent of \(H\), and have the same probability \(p=e^{-4\lambda t}>0\).

Conditional on its boundary being isolated, a cell starting with any nonempty configuration can reach **any** word of length \(T\) at time \(t\) with positive probability. A finite path is to infect the entire cell and then recover just the unwanted sites; the event of executing the required clocks in order within \(t\), with no other internal events, has positive probability. (The all-zero destination is reached by recoveries.) There are finitely many initial states and source words, so each of these finite-cell output laws dominates the fixed measure \(\epsilon\mu_A\) for some common \(0<\epsilon<1\). Write each law as this submixture plus its residual probability mass.

For precision about conditional independence: expose all boundary arrow histories first. Isolated cells do not influence and are not influenced by their exteriors. Their internal clock processes are independent of each other and of the trajectory on the complement of the isolated cells. For the final output in such a cell use the equivalent sampling rule of an independent \(\epsilon\)-probability flag followed by the source distribution \(\mu_A\) if flagged, and its residual distribution otherwise. Conditional on the complement output, the unflagged isolated outputs and the flags, the flagged cell words are independent with common distribution \(\mu_A\). This sampling rule concerns only their final states, not an alteration of any contact-process law.

If \(j\) cells are flagged, conditional expectation of the scalar word value is the word product with \(A_s\) at those \(j\) positions, and with the other word pieces fixed. By (2) and preservation of the cone at all other factors, this is at least \(\alpha^{-j}\) times the corresponding value with \(B_s\) in those positions. The latter is an average of genuine length-\(n\) word values and hence at least \(g_n\). The number \(j\), conditional on \(H\), has binomial law with \(k\) trials and probability \(p\epsilon\): the isolations are independent and the auxiliary mixture flags use independent randomness with the same probability \(\epsilon\) in every isolated cell. Taking expectations and using nonnegativity on the complement of \(H\) yields
\[
\mathbb E_{W_n}g(A_t)
\ \ge\ e^{-4\lambda t}\,g_n
      \bigl(1+p\epsilon(\alpha^{-1}-1)\bigr)^k.
\]
For large \(n\) the multiplier of \(g_n\) is greater than one. Superharmonicity gives the opposite bound \(\mathbb E_{W_n}g(A_t)\le g_n\). This contradiction excludes \(g(W)<1\) and proves the theorem.

The proof uses a finite-time Markov process on the line and positivity of its scalar harmonic candidate. It does not assert that the signed word series has a finite nonnegative matrix realization. No claim is made here about a complementary eigenvalue on the unit circle, an expanding vacancy direction, or multiple fixed eigenvectors.
