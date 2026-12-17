# Primitive averaged transfer: a three-state obstruction without a vacancy-spectrum hypothesis

Use the [line generator and padded boundary convention](../../two_state_obstruction.tex), and assume \(G\) is bounded below, \(LG\le0\), and \(G(A)<G(\emptyset)\) somewhere. The issue here is a different primitivity condition than positivity of the vacancy matrix. We may take \(\lambda>1\), since the [component-count argument](../beyond-two-states/low-rank-and-symmetry.md) rules out certificates at smaller rates.

Let \(g\) be a positive affine normalization of the scalar word function with \(g(\emptyset)=1\) and \(Lg=LG\) up to a positive factor. If \(G\ge0\), simply divide by \(G(\emptyset)>0\); any zeros are impossible under the drift and the recovery path to the empty state. If \(G\) has a negative value, choose \(c>0\) so \(G+c>0\) and let \(g=(G+c)/(G(\emptyset)+c)\). The latter has a representation obtained by adjoining a one-dimensional constant block to the original. Minimize this scalar representation, with normalized matrices and boundaries again denoted by \(C,M,\ell,r\). Form its intrinsic proper cone \(K=\overline{\operatorname{cone}\{N_Wr\}}\) as in the [mixing result](../harmonic-and-mixing-vacancy/mixing-vacancy.md) and set \(S=C+M\).

**Theorem.** For an original representation of dimension at most three, it is impossible for some power of \(S\) in this minimized normalization to send every nonzero element of \(K\) into \(\operatorname{int}K\). In particular a strictly positive averaged transfer cannot rescue a signed three-dimensional model with expanding or multiple fixed directions of \(C\). We do not assume either symbol is itself primitive or that it is entrywise nonnegative. The primitivity of \(S\) is a genuine extra hypothesis.

## 1. How to use the primitive average

Write \(\mu=\inf_A g(A)<1\). By the [stochastic-block criterion](../power-bounded-vacancy/proof.md), no equal-length source mixture \(A\) and at-most-that-length target mixture \(B\) can satisfy \(B\le_K\alpha A\) for some \(\alpha<1\); this criterion did not require power-bounded vacancy. It needs just positive word values and sufficiently many initially nonempty candidate cells. A minimizing word's number of occupied sites automatically tends to infinity: from size at most \(k\), forbidding all arrows out of the initial occupied sites for a fixed time and recovering them all has a positive probability \(p_k\) independent of the positions, giving \(g(A)\ge\mu+(1-\mu)p_k\). Thus for every fixed cell length the number of disjoint eligible cells diverges.

Choose \(R=S^h/2^h\) strictly positive on the cone. It is a mixture of length-\(h\) word matrices. For fixed interior \(u\in K,f\in K^*\) with \(fu=1\), there is \(\epsilon>0\) such that \(R\ge_K\epsilon u f\), by testing on the compact base \(f=1\). If the word matrices \(N_W\) are unbounded in norm, the positive-map evaluations \(f N_W u\) must be unbounded. Indeed every unit vector is order-bounded between \(-a u\) and \(a u\) with \(a\) uniform, and a positive vector's norm is controlled by \(f\) times a constant. Applying \(N_W\) bounds its operator norm by a constant times \(fN_Wu\). But
\[
R N_W R \ge_K \epsilon^2(fN_Wu)\,u f.
\]
For a sufficiently large value this source dominates \(2I\) in cone order (\(u f\) is strictly positive, so it dominates a fixed positive multiple of \(I\)). The target empty word is \(I\), shorter than the source. This is impossible by the criterion. Consequently the whole word semigroup is bounded, not just \(C\).

Set \(B_0=S/2\), the unbiased one-letter mixture. Its powers are bounded averages of word matrices, so \(\rho(B_0)\le1\). If \(\rho(B_0)<1\), the target \(B=B_0^j\), of length \(j\), is arbitrarily small in norm. The source \(A=R C^j R\), of length \(j+2h\), uniformly dominates a fixed strictly positive map: choose \(R\ge_K \eta r f\) and use \(C^j r=r\), giving \(A\ge_K\eta Rr f\). For large \(j\), \(B\le_K\tfrac12 A\), again impossible.

Thus \(\rho(B_0)=1\). Primitivity gives positive interior Perron vectors \(z,\phi\) with \(\phi z=1\) and \(B_0^k\to z\phi\). They satisfy the stronger scalar identity
\[
\phi N_W z=1\quad\text{for all words }W. \tag{1}
\]
To prove it, let \(s=\sup_W \phi N_Wz\), finite by joint boundedness and at least one. Compactness of the closure of the word matrices gives a row \(f\), a limit of \(\phi N_U\), with \(fz=s\). Then \(fN_Wz\le s\) for all \(W\), and the average over any fixed length equals \(f B_0^{|W|}z=s\); hence every term equals \(s\). In particular \(f B_0^k N_Wz=s\) for all \(k\). Pass to the limit to obtain (1).

## 2. A shared stationary boundary causes a strict finite-time gap or a dimension reduction

Suppose \(\phi C=\phi M=\phi\). Scale \(r\) and \(\ell\) reciprocally to have \(\phi r=1\). Since \(B_0^j r\to z\) and \(\ell B_0^j r\) averages words, \(\ell z\ge\mu\).

If \(\ell z>\mu\), choose a length \(T\) so that \(\ell B_0^T x\ge\mu+\delta\) uniformly for all \(x\in K\) with \(\phi x=1\), for some \(\delta>0\). This uses uniform convergence on the compact base to \(z\phi\). Start from any nonempty finite state and isolate the block of length \(T\) starting at its **leftmost** occupied site by forbidding boundary arrows up to time 1. There is then never any infection to the left of it. Its interior law has a fixed positive uniform-word submixture, by the same finite cell path argument as in the mixing result. Conditional on that flag and the exterior, its contribution is \(\ell B_0^T N_Vr\ge\mu+\delta\), since \(\phi N_Vr=1\) for any right exterior word. The isolation and mixture flag have a positive probability bounded below over all initial states. All other outcomes have \(g\ge\mu\). This gives a uniform positive gap \(g(A)\ge\mathbb E_A g(A_1)\ge\mu+\delta'\) for every nonempty \(A\); as \(g(\emptyset)=1>\mu\) this contradicts the infimum.

If \(\ell z=\mu\), then \(\ell N_W z\ge\mu\) by the limit of \(\ell N_W B_0^j r\). Their mean for each fixed length equals \(\ell z=\mu\), so each equals \(\mu\). Therefore \(\ell-\mu\phi\) annihilates the invariant span of \(N_Wz\). The function \(g-\mu\) has this modified boundary and is represented in the quotient by that nonzero span. Subtracting the constant preserves the drift and the survival-certificate difference. In dimension at most three the quotient is at most two-dimensional and the [original obstruction](../../two_state_obstruction.tex) excludes it. A shared \(z\) instead of a shared \(\phi\) has the symmetric proof by using the rightmost cell and transposition, i.e. spatial reflection.

## 3. Application to dimension at most three and to the affine shift

First suppose the minimized positive scalar has dimension at most three. Put
\(\mathcal U=\operatorname{span}\{\phi N_W\}\)
and \(\mathcal V=\operatorname{span}\{N_Wz\}\).
By (1), the pairing of \(\mathcal U\) with \(\mathcal V\) has rank one, and
\(\dim\mathcal U+\dim\mathcal V\le d+1\).
If either dimension is one the corresponding vector \(\phi\) or \(z\) is fixed by both symbols (the possible multiplicative constants equal one by (1)); Step 2 applies. Otherwise the only case is dimension three with \(\dim\mathcal U=\dim\mathcal V=2\).

The line \(\mathcal U^\perp\cap\mathcal V\) is invariant under both transfers; take its generator \(w\). Complete the basis \(w,z,x\) with \(\phi x=0\). Both symbols are then upper triangular, of the form
\[
N_a=\begin{pmatrix}
\beta_a & u_a & k_a\\
0 & 1 & v_a\\
0 & 0 & \xi_a
\end{pmatrix}.
\]
Here \(\phi z=1\), and \(\mathcal V\) is spanned by \(w,z\). Since \(B_0z=z,\ \phi B_0=\phi\), one has \(u_0+u_1=0\), \(v_0+v_1=0\). If \(\beta_0=1\), power-boundedness of \(C=N_0\) on \(\mathcal V\) forces \(u_0=0\), hence \(u_1=0\) and the common right vector is \(z\). If \(\xi_0=1\), power-boundedness on the quotient by \(\mathbb Rw\) similarly gives \(v_0=v_1=0\), so \(\phi\) is common. These cases are already excluded. Otherwise \(1\) is algebraically simple for the bounded vacant transfer \(C\); the [power-bounded result](../power-bounded-vacancy/proof.md) excludes it.

Finally consider the affine shift of a sign-changing \(G\). If minimization reduced the augmented representation to dimension at most three, the preceding argument applies. Otherwise it has dimension exactly four, so the full direct summand for the added constant survives (the original dimension was at most three). It is explicitly a common eigenline at 1 for \(C,M\), with corresponding dual eigenline. Since the primitive \(B_0\) has spectral radius 1 and a simple Perron eigenvalue, these are its Perron lines. After normalizing \(\phi r=1\), the quantity \(\ell z\) in Step 2 is then exactly the normalized added constant \(c/(G(\emptyset)+c)\). This is greater than \(\mu=\inf (G+c)/(G(\emptyset)+c)\), since \(G\) has a negative value. The strict finite-time gap in Step 2 applies without a dimension reduction. This completes the claimed dichotomy.

The hypothesis can be checked on the intrinsic cone for the stated normalization. We do not assume that all triples have primitive \(S\), or infer nonnegative matrix entries from positive scalar word values. Reducible and genuinely periodic averaged transfers outside the power-bounded simple-line case remain to be analyzed.
