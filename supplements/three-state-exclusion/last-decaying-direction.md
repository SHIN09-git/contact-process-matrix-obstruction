# Eliminate the last case: two fixed directions and one positive decaying direction

Continue the [near-minimum and invariant-face reduction](near-minimum.md). We have a normalized three-state candidate \(g=\ell N_Wr>0\), \(g(\emptyset)=1\), \(Lg\le0\), \(\inf g=0\). The vacancy matrix is \(C=P+tQ\), where \(0<t<1\), \(P,Q\) are complementary projections of ranks two and one, \(Pr=r,\ell P=\ell\), and \(P=\lim C^n\). The real finite matrices preserve a proper cone \(K\) with boundaries \(r\in K,\ell\in K^*\); for a generator \(z\) of an invariant cone ray, \(Cz=z,\ Mz=mz,\ 0\le m<1,\ \ell z>0,\ r\notin\mathbb R z\).

## 1. Quotient and an exact dominance test

The cone \(PK=K\cap\operatorname{im}P\) is a full planar proper cone, and the ray of \(z\) is one of its two extreme rays. Choose its other generator \(u\) scaled so \(r=\delta z+u\), \(\delta\ge0\). For every word \(W\), whose occupied set is \(A\), its plane transfer in the basis \((z,u)\) is
\[
T_W=\left.PN_WP\right|_{\operatorname{im}P}
=\begin{pmatrix}m^{|A|}&p(W)\\0&q(W)\end{pmatrix},
\qquad p(W),q(W)\ge0 .
\]
Here \(m^0=1\) even when \(m=0\). Both signs follow from preservation of the planar cone. The lower diagonal \(q(W)\) is itself a scalar matrix product of dimension at most two, on the quotient by \(\mathbb Rz\). The left boundary there is the functional selecting the \(u\)-coordinate after \(P\), and the right boundary is the image of \(r\), with \(q(\emptyset)=1\). The vacancy matrix on the quotient has fixed eigenvalue \(1\) simple and the other eigenvalue \(t\in(0,1)\); its powers converge to the rank-one boundary projection. In particular word values \(q\) and their local generator expressions factor when two blocks are separated by gaps tending to infinity.

Let \(D_W\) denote the plane projection of the matrix-level generator over moves in the word \(W\) padded with one zero at each end. This is upper triangular. Its diagonal entries are the scalar drifts \(L(m^{|A|})\) and \(Lq(A)\). Its upper-right entry is at least \(-d(A)p(W)\) where \(d(A)\) counts the total rate of jumps, because each successor word gives a nonnegative plane transfer.

**Dominance test.** If the two diagonal entries of \(T_W\) differ, whichever is strictly larger is positive and its corresponding generator diagonal in \(D_W\) is at most zero. If both transfer diagonals are equal and positive, their two generator diagonals cannot both be strictly positive.

To prove the test, put \(k\) copies of \(W\) between two fixed anchor words, with gaps tending to infinity for each fixed \(k\). One may average a finite list of possible anchor words independently on each side. The planar anchor rows and columns span the plane/dual plane by observability and reachability, since they are just \(\ell N_UP\) and \(P N_Vr\); all are nonnegative in the planar cone basis. Take averages giving strictly positive row \(\alpha\) and column \(\beta\). Then \(Lg\le0\) yields
\[
\alpha\left(\sum_{i=0}^{k-1}T_W^i D_W T_W^{k-1-i}\right)\beta
+\alpha' T_W^k\beta+\alpha T_W^k\beta'\le0, \tag{1}
\]
where \(\alpha',\beta'\) are the fixed averaged local anchor drifts. Every move affects just its own padded block, so long-gap limits with multiple blocks follow by replacing their finite gap powers with \(P\).

For distinct diagonals of \(T_W\), let \(\rho>0\) be the larger and \(E_\rho\) its spectral projection. This projection is nonnegative as the limit of \(T_W^k/\rho^k\). The contribution from that simple mode to (1) is \(k\rho^{k-1}\alpha E_\rho\beta\) times the larger-mode transition derivative, exactly the corresponding diagonal entry of \(D_W\) by triangularity. More explicitly \(E_\rho D_W E_\rho=\operatorname{tr}(E_\rho D_W)E_\rho=(D_W)_{ii}E_\rho\). The other modes and anchor terms are \(O(\rho^{k-1})\) as \(k\to\infty\), by the geometric sum for distinct roots. Thus (1) forbids a strictly positive such diagonal.

For equal diagonals \(\rho>0\), suppose both generator diagonals are at least \(\gamma\rho\) with \(\gamma>0\). In each path contributing to \(T_W^k\), at most one of the factors uses its off-diagonal entry \(p(W)\); the other factors are diagonals. If \(p(W)>0\), replacing each factor once by the corresponding entry of \(D_W\) yields at least \((k-1)\gamma+\min(0,(D_W)_{12}/p(W))\) times that path's weight. Extra terms with a positive \(D_W\)-entry where \(T_W\) has zero are harmless. If \(p(W)=0\), \((D_W)_{12}\ge0\) and the bound is \(k\gamma\). Since \(\alpha,\beta\) have positive coordinates, the anchor terms in (1) are bounded below by a fixed negative multiple of \(\alpha T_W^k\beta>0\). For large \(k\) this again contradicts (1).

## 2. The quotient word function is positive and has infimum zero

If \(m=0\) and a nonempty \(W\) has \(q(W)=0\), then \(T_W^2=0\). Two copies of \(W\) far apart would have \(g\to0\), contrary to the recovery lower bound \(g(A)\ge(1+2\lambda)^{-|A|}\), since their total particle count is fixed. If \(m>0\) and \(q(W)=0\), append a long contiguous run \(I_N\) after a large gap. The limit of the quotient word value is zero, by the rank-one quotient vacancy limit, whereas the face diagonal is \(m^{|A|+N}>0\). The divided face drift on a configuration of \(n\) particles and \(c\) occupied runs is
\[
a(A)=\frac{L(m^{|A|})}{m^{|A|}}=(1-m)(n/m-2\lambda c).
\]
This adds for the two separated blocks, and \(a(I_N)\to+\infty\) with \(N\). Choosing fixed large \(N\) and then a large **finite** gap contradicts the face-dominant test of Step 1. Thus \(q(W)>0\) in both cases.

The [near-minimum lemma](near-minimum.md) already gives word matrices \(N_{W_i}\to0\) in the original representation. Since \(q(W)\) is a fixed boundary evaluation of the quotient word matrix (equivalently a linear functional of \(N_W\)), it follows immediately that \(\inf q=0\).

If \(m=0\), the quotient is strictly dominant at every nonempty word, so \(Lq\le0\) by Step 1. Its positivity, \(q(\emptyset)=1\) and \(\inf q=0\) would give a two-dimensional certificate \(1-q\), impossible by the [original theorem](../../two_state_obstruction.tex). Hence take \(m>0\). If the quotient has minimal dimension one then \(q(A)=d^{|A|}\) with \(0<d<1\) by positivity and infimum zero. On a sufficiently long contiguous run, both diagonal scalar drifts are positive (only two external birth edges), contrary to the distinct- or equal-diagonal test. We may therefore take the minimally two-dimensional, positive quotient. It has some \(Lq(W)>0\), since otherwise \(1-q\) is again a two-dimensional certificate.

## 3. Opposing dominant modes force a scalar superharmonic geometric mean

For a finite nonempty shape \(A\) put
\[
r(A)=\log\!\left(q(A)/m^{|A|}\right),\qquad
b(A)=Lq(A)/q(A),
\]
and use \(a(A)\) as in Step 2. In sums over separated shapes, \(r,b\) converge to the sums of the original terms as the gaps grow because of the rank-one quotient separator; \(a\) already adds exactly whenever the gaps are nonempty. Therefore no **integer multiset** of finite shapes can have total \(r>0\) and total \(b>0\): a sufficiently far finite separation would contradict quotient dominance. Likewise no such multiset can have total \(r<0\) and total \(a>0\).

There are shapes of both signs of \(r\). If none were positive, a long contiguous run (where \(a>0\)) must have \(r=0\). Taking many copies of it and one negative-\(r\) shape would contradict the face rule. Thus \(r\) would be identically zero, contrary to minimal dimension two of \(q\). Some shape has \(b>0\) by Step 2; its \(r\) must be negative, since \(r>0\) is forbidden and \(r=0\) could be combined in many copies with one positive-\(r\) shape. In particular any zero-\(r\) shape has \(a,b\le0\) by the two analogous mixtures. Long contiguous runs then provide positive \(a\) at positive \(r\).

For each pair \(r_+>0>r_-\), approximating real coefficients near exact balance by positive integers on the appropriate side gives
\[
\frac{b_-}{-r_-}\le-\frac{b_+}{r_+},\qquad
\frac{a_+}{r_+}\le\frac{a_-}{r_-}.
\]
For example, if the first inequality failed, a combination with \(r=0\) would have \(b>0\); a small perturbation to \(r>0\) and then positive rational weights preserves both strict signs, and clearing denominators violates the integer restriction. The second inequality uses perturbation to \(r<0\). Hence there are finite \(\gamma,\delta_0>0\) with
\[
b(A)\le-\gamma r(A),\qquad a(A)\le\delta_0 r(A)
\quad\text{for every nonempty }A.
\]
One can use \(\gamma=\sup_{r<0} b/(-r)>0\), bounded by any fixed positive-\(r\) test, and \(\delta_0=\sup_{r>0} a/r>0\), bounded by any fixed negative-\(r\) test.

Form the strictly positive scalar function
\[
H(A)=(m^{|A|})^{\gamma/(\gamma+\delta_0)}
      q(A)^{\delta_0/(\gamma+\delta_0)},\qquad H(\emptyset)=1 .
\]
The weighted geometric mean of two positive variables is concave. Applying its tangent-line bound to each jump gives
\[
LH/H\le \frac{\gamma a+\delta_0 b}{\gamma+\delta_0}\le0 .
\]
It also has a word with \(H<1\), since \(\inf q=0\) and \(0<m<1\). We **do not** assume \(H\) has a finite matrix representation. Instead we will directly show that its word values have a forbidden local improving edit.

## 4. A deterministic source exists for the positive two-state quotient

Use the minimized quotient, still with two-dimensional mixing vacancy transfer \(\overline C\) of eigenvalues \(1,t\) and fixed boundaries \(\bar\ell,\bar r\). Let \(K_q\) be its intrinsic proper cone. Positivity of \(q(W)\) for **all** words implies there is an individual word \(R\) with \(\overline N_R\bar r\) in the interior of \(K_q\). Otherwise all reachable columns would lie on its two boundary rays (neither zero because \(q(W)>0\)), and both rays would be reached by spanning. The invertible \(\overline C\) would then permute those rays, since it takes each reached column to another reached column. It cannot swap them, for a positive two-cycle has opposite-sign eigenvalues, whereas \(1,t>0\). It preserves each ray. The ray other than \(\bar r\) would then be its \(t\)-eigenray and be annihilated by the fixed \(\bar\ell\), contradicting positivity for a word reaching that ray. By the dual test the same argument supplies a word \(L\) with \(\bar\ell\overline N_L\) interior to the dual cone. In the dual case both rays would be reached by observable rows, and a reached \(t\)-eigenrow would annihilate \(\bar r\). These arguments use only the two-dimensional cone geometry.

Choose a word \(W\) with \(q(W)<1\), and a fixed factor \(q(W)<\alpha<1\). The mixing limit, sandwiched by \(R,L\), gives the following order comparison for sufficiently large \(s\):
\[
\overline N_R\overline C^s\overline N_W\overline C^s\overline N_L
\ \le_{K_q}\ \alpha\,\overline N_R\overline C^{2s+|W|}\overline N_L .
\]
Indeed the limiting difference is a positive scalar times the rank-one product of the interior column and row just found, an interior positive map. Thus in every scalar context, replacing the fixed source word \(R0^{2s+|W|}L\) by \(R0^s W0^s L\) reduces \(q\) by factor at most \(\alpha\). This edit also multiplies \(m^{|A|}\) by \(m^{|A_W|}<1\), because it adds the occupied sites of \(W\) to a previously all-zero *central* block. The target and source have the same length. Consequently the edit reduces \(H\) in every context by a uniform factor strictly smaller than one.

Apply the isolated-cell minimum argument to the function \(H\) itself. This last argument only needs a positive superharmonic function with empty value one and a length-preserving improving edit, not a transfer representation. Length-\(n\) minimizers have a divergent occupied count, by the fixed-size extinction bound used in the [near-minimum lemma](near-minimum.md), since the global infimum is below one. Conditional on no arrows over the two box ends, choose nonadjacent initially nonempty cells of the fixed source length, away from the box ends. Their number diverges. Isolate each by forbidding its crossing arrows. With uniformly positive probability it produces the deterministic source word by time one, independently in disjoint isolated cells and independently of their exterior outputs. Equivalently use an independent fixed positive submixture for this source in each isolated cell. Replacing every successful source word, one at a time, decreases \(H\) multiplicatively regardless of all other bits. The target still lies in the length-\(n\) box, so \(H\) before editing was at least the length-\(n\) minimum multiplied by the inverse factor to the number of successes. Taking expectations on the fixed-probability no-escape event gives a multiplier growing without bound as the number of candidate cells grows (the same binomial calculation as in the [mixing theorem](../harmonic-and-mixing-vacancy/mixing-vacancy.md)). This contradicts the supermartingale bound starting from the minimizing word.

This rules out the positive decaying direction case, completes the two residual cases from the previous phase, and establishes the three-dimensional obstruction.
