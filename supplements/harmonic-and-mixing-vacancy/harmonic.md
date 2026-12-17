# Finite-matrix harmonic functions: a trace and nilpotent-ideal restriction

Here \(G(W)=\ell N_W r\), \(N_0=C\), \(N_1=M\), \(\ell C=\ell,\ Cr=r\), with the [line contact-process generator](../../two_state_obstruction.tex). Entries and both boundary vectors may have any sign. Put \(D=C-M\); no invertibility or spectral assumption is imposed on either matrix.

**Theorem.** If \(LG=0\) on every finite state, the function \(G\), on the Boolean coordinates of any finite interval, is a multilinear polynomial of a uniformly bounded degree. The degree is at most \(d-1\) for a minimized representation in dimension \(d\), independent of the interval length. If \(G\) is bounded in absolute value on finite states, then it is constant. Even without that bound, \(G\) is constant in dimension at most three, or whenever the fixed eigenvalue \(1\) of \(C\) has geometric multiplicity one (one Jordan block at 1, possibly nontrivial).

## Nonlocal harmonicity gives exact local cancellation

First minimize the representation: restrict to the span of \(N_W r\) and quotient out the subspace annihilated by all \(\ell N_W\). Both subspaces are invariant under \(C,M\), the scalar evaluations and boundary identities survive, and both the reachable columns and observable rows now span. This is just a finite-dimensional quotient, even for singular matrices. Zero function or a zero-dimensional quotient is trivial.

For a nonempty word \(U\), write \(x(U)=\ell N_U\), \(U^-\) for the word with its last bit removed, and \(a\) for that last bit. Define \(P(U)\) as the **row** sum of the recovery and internal birth changes within the word, plus the external birth at its left end when that end is occupied, but no right external birth. The left external change, if permitted, is \(-\lambda\ell D N_U\). Let \(Q(V)\) be the analogous **column** sum with right external birth allowed and no left external birth, \(y(V)=N_Vr\), and \(b\) the first bit of \(V\). For an empty word use row or column boundary, zero partial drift, and endpoint bit zero. Define
\[
A(U)=P(U)C-\lambda a\,x(U)D,\qquad
B(V)=C Q(V)-\lambda b\, D y(V).
\]
For any \(j\ge1\), direct generator decomposition gives
\[
(LG)(U0^j V)=A(U)C^{j-1}y(V)+x(U)C^{j-1}B(V). \tag{1}
\]
Indeed moves internal to either word only change its own summand; births into the gap fill its first or last zero. For \(j=1\) they target the same site but are two directed events, so the formula is still exact.

Harmonicity at \(j=1\) gives a fixed linear map \(K\) with
\(A(U)=x(U)K\) and \(B(V)=-K y(V)\).
To see this, any linear combination of the \(x(U)\) that vanishes forces the same combination of \(A(U)\) to annihilate the spanning \(y(V)\); once \(K\) is defined on the spanning rows the column relation follows. It follows that
\[
P(U)C=x(U)(K+\lambda aD). \tag{2}
\]
The case \(j=2\) also gives \(KC=CK\), though it is not needed below.

For a two-bit word \(ab\) define its internal infection matrix \(J_{10}=-\lambda MD,\ J_{01}=-\lambda DM,\ J_{00}=J_{11}=0\). Appending a bit \(b\) to a nonempty \(U\) gives the row identity
\[
P(Ub)=P(U)N_b+x(U)bD+x(U^-)J_{ab}. \tag{3}
\]
The first term retains the old partial moves, the second is recovery of the new right bit, and the third is infection across the new edge. For each \(j\ge0\), repeated appending of \(1\)'s expresses \(P(U1^j)\) as \(P(U)M^j\) plus a fixed linear function of \(x(U^-)\), depending on \(a,j\). Multiplying this identity by \(C\) and using (2) at \(U1^j\) shows that \(P(U)M^jC\) is determined linearly by \(x(U^-)\) when \(a,j\) are fixed.

The maps \(M^j C\), \(j\ge0\), separate rows. If \(zM^j C=0\) for all \(j\), then \(zN_W r=0\) for any word \(W\) containing \(C\) (use the first \(C\)), and also for \(W\) containing only \(M\), since \(Cr=r\). Reachability gives \(z=0\). Thus, for each bit \(a\), any linear relation among rows \(x(U^-)\) forces the same relation among \(P(U)\) for words ending in \(a\). There is a fixed matrix \(T_a\) with \(P(U)=x(U^-)T_a\). Inserting this and the spanning rows into (3) proves, for all four pairs,
\[
N_a bD+J_{ab}=N_aT_b-T_aN_b. \tag{4}
\]
This is a local telescoping identity. The proof used no inverse of a transfer.

## Ring traces and finite degree

On a circle of length at least three set \(F(W)=\operatorname{tr}(N_W)\), using the minimized matrices. In the ring generator assign the recovery of each site to the bond on its left, and assign infection across a bond to that bond. Its insertion is exactly the left hand side of (4). The right hand sides telescope in the trace, including the cyclic seam. Thus \(F\) is harmonic on this finite ring. Every state has a recovery path to the empty state. Both a minimum and a maximum of a harmonic function propagate along every such path, so
\[
\operatorname{tr}(N_W)=\operatorname{tr}(C^{|W|}).
\]
The equality holds also for lengths one and two: repeat \(W\) \(j\) times, and compare the trace powers of \(N_W\) and \(C^{|W|}\) for all sufficiently large \(j\). A finite combination of distinct nonzero eigenvalue powers can vanish for all large \(j\) only if its coefficients vanish, by a Vandermonde matrix on consecutive \(j\)'s. The original trace, at \(j=1\), follows. The empty identity is automatic.

Let \(\mathcal A\) be the unital matrix algebra generated by \(C,M\) in the minimized representation, and
\(\mathcal J=\{X\in\mathcal A:\operatorname{tr}(XY)=0\text{ for all }Y\in\mathcal A\}\).
Cyclicity of trace gives a two-sided ideal. The trace identities imply \(D\in\mathcal J\) by comparison of \(CU\) and \(MU\) for each word \(U\). Every \(X\in\mathcal J\) is nilpotent, because all traces \(\operatorname{tr}(X^k)\) vanish. In fact \(\mathcal J\) is nilpotent as an ideal. Here is a short finite-dimensional proof: if its descending powers stabilized at a nonzero left module \(\mathcal L=\mathcal J\mathcal L\), take a shortest left generating list \(v_1,\ldots,v_q\) of \(\mathcal L\) (a vector space basis is one such list). Write \(v_q=\sum_{i=1}^q X_i v_i\) with \(X_i\in\mathcal J\), using \(\mathcal L=\mathcal J\mathcal L\) and the ideal property. Then \(I-X_q\) is invertible in \(\mathcal A\) by a finite geometric sum, so \(v_q\) follows from the earlier generators, a contradiction.

The spaces \(\mathcal J^i\mathbb R^d\) decrease strictly until zero, since any nonzero equality would persist under further multiplication and contradict nilpotence. In particular \(\mathcal J^d=0\). In the expansion \(N_{\eta_i}=C-\eta_iD\), any term with at least \(d\) insertions of \(D\) vanishes, by the ideal property. This proves the degree bound. If \(G\) is bounded, fix a finite pattern \(S\) and take \(q\) disjoint translates. Include each translated cluster independently with probability \(p\). The expected \(G\) is a polynomial in \(p\) of bounded degree, even though all sites within one cluster are included together; powers of its Bernoulli indicator collapse to that indicator. Its derivative at \(p=0\) is \(q(G(S)-G(\emptyset))\), by translation invariance. It is uniformly bounded on \([0,1]\), so its derivative at zero is bounded uniformly in \(q\), e.g. by interpolation at a fixed list of degree-plus-one nodes. Thus \(G(S)=G(\emptyset)\) for every \(S\).

For the one-Jordan-block claim we need no boundedness. After minimization the eigenspace decomposition at 1 is still a single block or disappears: the invariant subspaces and quotient of one Jordan block have this property. If it disappears at a nontrivial representation, \(Cr=r\) forces \(r=0\), a trivial function. Otherwise let \(E\) be the polynomial-in-\(C\) spectral projection at 1 and let the block size be \(m\). The rank-one matrix \(P=(C-I)^{m-1}E\) spans the product of the right and left fixed lines, so \(r\ell\) is a scalar multiple of \(P\), and \(C^kP=P\). From the ring traces,
\(\operatorname{tr}((N_W-C^{|W|})C^k)=0\) for all sufficiently large \(k\). Since \(P=C^k p(C)\) for \(P=p(C)\), taking a finite linear combination gives \(\operatorname{tr}((N_W-C^{|W|})P)=0\). Evaluation at the boundary is the corresponding multiple of the trace; thus \(G(W)=G(\emptyset)\) as claimed.


## In dimension at most three no harmonic boundedness hypothesis is needed

A translation-invariant polynomial of degree at most two on finite states has the form
\(G(A)=b+a|A|+\sum_{x<y\in A}f(y-x)\), with coefficients consistent between intervals by zero padding. In the generator of a pair monomial, a cubic of three distinct sites appears only in a birth to one of the two specified sites from the new adjacent site; its coefficient is minus the corresponding infection rate. Thus for each three-site set \(T\) the cubic coefficient of \(LG\) equals
\[
-\lambda \sum_{x\in T}\deg_T(x) f\bigl(\operatorname{dist}(T\setminus\{x\})\bigr),
\]
where \(\deg_T(x)\) counts the nearest neighbors of \(x\) in \(T\). This identity may also be obtained by expanding \(\lambda\eta_z(1-\eta_y)\) for a birth at a required site \(y\) from an extra site \(z\). If \(T=\{0,1,j+1\}\) with \(j\ge2\), the vanishing cubic gives \(f(j+1)+f(j)=0\). For \(T=\{0,1,2\}\) it gives \(2[f(1)+f(2)]=0\). Hence \(f(j)=c(-1)^{j-1}\).

Write \(S(A)=\sum_{x\in A}(-1)^x\) for the even-minus-odd count; \(G\) now has the form \(b+u|A|+vS(A)^2\), since \(S^2=|A|+2\sum_{x<y\in A}(-1)^{y-x}\). Put \(k(A)\) for the number of occupied runs. The generator gives
\[
L|A|=-|A|+2\lambda k,\quad
LS=-(1+2\lambda)S,\quad
L(S^2)=-2(1+2\lambda)S^2+|A|+2\lambda k .
\]
In the signed count, two terms from an edge with both ends infected cancel because their signs are opposite. Every jump changes \(S\) by one in magnitude, which gives the last formula. On a single contiguous run of even length \(n\), \(S=0,k=1\), so \(LG=(-u+v)n+2\lambda(u+v)=0\) for all even \(n\). Consequently \(u=v=0\).
