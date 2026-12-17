# Vacancy compression and the remaining three-dimensional spectra

Use scalar \(G(W)=\ell N_Wr\), \(G\) bounded below and \(LG\le0\), as in the [original problem](../../two_state_obstruction.tex). This note gives an exact finite-gap compression criterion and a case summary with the [simple expanding mode theorem](expanding.md).

## A compressed process which dies out

**Compression criterion.** Suppose some integer \(D\ge1\) has this property: for every vacancy count \(k\ge D\) and all word flanks \(U,V\), one can find \(0\le j<D\) such that \(G(U0^jV)\le G(U0^kV)\). Then no nontrivial certificate exists. The replacement may depend on both flanks. In particular the condition holds if each such \(C^k\) belongs to the convex hull of \(I,C,\ldots,C^{D-1}\).

Consider the auxiliary Markov process on words representing occupied sites with all distances between consecutive occupied sites at most \(D\) (vacancy count at most \(D-1\)); disregard overall translation. Start by compressing any larger gaps, which cannot increase \(G\). Make original nearest-neighbor recoveries and births. After a recovery merging adjacent gaps, if the new vacancy count exceeds \(D-1\), shorten it by a permitted choice of \(j\), e.g. the smallest eligible \(j\). This post-move compression cannot increase \(G\); it does not change any rate before that move. No birth creates an oversized gap. Thus the auxiliary generator of \(G\) is at most the original generator on each compressed word. If \(h>0\) at any original state, it is still positive after initial compression and is subharmonic for this auxiliary process. Its boundedness is unchanged. The stopped Dynkin criterion would imply positive survival of the auxiliary process.

In fact the auxiliary process dies out for every finite \(\lambda\). Let \(n\) count particles and \(L\) be the inclusive span, zero on empty. Each interior birth has no effect on span; the two exterior births increase span by one each at rate \(\lambda\). Recoveries and compressions never increase it. For a fixed time \(t>0\), take \(\lfloor n/(D+2)\rfloor\) disjoint groups of \(D+2\) consecutive *initially occupied labels* in the word. In each group, consider the event that both flank labels survive time \(t\), all \(D\) internal labels recover, and no label in this group sends any infection arrows in that interval. Its probability is
\[
q=e^{-2\lambda(D+2)t}e^{-2t}(1-e^{-t})^D>0.
\]
This can be implemented with independent recovery and two directed birth-attempt clocks on each live label (ignore attempts at absent targets or occupied neighbors), carrying the clocks along if compression shifts coordinates. The preserved flank particles prevent any exterior particle from creating a birth inside this subword. Changes outside cannot change gaps between the flanks. Thus on the event there are exactly the two flanks there at time \(t\). Their initial separation is at least \(D+1\), and their final separation at most \(D\); at least one unit of compression loss occurred inside this group. Losses for distinct successful groups are disjoint within the total span loss. Therefore
\[
\mathbb E[L_t-L_0]\le 2\lambda t-q\left\lfloor n/(D+2)\right\rfloor .
\]
Birth attempts are at most linear in \(n\), so the process is nonexplosive and the span is integrable on finite times. There are only finitely many compressed words with bounded \(n\), and \(n\le L\le Dn\). For the discrete \(t\)-skeleton the expected span decrement is at least one outside a fixed finite set. Stopping at the first entrance into that set and summing the drift (using \(L\ge0\)) gives finite expected entrance time from any state. From the finite set there is a uniform positive probability of extinction in the next time step by forbidding births and recovering all extant particles. Repeating the entrance argument gives extinction almost surely. This proves the criterion.

Two useful sufficient conditions:
- If \(C^{k+p}=C^k\) for all \(k\ge k_0\), take \(D=k_0+p\); powers can be shortened with exact equality. This includes finite-order \(C\) and finite vacancy resets of any rank.
- If \(C=P+tQ\) with complementary projections \(P+Q=I\) and \(-1\le t\le0\), then \(C^k=P+t^k Q\) lies on the segment between \(I\) and \(C\) for every \(k\ge1\). Take \(D=2\), with one of the two endpoint gaps no larger in \(G\) than the original value.

The same proof works if only the scalar comparisons hold in the observable boundary contexts, even when the full-matrix convex hull equality fails.

## Three-dimensional reduction after minimization

The following is only a reduction of the remaining search, not a solution in all dimensions. Minimize the representation and suppose it really has dimension three and a nontrivial certificate. Then the remaining vacant matrices have one of **two** forms:
1. \(C=P+tQ\) with \(\operatorname{rank}P=2,\operatorname{rank}Q=1\), complementary projections, and \(0<t<1\).
2. Eigenvalues \(1,t,t\) for \(t>1\), with a nontrivial Jordan block of size two at \(t\).

Here are the eliminations. A two-dimensional minimized model is excluded by the original result, and trivial boundary vectors need no analysis.

**First, negative/oscillating expanding modes.** In dimension three, if the spectral radius \(R>1\) is not a positive eigenvalue, the expanding part is a negative real eigenvalue, a negative real Jordan block, or a complex-conjugate pair. For any fixed flanks the leading scalar coefficient of \(G(U0^kV)\), divided by \(R^k\) and by a Jordan polynomial factor when needed, is either \(a(-1)^k\) or \(2\operatorname{Re}(a e^{ik\varphi})\), with \(\varphi\) not 0 or \(\pi\) in the complex case. The lower bound on \(G\) forces every subsequential limit to be nonnegative. The only such alternating sequence is zero; for the complex pair, its continuous expression has zero Haar mean on the closure of the powers of \(e^{i\varphi}\) and therefore must vanish there as well. Thus the leading spectral coefficient matrix has zero pairing with all reachable columns and observable rows, contrary to minimality. If a positive expanding eigenvalue is simple and no larger eigenvalue exists, it is excluded by [the expanding result](expanding.md), including a tie at \(-R\).

If the dominant expanding eigenvalue \(t>1\) is repeated but semisimple, \(C=P_1+tQ_t\). The lower bound forces \(\ell N_U Q_t N_Vr\ge0\), so each gap's value \(G(U0^kV)\) is nondecreasing in \(k\). Closing all gaps decreases \(G\) and increases \(h\). The original interval comparison excludes this case. The remaining expanding spectral form is precisely the second form above.

**Now the nonexpanding cases.** With a simple eigvalue 1 and bounded powers, use the [power-bounded three-state theorem](../power-bounded-vacancy/proof.md). If the eigenvalue 1 is simple but powers are unbounded due to a unit-circle Jordan block, in dimension three the nontrivial block can only be at \(-1\). Its leading \(k(-1)^k\) term must vanish in all boundary contexts by the one-sided lower bound, again violating minimality.

If all eigenvalues are 1, write \(C=I+N\). For \(N^2=0\) each gap value is affine in \(k\); boundedness below forces its slope nonnegative and gap closing excludes it. For \(N^2\ne0\) there is one Jordan block, \(\ell r=0\), and \(N^2\) is a nonzero scalar multiple of \(r\ell\). The leading quadratic coefficient in any gap is then a fixed nonzero multiple of \(G(U)G(V)\). Boundedness below forces all such coefficients nonnegative. If any \(G(W)<0\), the coefficient at \(U=V=W\) forces the scalar multiple to be positive, then all \(G(V)\le0\) by comparing with \(W\). But this same positive quadratic coefficient makes \(G(W0^kW)>0\) for long gaps, a contradiction. Thus \(G\ge0=G(\emptyset)\) in this case.

If 1 has one Jordan block of size two and the third eigenvalue \(t\ne1\) satisfies \(|t|\le1\), the leading linear coefficient in each gap is likewise a fixed nonzero multiple of \(G(U)G(V)\): the nilpotent part at 1 has rank one and is proportional to \(r\ell\), and the remaining eigenmode is bounded. The same sign argument applies. Finally if 1 has a two-dimensional eigenspace and \(-1\le t\le0\), the exact compression condition above applies. The only nonexpanding case left is the first listed form.

The case summary does not assert either listed case admits a certificate. It works for the minimized scalar representation, so spectral modes made invisible by the boundaries are not counted as candidates.
