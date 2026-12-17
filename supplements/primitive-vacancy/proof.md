# A primitive vacancy transfer rules out every nonnegative occupied transfer

Consider the [original line contact process](../../two_state_obstruction.tex) with infection rate \(\lambda>0\) per infected-to-vacant oriented edge and recovery rate one. Let \(C,M\) be finite real matrices, \(N_0=C,N_1=M\), and use boundaries \(\ell C=\ell,\ Cr=r\). We write \(g(W)=\ell N_W r\) after normalizing \(\ell r=1\), so that zero padding is immaterial and \(g(\emptyset)=1\).

**Theorem.** Suppose \(C\) and \(M\) are entrywise nonnegative, \(C\) is primitive (some power strictly positive), and the fixed nonzero boundaries are nonnegative. If \(Lg(A)\le0\) on every finite set, then \(g(A)\ge1\) everywhere. There is no nontrivial certificate \(h=1-g\). Unlike the [hidden Markov exclusion](../beyond-two-states/probabilistic-models.md), this does **not** impose \(M\le C\). The proof can also use the following cone hypotheses instead:

- \(K\) is a finite-dimensional proper cone (closed, convex, pointed, with nonempty interior), \(C K,M K\subseteq K\), \(r\in\operatorname{int}K\), \(\ell\in\operatorname{int}K^*\), and \(\ell r=1\).
- \(C^k\to P=r\ell\).

Under the cone hypotheses the matrices in the displayed coordinate system may be signed. The theorem does not exclude all signed representations, or the case of a nonprimitive vacancy transfer.

## Preliminary bounds

All word values are nonnegative, and a zero on a nonempty set would imply a zero on each recovery successor, by the nonpositive drift. This would reach the empty set, a contradiction. Thus \(g(W)>0\) for all words. In the entrywise-nonnegative case the Perron theorem gives positive boundary vectors, eigenvalue 1 simple and strictly dominant for \(C\), and \(C^k\to P\). For both formulations, the nonnegative successor values give the useful one-move inequality
\[
g(B)\le (1+2\lambda)|A| g(A)/c(A,B), \tag{1}
\]
for a transition \(A\to B\) of positive rate \(c(A,B)\). Averaging over all the recoveries and using induction gives \(g(A)\ge (1+2\lambda)^{-|A|}\), starting from \(g(\emptyset)=1\). With the matrix norm upper bound this makes the logarithm integrable at fixed time, even if \(M\) kills some nonzero cone vectors.

Use \(X\le_K Y\) to mean \((Y-X)K\subseteq K\), and the analogous vector order.

## A local edit which decreases every containing word

If \(g(W)<1\) for a word \(W\) of length \(m\), choose \(g(W)<\alpha<1\). For \(L\) large enough,
\[
C^L N_W C^L\le_K \alpha C^{2L+m}. \tag{2}
\]
Indeed the difference tends to \((\alpha-g(W))P\), which takes the compact base \(\{x\in K:\ell x=1\}\) strictly and uniformly into the interior of \(K\). Multiplying by any two flanks and by the positive boundaries preserves the inequality. So replacing the middle of a completely zero block of length \(T=2L+m\) by \(W\) decreases the logarithm by at least \(\gamma=-\log\alpha>0\), whatever the flanks are.

## Evolve a minimizing word, then edit the cleared cells

For any length \(n\), take a word attaining \(m_n=\min_{|V|=n}\log g(V)\). Start the finite-set contact process \(A_t\) from that word in \([1,n]\). By nonnegativity and superharmonicity of \(g\), stopped Dynkin and Fatou give \(\mathbb E g(A_t)\le e^{m_n}\). Jensen then gives
\[
\mathbb E\log g(A_t)\le m_n. \tag{3}
\]
The logarithm is integrable by the word bound and the finite expected spatial extent at fixed time.

Let \(V_t\) be the word of \(A_t\cap[1,n]\) on the full interval. Fix \(t>0\), not depending on \(n\). A block of \(k\) sites is empty at time \(t\) if each site recovers at least once in \([0,t]\) and no infection arrow targets any site in the block during \([0,t]\). This clock-only event has probability
\[
\pi_k=e^{-2\lambda k t}(1-e^{-t})^k>0.
\]
In disjoint blocks the **clock events** are independent, since the target-indexed oriented arrows and the recovery sites are disjoint. This is not a claim of independence of the actual occupancies.

Tile \([1,n]\) by \(\lfloor n/T\rfloor\) disjoint full cells of length \(T\), discarding the remainder. In \(V_t\) edit the middle of each cell whose clocks have made it completely empty. Even after preceding edits, an unedited selected cell is still all zero; (2) applies with arbitrary flanks. The resulting word still has length \(n\), so its log value is at least \(m_n\). Thus
\[
\mathbb E\log g(V_t)\ge m_n+\lfloor n/T\rfloor\pi_T\gamma. \tag{4}
\]

In contrast, clipping the two ends changes the expected log value in the unfavorable direction by only \(O(\log n)\). Indeed, list and recover the occupied sites outside \([1,n]\) one at a time, a path of unit-rate recovery transitions. If \(X\) denotes the sum of the left and right outside spatial extensions, there are at most \(X\) such sites and the size of every configuration on the path is at most \(n+X\). By (1),
\[
\log g(V_t)-\log g(A_t)\le X\log((1+2\lambda)(n+X)). \tag{5}
\]
The left extension exceeds or equals \(d\ge1\) only if there were chronologically ordered arrows across \(d\) prescribed distinct consecutive bonds going out from the left end. Its probability is at most \((\lambda t)^d/d!\), the expected number of those tuples ignoring recoveries. Likewise for the right extension. These estimates give
\[
\mathbb EX\le a_1=2(e^{\lambda t}-1),\qquad
\mathbb EX^2\le a_2=4[2\lambda t e^{\lambda t}-(e^{\lambda t}-1)] .
\]
For the second bound use \((x+y)^2\le2(x^2+y^2)\) and \(\mathbb E x^2=\sum_{d\ge1}(2d-1)\mathbb P(x\ge d)\). Thus the expected difference in (5) is at most
\(B(n)=a_1\log((1+2\lambda)n)+a_2/n\).
Equations (3)–(5) contradict the linear growth of the gain in (4), proving the theorem.

This part of the argument is not restricted to matrices: a nonnegative superharmonic scalar function with \(g(\emptyset)=1\) cannot admit a fixed local zero-block edit that decreases its positive value by a uniform factor in every finite context, provided its positive log is integrable at fixed time. The matrix and cone hypotheses supply exactly that local edit in (2).

## A finite witness bound

Stop at \(\sigma=\min(t,\tau_r)\), where \(\tau_r\) is the first birth outside \([1-r,n+r]\), \(r\) a nonnegative integer. Put
\[
\delta_r=2(\lambda t)^{r+1}/(r+1)!,\quad
\varepsilon=(1+2\lambda)^{-(n+2r)}.
\]
Then \(\Pr(\sigma<t)\le\delta_r\). Suppose now only that \(Lg\le0\) on every configuration supported on this enlarged interval. Every such configuration has \(g(A)\ge\varepsilon\) by recovery induction. Work with the strictly positive value \(g_\varepsilon=g+\varepsilon\), a superharmonic function there as well. It remains positive even at an exit configuration, where \(g\ge0\) but we did not assume the drift inequality. Stopped Dynkin and Jensen give (3) for \(g_\varepsilon\) and its minimum. On a cell with an available edit, (2) multiplies the original \(g\) by at most \(\alpha\); on a clipped word of length \(n\), \(g\ge\varepsilon\) before that edit, so the factor for \(g_\varepsilon\) is at most \((1+\alpha)/2\). Put \(\gamma'=-\log((1+\alpha)/2)>0\). The expected number of editable cells at the stopped time is at least \(\lfloor n/T\rfloor(\pi_T-\delta_r)\): subtract at most all cells on early stop, and otherwise count the clock successes over \([0,t]\).

On the event of no early stop, the outside recovery path remains inside the enlarged interval, so (5) holds for \(g_\varepsilon\) there. Its nonnegative upper bound still has expectation at most \(B(n)\), by the ordered-arrow tail estimates valid also for the stopped extensions. On the early-stop event, the span of all words is at most \(n+2r+1\); the lower bound \(g_\varepsilon\ge\varepsilon\) and an exponential word upper bound give
\(|\log g_\varepsilon(V)|\le D(n+2r+2)\)
for a fixed \(D\) depending only on the matrices, boundaries and \(\lambda\), not on \(n,r\). For instance, if \(0\le g(V)\le R^{|V|+1}\) for \(R\ge1\), take \(D=\max(\log(2R),\log(1+2\lambda))\). Thus the complete test
\[
\lfloor n/T\rfloor(\pi_T-\delta_r)\gamma'
\;>\;B(n)+2D(n+2r+2)\delta_r \tag{6}
\]
proves that some configuration supported in a window of length \(n+2r\) has strictly positive \(Lg\). First choose \(r\) large so \(2D\delta_r<(\pi_T-\delta_r)\gamma'/(2T)\), then choose \(n\) large. This is a finite stopping argument and requires no drift assumption outside the window. Its length bound can be extremely loose.
