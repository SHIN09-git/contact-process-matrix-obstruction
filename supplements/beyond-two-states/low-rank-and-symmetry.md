# Rank-one and reversible obstructions

Model and boundary convention follow the [two-dimensional note](../../two_state_obstruction.tex):
\(C\) encodes a vacancy and \(M\) an occupied site in a finite test set \(A\).
Write \(G(A)=\ell N_A r\), \(b=G(\emptyset)=\ell r\), \(h=b-G\), with \(\ell C=\ell\), \(Cr=r\).
Births across each oriented edge occur at rate \(\lambda>0\); each occupied site recovers at rate one.
A certificate requires \(G\) bounded below, \(LG\le0\), and some \(G(A)<b\).

For \(\lambda\le1\) there is no certificate, by an elementary extinction argument: let \(n=|A|\), \(c\) count runs of occupied sites, and \(p_1\) count gaps of exactly one vacancy between runs. Births change \(n\) at rate \(2\lambda c\) and reduce \(c\) at rate \(2\lambda p_1\). The sum of the changes in \(c\) over recoveries is \(n-2c\): a deletion in the middle of a run splits it, an isolated deletion erases a run, and a nonisolated end deletion changes neither. Hence \(L(n+c)=2(\lambda-1)c-2\lambda p_1\le0\). Stopping the nonnegative supermartingale at size \(K\) gives a probability at most \((n+c)/K\) of ever reaching that size. On each path restricted to size \(<K\), there is a uniform positive conditional chance of extinction within each next unit time (all current particles recover and send no outgoing arrows). Thus survival has probability zero. The original note's stopped Dynkin argument converts a certificate into positive survival, so it suffices below to treat \(\lambda>1\).

## 1. Occupied matrix of rank at most one

If \(M=xy^\top\), put \(a=\ell Mr\) and \(u_j=y^\top C^{j-1}x\), \(j\ge1\).
For occupied sites \(z_1<\cdots<z_k\),
\[
G(A)=a\prod_{i=1}^{k-1}u_{z_{i+1}-z_i}.
\]
The distance \(j=1\) means adjacent sites. The rank-zero case or \(a=0\) is immediate: \(G=0\) on nonempty states, so a singleton recovery gives \(b\le0\).

If \(a<0\), any \(|u_j|>1\) violates the uniform lower bound by an even number of repetitions. Then the singleton is a minimum among nonempty states, and its death violates \(LG\le0\) if \(a<b\); if not, no positive \(h\) exists. Suppose \(a>0\). If some \(u_j<0\), the same repetition followed by one negative factor shows \(|u_d|\le1\) for every \(d\). Put \(s=\inf_j u_j<0\). Every negative product is at least \(s\), since selecting one negative factor leaves a product in \([0,1]\). On a two-point set of distance \(j\), the recoveries both go to value \(a\), and all birth values are at least \(as\). Thus
\[
LG(\{0,j\})\ge 2a(1-u_j)-4\lambda a(u_j-s)>0
\]
for \(u_j\) approaching \(s\). This rules out negative factors. A zero factor also makes the two-point recovery contributions positive and births nonnegative. Therefore all \(u_j>0\).

The drift divided by \(G(A)\) is now well-defined on nonempty \(A\). An internal recovery between distances \(i,j\) contributes \(u_{i+j}/(u_i u_j)-1\); births in a gap of distance \(j\ge2\) contribute \(2\lambda(u_1u_{j-1}/u_j-1)\) in total. When \(j=2\) the two oriented edges reach the same site, and both rates are counted. For a long run, the interior divided drift gives \(u_2\le u_1^2\). For a long repetition of distances \(1,j\), \(j\ge2\), it gives
\[
\frac{u_{j+1}}{u_1 u_j}-1+\lambda\left(\frac{u_1u_{j-1}}{u_j}-1\right)\le0.
\]
Indeed both types of internal recovery have the same ratio, and there is one birth gap per two distances. The two terminal recoveries and exterior births contribute only a bounded total independent of repetition count, for fixed \(j\). Thus \(v_j=u_j/u_1^j>0\) satisfies \(v_2\le v_1=1\) and
\[
v_{j+1}-v_j\le\lambda(v_j-v_{j-1}).
\]
A strict negative increment would drive \(v_j\) below zero at future \(j\), since \(\lambda\ge1\). All increments vanish. If \(u_1<1\), the two-point divided drift at distance \(j\) is at least \(2(1/u_j-1)-4\lambda\), contradicting \(u_j=u_1^j\to0\). If \(u_1\ge1\), the singleton drift is \(b-a+2\lambda a(u_1-1)\le0\), so \(b\le a\le G(A)\) for all nonempty \(A\). Neither case permits a certificate.

## 2. Simultaneous self-adjointness with balanced boundary

Assume some positive definite inner product makes \(C,M\) self-adjoint and \(\ell\) proportional to the dual of \(r\). After conjugation and scaling, \(G(W)=b\,g(W)\), \(g(W)=e^\top N_W e\), with \(e\) a real unit vector and \(Ce=e\). A zero boundary gives the trivial case. For \(b<0\) the uniform lower bound on \(G\) bounds \(g\) above. If \(g(W)>1\), put \(X=N_W N_W^\top\), the product for \(W\) followed by its reversal. Then \(e^\top X e\ge g(W)^2>1\), and \(e^\top X^k e\ge(e^\top X e)^k\) by Jensen applied to the nonnegative eigenvalues. This contradicts the upper bound. Thus \(h=b(1-g)\le0\).

For \(b>0\), put \(q=1/(2\lambda)\), \(p=1-q\), \(\Delta=C-M\), \(B=qC+pM\). The Bernoulli test takes each site of a length \(n\) interval into the finite infected set independently with probability \(p\). Direct averaging, for \(n\ge2\), gives
\[
\mathbb E Lg
=pq\sum_{j=0}^{n-2}e^\top B^j\Delta^2 B^{n-2-j}e
+p e^\top\Delta(I-2\lambda M)B^{n-1}e.
\]
For clarity, insert \(p\Delta\) at a recovery site and \(-\lambda pq(M\Delta+\Delta M)\) on an internal edge. The outward terms sum to \(-2\lambda p e^\top\Delta M B^{n-1}e\), using symmetry. Writing \(M=B-q\Delta\) cancels the bulk recovery terms and leaves the displayed expression.

For an eigenvalue \(\rho\) of \(B\), let \(w_\rho=P_\rho e\) using orthogonal projections. An inactive eigenvalue satisfies \(\Delta w_\rho=0\); it contributes nothing to the bulk, and nothing to the boundary because \(Mw_\rho=Bw_\rho=\rho w_\rho\). If all are inactive then \(Me=Ce=e\), and \(h=0\). Otherwise let \(R=\max|\rho|\) over the active modes. For \(R>0\), along even \(n\to\infty\), the leading term is
\[
pq(n-1)R^{n-2}\sum_{\rho:\,|\rho|=R}\|\Delta w_\rho\|^2+O(R^{n-2}),
\]
positive for large \(n\). The cross-mode sum for distinct \(\rho,\sigma\) has no factor \(n-1\), since it equals \((\rho^{n-1}-\sigma^{n-1})/(\rho-\sigma)\). Smaller diagonal moduli and the boundary term are also in the remainder. If \(R=0\), take \(n=2\): the boundary vanishes and the bulk is \(pq\|\Delta w_0\|^2>0\). In all active cases the positive average contradicts \(Lg\le0\).

In particular, if \(C,M\) are simultaneously self-adjoint and the eigenvalue \(1\) of \(C\) is simple, the two nonzero boundaries automatically satisfy the balance hypothesis. This does not impose a relation between the boundaries if that eigenspace has dimension greater than one.
