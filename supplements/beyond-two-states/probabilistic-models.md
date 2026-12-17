# Finite probabilistic matrix models and rank-one detection

Use the definitions in [low ranks](low-rank-and-symmetry.md), and set \(D=C-M\). These obstructions concern exactly subharmonic certificates, not numerical matrix approximations to a stationary state. Infection rate \(\lambda\) is per oriented edge. We treat \(\lambda>0\).

## 1. Finite stationary hidden Markov models cannot supply the avoidance certificate

Assume \(0\le M\le C\) entry by entry and nonnegative boundary vectors with \(\ell C=\ell\), \(Cr=r\). Then \(LG\le0\) implies \(h=0\). In particular a stationary hidden Markov model with finitely many states and arbitrary edge emissions cannot serve as a nontrivial avoidance function. Here \(C\) is the transition matrix for an unspecified observation and \(M\) the subtransition matrix for observing a zero. Interchanging row/column conventions just transposes the representation.

To reduce to a Markov transition, first restrict to the coordinates where \(r_i>0\). The \(Cr=r\) identity implies there is no entry from the complement into this support. No contributing product which ends in the support can leave it, or begin outside it. If \(b=\ell r=0\), all functions vanish. Otherwise conjugate by \(\operatorname{diag}(r_i)\), leaving a row-stochastic \(C\), right boundary \(\mathbf 1\), and a stationary left boundary after normalization. The left boundary is a nonnegative mixture of stationary distributions on the closed irreducible classes; transient states carry zero mass. It is sufficient to show positive large-interval average drift on each nontrivial class, and zero drift on classes with \(D=0\). The class-specific size cutoffs can be maximized over finitely many classes.

Choose \(0<q<1\) such that \(2\lambda q<1\), and \(p=1-q\). Average over a Bernoulli-\(p\) test set in an interval of length \(n\), put \(B=q C+p M\), and let
\(R_n=\sum_{i=0}^{n-1}\ell B^i D B^{n-1-i}r\).
Then the total recovery contribution is \(p R_n\). The internal births contribute minus \(\lambda p q\) times the sum of insertions of \(MD+DM\) in the \(n-1\) edges. Since \(M\le B\) entrywise, their absolute contribution is at most \(2\lambda p q R_n\). The exterior births subtract exactly
\(\lambda p\,\ell(D M B^{n-1}+B^{n-1}M D)r\).

Let \(\rho>0,v^\top>0,w>0\) be the Perron value, left and right vectors of \(B\). The matrix shares the irreducible graph of \(C\), even when periodic, because \(q>0\). Choose positive constants with \(a v^\top\le \ell\le A v^\top\), \(b' w\le r\le B' w\). Positivity and the Perron identities give
\[
R_n\ge n a b' \rho^{n-1}v^\top D w,\qquad
\ell(D M B^{n-1}+B^{n-1}M D)r\le 2 A B'\rho^n v^\top D w,
\]
where the last bound uses \(M\le B\) once at either exterior end. If \(D\ne0\), \(v^\top D w>0\). Hence the expected drift is strictly positive once
\[
n>\frac{2\lambda A B'\rho}{(1-2\lambda q) a b'}.
\]
This proves the assertion for all stationary finite hidden chains, with no mixing or strict-positivity condition on the individual transition entries. The coefficientwise order assumption is essential to the argument; do not infer it from monotonicity of the scalar word function.

## 2. Rank-one detection, even with signed entries

If \(\operatorname{rank}(D)\le1\) and \(h(\{0\})\ge0\), then \(LG\le0\) implies \(h=0\). This part does not require a uniform bound on \(h\). Define \(u_n=\ell M^n r\). Write \(D=xy^\top\) and \(d=u_0-u_1=(\ell x)(y^\top r)\). If \(d=0\), either \(\ell D=0\) or \(Dr=0\); in either case the corresponding boundary is also fixed by \(M\), and all word values are constant. Suppose \(d>0\).

By the boundary identities, \(\ell M^i D r=\ell D M^i r=u_i-u_{i+1}\). Rank one gives
\(\ell M^i D M^j r=(u_i-u_{i+1})(u_j-u_{j+1})/d\).
Thus along a single run the divided drift condition is
\[
\sum_{i=0}^{n-1} z_i z_{n-1-i}\le 2\lambda z_n,\qquad
z_i=(u_i-u_{i+1})/d,\qquad z_0=1.
\]
This forces positive coefficients by induction and \(z_n\ge(2\lambda)^{-n}\), using one end term. Their generating function \(Z(s)=\sum z_n s^n\) is rational since the \(u_n\) are matrix powers, and its radius \(R\) is finite and positive. The inequality \(s Z(s)^2\le2\lambda(Z(s)-1)\) gives \(Z(s)\le 2\lambda/s\) on \(0<s<R\), impossible since a rational series with nonnegative coefficients must diverge at its positive radius. (A pole elsewhere on the circle forces this by \(|Z(se^{ia})|\le Z(s)\).)

For a stationary renewal field of hits, the analogous \(z_i\) are the conditional probabilities of a hit followed by \(i\) zeros. The convolution also follows directly from renewal at the recovery site. In the classical Holley–Liggett calculation equality for all intervals gives a Catalan tail, not a rational series. The present argument excludes rational tails even when the inequality need not be an equality, and applies to signed matrices subject to the rank and singleton hypotheses. It says nothing about a signed ansatz with \(d<0\).

Sources: [Holley and Liggett (1978)](https://doi.org/10.1214/aop/1176995567); [Liggett (1995)](https://doi.org/10.1214/aop/1176988285); the single-run renewal identity is reproduced in [Konno, *Lecture Notes on Interacting Particle Systems*, §2.2.1](https://www.math.kobe-u.ac.jp/publications/rlm03.pdf). The rank-one product and Bernoulli tests build on the fixed conventions of the repository's [original note](../../two_state_obstruction.tex).
