# Finite-rank approximations cannot match the relative void tail

Consider any sequence \(a_n>0\) with
\[
 0<r=\lim a_n^{1/n}\le1,\qquad a_n/r^n\longrightarrow0.
\tag{1}
\]
This includes the true contiguous vacancy sequence of a nontrivial
upper law in the summable translation-invariant directed abstract
line process by [the finite-hole argument](../summable-hole-decoupling/proof.md).
The nearest-neighbor supercritical case also has the quantitative
bound from [the finite-flow note](../finite-hole-flux/proof.md).
We distinguish fixed multiplicative accuracy from uniform absolute
approximation, which cannot distinguish two sufficiently tiny
probabilities in the far tail.

## 1. Obstruction to relative accuracy, even on increasing finite windows

Suppose \(b_n\) has finite real Hankel rank and for some constant
\(M\ge1\) satisfies \(M^{-1}a_n\le b_n\le M a_n\) at every n
(or all sufficiently large n). Then \(b_n/r^n\to0\) and
\((b_n)^{1/n}\to r\) on the positive tail. The normalized
generating function has radius one and coefficients tending
to zero, and cannot be rational by the
[radial Abel no-pole argument](../contiguous-infinite-rank/proof.md).
Changing finitely many coefficients does not affect this conclusion.
Finite Hankel rank would give rationality, contradiction. No
positivity of realization matrices is assumed.

For fixed M, let \(D_N\) be the minimum possible rank of
\[
 (x_{i+j})_{0\le i,j\le N}
\quad \text{over }\ x_0,\ldots,x_{2N}\ \text{with }\
 a_j/M\le x_j\le M a_j.
\]
The rank minimizes over arbitrary numbers in these intervals;
it does not require stochastic consistency or extendibility of
a finite block. Then \(D_N\to\infty\). Indeed the minima are
nondecreasing by truncation. If some fixed D bounded the minima
for arbitrarily large N, choose such finite arrays and use
compactness of each coordinate interval to extract a diagonal
subsequence converging at every fixed index. Every (D+1)×(D+1)
Hankel minor depends on finitely many entries and vanishes in
all sufficiently long arrays in that subsequence. Its limit is
zero, so the entire limiting sequence has rank at most D and
satisfies the same two-sided relative bound, which is impossible
by the previous paragraph. No explicit growth rate for \(D_N\)
is obtained from this compactness argument.

## 2. A rate-tuned stationary finite-state approximation overshoots

Assume \(b_n\) is a nonnegative and nonincreasing real rational
sequence (e.g. probabilities of n consecutive vacancies under
any stationary finite-state hidden Markov model, including a
stationary finite signed word realization of legitimate
cylinder probabilities). If b is eventually zero it underestimates
the positive true sequence. Otherwise let \(\rho>0\) be its
exponential growth rate (the reciprocal radius). Partial fractions
of the reduced rational generating series give, for large n,
a finite sum of polynomials in n times fixed nonzero roots
raised to n. Let s≥0 be the largest degree among terms with
root modulus ρ and collect their distinct phases
\(\omega_1,\dots,\omega_m\) with nonzero coefficients \(c_j\).
Then
\[
  \frac{b_n}{n^s\rho^n}=\sum_{j=1}^m c_j\omega_j^n+o(1).
\]
The Vandermonde matrix \((\omega_j^i)_{0\le i<m,1\le j\le m}\)
is invertible, and the vector \((c_j\omega_j^n)_j\) has
constant nonzero norm. Consequently at least one of the next
m normalized b-values is bounded below by a positive constant
for all sufficiently large n: the finite error terms are
uniformly small, and nonnegativity removes the distinction
between magnitude and value. Monotonicity of b shifts this
lower bound back to n, costing only a process-dependent
constant because the shift is at most m−1. An upper bound
follows from the finite sum. Thus
\(b_n\asymp n^s\rho^n\) for all sufficiently large n, regardless
of possible dominant phases.

If \(\rho\ne r\), the ratio \(b_n/a_n\) has nth-root limit
\(\rho/r\), so it is exponentially too large or too small.
If \(\rho=r\), (1) gives \(b_n/a_n\to\infty\).
For the supercritical symmetric nearest-neighbor line the
finite-flow estimate in the above note strengthens this to
\[
 \frac{b_n}{a_n}\ \ge\
 C n^s(n/\log n)^\delta
\quad\text{eventually},\qquad
\delta=-\log r/\log(1+2\lambda)>0,
\]
where C>0 may depend on the particular rational model.
This is not a bound on error after refitting a different
fixed-rank model at each n. The preceding finite-window result
controls that more flexible problem qualitatively instead.

There is no contradiction with
[finite-state absolute approximations](../finite-state-approximation-and-testing/proof.md);
they optimize a different notion of error. No critical rate,
finite window rank-growth rate, or outside peer review is claimed.
