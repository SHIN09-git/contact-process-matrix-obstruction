# Finite models can approximate all avoidance tests, but finite-size checking cannot certify survival

The [finite-state obstruction](../finite-state-exclusion/proof.md) is
an exact result about global generator inequalities. Two complementary
facts prevent overinterpreting it.

1. For every symmetric supercritical line contact process,
   its upper invariant law's avoidance probabilities are uniformly
   approximable, **over all finite sets**, by stationary finite-state
   hidden Markov laws.
2. For each fixed cardinality cap \(K\) and supercritical \(\lambda\),
   some stationary finite-state hidden Markov avoidance function gives
   a strict candidate survival witness under every nonempty test
   with at most \(K\) occupied sites, even across arbitrarily large
   gaps. It necessarily fails the generator inequality somewhere
   beyond that cap.

The second result does not impose a dimension bound independent
of \(K\). It concerns a finite cardinality test cap, not an
algorithmic impossibility for checking a fixed model class with
additional assumptions.

## 1. Uniform approximation by random-phase independent blocks

Write \(g(A)=\bar\nu(\eta|_A\equiv0)\). For the symmetric
supercritical process the upper law dominates a nontrivial
Bernoulli product measure, by
[Liggett–Steif, Corollary 4.1](https://arxiv.org/pdf/math/0504530#page=14).
Thus some \(\rho>0\) satisfies
\[
g(A)\le (1-\rho)^{|A|}
\]
for every finite set \(A\), not only intervals.

We first record spatial decoupling uniformly for a fixed total
number \(K\) of sites. Evolve from full occupancy starting at time
\(-t\) in the backward graphical coupling. Its time-zero law
\(\nu_t\) decreases to \(\bar\nu\); under the common coupling the
probability of disagreement at any specified site is
\(\delta_t=\nu_t(\eta(0)=1)-\bar\nu(\eta(0)=1)\to0\).
For \(|A|\le K\), replacing the upper law by \(\nu_t\) in any
avoidance comparison costs at most \(K\delta_t\) by the union bound.

For each test site, the probability its graphical dependence
region at time \(-t\) reaches beyond a radius \(r\) is bounded
by \((2\lambda t)^r/r!\): it needs an arrow path of at least
\(r\) jumps during time \(t\), ignoring recovery constraints.
There are at most \(2^r\) choices of the first \(r\) directions,
and the expected number of ordered arrow times along a fixed
path is \(\lambda^r t^r/r!\), including repeated oriented edges
via the Poisson factorial moment. The same bound holds if the
path reaches that radius at any time before \(t\).
Therefore we may truncate the clocks to the union of the
\(r\)-neighborhoods of the test sites, with total error at
most \(K(2\lambda t)^r/r!\). For groups \(A_1,\ldots,A_j\) with
every intergroup separation greater than \(2r+1\), their truncated
regions use disjoint independent clocks. Taking \(t\) and then
\(r\) large gives, uniformly for \(\sum_i |A_i|\le K\),
\[
\left|g\!\left(\bigcup_i A_i\right)-\prod_i g(A_i)\right|
\]
arbitrarily small. In this comparison both the joint event and
the separate factors can be replaced with total double error
at most \(2K(\delta_t+(2\lambda t)^r/r!)\).

Now take blocks of \(L\) consecutive sites, choose a phase
uniformly in \(\{0,\ldots,L-1\}\), independently sample each
block with the exact \(L\)-site marginal of \(\bar\nu\), and
concatenate. Denote the stationary law by \(\bar\nu_L\), with
avoidance \(g_L\). It is a finite-state HMM: a hidden state
\((w,j)\) records the current \(L\)-bit block and index in it;
the index advances and at its end a fresh block is drawn with
the fixed block probabilities. The stationary hidden law is
the block law times the uniform position.

On each phase, avoidance probabilities are products of the
original law's avoidance probabilities at test sites inside
each block, so again \(g_L(A)\le (1-\rho)^{|A|}\).
This uniformly controls all \(|A|>K\) for sufficiently large
\(K\). For \(|A|\le K\), except for a fraction of phases at
most \((K-1)(2r+1)/L\), no gap of at most \(2r+1\) between
consecutive tested sites is split by a block boundary.
Thus, on the good phases, different block pieces are separated
by more than \(2r+1\); their block-law product is close to the
original joint avoidance by the decoupling above. Bad-phase
errors are bounded by one. Choose \(K\), then \(t,r\), then \(L\)
in that order. This proves
\[
\lim_{L\to\infty}\sup_{A\ {\rm finite}} |g_L(A)-g(A)|=0 .
\]
No assertion of uniform total-variation closeness for all
cylinder events, or a fixed parameter count as accuracy increases,
is made. This is the stated avoidance seminorm.

## 2. Passing every test under a chosen occupation cap

Fix \(\lambda>\lambda_c\) and \(K\ge1\).
Choose \(\lambda'\) strictly between \(\lambda_c\) and \(\lambda\),
and let \(g'(A)\) be the true extinction/avoidance function
at \(\lambda'\). Write \(s'=\mathbb P_{\lambda',\{0\}}(\tau=\infty)>0\).
The harmonic equation for \(g'\) at \(\lambda'\) follows from
first jumps. For nonempty \(A\) with at most \(K\) sites and an
absent \(x\) adjacent to it, graphical additivity gives
\[
g'(A)-g'(A\cup\{x\})\ \ge\
c_K:=e^{-2\lambda'(K+1)}(1-e^{-1})^K e^{-1}s' >0 .
\]
To see the event in this bound, suppress all outgoing arrows
from \(A\cup\{x\}\) to time one, recover all sites of \(A\),
keep \(x\) from recovering, and then let the future from
\(\{x\}\) survive. Under the common clocks the process from
\(A\) is empty at time one and the process from \(A\cup\{x\}\)
is exactly \(\{x\}\). The bound is uniform in the site
positions and gaps.

The birth rate difference between the two generators now gives
\(L_\lambda g'(A)\le-2(\lambda-\lambda')c_K\) for this entire
range, since every nonempty finite line set has at least two
oriented occupied-to-vacant boundary edges. If
\(\widetilde g\) uniformly approximates \(g'\) to accuracy
\(\epsilon\), then at any such \(A\)
\[
|L_\lambda \widetilde g(A)-L_\lambda g'(A)|
     \le 2\epsilon(1+2\lambda)K .
\]
Choose \(\epsilon\) smaller than both
\((\lambda-\lambda')c_K/[(1+2\lambda)K]\) and \(s'/2\).
Section 1 provides a finite-state HMM law for its avoidance
function \(\widetilde g\); \(\widetilde g(\emptyset)=1\),
\(\widetilde g(\{0\})<1\), and \(L_\lambda\widetilde g(A)<0\)
on every nonempty \(A\) with \(|A|\le K\).
The global inequality is false by the finite-state obstruction,
so some strictly positive drift occurs at a larger finite
configuration.

The construction can therefore make the first failure
arbitrarily large in occupied cardinality as the state
dimension is allowed to grow. This is compatible with the
usefulness of finite-state approximations, but it separates
robust value approximation from proof of an exact generator sign.
