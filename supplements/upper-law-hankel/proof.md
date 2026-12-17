# The upper invariant law has infinite spatial Hankel rank

This is an implication of the [finite-state obstruction](../finite-state-exclusion/proof.md),
not an improved survival or critical-rate estimate.

Let \(X_t^A\) be the symmetric line contact process from a finite set
\(A\); \(\tau\) is its first empty time. In the survival regime define
\[
g(A)=\mathbb P_A(\tau<\infty).
\]
The Markov property gives \(P_tg=g\); its generator equation follows
from first jumps, since \(g\) is bounded. By graphical self-duality
the same function is the probability that the upper invariant law
\(\bar\nu\) is empty on \(A\). Indeed at time \(t\) duality against the
all-occupied initial configuration gives probability
\(\mathbb P_A(X_t=\emptyset)\), and both sides have the indicated
limits. Thus \(g(\emptyset)=1\) and \(g(\{0\})<1\) when that
singleton can survive. The finite-state obstruction says that the
masked (avoidance) word series \(g\) cannot have any real finite
matrix-product representation with fixed padding.

There is no extra loophole from representations without the padding
equalities specified in advance. If a real word series has finite
Hankel rank, its space of Hankel columns is finite dimensional.
Take each column indexed by a suffix, prepend a letter, and evaluate
at the empty prefix. Prepending is well-defined because column
relations remain true when the prefix is extended by that letter.
This gives a reachable/observable realization. The equalities
\(g(0W)=g(W)=g(W0)\) force \(\ell C=\ell\) and \(Cr=r\) in it
by spanning. Hence the avoidance Hankel array
\[
\mathcal H_g(U,V)=g(UV)
\]
has infinite rank.

The ordinary cylinder series \(p(W)=\bar\nu(\eta_{[1,|W|]}=W)\)
also has infinite rank. For each site, write \(p\)'s two evaluation
symbols as exact zero and exact one; avoidance's zero symbol
(the unconstrained site) is their sum, and its one symbol
(the site required to be vacant) is exact zero. The two substitutions
are an invertible linear change of two-symbol alphabet, and take
tensor powers separately on each row length and each column length.
Consequently the two arrays have **equal ranks on every rectangular
truncation** containing all words of lengths at most \(r\) for rows
and at most \(s\) for columns, not merely simultaneous finiteness.
This can also be seen from \(T_0=M,\ T_1=C-M\) in any representation,
and from \(M=T_0,\ C=T_0+T_1\) in the opposite direction. No positivity
of these matrices is needed for the rank statement.

In particular \(\bar\nu\) is not the output of any finite-state
stationary hidden Markov chain. Such a chain's cylinder probabilities
are calculated by two finite matrices \(T_0,T_1\) with sum its
state transition matrix. The same exclusion applies to signed
finite-dimensional linear realizations of the cylinder probabilities.
A complex realization of real probabilities could be realified,
so it would not help either. More generally the argument excludes
any nontrivial *shift-invariant* invariant law of the line contact
process having a finite cylinder-word rank: apply the same graphical
duality to that law to obtain a bounded harmonic avoidance function
strictly below its empty value. The point mass on the all-vacant
configuration is excluded from this statement and has rank one.

## Comparison with established work

* [Fredes and Marckert, *Invariant measures of interacting particle
  systems: Algebraic aspects*, ESAIM PS 24 (2020), Corollary 3.3](https://www.numdam.org/item/10.1051/ps/2020008.pdf)
  excludes finite-order **observed** Markov laws as nontrivial
  invariant laws of the contact process. Their separate hidden-Markov
  constructions concern other particle systems. A finite-state
  HMM may have unbounded observed memory; exclusion of every
  finite observed order does not by itself exclude HMMs.
  Infinite cylinder Hankel rank is the stronger conclusion here.
* [Holley and Liggett, *The survival of contact processes* (1978)](https://doi.org/10.1214/aop/1176995567)
  and [Liggett, *Improved upper bounds for the contact process
  critical value* (1995)](https://doi.org/10.1214/aop/1176988285)
  use renewal/generalized-renewal inputs and are not contradicted.
  The avoidance series of the explicit first renewal input is
  already nonrational on **consecutive occupied test sites**.
  To see this, for the renewal law let \(F(n)=\mathbb P(D\ge n)\)
  be the inter-renewal-gap tail and \(\varrho\) its stationary
  particle density. If \(v_n=\mu(0^n)\), then
  \(v_n-v_{n+1}=\varrho F(n+1)\) by stationarity and conditioning on
  an endpoint renewal. [Konno's lecture notes, §2.2.1,
  Lemmas 2.2.3–2.2.4](https://www.math.kobe-u.ac.jp/publications/rlm03.pdf#page=39)
  record the classical tail generating series
  \(\sum_{n\ge1}F(n)z^n=\lambda-\sqrt{\lambda^2-2\lambda z}\).
  Its square root has a simple branch point and is not rational.
  Therefore \(v_n\) cannot satisfy a finite linear recurrence:
  otherwise its first-difference generating function would be
  rational. This is a concrete way the classical construction
  leaves the finite-dimensional certificate class. The newer
  obstruction does not replace or improve those existence
  arguments.
* The line self-duality/upper-law identification is standard;
  see [Swart, *A Course in Interacting Particle Systems*, contact
  process chapter](https://staff.utia.cas.cz/swart/lecture_notes/partic22_05_04.pdf).

These are nearby published comparisons, not a claim that an exhaustive
priority search or external peer review has been completed.
