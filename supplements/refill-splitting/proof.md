# Refill–split trajectories and a sharper high-rate lower comparison

Use the symmetric nearest-neighbor abstract line process with
unit recoveries and λ per directed edge. Write \(t=1/(2\lambda)\).
Let a_n(t) be the true extinction probability from an occupied
interval of length n, and \(r(t)=\lim_{n\to\infty}a_n(t)^{1/n}\).
We improve the leading Airy constant in the
[death-only exponent comparison](../death-only-bessel/proof.md),
not the order in t and not an equality for r.

## 1. Define disjoint refill and permanent-split successes

The trial for a fully occupied interval uses its recoveries and
arrows originating inside it; an effective arrow to a vacant
site outside it is failure. Thus we can define a single-interval
trial with its exterior kept vacant for the purpose of evaluating
its own clocks. A successful whole experiment starts with the
single initially occupied interval, whose exterior is empty.

At the first effective transition on an active full interval
of length n, success requires a recovery. Let i be the recovered
site's position. From the state with that single newly vacant
site accept the disjoint union of these events:

* **Immediate refill.** The next state-changing local clock
  on the parent block must be an arrow from a still occupied
  neighbor to the recently recovered site. After that arrow,
  start the same trial again from the full parent block.
* **Permanent split.** Without using i again, both resulting
  consecutive full subintervals succeed in their own trials.
  Empty intervals are automatically successful. The trials
  driven by the two disjoint groups of originating-clock
  sites are independent after the recovery. Each forbids
  effective outbound arrows to the common vacant separator
  i and to any other exterior site.

The second event prevents any future reoccupation of i within
the parent, so it is disjoint from the first event, even if a
child uses refills of its own sites. On the intersected child
success events, the two trials represent compatible parts of
the true trajectory: they are separated by i which neither
can occupy, and nearest-neighbor arrows cannot jump that
separator. Other permanently vacant ancestral separator sites
are similarly protected, and top-level outbound arrows are
guarded by the child (or parent) at that boundary.
Recoveries and arrows originating in distinct child intervals
use disjoint Poisson clocks even if two outgoing arrows have a
common destination outside the intervals. Before their own
successful permanent splits there is no uncontrolled outside
source in a jointly successful trajectory. This gives a genuine
extinction subevent, not a rule that changes the process.
Success consists of finitely many actual refill episodes
and permanent splits leading to extinction. The successful
probability recursion may also be obtained by summing the
geometrically many possible parent refill episodes before
its permanent split.

Let h_n be its probability and h_0=1. Holding in a full
interval has total effective rate \(n+1/t\), of which each
individual recovery has rate one. After a recovery in an
interior position (there are n−2 for n≥2), there are two
occupied runs and two arrows that refill i. The probability
of the next effective transition being such a refill is
\[
\frac{1}{2+(n-1)t}.
\]
After an endpoint recovery (two positions for n≥2) there is
one occupied run with one arrow that refills i, so the
probability is \([2(1+(n-1)t)]^{-1}\).
For n=1 there is no possible refill. The event that a refill
is the next transition consumes its own time; the strong
Markov property then gives the same parent success probability.
The permanent event probability after the first recovery is
\(h_{i-1}h_{n-i}\) by the independence just described.
Therefore, with \(d_n=t^{-n}h_n\), \(d_0=1\),
\[
 A_n d_n =\sum_{i=0}^{n-1}d_i d_{n-1-i},\quad
 A_1=1+t,\quad
 A_n=1+nt-
 t\left[\frac{n-2}{2+(n-1)t}+\frac{1}{1+(n-1)t}\right]\quad(n\ge2).
\tag{1}
\]
All \(A_n>0\) because the bracket is a sum of refill
probabilities each strictly below one. Also \(A_n\le1+nt\),
so the recurrence weakly improves the death-only subevent
probabilities, strictly for n≥2.

## 2. Comparison on a growing but finite interval

Fix an integer N≥2 and define
\[
 \hat t=t/2+Nt^2/2,\qquad
 c=\min\{1,(1+\hat t)/(1+t)\}.
\]
For n≥2 each of the n refill probabilities in the bracket of
(1) is at least \(1/[2(1+(n-1)t)]\). Hence
\[
 A_n\le 1+nt/2+n(n-1)t^2/2
       \le 1+n\hat t\qquad(2\le n\le N).
\tag{2}
\]
Indeed \(1/(1+u)\ge1-u\) for u≥0.
Let \(d_n^{(0)}(\hat t)\) denote the normalized death-only
sequence at the comparison parameter \(\hat t\).
Then \(d_n\ge c^n d_n^{(0)}(\hat t)\) for n≤N. At n=0 this
is equality; at n=1 it holds by the definition of c.
For n≥2 use (2) and induction in each summand of (1);
the resulting lower factor is \(c^{n-1}\ge c^n\).

The true probabilities satisfy \(a_{n+m}\ge a_n a_m\) by
ordinary association of neighboring vacancy events in the
upper law and self-duality. Therefore \(r(t)\ge a_N(t)^{1/N}\).
For sufficiently small t with \(\hat t\le1\), define
\(x_1(\hat t)=\hat t^2 j_{1/\hat t-1,1}^2/4\) as in the
[death-only moment identity](../death-only-bessel/proof.md).
Its single largest-atom term gives
\(d_N^{(0)}(\hat t)\ge\hat t/x_1(\hat t)^{N+1}\).
Thus the exact comparison is
\[
r(t)\ \ge\ \frac{tc}{x_1(\hat t)}
         \left(\frac{\hat t}{x_1(\hat t)}\right)^{1/N}.
\tag{3}
\]

## 3. Airy constant

Take \(N=\lfloor t^{-2/3}\log^2(1/t)\rfloor\) as t decreases
to zero. In particular N≥2 eventually. Then \(Nt=o(1)\),
\(\hat t/t\to1/2\), and \(c=1+O(t)\). The largest-atom
normalization satisfies \(\hat t/x_1(\hat t)\sim4\hat t\), so
its 1/N power equals \(1+o(t^{2/3})\): its log has magnitude
\(O(|\log t|/N)=o(t^{2/3})\).
Using the same
[DLMF large-order expansion](https://dlmf.nist.gov/10.21.E32)
as in the death-only comparison,
\[
\frac{1}{4x_1(\hat t)}
=1-2\alpha\hat t^{2/3}+O(\hat t)
=1-2^{1/3}\alpha t^{2/3}+o(t^{2/3}).
\]
Here \(\alpha=2^{-1/3}|\mathrm{AiZero}_1|\).
For λ≥2 the known upper comparison is \(r(t)\le4t\).
Combining with (3) now gives
\[
0\le \limsup_{t\downarrow0}
  \frac{1-r(t)/(4t)}{t^{2/3}}
 \le 2^{1/3}\alpha=|\mathrm{AiZero}_1|.
\]
This refines \(2\alpha\) from death-only paths by a factor
\(2^{-2/3}\) in the constant of the bound. The true deficit
could have smaller order; no asymptotic equality, finite-rate
exact formula for a_n, or critical rate result follows.
