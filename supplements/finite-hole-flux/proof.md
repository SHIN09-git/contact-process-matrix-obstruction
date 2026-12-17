# A finite two-flank bound by stationary flow

Use the abstract translation-invariant contact process on Z with
unit recoveries, rate \lambda_d≥0 for arrows of increment d≠0,
and finite total outgoing rate \(L=\sum_d\lambda_d\).
The notation \(\kappa(N)=\sum_d\lambda_d\min(N,|d|)\) denotes
the total rate of arrows from outside any length-N interval into
that interval. In fact for d>0 these arrows enter from the left
and for d<0 from the right, and there are \min(N,|d|) such arrows
at each increment. No assumption of a finite first moment is made
until a consequence below. Use its upper stationary law \nu.
Write
\[
a_N=\nu(X=0\text{ on a length-}N\text{ interval}),\quad a_0=1,
\qquad c_{n,k}=\nu(X=0\text{ on both length-}n\text{ flanks of a gap of length }k).
\]

The stationary upper law is downward FKG. We use
[Liggett, Theorem 1.8(a)](https://arxiv.org/abs/math/0507392)
(constant recoveries and additive birth rates), or the preservation
argument of
[Belitsky–Ferrari–Konno–Liggett (1997)](https://mate.dm.uba.ar/~pferrari/reprints/051.pdf).
To apply finite-box preservation, start full and use restrictions
to finite intervals. For a fixed finite test set and time horizon
the backward dependence process is finite almost surely (its
total birth rate is at most L times its size), and hence fits
in some finite interval. The finite-box marginal limit retains
the downward FKG cylinder inequalities, and so does the
subsequent limit in time to the upper law. All finite void
conditioning probabilities are positive because each tested site
can recover while all arrows into the test set are suppressed
for one unit of time. The upper law is a translation-equivariant
factor of the iid site groups of graphical clocks, hence ergodic.
These statements do not require symmetry or gcd 1.

For integers n,k≥1, set
\[
C_{n,k}=\max\{\,1+L,\,\kappa(2n+k)\,\}.
\]
If L>0, then C_{n,k}>1. We prove the finite inequality
\[
1\ \le\ \frac{c_{n,k}}{a_{2n+k}}\ \le\
1+\frac{k\,\kappa(n+1)}{n+1}\frac{C_{n,k}^{\,k}-1}{C_{n,k}-1}.
\tag{1}
\]
When L=0 the upper law is trivial and both a_N and c_{n,k} are
one. This uses a boundary-to-volume odds comparison following
the local calculation of
[Bethuelsen–Forsström (2026), Proposition 4.1](https://doi.org/10.1016/j.spa.2025.104831)
and then a finite occupancy-count flow estimate. In particular
the two-flank limit of their Theorem 2.6(b) is not used.

## 1. A single surviving mark inside a void condition

For a finite interval I and site x∈I let
\(O(x,I)=\nu(X_x=1,X_{I\setminus\{x\}}=0)/\nu(X_I=0)\).
This is the conditional odds of occupancy given that the other
sites of I are vacant. On any fixed site, adding extra vacancy
conditions can only decrease those odds: downward FKG gives
positive conditional association of the two corresponding
vacancy events, so the conditional vacancy probability rises.

Stationary balance of the event that I is entirely vacant has
incoming transitions exactly the unit recoveries of the unique
occupied site when I has one occupied site. When I is vacant,
the only possible departures are arrivals from occupied sites
outside I. Their total rate is at most \kappa(|I|).
Dividing by its positive vacancy probability gives
\[
\sum_{x\in I}O(x,I)\le \kappa(|I|).
\]
For any I of length n+1 and x∈I, the centered window
[x-n,x+n] contains I. Translation invariance and the previous
conditioning comparison give
\(O(0,[-n,n])\le O(x,I)\) for each of these n+1 sites. Summing,
\(O(0,[-n,n])\le \kappa(n+1)/(n+1)\).

## 2. Stationary occupancy-flow inside a finite gap

Let the large interval D have length N=2n+k, the middle interval
H length k, and let B=D\setminus H be the two length-n flanks.
Put \(p_j=\nu(X_B=0,\,|X_H|=j)\) for 0≤j≤k, so
\(p_0=a_N>0\) and \(\sum_jp_j=c_{n,k}\).
Every site of H is at least n sites from either boundary
of D, in the sense that its centered radius-n window is entirely
in D. Therefore, by the odds comparison in §1,
\[
p_1/p_0=\sum_{x\in H} O(x,D)
          \le k\kappa(n+1)/(n+1).
\]

For 1≤j<k, stationarity of the cylinder event
\(X_B=0,\ |X_H|=j\) equates total incoming and outgoing flux.
There is nonnegative incoming flux \((j+1)p_{j+1}\) from
the recovery of any of the j+1 occupied H sites. Do not
subtract other incoming transitions. In an event-state with j
occupied H sites, possible departures are:
* recovery of one of those j sites;
* an arrow from one of those j sites to a site of D (rate at
  most jL, even counting ineffective clocks or jumps into B);
* an arrow from outside D to a site of D (rate at most \kappa(N)).
There is no occupied source in B. Recoveries outside D and
arrows with both endpoints outside, or whose destination is
outside D, do not change the event. This list is valid for
long jumps, including ones that skip a flank. In the symmetric
nearest-neighbor specialization, the two outside-to-D entrants
have total rate 2\lambda; the inside-to-B entrants are among
the arrows already counted in jL, not extra outside entrants.
Thus
\[
(j+1)p_{j+1}
\ \le\ [(1+L)j+\kappa(N)]p_j
\ \le\ (j+1) C_{n,k}p_j .
\]
The last step is a convex combination of 1+L and \kappa(N).
Now sum \(p_j\le p_1 C_{n,k}^{j-1}\) for 1≤j≤k and substitute
the bound on p_1/p_0. This is (1). Its left inequality is direct
inclusion of the all-vacant event.

## 3. Consequences for contiguous interval probabilities

Log-convexity from downward FKG implies
\(r_n=a_{n+1}/a_n\uparrow r\in[a_1,1]\), with \(a_n^{1/n}\to r\),
and \(b_n=a_n/r^n\) is positive and nonincreasing. Ordinary
association of the two flanks gives \(c_{n,k}\ge a_n^2\).
Hence (1) and \(b_{2n+k}\le b_n\) give, without taking any limits,
\[
b_n \ \le\ r^k
  \left(1+\frac{k\kappa(n+1)}{n+1}
                     \frac{C_{n,k}^{\,k}-1}{C_{n,k}-1}\right).
\tag{2}
\]

**Finite first moment, quantitative when r<1.** If
\(J=\sum_d |d|\lambda_d<\infty\), use \(C=\max(1+L,J)>1\) and
\(\kappa(n+1)\le J\). Put
\(k=\lfloor \log(n/\log n)/\log C\rfloor\) for sufficiently
large n that k≥1. Then \(C^k\le n/\log n\) and \(k/\log n\le1/\log C\);
the bracket in (2) is bounded by \(1+J/((C-1)\log C)\).
The floor contributes at most a factor \(r^{-1}\) to \(r^k\).
Thus for \(0<r<1\) and sufficiently large n,
\[
b_n \le r^{-1}\left(1+\frac{J}{(C-1)\log C}\right)
       \left(\frac{\log n}{n}\right)^{-\log r/\log C}.
\tag{3}
\]
For the symmetric nearest-neighbor line \(L=J=2\lambda\),
so C=1+2\lambda. Here \(r<1\) in the supercritical regime
by the
[Durrett–Griffeath exponential extinction bound](https://doi.org/10.1214/aop/1176993655)
([author's notes, Theorem 2.2.9](https://sites.math.duke.edu/~rtd/PASTA/IPSch2.pdf#page=21)).
By symmetric duality a_n is the extinction probability from n
consecutive occupied sites. The exponent in (3) involves the
actual r and is not claimed sharp.

**Subpolynomial truncated seam rate, qualitative.** If
\(1+\kappa(N)=N^{o(1)}\), then for each fixed k the correction
in (2) is \(O_k(n^{-1+o(1)})\). If r<1, letting n tend to
infinity before choosing arbitrarily large fixed k forces
\(b_n\to0\). If r=1 and the upper law is nontrivial, the same
conclusion follows from spatial ergodicity and positive one-site
density, which give a_n→0. Thus in either case the normalized
coefficients tend to zero while their nth roots tend to one.
The Abel no-pole argument in
[the qualitative note](../contiguous-infinite-rank/proof.md)
then gives infinite contiguous Hankel rank. By directed
graphical duality the vacancy sequence is the extinction sequence
for the reversed increments; for consecutive intervals reflection
also identifies it with the original increments. The statement
does not require support gcd 1. Examples include finite J and
some infinite-J kernels (e.g. rates of order |d|^{-2}, for which
\kappa(N)=O(\log N)). This is not a result for arbitrary summable
kernels, or for the broader padded survival-certificate class.
