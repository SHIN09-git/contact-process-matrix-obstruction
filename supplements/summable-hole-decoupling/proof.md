# Clearing a finite hole with summable arrows

On \(\mathbb Z^d\), use unit recoveries and translation-invariant
arrow rates \(\lambda_z\ge0\) for displacements \(z\ne0\), with
\(\Lambda=\sum_z\lambda_z<\infty\). Let \(\nu\) be the upper
stationary law. We use standard downward FKG preservation for
constant recoveries and additive births,
[Liggett, Theorem 1.8(a)](https://arxiv.org/abs/math/0507392),
passing first through finite boxes at fixed time and then to the
stationary upper law as in [the previous flow note](../finite-hole-flux/proof.md).
The same finite-rate justification works in all d: a backwards
dependency starting from a finite set has at most \(\Lambda\)
new points per existing point in rate, and is finite at a
finite time. Finite vacancy events have positive probability
from recovery of all tested sites with no incoming arrows.
No first moment or lower bound on any individual positive rate
is needed.

The fixed-hole limit in the symmetric nearest-neighbor case
is already [Bethuelsen–Forsström (2026), Theorem 2.6(b)](https://doi.org/10.1016/j.spa.2025.104831).
We use their finite-time isolation idea from Lemma 4.2 in a
quantitative form: compare a binomial thinning of *every
nonempty size* to the one-particle event, without induction on
the hole size. This handles arbitrary summable directed rates.

## 1. An elementary local decoupling inequality

Take finite disjoint H,B with k=|H|≥1. Write E for the event
that B is vacant in the stationary process at the terminal
time, and \(\theta=\Pr(|X_H|>0\mid E)\).
Let R be the total rate of arrows with at least one endpoint
in H, counting arrows inside H just once; R≤2kΛ, and put
\(R_*=\max(1,R)\). For the following clock argument initialize
the process in \nu at time zero, independently of future
clocks. At time t>0 the terminal law is \nu, so \theta is
independent of t.

Let I be the event that all arrows incident to H are silent
in [0,t]. Conditional on I the remaining clocks have their
original laws. Equivalently, couple that conditional trajectory
to an unconditioned one by deleting precisely the incident
arrows, keeping the start, all recoveries and other arrows.
Deletion only decreases occupancy in the graphical construction.
As E is a decreasing terminal event, \(\Pr(E\mid I)\ge\Pr(E)\),
so
\[
\Pr(I^c\mid E)\le1-e^{-Rt}\le Rt.
\tag{1}
\]
On I, the outside-H process (and thus E, since B misses H)
does not see the future recovery clocks in H. Those clocks
are independent of the initial state, the arrow clock histories,
and the recoveries outside. Therefore even after conditioning
on I,E and on the initial H configuration, the terminal H
count from m initially occupied sites is \(\mathrm{Binomial}(m,e^{-t})\).
The possible correlation of H and the exterior at time zero
does not affect this conditional independence.

For m≥1, the probability of exactly one survivor is
\(m e^{-t}(1-e^{-t})^{m-1}\ge e^{-t}(1-e^{-t})^{k-1}\).
Since the nonempty probability is at most one, this lower
bounds the exactly-one probability by that same factor times
the nonempty probability, also for m=0 (both are then zero).
Averaging the conditional inequalities and inserting (1) gives
\[
\Pr(|X_H|=1\mid E)
   \ \ge\ e^{-t}(1-e^{-t})^{k-1}\,[\theta-Rt]_+ .
\]
If \theta>0, set \(t=\theta/(2R_*)\le1/2\). Now \(e^{-t}\ge1/2\),
\(1-e^{-t}\ge t/2\), and \(\theta-Rt\ge\theta/2\).
If \theta=0 the next inequality is trivial, so for all cases
\[
\theta^k\ \le\ 4(4R_*)^{k-1}\Pr(|X_H|=1\mid E).
\tag{2}
\]
This bound concerns the conditional law on an isolated finite set,
not a stochastic independence claim for the unconditioned
stationary process.

## 2. Boundary-to-volume bound for one occupied site, and any fixed hole

For a finite shape D put
\(\kappa(D)=\sum_z\lambda_z(|D|-|D\cap(D+z)|)\).
It exactly counts all arrows from outside D into D in rate.
Stationarity of the vacant-D event as in the previous note gives
\[
\sum_{x\in D} O(x,D)\le\kappa(D), \qquad
O(x,D)=\frac{\nu(X_x=1,\,X_{D\setminus\{x\}}=0)}{\nu(X_D=0)} .
\]
Adding more vacant sites to the conditioning decreases these
odds, by downward FKG. For the cube \(D_m=[0,m]^d\), the window
[x-m,x+m]^d contains \(D_m\) for any \(x\in D_m\).
Consequently \(O(0,[-m,m]^d)\le\kappa(D_m)/|D_m|\) by summing
over all those x, then translating. The rate-to-volume ratio
tends to zero by dominated convergence: for each fixed z the
relative overlap of the two cubes tends to one, and
\(\sum_z\lambda_z\) is finite.

For H fixed in a box \([-h,h]^d\), take the large cube
\(D=[-h-m,h+m]^d\), and B=D\setminus H. The radius-m window centered at
any x∈H is contained in D. The one-occupied conditional
probability on H is at most the sum of \(O(x,D)\) (in its
denominator we can replace \(\nu(X_B=0)\) by the smaller
\(\nu(X_D=0)\)). Hence (2) gives
\[
\Pr(|X_H|>0\mid X_B=0)
\ \le\
\left(4(4R_*)^{k-1}\,k\,\frac{\kappa(D_m)}{|D_m|}\right)^{1/k}
\ \longrightarrow\ 0.
\tag{3}
\]
This is finite-box conditioning, not conditional probability
defined by conditioning on an infinite event of probability zero.
For a finite absolute first moment the ratio in (3) is O(1/m),
but this generic bound has no uniform-in-k conclusion at that
scale. It is the summable-rate, fixed-hole conclusion that is
needed below.

## 3. Consecutive vacancy and extinction rank on the line

Take d=1 and suppose \nu is nontrivial. Let a_n denote its
length-n void probabilities. Downward FKG gives increasing
\(r_n=a_{n+1}/a_n\) with limit \(r\in[a_1,1]\); hence
\(a_n^{1/n}\to r>0\) and \(b_n=a_n/r^n\) decreases.
For any fixed odd k≥3, let \(c_{n,k}\) denote the probability
of two length-n vacant flanks around a k-site central hole.
By (3), \(a_{2n+k}/c_{n,k}\to1\).
By ordinary association \(c_{n,k}\ge a_n^2\).
If r<1 and \(b_n\to b>0\), it follows just as in
[the qualitative nearest-neighbor proof](../contiguous-infinite-rank/proof.md)
that \(1\le r^k/b\) for every such k. This is impossible.
If r=1, then \(b_n=a_n\to0\) because the nontrivial upper law is
an ergodic factor of the iid graphical clocks and hence has
positive almost-sure spatial density. Thus \(b_n\to0\) in both
cases and \(b_n^{1/n}\to1\). The same radial Abel argument rules
out a rational generating function, so the contiguous Hankel
rank is infinite (also at every fixed arithmetic stride and offset).
The generating functions describe extinction from the reversed
arrow process by duality; spatial reflection maps an interval
to an interval, giving the corresponding statement for the
original arrow rates as well.


**Allowing the gap to grow on the line.** Write
\(u_n=\kappa([0,n])/(n+1)\to0\) and \(s_n=\log(1/u_n)\);
the nontrivial law entails \(\Lambda>0\), so \(u_n>0\).
With \(A=\max(1,2\Lambda)\), the finite inequality before the
limit, using the radius-n margin of every gap site, gives
\[
\theta_{n,k}\le
\left(4(4Ak)^{k-1}k u_n\right)^{1/k}
\le 4Ak e^{-s_n/k}.
\]
For large n take \(k=\lfloor s_n/(2\log s_n)\rfloor\ge1\).
Then \(\theta_{n,k}\le 4Ak/s_n^2\to0\), and
\(a_{2n+k}=c_{n,k}(1-\theta_{n,k})\ge a_n^2(1-\theta_{n,k})\).
Monotonicity of \(b_n\) gives \(b_n\le r^k/(1-\theta_{n,k})\).
Thus when \(r<1\), for all sufficiently large n,
\[
b_n\ \le\ \frac2r\exp\left[
 -\frac{|\log r|}{2}\frac{s_n}{\log s_n}\right].
\]
This bound depends on the truncated rate itself. It is not a
power law for arbitrary summable kernels and is weaker than the
finite-moment power bound in the previous note when that applies.

For example a directed kernel with rates proportional to
\(j^{-1-\alpha}\) on positive j, \(0<\alpha<1\), is not covered
by a subpolynomial-truncated-moment argument, but is covered here
whenever the upper law is nontrivial. This is not a claim of
nontriviality for any chosen rate in that family. Nor does a
rank result about the upper law exclude every possible
superharmonic certificate, estimate a critical rate, or
give external peer review.
