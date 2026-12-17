# Protected finite blocks and an almost inverse-linear upper bound

Use the abstract line process with \(L=\sum_{d\ne0}\lambda_d<\infty\)
and \(J=\sum_{d\ne0}|d|\lambda_d\) as in
[the finite-flow note](../finite-hole-flux/proof.md). Recoveries have
unit rate. We assume \(J<\infty\) for the polynomial bound.
Let \(a_n\) be the upper stationary vacancy probability on a
contiguous n-site interval, and let \(r=\lim a_n^{1/n}\).
By graphical duality \(a_n\) is the extinction probability from a
full interval for the reversed rates; reflecting the interval
identifies this with extinction also for the original rates.
We use the original clocks for both statements below.
If \(0<r<1\), then for every \(\epsilon>0\) there is \(C_\epsilon<\infty\)
depending on the rates and \(\epsilon\) such that
\[
       a_n/r^n\le C_\epsilon n^{-1+\epsilon}\qquad(n\ge1).
\tag{1}
\]
This concerns true probabilities at fixed rates. It does not give a
matching lower bound, an exact exponent, or an estimate when \(r=1\).

## 1. Protected finite-block roots exhaust r

For a full interval of length m, let \(h_m\) be the probability
of extinction before any arrow whose source is occupied inside the
interval and whose destination is outside it. The process evolves
inside the interval until extinction or this failure. Thus an
outbound arrow from a vacant source is harmless, and the forbidden
clock definition depends only on the originating clocks inside
the interval. Set \(h_0=1\). The event has positive probability by
suppressing all arrows originating in the interval for one unit
of time and having all m sites recover. In the unrestricted
process starting with just this interval full, a success is a
genuine extinction event, so \(h_m\le a_m\).

Let \(a_m(T)\) be the unrestricted probability of extinction
by T. At each fixed T, graphical additivity says that the union
of two starting intervals has become empty exactly if both
individual starting intervals have become empty, using the same
clocks. The two events are increasing in recoveries and decreasing
in arrows. The Harris graphical association inequality (or a
finite-box finite-time approximation by independent clock bits)
makes \(a_m(T)\) supermultiplicative in m, as it does for \(a_m\).
The Poisson graphical construction is valid for summable rates
and the backward or forward finite test process has finitely many
vertices on each bounded time interval almost surely.
It follows that \(r_T=\lim_m a_m(T)^{1/m}=\sup_m a_m(T)^{1/m}\)
for every \(T>0\), and
\[
 \sup_{T>0}r_T=\sup_m\sup_{T>0}a_m(T)^{1/m}
             =\sup_m a_m^{1/m}=r.
\tag{2}
\]
In particular no uniform conditioned extinction-time estimate is
required for intervals whose length tends to infinity.

Suppressing all outbound arrows from the interval through T
has probability \(\exp(-\kappa(m)T)\), where
\(\kappa(m)=\sum_d\lambda_d\min(m,|d|)\).
Conditioning on this suppression cannot decrease extinction by T:
couple by deleting only those arrows from the original construction.
Thus
\[
 h_m\ge \exp(-\kappa(m)T)\,a_m(T).
\]
For each fixed T its m-th root lower limit is at least \(r_T\).
Indeed \(\kappa(m)/m\to0\) even for all summable kernels by dominated
convergence. Since \(h_m\le a_m\), (2) proves
\[
           \sup_m h_m^{1/m}=\lim_m h_m^{1/m}=r.
\tag{3}
\]
Only summability is needed for (3), not for the next step.
The equality is about exponential rates, not a relative estimate
of \(h_m/a_m\).

## 2. Fixed-size witnesses give finite-gap comparison

Let the interval D have length \(2n+k\), H its central gap of
length k, and B the two remaining length-n flanks. Write
\(p_j=\Pr(X_B=0,\ |X_H|=j)\) in the upper stationary law.
The prior finite-flow argument gives \(p_0=a_{2n+k}>0\) and
\(p_1/p_0\le kJ/(n+1)\) by downward association and stationary
balance for full vacancy. We will compare \(S=\sum_{j=1}^k p_j\)
to \(p_1\) by a time occupation argument.

Fix an integer m≥1, put \(q=h_m^{1/m}\), and tile H into
m-site intervals and at most one shorter nonempty remainder.
For each tile start it full and use only clocks originating in it.
Let its success be its protected extinction as in section 1.
These successes are independent, including for long jumps:
clocks classified by distinct source sites are independent
even when they share destination sites. The product of success
probabilities is at least \(c_m q^k\), where one may take
\(c_m=\min_{0\le s<m}h_s q^{-s}>0\).

Each tile, up to failure or extinction, is a finite chain having
uniformly positive probability of absorption within one time
unit, from any nonabsorbed state. To see this, suppress all
arrows originating in that tile and require each site to
recover at least once; the probability is at least
\(\exp(-mL)(1-e^{-1})^m>0\). By the Markov property its
absorption time has a geometric upper tail in integer time.
Given success the tail is bounded by that same upper bound
divided by the positive success probability of the tile.
There are only m possible positive tile lengths, so constants
are uniform over the tiles. Conditional on all successes,
a union bound gives probability at least one half that all
finish by \(T=C_m\log(k+1)\) for a sufficiently large fixed
\(C_m\). This assertion uses only finite fixed-size tiles and
does not say a true long interval extinguishes in logarithmic
time conditional on extinction.

Independently suppress arrows from outside D to D up to T.
Their total rate is \(\kappa(2n+k)\le J\), and their clocks
are disjoint from tile-origin clocks. This suppression costs at
least \(e^{-JT}\); it includes long jumps that skip a flank.
On the intersection of these events, from any initial state with
B vacant and H nonempty, the true trajectory inside D keeps B
vacant and becomes empty by T. Indeed the union of the full tile
trajectories, with B vacant, is the valid full-H evolution in D:
no arrow from an occupied tile site leaves its tile, even if
the endpoint belongs to another currently occupied tile. The
true H starting set is a subset of the full set, so remains
inside this union by attractiveness. Outside D cannot influence
this comparison by the suppression. Since counts change one
site at a time, the trajectory has reached a state with B
vacant and exactly one H site occupied by T.

Let \(\sigma\) be the first such hitting time. With the original
unrestricted stationary process, the preceding argument gives
\[
 \Pr(\sigma\le T)\ge S\, c_m q^k e^{-JT}/2 .
\]
The event establishing this need not be observable at \(\sigma\).
Apply the strong Markov property at \(\sigma\) to the event
\(\{\sigma\le T\}\), not to the future of the constructed tile
event. From a one-site state in D, the next one time unit stays
in this cylinder with probability at least \(c=e^{-(1+L+J)}\):
suppress the recovery and all outgoing arrows from the single
occupied site, and all arrivals into D from outside D. These
rates together are bounded independent of n and k. Other
inside sites remain empty. Integrating indicator time in the
cylinder on \([0,T+1]\) and using stationarity now gives
\[
       (T+1)p_1\ge c\Pr(\sigma\le T)\ge
                      S c c_m q^k e^{-JT}/2 .
\tag{4}
\]
This does not assume stationarity of the isolated tiles or the
clock-suppressed process.

Combining (4) with the singleton odds bound, there are finite
constants \(A_m,M_m>0\) depending only on the fixed m and
rates such that
\[
 \frac{c_{n,k}}{a_{2n+k}}=1+\frac S{p_0}
    \le 1+\frac{A_m (k+1)^{M_m}q^{-k}}{n+1}.
\tag{5}
\]
The statement also holds trivially when \(S=0\), and covers
every finite k, not just multiples of m.

## 3. Optimize k after choosing the comparison block

Write \(b_n=a_n/r^n\). Downward FKG as in the finite-flow note
gives log-convexity of \(a_n\), so \(b_n\) is nonincreasing.
Ordinary association gives \(a_n^2\le c_{n,k}\). Thus (5)
implies
\[
 b_n\le r^k\left(1+\frac{A_m(k+1)^{M_m}q^{-k}}{n+1}\right).
\]
If \(r<1\), then \(0<q\le r<1\). Taking
\[
 k=\left\lfloor
 \frac{\log n-M_m\log\log n}{-\log q}\right\rfloor
\]
for sufficiently large n makes the bracket bounded. For every fixed m
we obtain \(b_n\le C_m' n^{-\delta_m}(\log n)^{M_m\delta_m}\)
with \(\delta_m=(-\log r)/(-\log q)\).
Now (3) makes \(\sup_m\delta_m=1\). First choose one fixed m
with \(\delta_m>1-\epsilon/2\) (the claim for larger epsilons follows
from smaller ones); only then let n tend to infinity and absorb
the fixed power of \(\log n\). This proves (1). In particular
the proof may make constants very large as \(\epsilon\) decreases;
it does not justify \(\epsilon=0\) with a bounded or polylogarithmic
factor, nor a same-order lower bound. The quantitative part assumes
finite J, even though (3) under summability was enough to identify
the protected rate.

## 4. Time-capped witnesses also cover some infinite first moments

There is a separate, shorter-duration version of the bound.
Define \(h_m(T)\) as protected extinction **by T**, and
\(q_{m,T}=h_m(T)^{1/m}\). The same fixed-T arrow suppression
used in section 1 proves \(\sup_m q_{m,T}=r_T\): the upper
bound follows from \(h_m(T)\le a_m(T)\le r_T^m\), and the
m-th root lower limit from \(\kappa(m)=o(m)\).
In the tiling construction require every tile to succeed by
this fixed T. This replaces the product in section 2 by
\(c_{m,T}q_{m,T}^k\) and does not require a union bound or an
extinction-time estimate. Put \(R(D)=1+L+\kappa(2n+k)\).
After hitting the one-site cylinder, hold for time \(1/R(D)\)
with probability at least \(e^{-1}\), using the same independent
future clock bound. The same occupation-time argument, now without
bounding \(\kappa\) by J, gives for any summable kernel
\[
 \frac{c_{n,k}}{a_{2n+k}}
 \le 1+C_{m,T}
   \frac{k\kappa(n+1)[1+TR(D)]\,e^{T\kappa(2n+k)}q_{m,T}^{-k}}{n+1}.
\tag{6}
\]
The singleton odds estimate with \(\kappa(n+1)\), rather than
J, is exactly the one in the original finite-flow note.

In particular, suppose
\[
 K=\limsup_{n\to\infty}\kappa(n)/\log n <\infty,\qquad 0<r<1 .
\]
Every exponent strictly below
\[
 \mathcal D(K)=(-\log r)\,
       \sup_{T>0}\frac{(1-KT)_+}{-\log r_T}
\tag{7}
\]
is a valid polynomial upper exponent for \(a_n/r^n\).
Here \(r_T\in(0,r]\) and \(\sup_T r_T=r\) by section 1.
To verify this, take a fixed T and \(K'>K\) with \(K'T<1\),
and a fixed m with \(q=q_{m,T}>0\). Set
\[
 k=\left\lfloor
 \frac{(1-K'T)\log n-3\log\log n}{-\log q}\right\rfloor.
\]
For large n this is positive and \(O(\log n)\), and
\(\kappa(2n+k)\le K'\log n+O(1)\): apply the limsup with a
coefficient strictly between K and K' at length \(2n+k\).
In (6) the three factors \(k,\kappa(n+1),1+TR(D)\) are each
\(O(\log n)\); the displayed k makes the correction bounded.
As in section 3, \(b_n\) is bounded by \(r^k\) times that bracket.
The exponent obtained, up to a fixed logarithmic factor, is
\((1-K'T)(-\log r)/(-\log q)\). Let m approximate \(r_T\) and
let \(K'\) decrease to K in the choice of parameters; the
strict-exponent statement (7) follows. For K=0 it gives (1)
with the weaker assumption \(\kappa(n)=o(\log n)\), allowing
infinite first moment. For any finite K>0 the right side is
strictly positive by choosing \(0<T<1/K\). No rates or
asymptotic equivalence are asserted for \(K=\infty\) or \(r=1\).

When J is finite, (6) also gives the simple fixed witness
bound \(b_n\le C_{m,T}'(\log n/n)^{-\log r/(-\log q_{m,T})}\)
for large n. This uses only one power of k in (6), since
both seam rates there are bounded; the exponent can approach
1 by (2) and the identification of \(r_T\).
