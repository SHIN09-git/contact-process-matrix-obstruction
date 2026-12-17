# Bulk strictness from isolated sites and pivotal arrows

Use the abstract line process with unit recoveries, summable
rates \(\lambda_d\) for \(d\ne0\), total \(L\).
Write \(r_T(\lambda)\) for the true spatial root of
extinction by T from a full interval.
For \(0<T<U\) we prove
\[
 \int_T^U e^{-(L+1)t}\,dt
 \ \le\ \log r_U(\lambda)-\log r_T(\lambda)
 \ \le\ \int_T^U\left(\frac{e^{Lt}}{1-e^{-t}}-1\right)\,dt .
\tag{1}
\]
For another summable nonnegative kernel \(\sigma\) let
\(S=\sum_d\sigma_d,\ L_*=L+S\), and put
\[
       \gamma(T,L_*)=
             e^{-(4L_*+3/2)T}(1-e^{-T/4})^2 .
\]
Then
\[
 \frac T2\,\gamma(T,L_*) S
 \ \le\ \log r_T(\lambda)-\log r_T(\lambda+\sigma)
 \ \le\ T S .
\tag{2}
\]
Thus the two monotonicities are strict for strictly increased
time or rate, including infinite first moments. These are
fixed-time inequalities, not monotonicity under fixed-total
redistributions or at a critical threshold.

## 1. Work at finite volume and remove it at fixed T

For a finite interval I of size n let \(A_I(t;\lambda)\)
be extinction at or before t in the restricted process
starting with I full. As in
[the connected-arrow proof](../capped-time-polymer/proof.md),
suppressing only outbound arrows from I makes the unrestricted
and restricted evolutions agree, and deletion of arrows
monotonically decreases the occupied set. Hence the actual
\(a_n(t;\lambda)\) satisfies
\(e^{-t\kappa(n)}A_I(t;\lambda)\le a_n(t;\lambda)\le
A_I(t;\lambda)\). Here
\(\kappa(n)=\sum_d\lambda_d\min(n,|d|)=o(n)\)
by summability. Thus \(n^{-1}\log A_I(t;\lambda)\to
\log r_t(\lambda)\) at each fixed positive t, with r_t
positive by the all-recovery/no-originating-arrow event.
We will integrate the finite-volume inequalities before
taking this limit, so no interchange of derivatives and
an infinite-volume limit is needed.

## 2. Strict increase with the cap

The generator of the finite chain gives
\(\partial_t A_I(t)=\Pr(X_t\text{ has exactly one
occupied site})\), since entrance to empty can occur only
by the lone particle recovering, with rate one.
For each x∈I impose no recoveries at x and no original
arrows originating from x through t. Their cost is at
least \(e^{-(1+L)t}\). Under these conditions x stays
occupied and can have no effect on other sites; arrows
arriving at x are ineffective. The remaining sites evolve
as the restricted process on \(I\setminus\{x\}\),
independent of the imposed events. The probability of
its extinction by t is at least \(A_I(t)\), by deleting x
and its arrows. Consequently
\[
         \Pr(X_t=\{x\})\ge e^{-(1+L)t}A_I(t).
\]
The single-site events for different x are disjoint, proving
the left derivative bound for \(\log A_I(t)/n\).

For the upper bound,
\[
 \frac{\Pr(X_t=\{x\})}{A_I(t)}
   =\frac{\Pr(X_t(x)=1\mid X_t=0\text{ on }I\setminus\{x\})}
          {\Pr(X_t(x)=0\mid X_t=0\text{ on }I\setminus\{x\})}.
\]
The finite-time law from full is downward FKG by the
standard preservation theorem as used in
[the finite-flow note](../finite-hole-flux/proof.md).
In particular the conditional vacancy probability
in the denominator is at least the unconditional one.
Vacancy at x has probability at least
\(e^{-Lt}(1-e^{-t})\): suppress all arrivals there and
require a recovery. Thus this odds ratio is at most
\(e^{Lt}/(1-e^{-t})-1\).
Summing gives the upper derivative bound. Integrate and
take the spatial limit to obtain (1).

## 3. Uniformly many pivotal arrows for an addition

Interpolate \(\lambda+s\sigma\) for \(s\in[0,1]\).
For fixed I the derivative of the extinction probability
is given by insertion of one arrow: for every internal
oriented edge \(u\to v\) of added rate
\(\sigma_{v-u}\) integrate, over \(w\in[0,T]\), the
difference of the extinction indicator after inserting
a clock there and before insertion. This follows by
coupling a positive increment in s with independent
Poisson clocks: to first order exactly one new clock
occurs, uniform in time, and two or more cost second
order for each fixed finite I. The finite probability
is differentiable in s (finite matrix exponential).
By monotonicity the insertion can only remove extinction,
so equivalently the negative derivative divided by
\(A_I(T)\) sums the conditional pivotal probabilities
given original extinction, with the stated edge/time
weights.

For a specified internal edge and \(w\in[T/4,3T/4]\),
isolate both endpoints by suppressing all original arrows
incident to either, costing at least \(e^{-4L_*T}\)
at any s. Independently require no recovery of u before
\(3T/4\) and at least one thereafter, and at least one
recovery of v by \(T/4\) and none thereafter. The product
of these probabilities is \(e^{-3T/2}(1-e^{-T/4})^2\).
Require the independently evolving rest to extinguish
by T; its probability is at least \(A_I(T)\).
Under these events the original process dies out,
but at w, u is occupied, v is vacant, and v has no
later recovery. The inserted arrow is effective and
leaves v occupied through T. This is a sufficient
pivotal configuration. Thus the conditional pivotal
probability is at least \(\gamma(T,L_*)\), uniformly
over internal edges, s, and the specified central
time window. Summing and integrating in s proves a
logarithmic drop at least
\[
        (T/2)\gamma(T,L_*) \sum_d (n-|d|)_+\sigma_d .
\]
For the opposite inequality, suppress every extra
arrow in the finite interval for the entire T. This
costs \(\exp[-T\sum_d(n-|d|)_+\sigma_d]\) and gives the
old process exactly. Divide by n and take limits by
summability to obtain (2).

## 4. Consequences and scope

Taking \(U\to\infty\) in (1) and using
\(r=\sup_U r_U\) from the
[protected-block proof](../protected-block-tail/proof.md) gives
\[
                  \log(r/r_T)\ge \frac{e^{-(L+1)T}}{L+1}.
\tag{3}
\]
In particular no finite cap reaches the eventual root, even
without a finite jump moment. This is a lower bound on the
remaining gap, not a matching upper bound.
With finite first moment J and r<1 one may also use
\(C_T\ge e^{-JT}\) (restricted probability is
submultiplicative in interval length, and outbound suppression
costs at most \(e^{-JT}\)) together with the
[finite-range prefactor bound](../finite-range-transfer/proof.md)
when available and the almost inverse-power eventual tail.
In that finite-range case
\(\limsup_{T\to\infty}-T^{-1}\log\log(r/r_T)
 \le\min(L+1,J)\):
the J part follows from \(C_T\lesssim_\varepsilon
[\log(r/r_T)]^{1-\varepsilon}\) as in the transfer proof
and letting \(\varepsilon\downarrow0\).
This still does not identify the actual convergence rate.

For arbitrary pairs of summable kernels, compare both
with their coordinatewise minimum. The upper side of
(2) gives
\[
 |\log r_T(\lambda)-\log r_T(\mu)|
     \le T\max\left\{\sum_d(\lambda_d-\mu_d)_+,
                         \sum_d(\mu_d-\lambda_d)_+\right\}.
\]
Together with the finite-volume bracket
\(e^{-T\kappa(n)/n} A_I(T)^{1/n}\le r_T\le A_I(T)^{1/n}\)
(the upper bound follows by deleting edges between
blocks of size n), this gives an effective enclosure
whenever the rates and a tail modulus are supplied.
None of these inequalities compares distinct biases with the
same total rate solely by monotonicity.
