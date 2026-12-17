# Endpoint bounds in the process conditioned to extinguish

On the abstract line with unit recoveries and directed finite-range
kernel, let \(g(A)\) be the true eventual extinction probability
from finite A, and \(r=\lim_n g([1,n])^{1/n}\).
Let \(h_n\) be protected extinction in \([1,n]\) before the first
outbound arrow from an occupied site, as in the
[protected-block theorem](../protected-block-tail/proof.md).
Assume \(0<r<1\). For nearest-neighbor right and left rates
\(a,b\) with \(L=a+b\), we prove that if \(Lr^2<1\), then
\[
           (1-Lr^2)g([1,n])\le h_n\le g([1,n])\qquad(n\ge1).
\tag{1}
\]
The stronger individual endpoint bounds and their finite-range
forms are below. They are statements under eventual extinction,
not under survival or ordinary unrestricted initial dynamics.

## 1. One-sided vacancy ratios

For \(x\notin A\) lying strictly on one side of a finite set A,
\[
                      g(A\cup\{x\})/g(A)\le r .
\tag{2}
\]
Indeed by graphical duality the ratio is the conditional
probability of vacancy at x given vacancy on A in the upper
law of the reversed kernel. Downward FKG implies that adding
more sites to that vacancy conditioning only increases this
probability. Fill a whole interval adjacent to x on the side
of A that contains A. The resulting ratio is a consecutive
vacancy ratio, at most its limit r by log-convexity and
supermultiplicativity as in the finite-flow proof. The
consecutive vacancy sequence for the reversed kernel agrees
by reflection with the original extinction sequence. For
\(A=\varnothing\) the same bound follows from \(g(\{x\})\le r\).
All denominators are strictly positive because any finite set
can recover before any arrow leaves any of its initially
occupied sites, with positive probability.

Under conditioning on eventual extinction, finite states
follow the Doob transform by the positive harmonic function g
(with \(g(\varnothing)=1\)). Thus a transition \(A\to A'\) has
its ordinary rate multiplied by \(g(A')/g(A)\). This follows
directly by the Markov property at the first jump and Bayes'
rule, or by the conditional likelihood martingale
\(g(A_t)/g(A_0)\). The conditioned chain is nonexplosive
as it is an absolutely continuous conditioning of the original
trajectory on a positive-probability event. In particular
the death rate of the rightmost or leftmost site is at least
\(1/r\) by (2), including from a singleton.

## 2. Nearest-neighbor outward excursions

Consider the right endpoint \(M(A)=\max A\) for \(A\ne\varnothing\),
and set \(\phi(A)=e^{s(M(A)-M(A_0))}\) there, \(\phi(\varnothing)=0\),
with \(s>0\). The only upward jump of the right endpoint is
from the current endpoint to the adjacent site at rate at most
\(a r\) using (2). A death of the endpoint reduces it by at
least one or sets \(\phi=0\). The transformed generator therefore
obeys, on nonempty A,
\[
      {\cal L}^g\phi(A)
      \le \phi(A)\big[a r(e^s-1)-r^{-1}(1-e^{-s})\big].
\tag{3}
\]
Other transitions do not affect the endpoint.
If \(0<a r^2<1\), choose \(e^s=1/(a r^2)\), making the
bracket zero. A nonnegative stopped supermartingale argument gives,
for every integer m≥1,
\[
 \Pr_{A_0}\big(\sup_{t<\tau}M(A_t)\ge M(A_0)+m
                                  \ \big|\ \tau<\infty\big)
           \le (a r^2)^m .
\tag{4}
\]
For example localize by the number of jumps and a finite
time, stop additionally on the first crossing, and pass to
the limit using the bounded value up to the crossing or
Fatou's lemma. If \(a=0\) the right outward probability is
zero. The reflected result holds for left outward displacement
with \(b r^2\). These are bounds for every finite nonempty
initial set, regardless of its internal holes. If \(Lr^2<1\),
a union bound for m=1 gives probability at least \(1-Lr^2\)
under conditioning that neither hull endpoint ever leaves
the initial interval. Starting full in \([1,n]\), the
conditional event of no such exit is exactly protected
extinction: until the first outward arrow from an occupied
source there is no occupied site outside, so such an arrow
necessarily effects an actual exit. This gives (1).
For example the uniform directional product comparison of
[Liggett–Steif, Theorem 2.1](https://arxiv.org/pdf/math/0504530#page=9)
implies \(r\le4/L\) for \(L\ge4\); thus (1) applies in
particular for all nearest-neighbor biases at \(L>16\).
This is only a sufficient range for the estimate.

## 3. Finite-range forms and a time bound

For a general finite-range kernel put
\(u_j^+=\sum_{d\ge j}\lambda_d\) for \(j\ge1\), and
\(u_j^-=\sum_{d\le-j}\lambda_d\).
On a jump producing a new right endpoint at distance j
above the old one, there is at most one candidate source for
each signed displacement; its birth rate after conditioning
is at most \(r\lambda_d\). Thus the right bracket in (3)
is replaced by
\[
      F_+(s)=r\sum_{j\ge1}u_j^+(e^{sj}-1)
                       -r^{-1}(1-e^{-s}),
\tag{5}
\]
and the left bracket analogously by \(F_-(s)\).
When \(F_\pm(s_\pm)\le0\), the corresponding one-sided
outward probability by distance m is at most \(e^{-s_\pm m}\).
Overshoots leave the value at least \(e^{s_\pm m}\).
In particular a positive test parameter with strict inequality
exists whenever \(r^2\sum_j j u_j^\pm<1\), by differentiating
(5) at zero. If no jumps point outward on that side, its
probability is zero. If both outward bounds at m=1 sum
to less than one, (1) holds with \(1-Lr^2\) replaced by one
minus that sum, for the same genuine protected event.

For strict \(F_\pm(s_\pm)=-c_\pm<0\), the same generator
argument gives \(\mathbb E^g[e^{c_\pm t}\phi_\pm(A_t)]\le1\),
taking the corresponding signed endpoint and value zero
after extinction. On survival to time t at least one
of the right or left endpoints has retreated by at most
half the initial diameter \(\ell=\max A_0-\min A_0\):
otherwise the current left endpoint would lie to the right
of the current right endpoint. Markov's inequality yields
\[
 \Pr_{A_0}(\tau>t\mid\tau<\infty)
 \le \min\!\left(1,
 e^{s_+\ell/2-c_+t}+e^{s_-\ell/2-c_-t}\right).
\tag{6}
\]
This is linear scale in the initial diameter, not a
logarithmic or uniform relative extinction-time bound for
long intervals. Neither (1), (4), nor (6) compares rates
of opposite biases at fixed total rate.

## 4. The same bounds at a finite extinction cap

Let \(g_w(A)=\Pr_A(\tau\le w)\) for \(w>0\), and \(r_w\)
its contiguous exponential root. For each such w, \(g_w\)
is dual to the vacancy law at elapsed time w from full,
for the reversed kernel. Downward FKG is preserved from the
full law, by the same finite-box and limiting argument as
for the stationary law. Therefore (2) holds at time w
with \(g_w,r_w\) in place of \(g,r\). At time \(t<T\) the chain
conditioned on extinction by T has the time-dependent
transition factors \(g_{T-t}(A')/g_{T-t}(A)\),
by the Markov property at the next jump in a small time
interval. Since \(r_w\) increases with w, births
beyond an endpoint have factor at most \(r_T\), and
endpoint deaths have factor at least \(1/r_T\), throughout
this conditioned trajectory. The same drift and stopping
proof applies on every \([0,T-\xi]\), then let \(\xi\downarrow0\).
The extinction time has no atom at deterministic positive T
(a finite number of effective jumps on bounded windows, each
with absolutely continuous holding time), and premature
outward crossings are detected before T.

In particular for nearest-neighbor rates \(Lr_T^2<1\) gives
\[
 (1-Lr_T^2)a_n(T)\le h_n(T)\le a_n(T)
\]
uniformly in n, with the same geometric bounds on outward
excursions given extinction by T. Since \(r_T\le1-e^{-T}\le T\),
this factor is at least \(1-LT^2\) whenever the latter is
positive. Thus at short time, protected extinction is a
relative approximation of the true capped probability with
quadratic-in-time error uniform in interval length. For
finite range the estimates use (5) with \(r_T\) the same
way. No assertion here assumes convergence of a finite-time
initial law to a nontrivial stationary law.
