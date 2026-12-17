# Diffusive order of the cap deficit for two jump magnitudes

Fix weights 0<a<1, b=1-a at magnitudes 1 and 2. Use the finite
height-cap root H_c=c exp(P_c) and its Bessel limit lambda from
[the preceding two-magnitude theorem](../microscopic-long-cap-bessel/proof.md).
There exist 0<C_1<C_2<infinity (depending on a) such that for
all sufficiently large c,

    C_1/c^2 <= log(lambda/H_c) <= C_2/c^2.

No uniformity as a approaches an endpoint, and no exact
coefficient or simultaneous high-rate/large-cap limit is claimed.

## 1. Gradient chain, maximum bound, and CLT

On L^2(R) let K(z,w)=exp(-a(|z|+|w|)/4-b|z+w|/2), and let
f be its positive even normalized Perron vector of eigenvalue
lambda. The Markov kernel P(z,dw)=K(z,w) f(w) dw/[lambda f(z)]
is reversible for pi(dz)=f(z)^2 dz. Its L^2(pi) operator is
unitarily conjugate to K/lambda, so on centered functions its
norm is at most a fixed theta<1. The chain is stationary ergodic
when started from pi, and invariant under simultaneous reversal
of all increments. Let g(z)=z. It is centered and is in
L^2(pi), since the kernel eigen-equation bounds f(z) by a
constant times exp(-a|z|/4). This bound follows immediately
from Cauchy-Schwarz in the integrated variable and b>=0.
The continuous version of f is positive, by the integral
equation, and bounded below on compact intervals.

Set h=(I-P)^(-1)g on the mean-zero space, and let
D_j=h(Z_j)-(P h)(Z_(j-1)). The stationary chain then has the
square-integrable martingale decomposition

    S_k := sum_{j=1}^k Z_j
         = sum_{j=1}^k D_j + (P h)(Z_0)-(P h)(Z_k).

The L^2 maximal inequality for the martingale gives
E max_{k<=m}|sum_{j<=k}D_j|^2<=4m||h||_2^2.
The squared maximum of the last endpoint term is bounded by
the sum of its m squared terms, so overall
E max_{k<=m}|S_k|^2 <= 18m||h||_2^2 for m>=1.
Moreover S_m/sqrt(m) converges in law to a centered normal of
variance sigma^2=||h||_2^2-||P h||_2^2>0. To use the stationary
martingale CLT (see [Brown](https://doi.org/10.1214/aoms/1177693494)),
stationarity and ergodicity give convergence of the normalized
conditional variance sum to E D_1^2. The conditional Lindeberg
sum goes to zero in probability by Markov's inequality and
E[D_1^2 1_{|D_1|>delta sqrt(m)}]->0 for each delta>0.
The two endpoint terms divided by sqrt(m) go to zero in L^2.
Finally the variance is positive because ||P h||<=theta||h||
and h is nonzero.

Let w(z)=exp(-a|z|/4) and G=w/f. Since w is in L^2(dz),
G is in L^2(pi). The unnormalized density of the m
gradient increments in a free single block, including its
endpoint factors, is exactly lambda^(m-1) times the
stationary path density multiplied by G(Z_1)G(Z_m).
This follows by telescoping the Perron transform and grouping
the one-site exponent.

## 2. Lower bound on H_c: stay inside and retain an anchor

Use heights in [0,c], with anchors in
[c/2-c/4,c/2+c/4]. Take an integer block length
m=floor(c^2/[2304(1+||h||_2^2)]), positive for large c.
Stationary probability that a partial sum exceeds c/4
in absolute value is at most 1/8 by the maximal estimate.
Choose K_0 finite so that pi(|z|>K_0)<=1/16. With probability
at least 3/4 both endpoints lie in [-K_0,K_0] and all
partial sums stay within c/4. This event is symmetric
under sign reversal, so either prescribed weak sign of S_m
accounts for at least 3/8. From a given anchor, prescribe
the sign opposite to its displacement from the center of
the anchor interval. The final position remains an anchor,
and every intermediate position stays in [0,c].
This gives a valid lower bound for every starting anchor.
On the endpoint interval G has a strictly positive lower
bound, so the unnormalized m-block integral for this
choice is at least C_0 lambda^(m-1) with C_0>0 independent
of c and of the starting height. Between consecutive blocks
one increment-bond factor exp(-b|z_m+z'_1|/2) was omitted; it
is at least exp(-b K_0) since both endpoints are restricted.
Consequently, iterating over valid anchor heights (no height
restart or additional volume factor is needed) gives
H_c >= lambda min(1,C_0 exp(-b K_0)/lambda)^(1/m).
As m is at least a positive constant times c^2 eventually,
this proves the upper bound on the logarithmic deficit.

## 3. Upper bound on H_c: a macroscopic block cannot keep all mass

For a block starting at any height in [0,c], feasibility
implies |S_m|<=c. Thus its unnormalized integral is at most

    lambda^(m-1) E_pi[G(Z_1)G(Z_m) 1_{|S_m|<=c}].

This bound is independent of the initial height. First truncate
G by G_M=min(G,M). The contribution removed is at most
2||G-G_M||_2 ||G||_2, uniformly in m, by the Markov
L^2 contraction bound. Pick M so the bound is at most lambda/4.
The remaining expectation is at most
M^2 Pr_pi(|S_m|<=c). Now take m=ceil(A c^2) with A fixed large.
The central limit theorem gives convergence of this probability
to Pr(|N(0,sigma^2)|<=1/sqrt(A)), which can be made strictly
smaller than lambda/(4M^2) by choosing A large enough.
For sufficiently large c the total weighted expectation is
therefore at most lambda/2, and the block integral at
most lambda^m/2.

For an upper bound on a whole chain, delete the between-block
increment-bond factors (at most one), retaining the continuity
of the heights from one block to the next. Each block then
has integral at most lambda^m/2 for every permissible initial
height. Integrate the initial height over [0,c] and take
the spatial root along concatenated whole blocks to obtain
H_c<=lambda 2^(-1/m). This gives the lower bound of order
c^-2 on the logarithmic deficit and completes the proof.

Only the abstract, iterated high-rate recovery-time model is used
in this argument. No interpretation at actual long times follows.
