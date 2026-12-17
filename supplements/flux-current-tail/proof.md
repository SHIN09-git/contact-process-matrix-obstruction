# Telescoping stationary currents sharpens the finite-hole bound

Use the notation and upper-law setup of
[the original finite-flow bound](../finite-hole-flux/proof.md).
Thus \(L=\sum_{d\ne0}\lambda_d\), \(J=\sum_{d\ne0}|d|\lambda_d<\infty\),
and unit recoveries; rates need not be symmetric. Write \(a_N\)
for contiguous vacancy of length N and \(c_{n,k}\) for vacancy
of both length-n flanks separated by a length-k gap.
A nontrivial upper law has L>1: at stationary one-site density
\(\rho>0\), balance and association give
\(\rho=\sum_d\lambda_d\Pr(X_0=0,X_{-d}=1)\le L\rho(1-\rho)\).
We prove for constants C,M depending only on L,J,
\[
1\le c_{n,k}/a_{2n+k}\le
 1+\frac{C k^{M+1}}{n+1}\left(\frac{1+L}{2}\right)^k .
\tag{1}
\]
For the nontrivial law let \(r=\lim a_n^{1/n}\in(0,1]\).
If r<1, then for some finite \(C',B\) depending on the rates,
\[
 \frac{a_n}{r^n}\le C' n^{-\delta}(\log n)^B,\qquad
 \delta=\frac{-\log r}{\log((1+L)/2)}.
\tag{2}
\]
This is strictly stronger in polynomial exponent than the previous
finite-flow comparison, not a sharpness or matching lower bound.

## 1. Net current through occupancy levels

Write D for the interval of length \(2n+k\), H for its central
length-k gap, and \(B=D\setminus H\) for the two flanks.
Set \(p_j=\Pr(X_B=0,\ |X_H|=j)\). As before \(p_0=a_{2n+k}>0\)
and \(p_1/p_0\le kJ/(n+1)\) by the singleton odds comparison.

Let \(d_j=j p_j\) be the flux of recoveries from level j to level
j−1, and let \(u_j\) be the flux from level j to j+1 by births in
H while the flanks are vacant. Let \(\ell_j^{\rm out}\) and
\(\ell_j^{\rm in}\) be the flux out of and into level j that changes
flank vacancy. The level-j balance is
\[
 d_{j+1}-u_j=d_j-u_{j-1}+\ell_j^{\rm out}-\ell_j^{\rm in}.
\]
Sum this identity from level 1 through j, not from level zero.
Collecting the currents before discarding nonnegative influx gives
\[
 (j+1)p_{j+1}\le u_j+p_1+\sum_{i=1}^j\ell_i^{\rm out}.
\tag{3}
\]
Here the omitted term \(-u_0\) is nonpositive. This is the
improvement over summing the whole outgoing rate at each level
separately, which charged all recoveries again at every step.

On a level-j state, H-to-H births have total rate at most
\(L\min(j,k-j)\), using either the sum of all outgoing clocks
from occupied sites or the sum of all incoming clocks at vacant
sites. Births into H from outside D, which are possible for long
jumps, have rate at most J. Loss of flank vacancy has rate at
most 2J: arrows from H to the outside of H have total rate at
most J, and arrows from outside D to D at most J. Both seam
bounds follow by counting \(\min(N,|d|)\) crossing arrows
per signed jump d for intervals of length N. No flank site
is occupied before the loss. Hence, with \(S_j=\sum_{i=1}^j p_i\)
and \(D_0=1+3J\),
\[
 p_{j+1} \le b_j p_j+\frac{D_0}{j+1}S_j,\qquad
 b_j=L\min(j,k-j)/j,\quad 1\le j<k.
\tag{4}
\]
We used a slightly larger \(b_j\) by replacing \(j+1\) with j,
and absorbed the \(Jp_j\) term into \(D_0 S_j\).

## 2. Bound the entire positive-occupancy mass

The following proof only uses (4), nonnegativity, and \(L>1\).
If \(p_1=0\), (4) makes all \(p_j=0\) for j≥1. Otherwise
we use adjusted masses \(W_j(c)=p_j+cS_j\) for \(c>0\).
For a step \(j\to j+1\) at the same weight c, (4) gives
\[
 W_{j+1}(c)\le
  (1+c)b_j p_j+
  \left(c+(1+c)D_0/(j+1)\right)S_j .
\tag{5}
\]
Thus the multiplier is at most the maximum of \((1+c)b_j\)
and \(1+(1+c)D_0/[(j+1)c]\). Changing from c to c' costs
at most \(\max(1,c'/c)\).

For \(j\le k/2\) choose \(c_j=K/(j+1)\) where \(K> D_0/(L-1)\)
is fixed. Then \(b_j=L\) and the two multipliers from (5)
are at most \(L+C_1/(j+1)\) with \(C_1=\max(LK,D_0)\).
The weights here decrease, so all changes within the early
regime cost at most one.

For \(j>k/2\), take \(h=\sqrt{2D_0/k}\le1/2\); it suffices
to prove the estimate for sufficiently large k. We have
\(D_0/(j+1)\le h^2\). Write \(d=|b_j-1|\) and set
\[
 c_j=
 \begin{cases}
  2h^2/(d+h),& b_j\ge1,\\
  (d+h)/2,& b_j<1 .
 \end{cases}
\]
We use the second formula at \(j=k\) to define the final
weight as well, since \(b_k=0\).
For \(b_j\ge1\) the first multiplier is \(b_j+2b_jh^2/(d+h)\)
and the second is at most \(1+h^2+(d+h)/2\).
The second exceeds \(b_j\) only if \(d<h+2h^2\), in which
case its excess is at most \(h\) and \(d+h\le3h\).
For \(b_j<1\) the first multiplier is at most \(1+(h-d)/2\);
it exceeds 1 only if \(d<h\), when its excess is at most
\(h^2/(d+h)\). The second is at most \(1+h^2+2h^2/(d+h)\).
Consequently the late multiplier at a fixed weight is at most
\[
  \max(1,b_j)\left(1+\frac{C_2h^2}{|b_j-1|+h}\right),
 \qquad C_2=2L+6 .
\tag{6}
\]

For \(j>k/2\), \(b_j=L(k-j)/j\) decreases strictly. The late
weights increase separately on each of the two sides of
\(b_j=1\). All late weights lie between \(c_*/k\) and a
fixed upper constant (depending on L and \(D_0\)); the
single transition from the early weights obeys the same
bounds. Thus the total change-of-weight penalty is bounded
by a fixed power of k: telescope increasing choices within
each of at most two groups and bound the two intergroup
changes individually. No uniform gap from \(b_j=1\) is assumed.

The losses in (6) multiply to at most a power of k, since
with \(j_*=Lk/(L+1)\),
\[
 h^2\sum_{k/2<j<k}\frac1{|b_j-1|+h}
 \le 2D_0\sum_{k/2<j<k}\frac1{(L+1)|j-j_*|+kh}
 =O_{L,D_0}(\log k).
\]
The last inequality groups distances into consecutive unit
bands containing at most two integers each and uses \(kh\ge1\).
The early \(C_1/(j+1)\) corrections likewise cost only a power
of k. The uncorrected factors have sharp integrated upper
envelope
\[
 \prod_{j=1}^{k-1}\max(1,b_j)
 \le \exp\!\left(k\int_0^1
        \log_+\frac{L\min(x,1-x)}{x}\,dx\right)
 =\left(\frac{1+L}{2}\right)^k.
\]
The inequality uses the right Riemann sum of a nonincreasing
nonnegative function. For the equality, the integral is
\((\log L)/2+\int_{1/2}^{L/(L+1)}\log(L(1-x)/x)\,dx\).
The primitive on the second interval is
\(x\log L-(1-x)\log(1-x)-x\log x\), giving the stated value.
Since \(c_k\ge1/2\), \(S_k\le2W_k(c_k)\).
Starting with \(W_1(c_1)=(1+c_1)p_1\) proves
\(S_k\le C k^M ((1+L)/2)^k p_1\).
For bounded k the same estimate holds by raising C, using
(4) a bounded number of times. This proves (1).

## 3. Return to the true contiguous sequence

As in the earlier note, downward association gives
\(a_{n+1}/a_n\uparrow r\), so \(b'_n=a_n/r^n\) is nonincreasing.
Ordinary association gives \(c_{n,k}\ge a_n^2\).
Using \(b'_{2n+k}\le b'_n\) in (1) yields
\[
 b'_n\le r^k\left(1+\frac{C k^{M+1}}{n+1}
                         \left(\frac{1+L}{2}\right)^k\right).
\]
For sufficiently large n take
\(k=\lfloor(\log n-(M+1)\log\log n)/\log((1+L)/2)\rfloor\), so k≥1
and the bracket is bounded. This gives (2) with \(B=(M+1)\delta\),
including the harmless floor factor r^{-1}. We do not infer any
rate improvement for kernels with infinite first moment, the
case r=1, a matching lower bound, or a real-world application.
