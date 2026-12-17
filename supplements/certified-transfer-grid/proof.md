# A convergent certified discretization of the positive transfer

Use the explicit finite-range path operator K of
[the finite-range transfer theorem](../finite-range-transfer/proof.md).
For fixed T>0 and real nonnegative rates its memory width is
S, its spectral radius is the true capped extinction root r_T,
and \(B_*=K^S\) is a positive compact integral operator for
\(S\ge1\). (When S=0 the root is known exactly.)
For each fixed parameter choice we give a constructive sequence
of finite positive-matrix enclosures for \(r_T^S\), hence for
\(r_T\); no certified infinite-volume spectral-gap constant
is needed. The small audit solves two concrete one-sided cases.

## 1. Positivity makes cell bounds spectral bounds

Choose the reference path count scale large enough that local
density weights are bounded between zero and one. Indeed the
holding factor is at most one, and for an odd path the number
of births is \((m-1)/2\); taking the reference count scale
at least \(T\max(1,\sqrt L)\) suffices. Therefore the
kernel of \(B_*\), a product of S weights, is also at most one.

Partition a one-site odd path first by flip count up to M,
then by the bins containing its ordered times, with a single
additional tail cell for flip count above M. Use the
product partition on the S-path state space. For each
rectangle \(C_i\times C_j\), choose constants
\(\mathcal B^-_{ij}\le \operatorname{ess\,inf}_{C_i\times C_j}
B_*(x,y)\) and \(\mathcal B^+_{ij}\ge \operatorname{ess\,sup}_{C_i\times C_j}
B_*(x,y)\), all in [0,1]. On any rectangle involving a tail
coordinate the simple bounds 0 and 1 suffice. The step
kernel operators satisfy \(0\le B_-\le B_*\le B_+\) in the
positive lattice order. Iterating yields ordered positive
powers, hence monotonicity of spectral radii by the spectral
radius formula and norm monotonicity on \(L^2\).
Their nonzero spectral values are those of the finite
matrices \((\mathcal B^\pm_{ij}\mu^S(C_j))_{ij}\),
since their ranges consist of functions constant on cells.
Consequently their Perron radii bracket \(r_T^S\).

These brackets can be chosen to converge. For a tuple with
fixed finite counts and no coincident flip times, sufficiently
fine bins fix all relative comparisons between relevant events,
so the birth multipliers are exact and the holding integrals
have oscillation tending to zero. The measure of coincident
times is zero. For any refining sequence with M increasing and
bins shrinking, dominated convergence for the bounded
kernels gives Hilbert–Schmidt convergence to \(B_*\) for
both sides. Upper semicontinuity of the spectral radius gives
\(\limsup\rho(B_+)\le\rho(B_*)\). The isolated nonzero
Perron eigenvalue of the compact limit persists under
operator-norm perturbation (use its Riesz projection), so
\(\liminf\rho(B_-)\ge\rho(B_*)\). Taking S-th roots proves
the claimed convergence. No rate in the mesh or in T is
claimed by this argument.

There are direct computable interval bounds. For a flip
count m in uniform bins of size h, with \(m_j\) flips in bin j,
the cell measure is exactly
\(\mathrm{scale}^m h^m/\prod_j m_j!\). For an arrow rate
in a birth product, the state of a source at the middle
site's birth is known when that time is strictly separated
from all source flip bins; otherwise bracket it by its
possible values. Holding integrals use lengths of intersections
of occupied and vacant intervals, which are bounded using
the time endpoint intervals and min/max. Use rational
bounds on each exponential. A tail mass may likewise
be enclosed by the positive exponential series for
the sum of the corresponding count weights.

## 2. A fully rational two-parameter example

Take the one-sided nearest-neighbor case (a,b)=(1,0), so S=1
and the operator uses only the left path as input. At
\(T=1/4\) and \(T=1/2\) set the reference scale to T.
Use 64 time bins for one flip and eight bins for three flips,
giving 184 non-tail cells. Add a collapsed tail after three
flips; its mass is at most
\[
      \frac{T^5/5!}{1-T^2/42}
\]
because the successive odd-tail ratios are at most \(T^2/42\).
In the lower matrix discard this cell. In the upper
matrix use the upper estimate for its measure, and bound
every kernel involving it by 1. This still upper bounds
the operator's upper step-matrix radius: replacing a column
measure by a dominating number preserves matrix positivity
order.

For a pair of one-flip paths the holding integral at a=1
is the larger of their flip times, used exactly up to the cell
endpoint bracket. For other cells (2) of
[the path-space proof](../finite-time-transfer/proof.md)
is bounded by the occupancy interval intersections and
possible birth states described above. All exponential
arguments lie in \([0,1]\). The alternating Taylor partial
sums through terms 19 and 20 give rational lower and upper
values of \(e^{-x}\); the audit rounds these products outwards
when forming the positive matrices.

For any positive vector v and nonnegative matrix M,
\(\min_i (Mv)_i/v_i\le \rho(M)\le \max_i (Mv)_i/v_i\)
by comparison of powers. The code may use rounded integer
power iterations to pick v, but computes the final Collatz
inequalities exactly. Rounding that vector is therefore
not a spectral error assumption. The resulting rounded
outward brackets are
\[
 \begin{array}{c|cc}
   T & \text{lower} & \text{upper}\\\hline
   1/4 &0.212726&0.214008\\
   1/2 &0.366491&0.373787 .
 \end{array}
\]
These enclose genuine infinite-line, fixed-time roots by the
path transfer theorem, not the finite-step approximation of
an evolution or the eventual extinction root.
