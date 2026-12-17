# Spatial fluctuations of the paths conditioned on capped extinction

Consider the abstract finite-range line process with unit recoveries,
fixed finite \(T>0\), and a nonzero directed jump kernel.
Initially occupy exactly the interval I of length n. Let \(E_n\)
be extinction everywhere by T and \(N_n\) the number of
effective births into I through T (a zero-to-one transition,
not a clock that arrives at an already occupied site).
No spatial quotient or artificial boundary is imposed on either
event. Let \(K_z\) be the fixed-time path transfer of
[the finite-range theorem](../finite-range-transfer/proof.md),
with each local central weight multiplied by \(\exp(z\,b(y))\),
where \(b(y)\) is the number of births in the site's odd path.
Write \(\rho(z)>0\) for its leading eigenvalue for real z, and
\[
                       \Lambda(z)=\log\rho(z)-\log\rho(0).
\tag{1}
\]
Then
\[
 \lim_{n\to\infty}\frac1n\log\mathbb E[e^{zN_n}\mid E_n]
                         =\Lambda(z)\quad(z\in\mathbb R).
\tag{2}
\]
The function is real analytic and strictly convex, with
\(\Lambda''(z)>0\) for every real z. In particular
\[
 \frac{N_n-n\Lambda'(0)}{\sqrt n}\ \bigg|\ E_n
                   \ \Longrightarrow\ N(0,\Lambda''(0)).
\tag{3}
\]
The frequency \(N_n/n\) under \(E_n\) obeys the full large
deviation principle with good rate
\(I(x)=\sup_{z\in\mathbb R}(zx-\Lambda(z))\).
These are spatial limits at each fixed time cap, not uniform
statements in T.

## 1. A locally analytic positive tilt

The birth-count tilt only enlarges the required local reference
path scale by a bounded factor on any complex neighborhood of
a real z: \(b(y)\le m(y)/2\) for the number of path flips.
Hence the tilted path weight is uniformly bounded as in the
preceding theorem. For real z it is strictly positive wherever
the original weight is positive. The same one-flip bridges
therefore give a positive compact power of \(K_z\), a simple
positive Perron eigenvalue, and a spectral gap. The analytic
projection argument applies locally around every real z,
so \(\log\rho(z)\) extends holomorphically near each real z.
The reference measure may be chosen differently between such
neighborhoods; the rate is identified by the same physical
finite path integrals, so these definitions agree.

Let \(E_{n,M}\) and \(N_{n,M}\) be the analogous variables
in a segment padded by M initially empty sites per side,
with the births still counted only in I. Apply the tilt on
all n central weights, including the central weights in the
boundary functions, but not on the initially empty padding.
Then \(\mathbb E[e^{zN_{n,M}}1_{E_{n,M}}]\) is exactly the
boundary pair applied to \(K_z^{n-S}\), where S is the memory
width. For fixed M and any real \(z_0\), a common complex
neighborhood and its isolated eigenprojection give
\[
 \mathbb E[e^{zN_{n,M}}1_{E_{n,M}}]
        =\rho(z)^n\big(c_M(z)+O_M(\theta^n)\big),
 \qquad c_M(z_0)>0,\quad 0<\theta<1 .
\tag{4}
\]
The error is locally uniform and \(c_M\) analytic. One may
shrink the neighborhood so the residual spectral radius
remains less than \(\theta |\rho(z)|\), and bound its
powers by a common contour. The boundary functions are
nonnegative at real z and positive on one-flip central
paths with zero paths in padding, so the spectral overlap
is positive.

## 2. Pass the tilted spatial rate to the real unrestricted process

For each real fixed z, allow padding to grow. The upper
boundary norms in (4) before taking the projection are at
most a constant times \(D_z^M\), by their path integral.
For a lower bound take all padding paths identically vacant,
an allowed atom of the even-path reference measure. The
extra factor from incoming hazards at these vacant sites
is at least \(e^{-JT}\), because arrivals from central
sites to padding have total rate at most \(J\).
The tilt of central weights is the same as for the
un-padded restricted process. Thus, for some positive
constants depending on z and the fixed parameters,
\[
 c_z\rho(z)^n \ \le\
 \mathbb E[e^{zN_{n,M}}1_{E_{n,M}}]
 \ \le\ C_z D_z^{2M}\rho(z)^n
\tag{5}
\]
for sufficiently large n and all M. The upper bound uses
the fixed operator power estimate at real z, which does
not depend on boundary size. The lower bound uses (4)
at M=0 and the zero-padding component only.

Couple true and padded paths using the same clocks. If
neither exterior can be reached by time T, they agree.
As in the finite-range theorem, disagreement implies an
increasing clock event \(B_M\) of probability at most
\(\epsilon_M=J L^{k-1}T^k/k!\), where
\(k=\lfloor M/D\rfloor+1\) and D is the maximum jump
length. Both birth counts are at most \(N^*\), the total
number of arrow clocks with target in I through T
including ineffective ones. \(N^*\) is Poisson of mean
\(nLT\). No independence between \(N^*\) and \(B_M\)
is assumed. By Cauchy–Schwarz,
\[
 \left|\mathbb E[e^{zN_n}1_{E_n}]
   - \mathbb E[e^{zN_{n,M}}1_{E_{n,M}}]\right|
 \le 2\,e^{nLT(e^{2|z|}-1)/2}\,\epsilon_M^{1/2}.
\tag{6}
\]
Take \(M=\lfloor c n/\log(n+1)\rfloor\).
Then \(M=o(n)\) and \(\log\epsilon_M=-c n/D+o(n)\)
by the factorial estimate. Choose the constant c
large enough for this fixed z that (6) is \(o(\rho(z)^n)\).
The upper boundary term \(D_z^{2M}\) in (5) costs only
\(e^{o(n)}\). This proves the numerator spatial exponential
rate \(\rho(z)\) for the unrestricted paths. Divide
by \(a_n(T)\), which has root \(\rho(0)\), to obtain (2).
Since \(\Lambda\) is finite and differentiable everywhere
on the real axis, the
[Gärtner–Ellis theorem](https://doi.org/10.1214/aop/1176993370)
gives the stated full large deviation principle.

## 3. Positive variance from isolated sites

Fix real tilt \(z_0\) and take the restricted segment
(\(M=0\)). The probability law obtained by tilting its
conditioned path distribution by \(e^{z_0 N_{n,0}}\)
has precisely the positive path factors used in \(K_{z_0}\).
Pick internal test sites spaced \(2D+1\) apart. Conditional
on the paths at all other sites, the selected paths are
independent: a local factor depends on paths within D of
its center and so cannot contain two selected sites. The
conditional law of a selected site involves only its
central weight and factors centered at sites at distance
at most D.

There is a bulk event of probability bounded below away
from zero on which all the paths at distances 1 through
\(2D\) from a selected site are one-flip paths that remain
occupied until after a fixed late time, say 7/8.
To prove the uniform bound away from the boundary, one may
require the selected site's path also to be a late one-flip
path. In the path integral this restricts a fixed finite
block of paths to a positive-measure set. The associated
insertion operator is bounded, nonnegative, and positive
on that one-flip block. The positive left/right Perron
eigenfunctions from the bridge proof give strictly positive
overlap with the insertion. Taking the spectral projection
on both sides of the fixed block shows that its probability
converges to a positive constant when its distances from
both boundaries grow, and is uniformly bounded below when
those distances exceed a fixed threshold. More explicitly
the insertion may be chosen as an integral product of
at least \(2S\) local weights with indicators on the
\(4D+1\) paths or a larger fixed surrounding block; on
all one-flip late input, intermediate and output tuples the
kernel is positive. Norm convergence of the powers divided
by their Perron eigenvalue on its left and right yields the
claimed positive overlap and uniformity.

Now impose just the neighboring-path condition (not the
selected path condition). It guarantees that an incoming
neighbor with positive rate is occupied during any proposed
rebirth of the selected site in \((1/3,1/2)\).
All the factors centered elsewhere that involve the selected
path are centered on one-flip paths and so have no birth
multipliers. Their density factors are bounded below uniformly
by the holding-rate bound and the fixed one-flip count
weight. Thus the selected conditional law assigns probabilities
bounded below to both a one-flip path in a fixed interval
and a three-flip path with first death in \((1/8,1/4)\),
birth in \((1/3,1/2)\), and last death in \((3/4,7/8)\).
The lower bounds follow by integrating on those positive-measure
time sets and bounding its conditional normalizing integral
above by a power of the global local-weight bound; the
chosen rebirth has a fixed positive rate. Constants may
depend on T, the rates and the tilt \(z_0\), but not on n
or the other conditioned paths under the neighboring event.

The selected site's conditional birth-count variance is
then bounded below by a positive constant on that neighboring
event (use two independent copies taking counts zero and one).
Taking expectation and summing conditional variances over
the independent spaced sites gives
\(\operatorname{Var}_{z_0}(N_{n,0})\ge c_{z_0}n\)
for all sufficiently large n. Differentiating the logarithm
of (4), justified by its uniform complex error, gives
\(\operatorname{Var}_{z_0}(N_{n,0}) =
   n(\log\rho)''(z_0)+O(1)\).
Hence \(\Lambda''(z_0)>0\). This argument works for one-sided
kernels and support gcd greater than one because it only
uses a positive allowed incoming jump and the active-memory
bridge proof.

For each fixed M, insert \(z=it/\sqrt n\) in (4), divide by
its z=0 value and center by \(n\Lambda'(0)\).
The analytic expansion gives pointwise convergence of the
characteristic functions to
\(\exp(-t^2\Lambda''(0)/2)\); the boundary factor tends to one.
For unrestricted paths use instead the *relative probability*
comparison with fixed M:
\(E_n\subseteq E_{n,M}\) under the coupling and
\(\Pr(B_M\cap E_{n,M})\le\epsilon_M\Pr(E_{n,M})\)
by Harris association, as in the transfer proof.
On \(B_M^c\) the counts and conditioning events agree.
Thus the total variation distance of the two conditional
count laws is \(O(\epsilon_M/(1-\epsilon_M))\) uniformly
in n (for \(\epsilon_M<1\)). First take n to infinity for
fixed M, then let M increase. This proves (3) centered at
the spectral mean. No convergence of arbitrary unbounded
conditional moments through this fixed-M comparison is
needed.

## 4. The zero-birth endpoint in the nearest-neighbor model

For nearest-neighbor rates a,b let L=a+b.
As \(z\) decreases to minus infinity the tilted kernel
removes every path having a birth. On the half-line
\(z\le0\) use a common reference scale: local weights for
paths with at least one birth are bounded in sup norm by a
constant times \(e^z\). Hence the limiting operator convergence holds in norm.
There is no larger spectral value in discarded path
coordinates: in the two-sided pair representation its
range consists of functions supported on a one-flip
second coordinate y, since the middle path is tested
at every transition. On this range, the next-state test
function evaluated at (y,z) contributes only when both
y,z are one-flip paths. Restriction to pairs of one-flip
paths followed by applying the operator factors the
range operator as a product, whose reverse product is
exactly the one-flip pair operator. The nonzero spectra
agree. In the one-sided single-path representation the
same restriction/extension argument has just one tested
coordinate. Thus its nonzero leading root is positive
and equals the one-flip transfer root. On the nearest-
neighbor line this is the compact scalar integral
operator on \([0,T]\) with kernel
\[
             \mathcal K_0(x,y)
              =\exp\big(-(x+y)/2-L|x-y|/2\big).
\tag{7}
\]
Indeed a first recovery at time x has density \(e^{-x}\); no
effective internal birth across consecutive recovery times x,y
requires the absence of the two directional clocks in the
applicable windows of total energy
\(a(x-y)_++b(y-x)_+
 = L|x-y|/2+(a-b)(x-y)/2\).
The signed part telescopes to endpoints; the factors of
\(e^{-x}\) split across edges. Boundary terms are uniformly
bounded positive factors for fixed T, and outbound suppression
has the same property. Thus the root is the positive
Perron radius \(q_T\) of (7). Norm convergence and persistence
of this nonzero spectral value give
\(\lim_{z\to-\infty}\rho(z)=q_T\).
Since \(\Lambda\) is nondecreasing,
\[
                           I(0)=\log(r_T/q_T).
\]
This identifies the zero-birth cost at the fixed cap, not the
whole rate function in closed form.
