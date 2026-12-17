# Gap-asymptotics of the first high-rate coefficient

Use the two-run positive gap coefficients \(H_{a,b,g}(p)\) of
[the sharp-onset theorem](../sharp-gap-onset/proof.md) for the
abstract nearest-neighbor line, with directional weight p∈[0,1].
We hold the run lengths a,b≥1 fixed and vary the discrete gap
index g in these coefficients. This is a second limit taken
*after* the individual fixed-gap high-rate coefficient has
been extracted; no uniform error passage back to the underlying
fixed-rate probabilities is made.

Let \(C(x)\) be the Catalan generating function and put
\(u=xC(x), v=yC(y)\). For \(0<x,y<1/4\) define
\[
 \phi_p(x,y)=\frac{p/x+(1-p)/y}{2-u-v}.
\tag{1}
\]
We prove that for 0<p<1
\[
 H_{a,b,g}(p)\sim C_{a,b,p}\,\gamma(p)^g g^{-3},
 \qquad \gamma(p)=\min_{x,y\in(0,1/4)}\phi_p(x,y),
 \qquad 0<C_{a,b,p}<\infty.
\tag{2}
\]
At p=1/2, \(\gamma=27/8\). At either one-sided endpoint the
growth base is \(3\sqrt3/2\) for every a,b, and for a=b=1
there is instead an explicit \(g^{-3/2}\) prefactor.

## 1. A macro step with independent downward and upward pieces

For positive indices a,b, let \(\mathcal L_1,\mathcal L_2\)
be the two downward convolutions in (4) of the sharp-onset
proof, with coefficients \(C_{i-1}\) for a downward displacement
i≥1 in the chosen coordinate. Coefficients vanish when the walk
reaches a coordinate zero or less. Let \(\mathcal U_1,\mathcal U_2\)
be unit upward shifts. The recursion there says
\[
 H_g=\big(2-\mathcal L_1-\mathcal L_2\big)^{-1}
                   [p\mathcal U_1+(1-p)\mathcal U_2]H_{g-1},\quad g\ge2 .
\]
The inverse expands into a nonnegative sum
\(\sum_{k\ge0}(\mathcal L_1+\mathcal L_2)^k/2^{k+1}\);
from a fixed index in this expression the downward sequence
is cut off when a coordinate would leave the positive quadrant.
A macro step is thus a sequence of downward moves (possibly
none) followed by one unit upward move. Its weight is
\(2^{-k-1}\prod_j C_{i_j-1}\) times p or 1−p for the upward axis.

Tilt each free macro step of net displacement Δ by
\(x^{-\Delta_1}y^{-\Delta_2}\) and divide by \(\phi_p\).
The total free weight is (1), because the tilted one-move
downward weight is u or v and the upward total is
\(p/x+(1-p)/y\). The resulting down displacement D (positive
coordinate convention, possibly zero) and up displacement U
are **independent**, since the unnormalized tilted weight
factorizes between the downward sequence and the final choice.
The down count is geometric with ratio (u+v)/2; its conditional
step-size law has an exponential moment since x,y<1/4.
The net macro \(U-D\) also has an exponential moment.

In the original word of macros, each downward sequence is
coordinatewise monotone. Staying positive through that
sequence is exactly staying positive at its last point
immediately **before** the final upward move. If the macros
are indexed 1,…,m, write \(c=(a,b)-D_1\) for the first
pre-up point. From successive pre-up points the increments
are \(U_i-D_{i+1}\), which are iid of the *free net-macro law*
by the within-macro independence and independence across
macros. They are independent of the initial \(D_1\) and the
final \(U_m\). Consequently for m=g−1≥1, if \(K_n(c,d)\)
is the net-macro walk transition kernel killed on leaving
the strictly positive quadrant at integer observation times,
\[
H_{a,b,g} =
 x^{-a}y^{-b}\phi_p^m
 \sum_{c>0}\Pr((a,b)-D_1=c)
 \sum_{d>0}K_{m-1}(c,d)\,
 \mathbb E[x^{d_1+U_1}y^{d_2+U_2}H_1(d+U)].
\tag{3}
\]
In the expectation \(U_1,U_2\) denote the **two coordinates**
of an independent final up vector U, not macro-step indices.
This pre-up identity is exact, including killing on a
downward move even if its following up move would have
restored positivity. The initial c sum has finite support
and includes c=(a,b) with positive probability.

The last weight of d is positive and decays exponentially
in both coordinates. Indeed \(H_1\) has a convergent generating
function at any slightly larger \(x',y'<1/4\): its positive
source in the recurrence is bounded by \(C_{a+b+1}\), and the
downward resolvent at \(x',y'\) has finite sum \(1/(2-u'-v')\).
Consequently its coefficients times \(x^{d_1}y^{d_2}\) decay
at least geometrically. This also proves the simple upper
bound \(H_{a,b,g}\le C_{a,b,x,y}\phi_p^g\) for any such x,y,
valid at the one-sided endpoints as well.

## 2. Centering and removing covariance

For 0<p<1 the infimum is attained at an interior point:
the function tends to infinity when either x or y tends
to zero; at a side with x=1/4 or y=1/4 its one-sided
derivative toward increasing that coordinate is positive
and divergent (the derivative of \(xC(x)\) diverges).
The other coordinate is positive on this compactness check,
and the denominator is bounded below by one up to the
two outer sides. In logarithmic coordinates \(\log\phi_p\)
is strictly convex: it is the logarithm of a positive
Laurent-weight moment sum for the free macros, whose
increment support contains zero and both signs of each
unit coordinate step. This also gives uniqueness of the
interior minimum.

At that point the tilted walk is centered, by differentiating
the log moment weight in each log coordinate. Write
\(q_1=(p/x)/(p/x+(1-p)/y)\), \(q_2=1-q_1\), and \(D_0=2-u-v\).
The stationary equations are \(x u'(x)/D_0=q_1\) and
\(y v'(y)/D_0=q_2\). The off-diagonal logarithmic Hessian
(and tilted net covariance) is
\[
-q_1q_2+\frac{x u'(x)y v'(y)}{D_0^2}=0 .
\]
Both variances are strictly positive by support of both
signs of each unit move. Therefore when the centered
increment is normalized to identity covariance by positive
diagonal coordinate scales, the cone remains a right
quadrant. The Brownian Dirichlet harmonic function there
is proportional to \(z_1 z_2\), of degree two.

## 3. The two-sided \(g^{-3}\) prefactor

For the coordinate-scaled walk on its nondegenerate
two-dimensional lattice, the support contains 0 and
\(\pm e_1,\pm e_2\) before scaling. Thus it is strongly
aperiodic and both the walk and its reverse can reach
arbitrarily deep interior points from each positive start.
It has exponential moments. The right quadrant is convex,
and its Brownian harmonic polynomial extends harmonically
to a larger angular domain. These verify the geometric,
moment and lattice hypotheses of
[Denisov–Wachtel (2015), Theorem 6](https://arxiv.org/pdf/1110.1254#page=9).
For fixed positive lattice c,d its kernel has a positive
limit after multiplication by \(n^{2+2/2}=n^3\), with
factors given by the two positive killed-walk harmonic
functions.

For the terminal summation in (3) use the uniform survival
bound in
[Denisov–Wachtel, Random walks in cones revisited, Theorem 3(a)](https://arxiv.org/pdf/2112.10244#page=4).
The right quadrant is Lipschitz and star-like and its
\(z_1 z_2\) is comparable to \(|z|\,\operatorname{dist}(z,\partial K)\);
the normalization and moment assumptions have just been
checked, also for the reversed walk. Thus survival from
any d is bounded by \(C(1+|d|)^2/n\) in either direction.
Split a killed transition into three portions of comparable
length. The middle unconstrained transition has maximum
point probability \(O(n^{-1})\) by the ordinary aperiodic
two-dimensional lattice local limit theorem. In the first
and last portions use survival from c and survival from d
in the reversed walk (reverse the last path). Summing over
the intermediate states yields \(K_n(c,d)\le
C_c(1+|d|)^2 n^{-3}\). This bound is summable against the
exponentially decaying terminal weight in (3).
Dominated convergence proves (2), with a finite and strictly
positive constant because the initial and final weights
and local-limit harmonic factors are positive on reachable
states. An explicit value of that constant is not claimed.

## 4. Direction dependence and one-sided cubic formula

The infimum of (1), allowing also p=0,1, is concave in p
as an infimum of affine functions of p, and is symmetric
under p↔1−p. At p=1/2 the unique minimizer has x=y.
Writing \(x=u(1-u)\) gives maximization of
\(2u(1-u)^2\) for 0<u<1/2, with maximum at u=1/3.
Thus x=y=2/9 and \(\gamma(1/2)=27/8\).
For p<1/2 interior, the minimizing x is strictly smaller
than y: swapping them would improve if x>y, and x=y is
excluded by the unequal coordinate log derivatives.
The affine function in p from that minimizer has positive
slope \((1/x-1/y)/(2-u-v)\). For \(p_0<p_1<1/2\)
evaluating at the minimizer for p_1 therefore gives
\(\gamma(p_0)<\gamma(p_1)\); symmetry and continuity give
strict decline in |p−1/2| including the endpoints
(the upper limit at an endpoint follows by testing its
approximate minimizers). At p=0 the infimum sends x to
zero and maximizes \(y(2-yC(y))\), giving \(2/(3\sqrt3)\)
for the denominator and \(3\sqrt3/2\) for the base.

For the one-sided p=0 case with a=1, set
\(h_g(y)=\sum_{b\ge1} H_{1,b,g}(0)y^b\).
The gap recursion reduces to
\[
 (2-yC(y))h_g(y)=h_{g-1}(y)/y-H_{1,1,g-1}(0),\quad g\ge2.
\]
For g=1 its left side is
\(\operatorname{shift}_2(C)-2-\operatorname{shift}_1(C)+1\),
where the shifts delete the initial terms and divide by
the indicated power of y. Let \(Y(z)\) solve the formal
implicit equation \(Y(2-Y C(Y))=z,\ Y(0)=0\), whose derivative
in Y at zero is two. Sum the recurrence against \(z^{g-1}\);
on substituting \(y=Y(z)\) the kernel vanishes and gives
\[
 \sum_{g\ge1} H_{1,1,g}(0) z^{g-1}
 =h_1(Y(z))/Y(z)
 =\frac{1+w+w^2}{w^4(1+w)},\quad
 w-w^3=z,\quad w(0)=1.
\tag{4}
\]
For the last reduction use \(C(Y)=1/w\), \(Y=w(1-w)\).
Its positive critical value is \(z_*=2/(3\sqrt3)\), attained
at \(w_*=1/\sqrt3\). The other real discriminant value −z_*
does not make this branch singular: at that value its root
is \(2/\sqrt3\), not the pair of coincident negative roots.
The rational outer function has possible w-poles only at
0 and −1, both over z=0 on different branches. Thus on the
dominant circle the only singularity of (4) is the positive
square-root one. Writing \(F(w)=(1+w+w^2)/(w^4(1+w))\),
we have \(F'<0\) there and
\(w-w_*=(\sqrt2/3)\sqrt{1-z/z_*}+O(1-z/z_*)\).
The square-root transfer rule
([Flajolet–Sedgewick, Chapter VI](https://ac.cs.princeton.edu/home/))
gives a positive prefactor times \(z_*^{-(g-1)}(g-1)^{-3/2}\).
For arbitrary fixed a,b the same **exponential base** follows:
one macro with p=0 can first descend to (1,1) with positive
weight and then ascend to (1,2), and
\(H_{1,2,g-1}=2H_{1,1,g}\) by the gap recursion. Combine its
lower bound with the general upper bound at x approaching
zero. Reflection covers p=1. No arbitrary-length one-sided
prefactor or fixed-rate covariance asymptotic is asserted.
