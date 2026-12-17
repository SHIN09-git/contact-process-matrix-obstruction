# Analytic high-rate response on the microscopic cap

Let \(a=Lp,b=L(1-p)\) in the abstract nearest-neighbor line, put
\(\epsilon=1/L,\ \eta=p-\tfrac12,\ T=c\epsilon\), and write
\(\Phi(c,\epsilon,\eta)=\log(r_T/T)\).
For fixed \(c>0\), the lowest-order microscopic limit was
[identified previously](../high-rate-time-crossover/proof.md).
We show moreover
\[
 \begin{split}
 \Phi(c,\epsilon,0)&=\log\rho_c+\epsilon F_1(c)+O_c(\epsilon^2),\\
 \Phi(c,\epsilon,\eta)-\Phi(c,\epsilon,0)
       &=\epsilon^2\eta^2\{D(c)+O_c(\epsilon)\},
 \end{split}
\tag{1}
\]
uniformly for real \(|\eta|\le1/2\), with analytic \(F_1,D\).
Here \(\rho_c\) is the top eigenvalue of \(G_c(x,y)=e^{-c|x-y|/2}\)
on \(L^2([0,1])\). At small c,
\[
      F_1(c)=-c/2+c^2/12+O(c^3),\qquad
      D(c)=c^8/170270100+O(c^9).
\tag{2}
\]
The proof below also gives an integral for \(F_1(c)\)
for every c. In particular, for each sufficiently small
fixed \(c>0\) the true microscopic root is strictly increasing
in \(|\eta|\) for all \(|\eta|\le1/2\) at large L.
The theorem gives no sign for \(D(c)\) at arbitrary c,
and no eventual extinction-rate ordering.

## 1. Remove the boundary-only directional holding term

For neighboring binary paths x,y, define
\(d(x,y)=\int_0^1 |x(s)-y(s)|ds\) and
\(O(x)=\int_0^1 x(s)ds\).
In the normalized path integral (divide the extinction
probability by \(T^n\)) the total internal holding energy
on the edge from x to y has the decomposition
\[
 c\int [p x(1-y)+(1-p)y(1-x)]\,ds
          =c\,d(x,y)/2+c\eta(O(x)-O(y)).
\tag{3}
\]
The signed term telescopes to the endpoint paths. It
may be dropped in forming the pressure, since its factor
is bounded above and below by positive constants independent
of n for fixed real parameters. We therefore use the equivalent
bulk integral whose internal edge factors are
\(\exp[-c\,d(x,y)/2]\), with no signed endpoint factor.
At a middle path y with k births the remaining normalized
local factor, separate from these edge factors, is
\[
 \exp[-\epsilon c O(y)]\,(\epsilon c^2)^k
 \prod_{s\ {\rm birth\ of}\ y}
 \left[\tfrac12(x(s-)+z(s-))+\eta(x(s-)-z(s-))\right],
\tag{4}
\]
where x,z are its two neighbors. Missing neighbors at a boundary
are zero in the birth product. The count reference measure has
scale one. Formula (4) follows from \(2k+1\) total flips,
each contributing \(T=c\epsilon\), and the L-rate at each
of the k births. No arrow approximation is made.

Split each symmetric edge factor equally between its endpoints
in the pair-transfer weight (use bounded positive endpoint
compensation at the boundaries). This operator is analytic in
\((c,\epsilon,\eta)\) in a complex neighborhood of every real
\(c\ge0,\epsilon=0,|\eta|\le1/2\). Indeed the path weights are
uniformly bounded from the geometric factor in k when
\(|\epsilon|c^2\) times the bound on birth multipliers is small,
and all remaining exponentials involve integrals of size at
most one. Use the compact-square argument and the reduction to
one-flip pairs at \(\epsilon=0\) from the preceding proof.
The simple positive top eigenvalue at that point is \(\rho_c\)
(including \(c=0\) when \(\rho_0=1\)).
It has an analytic continuation uniformly near the compact real
bias interval for each fixed c. The equivalent finite-volume
partition function has positive boundary overlap at \(\epsilon=0\)
and converges to its pressure locally uniformly with all Taylor
coefficients, by the isolated projection and residual spectral
gap. At positive \(\epsilon\) the bulk root equals the true root
by (3) and the fixed-time transfer theorem.

In the modified finite-volume integral, the only \(\eta\)
factors are birth multipliers in (4). A term of order \(m\) in
\(\epsilon\) cannot contain total birth number exceeding m;
its coefficient is therefore a polynomial of degree at most m
in \(\eta\). The same degree bound holds for its log after
normalizing by the constant term (independent of \(\eta\)).
Pass to the pressure Taylor coefficient, using local uniform
analytic convergence: a limit of polynomials of bounded degree
has that same degree bound. Spatial reflection makes it even
in \(\eta\). Consequently the order-one coefficient is independent
of bias, while the order-two difference from symmetry is
\(\eta^2D(c)\). This proves the form (1); by even analyticity and
Cauchy estimates, the difference of the remainders and the
\(\eta\)-derivative of that difference are respectively
\(O_c(\epsilon^3\eta^2)\) and \(O_c(\epsilon^3|\eta|)\)
uniformly in the given real interval. The latter follows
because an even analytic remainder has derivative zero at
zero and bounded second derivative on the compact interval.

## 2. The first-order defect integral

Let \(v_c\) be the positive \(L^2\)-normalized eigenfunction
of \(G_c\). For a single flip at u write \(s_u\) for the path
occupied until u. Let \(y_{\alpha,\beta,\gamma}\) be the
three-flip path with death at \(\alpha\), birth at \(\beta\),
and death at \(\gamma\). Define
\[
 \begin{split}
 A_c(y)&=\int_0^1 v_c(u)\exp[-c\,d(s_u,y)/2]\,du,\\
 B_c(y,\beta)&=\int_{\beta}^1 v_c(u)\exp[-c\,d(s_u,y)/2]\,du .
 \end{split}
\]
Then the complete first correction in (1) is
\[
 F_1(c)=-\frac c2+
   \frac{c^2}{\rho_c^2}
   \int_{0<\alpha<\beta<\gamma<1}
          A_c(y_{\alpha,\beta,\gamma})
          B_c(y_{\alpha,\beta,\gamma},\beta)
        \,d\alpha\,d\beta\,d\gamma .
\tag{5}
\]
To see this, differentiate the modified partition at
\(\epsilon=0\). In the all-single-flip sector the holding
insertion is \(-c O(s_u)=-cu\) at one site. The bulk
single-flip distribution is \(v_c(u)^2du\);
reflection \(u\mapsto1-u\) leaves the kernel invariant and
makes its mean \(1/2\). In the remaining first-order term
there is exactly one site with one birth; it has the
three specified flips and factor \(c^2\) times the
linear birth multiplier. Both internal bonds incident
to the site are replaced by its bonds to the left and
right single-flip neighbors. Access to these two
neighbors from the rest of the segment projects onto
\(v_c\) on each side, dividing by \(\rho_c^2\) for the
two replaced bonds. Integrating the left neighbor with
\(1_{\{u>\beta\}}\) yields B, and integrating the other
without a condition yields A. The right choice gives
the same integral by symmetry, so the coefficients
\(p,1-p\) sum to one. Boundary insertions vanish after
division by n: there are only finitely many close to
each end for a fixed separation, and the interior
approximation from the spectral gap is uniform beyond
that separation. The analytic convergence described
above justifies passing the first pressure derivative
from the finite log partition. This proves (5).

At \(c=0\) the scalar kernel is the constant-one kernel,
\(\rho_0=1\), \(v_0=1\). The integrand reduces to
\(1-\beta\). Its integral over ordered triples is
\(1/12\), either by integrating or by reflecting the
middle order statistic. Analyticity gives the first
formula of (2).

## 3. Match the first directional response near c=0

For each fixed real \(\epsilon>0\), the
[exact degree-eight computation](../capped-time-polymer/proof.md)
for the true short-time pressure at total rate \(L=1/\epsilon\)
says all directional coefficients in T through degree seven
vanish. Relative to symmetry the coefficient at \(T^8\)
is \(L^6\eta^2/170270100\).
Substitute \(T=c\epsilon\). Hence the directional coefficients
in c through degree seven vanish and that at degree eight is
precisely \(\epsilon^2\eta^2/170270100\).
At \(c=\epsilon=0\) the modified transfer is jointly analytic
with a simple positive top eigenvalue. So the same identities
hold analytically in \(\epsilon\) around zero, by verifying
them on a positive sequence of \(\epsilon\) tending to zero
(or the identity theorem). Take the coefficient of
\(\epsilon^2\eta^2\) to obtain the second formula of (2).
The uniform \(\eta\)-derivative bound following (4) then says
the derivative of the directional difference for \(\eta>0\)
is \(2\eta\epsilon^2D(c)+O_c(\eta\epsilon^3)\).
It is strictly positive for small fixed c and small enough
positive \(\epsilon\), uniformly over the bias interval.
No interchange of an infinite time cap and a spatial limit
has been made.
