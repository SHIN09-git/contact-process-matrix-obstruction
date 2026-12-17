# Path-space transfer and the true finite-time prefactor

Use the abstract nearest-neighbor line process with unit recovery,
right rate a≥0, left rate b≥0, and \(L=a+b\).
Let \(a_n(T)\) be extinction by time T from a full n-site
interval in the unrestricted process. As before
\(r_T=\lim_n a_n(T)^{1/n}\) and \(r=\sup_T r_T\).
For every fixed \(T>0\) and rates we prove that there are
\(C_T>0\), \(0<\theta_T<1\) (both may depend on the rates) with
\[
           a_n(T)=r_T^n\big(C_T+O(\theta_T^n)\big).
\tag{1}
\]
Moreover \(r_T\) is locally jointly real analytic in (T,a,b),
including a real analytic extension around either one-sided
boundary. No uniformity as \(T\to\infty\), no finite-state
exact realization, and no critical-parameter claim is intended.

## 1. The path integral on a finite segment

Rescale time to \([0,1]\). Let \(\Omega_o\) consist of binary
site paths starting at 1, ending at 0, and having m flips at
strictly ordered times in \((0,1)\), for odd \(m\ge1\).
For a site starting at 0 as well as ending at 0 use the
corresponding set \(\Omega_e\) with even \(m\ge0\).
The zero-flip path in \(\Omega_e\) is denoted 0. Use a finite
reference measure on each space whose restriction to m flips
is \(B^m\) times Lebesgue measure on the ordered simplex
(so the total masses are \(\sinh B\) and \(\cosh B\)).
Here B>0 is a reference constant, not a process parameter.

For neighboring paths x,z and middle path y let \(m(y)\)
be its number of flips and \(D(y)\) its 0-to-1 flip times.
Its local density with respect to the reference measure is
\[
 W(x,y,z)= (T/B)^{m(y)}
   \exp\left[-T\int_0^1
        \big(y(t)+(1-y(t))(a x(t)+b z(t))\big)\,dt\right]
   \prod_{t\in D(y)}(a x(t-)+b z(t-)).
\tag{2}
\]
Use values immediately before a flip; global ties have measure
zero. To derive (2), take the finite-state Markov chain's
joint time density: every jump contributes its hazard and the
holding factor is the exponential of the negative integrated
total hazard. The hazard sum separates by site, death hazards
equal one, and only births contribute the last product.
Rescaling the times multiplies by \(T^{m(y)}\), and grouping
the global ordered times into ordered times per site partitions
the domain without adding a combinatorial factor. Hence the
integral of the product of (2) over the permitted site paths
is the actual extinction probability by T for that finite
segment. Missing neighbors of a restricted segment remain
identically zero as boundary paths.

On each bounded complex neighborhood of a given finite
(T,a,b) choose B large enough that
\[
 |T|\max(1,\sqrt{|a|+|b|})/B<1
\]
there. The number of births in an odd path is \((m-1)/2\)
and in an even one is \(m/2\), so (2) is then uniformly
bounded in all paths for that neighborhood. The exponential
factor has modulus at most a constant depending only on
the parameter neighborhood. The kernel is holomorphic in
the parameters pointwise; the uniform bound on a larger
neighborhood gives uniform Cauchy bounds on all derivatives
and operator-norm analyticity in the constructions below.

## 2. The positive power-compact operator

Use \(X=L^2(\Omega_o^2,\mu\otimes\mu)\), where \(\mu\) is
the odd-path reference measure. Define
\[
 (Kf)(x,y)=\int_{\Omega_o}W(x,y,z) f(y,z)\,d\mu(z).
\tag{3}
\]
It is bounded by Cauchy–Schwarz using the uniform bound
and finite reference mass. Its square is integral on the
pair space with bounded kernel
\(W(x,y,z)W(y,z,w)\), so \(K^2\) is Hilbert–Schmidt and
compact. For the n-site restricted segment, \(n\ge2\), set
\(\ell(x,y)=W(0,x,y)\), \(h(x,y)=W(x,y,0)\).
Then its extinction probability is exactly
\[
                   A_n(T)=\langle \ell,K^{n-2}h\rangle .
\tag{4}
\]
For real parameters this is the ordinary real integral;
for complex parameters regard the first factor as an
unconjugated linear integration functional. Formula (4)
is just (2) integrated over sites in order.

When a,b>0, \(K^4\) has strictly positive kernel almost
everywhere. From the input pair (x,y) to the output pair
(z,w) insert two one-flip bridge paths v,u between y,z,
giving factors
\[
        W(x,y,v)W(y,v,u)W(v,u,z)W(u,z,w).
\]
Take v to remain occupied through every birth time of y,
and u through every birth time of z. Such bridge flip
times form positive-measure subsets of \((0,1)\), since
each path has finitely many births strictly before 1.
The births of y are then supported by its right neighbor
with rate b and those of z by its left with rate a. The
bridges have no births. All four factors are therefore
strictly positive. The same product gives a uniform positive
lower bound on the kernel restricted to input and output
pairs of one-flip paths by integrating over one-flip bridges:
every factor then has no birth multiplier and its holding
factor is bounded below. This shows \(\rho(K^4)>0\) by
comparison with a nonzero positive rank-one operator.

Apply the compact positive-kernel Perron theorem to \(K^4\)
(the [strict Jentzsch case](https://ems.press/content/serial-article-files/38172#page=27)).
For clarity, positivity almost everywhere gives strictly
positive eigenfunctions on both sides once the existence
part of the compact positive theorem is applied at positive
spectral radius. For any peripheral eigenfunction, integrate
\(K^4|f|\ge |K^4 f|\) against the positive adjoint eigenfunction;
equality holds. Strict positivity of the kernel then forces
constant complex phase in the equality case of the triangle
inequality. The only peripheral eigenvalue is the positive
one. Two independent positive eigenfunctions would admit
a sign-changing linear combination, which is excluded by
the same argument; and an associated generalized eigenvector
would contradict pairing with the positive adjoint
eigenfunction. Hence the leading eigenvalue is algebraically
simple. Since K commutes with its fourth power, it acts on
that one-dimensional positive eigenspace by the positive
fourth root \(\rho>0\). Spectral mapping for \(K^4\), and
power compactness, show that this is the unique peripheral
eigenvalue of K, also simple, and the remainder has spectral
radius \(<\rho\).

At b=0, (2) is independent of z. Then \(K=QP\), where
\((Pf)(y)=\int f(y,z)\,d\mu(z)\) and
\((Qg)(x,y)=W(x,y,0)g(y)\).
The reversed product \(PQ\) is the one-path compact integral
operator with kernel \(W(x,y,0)\). If a>0 its square is
strictly positive: the intermediate one-flip path stays
occupied through all birth times of the output path. The
same positive-kernel argument applies. In the case a=b=0
the kernel depends on y alone, is zero for paths with births,
and has positive one-flip integral. The one-path operator
has rank one. Nonzero spectra and algebraic multiplicities of
\(QP\) and \(PQ\) agree: P,Q intertwine, and on generalized
eigenspaces at a nonzero eigenvalue their product is
invertible. Reflection covers a=0,b>0. Thus the simple
positive isolated eigenvalue with a gap exists in every case.
Although at b=0 some pair coordinates can be inaccessible,
the one-sided overlap in (4) is positive: the left integration
sees the nonnegative nonzero path eigenfunction on its
positive one-flip sector, and the right function integrates
to a nonnegative function positive on that sector. Equivalently
one may write the one-sided n-site probability directly as
the product of the one-path operator \(PQ\) with boundary
factor \(W(0,x,0)\) and terminal function 1, whose overlap
with the strictly positive eigenfunctions is nonzero.

Consequently the n-th root of \(A_n(T)\) is \(\rho\).
In the two-sided case both functions in (4) are nonnegative
and nonzero (e.g. both are positive on one-flip paths), so
their overlap with the leading projection is positive.
Bound (2) of the
[small-time supplement](../capped-time-polymer/proof.md)
specialized to nearest neighbors gives
\(e^{-LT}A_n(T)\le a_n(T)\le A_n(T)\), so \(\rho=r_T\).
Finally (3) is an analytic bounded-operator family near
each parameter triple by the uniform local control above.
A Riesz projection on a small circle about its isolated
simple eigenvalue gives the analytically continuing
eigenvalue (see [Kato, analytic perturbation](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/kato1.pdf)).
The gap persists locally, so this is still the positive
leading eigenvalue at nearby real nonnegative rates, also
when continuing locally across a one-sided boundary.
The assertion of extension does not interpret negative
rates as stochastic.

## 3. Exterior padding and exponential spatial accuracy

Keep M initially empty sites on each side of the full interval
and restrict the process to this padded segment. Let its
extinction by T probability be \(a_{n,M}(T)\), so \(M=0\)
is the earlier restricted interval. Its path integral uses
odd paths in the n central sites and even paths in the
padding, including the atom of zero flips. Integrating the
left and right padding gives boundary functions
\(\ell_M,h_M\) in (4) with the same central \(K\), because
the left padding interacts with the first central site only
and the first central factor can also see the second.
They are nonnegative; their norms are at most \(C D^M\)
for some \(C,D\) depending only on the fixed parameters:
use the uniform bound on each factor (2) and the finite
even measure for each additional site. The boundary overlap
is positive in the two-sided case by choosing all padding
paths zero and the boundary central paths one-flip, and at
one-sided parameters the same argument applies in the
one-path representation with integrated left/right boundary
functions. In fact at one-sided rates this positive overlap
also follows from \(a_{n,M}(T)\ge e^{-LT}A_n(T)\) and the
positive leading coefficient of \(A_n\). The same upper bound
on the remainder from the pair space remains valid at the
endpoint by its spectral gap.

The bounded spectral remainder of K yields
\[
  a_{n,M}(T)/r_T^n=C_M+O(D_1^M\theta^n),
\tag{5}
\]
where \(0<\theta<1\), \(D_1\ge1\), and the implicit constant
are independent of n,M at fixed parameters. Indeed remove
the leading spectral projection and bound the powers of the
remaining operator by any exponential strictly above its
spectral radius. The powers in (4) start at \(n-2\), which
costs only a fixed factor.

To compare with the unrestricted event, let \(B_M\) be the
event that there are arrows moving successively outward over
all M+1 edges on at least one side in the correct time order
during \([0,T]\), ignoring recoveries. A trajectory can leave
the padded segment only if \(B_M\) occurs. Indeed any
nearest-neighbor path exiting on that side contains an
ordered sequence of first crossings of those edges. By
independent Poisson clocks the expected number of such
ordered choices on the right is \((aT)^{M+1}/(M+1)!\),
and similarly on the left with b. Thus
\[
 \Pr(B_M)\le \epsilon_M :=
            \frac{(aT)^{M+1}+(bT)^{M+1}}{(M+1)!}.
\tag{6}
\]
The event of extinction in the padded process is decreasing
in arrows and increasing in recoveries. \(B_M\) is increasing
in arrows and independent of recovery clocks. Conditioning on
recoveries and using Poisson association gives
\(\Pr(B_M,\text{padded extinction})\le
 \Pr(B_M)a_{n,M}(T)\). Consequently
\[
       (1-\epsilon_M)a_{n,M}(T)\le a_n(T)\le a_{n,M}(T).
\tag{7}
\]
This is a relative, uniform-in-n bound, not a relative
consequence of an additive truncation estimate.
The \(C_M\) in (5) decrease in M by monotonicity of the
padded processes, and \(C_M\ge e^{-LT}C_0>0\).
For any fixed M, (5)–(7) bound the limsup and liminf of
\(a_n(T)/r_T^n\) between \(C_M\) and \((1-\epsilon_M)C_M\).
Thus \(C_T=\lim_M C_M>0\) is its limit and
\(0\le C_M-C_T\le \epsilon_M C_M\).
Now let \(M=\lfloor \gamma n\rfloor\) for small fixed
\(\gamma>0\) with \(D_1^\gamma\theta<1\).
The errors in (5) and (7) then decay geometrically in n
(the latter even faster by (6)), which proves (1).

## 4. The prefactor is not uniform in the eventual limit

Suppose the eventual root is r<1. The
[protected-block tail theorem](../protected-block-tail/proof.md)
gives \(a_n/r^n\to0\) and its almost inverse-power upper bound.
Since \(a_n(T)\le a_n\), the positive prefactor in (1)
forces \(r_T<r\) at every finite T; equality would bound
\(a_n/r^n\) away from zero. At finite time the vacancy
laws (viewed by duality from the full law at time T) are
downward FKG by the same preservation argument as for
the upper law. Hence \(a_n(T)/r_T^n\) is nonincreasing
in n and \(C_T\le a_n(T)/r_T^n\).
Writing \(\delta_T=\log(r/r_T)>0\), for every fixed
\(0<\varepsilon<1\) and all sufficiently large T choose
\(n=\lfloor1/\delta_T\rfloor\) to obtain
\[
               C_T \le C_\varepsilon'\delta_T^{1-\varepsilon}.
\]
Here \(\delta_T\to0\) because \(\sup_T r_T=r\), and we have
used \(a_n(T)\le a_n\) and \(e^{n\delta_T}\le e\).
In particular \(C_T\to0\) when r<1. This reconciles
(1) with the vanishing normalized eventual tail without
claiming how fast \(r_T\) approaches r.
