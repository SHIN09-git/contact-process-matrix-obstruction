# A true microscopic cap and a death-only Airy crossover

Use the abstract nearest-neighbor line with unit recoveries and
rates \(a=Lp,b=L(1-p)\), \(0\le p\le1\).
Let \(r_T\) be the true spatial root of extinction by cap T,
and \(q_T\) the root when additionally no effective birth occurs.
For every fixed \(c>0\), uniformly over p, as \(L\to\infty\),
\[
  L r_{c/L}=
         \frac{4c^2}{c^2+4\omega_c^2}+O_c(L^{-1}),
    \qquad \omega_c\tan(\omega_c/2)=c/2,\quad 0<\omega_c<\pi.
\tag{1}
\]
This is a property of the true probability. Beyond this
microscopic cap, let \(h=(4/L^2)^{1/3}\).
For \(T/h\to\ell\in(0,\infty)\) we prove the separate
no-effective-birth asymptotic
\[
  1-\frac{L q_T}{4} = h\,E(\ell)+o(h),
 \qquad E(\ell)=
 \inf_{f\in H^1_0(0,\ell)\setminus\{0\}}
    \frac{\int_0^\ell(|f'|^2+y|f|^2)\,dy}
         {\int_0^\ell |f|^2\,dy}.
\tag{2}
\]
The same formula when \(T/h\to\infty\) uses
\(E(\infty)=|\mathrm{AiZero}_1|\).
The Airy term in (2) is not an assertion about equality of
the corresponding deficit for \(r_T\).

## 1. Why the microscopic limit is for the full process

Use the odd-path pair operator of the
[finite-time transfer theorem](../finite-time-transfer/proof.md),
with reference count scale one, and rescale each path's time
to \([0,1]\). An odd path with k births has \(2k+1\) flips.
For \(T=c/L\) its local path weight divided by T is
\[
 (c^2/L)^k
 \exp\left[-T\int y-c\int (1-y)\big(p x+(1-p)z\big)\right]
 \prod_{s\,{\rm birth\ of}\ y}\left(p x(s-)+(1-p)z(s-)\right).
\tag{3}
\]
There are fixed finite reference measures on both coordinates,
independent of L. A local weight with even one birth is
\(O_c(L^{-1})\) uniformly when \(L\ge\max(1,c^2)\);
the exponential and factors after the prefactor are bounded
by one. On a one-flip middle path the weight converges to
\(\exp[-c\int(1-y)(p x+(1-p)z)]\) with uniform error
\(O_c(L^{-1})\), since the omitted recovery integral
has factor T. Thus the true normalized operator \(K/T\)
is uniformly \(O_c(L^{-1})\) in norm from the limit
\(\widehat K_p\), whose tested middle paths are one-flip
only. This does not condition on absence of births in the
true process.

The range of \(\widehat K_p\) is supported on a one-flip
second coordinate y. On that range the next-state factor
\(f(y,z)\) can contribute only for one-flip z as well.
Factor the range operator by restriction to pairs of one-flip
paths and extension by the kernel; the reverse product is
the one-flip pair transfer. Hence the nonzero spectra
agree, as in the zero-tilt endpoint argument of
[the fluctuation theorem](../capped-path-fluctuations/proof.md).
That pair transfer has a strictly positive compact square
on \([0,1]^2\), at every p including endpoints, since all
local holding weights between single flips are positive.
Its positive dominant eigenvalue is simple and has a gap.

For consecutive one-flip times x,y, the edge cost is
\(c[p(x-y)_++(1-p)(y-x)_+]\).
Its signed part telescopes in the spatial product, leaving the
kernel \(\exp(-c|x-y|/2)\) on \(L^2([0,1])\) with harmless
positive boundary factors. Thus the top eigenvalue
\(\rho_c\) of this scalar kernel is the top eigenvalue of
\(\widehat K_p\) for every p, not just symmetric p.
Since \(\widehat K_p\) is norm-continuous for p in a compact
interval, its resolvents have a common bound on a fixed
small circle about \(\rho_c\) separating the simple
eigenvalue from the remainder. Such a circle exists by
local spectral stability at each p and compactness.
The rest of the spectrum is likewise uniformly bounded
away in modulus. Riesz projections and the analytic
resolvent identity therefore give
\(\rho(K/T)=\rho_c+O_c(L^{-1})\) uniformly. For example
one may integrate the operator times its resolvent around
this circle and take the trace of the two rank-one
parts; the operator difference is \(O_c(L^{-1})\) and
has rank at most two. The top spectral value of the true
K is \(r_T\) by the fixed-time transfer theorem.

Write \(\gamma=c/2\). The Green-kernel differentiation
argument of [the capped Bessel proof](../capped-death-bessel/proof.md)
shows that a top eigenfunction u of the scalar kernel
obeys \(u''=-\omega^2 u\),
\(\omega^2=2\gamma/\rho_c-\gamma^2\),
\(u'(0)=\gamma u(0)\), and \(u'(1)=-\gamma u(1)\).
It is positive and symmetric about \(1/2\) by uniqueness.
If \(\omega^2\le0\), convexity would give a nonnegative
right derivative, contrary to the last condition.
Thus \(u\) is a multiple of \(\cos(\omega(x-1/2))\) with
\(0<\omega<\pi\), and the boundary condition is
\(\omega\tan(\omega/2)=\gamma\). It has exactly one
root in that interval by strict monotonicity. Therefore
\(c\rho_c=4c^2/(c^2+4\omega_c^2)\), proving (1).
For orientation only, the limit on the right is asymptotic
to c as \(c\downarrow0\) and to \(4-16\pi^2/c^2+o(c^{-2})\)
as \(c\to\infty\). The error in (1) is not asserted uniform
for c varying with L.

## 2. Airy cap for the no-birth subevent

The exact scalar differential equation of the capped Bessel
note gives \(\lambda_T=4/(Lq_T)\) as the lowest weighted
Robin eigenvalue for
\[
       -\frac4{L^2}F''+F=\lambda_T e^{-x}F
\]
on \([0,T]\), with \(F'(0)=(L/2)F(0)\),
\(F'(T)=-(L/2)F(T)\). Its quadratic form has positive
boundary cost \((2/L)(|F(0)|^2+|F(T)|^2)\).
Set \(x=h y\) and \(\ell_L=T/h\). Subtracting the denominator
from the numerator and dividing by h gives the exact identity
\[
 \frac{\lambda_T-1}{h}=
 \inf_{f\in H^1(0,\ell_L)\setminus\{0\}}
 \frac{\int_0^{\ell_L} \left(|f'|^2+
          (1-e^{-hy})|f|^2/h\right)dy+
               (Lh/2)\left(|f(0)|^2+|f(\ell_L)|^2\right)}
      {\int_0^{\ell_L} e^{-hy}|f|^2\,dy}.
\tag{4}
\]
The derivative coefficient is one because \(4/L^2=h^3\);
the coefficient of the scaled boundary term is
\(2/(L h^2)=Lh/2\).

If \(\ell_L\to\ell\in(0,\infty)\), the potential and
denominator converge uniformly after identifying the
intervals by linear rescaling. A Dirichlet test function
gives the upper variational bound. For the lower bound,
near-minimizers normalized in \(L^2\) have uniformly bounded
\(H^1\) norm, and their endpoint values converge to zero
since \(Lh/2\to\infty\). Compactness in \(L^2\), continuity
of the boundary traces under weak \(H^1\) convergence, and
lower semicontinuity of the derivative energy give the
Dirichlet infimum in (2). As \(\lambda_T\to1\),
\(1-Lq_T/4=(\lambda_T-1)/\lambda_T\), proving (2).

If \(\ell_L\to\infty\), fixed compactly supported Dirichlet
tests give the upper bound \(E(\infty)\) by density in the
half-line Airy form. For the lower bound,
\(q_T\le q_\infty=4L/j_{L-1,1}^2\) by domain restriction,
and the [large-order Bessel zero expansion](https://dlmf.nist.gov/10.21.E32)
gives \((4/(Lq_\infty)-1)/h\to|\mathrm{AiZero}_1|\).
This equals the half-line Dirichlet Airy infimum, since the
decaying solution is \(\mathrm{Ai}(y-E)\) and its ground
state takes the first zero at the boundary.

There is also a matching thin-cap asymptotic for q:
if \(LT\to\infty\) but \(L^{2/3}T\to0\), rescale to the
unit interval by \(x=T y\). Divide the quotient for
\(\lambda_T-1\) by \(4/(L^2T^2)\). The scaled potential
is \(O(L^2T^3)=o(1)\), the weights tend to one, and the
boundary penalty becomes \(LT/2\to\infty\).
The same compactness argument gives the lowest Dirichlet
Laplacian eigenvalue \(\pi^2\), hence
\(1-Lq_T/4\sim4\pi^2/(L^2T^2)\).
None of the last three comparisons identifies the
true \(r_T\) deficit in these regimes. They only give a
one-sided comparison using \(r_T\ge q_T\) and the known
large-rate \(r_T\le r\le4/L\).

## 3. A uniform true/death-only comparison and slow growing caps

There is a simpler independent comparison that extends (1)
beyond fixed c. It holds for arbitrary summable directed jump
rates on the abstract line at total rate \(L>0\) (defining
\(q_T\) as the spatial root of no-effective-birth capped
extinction for that same kernel):
\[
       1\le r_T/q_T\le \frac{e^{LT}+L e^{-T}}{L+1}.
\tag{5}
\]
For the proof, in an interval condition each site to recover
by T. First recovery times \(F_i\) are independent truncated
exponentials, and the subsequent recoveries at each site
after \(F_i\) are independent rate-one Poisson processes.
Write \(B_i\) for the last recovery time. Conditional on all
recovery clocks, the true extinction event excludes all
arrows \(i\to j\) within the interval between \(B_j\) and
\(F_i\) when this is a nonempty interval, as in the
[short-time pressure calculation](../capped-time-pressure/proof.md).
Its probability is therefore at most \(e^{-U_B}\), with
\(U_B=\sum_{i,j}\lambda_{j-i}(F_i-B_j)_+\).
The no-effective-birth exclusion uses
\(U_F=\sum_{i,j}\lambda_{j-i}(F_i-F_j)_+\) instead.
Conditional on first recoveries and suppressing all outbound
clocks through T, excluding these internal arrows really
does give no birth and extinction by T, so it is a lower
bound for the no-birth event with only the additional
factor \(e^{-T\kappa(n)}\). The common probability of
at least one recovery per site cancels.

Pointwise \(0\le U_F-U_B\le L\sum_j(B_j-F_j)\), since
the total incoming rate of an internal site is at most L.
Given \(F_j=s\), the law of \(B_j-F_j\) is the maximum
of a rate-one Poisson process on \((0,T-s]\) or zero if
there are no further points. The atom at zero is \(e^{-v}\)
and the density \(e^{x-v}\) on \(0<x<v\) for \(v=T-s\).
Its exponential moment at L is
\[
          \frac{e^{Lv}+L e^{-v}}{L+1}
                       \le \frac{e^{LT}+L e^{-T}}{L+1};
\]
the left expression is increasing for \(v\ge0\).
The different sites are independent given the first times,
so after integrating we bound the true capped probability
by the no-birth one times \(e^{T\kappa(n)}\) times the
n-th power of this expression. The seam error vanishes
in the spatial root, proving (5). The root \(q_T\) exists by supermultiplicativity: adjacent blocks
can each run a successful independent no-birth event using their
own originating clocks, with all arrows from an occupied site to
outside its block prohibited. Their union is a no-birth event.
An unrestricted no-birth trajectory from a single interval
cannot leave that interval, since its first exit would itself
be an effective birth. Suppressing all outbound clocks through
T was merely a smaller auxiliary event for the seam bound.


For nearest neighbor and \(T=c/L\) with fixed c, (5)
gives relative error \(O_c(L^{-1})\).
The scalar no-birth kernel after rescaling \([0,T]\) to
\([0,1]\), divided by T, converges in norm with
\(O_c(L^{-1})\) error to \(\exp(-c|x-y|/2)\),
since \(e^{-T(x+y)/2}\to1\) uniformly. The selfadjoint
Perron radius obeys the same error estimate. This gives a
second proof of (1) with (5).

More generally let \(c=LT\to\infty\) so slowly that
\(c^2 e^c/L\to0\). Then (5) gives
\(r_T/q_T=1+o(c^{-2})\). This regime has
\(LT\to\infty,\ L^{2/3}T=c/L^{1/3}\to0\), so the
thin-cap asymptotic for \(q_T\) from section 2 yields the
genuine true-root limit
\[
                    1-\frac{Lr_T}{4}\sim\frac{4\pi^2}{c^2}.
\tag{6}
\]
In particular any \(c\to\infty\) with
\(c\le(1-\varepsilon)\log L\), for fixed
\(\varepsilon>0\), satisfies this assumption. The
comparison loss in (5) does not justify (6) on
the longer Airy cap of (2).
