# Near-one-sided crossover of sharp first gap coefficients

Use [the first nonzero gap coefficient](../sharp-gap-onset/proof.md)
and take both occupied runs to have length one. The subscript g
denotes the gap size, and the weak-direction weight is p. Introduce
independent bookkeeping weights \(p,q\), rather than taking
\(q=1-p\) immediately. Homogenize the gap-one source as
\[
 (p+q)C_{a+b+1}-p C_{a+1}C_b-q C_a C_{b+1}
\]
and keep the gap recursion weights p,q. The resulting coefficient
is a homogeneous polynomial of degree g in p,q with nonnegative
coefficients, by the strict Catalan comparisons in the gap proof.
Write \(H_g(p,q)=\sum_{j=0}^g w_{g,j}p^j q^{g-j}\) for singleton
pairs. These weights are only algebraic bookkeeping until
\(q=1-p\).

Put \(y_* =1/\sqrt3-1/3,\ z_* =2/(3\sqrt3)\).
We prove, if \(g^2p_g\to\xi\in[0,\infty)\),
\[
 \frac{H_g(p_g,1-p_g)}{H_g(0,1)}
 \longrightarrow
  \sum_{j\ge0}\frac{(\xi y_*^2/z_*)^j}{j!(j+1)!}.
\tag{1}
\]
The series is \({}_0F_1(;2;\xi y_*^2/z_*)\), equivalently
\(I_1(2\sqrt{\xi y_*^2/z_*})/\sqrt{\xi y_*^2/z_*}\)
with value 1 at zero.

## 1. Extracting a fixed number of rare-direction births

Set q=1. For any left length a≥1 and integer j≥0, let
\(A_{a,j}(y,z)\) generate the coefficient of \(p^j\) over
right length b≥1 and gap g≥1, with weights \(y^b z^{g-1}\).
Set it to zero at a=0 or j<0. Let
\(B_{a,j}(z)=[y]A_{a,j}(y,z)\). Define
\(U(y)=y(2-yC(y))\), \(K(y,z)=(U(y)-z)/y\).
From the gap recurrence,
\[
 K A_{a,j}=G_{a,j}(y,z)-zB_{a,j}(z),\qquad
 G_{a,j}= S_{a,j}(y)+\sum_{i=1}^{a-1} C_{i-1}A_{a-i,j}
                      +z A_{a+1,j-1}.
\tag{2}
\]
The source \(S_{a,j}\) is zero for j>1; for j=0 it generates
\(C_{a+b+1}-C_a C_{b+1}\) over b, and for j=1 it generates
\(C_{a+b+1}-C_{a+1}C_b\). In (2) the subtraction of the
linear-y coefficient comes from the shift b→b+1.
Let \(Y(z)\) be the formal root \(U(Y)=z,\ Y(0)=0\).
Then \(zB_{a,j}=G_{a,j}(Y,z)\) by formal substitution, and
\[
 A_{a,j}(y,z)=[G_{a,j}(y,z)-G_{a,j}(Y,z)]/K(y,z).
\tag{3}
\]
These identities solve recursively by the positive integer \(a+2j\);
every dependency strictly decreases it.

In the notation of
[the one-sided cubic identity](../sharp-gap-asymptotics/proof.md),
\(Y=w(1-w)\) with \(w-w^3=z,\ w(0)=1\).
All fixed-j functions \(B_{a,j}\) are rational in w. In
fact the sources are rational in C(y), y; each evaluation
at y=Y in (3) uses the removable value by differentiation,
involving only the derivatives at Y of those sources, the
kernel, and earlier quotient formulas. The possible poles
introduced are at \(Y=0,\ z=0,\ C(Y)\) singular,
\(C(y)\)'s branch derivative singular at y=Y, and
\(K_y(Y,z)=0\). On this sheet the only nonremovable singularity
on or within the dominant circle \(|z|=z_*\) is at \(z=z_*\):
\(Y=0,z=0\) are removable on the branch w=1; the candidate
y=1/4 corresponds to w=1/2 and z=3/8 but the physical branch
there is the larger positive root; the other critical value
−z_* belongs to other roots (our w there is \(2/\sqrt3\)).
This also gives a dented analytic domain for singularity
analysis at z_*.

## 2. Local divided differences give the fixed-j asymptotic

Set \(\delta=\sqrt{1-z/z_*}\),
\(k_*=\sqrt{2z_*/(-U''(y_*))}>0\), \(D_*=z_*/y_*\), and
\(S'_*=S_{1,0}'(y_*)>0\). Then
\(Y=y_*-k_*\delta+O(\delta^2)\).
Parameterize y by \(y=Y+k_*\delta(h+1)\), so the moving
kernel root is always h=−1. The kernel is
\[
K=D_*\delta^2 (1-h^2+O(\delta))
\]
locally on a fixed small complex disc about −1. After factoring
\(h+1\) the corresponding error is still \(O(\delta)\),
by analytic division on a smaller disc. Thus the operation
in (3) multiplies the leading scale by \(D_*^{-1}\delta^{-2}\)
and applies
\[
 T f(h)=\frac{f(h)-f(-1)}{1-h^2}
\]
to the leading function. Analytic division and evaluation
at h=−1 in what follows are valid by Cauchy's formula
on this fixed disc. At the base (a,j)=(1,0), the numerator
is \(S'_* k_* \delta(h+1)+O(\delta^2)\), so the leading
function is \(f_1(h)=1/(1-h)\). Put \(f_\ell=T^{\ell-1} f_1\).

For level \(\ell=a+2j\), the leading power of \(A_{a,j}\)
is \(\delta^{1-2\ell}\), with leading function
\[
 S'_* k_* D_*^{-\ell} z_*^j\, N_{a,j}\, f_\ell(h).
\tag{4}
\]
This is induction in level in (2)–(3): the dominant preceding
terms are only \(A_{a-1,j}\) (if a≥2, its multiplier is
\(C_0=1\)) and \(zA_{a+1,j-1}\) (if j≥1).
All lower-a deletion terms have strictly lower level, and
the directly analytic sources contribute only the base scale
after subtraction. Here \(N_{a,j}\) counts paths from (a,j)
to (1,0) with these transitions, staying at positive a,
each step having unit combinatorial weight; the factors
of z_* count exactly the j upward steps in a. In particular
\(N_{2,j-1}=C_j\) for j≥1, by adjoining a mandatory first up
step from height 1 to 2 and reading the resulting positive
Dyck excursion after subtracting height 1.

The needed leading values are
\[
 f_\ell(-1)=C_{\ell-1}/2^{2\ell-1}.
\]
For example substitute \(w=1/(1-h)\); then \(f_1=w\) and T
becomes \(w^2(f(w)-f(1/2))/(2w-1)\). In the generating series
\(\sum_{\ell\ge1} f_\ell(w) z^{\ell-1}\), the kernel
\(2w-1-zw^2\) vanishes at the formal root
\(w=(1-\sqrt{1-z})/z\). Substitution shows that the series
of \(f_\ell(1/2)\) in these w-coordinates equals that root,
which has precisely the displayed Catalan coefficients.

For j≥1, \(B_{1,j}=G_{1,j}(Y,z)/z\) is dominated by
\(A_{2,j-1}(Y,z)\), level 2j, hence has leading amplitude
\(S'_* k_*D_*^{-2j}z_*^{j-1}C_j f_{2j}(-1)\)
times \(\delta^{1-4j}\). For j=0 its first singular term
is \(-S'_*k_*/z_*\,\delta\), from \(S_{1,0}(Y)/z\).
By the usual square-root coefficient transfer
([Flajolet–Sedgewick, Chapter VI](https://ac.cs.princeton.edu/home/)),
taking coefficients \(z^{g-1}\) and simplifying the gamma factors
gives, for every fixed j≥0,
\[
 \frac{w_{g,j}}{w_{g,0}}
  \ \sim\ g^{2j}\,\frac{(y_*^2/z_*)^j}{j!(j+1)!}.
\tag{5}
\]
For j=0 the ratio is identically one. In the simplification
for j≥1, \(2\sqrt{\pi}\, f_{2j}(-1)/\Gamma(2j-\tfrac12)
=1/(2j)!\) and \(C_j/(2j)!=1/[j!(j+1)!]\).

## 3. Uniform positive tail control for exchanging j and g

We show for each fixed L<∞ that
\[
 \sup_{g\text{ large}} H_g(L/g^2,1)/H_g(0,1)<\infty.
\tag{6}
\]
Use the exact pre-up macro representation in
[the gap-asymptotics proof](../sharp-gap-asymptotics/proof.md),
now with numerator \(\epsilon/x+1/y\) instead of directional
weights summing to one, where \(\epsilon=L/g^2\).
Its homogeneous recurrence still gives that representation,
with the homogeneous gap-one terminal factor. Take \(x=1/g\)
and \(y=y_*\). The free tilted weight per macro is
\(z_*^{-1}(1+O_L(1/g))\), hence its power m=g−1 is
\(O_L(z_*^{-g})\). At the starting singleton pair the initial
pre-up positivity requires \(D_1=0\), so its mass is at most
one. As in the gap proof, the terminal factor times \(x^{-1}\)
is bounded by \(C\zeta^{d_2}\) for some 0<\zeta<1, uniformly
in the horizontal positive index and final up direction:
use convergence of the gap-one kernel at fixed \(x'>x\)
and \(y'>y_*\) below 1/4, and \(x^{a'-1}\le(x')^{a'-1}\)
for any terminal horizontal a'≥1. The remaining \(y_*^{-1}\)
outside factor is constant.

Condition on the horizontal part of every down sequence
(the number, ordered sizes of horizontal downs, but not
their positions among vertical downs) and on the upward axes.
Given a list of h horizontal downs in a macro, vertical
moves split into h+1 independent stretches, before, between
and after the horizontal moves. This is exact from the
product weights: a stretch has a geometric count of
vertical moves with ratio \(v_*/2\), \(v_*=y_*C(y_*)\),
and positive vertical move sizes independently distributed
by the normalized Catalan weights. Its total descent has
mean one since \(U'(y_*)=0\), equivalently
\(y_*(yC(y))'|_{y_*}/(2-v_*)=1\).
The first stretch of each pre-up walk step gives a reference
vertical increment 1 minus that stretch's descent. These
increments are iid, centered, aperiodic (support includes
−1,0,1), have exponential moments, and are independent
of the specified horizontal parts and extra stretches.
The actual vertical trajectory is the reference trajectory
minus a nondecreasing extra descent process: each extra
vertical stretch adds its descent and each horizontal up
misses one vertical up. If the actual trajectory stays
positive and ends at d_2, the reference stays positive
and ends at \(d_2+E\), where E≥0 is total extra descent.

The mean E is bounded by a constant depending only on L:
the expected number of horizontal downs per macro is
\(xC(x)/(2-xC(x)-v_*)=O(1/g)\); the horizontal-up
probability is \(O_L(1/g)\); there are at most g steps,
and each extra vertical stretch has mean one. For our
centered 1D reference killed walk from 1, the point bound
\[
 \Pr(Z_n=z,\ \tau_0>n)\le C(1+z)n^{-3/2}
\]
holds uniformly in positive integers z. To see it, split
into three time blocks. The middle free point kernel is
bounded by \(C n^{-1/2}\) by the aperiodic lattice local
limit theorem. Forward survival from 1 and reverse survival
from z have bounds \(C n^{-1/2}\) and
\(C(1+z)n^{-1/2}\) respectively. These survival bounds
also follow directly from
[the uniform quadrant theorem of Denisov–Wachtel, Theorem 3(a)](https://arxiv.org/pdf/2112.10244#page=4)
by adding an independent symmetric ±1 coordinate starting
at 1 (its survival is at least a constant times \(n^{-1/2}\)
by the elementary ballot formula), normalizing variances
diagonally, and dividing the resulting joint survival bound.
Its quadrant harmonic function and the required geometry
are as in the gap-asymptotics proof. The reversed reference
walk has the same moment hypotheses. Time reversal of
the last block and summation prove the point bound.

For n=g−2 pre-up steps condition on the extra descents and
their horizontal inputs, drop the horizontal survival
restriction, and use the reference bound at \(d_2+E\).
Summing against \(C\zeta^{d_2}\) and then averaging gives
a bound \(C_L g^{-3/2}\), since the mean E is bounded.
This proves the numerator in (6) is
\(O_L(z_*^{-g}g^{-3/2})\), the same order as the positive
denominator by the one-sided cubic formula.

Now for any bounded \(g^2\epsilon_g\), choose
\(L>\sup(g^2\epsilon_g)\). Positivity gives the normalized
tail estimate
\[
 \sum_{j>J} \frac{w_{g,j}\epsilon_g^j}{w_{g,0}}
 \le \left(\frac{g^2\epsilon_g}{L}\right)^{J+1}
              \frac{H_g(L/g^2,1)}{H_g(0,1)}.
\]
This bound tends to zero uniformly as J→∞. Apply (5) to each
fixed j. For actual directional p_g take
\(\epsilon_g=p_g/(1-p_g)\); its scaled limit is the same,
and \((1-p_g)^g\to1\), proving (1).
Reflection gives the corresponding regime approaching p=1.
This is a theorem for the fixed-gap leading high-rate
coefficients only; it does not evaluate actual correlations
with the rate fixed or resolve a survival threshold.

## 4. Arbitrary fixed run lengths

For fixed \(a,b\ge1\) the same result holds with the series
\[
 {}_0F_1(;a+1;\xi y_*^2/z_*)
   =\sum_{j\ge0}\frac{a!(\xi y_*^2/z_*)^j}{j!(a+j)!}
\tag{7}
\]
on the right-hand side, and normalization by \(H_{a,b,g}(0,1)\).
The near-\(p=1\) result has \(a\) replaced by \(b\).
In particular, at exactly \(p=0\) the leading coefficient grows
as a strictly positive constant times \(z_*^{-g}g^{a-5/2}\),
not always with the singleton's \(g^{-3/2}\).

For level \(\ell=a+2j\ge2\), equations (2) and (4) give
\(B_{a,j}\) leading amplitude
\[
 S'_*k_* D_*^{-(\ell-1)}z_*^{j-1}N_{a,j}f_{\ell-1}(-1)
\]
at \(\delta^{3-2\ell}\). The ballot count is
\[
 N_{a,j}=\binom{a+2j-1}{j}-\binom{a+2j-1}{j-1}
        =\frac{a}{a+j}\binom{a+2j-1}{j},
\]
by reflection at zero (the second binomial is zero at \(j=0\)).
For general b, rewrite (2) as \(A_{a,j}=y(zB_{a,j}-G_{a,j})/(z-U(y))\).
On a fixed sufficiently small circle in y the singular terms of
\(G_{a,j}\) come only from earlier levels and have at least two
extra powers of \(\delta\), inductively from this same formula.
The analytic source at the base \(\ell=1\) contains no singular
term. Thus each dominant singular amplitude is multiplied
by the same factor
\(\chi_b=[y^{b-1}]z_* /(z_*-U(y))\), independent of a,j.
This factor is strictly positive: with \(w=1-yC(y)\),
\[
 (z_*-U(y))^{-1}=[(w-1/\sqrt3)^2(w+2/\sqrt3)]^{-1}.
\]
Each factor on the right has a Taylor series in \(yC(y)\)
with strictly positive coefficients, and \(yC(y)\) has positive
linear coefficient. For \(\ell=1\) use the same factor on
the negative square-root singular amplitude computed above.

Now transfer for each fixed j and simplify
\(2\sqrt{\pi} f_m(-1)/\Gamma(m-1/2)=1/m!\) for \(m\ge1\).
The ratio for general a,b is
\[
 \frac{w_{a,b,g,j}}{w_{a,b,g,0}}\sim
 g^{2j}(y_*^2/z_*)^j\frac{a!}{j!(a+j)!}.
\]
This includes \(a=1\), with the separate negative square-root
amplitude when j=0. The same computation gives the stated
positive one-sided asymptotic at j=0.

In the uniform bound the initial pre-up down sequence must
leave each coordinate positive, and there are at most b
possible initial vertical positions. Use the largest among
the finitely many reference walk constants for those starts,
and bound the mass of this initial truncation by one. The
terminal factor is again bounded by \(C\zeta^{d_2}\) after
multiplying by \(x^{-1}\); the initial factor is now \(x^{-a}\)
instead of \(x^{-1}\), for an additional \(g^{a-1}\). This proves
\(H_{a,b,g}(L/g^2,1)=O_{L,a,b}(z_*^{-g}g^{a-5/2})\).
The one-sided denominator is of the same order, so the
same positive tail estimate proves (7).
