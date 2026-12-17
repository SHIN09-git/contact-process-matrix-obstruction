# The third coefficient and a new second-sheet singularity

Put \(t=1/(2\lambda)\) for the per-directed-edge abstract
symmetric nearest-neighbor process. Let \(a_n\) be its true
contiguous interval extinction probability. Define
\(p_n=[t^3]t^{-n}a_n\) in the rigorously fixed-order asymptotic
sense of [the marked path expansion](../linked-run-expansion/proof.md).
We prove \(P_3(x)=\sum p_n x^n\) is the following function of
\(s=\sqrt{1-4x}\), on the branch s=1 at x=0:
\[
\begin{split}
 P_3={}&-\frac{1}{64s^5}+\frac{1}{2s^3}-\frac{1419}{64s}
  +\frac{21}{4(s+1)}+\frac{69}{2(s+1)^2}+\frac{18}{(s+1)^3}
  +\frac{40}{(s+1)^4}\\
 &+\frac{28}{(s+1)^5}+\frac{8}{(s+1)^6}+\frac{16}{(s+1)^7}
   +\frac{243}{16(s+2)}-\frac4{s+3}+\frac8{(s+3)^2}.
\end{split}
\tag{1}
\]
The second-sheet pole at s=−2 is not present in the first
and second contiguous corrections.

## 1. The interval-profile identities

Use raw connected interval partitions as in
[the second-order calculation](../catalan-second-correction/proof.md).
Let \(F_m(\mathbf g)\) be the generating function of the raw
order-m coefficient summed over all positive run lengths for
gap profile \(\mathbf g\). One or more coordinates may be fixed
to prescribed lengths (a slice), or one coordinate may be
weighted by its length. These operations distribute over
partitions because the runs are disjoint blocks in the product.
The zeroth connected singleton is \(C(x)-1\) for Catalan C,
the first singleton and gap-one pair are \(A_1,B_1\) from
[the first correction](../catalan-first-correction/proof.md),
and the entire set of second connected coefficients \(P,Q,Z,T\)
are known on the diagonal by the second-order calculation.
These correspond to the profiles (), (1), (2), (1,1).

At third order, the corresponding list comprises all gap
compositions whose sum is at most three:
\[
(),\ (1),\ (2),\ (3),\ (1,1),\ (1,2),\ (2,1),\ (1,1,1).
\]
The marker-budget result makes every other connected
third-order function vanish. Reflection equates (1,2) and
(2,1), leaving seven third-order unknowns.
Build \(F_3\) by one third-order block, or disjoint second
and first blocks, or three disjoint first blocks, filling
all remaining slots with zeroth-order singletons. Likewise
\(F_2\) consists of one second block or two disjoint first
blocks. This is multiplication of exact coefficient
polynomials, not a truncation of the admissible interval
lengths.

For each input profile with r runs, use the same bijective
first-step aggregation as in the second-order note:
\[
r F_m-x\sum_{\rm deaths}F_m({\rm out})
 = x^{-1}\sum_{\rm births}{\rm weight}\cdot F_{m-1}({\rm out})
      -x\partial_x F_{m-1}.
\tag{2}
\]
Extensions (half weight) exclude output length one in the
extending run; a unit-gap birth (full weight) sums with
weight \(\ell-2\) on its merged run of length \(\ell\ge3\).
Thus for the full order-three system the only additional
input data beyond the known \(F_2\) is a length-one slice
or a length weight of \(F_2\).

## 2. Explicit second-order slices and disappearance of an auxiliary weight

The only new connected length-one slice data at order two,
after reflection, are:
* \(q_e,z_e\): the first run has length one in gap-1 or
  gap-2 pair \(Q,Z\);
* \(t_e,t_m\): the exterior or middle run has length one
  in the (1,1) triple T.
The singleton length-one slice of P is \(2x\). Use (2) at
order two with one run constrained to length one, for the
four profiles/positions named above. In the death list no
split or non-singleton shrink of that run is allowed. Its
singleton removal drops the constraint; all other deaths
preserve it at the appropriately shifted output coordinate.
In the birth list an extension into that constrained run
takes its length-two output slice; an extension elsewhere
retains the length-one constraint and excludes output
length one in the extending run. A unit-gap merge involving
the constrained run keeps no constraint on the merged length:
there is exactly one preimage for each \(\ell\ge3\), so
subtract length-one and length-two slices. A merge elsewhere
retains the original constraint and uses the usual \(\ell-2\)
weight with length-one correction.

The lower-order slices needed for these equations are
explicit: the first singleton coefficient for fixed length a
is \(x^a(C_{a+2}-(a+2)C_a)/2\).
For the connected first pair, the fixed-a slice is \(x^a B_a(x)\);
with \(B_0=0\) its one-variable recurrence is
\[
(2-xC) B_a
 = \sum_{b\ge1} C_{a+b+1}x^b
 -\tfrac{C_{a+1}}2(C-1)-\tfrac{C_a}2(C^2-1)
 +\sum_{j=1}^{a-1} C_{j-1}B_{a-j}.
\]
This follows by fixing that coordinate in the bivariate
first-order pair recursion. If both coordinates are fixed,
use the very same finite recurrence for its single
coefficient. Without fixed slices the pair's coordinate
length derivative is half of its diagonal derivative by
reflection. If one coordinate is fixed and the other
weighted, differentiate \(B_a(x)\) in the free factor only.

To assemble the unsliced third-order equations, each second
singleton's length derivative is its diagonal derivative,
and a second-order pair uses half its diagonal derivative.
The only nonsymmetric length-weight decomposition is for
the (1,1) triple. Introduce one unknown exterior weight J
and write the middle weight as \(xT'-2J\) (reflection).
A triple \(T\) contributes a weight involving J only if the
input gaps are (1,1,1): one must merge a gap and leave (1,1).
Then the three distinct choices weight each output coordinate
once, so their sum is just \(xT'\); the auxiliary J cancels
exactly. [third_symbolic.py](third_symbolic.py) explicitly
checks this cancellation in all profiles.

## 3. Exact solutions and separate checks

At fixed s both finite systems are linear over \(\mathbb Q(s)\).
The four slice equations determine \(q_e,z_e,t_e,t_m\).
Use these to determine the seven third-order unknowns without
adjusting any prior coefficient. The functions are listed in
[rational-solutions.txt](rational-solutions.txt). The replay
independently substitutes the proposed rational solutions into
the complete derivations (all 11 identities), verifies that
both coefficient determinants are nonzero at a regular rational
point, and verifies partial fractions (1). Therefore the formal
series solution is unique (coefficient field embedded in the
formal Laurent series at x=0). This is a proof by finite exact
algebra on the derived shape equations, not rational fitting
of an interval table. The raw/sparse recursions in the replay
separately check 14 interval coefficients and explicit slice
coefficients.

## 4. Why it is not Catalan times a rational function of length

Assume for contradiction that \(p_n=C_n R(n)\) for all large n,
with a nonzero rational R. Then for all sufficiently large n
the ratio \(p_{n+1}/p_n\) is rational in n, with limit 4, by
the Catalan ratio. Hence a first-order recurrence
\(Q(n)p_{n+1}=P(n)p_n\) holds eventually with polynomials of equal
degree and leading coefficient ratio 4. On summing (use the
operator \(\vartheta=x\,d/dx\)) this gives an inhomogeneous
linear differential equation
\[
 [Q(\vartheta-1)-xP(\vartheta)]P_3(x)
       = \text{a polynomial in }x .
\]
Its highest derivative coefficient is a nonzero constant
times \(x^{\deg Q}(1-4x)\). If the degree is zero the
equation directly makes \(P_3\) rational with no other
finite pole; otherwise its local solutions are analytic
around every finite point other than 0 and 1/4. This
restriction persists for any analytic continuation branch.

Continue (1) around x=1/4 once to the other square-root
sheet, avoiding all its finite isolated singularities
along the path. At \(x=-3/4\) the continued s equals −2.
The term \(243/[16(s+2)]\) in (1) gives a genuine pole
there: all other displayed terms are regular at s=−2
and \(ds/dx=-2/s\ne0\) there. This contradicts the
regularity at \(-3/4\) of all branches of the alleged
differential equation. Therefore the third correction
is not eventually \(C_n\) times a rational function of n.
This concerns the sequence of fixed-order coefficients,
not convergence in t or actual high-rate growth of r.
No critical-rate or external peer-review claim is made.
