# The second high-rate coefficient: a four-profile symbolic proof

Let \(u_A=t^{-|A|}g(A)\), with t=1/(2λ), where g is the true
extinction probability from A in the symmetric nearest-neighbor
abstract line process. Write \(f_j(A)=[t^j]u_A\) in the fixed-order
asymptotic sense justified in
[the linked-run note](../linked-run-expansion/proof.md).
We use its recurrence
\[
 R(A)f_2(A) = \sum_{i\in A}f_2(A\setminus i)
      +\tfrac12\sum_{y\notin A}n_A(y) f_1(A\cup y)
      - |A| f_1(A).
\tag{1}
\]
\(R(A)\) is the number of occupied runs and \(n_A(y)\) counts
occupied neighbors of y. The whole second coefficient is derived
below using exact rational functions; finite checks are separate
from this all-length identity.

## 1. Connected interval partitions of runs

For the run list of any shape, recursively define a raw connected
series K for a block of runs by the requirement that \(u_A\) is
the sum over partitions of its run list into contiguous blocks
of the product of their K's. For a single run its K is just u.
For more runs subtract all proper partition terms to define K.
Here "raw" means that we do not divide by the leading Catalan
product and do not take a logarithm.

The same vacancy-marker budget as in the linked-run proof
applies to K, by induction on the number of runs. If any interior
gap marker is set to zero, weighted u factors across that cut.
The terms of the partition identity with no block crossing the
cut sum exactly to the product on either side. Any *proper*
partition with a crossing block has that factor K equal to
zero by induction, since it has fewer runs than the original.
It follows that the original connected K also vanishes under
that zero marker. The degree at order m is at most m (all
products in the partition expansion preserve that property),
so divisibility by all bridged marker sites permits connected
order m only when the total internal gap length is at most m.
For order zero there are therefore only single runs. At order
one there are singles and gap-one pairs. At order two there
are exactly these four eligible gap profiles:
\[
 (),\quad(1),\quad(2),\quad(1,1).
\]
Let \(P,Q,Z,T\) denote the generating functions for their
respective connected order-two coefficients, weighted by
\(x^{\text{total occupied length}}\). Every run has positive
length. The terms at order one are exactly \(A_1(x)=C U(x)\)
in the sense \(A_1=\sum C_n U_n x^n\) and the gap-one pair
\(B_1(x,y)\) of
[the first-correction note](../catalan-first-correction/proof.md).
Indeed its formula for f_1/C(A) yields the raw connected
order-one pair \(C_aC_b V_{a,b}\) by subtracting the two singleton
terms. Its single series is
\(A_1=(-C+C^2+C^3-1/s)/2\), with \(s=\sqrt{1-4x}\).

Let \(F_j(\mathbf g)\) be the corresponding all-shapes sum of
the raw coefficient f_j for a fixed gap profile, with a factor
\(x^{\text{occupied length}}\) for each shape in it. Write
\(C=C(x)=2/(1+s)\) and \(A_0=C-1\) for the positive-length
single series. The empty shape has F_1=F_2=0, and is distinct
from profile () for a single positive-length run.
To build \(F_2(\mathbf g)\), insert one eligible second-order
block \(P,Q,Z,T\) and fill all other runs with \(A_0\), or
insert two disjoint eligible first-order blocks \(A_1,B_1(x,x)\)
and fill the remainder with \(A_0\). This exhausts all order-two
partition contributions, so every such \(F_2\) is affine in
the four unknowns. \(F_1\) similarly inserts exactly one
first-order block.

## 2. The four diagonal generating-function equations

For each of the four eligible input profiles \(\mathbf g\)
with r runs, sum (1) using occupied length as the exponent
of x. The left is \(rF_2(\mathbf g)\). The death term is x
times the sum of the following output profiles' \(F_2\)'s,
counted with the stated multiplicities:
* for each run, insert a gap 1 in its place between the two
  nonempty fragments; every two positive fragment lengths
  correspond to one split from their sum plus one;
* deleting an endpoint but keeping the run nonempty either
  keeps the profile (two exterior ends) or increases one
  neighboring gap by one (two adjacent ends per internal gap);
* deleting a singleton base run removes it; a singleton at
  the exterior drops its neighboring gap, and an interior
  singleton replaces its two adjacent gaps by their sum plus
  one. There is one such output profile per run, with empty
  output for removal of the only run.

The birth term is \(x^{-1}\) times the corresponding sum of
\(F_1\)'s, with following restrictions and weights:
* extension at either exterior end preserves the profile
  and has weight 1/2; the extended run has output length
  at least two, so subtract the length-one slice there;
* extension into a gap of length at least two reduces that
  gap by one and has weight 1/2 at each of the two adjacent
  ends; again the extended run has output length at least two;
* birth into a gap of length one merges its neighboring runs,
  with weight one from its two occupied neighbors. For each
  merged length l≥3 there are l−2 original splits into
  positive lengths, so weight the \(F_1\) term by l−2 on
  that merged run, including a length-one slice correction
  to cancel the spurious \(-1\) at l=1. This is
  \(\mathcal D_i F_1-2F_1+(F_1)_{\ell_i=1}\), where
  \(\mathcal D_i\) differentiates in that run's length variable
  logarithmically before setting all variables to x.
The last term of (1) becomes \(-x\,dF_1/dx\).
These lists are bijections with the relevant death or birth
preimages, including their first-step weights.

Every needed slice and derivative is algebraic in s. For
a single block the length-one slice is x (for either \(A_0\)
or \(A_1\)). For a gap-one pair block either length-one slice
is x times
\[
 B_{\rm edge}(x)=
 \frac{(C-1-x-2x^2)/x^2-(C-1)-(C^2-1)/2}{2-xC(x)} .
\]
To derive it take \(a=1\) in the first-order pair recursion
for \(B_{a,b}=C_a C_b V_{a,b}\) in the first-correction note:
the convolution in the a-variable then vanishes and the
remaining source is \(C_{b+2}-C_b-C_{b+1}/2\).
The logarithmic derivative of \(B_1(x,y)\) in either variable
on the diagonal is \(\tfrac12 x\,dB_1(x,x)/dx\) by symmetry.
Thus the four equations are linear over \(\mathbb Q(s)\),
using \(x=(1-s^2)/4\) and \(x\,d/dx=-(2x/s)\,d/ds\).

[symbolic.py](symbolic.py) evaluates precisely those profile lists
and slices, checks the matrix is nonsingular and substitutes
the exact solutions back into all four equations. For the single
profile this gives
\[
P(x)=\frac{(1-s)(37s^6+166s^5+231s^4+116s^3-45s^2+6s+1)}
                {16s^3(1+s)^5}.
\]
For uniqueness for the original formal series, these identities
hold in the Laurent-series field at x=0 and the computed
determinant is not identically zero there. The script also
checks its equivalence to
\[
\tfrac18(\mathcal D^2 C-29\mathcal D C-24C)
   + \operatorname{shift}_2(C)
   -\tfrac12 \operatorname{shift}_3(C)
   +\tfrac14 \operatorname{shift}_4(C),\qquad
\operatorname{shift}_k(C)=\frac{C-\sum_{i<k}C_i x^i}{x^k}.
\]
Coefficient extraction gives the claimed all-length identity.
The implementation independently verifies it against the
sparse linked-run and direct first-step recursions; neither
a rational interpolation fit nor numerical arithmetic is
used as the all-length proof.

## 3. A second-order Hankel determinant

Let d≥1 be fixed and use the Catalan orthonormal monic
polynomial basis from the first-correction proof. Multiplication
by x on the infinite polynomial space is the Jacobi matrix J
with off-diagonals one and diagonal \(1,2,2,\ldots\).
Write \([M]_d\) for the restriction to indices 0 through d;
when a power of J is written first, the multiplication is on
the full space before restriction. Let L be Euler differentiation
\(x\,d/dx\) on the finite polynomial space. It is upper triangular
with diagonal 0,1,…,d, and in its jth column the entry in row i<j
is 2i+1. This follows, for instance, by verifying
\[
  x\,p_j'(x)=j p_j(x)+\sum_{i<j}(2i+1)p_i(x)
\]
from the polynomial generating series
\(\sum p_j(x) z^j=(1+z)/(1-(x-2)z+z^2)\).
Let \(S_1=\sum_{i=0}^d i\), \(S_2=\sum_{i=0}^d i^2\),
and let \(N_1,N_2\) be the first two coefficient matrices
of the normalized Hankel block in this basis. The zeroth
matrix is the identity and the basis change has determinant
one.

From the first coefficient,
\(N_1=([J^2]_d-2I-L-L^\mathsf T)/2\) and
\(\operatorname{tr}N_1=d(3-d)/2\).
From the second coefficient and the degree multipliers
of \(C_{i+j}\), we get
\[
\operatorname{tr}N_2
 =\frac{2S_2+2\|L\|_F^2-58S_1-24(d+1)}8
  +\operatorname{tr}[J^2-\tfrac12J^3+\tfrac14J^4]_d.
\]
For example the \(2ij\) term in \((i+j)^2\) becomes
\(2L^\mathsf T L\) in the new basis and contributes
\(2\|L\|_F^2\) to the trace. The last Jacobi trace is
\((27d+3)/2\): the diagonals of J²,J³,J⁴ at indices
0,1,≥2 are respectively (2,6,6), (5,19,20), and (14,62,70).
Write \(F=[J^2]_d-2I,\ T_L=L+L^\mathsf T\). Their traces
of products satisfy
\[
\operatorname{tr}F^2=50d-16,\quad
\operatorname{tr}(F T_L)=14d^2,\quad
\operatorname{tr}T_L^2=2S_2+2\|L\|_F^2.
\]
For the first two identities use the diagonal of F (0 then
4), the first off-diagonal (3 then 4), and the second
off-diagonal (1 throughout). The third follows by expanding
the square and triangularity of L.

Thus the coefficient of \(t^2\) in the determinant, namely
\(\operatorname{tr}N_2+
[(\operatorname{tr}N_1)^2-\operatorname{tr}N_1^2]/2\),
simplifies to
\[
\frac{d^2(3-d)^2-d^2+5d+4}{8},\qquad d\ge1 .
\]
The Frobenius and squared-diagonal sums cancel. For d=0
the determinant is identically 1 instead. The fixed-cardinality
and fixed-order remainder is \(O_d(t^3)\), inherited from the
finite-path control in the linked-run proof. No uniform
expansion in n,d, actual high-rate exponential correction,
critical rate, or external peer review is asserted.
