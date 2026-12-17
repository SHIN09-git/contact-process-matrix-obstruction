# Linked run locality by marking births into vacancy sites

In the abstract symmetric nearest-neighbor line let \(t=1/(2\lambda)\)
for per-directed-edge rate λ. Start from a fixed finite set A of k
occupied sites. For a finite selection S of initially vacant sites,
give each effective birth at x∈S a factor \(z_x\in[0,1]\)
(including a later birth at a site after it has recovered).
All other births have factor one. Define \(g(A;z,t)\) as the
expected product of birth factors on eventual extinction paths,
zero contribution on survival, and \(u_A=t^{-k}g(A;z,t)\).
The initially marked set is held fixed when considering descendant
shapes during a recursion. Let \(C(A)\) be the product of Catalan
numbers of its occupied run lengths, with \(C(\emptyset)=1\).
This is the leading normalized coefficient from
[the high-rate interval note](../contiguous-hankel-certificates/proof.md).

## 1. The expansion is a true fixed-order asymptotic expansion

Truncate to successful paths with at most m effective births.
Each such path before extinction has at most k+2m jumps.
A death jump probability contributing to the path is
\(t/(R+kt)\) at the momentary count k and run count R≥1,
and an effective birth into x is \(n(x)/(2(R+kt))\),
where \(n(x)\in\{1,2\}\) counts occupied neighbors.
Thus the finite family of paths with b≤m births contributes
\(t^b\) times analytic functions near t=0 after dividing
out \(t^k\), and its mark monomials have degree at most b.
The finiteness follows from the bounded length and the fact
that each birth can enlarge the span by at most one site.
Jumps that do not change the set are not part of this path sum.

To bound the ignored contribution, stop a surviving
trajectory prefix at its (m+1)st effective birth, say with l
deaths before then. It has at most k+2(m+1) jumps, and its
probability is at most \(t^l\) for 0<t≤1/4, since deaths
contribute at most t and births at most one. Its current
count is \(k+m+1-l\). Irrespective of marks, the remaining
probability of eventual extinction is at most
\((4t)^{k+m+1-l}\) by the
[Liggett–Steif product domination bound](https://arxiv.org/pdf/math/0504530#page=9)
valid at λ≥2. The tail is therefore \(O_{k,m}(t^{k+m+1})\)
after summing over all such finite prefixes; the bound on
their number only needs a current-count bound, not any
upper bound on the spatial span of the initial shape.
Mark factors are at most one, so the error is uniform on the
real marker cube. This proves an actual fixed-order expansion
of \(u_A\) with polynomial coefficients of total degree at most
their order. Since \(C(A)>0\), the same assertion about marker
degrees holds for the coefficients of
\[
L_A(t;z)=\log(u_A/C(A)).
\]
Here \(L_A\) has constant term zero; its finite expansion follows
from the ordinary Taylor polynomial of log near 1. No
convergence of the all-orders formal series is asserted.

Equivalently let \(f_j(A)=[t^j]u_A\) in this fixed-order sense.
The exact first-step relation gives
\[
 R(A) f_j(A)=\sum_{i\in A}f_j(A\setminus i)
   +\tfrac12\sum_{x\notin A}n_A(x)\,z_x f_{j-1}(A\cup x)
   -|A| f_{j-1}(A).
\tag{1}
\]
For an unmarked site put \(z_x=1\) and for j=0 use \(f_{-1}=0\).
At the empty set \(f_0=1\) and \(f_j=0\) for j>0.
R(A) and \(n_A(x)\) refer to the current set.
This finite recursion is well-founded by increasing (j,|A|)
lexicographically; a call reducing j can increase |A| by at most
one. It includes the
[explicit first-order gap decomposition](../catalan-first-correction/proof.md).

## 2. A zero marker cuts the line exactly

If x was initially vacant and \(z_x=0\), any path that ever
enters x contributes zero. Until a forbidden entry, the two
half-lines strictly to the left and strictly to the right of x
evolve independently, with any attempted effective birth into x
treated as failure on the corresponding side. Their recovery
clocks and outgoing arrow clocks are disjoint; only the
destination of two forbidden arrows can coincide. Successful
paths on each side stay on their side, since no nearest-neighbor
arrow can jump over x. With the same marks retained on each half,
\[
g(A;z,t)\big|_{z_x=0}
 =g(A\cap(-\infty,x-1];z,t)\big|_{z_x=0}\,
  g(A\cap[x+1,\infty);z,t)\big|_{z_x=0}.
\tag{2}
\]
Each factor is the same weighted process on the full line
started from only its corresponding side; under the zero
marker its other side remains empty. Combined extinction in
finite time is equivalent to both successful extinctions and
all weights multiply. The factors \(t^{-|A|}\) and \(C(A)\)
also split multiplicatively. Thus \(L_A\) splits additively
when any such x has its marker set to zero. This is an identity
of coefficient polynomials, because it holds on the whole real
marker face and the asymptotic coefficients are unique.

## 3. A gap-budget locality theorem

Order the occupied runs \(R_1,\dots,R_s\) of the fixed set.
Let \(L_{ij}\) denote the log series for the subshape retaining
runs i through j, with an empty subshape contributing zero
and the marker convention unchanged. The connected interval
increment is \(L_{ii}\) for i=j, and for i<j is
\[
 \Phi_{ij}=L_{ij}-L_{i+1,j}-L_{i,j-1}+L_{i+1,j-1}.
\]
Then \(L_A=\sum_{1\le i\le j\le s}\Phi_{ij}\) by telescoping.
For any chosen i<j, mark every initially vacant site in the
internal gaps between runs i and j (set any other markers to
one for this calculation). At a zero marker of any such x,
(2) separates the first and last runs of the block. The left
summands cancel on removing the rightmost run and the right
summands cancel on removing the leftmost run, also when one
of the resulting half-shapes is empty. Thus every coefficient
of \(\Phi_{ij}\) vanishes upon setting any one internal gap
marker to zero. Over real polynomials, this means divisibility
by the product of *all* those marker variables. Since the
coefficient at order m has degree at most m,
\[
 [t^m]\Phi_{ij}=0
 \quad\text{whenever the sum of the internal gap lengths is greater than m}.
\tag{3}
\]
In particular no connected block of more than m+1 occupied runs
contributes at order m. Setting all the markers back to one
keeps the vanishing conclusion for the actual extinction
expansion. Internal wider gaps are not replaced by just their
number; every individual bridging vacancy costs a unit of the
birth budget.

Equation (3) is an exact fixed-order sparseness fact about the
logarithm. It does not assert that the raw coefficients factor
in the presence of interacting gaps, that the series converges,
that errors are uniform for growing starting cardinality, or
that any critical rate changes. No physical propagation or
external review claim is made.
