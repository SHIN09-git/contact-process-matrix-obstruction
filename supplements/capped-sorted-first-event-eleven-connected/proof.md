# First visible at eleventh order on connected regular graphs

There exist two connected simple 70-regular graphs on 122 vertices
whose sorted first-removal conditional densities (common positive
removal clock, unit bidirectional activation on edges, initially
full, vacant at the cap) have identical cap Taylor coefficients
through degree ten and first differ at degree eleven. Every
one-gap tied boundary still agrees through eleven. Two gaps
suffice. For fixed clock their conditional squared Hellinger
distance is Theta(T^22) as T tends to zero. This concerns the
stated abstract finite model, not continuous observations of all
moves.

## Four explicit finite ingredients

Let B_i (i=0,...,3 in systems.txt order) be the intersection graph
of the 35 triples in row i. The independent Python check validates
the Steiner axiom (each pair of symbols occurs exactly once), the
adjacencies, degree 18 and nine common neighbors for every distinct
vertex pair. Thus these are strongly regular with parameters
(35,18,9,9). Build U=B_1 disjoint-union B_2 and V=B_0 disjoint-union
B_3. For each join U and V to a new independent set I of 52
vertices, adding every cross edge. In the two resulting graphs
X and Y, an old vertex has degree 18+52=70 and a new one degree
70, and all vertices communicate via the cross edges.

Use the following counts of noninduced, unlabeled edge-set copies,
each counted once for its vertex/edge set even if extra host edges
are present:

* Up through nine edges, all minimum-degree-three simple cores:
  K4, K5 minus a disjoint two-edge matching, K5 minus an edge,
  K3,3 and the triangular prism. The degree sum limits support
  to six. A six-vertex cubic graph with a triangle has a second
  triangle and cross matching (the remaining 3-subgraph has three
  edges), and the triangle-free case forces K3,3 by considering
  the neighbor triple of one vertex.
* At ten edges, K5 and six-vertex cores whose complements have
  maximum degree two and five edges: P6, C5 plus singleton,
  C4 plus an edge, C3 plus P3.
* At eleven edges on six vertices, the complements with
  four edges and maximum degree two: P5 plus singleton,
  P4 plus edge, P3 plus P3, C4 plus two singletons, and C3
  plus edge and singleton.
* At eleven edges on seven vertices, all minimum-degree-three
  masks have degrees 4,3,3,3,3,3,3. Count both their total and
  their sum weighted by number of triangles.

Each of these cores is connected: two min-degree-three components
would need at least eight vertices. There is no other such core
through eleven edges, by the degree sum and complement cases.
In six.txt the columns after the row and the constant 1 are,
in order, K4, K5 minus matching, K5 minus edge, K3,3, K5, prism,
then the four and five six-vertex types above. Python replay
checks their columnwise sums agree for rows 1+2 and 0+3.
For the seven-vertex family the results in seven.txt give equal
totals (36,117,360 for both) but triangle-weighted sums
92,781,026 and 92,781,012, respectively.

The C++ programs do not sample subgraphs. For six- and seven-core
columns they enumerate every labeled mask on that support, set
its type/weight if eligible, and apply Boolean subset zeta
transform. On a host induced mask the transformed value is exactly
the sum over its compatible submasks. Sum over all increasing
vertex tuples. The smaller core formulas in six.cpp count
triangles with common-neighbor choices (K5 minus one, divided
by three), an edge with common adjacent pair (K4, divided by six),
an ordered-by-index 5-clique through its least pair (K5), a pivot
and a 4-cycle split into opposite pairs (K5 minus matching,
divided by two), two common sides of a 3-by-3 complete bipartite
edge set (K3,3, divided by two), and two triangles with a disjoint
cross matching (prism). All statements used below involve only
the recorded counts, not the process of finding the four rows.

## Transfer from the cores to graph motifs

For any source graph F, write hom(F,B) for its ordinary graph
homomorphism count. In the strongly regular family a degree-zero
source vertex contributes factor 35, degree one contributes factor
18, and degree two contributes a matrix entry of
A^2 = 9 I + 9 J. These replacements remove edges; equality of
the two neighboring images contracts them, collapses any repeated
edge and gives zero if a loop is forced. Components factor.
Thus counts of connected F with a given edge bound reduce
to polynomials in core counts. More specifically, for connected
F the degree-two removal via J may split the source into two
components, but with at most eleven edges a resulting product
cannot contain two minimum-degree-three cores: each would need
at least six edges. Consequently each connected F with at most
eleven edges reduces to an affine-linear combination of these
core counts (constants depend only on the common SRG parameters).
Any reducible F uses strictly lower-edge cores. One may alternatively
derive the affine-linearity inductively keeping the total edge
budget for all components.

This last detail permits adding row counts across B_i. A connected
source maps to only one summand in a disjoint union, so U and V
have identical hom counts for all connected sources through degree
ten. By component factorization this holds for arbitrary sources.
At degree eleven any hom difference comes only from seven-vertex
cores, each an automorphism factor times its noninduced count
difference. Every proper quotient of a seven-vertex core has at
most six vertices, where the full eleven-edge counts agree, so its
injective noninduced count difference is unchanged. All claims
also apply to larger reducible sources: for hom they reduce to
at most ten edges, and injective counts follow by partition
inclusion-exclusion. At order eleven such proper quotients may
be seven-vertex cores; distinct-edge noninduced counts for an
induced early-set statistic can instead be handled with the
hom expansion as detailed below.

Joining to I preserves all hom and injective counts through
degree ten. Indeed, split vertices of the source by whether
their images lie in the old side or I, discard assignments
forcing an edge within I, and observe that every cross edge
is automatic. Factors on I depend only on 52; on the old side
they require only the internal edges. This argument works directly
for injective counts as well. For an eleven-edge source with
no isolated vertices, any placement meeting I either contributes
zero or uses at most ten old edges. Thus all its injective count
differences are unchanged after adjoining I.

We also use a stronger fact for an arbitrary reducible
eleven-edge motif: in the two disjoint unions its injective
count difference need not vanish individually (quotients can be
cores). In the single- and two-gap projections below we sum such
differences using the following equivalent alternative: expand
each distinct-edge count in hom counts by partition inversion.
For a quotient with eleven edges only partitions that do not
merge two distinct edges contribute new degree-eleven terms.
When the source motif has more than seven vertices these
partitions may indeed be nontrivial; their contributions are
graded by the quotient below. For supports at most seven,
a proper quotient falls below seven vertices, so no such new
degree-eleven difference occurs.

## One-gap cancellation and first two-gap distinction

After division by the all-at-cap reference, degree k chronological
density coefficients are symmetric orbit averages of generator
monomials of adjacency degree at most k. Each marked first
removal carries the same common rate, and the all-at-cap
unconditioned reference is graph-independent. Any extra activation
requires an extra unmarked removal to end vacant, so only histories
without extra changes can contribute eleven distinct edge factors
at order eleven. The compensated diagonal for a vacant set S is
a common function of its size plus twice the number of edges
inside S, by regularity. Up through degree ten all its orbit
averages, including ones with extra transitions, agree by motif
count equality.

For a one-gap boundary with k tied early vertices the possible
order-eleven difference is therefore a constant multiple of
the expected number of eleven-edge subsets contained in a
uniform k-set. This is a polynomial combination of the totals
of eleven-edge subsets by support size. Those totals agree on
U,V, as we now check without assuming injective equality for
individual reducible sources. In the partition-inversion expansion
of the support-size total, the coefficient of any hom(F,B)
with seven-vertex eleven-edge simple F depends only on the
number of original vertices and on seven and eleven, not on
the shape of F: choose the sizes of its seven split blocks, then
one pair of preimages per edge, with original isolated vertices
excluded. Before excluding isolated vertices the factor is
the product of block sizes to the vertex degrees of F. Exclusion
can be done by inclusion-exclusion on original vertices, giving
the same kind of products on shrunk blocks. Summing over block
sizes and all positions makes this factor depend only on the
degree multiset. Here all seven-core F have the same multiset
(4,3,3,3,3,3,3), so equal aggregate noninduced core counts imply
the required cancellation. All other hom differences vanish.
For X,Y the same proof applies: an eleven-edge core placement
meeting I lacks an old edge and contributes no difference; an
eleven-edge reducible hom difference also remains what it was
on U,V, by the same argument and the absence of isolated vertices.
Hence every one-gap boundary agrees through eleven.

For a separating two-gap boundary take first three tied
removals, wait sigma*T, then four more tied removals, wait tau*T,
and remove the rest at cap, allowing unused time before the first
removals. In the relative coefficient of T^11 sigma^3 tau^8,
the only possibly distinct selections are eleven distinct edges.
The first three edges must be the triangle on the first triple.
The whole motif fits in seven vertices. If it has smaller support,
is reducible, or is a proper quotient on at most six vertices,
its counts agree. For a seven-core, its weight is exactly the
number of triangles in it: choose the first three out of the
seven old vacant labels to be one of those triangles; the last
eight edges are then determined. The power-series factorials
cancel the orderings of the edge choices. Thus the difference is
exactly

    2^11 * 14 / [binom(122,7) binom(7,3)].

It is nonzero. Normalizing the conditional density cannot remove
the resulting nonconstant term: the relative density difference
is zero at all-at-cap and the degree-eleven polynomial has just
been shown nonzero on a two-dimensional boundary with
independent sigma,tau. Its continuous analytic extension is
nonconstant on the full ordered time simplex too. The common
leading conditional density is a strictly positive constant on
this simplex after scaling by T, and the expansions are uniform
there, so the square-root density difference has order T^11
in L2 with nonzero coefficient. Squared Hellinger has the stated
order.

## Replay

With standard-library Python and a C++20 compiler, from this directory:

    python verify.py | diff -u design.txt -
    g++ -O3 -std=c++20 six.cpp -o /tmp/ar4-eleven-six
    g++ -O3 -std=c++20 seven.cpp -o /tmp/ar4-eleven-seven
    /tmp/ar4-eleven-six < systems.txt | sed 's/ *$//' | diff -u six.txt -
    /tmp/ar4-eleven-seven < systems.txt | diff -u seven.txt -
    python audit.py | diff -u audits.txt -
