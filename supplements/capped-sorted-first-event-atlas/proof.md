# Six-vertex atlas and minimum unweighted collision size at unit clocks

Consider every loopless directed graph, allowing opposite arcs
independently, at unit edge and unit vertex-removal rates. Initially
all n vertices are occupied. At a positive cap T condition on vacancy
and observe only the sorted first-removal fractions. For n<=6, the
exact sorted conditional laws are all distinct between nonisomorphic
graphs, for **every individual positive T**. At n=7 there is a
collision: the two nonisomorphic regular modulo-7 tournaments with
outgoing difference sets {1,2,4} and {1,2,3} are indistinguishable.
Thus seven is the minimum even among all loopless directed graphs
under the fixed unit rates, not just among tournaments. The
obstruction at n=7 holds at any common positive removal rate;
the minimum size assertion persists for all common positive
removal rates except possibly finitely many.

## From exact equal density to a single observable non-equality certificate

For states (S,P), P subset S, let S be the occupied set and P the
never-removed labels. Let X hold P fixed, advance ordinary moves,
and kill attempts to remove one of P (diagonal retained, no
off-diagonal); add n I for removal-reference compensation. Let Y
sum unweighted prescribed removals of i in P, deleting i from
both S and P. The common product of vertex clocks cancels after
division by the all-at-cap density. Its unconditioned numerator is
positive and graph-independent at unit rates, since all vertices wait
occupied until the cap. The conditioned density itself also divides
by the graph-dependent vacancy probability, which cancels in the
within-graph ratio. For initial row a at (V,V)
and final column b at (empty,empty), the exact ratio of conditional
sorted density to its all-at-cap value is

    a exp(h_0 X) Y exp(h_1 X) Y ... Y exp(h_n X) b / n!.

The gap h_0 before first removal drops out because aX=0
(full-occupancy waiting cancels). Hence at any fixed positive T,
h_1,...,h_n vary over an open set (positive with sum<T);
equality of exact conditional laws implies equality of the ratios
by continuity, then equality of every coefficient of their
entire gap series. Conversely equality of that series implies the
conditional laws agree for all caps. The coefficient after
multiplying by known n! and by gap factorials is the integer

    aY X^q1 Y ... Y X^qn b.

Thus any inequality in these integer arrays proves inequality of
the exact laws at every fixed T, even if the observed raw
certificate is a function of many array entries. This argument
does not claim finite-sample distinguishability or evaluation
of arbitrary derivative values from noisy data.

## Atlas n=6: one exact ring certificate

Represent a labeled directed graph by a 30-bit mask in lexicographic
ordered arc order. Scan all 2^30 masks while maintaining a seen
bitset. For the first unseen mask, generate all 6! label permutations.
For each permutation the mask transform maps bit (i,j) to bit
(p(i),p(j)); the four byte-index tables implement its disjoint
bitwise OR by looking up each group of eight arc bits. Mark that
entire orbit. Therefore a mask is retained iff it is the smallest
integer in its isomorphism class; no probability or comparison
of fingerprints is used for orbit deduplication. The run retained
1,540,944 distinct orbits. Independently burnside.py verifies this:
for each vertex permutation, count its cycles on the ordered arcs,
and it fixes exactly 2^(number of arc cycles) masks. Average over
the n! permutations; this separately gives the atlas size.

For each retained graph compute in the exact ring Z/(2^64) the scalar

    aY P_1(X) Y P_2(X) Y ... Y P_6(X) b,

where each P_j is one fixed degree-three polynomial. The
deterministic bit mixer merely picks its ring coefficients;
it carries no assumption of randomness. Explicit coefficients
are the mix values of 313+113(j−1)+19q for q=0,1,2,3.
This expression is the same weighted sum, for every graph, of
raw gap words with 0<=q_j<=3, hence total cap order <=18.
If the true laws coincide all corresponding integers coincide
and so must their scalars in this exact ring. Unsigned C++
uint64_t conversion and arithmetic implement that ring by definition;
all initial rates and signed diagonals are converted in it.
The code advances by pending-cardinality layers. For each pending
mask it repeatedly applies X to occupancy rows, forms the
polynomial linear combination, then applies the next Y and merges
identical pending masks by addition (linearity). This is just the
matrix expression above and uses no truncation of state transitions.
Every one of the 1,540,944 retained classes had a **different**
recorded scalar. No use is made of a putative collision to infer
equivalence. In particular some raw degree<=18 word differs for
every pair. A second candidate-refinement route is in the code
but did not run on any nontrivial bucket.

## Atlases n<=5 and replay

For n<=5 the direct orbit enumeration is the same in principle,
without the byte-table optimization. The exact modular fingerprints
there are rational gap-series values in F_1000003: replace each
exp(h_j X) by (I-eta_j X)^(-1), since the generating series of the
integer raw words uses these resolvents. Each pending-mask block is
solved by modular Gaussian elimination. Any trial with a singular
block in **any** orbit is discarded globally; the four logged trials
were all safe. If two laws were equal their formal series, and thus
their rational functions, would be equal over Q. On reducing
denominator-cleared polynomial identities mod the prime, evaluable
denominators remain invertible and all safe-trial values must match.
All classes' vectors are distinct. Independent Burnside counts
are 1,3,16,218,9608,1540944 for n=1,...,6.

For reproduction use the supplied standalone C++20 sources and one
standard-library Python script:

    g++ -std=c++20 -O3 atlas5.cpp -o /tmp/sorted-atlas5
    g++ -std=c++20 -O3 atlas6.cpp -o /tmp/sorted-atlas6
    /tmp/sorted-atlas5 | diff -u atlas5.txt -
    /tmp/sorted-atlas6 | diff -u atlas6.txt -
    python burnside.py | diff -u burnside.txt -

The largest bitset is 2^30 bits (~128 MiB) plus a 1.54M-entry vector
of fixed size records. The recorded run uses one ordinary local CPU
core and no nonstandard library or external dataset. Lower-level
runtime is not part of the mathematical claim.

## The first collision and the common-clock qualifier

For a regular tournament on an odd vertex count, every vertex has
indegree (n−1)/2, and the total active rate towards a vacant subset
V is exactly |S||V|/2 by subtracting the unique arc of each internal
pair of V from its incoming total. Together with common positive
clock r, both ordinary and first-removal totals depend only on
(|S|,|P|); the corresponding two-dimensional counting chain is
exactly lumpable and its P jumps and vacancy determine the sorted
conditional observations at every cap. The two stated modulo-7
tournaments are not isomorphic: {1,2,4} has exactly one common
out-neighbor for every distinct vertex pair, whereas {1,2,3}
gives two common out-neighbors to vertices 0 and 1.

For each pair of distinct n<=6 graph classes, at unit death clock
at least one raw Taylor word differs. Giving all vertices a
symbolic common death clock r makes that difference a polynomial
in r, nonzero at r=1 and therefore with finitely many roots.
There are finitely many pairs, so at every positive common rate
outside a finite exceptional set no collision below seven can
occur. This does not certify which rates other than one are
outside that set. The common clock itself can be read from the
one-early ratio's sole positive exponent; this observation alone
does not remove possible exceptional same-r collisions.
