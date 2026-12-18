# Exponentially many unweighted tournaments invisible to sorted observations

For every odd n, all regular tournaments on n labeled vertices,
with a unit activation rate on each tournament arc and a common
positive removal clock r, induce exactly the same law for the
sorted first-removal times and endpoint vacancy, for every cap.
There are nonisomorphic such tournaments already at n=7,
and exponentially many in n² along n congruent to 3 modulo 6,
even separated by a fixed positive normalized orientation edit
distance modulo relabeling. This is an abstract finite-chain
nonidentifiability statement; no observation noise is needed.

## Exact invariance by a lumped process

Let S be the occupied set and P the set never removed, so P⊆S.
With common removal clock r, the aggregate ordinary removal rate
of previously removed vertices is r(|S|-|P|) and rate of an observed
first removal is r|P|. For a regular tournament of odd n the indegree
of each vertex is (n−1)/2. Thus the total active rate from S into
its complement V is

    |V|(n−1)/2 − binom(|V|,2) = |S||V|/2.

Indeed each unordered pair within V contains exactly one arc,
which has to be subtracted from the incoming total of V.
An activation increases |S| by one and leaves |P| unchanged.
Consequently the projection (|S|,|P|) is a Markov chain with
identical generator for every regular tournament (all full states
having the same count pair have equal rates into each destination
count block). Sorted first-removal times are precisely the
successive downward jump times of |P|, and endpoint vacancy is
|S|=0. Their joint laws and the positive-probability conditional
laws coincide for all caps. One may even give the observer the
entire projected count path without distinguishing these graphs.

## Small explicit pair

Take vertices modulo 7 and arc i→j if j−i belongs to either
D={1,2,4} or D'={1,2,3} modulo 7. Each is a regular tournament.
In the first every distinct pair of vertices has one common
out-neighbor, since each nonzero residue occurs exactly once as an
ordered difference of two distinct elements of D. In the second,
vertices 0 and 1 have two common out-neighbors (2 and 3).
Thus they are nonisomorphic despite equality of the sorted laws.
For n=1,3 there is only one regular tournament. For n=5 fix any v,
name its out-neighbors a,b with a→b and its in-neighbors c,d
with c→d. Regular outdegree two forces b→c,d, then a→c and d→a,
which fixes all arcs. This proves n=7 is minimal for this
unweighted regular tournament obstruction.

## Large family and edit separation

Take n=3k, k odd. Partition into k labeled triples and orient
each triple cyclically. On the set of k triples fix a regular
tournament (e.g. a cyclic one). Between each unordered pair,
the favored triple sends all arcs to the other except those of one
arbitrarily chosen perfect matching in the bipartite 3×3 grid,
which point back. Every vertex has internal outdegree 1 and gets
2 outgoing arcs to each of (k−1)/2 favored neighboring triples
and 1 to each of the other (k−1)/2. Thus all n-vertex tournaments
constructed are regular. The six independent matching choices
per unordered triple pair give 6^(k(k−1)/2) distinct labeled
tournaments, at least this number divided by n! nonisomorphic.

Let m=binom(n,2) and measure distance between isomorphism classes
by the minimum labeled orientation Hamming distance over all
vertex permutations, divided by m. For a fixed orientation,
labeled radius floor(m/50) contains at most
sum_{j<=m/50} binom(m,j) <= exp(m h(1/50))
tournaments, where h(p)=-p log p−(1-p)log(1-p). The bound follows
by comparing with the binomial generating function at p/(1-p),
or the elementary entropy inequality. A ball modulo permutations
contains at most n! times this amount in labeled coordinates.
Greedy packing within the constructed family therefore produces
at least

    6^(k(k−1)/2) / [ n! exp(m h(1/50)) ]

classes with pairwise normalized distance greater than floor(m/50)/m.
This is exp(c n²−O(n log n)) for a positive c, since
h(1/50)/2< (log 50+1)/100 < (log 6)/18.
Every graph in the packing yields the same observations. Hence
even arbitrary many independent conditional samples cannot resolve
the class: under the uniform packing prior, exact classification
probability is at most the reciprocal packing size. Under the
distance loss, any two sufficiently separated members also give a
positive constant minimax lower bound by the triangle inequality.
