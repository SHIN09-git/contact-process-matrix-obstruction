# Lean foundations for the eleventh-order graph example

This separate certificate formalizes the exact input graph properties for the
[eleventh-order sorted observation result](https://github.com/SHIN09-git/contact-process-matrix-obstruction/commit/af0bc48411696242302279b72896fdbb7ef82aab).
It does not formalize the full theorem. The source uses four Steiner triple systems;
the original four rows are copied in systems.txt and verify-source.py checks the
literal Lean table against them.

- The Lean kernel checks every Steiner symbol pair and the actual intersection
  graph properties: simple symmetric adjacency, degree 18 and nine common
  neighbors for every distinct pair on 35 vertices.
- Taking the disjoint union and adjoining 52 independent vertices by all cross
  edges gives the two stated 122-vertex simple undirected graphs, each regular
  of degree 70 and connected. The Lean proof provides a path of at most two edges.
- Zeta.lean certifies that a recursively specified Boolean subset-zeta sweep
  equals summation over exactly the distinct submasks. This is a general
  combinatorial identity, not a verification of the original C++ implementation,
  its recorded totals, or the eleven-order observation calculation.

Run: sh verify.sh with official Lean 4.24.0 and Python 3. No Mathlib or downloads
are needed after installing Lean. The Python check matches input data; it is not
trusted as a Lean proof of graph properties. The finite checks use kernel decide.
Axiom output is recorded in axioms.txt. The degree-eleven cancellation, Hellinger
rate, and the six-/seven-core enumeration remain unformalized.
