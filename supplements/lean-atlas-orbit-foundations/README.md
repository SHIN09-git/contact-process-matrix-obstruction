# Lean foundations for the finite sorted-observation atlas
The [public six-vertex atlas](https://github.com/SHIN09-git/contact-process-matrix-obstruction/commit/63e272c2d9e331d5be383428b5c1ad1f7be41ccb)
uses a verified exhaustive C++ computation. This file proves an independent
abstract lemma: a finite scan selects exactly one representative of each
correctly decided equivalence class, and any invariant signature injective
on those representatives is complete over the supplied universe. It also
proves reflexivity, symmetry and transitivity for adjacency-preserving
bijections of finite graphs (indeed for any common label type).

This does not certify that the actual C++ scan visits all binary masks or
implements the checked representative relation; it does not kernel-replay
the 1,540,944 representatives or validate the product of exact conditional
density calculations. It gives the finite reduction, not the atlas theorem.

Run lake env lean Atlas.lean with official Lean 4.24.0. Standard axioms
are recorded per theorem in axioms.txt; no native proof oracle.
