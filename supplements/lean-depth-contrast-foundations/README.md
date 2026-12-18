# Lean lemmas for the arbitrary-depth first-recovery construction
This certificate isolates two general parts of the [public labeled all-depth result](https://github.com/SHIN09-git/contact-process-matrix-obstruction/commit/749b59ab2314c6e602bc795391b9513befb8b695). It contains no unreleased result.
A skew perturbation with zero row sum on its class has zero signed cut
between any two lists partitioning that class. An extra-removal step
aggregates weighted contrasts with factor q−1 and preserves the weak
sign; exposing another peeled label reverses the sign in the specified
affine contrast. These are exact combinatorial algebra statements over
arbitrary finite label lists, not just values for the seven tested depths.

They do not prove that all observation words are exhausted, that the
matching formula contains all numerical words, or that the full
sorted/normalized finite-graph observation theorem holds. The original
theorem is about labeled observations; no sorted-law extension is claimed.
Run sh verify.sh with official Lean 4.24.0. Tournament.lean is a verbatim
dependency from the previously released Lean certificate.
