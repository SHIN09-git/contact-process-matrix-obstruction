# Removing the nearest-neighbor assumption

The finite-dimensional obstruction to a fixed padded avoidance certificate
extends from kernels with a positive nearest-neighbor rate to directed
translation-invariant kernels on the abstract integer lattice whose positive
offsets have gcd 1 and finite absolute first moment. This allows all
nearest-neighbor rates to vanish. The new ingredient is a uniform finite
padding construction, not a claim that a seed can reach everything in its
original unpadded box.

See [proof.md](proof.md). Run python3 audit.py for a small exact arithmetic
and finite-graph stress test of the path construction; the general theorem
is proved in the text, not by that finite test. No survival threshold,
infinite-first-moment kernel, or external peer review is claimed.
