# Finite exact reconstruction despite infinite jump support

The directed weights at any requested **finite collection of distances**
are exactly recoverable from a finite, kernel-dependent set of oriented
third-jet probes and unsigned first-jet probes, whenever the abstract
integer-lattice kernel is nonnegative and summable with infinite
support. The stopping radius can be found by rank tests on prefix data
in exact arithmetic, with no seed-bound or known tail model. There is
no uniform stopping radius or noise guarantee over the whole class.

This strengthens the countable-data identifiability statement in
[the tail-inverse note](../capped-infinite-support-inverse/proof.md):
the key step is to prove homogeneous uniqueness even without the
a priori boundedness constraint on the signed unknowns.

`python3 -B audit.py | diff -u checks.txt -`
