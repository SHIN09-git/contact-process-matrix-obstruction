# Certified fixed-time roots by finite path matrices

Partition the explicit path-space transfer kernel and bound it
entrywise above and below. Positive finite matrices then give rigorous
enclosures of the actual abstract spatial root, converging under
refinement. The included one-sided example uses exact rational
exponential bounds and Collatz inequalities, no floating-point
eigensolver or Monte Carlo.

At right rate 1, left rate 0, the certified bounds are
0.212726 <= r_(1/4) <= 0.214008 and
0.366491 <= r_(1/2) <= 0.373787.
These are finite-time roots, not estimates of the eventual root.

~~~sh
sha256sum -c SHA256SUMS
python3 -B audit.py | diff -u checks.txt -
~~~
