# Exact all-order gap locality for the high-rate expansion

For every finite starting shape, the fixed-order asymptotic
expansion of its normalized extinction probability can be
computed by a finite birth-count recursion. In the logarithm,
a connected block of occupied runs contributes at order m
only if its **total number of internal vacant sites is at most m**.
The proof marks births into individual vacancy sites and uses
exact factorization when even one bridging mark is set to zero.

[Proof](proof.md) and [exact small controls](audit.py) concern
the abstract symmetric nearest-neighbor line. This is fixed-order
locality, not analyticity in the rate, a uniform remainder on
growing intervals, or a critical-value result.

~~~sh
sha256sum -c SHA256SUMS
python3 audit.py | diff -u checks.txt -
~~~
