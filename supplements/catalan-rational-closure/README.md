# All fixed high-rate coefficients live in the Catalan quadratic field

For each fixed order m, the generating function over contiguous
interval lengths of \([t^m]t^{-n}a_n\) is a rational function
of \(\sqrt{1-4x}\). More generally this holds for the appropriate
finite, weighted connected run profiles. The statement is about
generating functions of the fixed-order asymptotic coefficients
of the abstract nearest-neighbor line model, not convergence
of the complete series in t.

[Proof](proof.md). The finite transition controls replay with
Python's standard library:

~~~sh
sha256sum -c SHA256SUMS
python3 -B audit.py | diff -u checks.txt -
~~~
