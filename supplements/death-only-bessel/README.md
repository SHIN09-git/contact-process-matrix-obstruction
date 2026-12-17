# A Bessel lower bound for the interval extinction exponent

In the abstract symmetric nearest-neighbor line, the probability
of extinction *before any effective birth* from a length-n
interval has an exact positive moment expansion using inverse
squares of Bessel zeros. This yields an explicit, strictly lower
comparison for the actual interval extinction exponent in the
supercritical regime. At high rates its comparison to the upper
bound has relative error at most order \(\lambda^{-2/3}\).

[Proof and conventions](proof.md). This does not identify the
actual correction exponent, the true finite-rate extinction
sequence, or a critical rate.

~~~sh
sha256sum -c SHA256SUMS
python3 audit.py | diff -u checks.txt -
~~~
