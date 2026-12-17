# Exact second-order corrections for all fixed interval lengths and orders

For the abstract symmetric nearest-neighbor line put \(t=1/(2\lambda)\),
let \(a_n\) be the extinction probability from the length-n interval,
and let \(C_n\) be the Catalan numbers. The complete second-order term
of \(t^{-n}a_n\) is
\[
[t^2]t^{-n}a_n
  =\frac{(n^2-29n-24)C_n+8C_{n+2}-4C_{n+3}+2C_{n+4}}{8}.
\]
Here and in [the proof](proof.md), coefficient notation means a
fixed-order asymptotic expansion, not a convergent Taylor series.
The normalized \((d+1)\times(d+1)\) Hankel determinant's
second-order coefficient is also explicit, at each fixed d.

~~~sh
sha256sum -c SHA256SUMS
python3 -B audit.py | diff -u checks.txt -
~~~

The replay uses Python with SymPy for the rational-function
identity, and independent standard-library rational shape and
determinant checks. This is not a statement about a growing n,d,
a critical rate, or physical propagation.
