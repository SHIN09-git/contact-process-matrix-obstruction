# The exact first high-rate correction to every contiguous interval moment

Write \(t=1/(2\lambda)\), \(C_n\) for Catalan numbers, and \(a_n\)
for the abstract symmetric nearest-neighbor line extinction
probability from n consecutive initially occupied sites.
For each fixed n we obtain
\[
 t^{-n}a_n=C_n+
       \frac{t}{2}\,[C_{n+2}-(n+2)C_n]+O_n(t^2).
\]
For the normalized consecutive Hankel block with indices 0 through
d, its determinant is consequently
\(1+t\,d(3-d)/2+O_d(t^2)\).
These are fixed-order, high-rate expansions with a rigorous
remainder, not estimates for n growing with the rate or for a
critical rate.

See [the derivation](proof.md). Replay exact recurrences, gap
decompositions and determinant derivatives:

~~~sh
sha256sum -c SHA256SUMS
python3 audit.py | diff -u checks.txt -
~~~
