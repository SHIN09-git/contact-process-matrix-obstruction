# The exact third fixed-order interval coefficient

For the normalized extinction probabilities of the abstract
symmetric nearest-neighbor line, the third coefficient's generating
function is given explicitly as a rational function of
\(s=\sqrt{1-4x}\). Unlike its first two predecessors, it is *not*
the Catalan sequence multiplied by any fixed rational function of
the interval length, even eventually. The difference is an actual
pole on the second square-root sheet.

See [proof.md](proof.md). Exact verification checks four weighted
length slices, seven reflection-reduced third-order profile equations,
and independent finite recursion controls. These are genuine
fixed-order coefficients, not uniform high-rate asymptotics in
the interval length or critical-rate statements.

~~~sh
sha256sum -c SHA256SUMS
python3 -B audit.py | diff -u checks.txt -
~~~
