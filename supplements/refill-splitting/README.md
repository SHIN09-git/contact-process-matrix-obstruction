# Improving the high-rate exponent comparison by a refill branch

A rigorously disjoint subset of successful extinction trajectories
may refill the most recently removed site immediately, rather
than always splitting permanently at each recovery. The resulting
interval recursion improves the first Airy-constant upper bound on
the relative high-rate deficit of the true interval exponent:
\[
\limsup_{t\downarrow0}
  \frac{1-r(t)/(4t)}{t^{2/3}}
\le |\mathrm{AiZero}_1|,\qquad t=1/(2\lambda).
\]
This is an upper bound on a deficit, not the actual asymptotic
coefficient or exponent. See [proof.md](proof.md). No survival-rate
threshold or physical propagation conclusion is drawn.

~~~sh
sha256sum -c SHA256SUMS
python3 audit.py | diff -u checks.txt -
~~~
