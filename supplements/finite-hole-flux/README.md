# Finite vacant-flank inequality and a quantitative prefactor bound

A stationary flow argument bounds the probability of a nonempty
middle interval conditional on two vacant flanks, including when
the middle interval grows with the flank lengths. For the symmetric
nearest-neighbor line at every fixed supercritical rate, this implies
\(a_n/r^n \le C_\lambda(\log n/n)^\delta\) for all sufficiently
large n, with \(\delta=-\log r/\log(1+2\lambda)>0\), where
r is the actual exponential rate. This is an upper bound, not the
asymptotic prefactor.

The argument also gives infinite contiguous Hankel rank for
nontrivial upper laws of directed kernels with a subpolynomial
truncated seam rate (including finite first moment), without a
gcd condition. That conclusion is about the stationary interval
vacancy sequence, not the more general padded-certificate class.

See [proof.md](proof.md). It does not rely on the two-sided limit
in [the independent qualitative proof](../contiguous-infinite-rank/proof.md).
All statements concern an abstract lattice process, not thresholds
or actual propagation.

~~~sh
sha256sum -c SHA256SUMS
python3 audit.py | diff -u checks.txt -
~~~
