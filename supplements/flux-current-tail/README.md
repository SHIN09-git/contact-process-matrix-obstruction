# A stronger polynomial upper bound on the true vacancy tail

For a nontrivial upper law of the abstract translation-invariant line
process with summable rates and finite first jump moment, suppose the
contiguous vacancy exponential rate is r<1. Telescoping stationary
currents across occupancy levels improves the finite-gap comparison:
the exponential cost of permitting a gap of length k between two
vacant flanks is bounded by a polynomial in k times ((1+L)/2)^k,
where L is the total outgoing rate.

In particular the true normalized contiguous vacancy probability
a_n/r^n has upper bound n^(-delta) times a power of log n, with
delta = -log(r)/log((1+L)/2). The earlier denominator was
log(max(1+L,J)), where J is the first jump moment. Neither estimate
is an asymptotic equality. This note concerns the fixed-rate
abstract stochastic model, not a critical-rate calculation.

~~~sh
sha256sum -c SHA256SUMS
python3 -B audit.py | diff -u checks.txt -
~~~
