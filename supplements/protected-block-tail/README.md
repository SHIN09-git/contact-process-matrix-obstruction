# True vacancy tails lose at least almost one inverse power

For the abstract translation-invariant line process with unit recoveries
and finite first moment of jump rates, let a_n be the contiguous upper
vacancy probability and r its exponential root. If r<1, then for every
epsilon>0 the true normalized probability a_n/r^n is bounded by a
constant times n^(-1+epsilon). This is an upper bound at fixed rates, not
a matching lower bound or the assertion of an exact power-law asymptotic.

The proof first identifies r as the supremal root of probabilities of
extinction in a finite block before any outbound arrow from an occupied
site. Independent blocks and a stationary occupation-time comparison then
bound what can occur in a gap between vacant flanks. Fix the comparison
block length before sending n to infinity.

~~~sh
sha256sum -c SHA256SUMS
python3 -B audit.py | diff -u checks.txt -
~~~

The same near-inverse-linear upper bound also holds when the truncated
seam rate is o(log n), including some infinite-first-moment kernels.
When that rate is only O(log n), a time-capped finite-block construction
still gives an explicit variational positive polynomial upper exponent.
