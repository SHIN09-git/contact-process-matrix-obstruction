# A simultaneous high-rate and growing-cap comparison

Project each binary time path to its total occupation duration.
This yields a uniform comparison of the true capped root with
the simpler recovery-time pressure, for every summable jump
profile and all normalized directions. Unlike an estimate
growing exponentially in the cap parameter c, the error here
is polynomial. It transfers the two-jump Brownian coefficient
to c=o(L^(1/4)), and the unrestricted profile extrema to
c=o(sqrt(L)), with c growing in both cases.

The actual time cap is T=c/L, decreasing in these regimes.
This is not an assertion about eventual extinction or criticality.

    sha256sum -c SHA256SUMS
    python3 -B audit.py | diff -u checks.txt -
