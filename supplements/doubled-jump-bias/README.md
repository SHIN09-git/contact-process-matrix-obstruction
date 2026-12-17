# A small-cap directional transition for doubled jump magnitudes

At fixed positive magnitude totals s,t for distances u and 2u,
symmetry can **fail to minimize** the true short-time spatial root.
Below one explicit algebraic threshold for s/t, symmetry is the
unique minimizing direction. Above it, symmetry is a saddle,
and the optimizing directions approach completely one-sided
kernels, with a small unequal bias correction. The common-bias
line itself always disfavors bias at its first nonzero order.

The certificate uses exact induced finite generators, an independent
interval-difference check, and a rational Sturm sequence. This is
an abstract fixed-time result, not an eventual threshold.

    g++ -std=c++17 -O3 -Wall -Wextra matrix.cpp -lgmpxx -lgmp -o matrix
    sha256sum -c SHA256SUMS
    python3 -B audit.py | diff -u checks.txt -
