# The exact critical-ratio case and its finite-cap drift

At the algebraic short-to-long jump-rate ratio where the eighth
order directional Schur complement vanishes, the ninth-order
complement is strictly positive. Thus symmetry is still the unique
true finite-cap minimizer at that exact ratio for sufficiently short
caps. The local Hessian transition shifts strictly upward by a
linear term in time; the leading optimization on each sloped side
of this narrow transition window is also determined.

No statement is made on the exact finite-time Hessian-degeneracy
curve, for eventual times, or for a physical model.

    g++ -std=c++17 -O3 -Wall -Wextra matrix.cpp -lgmpxx -lgmp -o matrix
    sha256sum -c SHA256SUMS
    python3 -B audit.py | diff -u checks.txt -
