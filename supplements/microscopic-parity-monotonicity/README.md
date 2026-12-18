# The parity crossover deficit is strictly decreasing

For the two-height continuum crossover defined in
[the square and Airy limit](../microscopic-parity-crossover/proof.md),
the gap G(alpha) is strictly decreasing on [0,infinity), from 4 pi^2
to pi^2. Thus it has no overshoot or interior extremum, a question
left open by the endpoint asymptotics.

The proof compares the transverse marginal of the square ground
state with the isolated relative Airy ground state. A weighted
maximum principle makes the quotient monotone in the transverse
coordinate. This is only the two-height continuum spectral gap:
no monotonicity at finite microscopic rates, for general residue
components, or for eventual-time probabilities is asserted.

`python3 -B audit.py | diff -u checks.txt -` checks exact algebra
and a discrete control for strict marginal comparison. The
operator sign and strictness are proved analytically in proof.md.
