# Exact first strong-coupling correction as a half-diamond capacity

The two-height continuum parity crossover satisfies
```
 G(alpha) = pi^2 + 2 pi^2 Cap * alpha^(-1/3)
                    + o(alpha^(-1/3)),
```
where Cap is an attained, finite weighted Dirichlet capacity of a
single sloping end. The variational characterization specifies the
coefficient without a fitted parameter. Cap is strictly larger than
the isolated Airy mean absolute transverse displacement m1, with an
explicit upper bound m1/(1−pi/4). The simpler sectionwise lower bound
therefore does not have the exact coefficient.

This is only the continuum two-height strong-coupling asymptotic.
It is not a closed-form evaluation of Cap, uniform finite-microscopic-rate
error, or eventual-time result.

`python3 -B audit.py | diff -u checks.txt -` replays exact
one-end scaling, cutoff, and capacity lower-bound arithmetic. The
matching, attainment, and two-end limit are proved analytically.
