# Terminal close-pair statistics at the square-root scale

For the abstract finite-range line at fixed cap T, condition on
empty by T and look back a window γ/sqrt(n), γ>0. The number of
pairs of recovery locations separated by any fixed positive
distance d converges to Poisson(γ² d_2,d(T)), jointly independently
for finitely many distances. Here d_2,d is a two-site transfer
insertion, not generally the square of the one-site value κ_T.
For small T and direct total rate r_d>0,
```
             d_2,d(T)/κ_T² = 1 + r_d T/3 + O(T²).
```
Thus even removing duplicate sites, a homogeneous independent
Poisson/Bernoulli spatial comparison generally fails in total
variation at the square-root scale. This concerns a mathematical
fixed-time conditioned law, not physical propagation or T growing.

`python3 -B audit.py | diff -u checks.txt -`
