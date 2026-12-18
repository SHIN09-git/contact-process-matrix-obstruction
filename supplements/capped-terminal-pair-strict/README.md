# Strict terminal close-pair excess at every fixed cap

For a nonzero finite-range directed kernel, let g be the gcd
of its active jump magnitudes. In the abstract model,
```
 d_2,d(T) > κ_T²   for g | d and T>0,
 d_2,d(T) = κ_T²   for g ∤ d.
```
Thus the distinct-site critical terminal pair law differs
strictly from independent grid occupation at **every** fixed
cap, not only at short caps. At a hypothetical zero-correlation
time, the normalized forward equation and conditioned
association force a strictly positive derivative: direct
edges seed strictness, and two shorter strict correlations
propagate it along graph paths.

A further sum rule gives
`κ_T >= (1+L)/(exp((1+L)T)-1)` for finite range, and hence
`r_T <= r (1-e^(-(1+L)T))`, where r is the eventual
vacancy root. This inequality is not an identification
of r, a critical rate, or a physical interpretation.

`python3 -B audit.py | diff -u checks.txt -`
