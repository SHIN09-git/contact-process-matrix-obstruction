# Exact first boundary correction for any fixed residue interaction

For a fixed finite residue interaction from the cube/transverse
crossover, with connected components of size m, the strong-coupling
gap is
```
 G_q(alpha) = 4 pi^2/m^2 + (4 pi^2/m) Cap_q alpha^(-1/3)
                          + o(alpha^(-1/3)).
```
Cap_q is an attained half-domain capacity in one component. It is
strictly above the mean-displacement section bound, and has an
explicit trial-function upper factor depending only on m.
The two-height coefficient is recovered exactly upon transforming
the transverse coordinate.

The jump profile and m are fixed; no uniform statement when
the profile approaches a disconnected interaction is claimed.

`python3 -B audit.py | diff -u checks.txt -`
