# First weak-profile correction to the block-center diffusivity

For a fixed shorter profile of total a>0, one residue component of
size m, and normalized orthonormal block-center variance, let E0
be the ground energy of the continuum transverse operator
`-4 Delta+V` of this single component. Then
```
             sigma(a)^2 = 8 - (8 E0/m) a^(2/3) + o(a^(2/3)).
```
In particular the approach to 8 is from below. The leading term is
valid for the original non-symmetric tilted transfer, not just the
symmetric comparison operator. This is the iterated fixed-profile
diffusivity followed by a→0, not a uniform finite-height or finite-rate
claim.

`python3 -B audit.py | diff -u checks.txt -`
