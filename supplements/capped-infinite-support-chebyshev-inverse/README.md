# Almost-linear recovery error from noisy fixed short-time probes

For each fixed infinite-support summable directed kernel in the
abstract line model and any finite list of requested coordinates,
a finite probe-shape design recovers them stably from noisy
extinction probabilities at a logarithmic number of positive
short time points. Uniform probability error eps over those
observations gives coordinate error
```
 O_kernel(eps [log(1/eps)]^12).
```
With independent Bernoulli repetitions, a suitably allocated N
observations per probe shape give root-mean-square error
O_kernel(N^-1/2 [log N]^9), using the rarity of a small-cap
empty event to allocate repetitions.
These constants (and the finite list of shapes) depend on the
true unsigned kernel. The log powers are separately illustrated as
sharp for generic analytic observations, not for the process class.
There is no uniform inverse on all infinite supports, and no
single-time or within-path observation claim.

`python3 -B audit.py | diff -u checks.txt -`
