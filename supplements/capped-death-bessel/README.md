# Exact Bessel characterization of the capped zero-birth root

For the abstract nearest-neighbor process at total jump rate L, the
true spatial exponential root of extinction by T with no effective
births is independent of directional bias. It is the top eigenvalue
of a positive scalar kernel, and equals 4L/u_T^2 where u_T is the
smallest positive root of the displayed Bessel cross product.

The finite-cap deficit from its death-only infinite-time value has
a precise leading coefficient and exponential speed L+1. This is
a theorem about the no-effective-birth subevent, not about the
time convergence of the full extinction root.

~~~sh
sha256sum -c SHA256SUMS
python3 -B audit.py | diff -u checks.txt -
~~~

The full finite-n no-birth probability is bias-independent and is an exact
positive moment sequence with infinitely many eigenmodes of strictly
positive weight. Its finite Hankel blocks are strictly positive definite;
this statement is not about trajectories allowing births.
