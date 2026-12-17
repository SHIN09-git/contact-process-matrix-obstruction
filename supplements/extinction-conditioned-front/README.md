# Confinement under eventual extinction

For the abstract line process, condition a finite nonempty starting set on
eventual extinction. Its right and left endpoints then have controlled
outward excursions. For nearest-neighbor rates a,b and eventual interval
vacancy root r, their one-site outward hitting bounds are a*r^2 and b*r^2
when each is below one. At L=a+b with L*r^2<1, protected finite-interval
extinction is uniformly comparable to unrestricted extinction:
h_n >= (1-L*r^2) a_n for every n, not merely the same exponential root.

A finite-range extension and conditional extinction-time bound are also
given. These concern the fixed abstract process conditioned on extinction,
not its typical surviving trajectory, its critical threshold, or a
real-world interpretation.

~~~sh
sha256sum -c SHA256SUMS
python3 -B audit.py | diff -u checks.txt -
~~~

The same comparison holds with a fixed extinction cap T using r_T
instead of r. In particular nearest-neighbor protected and true
capped probabilities differ by at most a relative L*T^2 at small T,
uniformly in the interval length.
