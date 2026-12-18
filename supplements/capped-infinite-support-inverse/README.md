# Third-order reconstruction for infinite summable support

On the abstract integer lattice, an arbitrary nonnegative summable
directed kernel with infinitely many nonzero jump magnitudes is uniquely
determined by exact first jets of singletons/pairs and exact reflected
third jets of triples. There is no moment assumption, tail shape
assumption, or nonzero nearest-neighbor requirement. In particular no
fourth jet or last supported jump is needed.

A countable family of finite linear programs, with exact jet inputs,
converges for every requested finite list of coordinates. This is
pointwise identification, not a uniform statistical guarantee: even with
infinite support, close jets can hide different directed kernels
uniformly over all probe positions if the kernel is allowed to vary.

See [proof.md](proof.md). To replay algebra and finite controls:
`python3 -B audit.py | diff -u checks.txt -`.
