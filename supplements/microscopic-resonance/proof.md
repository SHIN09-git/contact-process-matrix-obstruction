# The exact first arithmetic resonance of a two-magnitude profile

Let 0<u<v be integers, g=gcd(u,v), A=u/g, B=v/g, and m=A+B.
Put weight a on magnitude u and b=1-a on magnitude v. Denote
the [high-rate microscopic pressure](../microscopic-jump-extrema/proof.md)
by P_c(a,b). Its Taylor coefficients through degree m-1
are symmetric in a,b. At degree m the asymmetric part is exactly
the asymmetric part of the following monomial:

    K_m a^B b^A,   K_m = binom(m,A) zeta(2m)/(m pi^(2m)) > 0.

More precisely, it is the coefficient of the difference from the
formal, axis-symmetric recovery-time pressure on the square grid
defined below. For each fixed pair, the unique minimizing profile
for sufficiently small c>0 therefore has

    a_*(c) = 1/2
      - 45 K_m (B-A) 2^(1-m) c^(m-2) + O_{u,v}(c^(m-1)),
    b_*(c) = 1-a_*(c).

For example, the leading loss from the short magnitude is c/84
for v=2u and c^2/840 for v=3u. There is no uniform claim as the
distance pair varies. Nor is this an eventual extinction result.

## 1. Formal cumulants and the cover

Use independent uniform spins on [0,1], and give an edge of
magnitude d weight s_d/2 times the distance between its spins.
The log partition coefficient of order ell is (-1)^ell/ell!
times the joint-cumulant sum for ell edge occurrences, per vertex.
The one-dimensional pressure is analytic jointly near c=0 and
the weight simplex by the finite-memory argument of
[the preceding proof](../microscopic-optimal-profile/proof.md).
We may equivalently expand the decomposition

    |x-y| = 1/3 + (m_0(x)-1/3) + (m_0(y)-1/3) + Q(x,y);
    m_0(x)=x^2-x+1/2.

The centered kernel Q integrates to zero in either variable.
On a regular bulk segment, the constant contributes only to
first order, the resulting site terms have coefficient a+b, and a
centered edge has coefficient a/2 or b/2. Boundary terms do not
affect any per-site coefficient: joint cumulants vanish when their
spin supports separate, so only bounded-radius sets contribute
at each fixed degree. The formal square-grid comparator is
defined coefficient by coefficient by the same construction with
axis edge weights a/2,b/2. Connectedness makes each coefficient
a finite sum per unit area (equivalently, take the limit of
finite free squares); axis exchange makes it symmetric in a,b.
No pressure convergence for this formal comparator is needed.

The map phi from the square lattice to the line is
phi(i,j)=ui+vj. Each vertex has one uniquely specified incident
edge in each of the four signed directions. The nonzero elements
of its kernel are integer multiples of (B,-A), with shortest
l1 length m. Thus a connected line support with fewer than m
distinct edges lifts uniquely to the square lattice after its
anchor is placed at the origin. Indeed, assign a lift by walking
from the anchor. Path-independence follows because each simple
circuit uses fewer than m edges and its lifted displacement lies
in the kernel. Similarly a square support of fewer than m edges
cannot identify two vertices under projection since a shortest
path between them has length less than m. These operations
preserve edge multiplicities, site insertions, and orderings.
For equality of densities, assign each ordered cluster's
coefficient equally among its distinct spin vertices and use
only anchor contributions at the origin; the lifting and
projection are then mutually inverse anchored maps. Isolated
site clusters are included in this convention and match directly.

At degree m, a discrepancy needs m distinct edges. It then
contains neither site terms nor edge repetitions. On the line
the only obstruction to lifting is a simple cycle of length m
having nonzero displacement, since any nonzero closed displacement
splits among simple cycles. The support is precisely that cycle.
In the other direction projection may identify two vertices of
an m-edge square support only at graph distance m. The support
must then be the entire simple path between these endpoints.
This potential mismatch contributes zero on the square side:
each nonempty moment in a cumulant partition containing a leaf
edge integrates to zero in the spin at the leaf. All other
connected supports match including their exact integrals. This
proves that the entire first difference from the square model
comes from simple first-winding cycles in the line.

## 2. Cycle count and trace

For a fixed orientation choose displacement (B,-A). A minimal
word uses B positive u-steps and A negative v-steps, in any order.
No proper nonempty subword can return to its starting point on
the line: that would give a nonzero kernel vector of length
strictly less than m, since the signed directions of the word do
not cancel on the square cover. Hence each word gives a simple
cycle. Each undirected winding cycle admits exactly one such
orientation; each of its m vertices can serve as start. The
number per line vertex is therefore binom(m,A)/m.

In the joint cumulant of its centered edges every proper nonempty
subset has a leaf (it is a union of paths); all its moments vanish.
Only the full cyclic moment remains. It is trace(Q^m) for the
Hilbert-Schmidt integral kernel Q on L^2[0,1]. To compute its
spectrum, Q annihilates constants. On the mean-zero space the
second derivative of Qf is 2f, with derivative at both boundaries
zero. This follows on cosine functions by integration of |x-y|
and differentiation of m_0(x); the centered kernel has constant
zero average so no integration constant survives. In particular
the complete cosine basis on mean-zero functions has eigenvalues
-2/(pi n)^2, n=1,2,... . Thus the trace is
(-2)^m zeta(2m)/pi^(2m). The continuum cyclic integral equals the
trace, by the Hilbert-Schmidt kernel composition formula (m>=3);
the audit also computes the kernel compositions directly by
piecewise-polynomial integration. The two negatives cancel with
the Taylor sign (-1)^m and the m factors 1/2. Ordering the m
edges cancels m!, giving exactly K_m a^B b^A. For the explicit
zeta values one may use [NIST DLMF 25.6.2](https://dlmf.nist.gov/25.6.E2).

## 3. From pressure to the optimizer

From the quadratic pressure above, the second derivative along
a with b=1-a is c^2/45+O_{u,v}(c^3), uniformly on [0,1].
This gives strict convexity for small c. At a=1/2 every coefficient
through degree m-1, and also the symmetric square coefficient
of degree m, has derivative zero. The remaining derivative at
a=1/2 is K_m(B-A)2^(1-m)c^m+O_{u,v}(c^(m+1)).
The unique interior optimizer exists by strict convexity and
the implicit function theorem at c=0 after dividing the
gradient by c^2, as in the preceding proof. Integrating the
second derivative between the optimizer and 1/2 proves the
claimed shift. Its leading coefficient is positive in magnitude,
so the longer jump is strictly preferred within the fixed pair.
