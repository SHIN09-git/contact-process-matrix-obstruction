# Generic exact removal of all labels: a one-cap directed graph inverse

Fix n>=3 and a cap T>0. In the finite directed model, each edge
i to j has positive weight, initially all sites are occupied, an
activation requires occupied source and vacant target, and an
occupied site i removes at rate r_i>0. Observe the sorted first
removal fractions conditional on vacancy at T. Generically the
exact law determines all rates and weights up to a simultaneous
vertex permutation, even among competing nonnegative-weight graphs
that need not themselves be generic. Here generic means outside a proper algebraic
exceptional set in the joint positive parameter space. The same
generic conclusion holds in edge-weight space on the slice of any
fixed positive common removal rate, without a spacing, large-rate,
or autonomous-vertex assumption. The theorem is about the exact
law of a finite abstract chain, and makes no uniform stability claim
across the exceptional set.

## Extract marked vertices and pair curves

Let A_i be the total incoming rate to i. Its positivity is automatic
and distinctness holds off a finite union of proper hyperplanes.
The continuous boundary density at one early fraction 1-t/T, divided
by the all-one boundary density, is

    (1/n) sum_i [
      r_i/(r_i+A_i) exp(r_i t) + A_i/(r_i+A_i) exp(-A_i t) ].

As in the two-state derivation, all other sites stay occupied or
kill the chronology, the earlier site starts and ends vacant, and the
reference supplies exp(r_i t). The product of prescribed removal
rates is the same for every label order. The distinct negative
exponents recover A_i and their coefficients recover the associated
r_i, even when some positive clock exponents coincide. Henceforth
use A_i as a vertex identifier.

For two early fractions 1-(s+t)/T and 1-t/T with s,t>0, s+t<T,
take the coefficient of exp(-A_i s), and divide it by its known
nonzero prefactor A_i/[n(n-1)(r_i+A_i)]. The result as a function
of t is

    F_i(t) = sum_{j!=i} exp((r_i+r_j)t) v_i exp(t L_ij) e00,

where L_ij is the two-site generator with all other sites pending,
state order 00,10,01,11, and v_i=e00^*−e10^*. This follows by
isolating the transient signed row in the first gap and then
prescribing removal of j to start the pair's second interval.
The s selector is identifiable for each t by independence of its
positive and negative exponential basis. Each finite t curve is
known on an open interval, so its exponential modes and constants
are unique by independence of exponential polynomials, also for
complex eigenvalues. For the hypotheses below all pair modes are
simple. The stationary pair mode is absent from F_i because the
right zero eigenvector is constant and v_i sums to zero.

For pair ij write A=A_i, B=A_j, alpha=w_ji, beta=w_ij, e=A-alpha,
f=B-beta. The 00 departure rates of the pair are e to state 10,
f to 01. On states 10,01,11 its submatrix and column into 00 are

    K = [[-r_i-B,0,B],[0,-r_j-A,A],[r_j,r_i,-r_i-r_j]],
    b = (r_i,r_j,0)^t.

These depend only on the recovered incoming totals and removal clocks.
Write q_i(z)=1-[(zI-K)^(-1)b]_10 and analogously q_j.
If lambda is a simple nonzero eigenvalue of L_ij and not a root of
det(zI-K), its scalar Schur denominator is D(z)=z+e q_i(z)+f q_j(z).
The resolvent observed in the first-i row is q_i(z)/D(z); when
q_i(lambda) is nonzero it reveals residue c_i=q_i(lambda)/D'(lambda).
For a shared mode with shift r_i+r_j, knowledge of lambda and
this residue gives two linear constraints

    e q_i(lambda)+f q_j(lambda)=-lambda,
    e q_i'(lambda)+f q_j'(lambda)=q_i(lambda)/c_i-1.

If the Wronskian q_i q_j'−q_j q_i' does not vanish there, these
determine e and f. In the opposite row j, permuting coordinates
uses q_j and the same D. Therefore a single eigenvalue with
nonzero q_i, q_j, det(zI-K) and Wronskian suffices, if its shifted
spectral mark is unique across pairs. With generic cross-pair
disjointness, intersect the spectra of F_i and F_j: any shared
exponent must come from pair ij; choose a common exponent passing
the above tests after subtracting its known shift. This gives the
entire graph provided such a good mode exists for every pair.

## Algebraic exceptional sets and a witness on the common-clock slice

For every unordered pair p, let C_p(z)=det(zI-L_p)/z, monic cubic.
The factor z is always present and simple for positive complete
graphs with n>=3, since the pair chain then has positive external
activation and positive removals and is irreducible. The desired
simplicity and pairwise disjointness of shifted nonstationary
spectra are nonvanishing of finitely many discriminants and
resultants. To guarantee visibility of all three modes at both
endpoints, also exclude zeros of the resultants of each cubic with
det(zI-K) N_i(z) N_j(z). For existence of a good eigenvalue, multiply into a
single polynomial the determinant det(zI-K), the numerators N_i,N_j
of q_i,q_j under that common denominator, and the polynomial
N_i N_j'−N_j N_i'. A simple cubic has a good root exactly if it
does not divide this bad-factor product. Since the cubic is monic
its polynomial remainder has coefficients polynomial in the
underlying parameters. Showing a configuration where all required
conditions hold proves the failures lie in a proper algebraic set.
It suffices to do so for a suitably small positive common clock r,
then scale every rate by a common factor to witness all fixed
positive common-clock slices.

At common r=0 (used algebraically as a limit), pure birth gives
three nonzero pair eigenvalues

    -A_i, -A_j, -E_ij,    E_ij=A_i+A_j−alpha−beta.

Within the complete positive-weight parameter space, the distinct
linear expressions A_i and E_ij (one per unordered pair for E) can
be chosen all different. Indeed the A_i involve disjoint target
sets, E_ij is precisely the sum of edges from outside {i,j}
into i or j, and distinct pairs have distinct target supports,
containing at least one such edge because n>=3. None of these
forms vanishes on positive weights. Thus all pair cubics are
simple at r=0 and the only coincident modes between distinct pairs
are at the shared vertex's incoming mark −A_i.

At a shared vertex i, for pair ij the derivative in the common r
of the eigenvalue starting at -A_i is

    -1 + alpha/(B-alpha-beta).

This follows by implicit derivative of det(zI-L_ij) at r=0 and
z=-A_i; the finite audit verifies this identity. The denominator
is nonzero because -A_i differs from -E_ij. For pair ik the analogous
slope is different for generic weights: varying w_ji changes
alpha/(B-alpha-beta) nontrivially, since B−beta is a strictly
positive independent sum of outside-to-j weights, while it
does not affect the ik slope (that slope only uses incoming
total to k and the two directed ik weights). Varying A_i itself
moves the same base mark for both pairs and does not enter the two
slope formulas. Exclude the finite polynomial slope coincidences.
For all sufficiently small positive common r, every pair's three
nonzero spectra are now simple and globally disjoint, after the
uniform shift +2r as well.

Finally the sum pole continuing −E_ij is a good pole at sufficiently
small positive r. The 10,01,11 generator K has limiting eigenvalues
−A_i,−A_j,0 and hence its determinant is nonzero at −E_ij. Both q
numerators are visible there because b=0 at r=0 gives q_i=q_j=1.
For common r, solving the 3x3 Schur system explicitly gives

    q_i=z (A+2r+z)(B+r+z)/det(zI-K),
    q_j=z (A+r+z)(B+2r+z)/det(zI-K),

and Wronskian

    -r z^2 (A-B)(A+B+3r+2z)/det(zI-K)^2.

The extra limiting condition A+B−2E_ij !=0 is a nontrivial
linear exclusion in the weights, since external inputs are present.
Under it the Wronskian is nonzero on the continuing sum pole for
small r>0, simultaneously for all finitely many pairs. This
proves nonvanishing for a good sum pole. It remains to verify
nonzero visibility at the two other modes in the same small-r
configuration. The K eigenvalue derivative at each limiting −A
and −B in the common-r direction is −2, by implicit differentiation
of det(zI-K). For the full pair mode near −A write lambda=−A+l r+O(r²),
where l=−1+alpha/(B−alpha−beta). Then l+1 is nonzero because alpha
is positive, and l+2=(B−beta)/(B−alpha−beta) is nonzero because an
external source other than i,j feeds j. Thus lambda is not a root of
det(zI-K) for small positive r (the two nearby eigenvalue derivatives
differ), and neither numerator N_i,N_j vanishes: their potentially
small factors are A+2r+lambda and A+r+lambda respectively, whose
first coefficients are l+2 and l+1. The prefactors z and the
remaining B-offset factors are nonzero at r=0 by A>0 and A≠B.
The mode near −B follows by exchange of i,j. The sum mode was
already visible, so these additional resultants are also nonzero
for the same class of witness weights and all sufficiently small r.
This proves the strengthened generic algebraic claim.

## A generic law excludes even nongeneric competitors

By full visibility, every observed row F_i contains exactly
3(n-1) distinct exponents, and each exponent occurs in exactly two
rows, its actual pair endpoints. Consider any alternative finite
nonnegative-weight graph with positive clocks and the same sorted
law (with the same n, determined by observation dimension). Its
one-slot negative spectrum must also have n distinct exponents,
so it has n distinct strictly positive incoming marks, and the
same (A_i,r_i) pairing. In each alternative pair, every state can
reach 00 by positive removals and no activations. Hence 00 belongs
to the unique recurrent class, zero is algebraically simple
(simplicity on the recurrent class, and a bounded stochastic
semigroup precludes a Jordan block), and the zero mode vanishes
against each signed row. Thus each of the n−1 alternative pair
terms contributes at most three distinct nonzero modes to F_i,
even if some are defective, invisible, or coincident. Since the
observed row attains the maximal 3(n−1), every alternative term
must show all three distinct modes in that row and those supports
must be disjoint there. In particular every alternative pair's
three modes are visible at both of its endpoints. Its pair modes
therefore are exactly the intersection of the two observed row
supports, independent of any nongeneric spectral assumptions on
the alternative. Each true pair has a good pole in this intersection;
the relevant det(zI-K), q_i,q_j and Wronskian depend only on the
already recovered marks/clocks, not the hidden pair weights. The
alternative consequently satisfies the identical two linear Schur
equations for that pole and residue and has exactly the same edges.
The theorem does not assert that every exceptional law is
nonidentifiable. The main statement is restricted to n>=3; for n=2
with two distinct positive totals, both directed edges are already
recoverable from the one-slot ratio.
