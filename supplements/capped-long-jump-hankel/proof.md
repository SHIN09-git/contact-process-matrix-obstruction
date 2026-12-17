# The jump-rate Hankel test and its finite-range obstruction

Let lambda_d>=0 be the signed-direction jump rates on the abstract
integer line, for nonzero integer d, with finite total L>0.
Write r_j=lambda_j+lambda_-j for each j>=1, so sum r_j=L.
For extinction by T from n initially occupied consecutive
sites write A_n=a_n(T)/T^n, with A_0=1. For any shift s>=0
and k>=1, consider the contiguous (k+1)-by-(k+1) Hankel minor

    H(T) = det [ A_(s+i+j)(T) ]_(i,j=0,...,k).

Then

    H(T) = (T/3)^k det [r_(s+1+i+j)]_(i,j=0,...,k-1)
                         + O(T^(k+1)).

If the displayed coefficient is zero it is only a candidate
leading order; this formula does not determine the first
nonzero term there. For the raw a_n determinant, multiply
by T^((k+1)(s+k)), a strictly positive factor.

Suppose now that R=max{j:r_j>0} is finite. For every
1<=k<=R set s=R-k. Then its nonzero leading coefficient is
(-1)^(k(k-1)/2) (r_R/3)^k, and the matrix has, for all
sufficiently small T>0, k+1 real nonzero eigenvalues with
inertia (1+ceil(k/2), floor(k/2)) in (positive,negative) order.
In particular R>=2 gives a strictly negative leading 3-by-3
determinant, at shift s=R-2:

    H(T)= -r_R^2 T^2/9 + O(T^3).

For R=2 this is already the unshifted 3 by 3 determinant,
including if both directions at 1 and 2 have positive
rates. This sharply contrasts with the
[nearest-neighbor leading positivity](../capped-hankel-positivity/proof.md).
The argument takes a fixed finite minor, not a simultaneous
parameter or eventual-time limit.

## 1. The first jet, directly on the unrestricted line

At any n>=1, extinction requires an initial-site recovery
at each of those n sites. This event has probability
(1-exp(-T))^n and is independent of all arrow marks.
Given it, an effective birth in the successful trajectory
requires an additional recovery: either at an initially
occupied site (where recovery both before and after its
effective birth is necessary), or at an initially vacant site
that becomes occupied.

For the first case, besides the conditional probability O_n(T)
of any initial site recovering twice, any effective birth
requires an arrow with source in the initial interval at
some time up to T: this is true of the first effective birth.
The event of at least one such arrow has probability O_{n,L}(T)
and is independent of the recovery counts and their conditioning.
For the second case ignore all recoveries and let R_T be the
sites reachable from the initial set by time-ordered arrow
paths by time T. The expected number of newly reachable sites
is at most n sum_{k>=1}(LT)^k/k!=O_{n,L}(T), by counting
all arrow paths, using factorial moments even when the same
edge recurs at distinct times. The chance of any recovery
at an exterior site in R_T, conditional on the arrow clocks
and on the initial recoveries, is at most
T |R_T minus initial sites|. Thus, after normalizing by
T^n, successful trajectories with an effective birth have
mass O_{n,L}(T^2). This reasoning requires only summability
of the jump rates, not their first moment.

It suffices to use the exact no-effective-birth subevent for
the linear coefficient. Write Tu_i for the first recovery
times in the initial set. The product time density after
normalization is exp(-T sum u_i) on the unit n-cube. For
a present unordered internal edge of magnitude j, the
integrated opportunity for an effective directed birth in
the longer duration direction equals T times the corresponding
positive-part difference of the two u's. Each positive-part
difference has mean 1/6 under independent uniforms. There are
(n-j)_+ pairs of that distance, and their mean signed-direction
sum rate is r_j. For the outgoing edges to the initially vacant
exterior, allowed only until the source recovers, the total
rate of outward edges of either direction is r_j min(n,j)
and each source duration has mean 1/2. The recovery density
cost contributes n/2 at first order. Since all costs are
bounded by a constant times n and L, Taylor expansion has a
bounded O_{n,L}(T^2) remainder. The exact linear coefficient
is therefore

    ell_n=[T]A_n
         = -n/2 - sum_{j>=1} r_j [(n-j)_+/6 + min(n,j)/2]
         = -(1/2+L/6)n - sum_{j>=1} r_j min(n,j)/3.

This also holds at n=0. In particular its discrete second
difference is ell_m-2 ell_(m+1)+ell_(m+2)=r_(m+1)/3.
No moment beyond the total rate is used.

## 2. Determinants and finite-range inertia

On the row coordinates change to adjacent differences
e_0-e_1,...,e_(k-1)-e_k followed by e_k, and perform the same
change on columns (congruence with unit determinant).
The upper k-square block becomes
T [r_(s+1+i+j)]/3 + O(T^2), the two cross blocks are O(T),
and the last entry is 1+O(T). Its Schur complement changes
the upper block only by O(T^2), proving the determinant
formula. If the rate block is nonsingular, the inertia
of this Schur complement for small T is exactly that of
the rate block, and the last positive pivot adds one.

At shift s=R-k the rate block is symmetric, has all its
anti-diagonal entries equal to r_R>0, and every entry with
i+j>k-1 is zero. Its determinant is the anti-diagonal
permutation sign times r_R^k, independent of all entries
with i+j<k-1. Multiplying all latter entries by a parameter
in [0,1] never makes it singular; hence its inertia is
that of r_R times the reversal matrix: ceil(k/2) positive
and floor(k/2) negative eigenvalues. This proves the signs
and inertia asserted above.

As an additional useful sufficient condition in the
opposite direction, if the magnitudes satisfy
r_j=integral x^(j-1) d mu(x) on [0,1], with positive measure
mu of infinite support, all fixed contiguous Hankel
determinants are positive in their own short-time intervals:
the rate blocks above are positive definite Gram matrices.
The same conclusion holds for distinct arbitrary increasing
row and column lists (allowing different lists) under this
hypothesis. Take consecutive differences within each list;
the first-order double differences become blocks
integral x^s f_i(x) g_j(x) d mu(x), with f_i and g_j sums
of consecutive monomials over the gaps in the respective
lists. Expand each such generalized Vandermonde row as a
sum of monomial rows. Every choice uses increasing exponents
because the gaps are disjoint and ordered. It is therefore
positive on strictly ordered positive nodes by the
generalized Vandermonde argument in the nearest-neighbor
proof, and integrating Cauchy--Binet over distinct nodes
gives a positive first-order contrast determinant. This
is a sufficient condition, not a claim that singular rate
blocks decide the higher-order signs.

The standard-library audit evaluates the first derivative
independently via generator diagonal insertion: before
the n compulsory deaths and one additional step, an effective
birth cannot occur in a path ending empty, so the one extra
step is a diagonal insertion along recovery permutations.
It checks the resulting rate formulas and the anti-diagonal
example including symmetric nearest-plus-next-nearest rates.
