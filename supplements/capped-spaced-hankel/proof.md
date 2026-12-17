# Maximum-span localization for a positive spaced Hankel sequence

Take a fixed nonzero finite-range jump kernel lambda_d>=0 on
the abstract line, with maximum magnitude R>=1 and total
rate at that magnitude u=lambda_R+lambda_-R>0. Let A_n(T)
be the normalized true unrestricted probability a_n(T)/T^n.
Define the arithmetic subsequence b_j(T)=A_(R(j+1)-1)(T)
for j>=0. Then all its fixed ordered Hankel minors have the
same leading degrees and coefficients as the
[nearest-neighbor minors](../capped-hankel-positivity/proof.md)
with total rate u. Precisely, for shift s>=0, two increasing
index lists i_0<...<i_(d-1), j_0<...<j_(d-1), and d>=2,
the leading degree is (d-1)(s+1)+sum_{a<d-1} i_a+sum_{b<d-1} j_b,
and the leading coefficient is the positive determinant
[C_(s+i_a+j_b)]_(a,b=0,...,d-2), with

    C_l=2 zeta(2l+2)(u/pi_math^2)^(l+1).

This does not predict the signs of other minors, which can
be negative as shown by
[the consecutive-minor obstruction](../capped-long-jump-hankel/proof.md).
It does show infinite Hankel rank of the full unrestricted
finite-time sequence for every fixed finite kernel and all
positive T outside a countable exceptional set. The small-T
threshold for an individual positive minor is not uniform
in its size or indices.

## 1. Localized clusters and the affine background

The R=1 result is the preceding nearest-neighbor theorem;
assume R>=2. Take a sufficiently padded finite segment and
condition on each initially occupied site's recovery before
T as in the connected-arrow representation in
[the preceding Hankel proof](../capped-hankel-positivity/proof.md).
The normalization by T^n leaves an explicit factor
((1-exp(-T))/T)^n. After a common zero-arrow factor, the
partition function is a gas of connected arrow components.
To compare different counts of initially occupied sites in
the same padded segment, subtract the log of the partition
function for all sites initially vacant: that full process
stays vacant and its partition function exactly cancels
the zero-arrow factor. At each fixed order, its subtraction
removes all cluster contributions whose occupied pattern
is entirely vacant. The remaining expansion is a sum of
finite connected overlap clusters and the explicit affine
normalization from the compulsory recoveries. Each term
depends only on the relative cluster geometry and pattern
of occupied/vacant initial sites on its support. Its
degree is at least the total number of arrow marks.

For each fixed Taylor degree h this calculation is valid
on the true unrestricted line. The finite padded generator
powers stabilize locally once the padding exceeds R times
the maximal generator power used. Uniform local positive
radius of the Taylor expansion for a fixed finite initial
set follows from the bound on row absolute sums of the
generator after k transitions by 2(1+L)(n+k). On real times
the padded probabilities converge to the true probability
by the arrow path bound. This is the same stabilization
as for nearest neighbors, now at range R.

If a cluster contributes at degree h, its underlying
union of marked edges is connected and has at most h
edges counting multiplicity. A path between its extreme
vertices therefore has length at most h and each step
has magnitude at most R. The span w (largest minus smallest
support coordinate) is at most Rh. For each support
geometry with fixed span w, consider the sum of its
translated placements relative to [1,n]. For n>=w there
are n-w full-occupied placements, plus w possible
translated offsets at each one-sided interface, with
the two interface families disjoint. These latter
occupancy patterns, and hence their total weights, do not
depend on n. Gaps within the support cause no issue: the
two interface placements label occupancy by their respective
one-sided half-lines. Placements disjoint from the
occupied interval have zero contribution after the vacuum
subtraction. Thus for each degree h define its affine
background alpha_h n+beta_h by summing these coefficients
as for n>=Rh. Let alpha(T), beta(T) denote the resulting
formal series; only finite truncations are needed.

## 2. The single double-interface placement at extreme span

Now use n=Rm-1 with m>=1. At degrees h<m all spans
are <=R(m-1)<=n and their placements are already given
exactly by the affine formula. At degree m, every
support of span <=n is still counted correctly. The
only other possible span is w=n+1=Rm. For such a support,
the affine all-occupied count formula gives n-w=-1,
and the one-interface strips overlap in exactly one
translation, with its minimum at 0 and maximum at
n+1. All strictly interior support sites in that
translation are occupied. The difference from the affine
placement sum is therefore the mixed finite difference
of cluster coefficients in the two endpoint labels:
the actual both-vacant label minus the two one-vacant
labels plus the both-occupied label. No other translations
or patterns create a discrepancy.

An edge path between the extreme support vertices
spanning Rm at degree m must use **exactly m** distinct
edges, all proceeding by +R: a smaller step, a backward
step, a repetition, or an edge outside the extreme
path would use more than the available length/multiplicity.
All its vertices are consequently 0,R,...,Rm.
The marked-arrow degrees already consume all m powers.
In particular every such span-mismatch contribution is
unchanged by deleting every jump magnitude below R.
The possibly different affine background absorbs all
terms whose spatial supports do not reach this extreme;
the mixed finite difference at degree m is identical
to that of the pure R kernel with the same two rates
at magnitude R. This comparison is coefficientwise,
not a monotonicity assertion.

The pure R kernel decomposes exactly into its independent
residue classes modulo R, each a nearest-neighbor process
at total rate u. At n=Rm-1 one class has m-1 occupied
sites, all others m. The affine log background from the
nearest-neighbor proof has an endpoint correction starting
at degree length+1. Therefore at order m only the single
shorter class contributes its correction C_(m-1); for
n>=Rm all classes have length >=m and the affine background
is indeed exact at orders through m. This evaluates the
extreme-span mismatch in the original full kernel. We obtain

    log A_(Rm-1)(T)
         = (Rm-1) alpha(T)+beta(T)+C_(m-1) T^m+O(T^(m+1)).

For each fixed minor use formal truncations of alpha,beta
past every relevant order. Their constants are zero, and
their affine factors split into row and column factors
with limits one when n=R(s+i+j+1)-1. Thus they do not
alter the leading determinant. After this normalization
the entries in the spaced matrix are of the form
1+C_l T^(l+1)+O(T^(l+2)), l=s+i+j. The cofactor argument
of the nearest-neighbor theorem now proves the stated
leading coefficient and strict positivity per fixed minor.

For completeness the raw probabilities a_n differ in
these minors by additional row and column powers of T,
so their ranks are the same at each T>0. At fixed kernel
they are real analytic in positive time by the finite-start
marked-process argument of
[the generic-rank note](../capped-generic-infinite-rank/proof.md)
(with any finite number of mark types and absent rates
omitted). Every spaced minor considered has a nonzero
Taylor jet, so its positive-time zero set is discrete.
Taking their countable union proves the claim for the
full sequence at other times as well.

The audit checks the spatial width condition directly
and tests the exact coefficients independently using
padded GMP generators for range two, including kernels
with both active magnitudes, one-sided and symmetric:
padding four is sufficient through four normalized
extra generator powers, because reaching its edge
needs two births and a missing outgoing diagonal then
requires an additional step beyond those births and
their compulsory recoveries.
