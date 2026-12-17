# Exact reconstruction from first, third and fourth finite-time jets

For a nonnegative summable directed jump kernel on the abstract
integer line write lambda_d for each d != 0,
L=sum_d lambda_d, r_j=lambda_j+lambda_-j and
b_j=lambda_j-lambda_-j for j>0. Extend r evenly, b oddly,
and set r_0=b_0=0. For a finite initial occupied set S let
A_S(T)=a_S(T)/T^|S|, with the empty-set value one. Write
D_i(S)=sum_{k in S}r_(k-i) and let -S be its spatial reflection.
Then

    [T] A_S = -|S|(1+L)/2 + sum_{i<j in S} r_(j-i)/3,
    [T^3](A_S-A_-S) = (1/18) sum_{i in S} D_i(S) sum_{j in S} b_(j-i),

and the reflected difference has no earlier terms.

If the nonzero kernel has finite maximum magnitude R, for each
1<=d<=R put S_d={0,d,d+2R}. One has in addition

    A_(S_d)-A_(-S_d) = -r_d r_R b_R T^4/315 + O(T^5).

In particular the highest signed rate is recovered from the
fourth term for d=R, even for a purely one-sided or purely
symmetric kernel. These formulas imply the claimed identifiability.
They refer to exact Taylor data with labeled arbitrary probes,
not recovery from samples or from contiguous intervals.

## 1. Tilting by the birth-free path density

On a finite active trajectory the integrated recovery and
effective-birth holding exponent at normalized time [0,1]
is T times

    H = (1+L) sum_i O_i - sum_{i<j} r_(j-i) O_(i,j),

where O_i is the occupied duration of i and O_(i,j) is its
joint occupation with j. Indeed at every time a source
contributes total rate L whether or not targets are occupied,
and subtracting the internal occupied-to-occupied attempts
gives the mixed term. Thus H depends only on the unsigned
totals, on the genuine unrestricted line. In the no-effective-
birth subevent the S first recovery times are independent
Lebesgue variables after dividing out T^|S|, with weight exp(-T H);
all other sites remain vacant. Since an independent pair of
uniform times has mean minimum 1/3 and each time has mean
1/2, this gives the first displayed coefficient. Even the
whole no-birth contribution is direction-independent.

A trajectory with B effective births and final empty state has
|S|+B deaths. Its normalized density begins in T^(2B), since
each birth and each death contributes one factor T. Thus the
only possible direction-dependent terms through degree three
come from one birth. The use of Taylor jets on the unrestricted
line can be justified by finite truncation: the generator row
absolute sums on states after k operations are bounded by
2(1+L)(|S|+k), giving a common local analytic radius for fixed
S,L. For arbitrary summable jumps, at each fixed generator
degree truncate jump displacements and spatial padding;
the terms are absolutely summable by the row bound and converge
to the unrestricted coefficients. The corresponding actual
real probabilities converge by the time-ordered arrow-path
bound (discarded long arrows have arbitrarily small total
rate). This also justifies the finite-order marked-path expansion;
the same bounds follow by conditioning on the ordered events.

## 2. The one-birth reflected difference

With exactly one birth the source i is initially occupied
and remains occupied until a uniform death time U>beta (the
birth time). The target j if initially occupied dies at
alpha<beta, is born at beta, and dies again at gamma>beta.
If initially vacant, omit alpha so its occupied interval is
[beta,gamma]. All other initially occupied sites are
independent one-flip uniform paths. In degree two, ignore H.
An internal birth has raw time volume integral
beta(1-beta)^2 d beta=1/12; an exterior birth has raw time
volume integral (1-beta)^2 d beta=1/3. The weighted sum in
each class depends only on unsigned totals: internal ordered
directions occur in pairs and the exterior sum is the
total outgoing rate from S minus the internal sum.
There is consequently no direction difference through two.

At order three the insertion is -H. Reflecting the initial
set is equivalent to replacing lambda_d by lambda_-d, so the
coefficient of the birth i->j becomes b_(j-i) times its
holding insertion. The single-site duration part is constant
within each class (internal/exterior) and cancels. The
pair overlap of source and target likewise cancels after
summation: it has a factor r_(j-i), even in j-i, and
both its full-line sum at fixed source and its internal
restricted sum are zero for the odd difference. Let
F(v)=v-v^2/2, the expected overlap of [0,v] with a
uniform one-flip path. Integrating the other pair overlaps
gives these exact constants:

    source with innocent, internal: integrate F(U) over
       0<alpha<beta<gamma<1 and U>beta                = 13/360
    target with innocent, internal: integrate
       F(alpha)+F(gamma)-F(beta) over same domain    = 1/40
    source with innocent, exterior: integrate F(U)
       over 0<beta<gamma<1 and U>beta                 = 2/15
    target with innocent, exterior: integrate
       F(gamma)-F(beta) over same domain              = 1/15
    innocent pair, exterior: independent mean 1/3
       times the exterior volume 1/3                 = 1/9.

The sign of the pair overlap term is positive in -H.
Put E=sum_{i,j in S} b_(j-i) D_i(S). For internal targets
the source/innocent sum contributes (13/360) E and the
target/innocent sum contributes -(1/40) E, by interchanging
i,j. Omitting each other's endpoint changes neither sum
since r is even and b odd. Pairs of innocent sites cancel
internally because their set is symmetric under interchanging
source and target.

For exterior targets, the source/innocent contribution is
-(2/15) E because the full-line sum of b at each source
is zero. For an innocent pair the total pair weight excluding
the source is a source-independent constant minus D_i(S);
hence this gives +(1/9) E. The target/innocent exterior sum
gives +(1/15) E: extend its targets to the whole line, where
the sum cancels by the odd-even convolution after summing
over both occupied indices i,k. More explicitly
sum_j b_(j-i) r_(j-k) is odd under interchanging i,k by
the substitution j -> i+k-j. Subtracting the internal
target sum then gives +E. All sums converge absolutely from
summability. The total constant multiplying E is
13/360-1/40-2/15+1/9+1/15=1/18, as asserted.
This also proves the formula for the logarithmic reflected
difference at its first potentially nonzero order.

## 3. Isolate the fourth-degree sentinel

Suppose the range is finite with maximum R, and fix d
in [1,R]. On the initial triple S_d={0,d,d+2R}, use the
log ratio of the true normalized probability to its
no-birth part. Its connected-arrow expansion is described in
[the short-time Hankel proof](../capped-hankel-positivity/proof.md):
in the difference of component activities at least one
effective birth must be followed by an extra recovery
beyond the compulsory initial recoveries, so each contributing
product has at least one extra power beyond its arrow count.
This holds for exterior births too. Use Möbius subtraction
over the initially occupied subsets of S_d. In the
reflected difference all the one-site and two-site
log-dependent terms are invariant already (these sets are
reflections up to translation, and the no-birth part on
the unrestricted line is direction-independent). Consequently
the reflected difference of the Möbius expression is exactly
the reflected difference of that triple. For each connected
log term Möbius subtraction cancels it unless its spatial
union contains all three labeled sites, because its contribution
depends only on initial labels in that union.

Through degree four such a connected union can use at most
three arrows. To connect d to d+2R, a path of two arrows
forces the intermediate vertex d+R and both edges of
magnitude R. With three arrows in total this connection
cannot instead use all three on that subpath unless 0 lies
on the subpath: in that case a subpath from 0 to d+2R would
have at most two arrows, which is impossible since d+2R>2R.
The other edge must then connect 0 to d, since all other
vertices are farther from 0 than R. Equivalently the path
between the extremes has exactly three edges and must use
the middle occupied vertex or all three edges would miss it.
Thus the union's arrow graph is precisely the four-vertex
chain 0,d,d+R,d+2R, each of its three edges marked once.
No diagram through order three can contribute. On this
union no other edges of the original finite-range graph
are present. At order four every such term takes its
leading arrow degree three and exactly one additional
recovery order. The required coefficient is therefore
exactly computed in the finite four-site directed path by
the same log-ratio Möbius extraction on its labeled triple.
In this finite restricted computation subtract its own
no-effective-birth probability, whose holding costs do not
have to be direction-independent; this subtraction is
necessary to isolate the true-minus-no-birth cluster weights.

For a concrete unisolvent certificate, set both magnitude
totals to 1 and write x,y for normalized signed biases
on the first edge and on the two remaining edges. The
reflected coefficient is odd under (x,y)->(-x,-y) and has
degree at most one in x and two in y, because the edges
are each marked once. It is thus a linear combination of
x,y,xy^2. The exact finite-path generator replay at (1,0),
(0,1),(1,1) gives 0,-1/315,-1/315 respectively. The generator
of the no-birth subevent uses the same diagonal containing
the outgoing effective-birth hazard but retains only the
death transitions, so attempted eradication by deleting
birth rates would not be the same computation. The extra
six rational controls and the direct unrestricted padded
or sparse generator jets are crosschecks. Restoring the
magnitude weights gives -r_d r_R^2 y/315=-r_d r_R b_R/315,
also valid at d=R where the two variables correspond to
the same physical weight and bias. A zero r_d gives no
contribution. Since the lower reflected coefficients at
these triples are zero, conversion from log to raw A does
not change this fourth coefficient.

## 4. Reconstruct the signed kernel

A singleton first coefficient gives L. A pair {0,j} minus
twice that singleton first coefficient gives r_j/3,
recovering all unsigned totals and the finite support.
At {0,R,3R} the fourth reflected term gives b_R by
division by -r_R^2/315. For every d<R, the third reflected
difference at {0,d,d+R} is
(r_d b_R-r_R b_d)/18, since the longest gap d+R carries
zero rate. This determines all other b_d and hence
lambda_±d=(r_d ± b_d)/2. There is no assumption of symmetric
rates, positive rates at 1, or a strict ratio between
positive rates. A known range bound makes the required
number of probes finite; otherwise the data model includes
first jets at all pair distances to determine the range.

For comparison, third order alone leaves a one-dimensional
algebraic ambiguity precisely when the finite support is
{m,2m,...,km} and all rates except possibly the last
unsigned total are equal. Indeed the third-order sentinel
above leaves only differences b_d -> b_d+eta r_d.
A triple with successive gaps x,y changes its third
difference under that shift by
(2 eta/18) r_(x+y)(r_x-r_y), so it resolves the shift
if this is nonzero. If it is always zero, any two positive
magnitudes have their positive difference present (use
that condition with their smaller magnitude and the
difference as the two summands). This forces the support
to be all multiples of its minimum through its maximum;
the same condition at a magnitude (j+1)m compares r_m
to r_(jm), forcing all proper multiples' totals equal.
Conversely those weights make it zero on every triple.
The third formula decomposes into a sum of triple terms
(the pair contributions cancel), so no larger finite
initial set resolves this algebraic ambiguity through
order three. Along a fiber, the admissible box
|b_d|<=r_d may already cut the allowable ambiguity to a
point at some boundary data; the fourth result is
unconditional and does not rely on interiority.
