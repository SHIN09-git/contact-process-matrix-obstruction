# Contiguous recovery of two directions up to global reflection

Fix the allowed magnitudes u,2u and positive total rates s,t
at those magnitudes. Let x,y in [-1,1] be their normalized
directional biases. For every sufficiently small positive T
(depending on the two totals), the four true unrestricted
finite-time extinction probabilities from contiguous intervals
of sizes u,2u,3u,4u determine (x,y) up to simultaneous sign.
No contiguous probes can distinguish that sign by spatial
reflection. The totals are assumed known; in a jet setting
they may be recovered from the unsigned first coefficients as in
[the jump-rate contrast formula](../capped-long-jump-hankel/proof.md).
This theorem does not simultaneously recover unknown totals
from just these four probabilities at one T.

Reduce to u=1: the process splits into u independent residue
classes, and the true probability from a contiguous um-block
is the u-th power of that from m sites of the corresponding
{1,2} kernel. Positive u-th roots recover that four-vector.

## 1. The determining jets

For u=1 define
D_n(T;x,y)=A_n(T;x,y)-A_n(T;0,0) with A_n=a_n/T^n.
Write d=x-y and use coordinates for the sign-quotient Gram
matrix:

    U=d^2, V=d y, Z=y^2.

The first possible directional jets are as follows:

    D_1 = T^7 a U + O(T^8),               a=s^2 t^2/2016;
    D_2 = T^5 b V + O(T^6),               b=-s t^2/252;
    D_n = T^5 [A U+(A-C_n)V]+O(T^6),      n=3,4,
        A=s^2 t/2016,
        C_3=s t^2/224, C_4=37 s t^2/9072.

At the next degree take the coefficient along the common
bias x=y, so U=V=0. It is zero in degree eight for D_1;
in degree six for D_2,D_3,D_4 it is K_n Z, with

    K_2=-s t(4s^2-15st-9t^2)/20160,
    K_3=s(4s^3-55s^2t+77s t^2+138t^3)/181440,
    K_4=s(20s^3-219s^2t+281s t^2+534t^3)/907200.

All stated Taylor comparisons concern exact unrestricted
probabilities. The independent generator replay uses the
integer-degree polynomial bounds established here. At order h,
a trajectory with B effective births uses n+B deaths, hence
leaves at most h-2B powers from holding factors after
normalization by T^n. On the unrestricted line the holding
exponent depends only on unsigned rates, by the occupation
formula in [the directed inverse theorem](../capped-directed-identifiability/proof.md).
The D_n comparison is invariant under simultaneous reversal
since the initial interval is reflective. The zero-birth
sector does not depend on directions, and the exactly
one-birth sector is affine in biases with no odd part
by reflection, so contributes no directional difference.
A remaining term has B>=2, at most h-B<=h-2 total rate
degree (birth rate factors plus remaining holding factors),
and bias degree at most B<=floor(h/2). These facts hold
coefficientwise by finite-start marked path expansion or
by the stabilized generator jets. For h<=7 the directional
coefficients are even quadratic polynomials in biases,
zero at (0,0). At h=8 the common-bias restriction has at
most terms of degrees two and four. Consequently the
triangular Newton grid of total rate degree at most h-2
combined with three unisolvent bias points for quadratics
(or two nonzero common biases for the h=8 coefficient)
suffices. The replay verifies exactly the stated formulas
including every earlier vanishing term, without using
a spatial pressure approximation. The sparse generator
recurrence uses the whole nearest/next-nearest line with
finite state support through each finite degree.

At degree eight the singleton is in fact quadratic in
arbitrary biases, not merely on the common line. A quartic
part can come only from four effective births, which
already consume all eight extra flips and admit no
holding insertion. Hence this homogeneous fourth-degree
bias term has rate degree at most four. At each of the
15 integer totals s,t>=0 with sum <=4 test that the
eighth coefficient at (x,y) is four times that at (x/2,y/2).
The quadratic part cancels in this difference and any
quartic is multiplied by 3/4. The five projective rays
(1,0),(0,1),(1,1),(1,-1),(1,1/2) determine every binary
homogeneous quartic (one direction at infinity and four
distinct finite slopes). The Newton triangle then
establishes cancellation for all totals. This check
matters for the global linear Gram limit below.

## 2. A full-rank one-time limit on the Gram coordinates

Consider the finite observations after subtracting the symmetric
baseline, dividing by powers of T, and taking the following
linear combinations (all constants depend only on known s,t):

    F_1 = D_1/T^7,   F_2 = D_2/T^5,
    G_n = [D_n/T^5 - (A/a) F_1 - ((A-C_n)/b) F_2]/T   (n=3,4).

At T=0 the resulting map is linear in U,V,Z. The first
two components are a U and b V. Each of the last two is
some quadratic in d,y, hence a linear combination of
U,V,Z, and their Z coefficients are respectively

    B_3 = -s(4s^3-19s^2t+518st^2-375t^3)/1451520,
    B_4 = -s(20s^3-403s^2t+2897st^2-942t^3)/7257600.

Indeed B_n=K_n-((A-C_n)/b)K_2, the D_1 next common
coefficient being zero. These two cubics have no common
zero in s/t: the rational Euclidean remainders terminate
in the nonzero constant checked by the audit. Therefore
for every fixed s,t>0 the limiting linear map has full
column rank and a positive lower Lipschitz constant
on all three Gram coordinates. This use of both n=3
and n=4 avoids assuming one of their adjusted coefficients
can never vanish.

The remainder at small T is O(T) in C^2 of the full
bias square uniformly for fixed s,t. This follows from
joint analytic finite-start generator bounds and the
verified vanishing powers used in the quotients.
Evenness holds also for the remainder.

For clarity, an even function f with Hessian norm at most
M on a convex centrally symmetric set satisfies a Lipschitz
bound of size O(M) in the Gram metric vv^t. Replace w by
-w if needed to take v dot w>=0. The segment lies in the
set, and grad f(0)=0, so
|f(v)-f(w)| <= M (||v||+||w||) ||v-w||.
But putting p=v+w,q=v-w gives
||vv^t-ww^t||_F^2=(||p||^2||q||^2+(p dot q)^2)/2,
at least (||v||+||w||)^2 ||v-w||^2/4.
Apply this in the linearly transformed convex
parallelogram of (d,y). The O(T) remainder therefore
has O(T) Lipschitz norm on that Gram metric. Subtract it
from the full-rank limiting map to get a strict uniform
lower Lipschitz bound there for sufficiently small T.
Two even parameter vectors with the same four finite
observations thus have equal Gram matrices and are
equal up to simultaneous sign. This is the only lost
parameter information.

If desired, deterministic errors epsilon in the raw
four observations at u=1 imply O(epsilon/T^10)
Gram error by choosing a minimum-residual point in the
compact bias square: the worst division above comes
from A_4/T^6, hence T^10 in a raw probability. The same identity
of Gram matrices bounds the bias error up to sign by
O(sqrt(epsilon/T^10)), with clipping at the bounded
diameter. This is an upper robustness estimate, not a
sharp lower bound or a statistical sample-complexity claim.
