# Simultaneous magnitude and mirror-direction recovery at one cap

Fix a known magnitude u and positive bounds 0<delta<M.
Consider the abstract kernels whose only permitted magnitudes
are u,2u with both totals s,t in [delta,M] and directional
biases x,y in [-1,1]. There exists a time T_0>0 depending on
these bounds such that for any fixed 0<T<T_0 the five true
extinction probabilities from contiguous initial lengths
u,2u,3u,4u,5u determine s,t and (x,y) up to simultaneous
reflection. Both totals may be unknown to the inverse.
We do not claim that five is necessary, nor a single time
uniform across vanishing magnitude totals.

As in [the four-probe theorem](../capped-contiguous-direction/proof.md),
independent residue classes reduce to u=1 by positive u-th
roots. Write A_n(T;r,x,y)=a_n/T^n, r=(s,t).
Put d=x-y and take Gram coordinates U=d^2, V=dy and Z=y^2.
All functions of the biases involved are even under
simultaneous reversal.

## 1. Recover a magnitude coordinate from the first two probes

Define

    M_T(r,x,y) = ((A_1-1)/T,(A_2-1)/T),
    Phi_T(r) = M_T(r,0,0).

At T=0 their common affine limit has the linear part
with rows (-1/2,-1/2) and (-2/3,-1), by the
[exact first-magnitude jet](../capped-long-jump-hankel/proof.md).
It is invertible. For the entire compact positive rectangle
and bias box, M_T and Phi_T are O(T) close in C^1 to this
affine map, since fixed finite-start probabilities are
jointly analytic on a uniform neighborhood. One may take
a slightly larger positive rectangle and use the inverse
function theorem uniformly: explicitly solve the equation
for r by subtracting the affine part, applying its inverse,
and using contraction on small balls with uniform derivative
bound. Thus given the first two measurements one knows a
unique nearby symmetric magnitude coordinate q with
Phi_T(q)=M_T(r,x,y). Conversely for any such q and chosen
biases, the same implicit construction gives a unique
r=r(T,q,x,y) near q that solves the equality. These local
branches agree where they overlap by the globally invertible
linear part plus a small Lipschitz perturbation. In particular
two possible original kernels with the same first two
measurements have exactly the same q. We now work in this
coordinate, not pretending q equals the actual totals at
positive T.

Use the exact directional leading jets from the four-probe
proof, with total rates evaluated at q when taking a
leading coefficient below. The first probe's directional
difference starts at T^7 in A_1; the second starts at T^5
with b V, where b=-s t^2/252. Thus r-q starts at degree
T^4. Write r-q=T^4 delta_4+T^5 delta_5+O(T^6).
The first row of the matching equation at order T^4
gives delta_4's coordinate sum zero; the second row gives
ell'_2 delta_4=-b V, where ell_n=[T]A_n as a function
of the totals. For every n>=2, on a constant-total
direction ell'_n agrees with ell'_2: in a length-n
interval moving rate from magnitude 2 to magnitude 1
changes the number of internal pairs by one, and the
slope is always 1/3. This remains true at n=2.

On the common line x=y so U=V=0, also delta_4=0.
At the next order the same matching argument gives
coordinate sum of delta_5 zero and
ell'_2 delta_5=-K_2 Z, where K_2 is the degree-six
common-bias coefficient in the four-probe theorem.
For general biases both delta_4 and delta_5 are linear
in U,V,Z: the needed A_1,A_2 directional jets have at
most three effective births at these orders; simultaneous
reflection removes odd degrees, and subtraction of the
symmetric profile leaves at most quadratic dependence, and the expansion of the
implicit magnitude map is linear in those leading
changes through degree five. Equivalently substitute
the uniform two-term Taylor expansions into the matching
equation and solve the same affine Jacobian successively.
This ensures quadratic dependence of all coefficients
used below; no eighth-order singleton information is
needed for this five-probe argument.

## 2. Use the remaining three sizes

For n=3,4,5 let the measurable residual given q be

    B_n=A_n(T;r(T,q,x,y),x,y)-A_n(T;q,0,0).

Its T^5 coefficient is A U+(A-C_n-b)V, where
A=s^2 t/2016, C_3=s t^2/224, and
C_4=C_5=37 s t^2/9072. The equalities for n=3,4
are in the four-probe theorem. For n=5 the replay
uses rate-degree at most three and quadratic bias
dependence through this order, so the triangular
rate grid with three unisolvent bias choices
proves the same formula. The contribution -b V
is the constant-total magnitude displacement from
the previous section. The first two residual
coefficients (n=3,4) have full rank as functions
of U,V, since A>0 and C_3!=C_4.

The residual of the two lengths n=4,5 at degree six
on the common-bias line removes the common
magnitude-displacement term -K_2 Z. Its remaining
coefficient is K_5-K_4 with

    K_5 = (220s^4-2409s^3t+3663s^2t^2+5938s t^3+220t^4)/9979200,
    K_5-K_4 = t^2(143s^2+16s t+55t^2)/2494800 > 0.

The pure sixth common-bias coefficient is quadratic
there, and of total rate degree at most four, so the
15-point exact Newton grid in the replay suffices.
The entire degree-six coefficient of the residual is
even quadratic in (d,y), by the bounded birth count
and the first two orders of the implicit displacement.

Consequently the measured vector

    (B_3/T^5, B_4/T^5, (B_5-B_4)/T^6)

has, for fixed q at T=0, a full-rank linear limit in
U,V,Z. The first two entries determine U,V, and the
third has the strictly positive Z coefficient just
shown. Its constant lower Lipschitz bound is uniform
on any slightly enlarged compact positive rectangle.
The biased-domain remainder is O(T) in uniform C^2
on that box, is even, and so is O(T) Lipschitz in the
Gram metric by the sign-quotient inequality of the
four-probe theorem. For sufficiently small T the full
finite-time vector is thus injective in the Gram
matrix for each q. Recovering it determines x,y up
to joint sign; the analytic magnitude inverse
r(T,q,x,y) is even, so the actual totals are thereby
determined uniquely. Conversely reflection leaves
all contiguous probabilities unchanged.

This is an exact inverse using the true forward map,
not an assertion that truncating the above expansions
finds unbiased estimates at finite T. It makes no
claim about noisy unknown maximum range, large times,
or a physical spreading model.
