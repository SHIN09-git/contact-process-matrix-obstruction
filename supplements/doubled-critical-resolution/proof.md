# Resolve the algebraic critical ratio at ninth order

Keep the doubled magnitudes u,2u and notation of
[the eighth-order transition](../doubled-jump-bias/proof.md).
In particular s,t>0 are the two magnitude totals, m is the
mean of their normalized biases, and d is their difference.
Let alpha, w, q, A,C,D be the polynomials from that proof:
the leading sixth term is alpha d^2, the seventh term is
w m d + B d^2 where B=(A+C)/2, the eighth term at d=0
is q m^2, and D=q-w^2/(4 alpha).
Write k=w/(2 alpha), and r=s/t.
Let r_* be the unique positive root of Z(r) from that proof.

We prove that at exact ratio r_* and every t>0, symmetry
is the unique full-square minimizer for sufficiently small
positive T. More generally fix t and consider r=r_*+xi T
with xi fixed. There is a positive constant
xi_*=-Beta(r_* t,t)/D'_r(r_* t,t) such that fixed xi<xi_*
gives a unique symmetric minimizer, and xi>xi_* gives a
saddle and a non-symmetric minimizer approaching fully
one-sided bias as in the previous theorem. Here D'_r
means varying r while t is fixed. The local Hessian
degeneracy occurs on a real-analytic curve
r_H(T)=r_*+xi_* T+O(T^2).
No conclusion is drawn for the exact curve or the equality
xi=xi_* without going to a further order.

## 1. Exact mixed and common directional coefficients

Write H_j(m,d) for the directional coefficient of T^j
in the pressure difference Delta_T. The two needed new
jets are

    partial_d H_8(m,0) = rho(s,t) m,
    H_9(m,0) = gamma(s,t) m^2,

where the explicit homogeneous polynomials are

    rho=(240s^6 -6976s^5t +20137s^4t^2 +9778s^3t^3
          +881s^2t^4 -240t^6)/163459296000,
    gamma=-(9792s^7 -73236s^6t +159667s^5t^2 -56340s^4t^3
          +25295s^3t^4 +89166s^2t^5 +8976st^6 +9792t^7)
             /16672848192000.

Here is why the exact certificate covers all rates and
biases. Use the finite restricted paths with the
directional holding term gauged into endpoints as in
[the finite-rate microscopic proof](../microscopic-finite-rate/proof.md).
This changes no spatial-pressure coefficient. Each birth
paired with a recovery contributes two powers of T but
only one rate and at most one linear bias factor. Holding
factors in the bulk now depend only on magnitude totals.
Thus a term with B births at degree j has bias degree
at most B<=floor(j/2) and rate degree at most j-B.
Products in the logarithm obey the same rule. Local analytic
convergence of the normalized pressure, or the finite
Möbius jet extraction, passes the polynomial conclusions
to the spatial pressure. Reflection removes odd total
bias degree.

At j=8 and fixed m, the odd part in d consists of a
linear and a cubic term. Its derivative at d=0 is
determined by evaluating the odd part at d=1/4 and d=1/2.
As a polynomial in m this derivative has only m and m^3,
where the m^3 part comes from bias degree four and has
rate degree at most four. Verify the derivative at m=1
on the integer total-rate triangle of degree six, and
also its half-scaling at m=1/2 on the triangle of degree
four; the latter eliminates the m^3 term identically.
At j=9 on the common line the only terms are m^2 and
m^4. The quartic coefficient has rate degree at most
five. Verify at m=1 on the integer rate triangle of
degree seven, and the quarter-scaling at m=1/2 on the
triangle of degree five. This gives exactly the two
claimed identities. All times here are formal Taylor
powers; formal bias evaluations outside the feasible
square are allowed for polynomial identities. The
standard exact induced-set extractor and its GMP
generator reproduce every grid point.

## 2. Positive critical coefficient

For the scaled difference d=T z the eighth coefficient is
alpha(z+k m)^2+D m^2. Its ninth-order correction is

    B z^2 + rho(s,t) m z + gamma(s,t) m^2.

Substituting the leading minimizing z=-k m gives the
critical coefficient Beta(s,t) m^2, with
Beta=B k^2-k rho+gamma.
All terms in Beta are homogeneous of degree seven in s,t.
For t=1 its numerator, over 14088556722240000, is

    P(r)=48960r^8 +389232r^7 -4087344r^6 -16720454r^5
         +64382679r^4 -17389696r^3 -74485257r^2
         -9971520r -8433360.

Reduce this modulo Z to get the exact residue
13/20 times

    41593196r^5+110787231r^4-627653354r^3
       +624836607r^2-212160r+52986960.

This is strictly positive for r>=9: combine its first
and third terms using 41593196*9^2>627653354, and its
fourth and fifth using 624836607*9>212160. The other
terms are positive. As r_*>9, Beta(r_*t,t)>0 for all
t>0. All identities and signs are replayed with rational
arithmetic.

## 3. From the jets to exact finite-time minimizers

Uniform analyticity at every fixed positive s,t gives
uniform Taylor remainders over the compact bias square,
and over nearby rate ratios. Reflection forces the
value and gradient of any remainder to vanish at the
symmetric origin, so a remainder of order h is bounded
by O(T^h)(m^2+d^2) by its uniform second derivative.
The eighth coefficient has the just-proved common
value q m^2 and derivative rho m in d, with residual
O(d^2). The ninth coefficient has common value gamma m^2
and residual O(|d|(|m|+|d|)). Consequently on any strip
|z|<=C|m|, after dividing the pressure difference by T^8,
the preceding eighth and ninth formulas have joint
error O(T^2(m^2+z^2)). Any candidate with Delta_T<=0
must lie in such a strip with a fixed C for fixed rate
neighborhood: the earlier sixth/eighth expansion controls
alpha d^2 against O(T |md|+T d^2+T^2(m^2+d^2)) after
division by T^6. Taking T small and completing a square
gives |d|<=C T|m|.

At exact r_*, D=0, and put v=z+k m on this strip.
The normalized pressure difference is then
alpha v^2 + T Beta m^2 plus a term bounded by
O(T)(v^2+|v m|)+O(T^2)(m^2+v^2).
Absorb the mixed term into a small fraction of alpha v^2
and O(T^2)m^2. Since Beta>0 this is strictly positive
except at m=d=0 for all sufficiently small T.
Outside the strip there is no candidate with nonpositive
difference by the preceding necessary condition.
This proves global uniqueness at exact equality of ratios.

For r=r_*+xi T the term D m^2 adds
T xi D'_r(r_*t,t)m^2+O(T^2)m^2. The derivative is negative
because Z has its single, simple positive root with sign
changing from positive to negative. Thus the same global
argument applies when xi<xi_*. If xi>xi_*, taking small
m and v=0 shows a negative second variation, while the
pure d direction retains a positive one. Optimization
over the whole square repeats the square comparison:
the scaled minimum after division by T^9 tends to
Beta+xi D'_r<0, because feasibility allows m approaching
1 with v=0, and the nonnegative leading angular square
forces every minimizer to have |m|->1. No sign is asserted
when this coefficient vanishes.

Finally the Hessian's Schur complement after removing
its d direction, divided by T^8 and by the common Hessian
factor 2, extends analytically in (T,r) near (0,r_*).
Its value at T=0 is D and its T derivative at r_* is
Beta, by exactly the completed-square jets above.
The implicit function theorem with D'_r!=0 gives the
stated analytic degeneracy curve and slope. A Hessian
curve is not itself a proof of minimization along it.

All conclusions refer to a fixed finite cap near zero
in the abstract lattice model, not an eventual or real
spreading threshold.
