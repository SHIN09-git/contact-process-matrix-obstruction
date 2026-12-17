# The hidden directional transition at distances u and 2u

Use total rate s>0 at magnitude u and t>0 at magnitude 2u.
Let x,y in [-1,1] be their normalized directional biases:
the two rate pairs are (s(1+x)/2,s(1-x)/2) and
(t(1+y)/2,t(1-y)/2). Put m=(x+y)/2, d=x-y.
For the spatial fixed-cap root define the pressure difference
from symmetric rates by Delta_T(x,y)=log(r_T(x,y)/r_T(0,0)).
The equivalent one-component graph after rescaling has u=1.

There is one positive root r_* of

    Z(r) = -240 r^6 + 1800 r^5 + 8393 r^4
           - 36434 r^3 + 34929 r^2 + 3120,

and it lies in (9.65,9.66). At each fixed s,t>0, for all
sufficiently small T>0:

* If s/t<r_*, the symmetric kernel is the unique global
  minimizing choice of biases.
* If s/t>r_*, the symmetric kernel is a saddle. If (x_T,y_T)
  is any minimizing choice, then |m_T| tends to 1, and
  d_T/T + w m_T/(2 alpha) tends to zero, where w and alpha
  are given below. The improvement over symmetry is of
  exact order T^8, with an explicit coefficient.
* Along the prescribed common-bias line x=y, the first nonzero
  difference always has positive coefficient unless x=y=0.
  Thus fixing both biases equal misses the transition.

Nothing is asserted about the equality case s/t=r_*,
about uniformity up to a zero magnitude total, or about
the eventual extinction root.

## 1. Exact directional coefficients

The analytic setup and exact extraction by induced connected
vertex sets are those of the
[sixth-order certificate](../local-coefficient-mobius/proof.md).
The coefficient of T^j is a polynomial of total degree at most
j in the original directed rates. Negative or boundary values
here are relevant only for polynomial identities/analytic
extensions; all minimizing statements use nonnegative rates.
Write

    alpha = s^2 t^2 / 598752,
    A = -s^2 t^3/2245320 -13 s^3 t^2/17962560 + s^4 t/9729720,
    C = -7 s^2 t^3/16679520 -79 s^3 t^2/233513280,
    w = A-C = s^2 t(4s^2-15st-t^2)/38918880,
    q = (240 s^6 -1800 s^5 t +4151 s^4 t^2 -2318 s^3 t^3
           +2703 s^2 t^4 +240 t^6)/163459296000.

Coefficients through order five of Delta_T are zero. The
sixth-order coefficient is alpha d^2. Its order-seven coefficient
is A x^2 + C y^2 -(A+C) x y, equivalently
w m d + (A+C)d^2/2. Restricting the order-eight coefficient
to d=0 gives exactly q m^2.

Here are the certificate details. For order seven the
replay checks all 330 nonnegative integer quadruples of
directed rates of sum at most 7. The proposed expression
is a polynomial in those coordinates: A is divisible by s^2,
C by t^2, and A+C by st; after substitution of x,y every
term is polynomial of degree at most 7. The formulas tested
on the one-magnitude boundary are their continuous extensions.
The triangular integer grid is unisolvent for polynomials
of total degree at most 7. For the common line at order eight,
each coefficient has degree at most eight separately as a
polynomial in (s,t) (total) and in m. The simultaneous
reflection of the biases makes it even in m. So the integer
triangle of 45 choices of (s,t) with s+t<=8 is unisolvent
for the first part, and four nonzero distinct values of
m^2 plus m=0 (already zero) resolve the polynomial in m^2
of degree at most four. The exact grid verifies all lower
orders there and the common eighth term.

The C++ GMP helper returns the directed finite generator
integer powers with a common rate denominator cleared.
The Python code restores the exact rational Taylor
coefficients, performs logarithms and the induced-set
aggregation. For the two further controls, the difference
of normalized finite log partitions on intervals of lengths
2h+1 and 2h is compared directly to the order-h spatial
pressure jet. Every connected set of degree at most h has
span at most 2h, so the change in its placement count
is exactly one between these intervals, independent of
the induced-set recursion. These controls use full interval
generators rather than the connected-set aggregation.

## 2. The second, decisive square

The order-seven term couples the narrow bias difference d
to the common bias m. The effective coefficient at scale d~T
after minimizing the leading square is

    D = q - w^2/(4 alpha)
      = (-240 s^6 +1800 s^5 t +8393 s^4 t^2 -36434 s^3 t^3
           +34929 s^2 t^4 +3120 t^6)/2124970848000.

The sign of D is determined by Z(s/t). The rational Sturm
sequence verifies that Z has exactly one positive root, simple,
with the stated bracket and sign at each side. The numerator
of q at t=1 has no positive root and positive constant term
(also verified by Sturm), which proves q>0 for s,t>0.
This establishes the directional common-line assertion as a
strict local-in-T ordering for each nonzero common bias, with
uniform strictness in its absolute value for sufficiently small T
by analytic second-derivative control.

For completeness, all remainders needed to minimize over the
full square can be chosen uniformly at fixed s,t. Reflection
sends (m,d) to (-m,-d), so the coefficients and analytic
remainder have zero first derivative at the origin. The
order-eight coefficient minus q m^2 vanishes at d=0, and is
bounded in absolute value by C |d|(|m|+|d|) on the square
(by its polynomial nature and vanishing first derivatives).
The remainder beyond T^8 is bounded by C T^9(m^2+d^2):
the pressure is jointly analytic on a neighborhood of the
compact real bias rectangle, and use a uniform second-derivative
bound and zero value and gradient at the origin.
Consequently

    Delta_T = T^6 [ alpha (d + T w m/(2 alpha))^2 + T^2 D m^2 ]
              + O( T^7[d^2+T^2 m^2] ).

For example the error T^8 |dm| is at most a constant times
T^7(d^2+T^2 m^2); the other terms satisfy the same bound.
If D>0 the bracket is a positive definite quadratic in
(d,Tm), uniformly dominating d^2+T^2 m^2, so symmetry is
the unique minimizer for small T. If D<0, use a small common
bias and d=-T w m/(2 alpha) to see negative second variation
for small T; pure d-direction has positive second variation.

For a global minimizer with D<0 one has Delta_T<=0. The
displayed inequality bounds |d_T| by a constant times
T|m_T|, by isolating the leading alpha d_T^2 term or completing
the square. In particular its error after division by
T^8 is O(T). Set z=d_T/T: the normalized leading term is
alpha(z+w m_T/(2alpha))^2+D m_T^2. Since |m_T|<=1 this
is bounded below by D. Conversely choose m=1-O(T) and
d=-T w m/(2 alpha) with the O(T) term large enough to keep
(x,y) in the allowed square; then the value is D+O(T)
in the normalized pressure. Hence the minimal difference
is D T^8+O(T^9), and the two nonnegative deviations
(alpha times the square and |D|(1-m_T^2)) both tend to
zero. This proves the claims about all minimizing biases,
without assuming they are unique above the transition.

These are statements about short finite caps in an abstract
one-dimensional model, and not claims about physical spreading
or eventual survival.
