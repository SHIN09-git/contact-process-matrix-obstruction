# Cubic additive-triangle correction to the microscopic pressure

Let B be a fixed, nonempty finite set of positive integers and
k=|B|. Write s_d=0 unless d is in B and optimize on the probability
simplex over B. Define S_j=sum_d s_d^j and
Delta=sum_{i,j >= 1} s_i s_j s_{i+j}. The recovery-time pressure
P_c(s) from [the high-rate limit](../microscopic-jump-extrema/proof.md),
so that the limiting root after multiplication by L is c exp(P_c(s)),
has the expansion

    P_c(s) = -c/6 + c^2(1+2 S_2)/360
             + c^3 [(1+S_3)/11340 - S_2/1890 + Delta/945] + O_B(c^4).

The remainder is locally analytic in s including at the boundary,
with uniformly bounded derivatives of every fixed order on the
simplex for sufficiently small c.

Let G_d be the gradient in ambient coordinates of Delta at s_d=1/k
for d in B, and let average(G) be its mean over B. There is a unique
minimizer, analytic for small positive c, and it satisfies

    s_d^*(c) = 1/k - (2c/21) (G_d-average(G)) + O_B(c^2).

In particular B={1,...,D} gives

    s_d^*(c) = 1/D + 2c/(21 D^2) (d-(D+1)/2) + O_D(c^2);
    min P_c = -c/6 + (1+2/D)c^2/360 + (1-5/D^2)c^3/11340
              + O_D(c^4).

For D=1 the simplex is a point. For every fixed D>=2 the weights
are strictly ordered by magnitude for all sufficiently small positive
c, as follows from the nonzero coefficient of each difference.
The threshold is not claimed to be uniform in D.

## Analytic control

Let R=max B. On a finite interval the model in P has independent
uniform spins U_i in [0,1] and energy

    V = (1/2) sum_{d in B} s_d sum_{i : i+d in interval}
                            |U_i-U_{i+d}|.

For each new spin extend the last R stored spins, integrate with
Lebesgue measure, and multiply by the exponential of -c/2 times
the sum of the bonds from that spin to the previous spins. This
gives an analytic family of bounded operators on continuous
functions of the R stored spins in joint complex (c,s). Its
R-th power at c=0 is the rank-one integration projection. Hence
1 is isolated and algebraically simple, and the remaining spectrum
is zero. Perturbation uniformly on a neighborhood of the compact
simplex gives an analytic simple leading eigenvalue near 1 and
uniformly subleading remainder. The finite-volume partition
function is obtained by integrating the initial R spins with their
internal weight, followed by this operator and the final constant
function 1. Its leading overlap equals 1 at c=0 and stays nonzero.
The finite-volume logs divided by length thus converge locally
analytically with all fixed derivatives to log(leading eigenvalue).
In particular cumulants per site give the claimed Taylor terms.
Free and periodic intervals differ in only finitely many boundary
bonds for each fixed B; alternatively the motif counts below are
the same per site in the limit irrespective of the boundary.

## Exact cumulants and weighted enumeration

Write Y_e=|U_i-U_j| for edge e={i,j}; its mean is 1/3, variance 1/18.
Two distinct incident edges have covariance 1/180 by conditioning
on their shared spin. Nonincident edges are independent. The
weighted ordered counts per site for the equal pairs and distinct
incident pairs are S_2 and 4-2S_2, respectively, so kappa_2(V)/n
tends to (1+2S_2)/180.

Only connected multisets of three edges contribute to the third
cumulant. The table lists the cumulant of the corresponding three
Y's followed by the weighted count per site of ordered triples:

    repeat all     1/135       S_3
    repeat twice   1/540       3(4 S_2-2 S_3)
    three-path    -1/3780      6(4-4 S_2+S_3-3 Delta)
    three-star     1/3780      8-12 S_2+4 S_3
    triangle      -1/108       6 Delta

To derive the first count, take one edge of each magnitude per
site. For the second count the two endpoints of a repeated edge of
weight w give total incident weight 4-2w after exclusion of the
repeated edge; the single edge occupies any of three slots. For the
path choose its middle edge of weight w. The product of weights of
outer edges incident to its respective distinct ends starts with
(2-w)^2; remove triangles, each being excluded once for each of its
three possible middle edges. Outer edges sharing no vertex give
unique such middle representation. For a star all three edges share
one unique vertex. Its incident weights have first three power
sums 2, 2S_2, 2S_3, giving the sum of products of three distinct
weights in order by inclusion-exclusion. Finally each triangle has
a unique least vertex and successive lengths i,j; its aggregate
weight per site before ordering is Delta, including both ordered
choices of unequal successive lengths.

For the moment computations let m(x)=x^2-x+1/2, the expectation
of the distance from x to an independent uniform spin. The central
third moment of Y is 1/135 from E[Y^j]=2/((j+1)(j+2)).
The repeated-incident raw moment is integral (m-1/6)m=11/180;
the star cumulant is the third central moment of m(U), from the
even moments of U-1/2. For the path the raw three-product moment
is the integral of m(x)|x-y|m(y) over the square and equals 17/420.
For the triangle the raw three-product moment is six times the
integral of pq(p+q)(1-p-q) over p,q>=0 and p+q<=1, which is 1/30.
Using kappa(X,Y,Z)=E[XYZ]-sum E[XY]E[Z]+2E[X]E[Y]E[Z] gives the
displayed cumulants (for the path, exactly two incident pairs; for
the triangle, three). The standard-library audit independently
integrates all the raw moments over ordered unit simplexes.

The mean of V per site is 1/6. Multiplying the table entries and
dividing their sum by 8, because of the factor 1/2 in V, gives

    lim kappa_3(V)/n = -(1+S_3)/1890 + S_2/315 - 2 Delta/315.

The asserted expansion follows from the alternating cumulant
expansion of log E exp(-c V).

## Optimization

Subtract constants and divide by c^2; on the tangent plane of the
simplex the Hessian at c=0 is I/90. Uniform analytic second
derivative bounds ensure it remains positive definite for small
c. The projected gradient at c=0 has its unique zero at the
uniform point. The analytic implicit function theorem there provides
an interior stationary point and strict convexity makes this the
unique global minimizer. The terms S_2 and S_3 have constant
gradient across coordinates at the uniform point and so do not
contribute to its first displacement. The remaining projected
gradient is (G-average(G))/945. Multiply it by -90 to obtain the
stated first-order shift. At the unconstrained integer interval
B={1,...,D}, differentiating over both input slots and the sum slot
shows G_d=(2D-d-1)/D^2: there are 2(D-d) choices for input d and
d-1 for sum d. Evaluating the cubic coefficient at the uniform
point gives the minimum through cubic order, because the shift
changes the leading quadratic value only at order c^4 and the
cubic value by at most that much.

Only the fixed allowed support and the limiting microscopic
pressure are used; nothing is claimed here for long time or
unrestricted optimization at finite L.
