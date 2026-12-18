# Terminal Poisson limit from finite-range path insertions

Write X_t for the occupied set of the abstract line model with
unit recovery, total directed jump rate L, and let tau be its
absorption time starting with I_n={1,...,n} full. Denote
a_n(t)=Pr(tau<=t), r_t=lim_n a_n(t)^(1/n). The notation
a_(n,M) refers to an interval with M initially empty sites padded
on each side, with outgoing arrows from that padded interval
deleted. We use the compact-transfer and relative padding results
from [the finite-range theorem](../finite-range-transfer/proof.md).

## 1. A strict pressure increase and the time-only limit

The forward absorption density is a_n'(t)=Pr(|X_t|=1):
the only transition into the empty state is a recovery of its
sole occupant, at rate one. Equivalently integrate its bounded
instantaneous intensity to get the absorption probability;
finite total rate per particle ensures nonexplosion and
continuity at any fixed time. For i∈I_n suppress all arrows
incident to i up to t (total rate at most 2L) and require i
not to recover (probability exp(-t)). The independent
remaining system starting with all I_n except i, deleting
arrows incident to i, has extinction probability >=a_n(t)
by the graphical monotone coupling. Therefore
```
 Pr(X_t={i}) >= exp[-(1+2L)t] a_n(t),
 a_n'(t)/a_n(t) >= n exp[-(1+2L)t].
```
This and the existence of r_t use only summability.
After integrating before taking nth roots,
log r_t has strictly positive increments, bounded below
by the integral of exp[-(1+2L)t] on any positive-time
interval. For finite range, r_t is analytic and
`kappa_t=(log r_t)' >= exp[-(1+2L)t]>0`.

For that finite-range case use
`a_n(t)=r_t^n(C_t+O(theta^n))`, locally uniformly in t
near the fixed T, with C_t continuous and positive.
The uniformity follows from the proof of the finite-range
theorem: the compact transfer has a continuous isolated
Perron projection and uniform local spectral constants;
the padding boundary functions have norm O(D^M)
uniformly on that compact cap interval. The relative
padding errors epsilon_M=J L^(q-1)t^q/q! for
q=floor(M/R)+1 are uniform there. The C_M(t) of fixed pad
length are continuous by the analytic transfer and its
finite boundary integrals, and the relative padding
bounds compare them uniformly to their positive limit.
Choose M of order a sufficiently small multiple of n
for the uniform exponential remainder, as in that
theorem. For fixed u≥0 this proves
```
 Pr(n(T-tau)>=u | tau<=T)
       = a_n(T-u/n)/a_n(T) -> exp(-kappa_T u).
```
The strict derivative inequality also gives this
conditional tail an upper bound exp(-exp[-(1+2L)T]u)
on its entire applicable u range, independently of n.

## 2. Rare occupied terminal patterns before the last window

With padding and at cap t, take a fixed finite number m
of prescribed distinct sites i_j inside the central
interval and require exactly those to be occupied.
For well-separated marked sites far from boundaries the
path transfer gives
```
 Pr(X_(t,pad)={i_1,...,i_m})
 = r_t^n C_M(t) d_t^m + O(r_t^n D_m^M theta^ell),
```
when the marked sites and central boundaries are at
distances at least ell from one another. Here d_t is a
single-site insertion coefficient divided by the
corresponding scalar Perron powers, continuous in t.
To detail the insertion, an ordinarily odd center path
starts occupied and ends vacant. At a marked site
replace it by a path starting occupied and ending
occupied (even number of flips). The reference for
such paths is the finite even count/time measure
with the same count scale. All holding and birth
multipliers otherwise stay the same. Group the
operator steps that evaluate or see this one substituted
site (a block of bounded length depending only on
the jump range). After a further full memory length
both the input and output memory at each end of this
block are the original odd path space. The grouped
insertion is a bounded operator by finite reference
mass and bounded local weights (choose extra full
memory steps if necessary to get a bounded integral
kernel). For separated sites these blocks are disjoint.
Insert the Perron projection in every intervening
ordinary K power. Each marked block contributes the
same scalar <g,B_insert f> divided by the associated
powers of r_t, whereas the two boundary overlaps
multiply to C_M(t). The uniform exponential errors
follow by replacing the finitely many long powers
individually with their Perron leading terms.
All constants are local in t and for fixed m.

We identify d_t with kappa_t without differentiating
the true padded-to-infinite limit. In the finite
**un-padded** interval A_n(t), analyticity and the
uniform isolated leading spectral term give
((1/n) A_n'(t)/A_n(t)->r'_t/r_t):
differentiate that locally analytic spectral
formula in a neighborhood of t, where the boundary
factors and the nonleading errors retain a uniform
gap. But A_n'(t) is the sum over the n possible
sole final occupants, so dividing by n A_n(t)
and applying the single-site insertion estimate
gives d_t. For this averaging argument the O(ell)
boundary sites are uniformly bounded relative to
A_n: the general bound below applies also in
the un-padded case. Choose ell→infinity and
ell=o(n). Thus d_t=kappa_t.

For all marked sets S, with no separation requirement,
in a finite padded interval we have the useful bound
```
 Pr(X_(t,pad)=S) <= K_t^|S| a_(n,M)(t),
           K_t=exp(2Lt)/(1-exp(-t)).
```
To see this, use the decreasing event X_t⊆S and
delete all arrows incident to S and any initial
occupied seeds at S in the complement dynamics.
The complement's extinction probability then
dominates Pr(X_t⊆S) by monotonicity. Suppress the
incident arrows independently, at cost at least
exp(-2Lt |S|), and require all sites of S to
recover at least once, at cost (1-exp(-t))^|S|.
Then the original system has all sites empty.
This yields the bound because the original
exact pattern is included in X_t⊆S. It also
works at the interval boundary and for initially
empty padding sites.

## 3. Fixed reversed window and point-process limit

Take M=ceil(log n), ell=ceil((log n)^2), and
t=T-u/n for fixed u>0. The relative finite-range
padding estimate makes the conditioned path laws
interchangeable up to vanishing error under a
coupling throughout [0,T]. Indeed the event of a
sufficient time-ordered outward arrow chain E is
increasing and has probability epsilon_M.
The padded extinction event is decreasing in
arrows conditional on recoveries, and Harris
bounds its intersection with E by epsilon_M
times its probability. True cap extinction is
a subset of padded extinction under the same
clocks; away from E both trajectories coincide.
The normalization difference is itself bounded
relatively by epsilon_M. Thus it suffices to
condition the padded process.

Given a state S of size m at t, each of these sites
needs a recovery in the remaining Delta=u/n for
extinction. The conditional probability of
extinction in that interval is between
```
 e^(-Lm Delta)(1-e^(-Delta))^m  and  (1-e^(-Delta))^m .
```
For the lower bound suppress all arrows originating
from S in that time; independently, require the
m recoveries. The process then has exactly those
m recovery transitions and no births. Among
trajectories with extinction by T, conditional on
the intermediate state S, this birth-free
subevent has probability at least exp(-Lm Delta).
On it the first recovery times are independent
exponentials conditioned to be <=Delta, since the
suppression and recoveries are independent of all
past clocks and of each other. Their rescaled
reverse time marks converge to independent
uniform [0,u] marks. This suppression is only
a probabilistic comparison and not an operational
instruction.

Uniformly in n, the conditional mass at intermediate
sizes m is bounded by a constant times (C u)^m/m!:
sum the general pattern bound over at most
binomial(n+2M,m) states and use the upper
end-window extinction factor. The ratio
a_(n,M)(t)/a_(n,M)(T) is at most one. This proves
tightness of m and, in turn, absence of births in
the last u/n with conditional probability tending
to one. For a fixed m, the number of marked sets
outside the separated bulk is O(ell n^(m-1))
(including padding and boundaries). By the same
general bound after multiplication by
(1-e^-Delta)^m, their conditional contribution
vanishes. On the separated bulk, the error
D_m^M theta^ell tends to zero faster than any
power, and C_M(t)→C_T uniformly near T. The
probability of one such set, conditional on
extinction by T after summing its recovery marks,
is asymptotically, uniformly over those sets,
```
          e^(-kappa_T u) (kappa_T u/n)^m .
```
For m=0 this is the time-only ratio. For general
fixed m the rate factor is r_t^n/r_T^n→exp(-kappa_T u)
and the local factor is d_t^m→kappa_T^m.
Thus the count converges to Poisson(kappa_T u);
the rescaled locations conditional on this count
converge to the unordered independent uniform
sample on [0,1] by Riemann sums over distinct
indices. The conditional time marks converge
jointly and independently by the birth-free
comparison, giving the homogeneous marked
Poisson point process on every fixed window.
This also proves convergence as a locally finite
point process in bounded reverse-time windows.
Letting u grow, the probability of no terminal
mark tends to zero; the first reverse-time point
then gives the asserted independent Exp and
uniform last-recovery laws. No assertion is made
for infinite-range conditional point processes
or for caps increasing with n.
