# A generic true finite-cap infinite-rank theorem

Fix a normalized directional split p in [0,1], with nearest
neighbor rates Lp and L(1-p) and unit recovery rate. For n>=1
let a_n(T,L) be the true probability of extinction by time T
started from a full interval of length n on the unrestricted
abstract line; also set a_0=1. For fixed d>=1 and shift s>=1
let

    D_{d,s}(T,L) = det [ a_{s+i+j}(T,L) ]_{i,j=0,...,d-1}.

Then all these determinants are real analytic on (0,infinity)^2
and none is identically zero. Thus outside a countable set of
rates L, all positive times T outside a countable exceptional
set for that L have every such determinant nonzero, and in
particular have infinite contiguous Hankel rank. Stronger
failure sets can still occur at the exceptional parameters;
no uniform cutoff or sign for these minors is asserted.
Analogously one may interchange the quantifier order between
rates and times.

## 1. Unrestricted finite-start analyticity

Rescale the cap to unit time, so a site when occupied has
recovery attempt rate T and signed birth attempt rates
TLp and TL(1-p). Include unsuccessful birth attempts
as marked events. Fix any base parameter (T_0,L_0)>0
and omit the identically zero-rate mark if p is a
one-sided endpoint. For a path of this marked process,
with event counts N_j by type j and occupation area
I=integral_0^1 |A_t| dt, the likelihood ratio at nearby real
positive rate parameters r_j is

    product_j (r_j/r_j^0)^N_j exp[-I sum_j(r_j-r_j^0)].

This follows from the exponential holding rates proportional
to |A_t| and the uniformly chosen occupied source for each
mark type; it also holds when an attempt leaves the state
unchanged. There are always at most n+N occupied sites
during the trajectory, where N is the total event count.
Under the base law N is bounded by the counting process whose
rate after j events is (n+j) sum_i r_i^0 (a pure-birth/Yule
bound by thinning). This has a finite exponential moment
of some positive order over unit time: it is the size
increment of a Yule process from n ancestors, each of which
has the usual geometric size distribution at finite time.
Consequently the above likelihood, regarded as an analytic
function for complex parameters near the base rates, is
bounded by C exp(eps N) for sufficiently small eps, and the
same local domination yields analytic expectations. Multiplying
by the fixed event indicator of being empty at unit time
proves joint analyticity of a_n, hence of each fixed determinant.
No analyticity of an infinite spatial limit is used.

## 2. A positive-shift test ray with a true leading finite-n limit

Fix c>0 and take L tending to infinity with T=c/L.
For a trajectory to be extinct by T, every initially
occupied site must have a recovery during [0,T]. If in
addition there is any effective birth, at least one initial
site must recover twice or at least one external site must
recover once. In the latter case that external site belongs
to the arrow-reachable set R from the initial interval by T
even when all recoveries are ignored. R depends on arrow
clocks only. Its expected size is bounded by
n sum_{k>=0} c^k/k! = n e^c, by counting time-ordered arrow
paths of each length with the Poisson factorial moment
formula (repeated edges use distinct ordered clock times).
The initial recovery event is independent of R and of
the exterior recoveries. Conditioned on this event, the
probability of at least two recoveries at a given initial
site is O(T) as T tends to zero (a Poisson variable conditioned
to be positive), and the probability of any exterior recovery
among R is at most T E|R|. Thus the probability of extinction
with at least one effective birth is bounded by
(1-exp(-T))^n O_{n,c}(T). Dividing by T^n makes it negligible.

Without effective births each site in the interval has one
relevant recovery time T u_i (its first recovery). There may
be unused Poisson marks afterward; their integration does
not affect the effective-birth condition. The density of
these times and the conditional absence of births give
exactly, after division by T^n,

    integral over [0,1]^n of
      exp[-T sum_i u_i]
      exp[-(c/2)(u_1+u_n+sum_{i=1}^{n-1}|u_i-u_(i+1)|)] du.

For the pair weights decompose the integrated birth holding
cost into c/2 times disagreement plus the signed difference
of recovery times, weighted by c(p-1/2). The signed terms
telescope over internal edges. The genuine outgoing edges
to the unoccupied left/right exterior add c(1-p)u_1 and
cp u_n. Together each endpoint therefore has weight c/2;
this includes the single-site case where the two factors
combine. The identity applies to all p including one-sided.
By bounded convergence and the birth remainder, for each
fixed n>=1 the actual a_n(T,L)/T^n converges to

    Z_n = < v, G^(n-1) v >,
    G(x,y)=exp(-c |x-y|/2),   v(x)=G(x,0),

on L^2[0,1]. This step uses the true unrestricted probabilities;
deleting the exterior interactions would change the endpoint
factors at fixed n.

## 3. Strictly positive test determinants

The exponential kernel G has simple positive eigenvalues
decreasing to zero with a complete basis. For example write
k=c/2. G is 2k times the inverse of -d^2/dx^2+k^2 with
Robin conditions f'(0)=k f(0), f'(1)=-k f(1), obtained by
differentiating its Green kernel. This is a positive,
strictly invertible Sturm-Liouville operator with compact
inverse (see also [the no-birth Bessel proof](../capped-death-bessel/proof.md)).
Each scalar eigenfunction f_j has f_j(0) nonzero, since
otherwise the Robin condition forces both initial data zero.
Consequently <v,f_j>=lambda_j f_j(0) is nonzero for all j.
For any shift s>=1 the matrix [Z_(s+i+j)] is a Gram matrix
with spectral atomic weights
|<v,f_j>|^2 lambda_j^(s-1)>0 and columns 1,lambda_j,... .
A nonzero polynomial of degree <d cannot vanish at the
infinitely many distinct lambda_j, proving strict positive
definiteness of the d-by-d matrix.

Along the test ray, factor T^(s+i) out of row i and T^j out
of column j of the original determinant. The normalized
matrix converges to the strict Gram matrix for every fixed
s,d, so the determinant is positive for sufficiently large L
depending on c,s,d. In particular D_{d,s} is not identically
zero. For each pair choose one such positive test (T_0,L_0).
The function of L at this fixed T_0 has a discrete zero set
in (0,infinity). Outside the countable union over pairs of
these sets, all time-dependent determinants are themselves
non-identically zero; take the countable union of their
discrete time zero sets. This proves the assertion with
quantifier order stated above. The same reasoning works
after exchanging L and T. In two-dimensional parameter
space the exceptional set is also measure zero and meagre,
by this countability/Fubini and the analytic identity theorem.

All statements concern finite T, not the eventual or stationary
sequence. In particular the limiting Gram argument is not a
positive-definiteness theorem for every finite T and L.
