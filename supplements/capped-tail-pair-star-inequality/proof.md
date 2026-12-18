# A capped-vacancy deficit inequality from finite cycles

Let the translation-invariant abstract line kernel be nonnegative
and summable, with L=sum_d lambda_d>0, d!=0, recovery rate one,
and put b=1+L. For d>0 write l_d=lambda_d+lambda_(-d).
Let r_T and r be the interval's capped and eventual vacancy roots.
For any nonempty finite distance list D with l_d>0, let delta_D
be the unique positive solution of
```
 delta_D = 2 sum_(d in D) l_d/(b-l_d+delta_D).
```
It lies in (0,b). There is a constant c_D>0 such that for T>=2
```
           log(r/r_T) >= c_D exp[-(b-delta_D) T].
```
This is solely a lower bound on the deficit of the true cap root
relative to the eventual root. It neither identifies the actual
time decay rate nor concerns any auxiliary clock distribution.

## 1. Homogeneous finite cycle without first-moment bounds

Fold the kernel onto a cyclic graph with n sites. Give each
source site independent Poisson arrows for every displacement d
to its mod-n target; discard self-arrows which never matter.
Use full occupancy initially. Parallel edges can be added by
Poisson superposition; total outgoing B_n-1<=L is finite and
uniform over sites. The folded rate between positive distance
d and its negative is l_{d,n}>=l_d for each fixed distinct
d in D and n>2 max D. All association statements used below
are finite-graph statements: apply van den Berg–Häggström–Kahn,
Theorem 3.3 ([published DOI](https://doi.org/10.1002/rsa.20102),
[open text](https://arxiv.org/abs/math/0408176)), which is also
the external input to the [terminal-pair result](../capped-terminal-pair-strict/proof.md). It gives
positive association of the occupation indicators after
conditioning any designated sites to be vacant, for any
deterministic initial set, in a finite directed weighted graph.
Every such conditioning used here has positive probability
because total vacancy by positive time has positive probability.

Let q_0(T) be the cycle's exact empty probability. The finite
line restriction obtained by discarding all arrows i→i+d with
i+d outside [1,n] agrees with the cycle on absence of all such
arrows up to T. The total rate of suppressed arrows is at most
`K_n=sum_d lambda_d min(n,|d|)`; continue to discard self-arrows
if desired. By independence of deleted clocks and attractiveness,
its capped extinction probability A_n(T) bounds the cycle
as exp(-T K_n) A_n(T)<=q_0(T)<=A_n(T). The same bounds
hold for the true unrestricted line started on [1,n], because
suppressing the outward arrows from [1,n] prevents all exterior
occupation and again leaves the same A_n. Since K_n/n→0 by
summability and dominated convergence, n^(-1) log q_0(T)→log r_T
for each fixed T. Here r_T exists by interval supermultiplicativity
of vacancy using Harris association for the increasing vacancy
events (order arrows down, recoveries up). Also r_T↑r by fixed
finite seed extinction probabilities and interchanging the
two suprema over fixed sizes and times. These are fixed time
limits taken before any long-time limit. The cycle itself has
no nontrivial eventual vacancy root.

## 2. Terminal occupation identities on the cycle

At T>0 denote by p_A=q_A/q_0 the ratio of the exact terminal
pattern A to the exact empty probability, and abbreviate
p_i,p_ij,p_ijk for sets of size one, two and three.
By translation p_i=kappa_n. The absorbing forward equation
gives `(log q_0/n)'=kappa_n`. Define P_d=p_{i,i+d}, independent
of i and satisfying P_d=P_{-d}. The zero-conditioned association
for two remaining sites gives p_ij>=p_i p_j. With three
sites remaining condition on all other sites zero, then apply
association to the increasing indicators of {both i,j occupied}
and {k occupied}. Expanding and canceling gives
```
 p_ijk (1+p_i+p_j) >= p_ij(p_k+p_ik+p_jk)
                   >= p_ij(1+p_i+p_j) p_k.
```
Thus p_ijk>=p_ij p_k for distinct indices. This is an inequality
for raw normalized pattern probabilities; it does not require
the normalized third central correction to be nonnegative
away from pair equality. In the forward equation for P_d,
the triple terms after normalization are
`sum_{k!=i,j}(p_ijk-P_d p_k)` and hence all nonnegative.
The sites i,j themselves contribute -2 kappa_n P_d.
Recovery and boundary exit give
```
 P_d' >= -(2 B_n-l_{d,n}+2 kappa_n) P_d + l_{d,n} kappa_n
       >= -(2 b-l_d+2 kappa_n) P_d + l_d kappa_n .
```
Pair creation terms into {i,j} have total l_{d,n} kappa_n.

For the single-site equation the exact normalization gives
```
 kappa_n' = sum_(j!=i)(p_ij-kappa_n^2) - B_n kappa_n-kappa_n^2.
```
All summed terms are nonnegative. Select both +d and -d for
each d in D; this gives
```
 kappa_n' >= -b kappa_n + 2 sum_(d in D) P_d
                         -(2 |D|+1) kappa_n^2 .
```
Using none of the pair terms gives kappa_n'>=-b kappa_n-kappa_n^2.
For each fixed cycle kappa_n~1/T as T↓0: to empty in n steps
requires the n recoveries in any order; the coefficient of
T^n in q_0 is 1, while that of T^(n-1) for a given singleton
is 1. In particular integrating the inverse ratio bound from
zero gives, uniformly in n, `kappa_n(1)>=b/(e^b-1)`.

## 3. Finite star eigenvalue and exact damping removal

Let U=(kappa_n,(P_d)_(d in D)) and A=2|D|+1>=2. Let M
be the real Metzler matrix
```
 M_00=-b, M_0d=2, M_d0=l_d, M_dd=-(2b-l_d),
 M_de=0 for distinct d,e>0.
```
The previous inequalities imply coordinatewise U'>=M U-A kappa_n U,
as kappa_n,P_d>=0. Hence
```
 U(T) >= exp[-A int_1^T kappa_n] e^((T-1)M) U(1).
```
This follows by the integrating factor and the positive
semigroup e^(sM) (shift M by a large identity to get an
entrywise nonnegative matrix and expand the exponential).
The damping factor is uniformly bounded below: by independence,
requiring no arrows through time 1 and at least one recovery at
every site gives q_0(1)>=[e^(-L)(1-e^-1)]^n. Therefore
```
 int_1^T kappa_n = log(q_0(T)/q_0(1))/n
                  <= L - log(1-e^-1).
```
No long-time cycle estimate is needed.

M is irreducible. It has strictly positive eigenvector with
central entry 1 and d-entry l_d/(b-l_d+delta_D), with
eigenvalue -b+delta_D. The star equation is continuous and
strictly monotone in its crossing, starts with positive
right-hand side at 0 and at delta=b has right-hand side
at most 2L/(2b-L) = 2L/(L+2)<b. Thus it has the specified
unique root in (0,b). For T>=2, e^M e_0 is positive in
all entries (via the shifted exponential and connectivity).
It dominates a fixed positive multiple of the stated
eigenvector; thus the central coordinate of
e^((T-1)M) e_0 is at least a constant times
exp[-(b-delta_D)T]. Our initial and damping bounds give
that same lower bound for kappa_n(T), uniformly in n.
Integrate between T and S, pass n→infinity at fixed T,S,
and then let S→infinity. This obtains the claimed true-root
deficit rather than a finite-cycle eventual root.

## 4. Dependence on all distances

For increasing finite lists, delta_D increases to delta_*,
the unique solution with the whole summable support;
continuity of the infinite right side follows by uniform
domination by 2 l_d (since b-l_d>=1). The estimate thus
holds for any strict exponent gamma>b-delta_*, by
choosing a finite list with b-delta_D<gamma. Equality at
gamma=b-delta_* is proved by this method only when the
support is finite, because the constants of the damping
argument may deteriorate with the list. Moreover
```
 (sqrt(b^2+8L)-b)/2 <= delta_* <= (sqrt(1+8L)-1)/2,
```
from b-l_d between 1 and b and the root equation; the
effective upper bound delta_*<b follows from the same
crossing estimate as above. The lower bound is positive
for every L>0. None of these comparisons identifies the
true time decay exponent. Extra positive triple terms
or distances excluded from the finite closed system can
only have made the bound nonoptimal.
